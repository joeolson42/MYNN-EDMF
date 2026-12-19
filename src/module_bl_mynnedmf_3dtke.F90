!>\file module_bl_mynnedmf_3dtke.F90
!! Host-independent MYNN 3D-TKE (MY3D) physics shared by WRF (km_opt=6) and MPAS
!! (config_les_model='3dtke').
!!
!! Two modes are supported:
!!  - Stand-alone scale-adaptive 3D-TKE, which originated from the SMS-3DTKE
!!    (Zhang et al. 2018, MWR) but contains some modififications. This mode is run
!!    in WRF with km_opt=6 and bl_mynn_3dtke=0, or in MPAS config_mynn_3dtke=0.
!!    The routines below hold the column/point physics; the host supplies its
!!    own metrics and computes flux divergences on its own mesh.
!!  - MYNN-EDMF coupled 3D-TKE (WRF: km_opt=6 and bl_mynn_3dtke=1, MPAS:
!!    config_mynn_3dtke=1). The dynamical core provides the horizontal
!!    deformation squared (def_2) and the horizontal TKE transport (def_3) to
!!    MYNN-EDMF, and uses MYNN's horizontal diffusivities (dku3d_h, dku3d_e).
!!
!! Units: lengths (m), strain rates (s-1), dt (s), TKE (m2 s-2), kinematic
!! fluxes (K m s-1), diffusivities (m2 s-1). Vertical arrays run from the
!! lowest mass level (k=1) to the top mass level (k=nz).
!! =====================================================================
module module_bl_mynnedmf_3dtke

  use module_bl_mynnedmf_common, only: kind_phys,grav,karman,zero,p5,one

  implicit none
  private

  public :: pthl, pthnl, pu,                                    &
            sms_horizontal_k, my3d_vertical_k, my3d_l_scale,    &
            my3d_dissipation_length, my3d_buoyancy,             &
            my3d_dthdz_column, my3d_free_atmos_length,          &
            my3d_meso_length_scale, my3d_nonlocal_flux,         &
            my3d_horizontal_k, horizontal_deformation_sq,       &
            my3d_tke, terrain_slope_factor, tridiag

contains

!=======================================================================
! Partition functions (grid length d, PBL depth h). d <= 100 m is LES.
!=======================================================================

  ! Local heat flux weight.
  elemental real(kind_phys) function pthl(d,h)
    real(kind_phys), intent(in) :: d,h
    real(kind_phys), parameter :: a1 = 1.000, a2 = 0.870, a3 = -0.913, &
                                  a4 = 1.000, a5 = 0.153, a6 = 0.278, a7 = 0.280
    real(kind_phys), parameter :: b1 = 2.0, b2 = 0.5
    real(kind_phys) :: doh, num, den

    if (h /= 0.) then
      doh = d/h
      num = a1*doh**b1 + a2*doh**b2 + a3
      den = a4*doh**b1 + a5*doh**b2 + a6
      pthl = min(max(a7*num/den + (1.-a7), zero), one)
    else
      pthl = one
    end if
    if (d <= 100.) pthl = zero
  end function pthl

  ! Nonlocal heat flux weight.
  elemental real(kind_phys) function pthnl(d,h)
    real(kind_phys), intent(in) :: d,h
    real(kind_phys), parameter :: pmin = 0.0, pmax = 1.0
    real(kind_phys), parameter :: a1 = 1.000, a2 = 0.936, a3 = -1.110, &
                                  a4 = 1.000, a5 = 0.312, a6 = 0.329, a7 = 0.243
    real(kind_phys), parameter :: b1 = 2.0, b2 = 0.875
    real(kind_phys) :: doh, num, den

    if (h .ne. 0) then
      doh   = d/h
      num   = a1*(doh)**b1 + a2*(doh)**b2 + a3
      den   = a4*(doh)**b1 + a5*(doh)**b2 + a6
      pthnl = a7*num/den + (one - a7)
    else
      pthnl = one
    end if
    pthnl = max(pthnl,pmin)
    pthnl = min(pthnl,pmax)
    if (d .le. 100.) pthnl = zero
  end function pthnl

  ! Momentum flux weight.
  elemental real(kind_phys) function pu(d,h)
    real(kind_phys), intent(in) :: d,h
    real(kind_phys), parameter :: pmin = 0.0, pmax = 1.0
    real(kind_phys), parameter :: a1 = 1.0, a2 = 0.070, a3 = 1.0, a4 = 0.142, a5 = 0.071
    real(kind_phys), parameter :: b1 = 2.0, b2 = 0.6666667
    real(kind_phys) :: doh, num, den

    if (h .ne. 0) then
      doh = d/h
      num = a1*(doh)**b1 + a2*(doh)**b2
      den = a3*(doh)**b1 + a4*(doh)**b2 + a5
      pu  = num/den
    else
      pu = one
    end if
    pu = max(pu,pmin)
    pu = min(pu,pmax)
    if (d .le. 100.) pu = zero
  end function pu

!=======================================================================
! Point routines
!=======================================================================

  ! SMS horizontal diffusivities: blend of Smagorinsky and TKE closures.
  ! This uses the square of the interpolated shear, not the mean square
  ! used in the shear production term.
  elemental subroutine sms_horizontal_k(d11, d22, d12, length, alpha, sqrt_tke, &
                                         c_s, c_k, pr, weight, km, kh)
    real(kind_phys), intent(in) :: d11, d22, d12, length, alpha, sqrt_tke, c_s, c_k, pr, weight
    real(kind_phys), intent(out) :: km, kh
    real(kind_phys) :: strain, km_s, km_t

    strain = sqrt(0.25 * ((d11-d22)*(d11-d22)) + d12*d12)
    km_s = min(c_s*c_s*length*length*strain, 10.*length)
    if (strain > max(10./length, 1.e-3)) then
      km_s = km_s / (alpha*alpha)
    else
      km_s = km_s / alpha
    end if
    km_t = c_k * sqrt_tke * length
    km = weight * km_s + (one-weight) * km_t
    kh = weight * (km_s/pr) + (one-weight) * (km_t*(one/pr))
  end subroutine sms_horizontal_k

  ! my3d vertical diffusivities. dz is the layer depth, dthrdn the vertical
  ! potential temperature gradient, dlk the mesoscale length scale, pth and
  ! pu1 the pthl and pu partition functions.
  elemental subroutine my3d_vertical_k(sqrt_tke, dz, dthrdn, theta, dlk, c_k, pth, pu1, &
                                       xkmv, xkhv, xkmv_meso)
    real(kind_phys), intent(in) :: sqrt_tke, dz, dthrdn, theta, dlk, c_k, pth, pu1
    real(kind_phys), intent(out) :: xkmv, xkhv, xkmv_meso
    real(kind_phys), parameter :: xkmvo = 0.0, xkhvo = 0.0  ! background diffusivity
    real(kind_phys) :: deltas, mlen_v, mlen_s, xkmv_les, pr_inv_v_les, pr_inv_v_meso

    deltas = dz
    mlen_v = deltas
    if (dthrdn .gt. 0.) then
      mlen_s = 0.76_kind_phys * sqrt_tke / ( abs( grav / theta * dthrdn ) )**p5
      mlen_v = min( mlen_v, mlen_s )
    end if
    xkmv_meso = 0.4_kind_phys * sqrt_tke * dlk
    xkmv_meso = xkmv_meso + xkmvo
    xkmv_les  = c_k * sqrt_tke * mlen_v
    xkmv      = ( one - pu1 ) * xkmv_les + pu1 * xkmv_meso
    xkmv      = min(xkmv, 1000._kind_phys)

    pr_inv_v_les  = one + 2.0 * mlen_v / deltas
    pr_inv_v_meso = one
    xkhv = xkmv * (one-pth) * pr_inv_v_les + pth * (pr_inv_v_meso * xkmv + xkhvo)
    xkhv = min(xkhv, 1000.)
  end subroutine my3d_vertical_k

  ! Stability-limited LES length scale (Deardorff 1980). deltas is the
  ! filter width (dx*dy*dz)**(1/3); bn2 the squared Brunt-Vaisala frequency.
  elemental real(kind_phys) function my3d_l_scale(tke, bn2, deltas) result(l_scale)
    real(kind_phys), intent(in) :: tke, bn2, deltas
    real(kind_phys) :: tmp

    l_scale = deltas
    if ( bn2 .gt. 1.0e-6 ) then
      tmp     = sqrt( max( tke, 1.0e-5 ) )
      l_scale = 0.76 * tmp / sqrt( bn2 )
      l_scale = min( l_scale, deltas )
      l_scale = max( l_scale, 0.001 * deltas )
    end if
  end function my3d_l_scale

  ! Dissipation length for the implicit TKE dissipation. wall is true at the
  ! lowest and highest mass levels (Deardorff wall effect).
  elemental real(kind_phys) function my3d_dissipation_length(l_scale, deltas, dlk, pu1, c_k, wall) &
                                     result(l_diss)
    real(kind_phys), intent(in) :: l_scale, deltas, dlk, pu1, c_k
    logical, intent(in) :: wall
    real(kind_phys), parameter :: coefc_m = 0.3
    real(kind_phys) :: ce1, ce2, coefc

    ce1 = ( c_k / 0.10 ) * 0.19
    ce2 = max( 0.0 , 0.93 - ce1 )
    if (wall) then
      coefc = 3.9
    else
      coefc = ce1 + ce2 * l_scale / deltas
    end if
    l_diss = (one-pu1)*l_scale/coefc + pu1*dlk/coefc_m
  end function my3d_dissipation_length

  ! Buoyancy sink in the TKE equation, with the nonlocal heat flux at the
  ! interfaces below (nl_lo) and above (nl_hi) the mass level.
  elemental real(kind_phys) function my3d_buoyancy(xkhv, bn2, nl_hi, nl_lo, theta) result(b)
    real(kind_phys), intent(in) :: xkhv, bn2, nl_hi, nl_lo, theta
    b = xkhv * bn2 - p5*(nl_hi+nl_lo)*grav/theta
  end function my3d_buoyancy

  ! alpha >= 1 is the terrain amplification of horizontal gradients. sx and
  ! sy are the height change of a coordinate surface across one grid cell,
  ! divided by the layer depth.
  elemental real(kind_phys) function terrain_slope_factor(sx, sy) result(alpha)
    real(kind_phys), intent(in) :: sx, sy
    alpha = max(sqrt(sx*sx + sy*sy), one)
  end function terrain_slope_factor

  ! Bound the explicit diffusion number K*dt*alpha**2/area, not K itself
  ! divided by alpha: stable MYNN coefficients should be left unchanged.
  elemental subroutine my3d_horizontal_k(dku3d_h, dku3d_e, dx, dy, alpha, dt, mix_upper_bound, km, kh)
    real(kind_phys), intent(in) :: dku3d_h, dku3d_e, dx, dy, alpha, dt, mix_upper_bound
    real(kind_phys), intent(out) :: km, kh
    real(kind_phys) :: kmax

    kmax = mix_upper_bound * dx * dy / dt / (alpha*alpha)
    km = min(max(dku3d_h, zero), kmax)
    kh = min(max(dku3d_e, zero), kmax)
  end subroutine my3d_horizontal_k

  ! d11 and d22 are twice the normal strain rates (s-1). Production from
  ! horizontal deformation is km * def_2.
  elemental real(kind_phys) function horizontal_deformation_sq(d11, d22, mean_d12_sq) result(def_2)
    real(kind_phys), intent(in) :: d11, d22, mean_d12_sq
    def_2 = p5 * (d11**2 + d22**2) + mean_d12_sq
  end function horizontal_deformation_sq

  elemental real(kind_phys) function my3d_tke(qke) result(tke)
    real(kind_phys), intent(in) :: qke
    tke = p5 * max(qke, zero)
  end function my3d_tke

!=======================================================================
! Column routines
!=======================================================================

  ! Vertical potential temperature gradient at mass levels. dzw(k) is the
  ! depth of layer k, dzm(k) (k>=2) the distance between mass levels k-1
  ! and k; thsfc and thtop are the surface and model-top potential
  ! temperatures.
  pure subroutine my3d_dthdz_column(nz, dzw, dzm, theta, thsfc, thtop, dthrdn)
    integer, intent(in) :: nz
    real(kind_phys), intent(in) :: dzw(nz), dzm(nz), theta(nz), thsfc, thtop
    real(kind_phys), intent(out) :: dthrdn(nz)
    integer :: k
    real(kind_phys) :: tmpdz

    do k = 2, nz-1
      tmpdz     = dzm(k+1) + dzm(k)
      dthrdn(k) = ( theta(k+1) - theta(k-1) ) / tmpdz
    end do
    tmpdz      = dzw(2) + dzw(1)
    dthrdn(1)  = ( theta(2) - thsfc ) / tmpdz
    tmpdz      = dzm(nz) + p5 * dzw(nz)
    dthrdn(nz) = ( thtop - theta(nz-1) ) / tmpdz
  end subroutine my3d_dthdz_column

  ! Free-atmosphere mixing length elmin (BouLac): the distances a parcel
  ! with the local TKE can travel up and down against the stratification.
  pure subroutine my3d_free_atmos_length(nz, dzw, tke, theta, elmin)
    integer, intent(in) :: nz
    real(kind_phys), intent(in) :: dzw(nz), tke(nz), theta(nz)
    real(kind_phys), intent(out) :: elmin(nz)
    real(kind_phys) :: zfull(nz+1)
    real(kind_phys) :: dlu, dld, dlg, dzt, zup, beta, zup_inf, bbb, tl, zdo, zdo_sup, zzz
    integer :: k, izz
    logical :: found

    zfull(1) = 0.
    do k = 1, nz
      zfull(k+1) = dzw(k) + zfull(k)
    end do

    do k = 1, nz
      zup     = 0.
      dlu     = zfull(nz+1) - zfull(k) - dzw(k)/2.
      zzz     = 0.
      zup_inf = 0.
      beta    = grav/300.   ! buoyancy coefficient

      if (k .lt. nz) then
        found = .false.
        izz   = k
        do while (.not. found)
          if (izz .lt. nz) then
            dzt = (dzw(izz+1) + dzw(izz))/2.
            zup = zup - beta * theta(k) * dzt
            zup = zup + beta * (theta(izz+1) + theta(izz)) * dzt/2.
            zzz = zzz + dzt
            if (tke(k) .lt. zup .and. tke(k) .ge. zup_inf) then
              bbb = (theta(izz+1) - theta(izz))/dzt
              if (bbb .ne. 0) then
                tl = (-beta * (theta(izz) - theta(k))                     &
                     + sqrt(max(0.,(beta*(theta(izz)-theta(k)))**2.       &
                     + 2.*bbb*beta*(tke(k) - zup_inf))))/bbb/beta
              else
                if (theta(izz) .ne. theta(k)) then
                  tl = (tke(k) - zup_inf)/(beta*(theta(izz) - theta(k)))
                else
                  tl = 0.
                end if
              end if
              dlu   = zzz - dzt + tl
              found = .true.
            end if
            zup_inf = zup
            izz     = izz + 1
          else
            found = .true.
          end if
        end do
      end if

      zdo     = 0.
      zdo_sup = 0.
      dld     = zfull(k) + dzw(k)/2.
      zzz     = 0.
      if (k .gt. 1) then
        found = .false.
        izz   = k
        do while (.not. found)
          if (izz .gt. 1) then
            dzt = (dzw(izz-1) + dzw(izz))/2.
            zdo = zdo + beta*theta(k)*dzt
            zdo = zdo - beta*(theta(izz-1) + theta(izz))*dzt/2.
            zzz = zzz + dzt
            if (tke(k) .lt. zdo .and. tke(k) .ge. zdo_sup) then
              bbb = (theta(izz) - theta(izz-1))/dzt
              if (bbb .ne. 0.) then
                tl = (beta*(theta(izz) - theta(k))                        &
                     + sqrt(max(0.,(beta*(theta(izz) - theta(k)))**2.     &
                     + 2.*bbb*beta*(tke(k) - zdo_sup))))/bbb/beta
              else
                if (theta(izz) .ne. theta(k)) then
                  tl = (tke(k) - zdo_sup)/(beta*(theta(k) - theta(izz)))
                else
                  tl = 0.
                end if
              end if
              dld   = zzz - dzt + tl
              found = .true.
            end if
            zdo_sup = zdo
            izz     = izz - 1
          else
            found = .true.
          end if
        end do
      end if

      dlg = (zfull(k) + zfull(k+1))/2.0
      dld = min(dld, dlg)

      elmin(k) = min(dlu, dld)
      elmin(k) = elmin(k)/(1. + (elmin(k)/2000.))
    end do
  end subroutine my3d_free_atmos_length

  ! Mesoscale length scale (Nakanishi and Niino 2009, modified by X. Zhang),
  ! blended to the free-atmosphere length elmin above the PBL. sflux is the
  ! kinematic surface heat flux, rmol the inverse Obukhov length.
  pure subroutine my3d_meso_length_scale(nz, dzw, tke, dthrdn, hpbl, elmin, rmol, sflux, dlk)
    integer, intent(in) :: nz
    real(kind_phys), intent(in) :: dzw(nz), tke(nz), dthrdn(nz), elmin(nz)
    real(kind_phys), intent(in) :: hpbl, rmol, sflux
    real(kind_phys), intent(out) :: dlk(nz)
    real(kind_phys), parameter :: alp1 = 0.8, alp2 = 1.0, alp3 = 1.0, alp4 = 100.0
    real(kind_phys), parameter :: minzi = 300.  ! min mixed-layer height
    real(kind_phys), parameter :: maxdz = 750.  ! max (half) transition layer depth
    real(kind_phys), parameter :: mindz = 300.  ! min (half) transition layer depth
    real(kind_phys) :: zfull(nz+1), za(nz), qtke(nz), elb(nz), elf(nz), els(nz)
    real(kind_phys) :: elt, vsc, qdz, gtr, n2, qcv, coe, zi2, h1, h2, wt
    integer :: k

    zfull(1) = 0.
    do k = 1, nz
      zfull(k+1) = dzw(k) + zfull(k)
    end do
    do k = 1, nz
      za(k) = (zfull(k) + zfull(k+1))/2.0
    end do

    do k = 1, nz
      qtke(k) = sqrt(2.0*tke(k))
    end do

    elt = 1.0e-5
    vsc = 1.0e-5
    do k = 1, nz
      qdz = qtke(k)*dzw(k)
      elt = elt + qdz*za(k)
      vsc = vsc + qdz
    end do
    elt = alp1*elt/vsc

    ! length scale limited by the buoyancy effect
    gtr = grav/300.
    do k = 1, nz
      if (dthrdn(k) .gt. 0.0) then
        n2     = gtr*dthrdn(k)
        qcv    = (gtr*max(sflux,zero)*elt)**(1.0/3.0)
        elb(k) = qtke(k)/sqrt(n2)*(alp2 + alp3*sqrt(qcv/(elt*sqrt(n2))))
        elf(k) = alp2*qtke(k)/sqrt(n2)
      else
        elb(k) = 1.0e10
        elf(k) = elb(k)
      end if
    end do

    ! length scale in the surface layer
    do k = 1, nz
      if (rmol .gt. 0.0) then
        els(k) = karman*za(k)/(one+2.7*min(za(k)*rmol,one))
      else
        coe    = (one - alp4*za(k)*rmol)**0.2
        els(k) = one*karman*za(k)*coe
      end if
    end do

    ! harmonic averaging, then blend to the BouLac length in the free
    ! atmosphere above the PBL top (zi) plus a transition layer (h1)
    do k = 1, nz
      dlk(k) = min(elb(k)/(elb(k)/elt+elb(k)/els(k)+one),elf(k))
    end do
    do k = 1, nz
      zi2 = max(hpbl,minzi)
      h1  = max(0.3*zi2,mindz)
      h1  = min(h1,maxdz)        ! 1/2 transition layer depth
      h2  = h1/2.0               ! 1/4 transition layer depth
      wt  = .5*tanh((za(k) - (zi2+h1))/h2) + .5
      dlk(k) = dlk(k)*(1.-wt) + 0.4*elmin(k)*wt
    end do
  end subroutine my3d_meso_length_scale

  ! Prescribed nonlocal heat flux profile from LES (Shin and Hong 2015;
  ! Zhang et al. 2018) and the nonlocal momentum terms gamu, gamv
  ! (Brown and Grant 1997). Also diagnoses the PBL depth hpbl and its level
  ! kpbl from a 0.5 K virtual potential temperature excess.
  !   delxy  : horizontal grid length (m)
  !   u,v    : cell-centered wind (m s-1); th: potential temperature (K)
  !   qv     : water vapor mixing ratio (kg kg-1); ep1 = Rv/Rd - 1
  !   ust    : friction velocity (m s-1); sflux: kinematic heat flux (K m s-1)
  !   br     : bulk Richardson number of the surface layer
  !   wspd   : wind speed in the surface layer (m s-1)
  !   nlflux : nonlocal heat flux (K m s-1), indexed as in WRF
  pure subroutine my3d_nonlocal_flux(nz, delxy, dzw, u, v, th, qv, ep1, ust, sflux, br, wspd, &
                                     nlflux, gamu, gamv, hpbl, kpbl)
    integer, intent(in) :: nz
    real(kind_phys), intent(in) :: delxy, ep1, ust, sflux, br, wspd
    real(kind_phys), intent(in) :: dzw(nz), u(nz), v(nz), th(nz), qv(nz)
    real(kind_phys), intent(out) :: nlflux(nz), gamu, gamv, hpbl
    integer, intent(out) :: kpbl

    real(kind_phys), parameter :: phifac = 8., sfcfrac = 0.1, d1 = 0.02, d2 = 0.05, zfmin = 1.e-8
    real(kind_phys), parameter :: h1 = 0.33333335, h2 = 0.6666667, tmin = 1.e-2
    real(kind_phys), parameter :: mltop = 1.0, sfcfracn1 = 0.075
    real(kind_phys), parameter :: nlfrac = 0.68  ! ratio of nonlocal to total heat flux
    real(kind_phys), parameter :: enlfrac = -0.15
    real(kind_phys), parameter :: a11 = 1.0, a12 = -1.15
    real(kind_phys), parameter :: ezfac = 1.5
    real(kind_phys), parameter :: cpent = -0.4, rigsmax = 100., rimin = -100.
    real(kind_phys), parameter :: entfmin = 1.0, entfmax = 5.0, sm = 10.9

    real(kind_phys) :: zq(nz+1), za(nz), thv(nz), zfacmf(nz), entfacmf(nz)
    real(kind_phys) :: govrth, wstar3, wstar, rigs, deltaoh, we, enlfrac2
    real(kind_phys) :: hfxpbl, bfxpbl, dthv, wm2, wscale
    real(kind_phys) :: tvcon, delb, wm3, bfx0, ust3, dtheta, du, dv, thsfc, brint
    real(kind_phys) :: mlfrac, ezfrac, sfcfracn, sflux0, snlflux0
    real(kind_phys) :: amf1, amf2, amf3, bmf2, bmf3, pth1, pu1
    logical :: pblflg, sfcflg
    integer :: k

    zq(1) = zero
    do k = 1, nz
      zq(k+1) = dzw(k) + zq(k)
    end do
    do k = 1, nz
      za(k) = 0.5*(zq(k) + zq(k+1))
    end do

    deltaoh  = zero
    rigs     = zero
    enlfrac2 = zero
    zfacmf   = zero
    entfacmf = zero
    nlflux   = zero

    do k = 1, nz
      tvcon  = 1. + ep1*qv(k)
      thv(k) = th(k)*tvcon
    end do
    govrth = grav/th(1)

    kpbl   = 1
    hpbl   = zq(1)
    pblflg = .true.
    sfcflg = .true.
    if (br .gt. 0.0) sfcflg = .false.

    ! PBL height from the theta method
    thsfc = thv(1) + 0.5
    do k = 2, nz
      if (thv(k) .gt. thsfc) then
        hpbl = za(k-1)+(thsfc-thv(k-1))/(max(0.01,thv(k)-thv(k-1)))*(za(k)-za(k-1))
        kpbl = k
        exit
      end if
    end do
    if (hpbl .lt. zq(2)) kpbl = 1
    if (kpbl .le. 1) pblflg = .false.

    if (sfcflg) then
      bfx0   = max(sflux,0.)
      wstar3 = (govrth*bfx0*hpbl)
      wstar  = (wstar3)**h1
    else
      wstar  = 0.
      wstar3 = 0.
    end if
    ust3   = ust**3
    wscale = (ust3 + phifac*karman*wstar3*0.5)**h1
    wscale = min(wscale, ust*16.0)
    wscale = max(wscale, ust/5.0 )

    pu1 = pu(delxy,hpbl)
    if ((sfcflg .and. sflux .gt. 0.0) .and. (hpbl .gt. 0)) then
      ! nonlocal momentum flux based on Brown and Grant (1997); wscale = 0 only
      ! when ust = 0, i.e. without surface stress
      if (wscale .gt. 0.0) then
        brint = -sm*ust*ust*wstar3/(hpbl*wscale**4)
      else
        brint = zero
      end if
      gamu  = pu1 * brint*u(1)/wspd
      gamv  = pu1 * brint*v(1)/wspd
    else
      pblflg = .false.
      gamu   = zero
      gamv   = zero
    end if

    if (pblflg) then
      k        = kpbl - 1
      wm3      = wstar3 + 5. * ust**3
      wm2      = wm3**h2
      bfxpbl   = -0.15*thv(1)/grav*wm3/hpbl
      dthv     = max(thv(k+1) - thv(k),tmin)
      dtheta   = max(th(k+1) - th(k),tmin)
      du       = u(k+1)-u(k)
      dv       = v(k+1)-v(k)
      we       = max(bfxpbl/dthv,-sqrt(wm2))
      hfxpbl   = we*dtheta
      delb     = govrth*dthv
      deltaoh  = d1*hpbl + d2*wm2/delb
      deltaoh  = max(ezfac*deltaoh,hpbl-za(k)-1.)
      deltaoh  = min(deltaoh, hpbl)
      if ((du .ne. 0) .or. (dv .ne. 0)) then
        rigs = govrth*dthv*deltaoh/(du**2.+dv**2.)
        rigs = max(min(rigs, rigsmax),rimin)
      else
        rigs = rigsmax
      end if
      enlfrac2 = max(min(wm3/wstar3/(1.+cpent/rigs),entfmax),entfmin)
      enlfrac2 = enlfrac2*enlfrac

      do k = 1, nz
        entfacmf(k) = sqrt(((zq(k) - hpbl)/deltaoh)**2.)
      end do

      deltaoh   = deltaoh/hpbl
      mlfrac    = mltop-deltaoh
      ezfrac    = mltop+deltaoh
      zfacmf(1) = min(max((zq(2)/hpbl),zfmin),1.)
      sfcfracn  = max(sfcfracn1,zfacmf(1))

      sflux0   = (a11+a12*sfcfracn)*sflux
      snlflux0 = nlfrac*sflux0
      amf1     = snlflux0/sfcfracn
      amf2     = -snlflux0/(mlfrac-sfcfracn)
      bmf2     = -mlfrac*amf2
      amf3     = snlflux0*enlfrac2/deltaoh
      bmf3     = -amf3*mlfrac
      hfxpbl   = amf3+bmf3
      ! the partition function multiplies the whole nonlocal flux once,
      ! entrainment part included
      pth1     = pthnl(delxy,hpbl)

      do k = 1, nz
        zfacmf(k) = max((zq(k)/hpbl),zfmin)
        if (k .le. kpbl) then
          if (zfacmf(k) .le. sfcfracn) then
            nlflux(k) = amf1*zfacmf(k)
          else if (zfacmf(k) .le. mlfrac) then
            nlflux(k) = amf2*zfacmf(k)+bmf2
          end if
          nlflux(k) = nlflux(k) + hfxpbl*exp(-entfacmf(k))
          nlflux(k) = nlflux(k)*pth1
        end if
      end do
    end if
  end subroutine my3d_nonlocal_flux

  ! Solve a tridiagonal system (Peaceman and Rachford 1955). a, b, c are the
  ! sub-, main and super-diagonals; d is the RHS on input, the solution on
  ! output.
  pure subroutine tridiag(n,a,b,c,d)
    integer, intent(in) :: n
    real(kind_phys), dimension(n), intent(in) :: a,b
    real(kind_phys), dimension(n), intent(inout) :: c,d
    integer :: i
    real(kind_phys) :: p
    real(kind_phys), dimension(n) :: q

    c(n) = 0.
    q(1) = -c(1)/b(1)
    d(1) = d(1)/b(1)
    do i = 2, n
      p    = 1./(b(i) + a(i)*q(i-1))
      q(i) = -c(i)*p
      d(i) = (d(i) - a(i)*d(i-1))*p
    end do
    do i = n-1, 1, -1
      d(i) = d(i) + q(i)*d(i+1)
    end do
  end subroutine tridiag

end module module_bl_mynnedmf_3dtke
