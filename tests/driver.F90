! ###########################################################################################
! CI test driver for MYNN-EDMF scheme
! ###########################################################################################
program driver

use module_bl_mynnedmf_driver
use module_bl_mynnedmf_tests

implicit none

call mynn_3dtke_test()

call mynnedmf_test(case='clr',bl_mynn_closure=2.6,bl_mynn_cloudpdf=2,bl_mynn_mixlength=2,          &
      bl_mynn_edmf=1,bl_mynn_edmf_dd=1,bl_mynn_edmf_mom=1,bl_mynn_edmf_tke=1,bl_mynn_cloudmix=1,   &
      bl_mynn_mixqt=0,bl_mynn_mixscalars=0,bl_mynn_mixaerosols=0,bl_mynn_mixnumcon=0,bl_mynn_ess=1,&
      tke_budget=1,bl_mynn_diags2d=0,bl_mynn_diags3d=0)

call mynnedmf_test(case='clr',bl_mynn_closure=3.0,bl_mynn_cloudpdf=2,bl_mynn_mixlength=2,          &
      bl_mynn_edmf=1,bl_mynn_edmf_dd=1,bl_mynn_edmf_mom=1,bl_mynn_edmf_tke=1,bl_mynn_cloudmix=1,   &
      bl_mynn_mixqt=0,bl_mynn_mixscalars=0,bl_mynn_mixaerosols=0,bl_mynn_mixnumcon=0,bl_mynn_ess=1,&
      tke_budget=1,bl_mynn_diags2d=0,bl_mynn_diags3d=1,mix_chem=.true.,enh_mix=.true.)

call mynnedmf_test(case='marine_StCu',bl_mynn_closure=3.0,bl_mynn_cloudpdf=2,bl_mynn_mixlength=2,  &
      bl_mynn_edmf=1,bl_mynn_edmf_dd=1,bl_mynn_edmf_mom=1,bl_mynn_edmf_tke=1,bl_mynn_cloudmix=1,   &
      bl_mynn_mixqt=0,bl_mynn_mixscalars=0,bl_mynn_mixaerosols=0,bl_mynn_mixnumcon=0,bl_mynn_ess=1,&
      tke_budget=1,bl_mynn_diags2d=2,bl_mynn_diags3d=2)

! DYCOMS-II RF01 nocturnal stratocumulus: cloud-top cooling strong enough to
! trigger the downdrafts; run with both mass-flux options
call mynnedmf_test(case='dycoms',bl_mynn_closure=3.0,bl_mynn_cloudpdf=2,bl_mynn_mixlength=2,       &
      bl_mynn_edmf=1,bl_mynn_edmf_dd=1,bl_mynn_edmf_mom=1,bl_mynn_edmf_tke=1,bl_mynn_cloudmix=1,   &
      bl_mynn_mixqt=0,bl_mynn_mixscalars=0,bl_mynn_mixaerosols=0,bl_mynn_mixnumcon=0,bl_mynn_ess=1,&
      tke_budget=1,bl_mynn_diags2d=2,bl_mynn_diags3d=2)

call mynnedmf_test(case='dycoms',bl_mynn_closure=3.0,bl_mynn_cloudpdf=2,bl_mynn_mixlength=2,       &
      bl_mynn_edmf=2,bl_mynn_edmf_dd=1,bl_mynn_edmf_mom=1,bl_mynn_edmf_tke=1,bl_mynn_cloudmix=1,   &
      bl_mynn_mixqt=0,bl_mynn_mixscalars=0,bl_mynn_mixaerosols=0,bl_mynn_mixnumcon=0,bl_mynn_ess=1,&
      tke_budget=1,bl_mynn_diags2d=2,bl_mynn_diags3d=2)
      
! 3D-TKE option (bl_mynn_3dtke=1) at gray-zone (500 m) and mesoscale (3 km) resolution
call mynnedmf_test(case='clr',bl_mynn_closure=2.6,bl_mynn_cloudpdf=2,bl_mynn_mixlength=2,          &
      bl_mynn_edmf=1,bl_mynn_edmf_dd=1,bl_mynn_edmf_mom=1,bl_mynn_edmf_tke=1,bl_mynn_cloudmix=1,   &
      bl_mynn_mixqt=0,bl_mynn_mixscalars=0,bl_mynn_mixaerosols=0,bl_mynn_mixnumcon=0,bl_mynn_ess=1,&
      tke_budget=1,bl_mynn_diags2d=0,bl_mynn_diags3d=0,bl_mynn_3dtke=1,dx_in=500.)

call mynnedmf_test(case='marine_StCu',bl_mynn_closure=3.0,bl_mynn_cloudpdf=2,bl_mynn_mixlength=2,  &
      bl_mynn_edmf=1,bl_mynn_edmf_dd=1,bl_mynn_edmf_mom=1,bl_mynn_edmf_tke=1,bl_mynn_cloudmix=1,   &
      bl_mynn_mixqt=0,bl_mynn_mixscalars=0,bl_mynn_mixaerosols=0,bl_mynn_mixnumcon=0,bl_mynn_ess=1,&
      tke_budget=1,bl_mynn_diags2d=2,bl_mynn_diags3d=2,bl_mynn_3dtke=1)

! restart test
call restart_test(case='clr',bl_mynn_closure=2.6,bl_mynn_cloudpdf=2,bl_mynn_mixlength=2,           &
     bl_mynn_edmf=1,bl_mynn_edmf_dd=1,bl_mynn_edmf_mom=1,bl_mynn_edmf_tke=1,bl_mynn_cloudmix=1,    &
     bl_mynn_mixqt=0,bl_mynn_mixscalars=0,bl_mynn_mixaerosols=0,bl_mynn_mixnumcon=0,bl_mynn_ess=1, &
     tke_budget=1,bl_mynn_diags2d=0,bl_mynn_diags3d=0,n_restart_in=10,tol_in=1.0e-6)

end program driver
