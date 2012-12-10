!******************************************************************************
!                3D particle code: initialization - main entry
!                            Andreas Zeiler, 1999
!
!                        LATEST CHANGE: July 16, 2001
!
!******************************************************************************

#include "param"
#define initharris 1
#define initgem 2
#define initgem2 3
#define initharris2 4
#define initelectron 5
#define initelectron2 6
#define initelectron3 7
#define inittwostream 8
#define initelectron4 9
#define initriemann 10
#define initbeam 11
#define inittest 12
#define initalfven 13
#define initlangmuir 14
#define initperturb 15
#define initperturb2 16
#define initturb 17
#define initweibel 18
#define initcindy 19
#define initspeed 20
#define initfilament 21
#define inithpause 22
#define initsshockLO 23
#define initfusion 24
#define initmpax 25
#define initempty 26
#define initw0 27
#define initkalman 28

  Use pe_env
  Implicit None
  Integer mpi_err

#if (init_scheme == initharris)
  call init_harris_all()
#elif (init_scheme == initgem)
  call init_gem_all()
#elif (init_scheme == initgem2)
  call init_gem_all()
#elif (init_scheme == initharris2)
  call init_harris_all()
#elif (init_scheme == initelectron)
  call init_electron_all()
#elif (init_scheme == initelectron2)
  call init_electron_all()
#elif (init_scheme == initelectron3)
  call init_electron_all()
#elif (init_scheme == initelectron4)
  call init_electron_all()
#elif (init_scheme == inittwostream)
  call init_twostream()
#elif (init_scheme == initriemann)
  call init_riemann()
#elif (init_scheme == initbeam)
  call init_beam()
#elif (init_scheme == inittest)
  call init_test()
#elif (init_scheme == initalfven)
  call init_alfven()
#elif (init_scheme == initlangmuir)
  call init_langmuir()
#elif (init_scheme == initperturb)
  call init_perturb_all()
#elif (init_scheme == initperturb2)
  call init_perturb_all()
#elif (init_scheme == initturb)
  call init_turb()
#elif (init_scheme == initweibel)
  call init_weibel()
#elif (init_scheme == initcindy)
  call init_cindy()
#elif (init_scheme == initspeed)
  call init_speed()
#elif (init_scheme == initfilament)
  call init_filament()
#elif (init_scheme == inithpause)
  call init_hpause()
#elif (init_scheme == initsshockLO)
  call init_sshockLO()
#elif (init_scheme == initfusion)
  call init_fusion()
#elif (init_scheme == initmpax)
  call init_mpax()
#elif (init_scheme == initempty)
  call init_empty()
#elif (init_scheme == initw0)
  call init_w0()
#elif (init_scheme == initkalman)
  call init_kalman()
#else
  we never should get here
#endif
! print load balance statistics
  call load_balance()
  call MPI_Finalize(mpi_err)
  end
