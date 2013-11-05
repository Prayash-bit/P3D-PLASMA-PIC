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
#define initperturb 5
#define initperturb2 6

  Use pe_env
  Implicit None
  Integer mpi_err

#if (init_scheme == initharris)
  call init_harris_all()
#elif (init_scheme == initharris2)
  call init_harris_all()
#elif (init_scheme == initgem)
  call init_gem_all()
#elif (init_scheme == initgem2)
  call init_gem_all()
#elif (init_scheme == initperturb)
  call init_perturb_all()
#elif (init_scheme == initperturb2)
  call init_perturb_all()
#else
  call initialize()
#endif

! print load balance statistics
  call load_balance()
  call MPI_Finalize(mpi_err)

  end
