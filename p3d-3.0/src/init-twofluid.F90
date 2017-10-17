!******************************************************************************
!       3D particle code: initialization - main entry, two-fluid version
!                            Andreas Zeiler, 2001
!
!                         LATEST CHANGE: May 11, 2001
!
!******************************************************************************

#include "param"

  Use pe_env
  Implicit None
  Integer mpi_err

  call initialize()

  call MPI_Finalize(mpi_err)
  end
