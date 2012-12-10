!******************************************************************************
!                3D particle code: non periodic boundary conditions
!                         Andreas Zeiler, 1999, 2000
!
!                         LATEST CHANGE: May 10, 2001
!
!******************************************************************************

#include "param"

! assign unique number to each set of boundary conditions
#define periodic 0
#define gem_reconnection 1
#define gem_3d 2

Subroutine bound_phi2(levelxy,levelz,phi)
! boundary conditions for potential phi
  Use pe_env
  Implicit None
  Integer :: levelxy,levelz
  Real(kind=drk), Dimension(-1:nx/2**levelxy+2,-1:ny/2**levelxy+2,0:nz/2**levelz+1) :: phi

  call boundary2(levelxy,levelz,phi)
#if (boundary_condition == periodic)
! periodic boundary conditions (nothing to be done)
#elif (boundary_condition == gem_reconnection)
! gem reconnection setup of harris sheet (Mike Shay)
  call von_neumann(levelxy,levelz,phi)
#elif (boundary_condition == gem_3d)
! gem reconnection setup of harris sheet, 3D case with conducting wall
  call dirichlet(levelxy,levelz,phi)
#else
  we never should get here
#endif
End Subroutine bound_phi2

!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!          3D-boundary condition (communication between subdomains)
!------------------------------------------------------------------------------

Subroutine boundary2(levelxy,levelz,f)
! exchanges the boundary layers between the different volumes (PEs) in the
! domain decomposition; periodic boundary conditions in all directions

  Use pe_env ! Contains also mpif.h
  Implicit None

  Integer levelxy,levelz,nnx,nny,nnz,icnt
  Real(kind=drk), Dimension(-1:nx/2**levelxy+2,-1:ny/2**levelxy+2, &
                            0:nz/2**levelz+1) :: f
  Real(kind=drk), Dimension(1:2,1:ny/2**levelxy  ,1:nz/2**levelz  )  :: tmpxs, tmpxr
  Real(kind=drk), Dimension(-1:nx/2**levelxy+2,1:2,1:nz/2**levelz  )  :: tmpys, tmpyr
  Real(kind=drk), Dimension(-1:nx/2**levelxy+2,-1:ny/2**levelxy+2,1:2) :: tmpzs, tmpzr
  Integer, Dimension(MPI_STATUS_SIZE) :: mpi_status
  Integer :: mpi_err

  nnx=nx/2**levelxy; nny=ny/2**levelxy; nnz=nz/2**levelz

! Exchange in X-Direction

  icnt = 2*nny*nnz

  tmpxs(1:2,1:nny,1:nnz) = f(1:2,1:nny,1:nnz)
  call MPI_Sendrecv(tmpxs,icnt,mpi_drk,nb_pe(-1,0,0),111, &
                    tmpxr,icnt,mpi_drk,nb_pe( 1,0,0),111, &
                    MPI_COMM_WORLD,mpi_status,mpi_err)
  f(nnx+1:nnx+2,1:nny,1:nnz) = tmpxr(1:2,1:nny,1:nnz)

  tmpxs(1:2,1:nny,1:nnz) = f(nnx-1:nnx,1:nny,1:nnz)
  call MPI_Sendrecv(tmpxs,icnt,mpi_drk,nb_pe( 1,0,0),222, &
                    tmpxr,icnt,mpi_drk,nb_pe(-1,0,0),222, &
                    MPI_COMM_WORLD,mpi_status,mpi_err)
  f(-1:0,1:nny,1:nnz) = tmpxr(1:2,1:nny,1:nnz)

! Exchange in Y-Direction

  icnt = 2*(nnx+4)*nnz

  tmpys(-1:nnx+2,1:2,1:nnz) = f(-1:nnx+2,1:2,1:nnz)
  call MPI_Sendrecv(tmpys,icnt,mpi_drk,nb_pe(0,-1,0),555, &
                    tmpyr,icnt,mpi_drk,nb_pe(0, 1,0),555, &
                    MPI_COMM_WORLD,mpi_status,mpi_err)
  f(-1:nnx+2,nny+1:nny+2,1:nnz) = tmpyr(-1:nnx+2,1:2,1:nnz)

  tmpys(-1:nnx+2,1:2,1:nnz) = f(-1:nnx+2,nny-1:nny,1:nnz)
  call MPI_Sendrecv(tmpys,icnt,mpi_drk,nb_pe(0, 1,0),666, &
                    tmpyr,icnt,mpi_drk,nb_pe(0,-1,0),666, &
                    MPI_COMM_WORLD,mpi_status,mpi_err)
  f(-1:nnx+2,-1:0,1:nnz) = tmpyr(-1:nnx+2,1:2,1:nnz)

! Exchange in Z-Direction
  if (exchange_z_boundary) then
    icnt = 2*(nnx+4)*(nny+4)

!    tmpzs(-1:nnx+2,-1:nny+2,1:2) = f(-1:nnx+2,-1:nny+2,1:2)
!    call MPI_Sendrecv(tmpzs,icnt,mpi_drk,nb_pe(0,0,-1),999, &
!                      tmpzr,icnt,mpi_drk,nb_pe(0,0, 1),999, &
!                      MPI_COMM_WORLD,mpi_status,mpi_err)
!    f(-1:nnx+2,-1:nny+2,nnz+1:nnz+2) = tmpzr(-1:nnx+2,-1:nny+2,1:2)
!
!    tmpzs(-1:nnx+2,-1:nny+2,1:2) = f(-1:nnx+2,-1:nny+2,nnz-1:nnz)
!    call MPI_Sendrecv(tmpzs,icnt,mpi_drk,nb_pe(0,0, 1),121, &
!                      tmpzr,icnt,mpi_drk,nb_pe(0,0,-1),121, &
!                      MPI_COMM_WORLD,mpi_status,mpi_err)
!    f(-1:nnx+2,-1:nny+2,-1:0) = tmpzr(-1:nnx+2,-1:nny+2,1:2)
  endif

  return
End Subroutine boundary2



