!******************************************************************************
!                      3D particle code: movie output
!                           Andreas Zeiler, 1999
!
!                        LATEST CHANGE: May 3, 2001
!
!******************************************************************************

#include "param"
#ifdef double_byte
#define MIN (-32768)
#define STEPS 65535
#elif defined four_byte
#define MIN (-2147483648)
#define STEPS 4294967295
#else
#define MIN 0
#define STEPS 255
#endif

!------------------------------------------------------------------------------
!					volume_z: x,y,z volume of one z level
!------------------------------------------------------------------------------

Subroutine volume_z(f,fh,unit2,offset)
! write xyz volume of one zlevel of processors
  Use pe_env
  Use timer
  Implicit None

  Integer :: unit2,fh,x,y,z
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: f
  Integer(kind=MPI_OFFSET_KIND) :: offset

#ifdef double_byte
  Integer(kind=2), Dimension(nx,ny,nz) :: char_f
#elif defined four_byte
  Integer(kind=4), Dimension(nx,ny,nz) :: char_f
#else
  Character, Dimension(nx,ny,nz) :: char_f
#endif

  Real(kind=drk) :: lmin, lmax
  Integer, Dimension(MPI_STATUS_SIZE) :: mpi_status
  Integer :: mpi_err

  call start_timer()
! calculate global minimum and maximum
  lmin = 1e20; lmax = -1e20
  do z=1,nz; do y=1,ny; do x=1,nx
    lmin=min(lmin,f(x,y,z)); lmax=max(lmax,f(x,y,z))
  enddo; enddo; enddo
  lmax=totalmax(lmax); lmin=totalmin(lmin)

  if (abs(lmin-lmax) .lt. spacing(lmin)) then
#ifdef double_byte
    char_f = int(0,2)
#elif defined four_byte
    char_f = int(0,4)
#else
    char_f = char(0)
#endif
  else
    do z = 1,nz; do y = 1,ny; do x = 1,nx

! MS: For four_byte the 1d0 is because STEPS is large enough to cause
! loss of precision in the conversion prcoess.
#ifdef double_byte
      char_f(x,y,z)= nint(MIN + (f(x,y,z)-lmin)/(lmax-lmin)*STEPS,2)
#elif defined four_byte
      char_f(x,y,z) =nint(MIN + (f(x,y,z)-lmin)/(lmax-lmin)*STEPS*1d0,4)
#else
      char_f(x,y,z)= char(nint((f(x,y,z)-lmin)/(lmax-lmin)*STEPS)+MIN)
#endif

    enddo; enddo; enddo
  endif
  if (myproc == 0) write(unit2,"(E14.6,E14.6)") lmin,lmax

#ifdef double_byte
  call MPI_FILE_WRITE_AT_ALL(fh,offset,char_f,nx*ny*nz,MPI_INTEGER2,&
                             mpi_status,mpi_err)
#elif defined four_byte
  call MPI_FILE_WRITE_AT_ALL(fh,offset,char_f,nx*ny*nz,MPI_INTEGER4,&
                             mpi_status,mpi_err)
#else
  call MPI_FILE_WRITE_AT_ALL(fh,offset,char_f,nx*ny*nz,MPI_CHARACTER,&
                             mpi_status,mpi_err)
#endif

! Not necessary according to Johnathan Carter at NERSC
!  call MPI_Barrier(MPI_COMM_WORLD,mpi_err)

  call stop_timer(t_movie,n_movie)
  return
End Subroutine volume_z


!------------------------------------------------------------------------------
!                          support routine: writeline
!------------------------------------------------------------------------------

Module movie_io
  Integer, Dimension(99) :: rec_ctr
End Module movie_io

Subroutine writeline(unit,tmp,nn)

  Use movie_io

  Implicit None

  Integer :: x,unit,outh,outl,nn
  Integer, Dimension(nn) :: tmp
#ifdef double_byte
  Character, Dimension(2*nn) :: ctmp
#else
  Character, Dimension(nn) :: ctmp
#endif

  do x=1,nn
#ifndef double_byte
    ctmp(x) = char(tmp(x))
#else
    outh=abs(tmp(x)/256)
    outl=mod(tmp(x),256)
    if (outl<0) outh=255-outh
    if (outl==0 .and. tmp(x)<0) outh=256-outh
    ctmp(2*x-1) = char(outh)
    ctmp(2*x  ) = char(outl)
#endif
  enddo

  rec_ctr(unit) = rec_ctr(unit)+1
  write(unit,rec=rec_ctr(unit)) ctmp

  return
End Subroutine writeline


Subroutine reset_rec_ctr
  Use movie_io
  Implicit None

   rec_ctr = 0

End Subroutine reset_rec_ctr



