!******************************************************************************
! 3D particle code: movie output
! Andreas Zeiler, 1999
!
! LATEST CHANGE: May 3, 2001
!
!******************************************************************************

! Precision of Real Numbers
! default:

! Particles:


! box dimensions
! processors in each space directions



! grid points per processor (power of two in each direction highly recommended)
! nz must be power of two, nx and should be powers of two for multigrid
! if nz=1 set 1=1 (2D case)



! box dimensions




! physical and numerical parameters







!#define electrostatic


! initialization parameters
!#define extra_ran_seed 9245

! movie parameters


!#define four_byte



! other definitions: diagnostic and miscellaneous
! multigrid parameters







!#define mgverbose2
!#define alt_restrict_prolong




!#define GS_RB
!#define WCYCLE

! multiple species parameters
! The following parameters will only matter if mult_species is defined.
! The code is faster with mult_species commented out, so do not turn on
! unless necessary.
!#define mult_species
!------------------------------------------------------------------------------
! volume_z: x,y,z volume of one z level
!------------------------------------------------------------------------------

Subroutine volume_z(f,fh,unit2,offset)
! write xyz volume of one zlevel of processors
  Use pe_env
  Use timer
  Implicit None

  Integer :: unit2,fh,x,y,z
  Real(kind=8), Dimension(0:64 +1,0:64 +1,0:1 +1) :: f
  Integer(kind=MPI_OFFSET_KIND) :: offset


  Integer(kind=2), Dimension(64,64,1) :: char_f






  Real(kind=8) :: lmin, lmax
  Integer, Dimension(MPI_STATUS_SIZE) :: mpi_status
  Integer :: mpi_err

  call start_timer()
! calculate global minimum and maximum
  lmin = 1e20; lmax = -1e20
  do z=1,1; do y=1,64; do x=1,64
    lmin=min(lmin,f(x,y,z)); lmax=max(lmax,f(x,y,z))
  enddo; enddo; enddo
  lmax=totalmax(lmax); lmin=totalmin(lmin)

  if (abs(lmin-lmax) .lt. 1e-3) then

    char_f = int(0,2)







  else
    do z = 1,1; do y = 1,64; do x = 1,64


      char_f(x,y,z)= nint((f(x,y,z)-lmin)/(lmax-lmin)*65535,2)+(-32768)






    enddo; enddo; enddo
  endif
  if (myproc == 0) write(unit2,"(E14.6,E14.6)") lmin,lmax


  call MPI_FILE_WRITE_AT_ALL(fh,offset,char_f,64*64*1,MPI_INTEGER2,&
                             mpi_status,mpi_err)
! Not necessary according to Johnathan Carter at NERSC
! call MPI_Barrier(MPI_COMM_WORLD,mpi_err)

  call stop_timer(t_movie,n_movie)
  return
End Subroutine volume_z


!------------------------------------------------------------------------------
! support routine: writeline
!------------------------------------------------------------------------------

Module movie_io
  Integer, Dimension(99) :: rec_ctr
End Module movie_io

Subroutine writeline(unit,tmp,nn)

  Use movie_io

  Implicit None

  Integer :: x,unit,outh,outl,nn
  Integer, Dimension(nn) :: tmp

  Character, Dimension(2*nn) :: ctmp




  do x=1,nn



    outh=abs(tmp(x)/256)
    outl=mod(tmp(x),256)
    if (outl<0) outh=255-outh
    if (outl==0 .and. tmp(x)<0) outh=256-outh
    ctmp(2*x-1) = char(outh)
    ctmp(2*x ) = char(outl)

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
