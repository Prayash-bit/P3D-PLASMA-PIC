!******************************************************************************
!                      3D particle code: main module
!                           Andreas Zeiler, 1999
!
!                        LATEST CHANGE: July 4, 2001
!
!******************************************************************************

#include "param"
#ifndef skip_poisson
#define skip_poisson 1
#endif
#ifndef GS_LEX
#ifndef GS_RB
#ifndef JACOBI
#define JACOBI
#endif
#endif
#endif
#ifndef steps_per_energy_out
#define steps_per_energy_out 1
#endif
#ifndef steps_per_partsort
#define steps_per_partsort 10
#endif
#ifndef steps_per_tagout
#define steps_per_tagout 10
#endif

! assign unique number to each set of boundary conditions
#define periodic 0
#define gem_reconnection 1
#define gem_3d 2

Program p3d
  Use pe_env
  Use partfield
  Use timer
  Use track_particles
  Implicit none

  Integer :: n,nsteps,i,filecount,x,y,z,pe
  Character*16 :: buf
  Character(8) :: date
  Character(10) :: systemtime
  Real(kind=drk) :: t_diag
  Real(kind=drk) :: stoptime, presenttime
  Logical :: terminate=.false., printtag
  Integer :: mpi_err
#define movie_variables
#include movie_header
#undef movie_variables

  call init_pe_env()
  if (nprocs .ne. n_pes .and. myproc == 0) then
    write(6,*) '***** p3d: compiled for different number of PEs *****'
    call exitallpes()
  endif

! MS: Add call to intrinsic F90 procedure so we have a timestamp in
! the stdout file.  Also indicate the version of the code (in the
! master branch) that provided the base structure.
  if (myproc == 0) then
    call date_and_time(DATE=date,TIME=systemtime)
    write(6,*) 'Run began on ',date,' at time ',systemtime
    write(6,*) 'Code for this run originated from development branch v3.1.0.'
    write(6,*) '(But may have been since modified by the user.)'
  endif

! determine stop time according to start time and maximum allowed run time
  stoptime=MPI_Wtime()+maxruntime*60
  call MPI_Bcast(stoptime,1,mpi_drk,0,MPI_COMM_WORLD,mpi_err)
! read number of start-up file
  call our_getarg(1,buf)
  if (buf == ' ') then
     filecount = 0
  else
     read (buf,*) filecount
  endif
! read number of time steps
  call our_getarg(2,buf)
  if (buf == ' ') then
     nsteps = 1
  else
     read (buf,*) nsteps
  endif

! write parameters to log-file
  if (myproc==0) then
     write(6,*) '**********    p3d     **********'
     write(6,*) '********** parameters **********'
     write(6,*) '     grid points nx = ',nx
     write(6,*) '     grid points ny = ',ny
     write(6,*) '     grid points nz = ',nz
     write(6,*) '     processors pex = ',pex
     write(6,*) '     processors pey = ',pey
     write(6,*) '     processors pez = ',pez
     write(6,*) '     edge length lx = ',lx
     write(6,*) '     edge length ly = ',ly
     write(6,*) '     edge length lz = ',lz
     write(6,*) '     c_2 = ',c_2
     write(6,*) '     m_e = ',m_e
     write(6,*) '     dt = ',dt
     write(6,*) '     substeps = ',substeps
#ifdef fourth_order
     write(6,*) '     fourth order operators'
#endif
#ifdef double_byte
     write(6,*) '     two-byte movie output'
#endif
#ifdef four_byte
     write(6,*) '     four-byte movie output'
#endif
#ifdef stat_ions
     write(6,*) '     stationary ions'
#endif
#ifdef subtract_average_rho
     write(6,*) '     subtract average charge'
#endif
#ifdef electrostatic
     write(6,*) '     electrostatic simulation'
#endif
#ifdef relativistic
     write(6,*) '     relativistic simulation'
#endif
     write(6,*) '  boundary conditions:'
#if (boundary_condition == periodic)
     write(6,*) '       periodic'
#elif (boundary_condition == gem_reconnection)
     write(6,*) '       gem_reconnection'
#elif (boundary_condition == gem_3d)
     write(6,*) '       gem_3d'
#else
  we never should get here
#endif
#ifdef no_poisson
     write(6,*) '  No multigrid'
#else
     write(6,*) '  multigrid parameters:'
     write(6,*) '       nu1 = ',nu1
     write(6,*) '       nu2 = ',nu2
     write(6,*) '       nu3 = ',nu3
     write(6,*) '       eps = ',eps
#ifdef alt_restrict_prolong
     write(6,*) '       alt_restrict_prolong'
#endif
#ifdef coarsegrid_sor
     write(6,*) '       SOR at coarsest grid'
#endif
#ifdef miniter
     write(6,*) '       miniter =',miniter
#endif
#ifdef JACOBI
     write(6,*) '       smoother: Jacobi'
#endif
#ifdef GS_LEX
     write(6,*) '       smoother: GS_LEX'
#endif
#ifdef GS_RB
     write(6,*) '       smoother: GS_RB'
#endif
#ifndef WCYCLE
     write(6,*) '       V-CYCLE'
#else
     write(6,*) '       W-CYCLE'
#endif
     write(6,*) '       skip_poisson =', skip_poisson
#endif
     write(6,*) '  default precision       = ',drk
     write(6,*) '  precision for particles = ',prk
#ifdef mult_species
     write(6,*) '     qi2 =',qi2
     write(6,*) '     massi2 =',massi2
#endif
     write(6,*) '********** parameters **********'
  endif
  call flush(6)

! Determine if particles are being tracked.  If they are, put their
! tags in the array poi.  If not, set poi=0.
  call track_pois()
! read start-up file
  call input(filecount,.true.)

! MS: Initial time should be read from dump files, but if the variable
! T (e.g., for temperature) was set in the init routine there is the
! potential for confusion.
  if (filecount .eq. 0) then
    t = 0.
  endif

! MS: Move timer initialization to here (rather than start of main
! loop) to get more accurate measurement.
  call init_timer()

! Sort particles.
  call partsort(rvi,np_i)
  call partsort(rve,np_e)

! print energy and load balance statistics
  if (myproc==0) then 
     write(6,"(A)") 'ENERGY: Total, EM, Ion, Electron'
  endif
  call energy()
  call load_balance()
  t_diag=t+diagout

  ! initialize rho
  call calc_rho(rvi,np_i,1,1,.true.)
#ifdef mult_species
  call calc_rho(rvi,np_i,qi2,massi2,.false.)
!    call calc_rho(rvi,np_i,qi3,massi3,.false.)
#endif
  call calc_rho(rve,np_e,-1,1,.false.)
#ifdef subtract_average_rho
  call subtract_average(rho)
#endif
#ifdef smooth_e_j_rho
  call smooth_rho(rho,rho)
#endif

  ! initialize j
#ifndef electrostatic
  call calc_j(rvi,np_i,1,1,.true.)
#ifdef mult_species
  call calc_j(rvi,np_i,qi2,massi2,.false.)
!    call calc_j(rvi,np_i,qi3,massi3,.false.)
#endif
  call calc_j(rve,np_e,-1,1,.false.)
! NEW: If J is smoothed here, B must be smoothed below.
#ifdef smooth_e_j_rho
  call smooth_j(curden(:,:,:,1),curden(:,:,:,2),curden(:,:,:,3),&
       curden(:,:,:,1),curden(:,:,:,2),curden(:,:,:,3))
#endif
#endif

! initialize e2,b2.  First set to e1,b1 and then step back dt/2
  do z=1,nz; do y=1,ny; do x=1,nx
    b2x(x,y,z)=b1x(x,y,z); b2y(x,y,z)=b1y(x,y,z); b2z(x,y,z)=b1z(x,y,z)
    e2x(x,y,z)=e1x(x,y,z); e2y(x,y,z)=e1y(x,y,z); e2z(x,y,z)=e1z(x,y,z)
  enddo; enddo; enddo
#ifndef electrostatic
  do i=1,substeps 
    call stepfieldback()
  enddo
#endif
  
#ifndef no_poisson
! fix divergence of b and e
! MS: Changed .true. to .false.  The idea is that if div(B) is not
! zero at t=0, this hack will not help.  Keeping it true also means
! that on re-starts the magnetic field gets a random jostle so that
! otherwise identical runs, one with a restart and one without, will
! diverge.
  call divergence(e1x,e1y,e1z,b1x,b1y,b1z,.false.)
#endif

! NEW: B must be smoothed initially to keep j = curl(B).  If not done
! a light wave is launched in the system.
#ifdef smooth_e_j_rho
  if (filecount .eq. 0) then
    call smooth_b(b1x,b1y,b1z,b1x,b1y,b1z)
    call smooth_b(b2x,b2y,b2z,b2x,b2y,b2z)
  endif
#endif

! intialize movie files, write first frames
#define movie_open
#include movie_header
#undef movie_open
 if (filecount .eq. 0) then
#define movie_write
#include movie_header
#undef movie_write
  endif


  
! **** MAIN LOOP ****
  do n=1,nsteps
    if(mod(n,steps_per_energy_out)==0) call energy()

#ifndef electrostatic
    do i=1,substeps 
      call stepfield()
! MS: See maxwell.M for the code.  The alt version is conceptually simpler,
! but has less of a track record.
!      call stepfieldalt_1()
    enddo
#endif

    printtag = .false.
#ifndef stat_ions
    call stepx(rvi,np_i,printtag)
    if(mod(n,steps_per_partsort)==0) call partsort(rvi,np_i)
#endif
    call stepx(rve,np_e,printtag)
    if(mod(n,steps_per_partsort)==0) call partsort(rve,np_e)

#ifndef no_poisson
    if (mod(n,skip_poisson)==0) then
      call calc_rho(rvi,np_i,1,1,.true.)
#ifdef mult_species
      call calc_rho(rvi,np_i,qi2,massi2,.false.)
!      call calc_rho(rvi,np_i,qi3,massi3,.false.)
#endif
      call calc_rho(rve,np_e,-1,1,.false.)
#ifdef subtract_average_rho
      call subtract_average(rho)
#endif
#ifdef smooth_e_j_rho
     call smooth_rho(rho,rho)
#endif
     call divergence(e1x,e1y,e1z,b1x,b1y,b1z,.false.)
    endif
#endif

    if (mod(n,steps_per_tagout)== 0) printtag = .true.

#ifndef stat_ions
    call stepv(rvi,np_i)
    call stepx(rvi,np_i,printtag)
#endif
    call stepv(rve,np_e)
    call stepx(rve,np_e,printtag)

#ifndef electrostatic
    call calc_j(rvi,np_i,1,1,.true.)
  #ifdef mult_species
    call calc_j(rvi,np_i,qi2,massi2,.false.)
!        call calc_j(rvi,np_i,qi3,massi3,.false.)
  #endif
    call calc_j(rve,np_e,-1,1,.false.)
  #ifdef smooth_e_j_rho
    call smooth_j(curden(:,:,:,1),curden(:,:,:,2),curden(:,:,:,3), &
     	  curden(:,:,:,1),curden(:,:,:,2),curden(:,:,:,3))
  #endif

    do i=1,substeps 
     call stepfield()
! MS: See maxwell.M for the code.  The alt version is conceptually simpler,
! but has less of a track record.
!     call stepfieldalt_2()
    enddo
#endif

    t=t+(dt)

! Print out information (found in subroutine stepx) about particles of
! interest.
    if (poi(1) .ne. 0 .and. printtag .eqv. .true.) then
      call mpi_reduce(part_data,p_data,size(part_data),mpi_prk,mpi_sum, &
                          0,mpi_comm_world,mpi_err)
      call print_particles()
      part_data(:,:) = 0.
    endif

#define movie_write
#include movie_header
#undef movie_write

    if (t > t_diag) then
! print load balance statistics
      call load_balance()
      t_diag=t+diagout
    endif

! check if time limit reached
    presenttime=MPI_Wtime()
    call MPI_Bcast(presenttime,1,mpi_drk,0,MPI_COMM_WORLD,mpi_err)
    if (presenttime .ge. stoptime) then
      if (myproc == 0) write (6,*) 'time limit reached, save data'
      terminate=.true.
    endif

    if (terminate) exit
! **** END MAIN LOOP ****
  enddo

! write output file
  filecount=filecount+1
  call output(filecount,.true.)

  ! close movie files
#define movie_close
#include movie_header
#undef movie_close
  call read_timer()
  call MPI_Finalize(mpi_err)
End Program p3d

!-----------------------------------------------------------------------------

Subroutine our_getarg(num,buf)

  Implicit none
  Integer num
  Character*(*) buf
#ifdef CRAY
  Integer ilen, ierr
#endif

  buf = ' '

#ifdef CRAY
  call pxfgetarg(num,buf,ilen,ierr)
#endif
#ifdef AIX
  call getarg(num,buf)
#endif
#ifdef HITACHI
  call getarg(num+1,buf)
#endif
  call getarg(num,buf)

End Subroutine our_getarg
