!******************************************************************************
! 3D particle code: main module
! Andreas Zeiler, 1999
!
! LATEST CHANGE: July 4, 2001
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
! assign unique number to each set of boundary conditions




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
  Real(kind=8) :: t_diag
  Real(kind=8) :: stoptime, presenttime
  Logical :: terminate=.false., printtag
  Integer :: mpi_err

!******************************************************************************
! 3D particle code: header file for 3-D movie output
! Andreas Zeiler, 2000
!
!******************************************************************************
! M. Shay: 7/14 or so/2004: Added output of ion currents.
! M. Shay: 7/28/2004: Fixed error: ion currents where opposite
! sign of what they were supposed to be.
! M. Shay: 9/14/2004: Added output of pressure.
! M. Swisdak: 4/2007: Added off-diagonal components, removed ion
! currents (for space), tidied, renamed file.
! M. Swisdak: 3/2011: Fixed double-byte output


! define variables that are needed for the movie generation

    Integer :: n_movie_offset



  Integer :: fileinfo,filetype,i_movie,moviecount
  Integer, Dimension(3) :: sizes,subsizes,starts
  Integer, Dimension(30) :: fh
  Integer(kind=MPI_OFFSET_KIND) :: disp,offset


  call init_pe_env()
  if (nprocs .ne. n_pes .and. myproc == 0) then
    write(6,*) '***** p3d: compiled for different number of PEs *****'
    call exitallpes()
  endif

! MS: Add call to intrinsic F90 procedure so we have a timestamp
! in the stdout file.
  if (myproc == 0) then
    call date_and_time(DATE=date,TIME=systemtime)
    write(6,*) 'Run began on ',date,' at time ',systemtime
  endif

! determine stop time according to start time and maximum allowed run time
  stoptime=MPI_Wtime()+5000*60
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
     write(6,*) '     grid points nx = ',64
     write(6,*) '     grid points ny = ',64
     write(6,*) '     grid points nz = ',1
     write(6,*) '     processors pex = ',8
     write(6,*) '     processors pey = ',4
     write(6,*) '     processors pez = ',1
     write(6,*) '     edge length lx = ',25.6
     write(6,*) '     edge length ly = ',12.8
     write(6,*) '     edge length lz = ',1.
     write(6,*) '     c_2 = ',400.
     write(6,*) '     m_e = ',0.04
     write(6,*) '     dt = ',0.002
     write(6,*) '     substeps = ',1




     write(6,*) '     two-byte movie output'
     write(6,*) '     subtract average charge'





     write(6,*) '     relativistic simulation'

     write(6,*) '  boundary conditions:'





     write(6,*) '       gem_3d'



     write(6,*) '  multigrid parameters:'
     write(6,*) '       nu1 = ',4
     write(6,*) '       nu2 = ',4
     write(6,*) '       nu3 = ',20
     write(6,*) '       eps = ',1e-3




     write(6,*) '       SOR at coarsest grid'


     write(6,*) '       miniter =',4


     write(6,*) '       smoother: Jacobi'
     write(6,*) '       V-CYCLE'



     write(6,*) '       skip_poisson =', 10
     write(6,*) '  default precision       = ',8
     write(6,*) '  precision for particles = ',4
     write(6,*) '********** parameters **********'
     write(6,"(A)") ' ENERGY: Total, EM, Kinetic'
     write(6,*)
  endif
  call flush(6)

! Determine if particles are being tracked. If they are, put their
! tags in the array poi. If not, set poi=0.
  call track_pois()

! read start-up file
  call input(filecount,.true.)

  call partsort(rvi,np_i)
  call partsort(rve,np_e)

! print load balance statistics
  call load_balance()
  t_diag=t+1.
! initialize e2,b2
  do z=1,1; do y=1,64; do x=1,64
    b2x(x,y,z)=b1x(x,y,z); b2y(x,y,z)=b1y(x,y,z); b2z(x,y,z)=b1z(x,y,z)
    e2x(x,y,z)=e1x(x,y,z); e2y(x,y,z)=e1y(x,y,z); e2z(x,y,z)=e1z(x,y,z)
  enddo; enddo; enddo
! initialize rho,j
  call calc_rho(rvi,np_i,real(+1.,8),.true.)
  call calc_rho(rve,np_e,real(-1.,8),.false.)

  call subtract_average(rho)


  call smooth_rho(rho,rho)


  call calc_j(rvi,np_i,real(+1.,8),.true.)
  call calc_j(rve,np_e,real(-1.,8),.false.)
! NEW: If J is smoothed here, B must be smoothed below.

! call smooth_j(jx,jy,jz,jx,jy,jz)
  call smooth_j(curden(1,:,:,:),curden(2,:,:,:),curden(3,:,:,:),&
       curden(1,:,:,:),curden(2,:,:,:),curden(3,:,:,:))


! fix divergence of b and e
! MS: Changed .true. to .false. The idea is that if div(B) is not
! zero at t=0, this hack will not help. Keeping it true also means
! that on re-starts the magnetic field gets a random jostle so that
! othersie identical runs, one with a restart and one without, will
! diverge.
  call divergence(e1x,e1y,e1z,b1x,b1y,b1z,.false.)
! NEW: B must be smoothed initially to keep j = curl(B). If not done
! a light wave is launched in the system.

  call smooth_b(b1x,b1y,b1z,b1x,b1y,b1z)
  call smooth_b(b2x,b2y,b2z,b2x,b2y,b2z)


! intialize movie files, write first frames

!******************************************************************************
! 3D particle code: header file for 3-D movie output
! Andreas Zeiler, 2000
!
!******************************************************************************
! M. Shay: 7/14 or so/2004: Added output of ion currents.
! M. Shay: 7/28/2004: Fixed error: ion currents where opposite
! sign of what they were supposed to be.
! M. Shay: 9/14/2004: Added output of pressure.
! M. Swisdak: 4/2007: Added off-diagonal components, removed ion
! currents (for space), tidied, renamed file.
! M. Swisdak: 3/2011: Fixed double-byte output
! open movie files

  if(myproc == 0) then
    open(unit=10,file='log',action='write',form='formatted')
  endif

! Initialize movie counter
  moviecount=0

! Define three arrays so that MPI can create the correct movie template.
  sizes = (/ 8*64,4*64,1*1 /)
  subsizes=(/ 64,64,1 /)
  starts=(/my_pex*64,my_pey*64,my_pez*1/)


    call MPI_TYPE_CREATE_SUBARRAY(3,sizes,subsizes,starts,MPI_ORDER_FORTRAN, &
    MPI_INTEGER2,filetype,mpi_err)
  call MPI_TYPE_COMMIT(filetype,mpi_err)
  call MPI_INFO_CREATE(fileinfo,mpi_err)

  call MPI_FILE_OPEN(MPI_COMM_WORLD,'rho',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(1),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'jx',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(2),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'jy',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(3),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'jz',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(4),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'bx',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(5),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'by',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(6),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'bz',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(7),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'ex',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(8),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'ey',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(9),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'ez',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(10),mpi_err)

! Electron movies
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'ne',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(11),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'jex',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(12),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'jey',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(13),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'jez',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(14),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'pexx',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(15),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'peyy',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(16),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'pezz',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(17),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'pexy',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(18),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'peyz',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(19),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'pexz',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(20),mpi_err)

! Ion movies
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'ni',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(21),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'jix',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(22),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'jiy',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(23),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'jiz',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(24),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'pixx',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(25),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'piyy',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(26),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'pizz',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(27),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'pixy',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(28),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'piyz',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(29),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'pixz',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
       fileinfo,fh(30),mpi_err)

! Added at the recommendation of NERSCs Jonathan Carter
  disp = sizes(1)*sizes(2)*sizes(3)
  do i_movie = 1,30
    call MPI_FILE_PREALLOCATE(fh(i_movie), disp, mpi_err)
  end do

! The displacement must be of the type specified in the header.
  disp = 0
! Apply the template to each movie file.
  do i_movie = 1,30

      call MPI_FILE_SET_VIEW(fh(i_movie),disp,MPI_INTEGER2,filetype,&
      'native',fileinfo,mpi_err)







  enddo

! initialize movie timer

    n_movie_offset = mod( nint(abs(t)/abs(0.002)),2 )

  if (t .eq. 0.) then

!******************************************************************************
! 3D particle code: header file for 3-D movie output
! Andreas Zeiler, 2000
!
!******************************************************************************
! M. Shay: 7/14 or so/2004: Added output of ion currents.
! M. Shay: 7/28/2004: Fixed error: ion currents where opposite
! sign of what they were supposed to be.
! M. Shay: 9/14/2004: Added output of pressure.
! M. Swisdak: 4/2007: Added off-diagonal components, removed ion
! currents (for space), tidied, renamed file.
! M. Swisdak: 3/2011: Fixed double-byte output
! write to movie files

    if ( mod( n+n_movie_offset ,2) == 0) then




! offset advances the file pointer for each timestep.
    offset = 64*64*1*moviecount
    moviecount=moviecount+1

    if (myproc==0) write(6,*) 'movie output, t=',t
    call calc_rho(rvi,np_i,real(1.,8),.true.)
    call calc_rho(rve,np_e,real(-1.,8),.false.)

    call volume_z(rho,fh(1),10,offset)
    call volume_z(curden(1,:,:,:),fh(2),10,offset)
    call volume_z(curden(2,:,:,:),fh(3),10,offset)
    call volume_z(curden(3,:,:,:),fh(4),10,offset)
    call volume_z(b1x,fh(5),10,offset)
    call volume_z(b1y,fh(6),10,offset)
    call volume_z(b1z,fh(7),10,offset)
    call volume_z(e1x,fh(8),10,offset)
    call volume_z(e1y,fh(9),10,offset)
    call volume_z(e1z,fh(10),10,offset)

! Electron data
    call calc_rho(rve,np_e,real(-1.,8),.true.)
    call calc_j(rve,np_e,real(-1.,8),.true.)
    call calc_p(rve,np_e,real(-0.04,8),.true.,.false.)
! Actually the absolute value of the charge density.
    call volume_z(-rho,fh(11),10,offset)
    call volume_z(curden(1,:,:,:),fh(12),10,offset)
    call volume_z(curden(2,:,:,:),fh(13),10,offset)
    call volume_z(curden(3,:,:,:),fh(14),10,offset)
    call volume_z(pressure(1,:,:,:),fh(15),10,offset)
    call volume_z(pressure(2,:,:,:),fh(16),10,offset)
    call volume_z(pressure(3,:,:,:),fh(17),10,offset)
    call volume_z(pressure(4,:,:,:),fh(18),10,offset)
    call volume_z(pressure(5,:,:,:),fh(19),10,offset)
    call volume_z(pressure(6,:,:,:),fh(20),10,offset)

! Ion data
    call calc_rho(rvi,np_i,real(+1.,8),.true.)
    call calc_j(rvi,np_i,real(+1.,8),.true.)
    call calc_p(rvi,np_i,real(1.,8),.true.,.false.)
    call volume_z(rho,fh(21),10,offset)
    call volume_z(curden(1,:,:,:),fh(22),10,offset)
    call volume_z(curden(2,:,:,:),fh(23),10,offset)
    call volume_z(curden(3,:,:,:),fh(24),10,offset)
    call volume_z(pressure(1,:,:,:),fh(25),10,offset)
    call volume_z(pressure(2,:,:,:),fh(26),10,offset)
    call volume_z(pressure(3,:,:,:),fh(27),10,offset)
    call volume_z(pressure(4,:,:,:),fh(28),10,offset)
    call volume_z(pressure(5,:,:,:),fh(29),10,offset)
    call volume_z(pressure(6,:,:,:),fh(30),10,offset)

! Reload current for stepping forward fields
    call calc_j(rvi,np_i,real(+1.,8),.true.)
    call calc_j(rve,np_e,real(-1.,8),.false.)

      call smooth_j(curden(1,:,:,:),curden(2,:,:,:),curden(3,:,:,:), &
  curden(1,:,:,:), curden(2,:,:,:),curden(3,:,:,:))


! An XLF routine that flushes the I/O buffer. This way on a code crash
! the log file still has something useful in it.
    call flush(10)





  endif

  endif

! main loop
  call init_timer()
  do n=1,nsteps
    if(mod(n,10)==0) call energy()


    do i=1,1
      call stepfield()
    enddo


    printtag = .false.

    call stepx(rvi,np_i,printtag)
    if(mod(n,10)==0) call partsort(rvi,np_i)

    call stepx(rve,np_e,printtag)
    if(mod(n,10)==0) call partsort(rve,np_e)

    if (mod(n,10)==0) then
      call calc_rho(rvi,np_i,real(+1.,8),.true.)
      call calc_rho(rve,np_e,real(-1.,8),.false.)

      call subtract_average(rho)


     call smooth_rho(rho,rho)

     call divergence(e1x,e1y,e1z,b1x,b1y,b1z,.false.)
    endif

    if (mod(n,2)== 0) printtag = .true.

    call stepv(rvi,np_i,real(1.,8))
    call stepx(rvi,np_i,printtag)

    call stepv(rve,np_e,real(-0.04,8))
    call stepx(rve,np_e,printtag)


    call calc_j(rvi,np_i,real(+1.,8),.true.)
    call calc_j(rve,np_e,real(-1.,8),.false.)

! call smooth_j(jx,jy,jz,jx,jy,jz)
     call smooth_j(curden(1,:,:,:),curden(2,:,:,:),curden(3,:,:,:), &
        curden(1,:,:,:),curden(2,:,:,:),curden(3,:,:,:))

    do i=1,1
     call stepfield()
   enddo


    t=t+(0.002)

! Print out information (found in subroutine stepx) about particles of
! interest).
    if (printtag == .true. .and. poi(1) .ne. 0) then
      call mpi_allreduce(part_data,p_data,size(part_data),mpi_real,mpi_sum, &
                          mpi_comm_world,mpi_err)
      call print_particles()
      part_data(:,:) = 0.
    endif


!******************************************************************************
! 3D particle code: header file for 3-D movie output
! Andreas Zeiler, 2000
!
!******************************************************************************
! M. Shay: 7/14 or so/2004: Added output of ion currents.
! M. Shay: 7/28/2004: Fixed error: ion currents where opposite
! sign of what they were supposed to be.
! M. Shay: 9/14/2004: Added output of pressure.
! M. Swisdak: 4/2007: Added off-diagonal components, removed ion
! currents (for space), tidied, renamed file.
! M. Swisdak: 3/2011: Fixed double-byte output
! write to movie files

    if ( mod( n+n_movie_offset ,2) == 0) then




! offset advances the file pointer for each timestep.
    offset = 64*64*1*moviecount
    moviecount=moviecount+1

    if (myproc==0) write(6,*) 'movie output, t=',t
    call calc_rho(rvi,np_i,real(1.,8),.true.)
    call calc_rho(rve,np_e,real(-1.,8),.false.)

    call volume_z(rho,fh(1),10,offset)
    call volume_z(curden(1,:,:,:),fh(2),10,offset)
    call volume_z(curden(2,:,:,:),fh(3),10,offset)
    call volume_z(curden(3,:,:,:),fh(4),10,offset)
    call volume_z(b1x,fh(5),10,offset)
    call volume_z(b1y,fh(6),10,offset)
    call volume_z(b1z,fh(7),10,offset)
    call volume_z(e1x,fh(8),10,offset)
    call volume_z(e1y,fh(9),10,offset)
    call volume_z(e1z,fh(10),10,offset)

! Electron data
    call calc_rho(rve,np_e,real(-1.,8),.true.)
    call calc_j(rve,np_e,real(-1.,8),.true.)
    call calc_p(rve,np_e,real(-0.04,8),.true.,.false.)
! Actually the absolute value of the charge density.
    call volume_z(-rho,fh(11),10,offset)
    call volume_z(curden(1,:,:,:),fh(12),10,offset)
    call volume_z(curden(2,:,:,:),fh(13),10,offset)
    call volume_z(curden(3,:,:,:),fh(14),10,offset)
    call volume_z(pressure(1,:,:,:),fh(15),10,offset)
    call volume_z(pressure(2,:,:,:),fh(16),10,offset)
    call volume_z(pressure(3,:,:,:),fh(17),10,offset)
    call volume_z(pressure(4,:,:,:),fh(18),10,offset)
    call volume_z(pressure(5,:,:,:),fh(19),10,offset)
    call volume_z(pressure(6,:,:,:),fh(20),10,offset)

! Ion data
    call calc_rho(rvi,np_i,real(+1.,8),.true.)
    call calc_j(rvi,np_i,real(+1.,8),.true.)
    call calc_p(rvi,np_i,real(1.,8),.true.,.false.)
    call volume_z(rho,fh(21),10,offset)
    call volume_z(curden(1,:,:,:),fh(22),10,offset)
    call volume_z(curden(2,:,:,:),fh(23),10,offset)
    call volume_z(curden(3,:,:,:),fh(24),10,offset)
    call volume_z(pressure(1,:,:,:),fh(25),10,offset)
    call volume_z(pressure(2,:,:,:),fh(26),10,offset)
    call volume_z(pressure(3,:,:,:),fh(27),10,offset)
    call volume_z(pressure(4,:,:,:),fh(28),10,offset)
    call volume_z(pressure(5,:,:,:),fh(29),10,offset)
    call volume_z(pressure(6,:,:,:),fh(30),10,offset)

! Reload current for stepping forward fields
    call calc_j(rvi,np_i,real(+1.,8),.true.)
    call calc_j(rve,np_e,real(-1.,8),.false.)

      call smooth_j(curden(1,:,:,:),curden(2,:,:,:),curden(3,:,:,:), &
  curden(1,:,:,:), curden(2,:,:,:),curden(3,:,:,:))


! An XLF routine that flushes the I/O buffer. This way on a code crash
! the log file still has something useful in it.
    call flush(10)





  endif


    if (t > t_diag) then
! print load balance statistics
      call load_balance()
      t_diag=t+1.
    endif

! check, if time limit reached
    presenttime=MPI_Wtime()
    call MPI_Bcast(presenttime,1,mpi_drk,0,MPI_COMM_WORLD,mpi_err)
    if (presenttime .ge. stoptime) then
      if (myproc == 0) write (6,*) 'time limit reached, save data'
      terminate=.true.
    endif

    if (terminate) exit
  enddo

! write output file
  filecount=filecount+1
  call output(filecount,.true.)
! close movie-files

!******************************************************************************
! 3D particle code: header file for 3-D movie output
! Andreas Zeiler, 2000
!
!******************************************************************************
! M. Shay: 7/14 or so/2004: Added output of ion currents.
! M. Shay: 7/28/2004: Fixed error: ion currents where opposite
! sign of what they were supposed to be.
! M. Shay: 9/14/2004: Added output of pressure.
! M. Swisdak: 4/2007: Added off-diagonal components, removed ion
! currents (for space), tidied, renamed file.
! M. Swisdak: 3/2011: Fixed double-byte output
! close movie files
  if (myproc == 0) close(10)

  do i_movie = 1,30
    call MPI_FILE_CLOSE(fh(i_movie),mpi_err)
  enddo


  call read_timer()
  call MPI_Finalize(mpi_err)
End Program p3d

!-----------------------------------------------------------------------------

Subroutine our_getarg(num,buf)

  Implicit none
  Integer num
  Character*(*) buf




  buf = ' '
  call getarg(num,buf)

End Subroutine our_getarg
