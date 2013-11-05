!******************************************************************************
! 3D particle code: consistency check
! Andreas Zeiler, 1999
!
! LATEST CHANGE: July 13, 2001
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
Program consistency_check
! check consistency of parameter file
  Real :: tmp1,tmp2,tmp3
  Integer :: tmp4
  tmp1=64*8/25.6
  tmp2=64*4/12.8
  tmp3=1*1/1.
  if (tmp1/tmp2 .gt. 1.2 .or. tmp2/tmp1 .gt. 1.2) then
    write(6,*) '*************************************************'
    write(6,*) '*** resolutions in x and y differ substantially'
    write(6,*) '    presumably bad multigrid performance'
    write(6,*) '*************************************************'
  endif
  if (1 .ne.1 .or. 1 .ne.1) then
    if (tmp1/tmp3 .gt. 1.2 .or. tmp3/tmp1 .gt. 1.2) then
      write(6,*) '*************************************************'
      write(6,*) '*** resolutions in x and z differ substantially'
      write(6,*) '    presumably bad multigrid performance'
      write(6,*) '*************************************************'
    endif
    if (tmp2/tmp3 .gt. 1.2 .or. tmp3/tmp2 .gt. 1.2) then
      write(6,*) '*************************************************'
      write(6,*) '*** resolutions in y and z differ substantially'
      write(6,*) '    presumably bad multigrid performance'
      write(6,*) '*************************************************'
    endif
  endif


  if (0.2 .le. 1e-5) then
      write(6,*) '*************************************************'
      write(6,*) '*** to run without background density "n_0"'
      write(6,*) '    must be undefined'
      write(6,*) '*************************************************'
  endif

  tmp4=64
  do while(mod(tmp4,2)==0)
    tmp4=tmp4/2
  enddo
  if (tmp4 .ne. 1) then
    write(6,*) '*************************************************'
    write(6,*) '*** for best multigrid performance nx should be a power of 2'
    write(6,*) '*************************************************'
  endif
  tmp4=64
  do while(mod(tmp4,2)==0)
    tmp4=tmp4/2
  enddo
  if (tmp4 .ne. 1) then
    write(6,*) '*************************************************'
    write(6,*) '*** for best multigrid performance ny should be a power of 2'
    write(6,*) '*************************************************'
  endif
  tmp4=1
  do while(mod(tmp4,2)==0)
    tmp4=tmp4/2
  enddo
  if (tmp4 .ne. 1) then
    write(6,*) '*************************************************'
    write(6,*) '*** nz must be a power of 2'
    write(6,*) '*************************************************'
  endif
  write(6,*) '*************************************************'
  write(6,*) '*** Both movieout and n_movieout are defined.'
  write(6,*) '*** n_movieout is assumed to take precedence.'
  write(6,*) '*************************************************'



End Program consistency_check
