!******************************************************************************
! 3D particle code: Multigrid-Solver
! Andreas Zeiler, 1999
! Marc Swisdak, 2004
!
! LATEST CHANGE: June 23, 2004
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
Module mgctrl
  Implicit none
  Real :: c1, c2,c3, normalize
  Logical :: use_sor
End Module mgctrl

!------------------------------------------------------------------------------
! call as poisson solver
!------------------------------------------------------------------------------

Subroutine poisson(f,b,converg)
! solve equation delt**2 f=b by multigrid iteration
! iteration stops when residual < converg and iters >= 4

  Use pe_env
  Use mgctrl
  Implicit None
  Real(kind=8), Dimension(0:64 +1,0:64 +1,0:1 +1) :: f,b
  Real(kind=8) :: converg

! set constants for Poisson equation
  c1=0; c2=1; c3=-1
! set normalization constant for residual

  normalize=64*8*64*4*1*1*400.



! switch-on successive overrelaxation

  use_sor=.true.



  call multigrid(f,b,converg,.false.)
End Subroutine poisson

!------------------------------------------------------------------------------
! call as helmholtz solver
!------------------------------------------------------------------------------

Subroutine helmholtz(f,b,converg,fixed_cycles)
! solve equation (1-de2*delt**2) f=b by multigrid iteration
! iteration stops when residual < converg and iters >= 4

  Use pe_env
  Use mgctrl
  Implicit None
  Real(kind=8), Dimension(0:64 +1,0:64 +1,0:1 +1) :: f,b
  Real(kind=8) :: converg
  Logical :: fixed_cycles

! set constants for Helmholtz equation
  c1=1; c2=1.; c3=1
! set normalization constant for residual

  normalize=64*8*64*4*1*1



! no successive overrelaxation in helmholtz case
  use_sor=.false.
  call multigrid(f,b,converg,fixed_cycles)
End Subroutine helmholtz

!------------------------------------------------------------------------------
! 3D-multigrid / main entry point
!------------------------------------------------------------------------------

Subroutine multigrid(f,b,converg,fixed_cycles)
! solve equation (c1-c2*delt**2) f=c3*b
! iteration stops when residual < converg and iters >= 4

  Use pe_env
  Implicit None
  Real(kind=8), Dimension(0:64 +1,0:64 +1,0:1 +1) :: f,b
  Real(kind=8) :: converg, res3d, res
  Integer :: iter,pe,x,y,z
  Logical :: fixed_cycles

! average charge must be zero, otherwise multigrid fails to converge
  if (fixed_cycles) then
    do iter=1,6
      if (1 .ge. 2) then
        call mg3d_0(f,b)
      else
        if (1 .eq. 1) exchange_z_boundary=.false.
        call mg3dxy_0(f,b)
        exchange_z_boundary=.true.
      endif
    enddo

    if (myproc == 0) write(6,*) 'multigrid: ',6,' iterations (fixed)'

  else
    res=res3d(f,b)



    iter=0
    do while (res .gt. converg .or. iter .lt. 4)
      if (iter .gt. 1000) then
        if (myproc == 0) write(6,*) '***** multigrid: failed to converge *****'
        call exitallpes()
      endif
      if (1 .ge. 2) then
        call mg3d_0(f,b)
      else
        if (1 .eq. 1) exchange_z_boundary=.false.
        call mg3dxy_0(f,b)
        exchange_z_boundary=.true.
      endif
      res=res3d(f,b)



      iter=iter+1
    enddo

    if (myproc == 0) write(6,*) 'multigrid: ',iter,' iterations'

  endif
  return
End Subroutine multigrid

!------------------------------------------------------------------------------
! 3D-multigrid hierarchy
!------------------------------------------------------------------------------

! preprocessor generates subroutine (level xx) for each grid level

! preprocessor command: expand operator into finite differences



! preprocessor command: generate subgrid at level xx
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: start generation of grid hierarchy;
! finest grid at level 0, coarsest grid at level 9

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 0
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_0(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**0+1,0:64/2**0+1,0:1/2**0+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**0+1,0:64/2**0+1,0:1/2**0+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(0+1)+1,0:64/2**(0+1)+1,0:1/2**(0+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**0, dy=12.8/(64*4)*2**0, &
      dz=1./(1*1)*2**0
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(0,0,f)
    do z=1,1/2**0; do y=1,64/2**0; do x=1,64/2**0
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**0; do y=1,64/2**0; do x=1,64/2**0
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**0,2)+mod(64/2**0,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(0,0,f)
    do z=1,1/2**0; do y=1,64/2**0; do x=1,64/2**0
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(0+1); do y=1,64/2**(0+1); do x=1,64/2**(0+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion

    if (1/2**(0+1) .ge. 2) then
      call mg3d_1(fc,bc)
    else
      call mg3dxy_1(fc,bc)
    endif
! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(0+1); do y=1,64/2**(0+1); do x=1,64/2**(0+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(0,0,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(0,0,f)
    do z=1,1/2**0; do y=1,64/2**0; do x=1,64/2**0
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**0; do y=1,64/2**0; do x=1,64/2**0
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_0
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 1
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_1(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**1+1,0:64/2**1+1,0:1/2**1+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**1+1,0:64/2**1+1,0:1/2**1+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(1+1)+1,0:64/2**(1+1)+1,0:1/2**(1+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**1, dy=12.8/(64*4)*2**1, &
      dz=1./(1*1)*2**1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(1,1,f)
    do z=1,1/2**1; do y=1,64/2**1; do x=1,64/2**1
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**1; do y=1,64/2**1; do x=1,64/2**1
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**1,2)+mod(64/2**1,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(1,1,f)
    do z=1,1/2**1; do y=1,64/2**1; do x=1,64/2**1
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(1+1); do y=1,64/2**(1+1); do x=1,64/2**(1+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion

    if (1/2**(1+1) .ge. 2) then
      call mg3d_2(fc,bc)
    else
      call mg3dxy_2(fc,bc)
    endif
! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(1+1); do y=1,64/2**(1+1); do x=1,64/2**(1+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(1,1,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(1,1,f)
    do z=1,1/2**1; do y=1,64/2**1; do x=1,64/2**1
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**1; do y=1,64/2**1; do x=1,64/2**1
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_1
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 2
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_2(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**2+1,0:64/2**2+1,0:1/2**2+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**2+1,0:64/2**2+1,0:1/2**2+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(2+1)+1,0:64/2**(2+1)+1,0:1/2**(2+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**2, dy=12.8/(64*4)*2**2, &
      dz=1./(1*1)*2**2
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(2,2,f)
    do z=1,1/2**2; do y=1,64/2**2; do x=1,64/2**2
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**2; do y=1,64/2**2; do x=1,64/2**2
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**2,2)+mod(64/2**2,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(2,2,f)
    do z=1,1/2**2; do y=1,64/2**2; do x=1,64/2**2
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(2+1); do y=1,64/2**(2+1); do x=1,64/2**(2+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion

    if (1/2**(2+1) .ge. 2) then
      call mg3d_3(fc,bc)
    else
      call mg3dxy_3(fc,bc)
    endif
! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(2+1); do y=1,64/2**(2+1); do x=1,64/2**(2+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(2,2,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(2,2,f)
    do z=1,1/2**2; do y=1,64/2**2; do x=1,64/2**2
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**2; do y=1,64/2**2; do x=1,64/2**2
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_2
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 3
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_3(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**3+1,0:64/2**3+1,0:1/2**3+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**3+1,0:64/2**3+1,0:1/2**3+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(3+1)+1,0:64/2**(3+1)+1,0:1/2**(3+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**3, dy=12.8/(64*4)*2**3, &
      dz=1./(1*1)*2**3
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(3,3,f)
    do z=1,1/2**3; do y=1,64/2**3; do x=1,64/2**3
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**3; do y=1,64/2**3; do x=1,64/2**3
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**3,2)+mod(64/2**3,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(3,3,f)
    do z=1,1/2**3; do y=1,64/2**3; do x=1,64/2**3
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(3+1); do y=1,64/2**(3+1); do x=1,64/2**(3+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion

    if (1/2**(3+1) .ge. 2) then
      call mg3d_4(fc,bc)
    else
      call mg3dxy_4(fc,bc)
    endif
! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(3+1); do y=1,64/2**(3+1); do x=1,64/2**(3+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(3,3,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(3,3,f)
    do z=1,1/2**3; do y=1,64/2**3; do x=1,64/2**3
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**3; do y=1,64/2**3; do x=1,64/2**3
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_3
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 4
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_4(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**4+1,0:64/2**4+1,0:1/2**4+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**4+1,0:64/2**4+1,0:1/2**4+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(4+1)+1,0:64/2**(4+1)+1,0:1/2**(4+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**4, dy=12.8/(64*4)*2**4, &
      dz=1./(1*1)*2**4
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(4,4,f)
    do z=1,1/2**4; do y=1,64/2**4; do x=1,64/2**4
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**4; do y=1,64/2**4; do x=1,64/2**4
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**4,2)+mod(64/2**4,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(4,4,f)
    do z=1,1/2**4; do y=1,64/2**4; do x=1,64/2**4
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(4+1); do y=1,64/2**(4+1); do x=1,64/2**(4+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion

    if (1/2**(4+1) .ge. 2) then
      call mg3d_5(fc,bc)
    else
      call mg3dxy_5(fc,bc)
    endif
! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(4+1); do y=1,64/2**(4+1); do x=1,64/2**(4+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(4,4,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(4,4,f)
    do z=1,1/2**4; do y=1,64/2**4; do x=1,64/2**4
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**4; do y=1,64/2**4; do x=1,64/2**4
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_4
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 5
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_5(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**5+1,0:64/2**5+1,0:1/2**5+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**5+1,0:64/2**5+1,0:1/2**5+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(5+1)+1,0:64/2**(5+1)+1,0:1/2**(5+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**5, dy=12.8/(64*4)*2**5, &
      dz=1./(1*1)*2**5
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(5,5,f)
    do z=1,1/2**5; do y=1,64/2**5; do x=1,64/2**5
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**5; do y=1,64/2**5; do x=1,64/2**5
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**5,2)+mod(64/2**5,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(5,5,f)
    do z=1,1/2**5; do y=1,64/2**5; do x=1,64/2**5
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(5+1); do y=1,64/2**(5+1); do x=1,64/2**(5+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion

    if (1/2**(5+1) .ge. 2) then
      call mg3d_6(fc,bc)
    else
      call mg3dxy_6(fc,bc)
    endif
! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(5+1); do y=1,64/2**(5+1); do x=1,64/2**(5+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(5,5,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(5,5,f)
    do z=1,1/2**5; do y=1,64/2**5; do x=1,64/2**5
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**5; do y=1,64/2**5; do x=1,64/2**5
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_5
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 6
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_6(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**6+1,0:64/2**6+1,0:1/2**6+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**6+1,0:64/2**6+1,0:1/2**6+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(6+1)+1,0:64/2**(6+1)+1,0:1/2**(6+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**6, dy=12.8/(64*4)*2**6, &
      dz=1./(1*1)*2**6
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(6,6,f)
    do z=1,1/2**6; do y=1,64/2**6; do x=1,64/2**6
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**6; do y=1,64/2**6; do x=1,64/2**6
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**6,2)+mod(64/2**6,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(6,6,f)
    do z=1,1/2**6; do y=1,64/2**6; do x=1,64/2**6
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(6+1); do y=1,64/2**(6+1); do x=1,64/2**(6+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion

    if (1/2**(6+1) .ge. 2) then
      call mg3d_7(fc,bc)
    else
      call mg3dxy_7(fc,bc)
    endif
! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(6+1); do y=1,64/2**(6+1); do x=1,64/2**(6+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(6,6,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(6,6,f)
    do z=1,1/2**6; do y=1,64/2**6; do x=1,64/2**6
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**6; do y=1,64/2**6; do x=1,64/2**6
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_6
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 7
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_7(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**7+1,0:64/2**7+1,0:1/2**7+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**7+1,0:64/2**7+1,0:1/2**7+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(7+1)+1,0:64/2**(7+1)+1,0:1/2**(7+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**7, dy=12.8/(64*4)*2**7, &
      dz=1./(1*1)*2**7
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(7,7,f)
    do z=1,1/2**7; do y=1,64/2**7; do x=1,64/2**7
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**7; do y=1,64/2**7; do x=1,64/2**7
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**7,2)+mod(64/2**7,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(7,7,f)
    do z=1,1/2**7; do y=1,64/2**7; do x=1,64/2**7
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(7+1); do y=1,64/2**(7+1); do x=1,64/2**(7+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion

    if (1/2**(7+1) .ge. 2) then
      call mg3d_8(fc,bc)
    else
      call mg3dxy_8(fc,bc)
    endif
! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(7+1); do y=1,64/2**(7+1); do x=1,64/2**(7+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(7,7,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(7,7,f)
    do z=1,1/2**7; do y=1,64/2**7; do x=1,64/2**7
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**7; do y=1,64/2**7; do x=1,64/2**7
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_7
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 8
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_8(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**8+1,0:64/2**8+1,0:1/2**8+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**8+1,0:64/2**8+1,0:1/2**8+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(8+1)+1,0:64/2**(8+1)+1,0:1/2**(8+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**8, dy=12.8/(64*4)*2**8, &
      dz=1./(1*1)*2**8
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(8,8,f)
    do z=1,1/2**8; do y=1,64/2**8; do x=1,64/2**8
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**8; do y=1,64/2**8; do x=1,64/2**8
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**8,2)+mod(64/2**8,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(8,8,f)
    do z=1,1/2**8; do y=1,64/2**8; do x=1,64/2**8
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(8+1); do y=1,64/2**(8+1); do x=1,64/2**(8+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion

    if (1/2**(8+1) .ge. 2) then
      call mg3d_9(fc,bc)
    else
      call mg3dxy_9(fc,bc)
    endif
! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(8+1); do y=1,64/2**(8+1); do x=1,64/2**(8+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(8,8,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(8,8,f)
    do z=1,1/2**8; do y=1,64/2**8; do x=1,64/2**8
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**8; do y=1,64/2**8; do x=1,64/2**8
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_8
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 9
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_9(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**9+1,0:64/2**9+1,0:1/2**9+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**9+1,0:64/2**9+1,0:1/2**9+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(9+1)+1,0:64/2**(9+1)+1,0:1/2**(9+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**9, dy=12.8/(64*4)*2**9, &
      dz=1./(1*1)*2**9
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(9,9,f)
    do z=1,1/2**9; do y=1,64/2**9; do x=1,64/2**9
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**9; do y=1,64/2**9; do x=1,64/2**9
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**9,2)+mod(64/2**9,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(9,9,f)
    do z=1,1/2**9; do y=1,64/2**9; do x=1,64/2**9
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(9+1); do y=1,64/2**(9+1); do x=1,64/2**(9+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion

    if (1/2**(9+1) .ge. 2) then
      call mg3d_10(fc,bc)
    else
      call mg3dxy_10(fc,bc)
    endif
! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(9+1); do y=1,64/2**(9+1); do x=1,64/2**(9+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(9,9,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(9,9,f)
    do z=1,1/2**9; do y=1,64/2**9; do x=1,64/2**9
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**9; do y=1,64/2**9; do x=1,64/2**9
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_9
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 10
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_10(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**10+1,0:64/2**10+1,0:1/2**10+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**10+1,0:64/2**10+1,0:1/2**10+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(10+1)+1,0:64/2**(10+1)+1,0:1/2**(10+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**10, dy=12.8/(64*4)*2**10, &
      dz=1./(1*1)*2**10
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(10,10,f)
    do z=1,1/2**10; do y=1,64/2**10; do x=1,64/2**10
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**10; do y=1,64/2**10; do x=1,64/2**10
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**10,2)+mod(64/2**10,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(10,10,f)
    do z=1,1/2**10; do y=1,64/2**10; do x=1,64/2**10
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(10+1); do y=1,64/2**(10+1); do x=1,64/2**(10+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion

    if (1/2**(10+1) .ge. 2) then
      call mg3d_11(fc,bc)
    else
      call mg3dxy_11(fc,bc)
    endif
! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(10+1); do y=1,64/2**(10+1); do x=1,64/2**(10+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(10,10,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(10,10,f)
    do z=1,1/2**10; do y=1,64/2**10; do x=1,64/2**10
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**10; do y=1,64/2**10; do x=1,64/2**10
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_10
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 11
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_11(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**11+1,0:64/2**11+1,0:1/2**11+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**11+1,0:64/2**11+1,0:1/2**11+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(11+1)+1,0:64/2**(11+1)+1,0:1/2**(11+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**11, dy=12.8/(64*4)*2**11, &
      dz=1./(1*1)*2**11
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(11,11,f)
    do z=1,1/2**11; do y=1,64/2**11; do x=1,64/2**11
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**11; do y=1,64/2**11; do x=1,64/2**11
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**11,2)+mod(64/2**11,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(11,11,f)
    do z=1,1/2**11; do y=1,64/2**11; do x=1,64/2**11
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(11+1); do y=1,64/2**(11+1); do x=1,64/2**(11+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion

    if (1/2**(11+1) .ge. 2) then
      call mg3d_12(fc,bc)
    else
      call mg3dxy_12(fc,bc)
    endif
! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(11+1); do y=1,64/2**(11+1); do x=1,64/2**(11+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(11,11,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(11,11,f)
    do z=1,1/2**11; do y=1,64/2**11; do x=1,64/2**11
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**11; do y=1,64/2**11; do x=1,64/2**11
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_11
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid / level 12
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3d_12(f,b)
! call if 1 >=2 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**12+1,0:64/2**12+1,0:1/2**12+1) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**12+1,0:64/2**12+1,0:1/2**12+1) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(12+1)+1,0:64/2**(12+1)+1,0:1/2**(12+1)+1) :: fc,bc
  Integer :: x,y,z,i,j,nu4
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**12, dy=12.8/(64*4)*2**12, &
      dz=1./(1*1)*2**12
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

   dtau=1./(c2*(4./dx**2+4./dy**2)+c1)





! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(12,12,f)
    do z=1,1/2**12; do y=1,64/2**12; do x=1,64/2**12
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**12; do y=1,64/2**12; do x=1,64/2**12
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**12,2)+mod(64/2**12,2) == 0) then
! restriction of defect (27 or 8 point stencil), guess for coarse grid solution
    call bound_phi(12,12,f)
    do z=1,1/2**12; do y=1,64/2**12; do x=1,64/2**12
      g(x,y,z)=-c3*(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
    enddo; enddo; enddo
    do z=1,1/2**(12+1); do y=1,64/2**(12+1); do x=1,64/2**(12+1)
      bc(x,y,z)=(g(2*x ,2*y ,2*z ) + g(2*x-1,2*y ,2*z ) +&
                 g(2*x ,2*y-1,2*z ) + g(2*x-1,2*y-1,2*z ) +&
                 g(2*x ,2*y ,2*z-1) + g(2*x-1,2*y ,2*z-1) +&
                 g(2*x ,2*y-1,2*z-1) + g(2*x-1,2*y-1,2*z-1))/8
      fc(x,y,z)=0.
    enddo; enddo; enddo

! multigrid recursion




! subtract prolongation (27 or 8 point stencil)
    do z=1,1/2**(12+1); do y=1,64/2**(12+1); do x=1,64/2**(12+1)
      f(2*x ,2*y ,2*z ) = f(2*x ,2*y ,2*z ) - fc(x,y,z)
      f(2*x-1,2*y ,2*z ) = f(2*x-1,2*y ,2*z ) - fc(x,y,z)
      f(2*x ,2*y-1,2*z ) = f(2*x ,2*y-1,2*z ) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z ) = f(2*x-1,2*y-1,2*z ) - fc(x,y,z)
      f(2*x ,2*y ,2*z-1) = f(2*x ,2*y ,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y ,2*z-1) = f(2*x-1,2*y ,2*z-1) - fc(x,y,z)
      f(2*x ,2*y-1,2*z-1) = f(2*x ,2*y-1,2*z-1) - fc(x,y,z)
      f(2*x-1,2*y-1,2*z-1) = f(2*x-1,2*y-1,2*z-1) - fc(x,y,z)
    enddo; enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(12,12,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(12,12,f)
    do z=1,1/2**12; do y=1,64/2**12; do x=1,64/2**12
      g(x,y,z)=c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z)
    enddo; enddo; enddo
    do z=1,1/2**12; do y=1,64/2**12; do x=1,64/2**12
      f(x,y,z)=f(x,y,z)+dtau*g(x,y,z)
    enddo; enddo; enddo
  enddo
  return
End Subroutine mg3d_12
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! proceed with quasi 2D algorithm when at coarsest level in z
!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! preprocessor command: generate subgrid at level xx, z at coarsest level (1=1)
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: start generation of grid hierarchy;
! finest grid at level 0, coarsest grid at level 9

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 0
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_0(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**0+1,0:64/2**0+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**0+1,0:64/2**0+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(0+1)+1,0:64/2**(0+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**0, dy=12.8/(64*4)*2**0, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(0,levelz,f)
    do y=1,64/2**0; do x=1,64/2**0
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**0; do x=1,64/2**0
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**0,2)+mod(64/2**0,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(0,levelz,f)
    do y=1,64/2**0; do x=1,64/2**0
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(0+1); do x=1,64/2**(0+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion
    call mg3dxy_1(fc,bc)



! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(0+1); do x=1,64/2**(0+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(0,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(0,levelz,f)
    do y=1,64/2**0; do x=1,64/2**0
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**0; do x=1,64/2**0
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_0
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 1
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_1(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**1+1,0:64/2**1+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**1+1,0:64/2**1+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(1+1)+1,0:64/2**(1+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**1, dy=12.8/(64*4)*2**1, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(1,levelz,f)
    do y=1,64/2**1; do x=1,64/2**1
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**1; do x=1,64/2**1
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**1,2)+mod(64/2**1,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(1,levelz,f)
    do y=1,64/2**1; do x=1,64/2**1
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(1+1); do x=1,64/2**(1+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion
    call mg3dxy_2(fc,bc)



! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(1+1); do x=1,64/2**(1+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(1,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(1,levelz,f)
    do y=1,64/2**1; do x=1,64/2**1
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**1; do x=1,64/2**1
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_1
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 2
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_2(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**2+1,0:64/2**2+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**2+1,0:64/2**2+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(2+1)+1,0:64/2**(2+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**2, dy=12.8/(64*4)*2**2, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(2,levelz,f)
    do y=1,64/2**2; do x=1,64/2**2
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**2; do x=1,64/2**2
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**2,2)+mod(64/2**2,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(2,levelz,f)
    do y=1,64/2**2; do x=1,64/2**2
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(2+1); do x=1,64/2**(2+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion
    call mg3dxy_3(fc,bc)



! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(2+1); do x=1,64/2**(2+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(2,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(2,levelz,f)
    do y=1,64/2**2; do x=1,64/2**2
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**2; do x=1,64/2**2
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_2
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 3
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_3(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**3+1,0:64/2**3+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**3+1,0:64/2**3+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(3+1)+1,0:64/2**(3+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**3, dy=12.8/(64*4)*2**3, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(3,levelz,f)
    do y=1,64/2**3; do x=1,64/2**3
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**3; do x=1,64/2**3
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**3,2)+mod(64/2**3,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(3,levelz,f)
    do y=1,64/2**3; do x=1,64/2**3
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(3+1); do x=1,64/2**(3+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion
    call mg3dxy_4(fc,bc)



! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(3+1); do x=1,64/2**(3+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(3,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(3,levelz,f)
    do y=1,64/2**3; do x=1,64/2**3
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**3; do x=1,64/2**3
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_3
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 4
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_4(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**4+1,0:64/2**4+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**4+1,0:64/2**4+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(4+1)+1,0:64/2**(4+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**4, dy=12.8/(64*4)*2**4, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(4,levelz,f)
    do y=1,64/2**4; do x=1,64/2**4
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**4; do x=1,64/2**4
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**4,2)+mod(64/2**4,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(4,levelz,f)
    do y=1,64/2**4; do x=1,64/2**4
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(4+1); do x=1,64/2**(4+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion
    call mg3dxy_5(fc,bc)



! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(4+1); do x=1,64/2**(4+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(4,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(4,levelz,f)
    do y=1,64/2**4; do x=1,64/2**4
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**4; do x=1,64/2**4
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_4
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 5
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_5(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**5+1,0:64/2**5+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**5+1,0:64/2**5+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(5+1)+1,0:64/2**(5+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**5, dy=12.8/(64*4)*2**5, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(5,levelz,f)
    do y=1,64/2**5; do x=1,64/2**5
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**5; do x=1,64/2**5
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**5,2)+mod(64/2**5,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(5,levelz,f)
    do y=1,64/2**5; do x=1,64/2**5
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(5+1); do x=1,64/2**(5+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion
    call mg3dxy_6(fc,bc)



! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(5+1); do x=1,64/2**(5+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(5,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(5,levelz,f)
    do y=1,64/2**5; do x=1,64/2**5
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**5; do x=1,64/2**5
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_5
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 6
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_6(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**6+1,0:64/2**6+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**6+1,0:64/2**6+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(6+1)+1,0:64/2**(6+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**6, dy=12.8/(64*4)*2**6, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(6,levelz,f)
    do y=1,64/2**6; do x=1,64/2**6
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**6; do x=1,64/2**6
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**6,2)+mod(64/2**6,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(6,levelz,f)
    do y=1,64/2**6; do x=1,64/2**6
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(6+1); do x=1,64/2**(6+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion
    call mg3dxy_7(fc,bc)



! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(6+1); do x=1,64/2**(6+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(6,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(6,levelz,f)
    do y=1,64/2**6; do x=1,64/2**6
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**6; do x=1,64/2**6
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_6
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 7
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_7(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**7+1,0:64/2**7+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**7+1,0:64/2**7+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(7+1)+1,0:64/2**(7+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**7, dy=12.8/(64*4)*2**7, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(7,levelz,f)
    do y=1,64/2**7; do x=1,64/2**7
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**7; do x=1,64/2**7
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**7,2)+mod(64/2**7,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(7,levelz,f)
    do y=1,64/2**7; do x=1,64/2**7
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(7+1); do x=1,64/2**(7+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion
    call mg3dxy_8(fc,bc)



! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(7+1); do x=1,64/2**(7+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(7,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(7,levelz,f)
    do y=1,64/2**7; do x=1,64/2**7
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**7; do x=1,64/2**7
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_7
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 8
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_8(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**8+1,0:64/2**8+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**8+1,0:64/2**8+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(8+1)+1,0:64/2**(8+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**8, dy=12.8/(64*4)*2**8, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(8,levelz,f)
    do y=1,64/2**8; do x=1,64/2**8
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**8; do x=1,64/2**8
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**8,2)+mod(64/2**8,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(8,levelz,f)
    do y=1,64/2**8; do x=1,64/2**8
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(8+1); do x=1,64/2**(8+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion
    call mg3dxy_9(fc,bc)



! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(8+1); do x=1,64/2**(8+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(8,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(8,levelz,f)
    do y=1,64/2**8; do x=1,64/2**8
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**8; do x=1,64/2**8
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_8
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 9
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_9(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**9+1,0:64/2**9+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**9+1,0:64/2**9+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(9+1)+1,0:64/2**(9+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**9, dy=12.8/(64*4)*2**9, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(9,levelz,f)
    do y=1,64/2**9; do x=1,64/2**9
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**9; do x=1,64/2**9
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**9,2)+mod(64/2**9,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(9,levelz,f)
    do y=1,64/2**9; do x=1,64/2**9
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(9+1); do x=1,64/2**(9+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion
    call mg3dxy_10(fc,bc)



! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(9+1); do x=1,64/2**(9+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(9,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(9,levelz,f)
    do y=1,64/2**9; do x=1,64/2**9
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**9; do x=1,64/2**9
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_9
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 10
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_10(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**10+1,0:64/2**10+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**10+1,0:64/2**10+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(10+1)+1,0:64/2**(10+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**10, dy=12.8/(64*4)*2**10, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(10,levelz,f)
    do y=1,64/2**10; do x=1,64/2**10
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**10; do x=1,64/2**10
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**10,2)+mod(64/2**10,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(10,levelz,f)
    do y=1,64/2**10; do x=1,64/2**10
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(10+1); do x=1,64/2**(10+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion
    call mg3dxy_11(fc,bc)



! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(10+1); do x=1,64/2**(10+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(10,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(10,levelz,f)
    do y=1,64/2**10; do x=1,64/2**10
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**10; do x=1,64/2**10
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_10
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 11
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_11(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**11+1,0:64/2**11+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**11+1,0:64/2**11+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(11+1)+1,0:64/2**(11+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**11, dy=12.8/(64*4)*2**11, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(11,levelz,f)
    do y=1,64/2**11; do x=1,64/2**11
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**11; do x=1,64/2**11
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**11,2)+mod(64/2**11,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(11,levelz,f)
    do y=1,64/2**11; do x=1,64/2**11
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(11+1); do x=1,64/2**(11+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion
    call mg3dxy_12(fc,bc)



! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(11+1); do x=1,64/2**(11+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(11,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(11,levelz,f)
    do y=1,64/2**11; do x=1,64/2**11
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**11; do x=1,64/2**11
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_11
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! 3D-multigrid in xy/ level 12
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine mg3dxy_12(f,b)
! call if 1 = 1 at current grid level
  Use pe_env
  Use mgctrl
  Implicit None

  Real(kind=8), Dimension(0:64/2**12+1,0:64/2**12+1,0:2) :: f,b
  Real(kind=8), Save, Dimension(0:64/2**12+1,0:64/2**12+1,0:2) :: g
  Real(kind=8), Save, &
     Dimension(0:64/2**(12+1)+1,0:64/2**(12+1)+1,0:2) :: fc,bc
  Integer :: x,y,z,i,j,nu4,levelz
  Real(kind=8), Parameter :: dx=25.6/(64*8)*2**12, dy=12.8/(64*4)*2**12, &
      dz=1./1
  Real(kind=8) :: dtau

! calculate time step dtau for smoother
! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  dtau=1./(c2*(4./dx**2+4./dy**2)+c1)




! calculate z level
  levelz=0
  do while (mod(1/2**levelz,2) == 0)
    levelz=levelz+1
  enddo
! pre-smoothing (4 iterationsi, choose , GS_LEX, GS_RB)

  do i=1,4
    call bound_phi(12,levelz,f)
    do y=1,64/2**12; do x=1,64/2**12
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**12; do x=1,64/2**12
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
! multigrid recursion
  if (mod(64/2**12,2)+mod(64/2**12,2) == 0) then
! restriction of defect (9 or 4 point stencil), guess for coarse grid solution
    call bound_phi(12,levelz,f)
    do y=1,64/2**12; do x=1,64/2**12
      g(x,y,1)=-c3*(c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1))
    enddo; enddo
    do y=1,64/2**(12+1); do x=1,64/2**(12+1)
      bc(x,y,1)=(g(2*x ,2*y ,1) + g(2*x-1,2*y ,1) +&
                 g(2*x ,2*y-1,1) + g(2*x-1,2*y-1,1))/4
      fc(x,y,1)=0.
    enddo; enddo

! multigrid recursion




! subtract prolongation (9 or 4 point stencil)
    do y=1,64/2**(12+1); do x=1,64/2**(12+1)
      f(2*x ,2*y ,1) = f(2*x ,2*y ,1) - fc(x,y,1)
      f(2*x-1,2*y ,1) = f(2*x-1,2*y ,1) - fc(x,y,1)
      f(2*x ,2*y-1,1) = f(2*x ,2*y-1,1) - fc(x,y,1)
      f(2*x-1,2*y-1,1) = f(2*x-1,2*y-1,1) - fc(x,y,1)
    enddo; enddo

    nu4=4
  else
! additional smoothing iterations at coarsest grid
    nu4=4 +20
    if (use_sor) then
! successive overrelaxation at coarsest grid
      call sor(12,levelz,f,b)
      nu4=0
    endif
  endif
! post-smoothing (4 or 4 +20 iterations, choose , GS_LEX, GS_RB)

  do i=1,nu4
    call bound_phi(12,levelz,f)
    do y=1,64/2**12; do x=1,64/2**12
      g(x,y,1)=c2*&
  ((f(x+1,y,1)-2*f(x,y,1)+f(x-1,y,1))/dx**2+&
   (f(x,y+1,1)-2*f(x,y,1)+f(x,y-1,1))/dy**2+&
   (f(x,y,1+0)-2*f(x,y,1)+f(x,y,1-0))/dz**2)&
  -c1*f(x,y,1)+c3*b(x,y,1)
    enddo; enddo
    do y=1,64/2**12; do x=1,64/2**12
      f(x,y,1)=f(x,y,1)+dtau*g(x,y,1)
    enddo; enddo
  enddo
  return
End Subroutine mg3dxy_12
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! preprocessor command: recursively generate subroutines for coarser grid

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

!------------------------------------------------------------------------------
! 3D-multigrid / residual
!------------------------------------------------------------------------------

Function res3d(f,b)
! calculate the residual as a measure of the error in the approximate solution

  Use pe_env
  Use mgctrl
  Implicit None
  Real(kind=8), Dimension(0:64 +1,0:64 +1,0:1 +1) :: f,b
  Real(kind=8) :: res3d, sum
  Real(kind=8), Parameter :: dx=25.6/(64*8), dy=12.8/(64*4), &
       dz=1./(1*1)
  Integer :: x,y,z,pe

  sum=0.
  call bound_phi(0,0,f)
  do z=1,1; do y=1,64; do x=1,64
    sum=sum+abs(c2*&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -c1*f(x,y,z)+c3*b(x,y,z))
  enddo; enddo; enddo
   res3d = totalsum(sum)/normalize
  return
End Function res3d

!------------------------------------------------------------------------------
! Successive overrelaxation
!------------------------------------------------------------------------------

Subroutine sor(levelxy,levelz,f,b)
  Use pe_env
  Implicit None

  Integer :: x,y,z,n,levelxy,levelz,nnx,nny,nnz
  Real(kind=8),Dimension(0:64/2**levelxy+1,0:64/2**levelxy+1,0:1/2**levelz+1) :: f,b
  Real(kind=8), Parameter :: pi2=6.2831853
  Real(kind=8) :: rjac, omega, dx, dy, dz, cc

! some constants
  dx=25.6/(64*8)*2**levelxy
  dy=12.8/(64*4)*2**levelxy
  dz=1./(1*1)*2**levelz

! cpp commands added to deal with possibility that dz is arbitrary in 2D
! simulation

  cc=-2*(1/dx**2+1/dy**2)




! calculate spectral radius of Jacobi iteration (periodic boundary conditions)

  rjac=(cos(pi2*dx/25.6)/dx**2+cos(pi2*dy/12.8)/dy**2) / (1/dx**2+1/dy**2)





! calculate overrelaxation parameter
  omega=2/(1+sqrt(1-rjac**2))

! SOR iterations
  do n=1,20
    call bound_phi(levelxy,levelz,f)
    do z=1,1/2**levelz; do y=1,64/2**levelxy; do x=1,64/2**levelxy
      nnx=x+my_pex*64/2**levelxy
      nny=y+my_pey*64/2**levelxy
      nnz=z+my_pez*1/2**levelz
      if (mod(nnx+nny+nnz,2)==mod(n,2)) &
                  f(x,y,z)=f(x,y,z)-omega*(&
  ((f(x+1,y,z)-2*f(x,y,z)+f(x-1,y,z))/dx**2+&
   (f(x,y+1,z)-2*f(x,y,z)+f(x,y-1,z))/dy**2+&
   (f(x,y,z+0)-2*f(x,y,z)+f(x,y,z-0))/dz**2)&
  -b(x,y,z))/cc
    enddo; enddo; enddo
  enddo
End Subroutine sor
