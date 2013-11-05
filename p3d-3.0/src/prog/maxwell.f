!******************************************************************************
! 3D particle code: Maxwell equations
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
! step electric and magnetic field
!------------------------------------------------------------------------------

! advance E,B according to Maxwells equations (leapfrog algorithm)
! e1, b1, j, rho: E, B at time t (on entry); at time t+dts (on exit)
! e2, b2, j, rho: E, B at time t-dts/2 (on entry)
! average of e1,b1 at time t and time t+dts (on exit)

Subroutine stepfield()
  Use pe_env
  Use partfield
  Use timer
  Implicit None

  Integer x,y,z
  Real(kind=8), Parameter :: dx=25.6/(64*8), dy=12.8/(64*4), dz=1./(1*1), &
                               dts=0.002/(2*1), dtc=dts*400.
  Real(kind=8), Dimension(0:64 +1,0:64 +1,0:1 +1) :: bsx,bsy,bsz

  call start_timer()
! first half step: e2,b2 t-dts/2 --> t+dts/2
! Faradays Law: dB/0.002=-curl E
  call bound_e(e1x,e1y,e1z)
  do z=1,1; do y=1,64; do x=1,64
     b2y(x,y,z)=b2y(x,y,z)+dts*(&
  (e1z(x+1,y,z)-e1z(x-1,y,z))/(2*dx)&
  ); b2z(x,y,z)=b2z(x,y,z)-dts*(&
  (e1y(x+1,y,z)-e1y(x-1,y,z))/(2*dx)&
  )
     b2x(x,y,z)=b2x(x,y,z)-dts*(&
  (e1z(x,y+1,z)-e1z(x,y-1,z))/(2*dy)&
  ); b2z(x,y,z)=b2z(x,y,z)+dts*(&
  (e1x(x,y+1,z)-e1x(x,y-1,z))/(2*dy)&
  )
     b2x(x,y,z)=b2x(x,y,z)+dts*(&
  (e1y(x,y,z+1)-e1y(x,y,z-1))/(2*dz)&
  ); b2y(x,y,z)=b2y(x,y,z)-dts*(&
  (e1x(x,y,z+1)-e1x(x,y,z-1))/(2*dz)&
  )


  enddo; enddo; enddo
! Amperes Law: dE/0.002 = curl B - j
  call bound_b(b1x,b1y,b1z)
  do z=1,1; do y=1,64; do x=1,64
! e2x(x,y,z) = e2x(x,y,z) - dtc*jx(x,y,z)
! e2y(x,y,z) = e2y(x,y,z) - dtc*jy(x,y,z)
! e2z(x,y,z) = e2z(x,y,z) - dtc*jz(x,y,z)
    e2x(x,y,z) = e2x(x,y,z) - dtc*curden(1,x,y,z)
    e2y(x,y,z) = e2y(x,y,z) - dtc*curden(2,x,y,z)
    e2z(x,y,z) = e2z(x,y,z) - dtc*curden(3,x,y,z)
     e2y(x,y,z)=e2y(x,y,z)-dtc*(&
  (b1z(x+1,y,z)-b1z(x-1,y,z))/(2*dx)&
  ); e2z(x,y,z)=e2z(x,y,z)+dtc*(&
  (b1y(x+1,y,z)-b1y(x-1,y,z))/(2*dx)&
  )
     e2x(x,y,z)=e2x(x,y,z)+dtc*(&
  (b1z(x,y+1,z)-b1z(x,y-1,z))/(2*dy)&
  ); e2z(x,y,z)=e2z(x,y,z)-dtc*(&
  (b1x(x,y+1,z)-b1x(x,y-1,z))/(2*dy)&
  )
     e2x(x,y,z)=e2x(x,y,z)-dtc*(&
  (b1y(x,y,z+1)-b1y(x,y,z-1))/(2*dz)&
  ); e2y(x,y,z)=e2y(x,y,z)+dtc*(&
  (b1x(x,y,z+1)-b1x(x,y,z-1))/(2*dz)&
  )


  enddo; enddo; enddo

! second half step: e1,b1 t --> t+dts
! save b1x,b1y,b1z for connection of leapfrog grids
  do z=1,1; do y=1,64; do x=1,64
    bsx(x,y,z) = b1x(x,y,z)
    bsy(x,y,z) = b1y(x,y,z)
    bsz(x,y,z) = b1z(x,y,z)
  enddo; enddo; enddo
! Faradays Law: dB/0.002=-curl E
  call bound_e(e2x,e2y,e2z)
  do z=1,1; do y=1,64; do x=1,64
     b1y(x,y,z)=b1y(x,y,z)+dts*(&
  (e2z(x+1,y,z)-e2z(x-1,y,z))/(2*dx)&
  ); b1z(x,y,z)=b1z(x,y,z)-dts*(&
  (e2y(x+1,y,z)-e2y(x-1,y,z))/(2*dx)&
  )
     b1x(x,y,z)=b1x(x,y,z)-dts*(&
  (e2z(x,y+1,z)-e2z(x,y-1,z))/(2*dy)&
  ); b1z(x,y,z)=b1z(x,y,z)+dts*(&
  (e2x(x,y+1,z)-e2x(x,y-1,z))/(2*dy)&
  )
     b1x(x,y,z)=b1x(x,y,z)+dts*(&
  (e2y(x,y,z+1)-e2y(x,y,z-1))/(2*dz)&
  ); b1y(x,y,z)=b1y(x,y,z)-dts*(&
  (e2x(x,y,z+1)-e2x(x,y,z-1))/(2*dz)&
  )


  enddo; enddo; enddo
! save e1x,e1y,e1z for connection of leapfrog grids
  do z=1,1; do y=1,64; do x=1,64
    e2x(x,y,z) = e1x(x,y,z)
    e2y(x,y,z) = e1y(x,y,z)
    e2z(x,y,z) = e1z(x,y,z)
  enddo; enddo; enddo
! Amperes Law: dE/0.002 = curl B - j
  call bound_b(b2x,b2y,b2z)
  do z=1,1; do y=1,64; do x=1,64
! e1x(x,y,z) = e1x(x,y,z) - dtc*jx(x,y,z)
! e1y(x,y,z) = e1y(x,y,z) - dtc*jy(x,y,z)
! e1z(x,y,z) = e1z(x,y,z) - dtc*jz(x,y,z)
    e1x(x,y,z) = e1x(x,y,z) - dtc*curden(1,x,y,z)
    e1y(x,y,z) = e1y(x,y,z) - dtc*curden(2,x,y,z)
    e1z(x,y,z) = e1z(x,y,z) - dtc*curden(3,x,y,z)
     e1y(x,y,z)=e1y(x,y,z)-dtc*(&
  (b2z(x+1,y,z)-b2z(x-1,y,z))/(2*dx)&
  ); e1z(x,y,z)=e1z(x,y,z)+dtc*(&
  (b2y(x+1,y,z)-b2y(x-1,y,z))/(2*dx)&
  )
     e1x(x,y,z)=e1x(x,y,z)+dtc*(&
  (b2z(x,y+1,z)-b2z(x,y-1,z))/(2*dy)&
  ); e1z(x,y,z)=e1z(x,y,z)-dtc*(&
  (b2x(x,y+1,z)-b2x(x,y-1,z))/(2*dy)&
  )
     e1x(x,y,z)=e1x(x,y,z)-dtc*(&
  (b2y(x,y,z+1)-b2y(x,y,z-1))/(2*dz)&
  ); e1y(x,y,z)=e1y(x,y,z)+dtc*(&
  (b2x(x,y,z+1)-b2x(x,y,z-1))/(2*dz)&
  )


  enddo; enddo; enddo
! connect leapfrog grids
  do z=1,1; do y=1,64; do x=1,64
    e2x(x,y,z) = (e2x(x,y,z)+e1x(x,y,z))/2
    e2y(x,y,z) = (e2y(x,y,z)+e1y(x,y,z))/2
    e2z(x,y,z) = (e2z(x,y,z)+e1z(x,y,z))/2
    b2x(x,y,z) = (bsx(x,y,z)+b1x(x,y,z))/2
    b2y(x,y,z) = (bsy(x,y,z)+b1y(x,y,z))/2
    b2z(x,y,z) = (bsz(x,y,z)+b1z(x,y,z))/2
  enddo; enddo; enddo
  call stop_timer(t_stepfield,n_stepfield)
End Subroutine stepfield



!------------------------------------------------------------------------------
! fix divergence of E and B
!------------------------------------------------------------------------------

! correct E to satisfy Poissons equation and B to be divergence free
! B is treated only if div_b=.true.

Subroutine divergence(ex,ey,ez,bx,by,bz,div_b)
  Use pe_env
  Use partfield
  Use timer
  Implicit None

  Integer x,y,z
  Real(kind=8), Parameter :: dx=25.6/(64*8), dy=12.8/(64*4), dz=1./(1*1)
  Real(kind=8), Dimension(0:64 +1,0:64 +1,0:1 +1) :: ex,ey,ez,bx,by,bz
  Real(kind=8), Dimension(0:64 +1,0:64 +1,0:1 +1) :: phi, rho_c
  Logical :: div_b

  call start_timer()

  phi = 0.

! if div_b make B divergence free (same algorithm as for Poisson equation)
  if (div_b) then
    call bound_b(bx,by,bz)
    do z=1,1; do y=1,64; do x=1,64
      rho_c(x,y,z) = -(&
  (bx(x+1,y,z)-bx(x-1,y,z))/(2*dx)&
  )-(&
  (by(x,y+1,z)-by(x,y-1,z))/(2*dy)&
  )-(&
  (bz(x,y,z+1)-bz(x,y,z-1))/(2*dz)&
  )
    enddo; enddo; enddo
    call poisson(phi,rho_c,real(1e-3,8))
    call bound_phi(0,0,phi)
    do z=1,1; do y=1,64; do x=1,64
     bx(x,y,z) = bx(x,y,z) + (&
  (phi(x+1,y,z)-phi(x-1,y,z))/(2*dx)&
  )
     by(x,y,z) = by(x,y,z) + (&
  (phi(x,y+1,z)-phi(x,y-1,z))/(2*dy)&
  )
     bz(x,y,z) = bz(x,y,z) + (&
  (phi(x,y,z+1)-phi(x,y,z-1))/(2*dz)&
  )


    enddo; enddo; enddo
  endif

! Poissons equation
! j and rho do not exactly satisfy the continuity equation:
! solve Poissons equation div grad phi = rho_c, rho_c = rho - div E
! correct E by adding grad phi
  call bound_e(ex,ey,ez)
  do z=1,1; do y=1,64; do x=1,64
    rho_c(x,y,z) = 400.*rho(x,y,z) - ((&
  (ex(x+1,y,z)-ex(x-1,y,z))/(2*dx)&
  )+(&
  (ey(x,y+1,z)-ey(x,y-1,z))/(2*dy)&
  )+(&
  (ez(x,y,z+1)-ez(x,y,z-1))/(2*dz)&
  ))
  enddo; enddo; enddo
  call poisson(phi,rho_c,real(1e-3,8))
! update E
  call bound_phi(0,0,phi)
  do z=1,1; do y=1,64; do x=1,64
     ex(x,y,z) = ex(x,y,z) + (&
  (phi(x+1,y,z)-phi(x-1,y,z))/(2*dx)&
  )
     ey(x,y,z) = ey(x,y,z) + (&
  (phi(x,y+1,z)-phi(x,y-1,z))/(2*dy)&
  )
     ez(x,y,z) = ez(x,y,z) + (&
  (phi(x,y,z+1)-phi(x,y,z-1))/(2*dz)&
  )


  enddo; enddo; enddo
  call stop_timer(t_divergence,n_divergence)
End Subroutine divergence
