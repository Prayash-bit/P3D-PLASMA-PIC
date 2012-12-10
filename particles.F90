!**************************************************************************
!                   3D particle code: particle dynamics
!                           Andreas Zeiler, 1999
!
!                        LATEST CHANGE: May 3, 2001
!
!*****************************************************************************

#include "param"

!-----------------------------------------------------------------------------
!                      step particles: positions
!-----------------------------------------------------------------------------

Subroutine stepx(rv,np,printtag)
! steps particle species in space according to velocity v by dt/2 
! periodic boundary conditions in x,z; variable in y
! rv vector with positions and velocities, np number of particles on PE

  Use partfield
  Use timer
  Use track_particles

  Implicit none
  Type(partdata) :: rv
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
! MS: Having epsilon a constant does not make sense. Instead, make it an 
! (arbitrary) fraction of the grid scale.
!  Real(kind=prk), Parameter :: epsilon=1e-4
  Real(kind=prk), Parameter :: epsilon=dx/20.
  Integer :: np,i,ix,iy,iz,j
  Logical :: non_periodic,printtag

  call start_timer()

! MS: Rewrote to minimize repetition of code.  Previous version had
! separate loops for periodic and non-periodic BCs, with a call to the
! non_periodic function to differentiate.  New version has one loop
! over i with cpp command to differentiate BCs based on the param
! file.
 
  call bound_particle(ix,iy,iz)

  do i=1, np
    rv%inf(1:3,i)=rv%inf(1:3,i)+(dt)/2.*rv%inf(4:6,i)

#if (boundary_condition == periodic)
! Removed a +100*lx,ly,lz from the position step and added ifs around
! the mod step.  The former was to make sure position was never
! negative; that is now done in the mod step.  Note that the F90 version
! of mod behaves weirdly for negative numbers.  Rather than the somewhat
! inelegant +lx I could use modulo, but the latter is much slower and 
! prone to round-off problems.  Another option, rv = rv - floor(rv/lx)*lx
! is attractive but slightly slower, presumably because the floors
! must be done every time.
    if(rv%inf(1,i)<0. .or. rv%inf(1,i)>=lx) rv%inf(1,i)=mod(rv%inf(1,i)+lx,real(lx,prk))
    if(rv%inf(2,i)<0. .or. rv%inf(2,i)>=ly) rv%inf(2,i)=mod(rv%inf(2,i)+ly,real(ly,prk))
    if(rv%inf(3,i)<0. .or. rv%inf(3,i)>=lz) rv%inf(3,i)=mod(rv%inf(3,i)+lz,real(lz,prk))
#else
    do while(rv%inf(2,i) .lt. epsilon*ly .or. rv%inf(2,i) .gt. (1-epsilon)*ly)
      if (rv%inf(2,i) .le. epsilon*ly) then
        rv%inf(2,i)=2*epsilon*ly-rv%inf(2,i)
      else
        rv%inf(2,i)=2*(1-epsilon)*ly-rv%inf(2,i)
      endif
      rv%inf(4,i)=ix*rv%inf(4,i); rv%inf(5,i)=iy*rv%inf(5,i); rv%inf(6,i)=iz*rv%inf(6,i)
    enddo
    if(rv%inf(1,i)<0. .or. rv%inf(1,i)>=lx) rv%inf(1,i)=mod(rv%inf(1,i)+lx,real(lx,prk))
    if(rv%inf(3,i)<0. .or. rv%inf(3,i)>=lz) rv%inf(3,i)=mod(rv%inf(3,i)+lz,real(lz,prk))
!#else
!    we should never get here
#endif

! Record the positions of interesting particles.
    if (printtag == .true.) then
      do j=1, size(poi)
        if (rv%tag(i) == poi(j)) then
          part_data(1:6,j)=rv%inf(1:6,i)
          exit
        endif
      enddo
    endif
  enddo

  call stop_timer(t_stepx,n_stepx)
! transfer particles, that cross the boundary, to appropriate PE
  call redistribute(rv,np)

End Subroutine stepx

!-----------------------------------------------------------------------------
!                      step particles: velocities
!-----------------------------------------------------------------------------

Subroutine stepv(rv,np,mass)
! steps particle velocities by dt 
! rv vector with positions and velocities, np number of particles on PE
! mass particle mass (may be negative to account for sign of charge)

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(partdata) :: rv
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Integer :: np,i,x,y,z,m,n
  Real(kind=drk) :: mass,ex,ey,ez,bx,by,bz,xp,yp,zp,xm,ym,zm,a,gamma
  Real(kind=drk), Dimension(3) :: tmp
  Integer(kind=8) :: magcharge,magmass

  call start_timer()
! smooth electric field, update boundary layers
#ifdef smooth_e_j_rho
  call smooth_e(e1x,e1y,e1z,esx,esy,esz)
#endif
! MS: Bug fix: This was "smoth_e_j_rho"
#ifndef smooth_e_j_rho
  esx = e1x ; esy = e1y ; esz = e1z
#endif
  call bound_e(esx,esy,esz)
  call bound_b(b1x,b1y,b1z) 

! step particle velocity
#if (nz == 1 && pez == 1) 
  z = 0; zm=1.; zp=0.
  do i=1, np
! interpolate electric and magnetic field
    x=int(rv%inf(1,i)/dx-my_pex*nx+0.5)
    y=int(rv%inf(2,i)/dy-my_pey*ny+0.5)
    xm=rv%inf(1,i)/dx-my_pex*nx+0.5-x; xp=1.-xm
    ym=rv%inf(2,i)/dy-my_pey*ny+0.5-y; yp=1.-ym
#else
  do i=1, np
! interpolate electric and magnetic field
    x=int(rv%inf(1,i)/dx-my_pex*nx+0.5)
    y=int(rv%inf(2,i)/dy-my_pey*ny+0.5)
    z=int(rv%inf(3,i)/dz-my_pez*nz+0.5)
    xm=rv%inf(1,i)/dx-my_pex*nx+0.5-x; xp=1.-xm
    ym=rv%inf(2,i)/dy-my_pey*ny+0.5-y; yp=1.-ym
    zm=rv%inf(3,i)/dz-my_pez*nz+0.5-z; zp=1.-zm
#endif

! Extract the particle charge and mass.  The "mass" parameter is passed into
! this procedure and has the same sign as the sign on the particle charge.
! Average for both ibits: 591.9, versus 592.8 for ishft, 592.5 for mix.
! average for all gone but magcharge=1 is 551.7.  average for no code is 541.8
! 546.2 in current form
magcharge = 1
magmass = 1
!    if (mass .ge. 0.) then
!      magcharge=ibits(rv%tag(i),48,8)
!      magmass=ibits(rv%tag(i),56,8)
!    else
!      rv%tag(i)=-1*rv%tag(i)
!      magcharge=ibits(rv%tag(i),48,8)
!      magmass=ibits(rv%tag(i),56,8)
!      rv%tag(i)=-1*rv%tag(i)
!    endif

    ex = ( esx(x  ,y  ,z  )*xp*yp*zp + esx(x  ,y  ,z+1)*xp*yp*zm + &
           esx(x+1,y  ,z  )*xm*yp*zp + esx(x+1,y  ,z+1)*xm*yp*zm + &
           esx(x  ,y+1,z  )*xp*ym*zp + esx(x  ,y+1,z+1)*xp*ym*zm + &
           esx(x+1,y+1,z  )*xm*ym*zp + esx(x+1,y+1,z+1)*xm*ym*zm )*(dt)/(2*mass)*(magcharge/magmass)
    ey = ( esy(x  ,y  ,z  )*xp*yp*zp + esy(x  ,y  ,z+1)*xp*yp*zm + &
           esy(x+1,y  ,z  )*xm*yp*zp + esy(x+1,y  ,z+1)*xm*yp*zm + &
           esy(x  ,y+1,z  )*xp*ym*zp + esy(x  ,y+1,z+1)*xp*ym*zm + &
           esy(x+1,y+1,z  )*xm*ym*zp + esy(x+1,y+1,z+1)*xm*ym*zm )*(dt)/(2*mass)*(magcharge/magmass)
    ez = ( esz(x  ,y  ,z  )*xp*yp*zp + esz(x  ,y  ,z+1)*xp*yp*zm + &
           esz(x+1,y  ,z  )*xm*yp*zp + esz(x+1,y  ,z+1)*xm*yp*zm + &
           esz(x  ,y+1,z  )*xp*ym*zp + esz(x  ,y+1,z+1)*xp*ym*zm + &
           esz(x+1,y+1,z  )*xm*ym*zp + esz(x+1,y+1,z+1)*xm*ym*zm )*(dt)/(2*mass)*(magcharge/magmass)
    bx = ( b1x(x  ,y  ,z  )*xp*yp*zp + b1x(x  ,y  ,z+1)*xp*yp*zm + &
           b1x(x+1,y  ,z  )*xm*yp*zp + b1x(x+1,y  ,z+1)*xm*yp*zm + &
           b1x(x  ,y+1,z  )*xp*ym*zp + b1x(x  ,y+1,z+1)*xp*ym*zm + &
           b1x(x+1,y+1,z  )*xm*ym*zp + b1x(x+1,y+1,z+1)*xm*ym*zm )*(dt)/(2*mass)*(magcharge/magmass)
    by = ( b1y(x  ,y  ,z  )*xp*yp*zp + b1y(x  ,y  ,z+1)*xp*yp*zm + &
           b1y(x+1,y  ,z  )*xm*yp*zp + b1y(x+1,y  ,z+1)*xm*yp*zm + &
           b1y(x  ,y+1,z  )*xp*ym*zp + b1y(x  ,y+1,z+1)*xp*ym*zm + &
           b1y(x+1,y+1,z  )*xm*ym*zp + b1y(x+1,y+1,z+1)*xm*ym*zm )*(dt)/(2*mass)*(magcharge/magmass)
    bz = ( b1z(x  ,y  ,z  )*xp*yp*zp + b1z(x  ,y  ,z+1)*xp*yp*zm + &
           b1z(x+1,y  ,z  )*xm*yp*zp + b1z(x+1,y  ,z+1)*xm*yp*zm + &
           b1z(x  ,y+1,z  )*xp*ym*zp + b1z(x  ,y+1,z+1)*xp*ym*zm + &
           b1z(x+1,y+1,z  )*xm*ym*zp + b1z(x+1,y+1,z+1)*xm*ym*zm )*(dt)/(2*mass)*(magcharge/magmass)

! Scale fields by mass and charge
!    ex=ex*magcharge/magmass
!    ey=ey*magcharge/magmass
!    ez=ez*magcharge/magmass
!    bx=bx*magcharge/magmass
!    by=by*magcharge/magmass
!    bz=bz*magcharge/magmass

! first half of electric impulse
! relativistic case: convert velocity into relativistic momentum
#ifdef relativistic
    gamma=1/sqrt(1-(rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2)
#else
    gamma=1.
#endif
    rv%inf(4,i) = rv%inf(4,i)*gamma+ex
    rv%inf(5,i) = rv%inf(5,i)*gamma+ey
    rv%inf(6,i) = rv%inf(6,i)*gamma+ez
! magnetic rotation, matrix A: transpose a1, inverse a2/a
#ifdef relativistic
! reduce rotation angle by factor gamma
    gamma=sqrt(1+(rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2)
    bx=bx/gamma
    by=by/gamma
    bz=bz/gamma
#endif
    a=1+bx**2+by**2+bz**2

    tmp(1) = rv%inf(4,i)*(1+bx**2-by**2-bz**2)+rv%inf(5,i)*2*(by*bx+bz)+&
             rv%inf(6,i)*2*(bx*bz-by)
    tmp(2) = rv%inf(4,i)*2*(by*bx-bz)+rv%inf(5,i)*(1-bx**2+by**2-bz**2)+&
             rv%inf(6,i)*2*(by*bz+bx)
    tmp(3) = rv%inf(4,i)*2*(bx*bz+by)+rv%inf(5,i)*2*(by*bz-bx)+&
             rv%inf(6,i)*(1-bx**2-by**2+bz**2)
    rv%inf(4:6,i) = tmp/a

! second half of electric impulse
    rv%inf(4,i) = rv%inf(4,i)+ex
    rv%inf(5,i) = rv%inf(5,i)+ey
    rv%inf(6,i) = rv%inf(6,i)+ez
!enddo

#ifdef relativistic
! convert relativistic momentum into velocity
    gamma=sqrt(1+(rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2)
    rv%inf(4:6,i) = rv%inf(4:6,i)/gamma
#endif

  enddo
  call stop_timer(t_stepv,n_stepv)
End Subroutine stepv

!-----------------------------------------------------------------------------
!                      calculate charge density
!-----------------------------------------------------------------------------

Subroutine calc_rho(rv,np,charge,reset)
! calculates charge density due to particle species with charge "charge"
! rv vector with positions and velocities, np number of particles on PE
! charge is added to rho(x,y,z), rho is initialized to zero if reset=.true.

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(partdata) :: rv
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk) :: charge, xm, ym, zm, xp, yp, zp, tmp, totcharge
  Integer :: np,i,x,y,z,mc
  Logical :: reset
!  Integer(kind=8) :: magcharge,magmass

  call start_timer()

! reset array for charge density
  if (reset) then
    do x=0,nx+1; do y=0,ny+1; do z=0,nz+1
      rho(x,y,z)=0.
    enddo; enddo; enddo
!rho = 0.
  else
! reset boundary layers only
    do x=0,nx+1; do y=0,ny+1
      rho(x,y,0)=0.; rho(x,y,nz+1)=0.
    enddo; enddo
!rho(0:nx+1,0:ny+1,0)=0.; rho(0:nx+1,0:ny+1,nz+1)=0.
    do x=0,nx+1; do z=0,nz+1
      rho(x,0,z)=0.; rho(x,ny+1,z)=0.
    enddo; enddo
!rho(0:nx+1,0,0:nz+1)=0.; rho(0:nx+1,ny+1,0:nz+1)=0.
    do y=0,ny+1; do z=0,nz+1
      rho(0,y,z)=0.; rho(nx+1,y,z)=0.
    enddo; enddo
!rho(0,0:ny+1,0:nz+1)=0.; rho(nx+1,0:ny+1,0:nz+1)=0.
  endif

  call virtual_charge(mc)
! calculate charge density

! MS: For now
totcharge = charge

#if (nz == 1 && pez == 1) 
  z = 0; zm=1.; zp=0.
  do i=1, np

! Extract the particle charge
!    if (charge .ge. 0.) then
!      magcharge=ishft(ishft(rv%tag(i),8),-56)
!    else
!      rv%tag(i)=-1*rv%tag(i)
!      magcharge=ishft(ishft(rv%tag(i),8),-56)
!      rv%tag(i)=-1*rv%tag(i)
!    endif
!    totcharge = charge*magcharge

    x=int(rv%inf(1,i)/dx-my_pex*nx+0.5)
    y=int(rv%inf(2,i)/dy-my_pey*ny+0.5)
    xm=rv%inf(1,i)/dx-my_pex*nx+0.5-x; xp=1.-xm
    ym=rv%inf(2,i)/dy-my_pey*ny+0.5-y; yp=1.-ym
#else
  do i=1, np
    x=int(rv%inf(1,i)/dx-my_pex*nx+0.5)
    y=int(rv%inf(2,i)/dy-my_pey*ny+0.5)
    z=int(rv%inf(3,i)/dz-my_pez*nz+0.5)
    xm=rv%inf(1,i)/dx-my_pex*nx+0.5-x; xp=1.-xm
    ym=rv%inf(2,i)/dy-my_pey*ny+0.5-y; yp=1.-ym
    zm=rv%inf(3,i)/dz-my_pez*nz+0.5-z; zp=1.-zm
#endif
    rho(x  ,y  ,z  )=rho(x  ,y  ,z  )+totcharge*xp*yp*zp/n_avg
    rho(x+1,y  ,z  )=rho(x+1,y  ,z  )+totcharge*xm*yp*zp/n_avg
    rho(x  ,y+1,z  )=rho(x  ,y+1,z  )+totcharge*xp*ym*zp/n_avg
    rho(x  ,y  ,z+1)=rho(x  ,y  ,z+1)+totcharge*xp*yp*zm/n_avg
    rho(x  ,y+1,z+1)=rho(x  ,y+1,z+1)+totcharge*xp*ym*zm/n_avg
    rho(x+1,y  ,z+1)=rho(x+1,y  ,z+1)+totcharge*xm*yp*zm/n_avg
    rho(x+1,y+1,z  )=rho(x+1,y+1,z  )+totcharge*xm*ym*zp/n_avg
    rho(x+1,y+1,z+1)=rho(x+1,y+1,z+1)+totcharge*xm*ym*zm/n_avg
! Include surface charges in rho.
    if (mc .ne. 0) then
      if ((my_pey==0 .and. y==0) .or. (my_pey==pey-1 .and. y==ny)) then
        tmp=yp; yp=ym; ym=tmp
        rho(x  ,y  ,z  )=rho(x  ,y  ,z  )+totcharge*xp*yp*zp/n_avg*mc
        rho(x+1,y  ,z  )=rho(x+1,y  ,z  )+totcharge*xm*yp*zp/n_avg*mc
        rho(x  ,y+1,z  )=rho(x  ,y+1,z  )+totcharge*xp*ym*zp/n_avg*mc
        rho(x  ,y  ,z+1)=rho(x  ,y  ,z+1)+totcharge*xp*yp*zm/n_avg*mc
        rho(x  ,y+1,z+1)=rho(x  ,y+1,z+1)+totcharge*xp*ym*zm/n_avg*mc
        rho(x+1,y  ,z+1)=rho(x+1,y  ,z+1)+totcharge*xm*yp*zm/n_avg*mc
        rho(x+1,y+1,z  )=rho(x+1,y+1,z  )+totcharge*xm*ym*zp/n_avg*mc
        rho(x+1,y+1,z+1)=rho(x+1,y+1,z+1)+totcharge*xm*ym*zm/n_avg*mc
      endif
    endif
  enddo
! transfer charge in boundary layer to adjacent PEs
  call bound_rho_j(rho)
  call stop_timer(t_calc_rho,n_calc_rho)
End Subroutine calc_rho

!-----------------------------------------------------------------------------
!                      calculate current density
!-----------------------------------------------------------------------------

Subroutine calc_j(rv,np,charge,reset)
! calculates current density due to particle species with charge "charge"
! rv vector with positions and velocities, np number of particles on PE
! current is added to jx,y,z(x,y,z), initialized to zero if reset=.true.

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(partdata) :: rv
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk) :: charge, xm, ym, zm, xp, yp, zp, tmp, totcharge
  Integer :: np,i,x,y,z,mcx,mcy,mcz
  Logical :: reset
Real(kind=drk), Dimension(3) :: aux
Integer(kind=8) :: magcharge
  
  call start_timer()
! reset arrays for current density
  if (reset) then
    do x=0,nx+1; do y=0,ny+1; do z=0,nz+1
!      jx(x,y,z)=0.; jy(x,y,z)=0.; jz(x,y,z)=0.
curden(:,x,y,z) = 0.
    enddo; enddo; enddo
!jx =0.; jy = 0.; jz = 0.
  else
! reset boundary layers only
    do x=0,nx+1; do y=0,ny+1
curden(:,x,y,0) = 0.; curden(:,x,y,nz+1) = 0.
!      jx(x,y,0)=0.; jx(x,y,nz+1)=0.
!      jy(x,y,0)=0.; jy(x,y,nz+1)=0.
!      jz(x,y,0)=0.; jz(x,y,nz+1)=0.
    enddo; enddo
!jx(0:nx+1,0:ny+1,0)=0.; jy(0:nx+1,0:ny+1,0)=0.; jz(0:nx+1,0:ny+1,0)=0.
!jx(0:nx+1,0:ny+1,nz+1)=0.; jy(0:nx+1,0:ny+1,nz+1)=0.; jz(0:nx+1,0:ny+1,nz+1)=0.
    do x=0,nx+1; do z=0,nz+1
curden(:,x,0,z) = 0.; curden(:,x,ny+1,z) = 0.
!      jx(x,0,z)=0.; jx(x,ny+1,z)=0.
!      jy(x,0,z)=0.; jy(x,ny+1,z)=0.
!      jz(x,0,z)=0.; jz(x,ny+1,z)=0.
    enddo; enddo
!jx(0:nx+1,0,0:nz+1)=0.; jy(0:nx+1,0,0:nz+1)=0.; jz(0:nx+1,0,0:nz+1)=0.
!jx(0:nx+1,ny+1,0:nz+1)=0.; jy(0:nx+1,ny+1,0:nz+1)=0.; jz(0:nx+1,ny+1,0:nz+1)=0.
    do y=0,ny+1; do z=0,nz+1
curden(:,0,y,z) = 0.; curden(:,nx+1,y,z) = 0.
!      jx(0,y,z)=0.; jx(nx+1,y,z)=0.
!      jy(0,y,z)=0.; jy(nx+1,y,z)=0.
!      jz(0,y,z)=0.; jz(nx+1,y,z)=0.
    enddo; enddo
!jx(0,0:ny+1,0:nz+1)=0.; jy(0,0:ny+1,0:nz+1)=0.; jz(0,0:ny+1,0:nz+1)=0.
!jx(nx+1,0:ny+1,0:nz+1)=0.; jy(nx+1,0:ny+1,0:nz+1)=0.; jz(nx+1,0:ny+1,0:nz+1)=0.
  endif

  call virtual_current(mcx,mcy,mcz)
! calculate current density

! MS: For now
totcharge = charge


#if (nz == 1 && pez == 1) 
  z = 0; zm=1.; zp=0.
  do i=1, np
    x=int(rv%inf(1,i)/dx-my_pex*nx+0.5)
    y=int(rv%inf(2,i)/dy-my_pey*ny+0.5)
    xm=rv%inf(1,i)/dx-my_pex*nx+0.5-x; xp=1.-xm
    ym=rv%inf(2,i)/dy-my_pey*ny+0.5-y; yp=1.-ym
#else
  do i=1, np
    x=int(rv%inf(1,i)/dx-my_pex*nx+0.5)
    y=int(rv%inf(2,i)/dy-my_pey*ny+0.5)
    z=int(rv%inf(3,i)/dz-my_pez*nz+0.5)
    xm=rv%inf(1,i)/dx-my_pex*nx+0.5-x; xp=1.-xm
    ym=rv%inf(2,i)/dy-my_pey*ny+0.5-y; yp=1.-ym
    zm=rv%inf(3,i)/dz-my_pez*nz+0.5-z; zp=1.-zm
#endif

! Extract the particle charge
!    if (charge .ge. 0.) then
!      magcharge=ishft(ishft(rv%tag(i),8),-56)
!    else
!      rv%tag(i)=-1*rv%tag(i)
!      magcharge=ishft(ishft(rv%tag(i),8),-56)
!      rv%tag(i)=-1*rv%tag(i)
!    endif
!    totcharge = charge*magcharge
!totcharge = charge

    aux = (/ rv%inf(4,i),rv%inf(5,i),rv%inf(6,i) /)
    curden(:,x,  y,  z) = curden(:,x,  y,  z) + totcharge*xp*yp*zp*aux(:)/n_avg
    curden(:,x+1,y  ,z  )=curden(:,x+1,y  ,z  )+totcharge*xm*yp*zp*aux(:)/n_avg
    curden(:,x  ,y+1,z  )=curden(:,x  ,y+1,z  )+totcharge*xp*ym*zp*aux(:)/n_avg
    curden(:,x  ,y  ,z+1)=curden(:,x  ,y  ,z+1)+totcharge*xp*yp*zm*aux(:)/n_avg
    curden(:,x  ,y+1,z+1)=curden(:,x  ,y+1,z+1)+totcharge*xp*ym*zm*aux(:)/n_avg
    curden(:,x+1,y  ,z+1)=curden(:,x+1,y  ,z+1)+totcharge*xm*yp*zm*aux(:)/n_avg
    curden(:,x+1,y+1,z  )=curden(:,x+1,y+1,z  )+totcharge*xm*ym*zp*aux(:)/n_avg
    curden(:,x+1,y+1,z+1)=curden(:,x+1,y+1,z+1)+totcharge*xm*ym*zm*aux(:)/n_avg

! Include surface currents in J.
    if ((mcx.ne.0) .or. (mcy.ne.0) .or. (mcz.ne.0)) then
      if ((my_pey==0 .and. y==0) .or. (my_pey==pey-1 .and. y==ny)) then
        tmp=yp; yp=ym; ym=tmp
        aux = aux*(/ mcx,mcy,mcz/)
        curden(:,x,  y,  z) = curden(:,x,  y,  z) + totcharge*xp*yp*zp*aux(:)/n_avg
        curden(:,x+1,y  ,z  )=curden(:,x+1,y  ,z  )+totcharge*xm*yp*zp*aux(:)/n_avg
        curden(:,x  ,y+1,z  )=curden(:,x  ,y+1,z  )+totcharge*xp*ym*zp*aux(:)/n_avg
        curden(:,x  ,y  ,z+1)=curden(:,x  ,y  ,z+1)+totcharge*xp*yp*zm*aux(:)/n_avg
        curden(:,x  ,y+1,z+1)=curden(:,x  ,y+1,z+1)+totcharge*xp*ym*zm*aux(:)/n_avg
        curden(:,x+1,y  ,z+1)=curden(:,x+1,y  ,z+1)+totcharge*xm*yp*zm*aux(:)/n_avg
        curden(:,x+1,y+1,z  )=curden(:,x+1,y+1,z  )+totcharge*xm*ym*zp*aux(:)/n_avg
        curden(:,x+1,y+1,z+1)=curden(:,x+1,y+1,z+1)+totcharge*xm*ym*zm*aux(:)/n_avg
      endif
    endif
  enddo
! transfer current in boundary layer to adjacent PEs
  call bound_rho_j(curden(1,:,:,:))
  call bound_rho_j(curden(2,:,:,:))
  call bound_rho_j(curden(3,:,:,:))

  call stop_timer(t_calc_j,n_calc_j)
End Subroutine calc_j

!-----------------------------------------------------------------------------
!                      Calculate Pressure Tensor
!-----------------------------------------------------------------------------
Subroutine calc_p(rv,np,m,reset)

! calculates pressure tensor due to particle species with
! rv vector with positions and velocities; initialized to
! zero if reset=.true.  Originally written by M. Shay based on
! calc_rho and calc_j.  Here modified by M. Swisdak to fix a few bugs.
! Helpful reference: Relativistic distribution functions and
! applications to electron beams, Thomas P. Wright and G. Ronald
! Hadley, PRA, 12, 2, 686--697, (1975). 

! MS: Original version of this program had rho and j as inputs and
! used them in subtracting off the convective contribution.  However
! this causes problems in the conducting wall case because rho and j
! include contributions from the surface charges and surface currents
! induced on the conductor.  Those surface contributions should not
! contribute to the pressure, and hence the boundary values of rho and
! j do not work here.  Unfortunately that means we need to repeat the
! calculation here, although if calc_p is found to take up too much
! time, one could rewrite this routine to again have rho and j as
! inputs and just recalculate the boundary terms.

! Note a further implication: p as calculated here will not (at the
! boundaries) be given by the code version of density times
! temperature because the code version of density includes surface
! charge effects.  One can, I think, calculate p to include the
! effects of image particles, but that is not what is done here.

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(partdata) :: rv
!  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: momx,momy,momz,vx,vy,vz,den
  Real(kind=drk), Dimension(3,0:nx+1,0:ny+1,0:nz+1) :: momentum  
  Real(kind=drk), Dimension(3,0:nx+1,0:ny+1,0:nz+1) :: velocity
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: density
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk) :: xm, ym, zm, xp, yp, zp, tmp, m, gamma
  Integer :: np,i,x,y,z,mpx,mpy,mpz
  Logical :: reset
Real(kind=drk), Dimension(6) :: aux
Real(kind=drk), Dimension(3) :: aux2

  
  call start_timer()
! reset arrays 
  if (reset) then
    do x=0,nx+1; do y=0,ny+1; do z=0,nz+1
      pressure(:,x,y,z) = 0.
      momentum(:,x,y,z) = 0.
      velocity(:,x,y,z) = 0.
      density(x,y,z) = 0.
    enddo; enddo; enddo
  else
! reset boundary layers only
    do x=0,nx+1; do y=0,ny+1
      pressure(:,x,y,0) = 0.; pressure(:,x,y,nz+1) = 0.
      momentum(:,x,y,0) = 0.; momentum(:,x,y,nz+1) = 0.
      velocity(:,x,y,0) = 0.; velocity(:,x,y,nz+1) = 0.
      density(x,y,0) = 0.; density(x,y,nz+1) = 0.
    enddo; enddo
    do x=0,nx+1; do z=0,nz+1
      pressure(:,x,0,z) = 0.; pressure(:,x,ny+1,z) = 0.
      momentum(:,x,0,z) = 0.; momentum(:,x,ny+1,z) = 0.
      velocity(:,x,0,z) = 0.; velocity(:,x,ny+1,z) = 0.
      density(x,0,z) = 0.; density(x,ny+1,z) = 0.
    enddo; enddo
    do y=0,ny+1; do z=0,nz+1
      pressure(:,0,y,z) = 0.; pressure(:,nx+1,y,z) = 0.
      momentum(:,0,y,z) = 0.; momentum(:,nx+1,y,z) = 0.
      velocity(:,0,y,z) = 0.; velocity(:,nx+1,y,z) = 0.
      density(0,y,z) = 0.; density(nx+1,y,z) = 0.
    enddo; enddo
  endif

  call virtual_pressure(mpx,mpy,mpz)
! calculate pressure tensors
#if (nz == 1 && pez == 1) 
  z = 0; zm=1.; zp=0.
  do i=1, np
    x=int(rv%inf(1,i)/dx-my_pex*nx+0.5)
    y=int(rv%inf(2,i)/dy-my_pey*ny+0.5)
    xm=rv%inf(1,i)/dx-my_pex*nx+0.5-x; xp=1.-xm
    ym=rv%inf(2,i)/dy-my_pey*ny+0.5-y; yp=1.-ym
#else
  do i=1, np
    x=int(rv%inf(1,i)/dx-my_pex*nx+0.5)
    y=int(rv%inf(2,i)/dy-my_pey*ny+0.5)
    z=int(rv%inf(3,i)/dz-my_pez*nz+0.5)
    xm=rv%inf(1,i)/dx-my_pex*nx+0.5-x; xp=1.-xm
    ym=rv%inf(2,i)/dy-my_pey*ny+0.5-y; yp=1.-ym
    zm=rv%inf(3,i)/dz-my_pez*nz+0.5-z; zp=1.-zm
#endif

! For relativistically correct pressure, add a gamma here
#ifdef relativistic
    gamma=1/sqrt(1-(rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2)
#else
    gamma = 1.
#endif

    aux = (/ rv%inf(4,i)*rv%inf(4,i),rv%inf(5,i)*rv%inf(5,i),&
             rv%inf(6,i)*rv%inf(6,i),rv%inf(4,i)*rv%inf(5,i),&
	     rv%inf(5,i)*rv%inf(6,i),rv%inf(4,i)*rv%inf(6,i) /)

    pressure(:,x  ,y  ,z  )=pressure(:,x  ,y  ,z  )+m*gamma*xp*yp*zp*aux(:)/n_avg
    pressure(:,x+1,y  ,z  )=pressure(:,x+1,y  ,z  )+m*gamma*xm*yp*zp*aux(:)/n_avg
    pressure(:,x  ,y+1,z  )=pressure(:,x  ,y+1,z  )+m*gamma*xp*ym*zp*aux(:)/n_avg
    pressure(:,x  ,y  ,z+1)=pressure(:,x  ,y  ,z+1)+m*gamma*xp*yp*zm*aux(:)/n_avg
    pressure(:,x  ,y+1,z+1)=pressure(:,x  ,y+1,z+1)+m*gamma*xp*ym*zm*aux(:)/n_avg
    pressure(:,x+1,y  ,z+1)=pressure(:,x+1,y  ,z+1)+m*gamma*xm*yp*zm*aux(:)/n_avg
    pressure(:,x+1,y+1,z  )=pressure(:,x+1,y+1,z  )+m*gamma*xm*ym*zp*aux(:)/n_avg
    pressure(:,x+1,y+1,z+1)=pressure(:,x+1,y+1,z+1)+m*gamma*xm*ym*zm*aux(:)/n_avg

! This is the directed momentum; it will be subtracted off below
    aux2 = (/ rv%inf(4,i),rv%inf(5,i),rv%inf(6,i) /)
    
    momentum(:,x,y,z)      =momentum(:,x  ,y  ,z  )+m*gamma*xp*yp*zp*aux2(:)/n_avg
    momentum(:,x+1,y  ,z  )=momentum(:,x+1,y  ,z  )+m*gamma*xm*yp*zp*aux2(:)/n_avg
    momentum(:,x  ,y+1,z  )=momentum(:,x  ,y+1,z  )+m*gamma*xp*ym*zp*aux2(:)/n_avg
    momentum(:,x  ,y  ,z+1)=momentum(:,x  ,y  ,z+1)+m*gamma*xp*yp*zm*aux2(:)/n_avg
    momentum(:,x  ,y+1,z+1)=momentum(:,x  ,y+1,z+1)+m*gamma*xp*ym*zm*aux2(:)/n_avg
    momentum(:,x+1,y  ,z+1)=momentum(:,x+1,y  ,z+1)+m*gamma*xm*yp*zm*aux2(:)/n_avg
    momentum(:,x+1,y+1,z  )=momentum(:,x+1,y+1,z  )+m*gamma*xm*ym*zp*aux2(:)/n_avg
    momentum(:,x+1,y+1,z+1)=momentum(:,x+1,y+1,z+1)+m*gamma*xm*ym*zm*aux2(:)/n_avg

    velocity(:,x,y,z)      =velocity(:,x  ,y  ,z  )+xp*yp*zp*aux2(:)/n_avg
    velocity(:,x+1,y  ,z  )=velocity(:,x+1,y  ,z  )+xm*yp*zp*aux2(:)/n_avg
    velocity(:,x  ,y+1,z  )=velocity(:,x  ,y+1,z  )+xp*ym*zp*aux2(:)/n_avg
    velocity(:,x  ,y  ,z+1)=velocity(:,x  ,y  ,z+1)+xp*yp*zm*aux2(:)/n_avg
    velocity(:,x  ,y+1,z+1)=velocity(:,x  ,y+1,z+1)+xp*ym*zm*aux2(:)/n_avg
    velocity(:,x+1,y  ,z+1)=velocity(:,x+1,y  ,z+1)+xm*yp*zm*aux2(:)/n_avg
    velocity(:,x+1,y+1,z  )=velocity(:,x+1,y+1,z  )+xm*ym*zp*aux2(:)/n_avg
    velocity(:,x+1,y+1,z+1)=velocity(:,x+1,y+1,z+1)+xm*ym*zm*aux2(:)/n_avg

    density(x  ,y  ,z  )=density(x  ,y  ,z  )+xp*yp*zp/n_avg
    density(x+1,y  ,z  )=density(x+1,y  ,z  )+xm*yp*zp/n_avg
    density(x  ,y+1,z  )=density(x  ,y+1,z  )+xp*ym*zp/n_avg
    density(x  ,y  ,z+1)=density(x  ,y  ,z+1)+xp*yp*zm/n_avg
    density(x  ,y+1,z+1)=density(x  ,y+1,z+1)+xp*ym*zm/n_avg
    density(x+1,y  ,z+1)=density(x+1,y  ,z+1)+xm*yp*zm/n_avg
    density(x+1,y+1,z  )=density(x+1,y+1,z  )+xm*ym*zp/n_avg
    density(x+1,y+1,z+1)=density(x+1,y+1,z+1)+xm*ym*zm/n_avg

! MS: I cannot think of any reason why we would fall into this case
! for the current posible BCs.  Periodic obviously will not and
! conducting walls do not contribute a pressure in and of themselves.
! Hence mpx=mpy=mpz = 0 is expected.
    if ((mpx.ne.0) .or. (mpy.ne.0) .or. (mpz.ne.0)) then
      if ((my_pey==0 .and. y==0) .or. (my_pey==pey-1 .and. y==ny)) then
        tmp=yp; yp=ym; ym=tmp
	print *,'We should not be here (calc_p).'
      endif
    endif
  enddo

! transfer pressure in boundary layer to adjacent PEs
! Keep old, misleading routine name for historical continuity.
!  call bound_rho_j(pxx); call bound_rho_j(pyy); call bound_rho_j(pzz)
!  call bound_rho_j(pxy); call bound_rho_j(pyz); call bound_rho_j(pxz)
  call bound_rho_j(pressure(1,:,:,:))
  call bound_rho_j(pressure(2,:,:,:))
  call bound_rho_j(pressure(3,:,:,:))
  call bound_rho_j(pressure(4,:,:,:))
  call bound_rho_j(pressure(5,:,:,:))
  call bound_rho_j(pressure(6,:,:,:))
  call bound_rho_j(momentum(1,:,:,:))
  call bound_rho_j(momentum(2,:,:,:))
  call bound_rho_j(momentum(3,:,:,:))
  call bound_rho_j(velocity(1,:,:,:))
  call bound_rho_j(velocity(2,:,:,:))
  call bound_rho_j(velocity(3,:,:,:))
  call bound_rho_j(density)

! At this point the calculated p is actually total momentum = pressure
! + convection term.  Subtract out convection term here.
! MS: Make this a loop to avoid potentially dividing by zero density
  do x=0,nx+1; do y=0,ny+1; do z=0,nz+1
    if (density(x,y,z) .ne. 0.) then
      pressure(1,x,y,z) = pressure(1,x,y,z) - &
    		      momentum(1,x,y,z)*velocity(1,x,y,z)/density(x,y,z)
      pressure(2,x,y,z) = pressure(2,x,y,z) - &
    		      momentum(2,x,y,z)*velocity(2,x,y,z)/density(x,y,z)
      pressure(3,x,y,z) = pressure(3,x,y,z) - &
    		      momentum(3,x,y,z)*velocity(3,x,y,z)/density(x,y,z)
      pressure(4,x,y,z) = pressure(4,x,y,z) - &
    		      momentum(1,x,y,z)*velocity(2,x,y,z)/density(x,y,z)
      pressure(5,x,y,z) = pressure(5,x,y,z) - &
    		      momentum(2,x,y,z)*velocity(3,x,y,z)/density(x,y,z)
      pressure(6,x,y,z) = pressure(6,x,y,z) - &
    		      momentum(1,x,y,z)*velocity(3,x,y,z)/density(x,y,z)
    else
      pressure(:,x,y,z) = 0.
    endif
  enddo; enddo; enddo

  call stop_timer(t_calc_p,n_calc_p)
End Subroutine calc_p

!-----------------------------------------------------------------------------
!                         3D-boundary condition
!-----------------------------------------------------------------------------

! transfer charge or current density from boundary layer to adjacent box
! periodic boundary conditions, unless non_periodic() == .true. 
! (called by calc_rho, calc_j, and calc_p)

Subroutine bound_rho_j(f)
  Use pe_env ! Contains also mpif.h
  Implicit None

  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: f
  Real(kind=drk), Dimension(0:ny+1,0:nz+1) :: tmpxs, tmpxr
  Real(kind=drk), Dimension(1:nx,  0:nz+1) :: tmpys, tmpyr
  Real(kind=drk), Dimension(1:nx,  1:ny  ) :: tmpzs, tmpzr
  Logical :: non_periodic
  Integer :: x, y, z, icnt
  Integer, Dimension(MPI_STATUS_SIZE) :: mpi_status
  Integer :: mpi_err


! delete exterior boundary layers in y
  if (non_periodic()) then
    if (my_pey==0) then
      do x=0,nx+1; do z=0,nz+1; f(x,0,z)=0.; enddo; enddo
    endif
    if (my_pey==pey-1) then
      do x=0,nx+1; do z=0,nz+1; f(x,ny+1,z)=0.; enddo; enddo
    endif
  endif

! Exchange in X-Direction

  icnt = (ny+2)*(nz+2)

  tmpxs(0:ny+1,0:nz+1) = f(0,0:ny+1,0:nz+1)
  call MPI_Sendrecv(tmpxs,icnt,mpi_drk,nb_pe(-1,0,0),111, &
                    tmpxr,icnt,mpi_drk,nb_pe( 1,0,0),111, &
                    MPI_COMM_WORLD,mpi_status,mpi_err)
  f(nx,0:ny+1,0:nz+1) = f(nx,0:ny+1,0:nz+1) + tmpxr(0:ny+1,0:nz+1)

  tmpxs(0:ny+1,0:nz+1) = f(nx+1,0:ny+1,0:nz+1)
  call MPI_Sendrecv(tmpxs,icnt,mpi_drk,nb_pe( 1,0,0),222, &
                    tmpxr,icnt,mpi_drk,nb_pe(-1,0,0),222, &
                    MPI_COMM_WORLD,mpi_status,mpi_err)
  f(1,0:ny+1,0:nz+1) = f(1,0:ny+1,0:nz+1) + tmpxr(0:ny+1,0:nz+1)

! Exchange in Y-Direction

  icnt = nx*(nz+2)

  tmpys(1:nx,0:nz+1) = f(1:nx,0,0:nz+1)
  call MPI_Sendrecv(tmpys,icnt,mpi_drk,nb_pe(0,-1,0),333, &
                    tmpyr,icnt,mpi_drk,nb_pe(0, 1,0),333, &
                    MPI_COMM_WORLD,mpi_status,mpi_err)
  f(1:nx,ny,0:nz+1) = f(1:nx,ny,0:nz+1) + tmpyr(1:nx,0:nz+1)

  tmpys(1:nx,0:nz+1) = f(1:nx,ny+1,0:nz+1)
  call MPI_Sendrecv(tmpys,icnt,mpi_drk,nb_pe(0, 1,0),444, &
                    tmpyr,icnt,mpi_drk,nb_pe(0,-1,0),444, &
                    MPI_COMM_WORLD,mpi_status,mpi_err)
  f(1:nx,1,0:nz+1) = f(1:nx,1,0:nz+1) + tmpyr(1:nx,0:nz+1)

! Exchange in Z-Direction

  icnt = nx*ny

  tmpzs(1:nx,1:ny) = f(1:nx,1:ny,0)
  call MPI_Sendrecv(tmpzs,icnt,mpi_drk,nb_pe(0,0,-1),555, &
                    tmpzr,icnt,mpi_drk,nb_pe(0,0, 1),555, &
                    MPI_COMM_WORLD,mpi_status,mpi_err)
  f(1:nx,1:ny,nz) = f(1:nx,1:ny,nz) + tmpzr(1:nx,1:ny)

  tmpzs(1:nx,1:ny) = f(1:nx,1:ny,nz+1)
  call MPI_Sendrecv(tmpzs,icnt,mpi_drk,nb_pe(0,0, 1),666, &
                    tmpzr,icnt,mpi_drk,nb_pe(0,0,-1),666, &
                    MPI_COMM_WORLD,mpi_status,mpi_err)
  f(1:nx,1:ny,1) = f(1:nx,1:ny,1) + tmpzr(1:nx,1:ny)

  return
End Subroutine bound_rho_j

!-----------------------------------------------------------------------------
!                      redistribute particles on PEs
!-----------------------------------------------------------------------------


Subroutine redistribute(rv,np)
! redistributes particles on PEs according to location in x space
! (called by stepx)

  Use partfield
  Use pe_env ! Contains also mpif.h
  Use timer
  Implicit none

  Type(partdata) :: rv
  Integer(kind=prk), Dimension(maxparticles) :: rp

  Integer, Parameter :: maxbuff = 60000
  Type dertype2
    Real(kind=prk), Dimension(0:6,maxbuff) :: inf
    Integer(kind=8) :: tag(maxbuff)
  End Type dertype2
  Type(dertype2) :: sendbuff,recvbuff
  Integer, Dimension(maxbuff) :: indarr

  Integer :: np, nps, npr, npnew, icnt, ip, i, iproc, iprocs, iprocr,j
  Integer, Dimension(0:pex*pey*pez-1) :: ipdist, ipsend, ipstart, ipsort
  Integer, Dimension(MPI_STATUS_SIZE) :: mpi_status
  Integer :: mpi_err
  Integer :: maxi, indi, fillin
  Real(kind=drk) :: overflow

  Integer :: procval
  Logical :: slow_ex, again, bigjump
!  Real(kind=drk) :: bigjump

  Integer :: slow_index

  call start_timer()

! NEW: Older versions of this procedure tried to pass particles
! between each possible pair of processors.  For large N that is painful.
! In many cases one need only consider nearest neighbor processors, the
! number of which is independent of the system size.

! There must be at least three processors in a dimension for the
! fast passing model to not pass the same particles twice.  That would
! be bad, so check for it here.  Otherwise set procval to be the number
! of nearest neighbors. Somewhat wasteful to check each run of the 
! subroutine, but easier.

! procval will be reset later if slow_ex = .true.
  slow_ex = .false.
#if (nz ==1 && pez ==1)
  if (pex <3 .or. pey < 3) slow_ex = .true.
  procval = 8
#else
  if (pex <3 .or. pey < 3 .or. pez <3) slow_ex = .true.
  procval = 26
#endif

! Calculate new PE number for every particle
! MS: Commented out RJs lines since if rp(i) is out of range, there is
! another problem that dumping the particles into a random processor
! will not solve.

! MS: Calculate ipdist here --- the number of particles that belong on
! each processor.  The important number is which particles belong on a
! processor other than the current one.  Calculating it here
! eliminates a loop over np within the main do loop.

  ipdist(:) = 0
  do i=1,np
#if (nz ==1 && pez ==1)
    rp(i)=int((rv%inf(1,i)/lx)*pex)+&
	  int((rv%inf(2,i)/ly)*pey)*pex
#else
    rp(i)=int((rv%inf(1,i)/lx)*pex)+&
          int((rv%inf(2,i)/ly)*pey)*pex+&
          int((rv%inf(3,i)/lz)*pez)*pex*pey
#endif
    ipdist(rp(i)) = ipdist(rp(i)) + 1

!  RJ: Safety first !!!
!    if(rp(i) < 0) rp(i) = 0
!    if(rp(i) >= nprocs) rp(i) = nprocs-1
  enddo

! MS: If the relativistic flag is set it is impossible for particles
! to move more than one processor in a given timestep because their
! velocity is limited to c.  Make that explicit here, but make an
! exception for the case of t=0.

! MS: The short code only runs if relativistic and t > 0.  To make
! that work we define a dummy variable slow_index.  If it is greater
! than 0, run the slow version. 
#ifdef relativistic
    slow_index = 0
#else
    slow_index = 1
#endif
    if (t .eq. 0.) slow_index = slow_index + 1

! MS: Even if non-relativistic, the fast model is still possible.
    if (slow_index .gt. 0) then
       ! NEW.  If any particles are to be passed to a processor other than a
       ! neighbor, default to the old passing model.  This should be rare, 
       ! except at t = 0 (if the init routine has dumped particles on the 
       ! grid willy-nilly).
       bigjump = .false.
       do i = 0,nprocs-1
          if (.not. any(nb_pe==i)) then
             if (ipdist(i) .gt. 0) bigjump = .true.
             exit     ! No need to waste time once one is found.
          endif
       enddo
       bigjump = reducesum_logical(bigjump)
       call MPI_Bcast(bigjump,1,mpi_logical,0,MPI_COMM_WORLD,mpi_err)
       if (bigjump) slow_ex = .true.
    endif

  npr = 0  ! Number of particles in receive buffer, none at the beginning

  again = .true.

! MS: The start of the big loop.
  do

! Loop until redistribution is done
    if(.not. again) exit

!   For every remote PE calculate how many particles for that PE go into
!   the send buffer and their start positions in send buffer.
!   If not all particles that must be sent fit into the send buffer,
!   the number of particles to be sent is limited to the size of the
!   send buffer in this turn and the again flag is set.

    nps = 0        ! Number of particles in send buffer
    ipsend(:)  = 0 ! Number of particles to send to a given PE
    ipstart(:) = 0 ! Start position in send buffer (0 based!!!)
    again = .false.     ! Flag if we have to loop again

    do i=1,nprocs-1
      iproc = mod(myproc+i,nprocs)
      ipstart(iproc) = nps
      if(nps+ipdist(iproc) > maxbuff) then
!       Send buffer too small to exchange all particles in this turn
        ipsend(iproc) = maxbuff-nps
        again = .true.
      else
        ipsend(iproc) = ipdist(iproc)
      endif
      nps = nps+ipsend(iproc)
    enddo

!   Sort particles to be sent into the send buffer.
    ipsort(:) = 0  ! Auxiliary array for sorting.  
		   ! Equal to no. of particles going to a remote PE.
    npnew = 0      ! New number of particles in particle buffer

!   MS: Rewrote to improve efficiency.  Old version collapsed every
!   element of rv downwards as sorted items were removed.  indarr now
!   saves the indices of the particles moved to sendbuff.  The last
!   element of rv that was not itself sent is then moved to the spot
!   vacated by the last element of indarr.  And voila: A new rv that
!   contains particles from 1 to npnew.

!   New variable
    indi = 1
    do i=1,np
      ip = rp(i)
      ! MS: If particle belongs on this PE, or too many particles 
      ! have already been moved.
      if (ip == myproc .or. ipsort(ip)>=ipsend(ip)) then
        npnew = npnew+1
      else
        indarr(indi) = i
        indi = indi+1
        ipsort(ip) = ipsort(ip)+1
        sendbuff%inf(0,  ipstart(ip)+ipsort(ip)) = ip
        sendbuff%inf(1:6,ipstart(ip)+ipsort(ip)) = rv%inf(1:6,i)
        sendbuff%tag(ipstart(ip)+ipsort(ip)) = rv%tag(i)
        ! MS: Update ipdist.  Note that we do not care if the ipdist
        ! count of the current processor is wrong; instead only the
        ! count for other processors matters.
        ipdist(ip) = ipdist(ip)-1
      endif
    enddo

!  WCM: Close gaps in rv left by particles which are in sendbuff now.
!       Vacant places are filled in ascending indarr-order by taking
!       particles from the end of rv.
    maxi = np
    indi=indi-1
    fillin=1
    if(indi > 0) then
      do
        if(maxi==indarr(indi)) then
	  maxi=maxi-1
	  indi=indi-1
	  if (indi<fillin) exit
        else
	  rv%inf(1:6,indarr(fillin)) = rv%inf(1:6,maxi)
	  rv%inf(1:6,maxi) = 0.
	  rv%tag(indarr(fillin)) = rv%tag(maxi)
	  rv%tag(maxi) = 0
	  rp(indarr(fillin)) =rp(maxi)
	  maxi=maxi-1
	  fillin = fillin+1
	  if (fillin > indi) exit
	endif
      enddo
    endif

    np = npnew

!   Exchange particles
! NEW.  If the slow exchange model is necessary, step over every processor.
    if (slow_ex) procval = nprocs-1

    do i=1,procval
! NEW.  Step over processors correctly.  For slow case, step over
! everything but myself, for fast case step over nearest neighbors
! (defined in modules.F90)
      if (slow_ex) then
        iprocs = mod(myproc+i,nprocs)         ! Number of PE to send to
        iprocr = mod(myproc+nprocs-i,nprocs)  ! Number of PE to receive from
      else
#if (nz == 1 && pez == 1)
        iprocs = alt_nb_2d(i)
        iprocr = alt_nb_2d(9-i)
#else
        iprocs = alt_nb_3d(i)
        iprocr = alt_nb_3d(27-i)
#endif
      endif

! Exchange the number of particles we will send in this turn
      call MPI_Sendrecv (ipsend(iprocs),1,MPI_INTEGER,iprocs,i, &
        npr,1,MPI_INTEGER,iprocr,i,MPI_COMM_WORLD, &
        mpi_status,mpi_err)

! MS: Although it looks like only sendbuff(0,:) is being sent, that is
! actually just a pointer to the start of the array containing the
! 7*ipsend(iprocs) elements.
      call MPI_Sendrecv ( &
        sendbuff%inf(0,ipstart(iprocs)+1),7*ipsend(iprocs),mpi_prk,iprocs,i, &
        recvbuff%inf,7*npr,mpi_prk,iprocr,i,MPI_COMM_WORLD, &
        mpi_status,mpi_err)

! Now sending particle tag
      call MPI_Sendrecv ( &
       sendbuff%tag(ipstart(iprocs)+1),ipsend(iprocs),mpi_integer8,iprocs,i, &
        recvbuff%tag,npr, mpi_integer8, iprocr, i, MPI_COMM_WORLD, &
        mpi_status, mpi_err)

!   Check for particle buffer overflow, exit if that happens
      if (np+npr > maxparticles) then
        write(6,*) &
          '***** redistribute: particle buffer overflow, abort *****', &
		np, npr, myproc,i,slow_ex,ipsend(iprocs)
        call flush(6)
        call exitallpes()
      endif

!     Store the particles received in the particles buffer
      rv%inf(1:6,np+1:np+npr) = recvbuff%inf(1:6,1:npr)
      rv%tag(np+1:np+npr) = recvbuff%tag(1:npr)
      rp(np+1:np+npr)     = recvbuff%inf(0,  1:npr)
      np = np+npr
      npr = 0
    enddo

    again = reducesum_logical(again)
    call MPI_Bcast(again,1,mpi_logical,0,MPI_COMM_WORLD,mpi_err)
  enddo

 call stop_timer(t_redis,n_redis)

End Subroutine redistribute


!-----------------------------------------------------------------------------
!                      Sort particles for better cache usage
!-----------------------------------------------------------------------------

Subroutine partsort(rv,np)

  Use pe_env
  Use partfield
  Use timer

  Implicit none
  Type(partdata) :: rv
  Integer :: np

  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)

  Integer(kind=prk), Dimension(maxparticles) :: nc
  Type dertype3
    Real(kind=prk), Dimension(6) :: inf
    Integer(kind=8) :: tag    
  End Type dertype3
  Type(dertype3) :: rvx,rvs
  Integer :: x, y, z, i, lenold, lennew, istart, nl, ncx
  Integer, Dimension(0:(nx+1)*(ny+1)*(nz+1)) :: idx

  call start_timer()

! Calculate the cell number for each particle (in nc)
! Calculate how many particles go into every cell (in idx)
! MS: Combine the two into one loop over np.
  idx(:) = 0
  do i=1,np
    x=rv%inf(1,i)/dx-my_pex*nx+0.5
    y=rv%inf(2,i)/dy-my_pey*ny+0.5
#if (nz ==1 && pez ==1) 
    nc(i) = x + y*(nx+1)
#else
    z=rv%inf(3,i)/dz-my_pez*nz+0.5
    nc(i) = x + y*(nx+1) + z*(nx+1)*(ny+1)
#endif
    idx(nc(i)) = idx(nc(i)) + 1
  enddo

! Calculate the starting index of every cell in the (sorted) particle array

  lenold = idx(0)
  idx(0) = 1
  do i=1,(nx+1)*(ny+1)*(nz+1)
    lennew = idx(i)
    idx(i) = idx(i-1)+lenold
    lenold = lennew
  enddo

! Sort the particles by cell number
! The tricky part here ist that we have to do that inplace.
! If we could use a new array for the sorted particles, the following would be
! as simple as:
!
!   do i=1,np
!     nl = idx(nc(i))
!     idx(nc(i)) = idx(nc(i))+1
!     rv_sorted(:,nl) = rv%inf(:,i)
!   enddo
!
! The basic description of the inplace sorting is:
!
! Loop until all particles are sorted:
!   - fetch the next not yet sorted particle (and mark its location as empty)
!   - calculate the new location of that particle
!   - put the particle into its new location, fetch the particle which was
!     at that location and repeat the above unless new location was marked empty

  istart = 1
  do while(.true.)

    ! Search next particle which is not yet sorted

    do i=istart,np
      if(nc(i)>=0) exit
    enddo

    ! Check for end of sort, update istart

    if(i>np) exit
    istart = i

    ncx = nc(i)
    nc(i) = -1  ! Mark as empty
    rvx%inf = rv%inf(:,i)
    rvx%tag = rv%tag(i)

    do while(ncx /= -1)

      ! Calculate the new (=sorted) location of current particle

      nl = idx(ncx)
      idx(ncx) = idx(ncx)+1

      ! Place current particle into its new location, make particle
      ! at this location to new current particle
      ! Loop will finish if the location was marked as empty

      ncx = nc(nl)
      nc(nl) = -2  ! Mark as sorted

      rvs%inf(:) = rv%inf(:,nl)
      rvs%tag = rv%tag(nl)
      rv%inf(:,nl) = rvx%inf(:)
      rv%tag(nl) = rvx%tag
      rvx%inf(:) = rvs%inf(:)
      rvx%tag = rvs%tag

    enddo

  enddo

  call stop_timer(t_partsort,n_partsort)

End Subroutine partsort
