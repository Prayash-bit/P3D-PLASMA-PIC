!**************************************************************************
!                   3D particle code: particle dynamics
!                           Andreas Zeiler, 1999
!
!                        LATEST CHANGE: May 3, 2001
!
!*****************************************************************************

#include "param"
#ifndef useweights
#define weight 1
#endif

! assign unique number to each set of boundary conditions
! MS: For now only periodic is used below.
#define periodic 0
#define gem_reconnection 1
#define gem_3d 2

! Calculate the grid point below/to the left of a particle.
define(GRIDX,&
    `#'ifdef qspline
      int((rv%inf(1,i)/lx)*pex*nx - my_pex*nx + 1)
      xm = (rv%inf(1,i)/lx)*pex*nx-my_pex*nx+0.5-x
      xp  = 0.75 - xm**2
      xpr = 0.5 * (0.5+xm)**2
      xpl = 0.5 * (0.5-xm)**2
    `#'elif defined zspline
      int((rv%inf(1,i)/lx)*pex*nx - my_pex*nx + 1)
    `#'else
      int(rv%inf(1,i)/dx-my_pex*nx+0.5)
      xm = rv%inf(1,i)/dx-my_pex*nx+0.5-x
      xp=1.-xm
    `#'endif
)

define(GRIDY,&
    `#'ifdef qspline
      int((rv%inf(2,i)/ly)*pey*ny - my_pey*ny + 1)
      ym = (rv%inf(2,i)/ly)*pey*ny-my_pey*ny+0.5-y
      yp  = 0.75 - ym**2
      ypr = 0.5 * (0.5+ym)**2
      ypl = 0.5 * (0.5-ym)**2
    `#'elif defined zspline
      int((rv%inf(2,i)/ly)*pey*ny - my_pey*ny + 1)
    `#'else
      int(rv%inf(2,i)/dy-my_pey*ny+0.5)
      ym = rv%inf(2,i)/dy-my_pey*ny+0.5-y
      yp=1.-ym
    `#'endif
)

! Making 2D a special case improves speed.
define(GRIDZ,&
    `#'if (nz ==1 && pez ==1)
      0
      zm = 1.
      zp = 0.
    `#'else
      `#'ifdef qspline
        int((rv%inf(3,i)/lz)*pez*nz - my_pez*nz + 1)
        zm = (rv%inf(3,i)/lz)*pez*nz-my_pez*nz+0.5-z
        zp  = 0.75 - zm**2
        zpr = 0.5 * (0.5+zm)**2
        zpl = 0.5 * (0.5-zm)**2
      `#'elif defined zspline
        int((rv%inf(3,i)/lz)*pez*nz - my_pez*nz + 1)
      `#'else
        int(rv%inf(3,i)/dz-my_pez*nz+0.5)
        zm = rv%inf(3,i)/dz-my_pez*nz+0.5-z
        zp=1.-zm
      `#'endif
    `#'endif
)


! Template for calculating grid quantities.  Input 1 is the name of
! the quantity.  Because some things (e.g., pressure) have an extra
! index at the front to deal with multiple components the syntax is a
! little weird.  The second input is the moment of the distribution
! function.
define(TOGRIDTEMPLATE,
    `#'ifdef qspline
      `#'if (nz ==1 && pez ==1)
        `$1x  ,y  ,z+1$3  =$1x  ,y  ,z+1$3   + ($2*xp *yp) /n_avg
         $1x+1,y  ,z+1$3  =$1x+1,y  ,z+1$3   + ($2*xpr*yp) /n_avg
         $1x-1,y  ,z+1$3  =$1x-1,y  ,z+1$3   + ($2*xpl*yp) /n_avg
         $1x  ,y+1,z+1$3  =$1x  ,y+1,z+1$3   + ($2*xp *ypr)/n_avg
         $1x  ,y-1,z+1$3  =$1x  ,y-1,z+1$3   + ($2*xp *ypl)/n_avg
         $1x+1,y+1,z+1$3  =$1x+1,y+1,z+1$3   + ($2*xpr*ypr)/n_avg
         $1x-1,y-1,z+1$3  =$1x-1,y-1,z+1$3   + ($2*xpl*ypl)/n_avg
         $1x-1,y+1,z+1$3  =$1x-1,y+1,z+1$3   + ($2*xpl*ypr)/n_avg
         $1x+1,y-1,z+1$3  =$1x+1,y-1,z+1$3   + ($2*xpr*ypl)/n_avg'
      `#'else
        `$1x  ,y  ,z$3  =$1x  ,y  ,z$3   + $2*xp *yp *zp/n_avg
         $1x+1,y  ,z$3  =$1x+1,y  ,z$3   + $2*xpr*yp *zp/n_avg
         $1x-1,y  ,z$3  =$1x-1,y  ,z$3   + $2*xpl*yp *zp/n_avg
         $1x  ,y+1,z$3  =$1x  ,y+1,z$3   + $2*xp *ypr*zp/n_avg
         $1x  ,y-1,z$3  =$1x  ,y-1,z$3   + $2*xp *ypl*zp/n_avg
         $1x+1,y+1,z$3  =$1x+1,y+1,z$3   + $2*xpr*ypr*zp/n_avg
         $1x-1,y-1,z$3  =$1x-1,y-1,z$3   + $2*xpl*ypl*zp/n_avg
         $1x-1,y+1,z$3  =$1x-1,y+1,z$3   + $2*xpl*ypr*zp/n_avg
         $1x+1,y-1,z$3  =$1x+1,y-1,z$3   + $2*xpr*ypl*zp/n_avg

         $1x  ,y  ,z+1$3 =$1x  ,y  ,z+1$3 + $2*xp *yp *zpr/n_avg
         $1x+1,y  ,z+1$3 =$1x+1,y  ,z+1$3 + $2*xpr*yp *zpr/n_avg
         $1x-1,y  ,z+1$3 =$1x-1,y  ,z+1$3 + $2*xpl*yp *zpr/n_avg
         $1x  ,y+1,z+1$3 =$1x  ,y+1,z+1$3 + $2*xp *ypr*zpr/n_avg
         $1x  ,y-1,z+1$3 =$1x  ,y-1,z+1$3 + $2*xp *ypl*zpr/n_avg
         $1x+1,y+1,z+1$3 =$1x+1,y+1,z+1$3 + $2*xpr*ypr*zpr/n_avg
         $1x-1,y-1,z+1$3 =$1x-1,y-1,z+1$3 + $2*xpl*ypl*zpr/n_avg
         $1x-1,y+1,z+1$3 =$1x-1,y+1,z+1$3 + $2*xpl*ypr*zpr/n_avg
         $1x+1,y-1,z+1$3 =$1x+1,y-1,z+1$3 + $2*xpr*ypl*zpr/n_avg

         $1x  ,y  ,z-1$3 =$1x  ,y  ,z-1$3 + $2*xp *yp *zpl/n_avg
         $1x+1,y  ,z-1$3 =$1x+1,y  ,z-1$3 + $2*xpr*yp *zpl/n_avg
         $1x-1,y  ,z-1$3 =$1x-1,y  ,z-1$3 + $2*xpl*yp *zpl/n_avg
         $1x  ,y+1,z-1$3 =$1x  ,y+1,z-1$3 + $2*xp *ypr*zpl/n_avg
         $1x  ,y-1,z-1$3 =$1x  ,y-1,z-1$3 + $2*xp *ypl*zpl/n_avg
         $1x+1,y+1,z-1$3 =$1x+1,y+1,z-1$3 + $2*xpr*ypr*zpl/n_avg
         $1x-1,y-1,z-1$3 =$1x-1,y-1,z-1$3 + $2*xpl*ypl*zpl/n_avg
         $1x-1,y+1,z-1$3 =$1x-1,y+1,z-1$3 + $2*xpl*ypr*zpl/n_avg
         $1x+1,y-1,z-1$3 =$1x+1,y-1,z-1$3 + $2*xpr*ypl*zpl/n_avg'
      `#'endif
    `#'elif defined zspline
        `$1x,y,z$3 =$1x,y,z$3 + $2/n_avg'	
    `#'else
      `#'if (nz ==1 && pez ==1)
        `$1x  ,y  ,z+1 $3 =$1x  ,y  ,z+1$3 + $2*xp*yp/n_avg
         $1x+1,y  ,z+1 $3 =$1x+1,y  ,z+1$3 + $2*xm*yp/n_avg
         $1x  ,y+1,z+1 $3 =$1x  ,y+1,z+1$3 + $2*xp*ym/n_avg
         $1x+1,y+1,z+1 $3 =$1x+1,y+1,z+1$3 + $2*xm*ym/n_avg'
      `#'else
        `$1x  ,y  ,z   $3 =$1x  ,y  ,z   $3 + $2*xp*yp*zp/n_avg
         $1x+1,y  ,z   $3 =$1x+1,y  ,z   $3 + $2*xm*yp*zp/n_avg
         $1x  ,y+1,z   $3 =$1x  ,y+1,z   $3 + $2*xp*ym*zp/n_avg
         $1x  ,y  ,z+1 $3 =$1x  ,y  ,z+1 $3 + $2*xp*yp*zm/n_avg
         $1x  ,y+1,z+1 $3 =$1x  ,y+1,z+1 $3 + $2*xp*ym*zm/n_avg
         $1x+1,y  ,z+1 $3 =$1x+1,y  ,z+1 $3 + $2*xm*yp*zm/n_avg
         $1x+1,y+1,z   $3 =$1x+1,y+1,z   $3 + $2*xm*ym*zp/n_avg
         $1x+1,y+1,z+1 $3 =$1x+1,y+1,z+1 $3 + $2*xm*ym*zm/n_avg'
      `#'endif
    `#'endif
)

! Template for calculating the fields at a particle from the values at
! the surrounding grid vertices.
define(FROMGRIDTEMPLATE,&
    `#'ifdef qspline
      `#'if (nz ==1 && pez ==1)
        ($1(x  ,y  ,z  )*xp *yp  + &
         $1(x+1,y  ,z  )*xpr*yp  + &
         $1(x-1,y  ,z  )*xpl*yp  + &
         $1(x  ,y+1,z  )*xp *ypr + &
         $1(x+1,y+1,z  )*xpr*ypr + &
         $1(x-1,y+1,z  )*xpl*ypr + &
         $1(x  ,y-1,z  )*xp *ypl + &
         $1(x+1,y-1,z  )*xpr*ypl + &
         $1(x-1,y-1,z  )*xpl*ypl)
      `#'else
        ($1(x  ,y  ,z  )*xp *yp *zp  + &
         $1(x+1,y  ,z  )*xpr*yp *zp  + &
         $1(x-1,y  ,z  )*xpl*yp *zp  + &
         $1(x  ,y+1,z  )*xp *ypr*zp  + &
         $1(x+1,y+1,z  )*xpr*ypr*zp  + &
         $1(x-1,y+1,z  )*xpl*ypr*zp  + &
         $1(x  ,y-1,z  )*xp *ypl*zp  + &
         $1(x+1,y-1,z  )*xpr*ypl*zp  + &
         $1(x-1,y-1,z  )*xpl*ypl*zp  + &
         $1(x  ,y  ,z+1)*xp *yp *zpr + &
         $1(x+1,y  ,z+1)*xpr*yp *zpr + &
         $1(x-1,y  ,z+1)*xpl*yp *zpr + &
         $1(x  ,y+1,z+1)*xp *ypr*zpr + &
         $1(x+1,y+1,z+1)*xpr*ypr*zpr + &
         $1(x-1,y+1,z+1)*xpl*ypr*zpr + &
         $1(x  ,y-1,z+1)*xp *ypl*zpr + &
         $1(x+1,y-1,z+1)*xpr*ypl*zpr + &
         $1(x-1,y-1,z+1)*xpl*ypl*zpr + &
         $1(x  ,y  ,z-1)*xp *yp *zpl + &
         $1(x+1,y  ,z-1)*xpr*yp *zpl + &
         $1(x-1,y  ,z-1)*xpl*yp *zpl + &
         $1(x  ,y+1,z-1)*xp *ypr*zpl + &
         $1(x+1,y+1,z-1)*xpr*ypr*zpl + &
         $1(x-1,y+1,z-1)*xpl*ypr*zpl + &
         $1(x  ,y-1,z-1)*xp *ypl*zpl + &
         $1(x+1,y-1,z-1)*xpr*ypl*zpl + &
         $1(x-1,y-1,z-1)*xpl*ypl*zpl)
      `#'endif
    `#'elif defined zspline
        ($1(x,y,z))
    `#'else
      `#'if (nz ==1 && pez ==1)
        ($1(x  ,y  ,z+1)*xp*yp + &
         $1(x+1,y  ,z+1)*xm*yp + &
         $1(x  ,y+1,z+1)*xp*ym + &
         $1(x+1,y+1,z+1)*xm*ym) 
      `#'else
        ($1(x  ,y  ,z  )*xp*yp*zp + $1(x  ,y  ,z+1)*xp*yp*zm + &
         $1(x+1,y  ,z  )*xm*yp*zp + $1(x+1,y  ,z+1)*xm*yp*zm + &
         $1(x  ,y+1,z  )*xp*ym*zp + $1(x  ,y+1,z+1)*xp*ym*zm + &
         $1(x+1,y+1,z  )*xm*ym*zp + $1(x+1,y+1,z+1)*xm*ym*zm)   
      `#'endif
    `#'endif
)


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
  Type(rvtype) :: rv
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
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
    rv%inf(1:3,i)=rv%inf(1:3,i)+0.5*(dt)*rv%inf(4:6,i)
					 
! Deal with the y boundary.  Either wrap particles (if periodic) 
! or reflect from the walls.  If exactly at ly in latter case, move 
! slightly away from boundary to prevent particle from being moved
! to y=0.
#if (boundary_condition == periodic)
    if(rv%inf(2,i)<0. .or. rv%inf(2,i)>=ly) &
    		      rv%inf(2,i)=mod(rv%inf(2,i)+ly,real(ly,prk))
#else
    do while(rv%inf(2,i) .lt. 0. .or. rv%inf(2,i) .ge. ly)
      if (rv%inf(2,i) .lt. 0.) then
        rv%inf(2,i)=-rv%inf(2,i)
      else if (rv%inf(2,i) .gt. ly) then
        rv%inf(2,i)=2*ly-rv%inf(2,i)
      else
        rv%inf(2,i) = ly - spacing(real(ly,prk))
      endif

      rv%inf(4,i)=ix*rv%inf(4,i)
      rv%inf(5,i)=iy*rv%inf(5,i)
      rv%inf(6,i)=iz*rv%inf(6,i)
    enddo
#endif

! Deal with the x and z boundaries.
! Note that the F90 version of mod behaves weirdly for negative
! numbers.  Rather than the somewhat inelegant +lx I could use modulo,
! but the latter is much slower and prone to round-off problems.
! Another option, rv = rv - floor(rv/lx)*lx is attractive but slightly
! slower, presumably because the floors must be done every time.
    if(rv%inf(1,i)<0. .or. rv%inf(1,i)>=lx) &
    		      rv%inf(1,i)=mod(rv%inf(1,i)+lx,real(lx,prk))
    if(rv%inf(3,i)<0. .or. rv%inf(3,i)>=lz) &
    		      rv%inf(3,i)=mod(rv%inf(3,i)+lz,real(lz,prk))

! Record the positions of interesting particles.
    if (printtag) then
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

Subroutine stepv(rv,np)
! steps particle velocities by dt 
! rv vector with positions and velocities, np number of particles on PE
! with charge_in and mass_in.  Note that negatively charged particles
! have masses normalized to m_e, positively charged to 1.

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(rvtype) :: rv
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Integer :: np,i,x,y,z,m,n
  Real(kind=drk) :: ex,ey,ez,bx,by,bz
  Real(kind=drk) :: gamma,xp,yp,zp,xm,ym,zm,a,xpr,xpl,ypr,ypl,zpr,zpl
  Real(kind=drk), Dimension(3) :: tmp
  Integer :: charge_sign
  Real(kind=drk) :: charge,mass,basecharge,basemass
				   
  call start_timer()
! smooth electric field, update boundary layers
#ifdef smooth_e_j_rho
  call smooth_e(e1x,e1y,e1z,esx,esy,esz)
#endif
#ifndef smooth_e_j_rho
  esx = e1x ; esy = e1y ; esz = e1z
#endif
  call bound_e(esx,esy,esz)
  call bound_b(b1x,b1y,b1z) 

! All particles in same rv have same charge sign.  Extract charge sign
! bit here and convert to +1 or -1.
  charge_sign = -2*ibits(rv%tag(1),63,1) + 1

! Negative charged particles have mass normalized to m_e
  if (charge_sign .eq. -1) then
    mass = real(m_e,kind=drk)
    charge = real(-1,kind=drk)
  else if (charge_sign .eq. 1) then
    mass = real(1,kind=drk)
    charge = real(1,kind=drk)
  else
    print *, 'We should not be here (stepv)',charge_sign
  endif
! basecharge and basemass are only used if mult_species is set
  basecharge = charge
  basemass = mass
! omp parallel
  do i=1, np
    x = GRIDX
    y = GRIDY
    z = GRIDZ

! Unlike moment routines (calc_rho, calc_j, calc_p) we need not 
! differentiate between particle types.  They all need to be advanced
! in velocity.  Hence no if statement here. Including
! 0.5*charge*dt/mass in E and B makes the later equations simpler.
#ifdef mult_species
    charge = basecharge*ibits(rv%tag(i),60,3)
    mass = basemass*ibits(rv%tag(i),56,4)
#endif

! reduce rotation angle from magnetic field by factor gamma			    
    ex = FROMGRIDTEMPLATE(esx)
    ex = ex*(dt)/(2*mass)*charge
    ey = FROMGRIDTEMPLATE(esy)
    ey = ey*(dt)/(2*mass)*charge
    ez = FROMGRIDTEMPLATE(esz)
    ez = ez*(dt)/(2*mass)*charge
    bx = FROMGRIDTEMPLATE(b1x)
    bx = bx*(dt)/(2*mass)*charge
    by = FROMGRIDTEMPLATE(b1y)
    by = by*(dt)/(2*mass)*charge
    bz = FROMGRIDTEMPLATE(b1z)
    bz = bz*(dt)/(2*mass)*charge

#ifdef relativistic
! Calculate gamma for all particles at once.
    gamma = 1/sqrt(1-(rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2)
#else
    gamma = 1.
#endif
		    
! first half of electric impulse
    rv%inf(4,i) = gamma*rv%inf(4,i) + ex
    rv%inf(5,i) = gamma*rv%inf(5,i) + ey
    rv%inf(6,i) = gamma*rv%inf(6,i) + ez

! magnetic rotation, matrix A: transpose a1, inverse a2/a
#ifdef relativistic
! reduce rotation angle by factor gamma
    gamma = sqrt(1+(rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2)
    bx = bx/gamma
    by = by/gamma
    bz = bz/gamma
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
    rv%inf(4,i) = rv%inf(4,i) + ex
    rv%inf(5,i) = rv%inf(5,i) + ey
    rv%inf(6,i) = rv%inf(6,i) + ez

#ifdef relativistic
! convert relativistic momentum back into velocity
    gamma = sqrt(1+(rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2)
    rv%inf(4:6,i) = rv%inf(4:6,i)/gamma
#endif

  enddo
! omp end parallel
  call stop_timer(t_stepv,n_stepv)
End Subroutine stepv

!-----------------------------------------------------------------------------
!                      calculate charge density
!-----------------------------------------------------------------------------

Subroutine calc_rho(rv,np,charge,mass,reset)

! calculates charge density due to particle species with charge "charge"
! rv vector with positions and velocities, np number of particles on PE
! charge is added to rho(x,y,z), rho is initialized to zero if reset=.true.
! MS: "mass" only matters if mult_species is set.

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(rvtype) :: rv
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk) :: xm, ym, zm, xp, yp, zp, tmp, xpr, xpl, ypr, ypl, zpr, zpl
  Integer :: np,i,x,y,z,mc
  Logical :: reset
  Integer :: charge,mass
  Integer :: tag_fact,mpi_err
#ifdef useweights
  Real(kind=drk) :: weight
#endif

  call start_timer()

! reset array for charge density
  if (reset) then
    rho = 0.
  else
! reset boundary layers only
    rho(:,:,0) = 0.; rho(:,:,nz+1) = 0.
    rho(:,0,:) = 0.; rho(:,ny+1,:) = 0.
    rho(0,:,:) = 0.; rho(nx+1,:,:) = 0.
  endif

  call virtual_charge(mc)
! calculate charge density
  tag_fact = 1
  if (charge .lt. 0) tag_fact = -1

  do i=1,np
! When mult_species is called, only calculate rho for those species
! whose charge matches the input.  If mult_species is not defined,
! include every particle.  Note that the endif associated with this
! statement is 10 lines down.
#ifdef mult_species 
    if (charge      .eq. tag_fact*ibits(rv%tag(i),60,3) .and. &
        mass        .eq.          ibits(rv%tag(i),56,4)) then
#endif
#ifdef useweights
      weight = 1 - ibits(rv%tag(i),48,8)/250.d0
#endif

      x = GRIDX
      y = GRIDY
      z = GRIDZ
							   
      TOGRIDTEMPLATE(`rho(',charge*weight,`)')

! Include surface charges in rho.
      if (mc .ne. 0) then
        if ((my_pey==0 .and. y==0) .or. (my_pey==pey-1 .and. y==ny)) then
          tmp=yp; yp=ym; ym=tmp
	  TOGRIDTEMPLATE(`rho(',charge*weight*mc,`)')
        endif
      endif

! Closing the if statement begun above.
#ifdef mult_species
    endif
#endif
  enddo

! transfer charge in boundary layer to adjacent PEs
  call bound_rho_j(rho)
!  call MPI_Barrier(MPI_COMM_WORLD,mpi_err)
  call stop_timer(t_calc_rho,n_calc_rho)
End Subroutine calc_rho

!-----------------------------------------------------------------------------
!                      calculate current density
!-----------------------------------------------------------------------------

Subroutine calc_j(rv,np,charge,mass,reset)
! calculates current density due to particle species with charge "charge"
! rv vector with positions and velocities, np number of particles on PE
! current is added to jx,y,z(x,y,z), initialized to zero if reset=.true.

! MS: If mult_species is defined, both charge and mass are used to
! discriminate between species.  If mult_species is not defined, mass
! plays no role and only charge matters.

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(rvtype) :: rv
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk) :: xm, ym, zm, xp, yp, zp, tmp, xpr, xpl, ypr, ypl, zpr, zpl
  Integer :: np,i,x,y,z,mcx,mcy,mcz
  Logical :: reset
  Real(kind=drk), Dimension(3) :: aux
  Integer :: charge,mass
  Integer :: tag_fact
#ifdef useweights
  Real(kind=drk) :: weight
#endif
  
  call start_timer()
! reset arrays for current density
  if (reset) then
    curden = 0.
  else
! reset boundary layers only
    curden(:,:,0,:) = 0.; curden(:,:,nz+1,:) = 0.
    curden(:,0,:,:) = 0.; curden(:,ny+1,:,:) = 0.
    curden(0,:,:,:) = 0.; curden(nx+1,:,:,:) = 0.
  endif

  call virtual_current(mcx,mcy,mcz)

! calculate current density

  tag_fact = 1
  if (charge .lt. 0) tag_fact = -1

  do i=1,np
! When mult_species is called, only calculate for those species
! whose charge matches the input.  If mult_species is not defined,
! include every particle.  Note that the endif associated with this
! statement is 10 lines down.
#ifdef mult_species 
    if (charge      .eq. tag_fact*ibits(rv%tag(i),60,3) .and. &
        mass        .eq.          ibits(rv%tag(i),56,4)) then
#endif
#ifdef useweights
      weight = 1 - ibits(rv%tag(i),48,8)/250.d0
#endif

      x = GRIDX
      y = GRIDY
      z = GRIDZ
      aux = (/ rv%inf(4,i),rv%inf(5,i),rv%inf(6,i) /)

      TOGRIDTEMPLATE(`curden(',charge*weight*aux(:),`,:)')

! Include surface currents in J.
      if ((mcx.ne.0) .or. (mcy.ne.0) .or. (mcz.ne.0)) then
        if ((my_pey==0 .and. y==0) .or. (my_pey==pey-1 .and. y==ny)) then
          tmp=yp; yp=ym; ym=tmp
          aux = aux*(/ mcx,mcy,mcz/)
          TOGRIDTEMPLATE(`curden(',charge*weight*aux(:),`,:)')
        endif
      endif
#ifdef mult_species
    endif
#endif
  enddo
! transfer current in boundary layer to adjacent PEs
  call bound_rho_j(curden(:,:,:,1))
  call bound_rho_j(curden(:,:,:,2))
  call bound_rho_j(curden(:,:,:,3))

  call stop_timer(t_calc_j,n_calc_j)
End Subroutine calc_j

!-----------------------------------------------------------------------------
!                      Calculate Pressure Tensor
!-----------------------------------------------------------------------------
Subroutine calc_p(rv,np,charge,mass_in,reset,stress_tensor)

! calculates pressure tensor due to particle species with
! rv vector with positions and velocities; initialized to
! zero if reset=.true.  Originally written by M. Shay based on
! calc_rho and calc_j.  Here modified by M. Swisdak to fix a few bugs.
! Helpful reference: Relativistic distribution functions and
! applications to electron beams, Thomas P. Wright and G. Ronald
! Hadley, PRA, 12, 2, 686--697, (1975). **** See note below ****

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

! MS: 10/2013.  Added flag to output the full stress tensor rather
! than the pressure tensor, the difference being the inclusion of the
! convective velocity in the former.  Note: Triggering this flag is
! potentially dangerous as there will be no indication in the name of
! the movie file that something different has been plotted.  A note
! will be written in p3d.stdout

! MS: 8/2014.  Add calculation of the heat flux vector.  The
! calculation is only valid in the non-relativistic limit and is
! controlled by a flag in the param file.  

! MS: 12/2017: Corrected the pressure tensor calculation so that the 
! result is symmetric (P_ij = P_ji).  Version promoted in Wright and 
! Hadley was not because the terms subtracted off the (symmetric) 
! stress tensor were not.  The new version agree with calculations 
! based on moments of the Vlasov equation (see my rel_fluid.pdf).

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(rvtype) :: rv
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1,3) :: momentum  
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1,3) :: velocity
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: density
#ifdef heatfluxmovies
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: vel2
#endif
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk) :: xm, ym, zm, xp, yp, zp, tmp, gamma, mass, xpr, xpl, ypr, ypl, zpr, zpl
  Integer :: np,i,x,y,z,mpx,mpy,mpz
  Logical :: reset,stress_tensor
  Real(kind=drk), Dimension(6) :: aux
  Real(kind=drk), Dimension(3) :: aux2,aux3
  Integer :: mass_in,charge
  Integer :: tag_fact
#ifdef useweights
  Real(kind=drk) :: weight
#endif  

  call start_timer()

  if (myproc .eq. 0 .and. stress_tensor) &
     write(6,*) 'WARNING: Pressure tensor calculation actually gives stress tensor.'

! reset arrays 
  if (reset) then
    pressure = 0.; momentum = 0.; velocity = 0.; density = 0.
#ifdef heatfluxmovies
    heatflux = 0.; vel2 = 0.
#endif
  else
! reset boundary layers only
    pressure(:,:,0,:) = 0.; pressure(:,:,nz+1,:) = 0.
    pressure(:,0,:,:) = 0.; pressure(:,ny+1,:,:) = 0.
    pressure(0,:,:,:) = 0.; pressure(nx+1,:,:,:) = 0.
    momentum(:,:,0,:) = 0.; momentum(:,:,nz+1,:) = 0.
    momentum(:,0,:,:) = 0.; momentum(:,ny+1,:,:) = 0.
    momentum(0,:,:,:) = 0.; momentum(nx+1,:,:,:) = 0.
    velocity(:,:,0,:) = 0.; velocity(:,:,nz+1,:) = 0.
    velocity(:,0,:,:) = 0.; velocity(:,ny+1,:,:) = 0.
    velocity(0,:,:,:) = 0.; velocity(nx+1,:,:,:) = 0.
    density (  :,:,0) = 0.; density (  :,:,nz+1) = 0.
    density (  :,0,:) = 0.; density (  :,ny+1,:) = 0.
    density (  0,:,:) = 0.; density (  nx+1,:,:) = 0.
#ifdef heatfluxmovies 
    heatflux(:,:,0,:) = 0.; heatflux(:,:,nz+1,:) = 0.
    heatflux(:,0,:,:) = 0.; heatflux(:,ny+1,:,:) = 0.
    heatflux(0,:,:,:) = 0.; heatflux(nx+1,:,:,:) = 0.
    vel2    (  :,:,0) = 0.; vel2    (  :,:,nz+1) = 0.
    vel2    (  :,0,:) = 0.; vel2    (  :,ny+1,:) = 0.
    vel2    (  0,:,:) = 0.; vel2    (  nx+1,:,:) = 0.
#endif
  endif

! Negative charged particles have mass normalized to m_e
  tag_fact = 1
  mass = real(mass_in,kind=drk)
  if (charge .lt. 0) then
    mass = m_e*mass
    tag_fact = -1
  endif

  call virtual_pressure(mpx,mpy,mpz)
! calculate pressure tensors
  do i=1,np
! When mult_species is called, only calculate for those species
! whose charge and mass match the input.  If mult_species is not defined,
! include every particle.  Note that the endif associated with this
! statement is 30 lines down.
#ifdef mult_species 
    if (charge      .eq. tag_fact*ibits(rv%tag(i),60,3) .and. &
        mass_in     .eq.          ibits(rv%tag(i),56,4)) then
#endif
#ifdef useweights
      weight = 1 - ibits(rv%tag(i),48,8)/250.d0
#endif

      x = GRIDX
      y = GRIDY
      z = GRIDZ
      aux = (/ rv%inf(4,i)*rv%inf(4,i),rv%inf(5,i)*rv%inf(5,i),&
               rv%inf(6,i)*rv%inf(6,i),rv%inf(4,i)*rv%inf(5,i),&
               rv%inf(5,i)*rv%inf(6,i),rv%inf(4,i)*rv%inf(6,i) /)
! For relativistically correct pressure, gamma is needed
#ifdef relativistic
      gamma=1/sqrt(1-(rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2)
#else
      gamma = 1.
#endif

      TOGRIDTEMPLATE(`pressure(',mass*weight*gamma*aux(:),`,:)')

! Calculate the fluid velocity and momentum.  To be subtracted off below.
! Note that "velocity" is actually "density*velocity", etc.
      aux2 = (/ rv%inf(4,i),rv%inf(5,i),rv%inf(6,i) /)
    
      TOGRIDTEMPLATE(`momentum(',mass*weight*gamma*aux2(:),`,:)')
      TOGRIDTEMPLATE(`velocity(',weight*aux2(:),`,:)')
      TOGRIDTEMPLATE(`density(',weight*1.,`)')

#ifdef heatfluxmovies
      aux3 = aux2 * (rv%inf(4,i)**2 + rv%inf(5,i)**2 + rv%inf(6,i)**2)
      TOGRIDTEMPLATE(`heatflux(',0.5*mass*weight*aux3(:),`,:)')
#endif
 
      if ((mpx.ne.0) .or. (mpy.ne.0) .or. (mpz.ne.0)) then
        if ((my_pey==0 .and. y==0) .or. (my_pey==pey-1 .and. y==ny)) then
          tmp=yp; yp=ym; ym=tmp
! MS: Since pressure is only output to the movies this bit of code
! (which treats image particles in non-periodic boundaries) largely
! does not matter.  The idea is that mpx, mpy, and mpz give the parity
! of the velocities of the image particles.  Note that none of the
! terms includes the charge.
          aux = aux*(/ mpx*mpx,mpy*mpy,mpz*mpz,mpx*mpy,mpy*mpz,mpx*mpz /)
          aux2 = aux2*(/ mpx,mpy,mpz /)
          TOGRIDTEMPLATE(`pressure(',mass*weight*gamma*aux(:),`,:)')
          TOGRIDTEMPLATE(`momentum(',mass*weight*gamma*aux2(:),`,:)')
	  TOGRIDTEMPLATE(`velocity(',weight*aux2(:),`,:)')
          TOGRIDTEMPLATE(`density(',weight,`)')
#ifdef heatfluxmovies
          aux3 = aux2 * (rv%inf(4,i)**2 + rv%inf(5,i)**2 + rv%inf(6,i)**2)
          TOGRIDTEMPLATE(`heatflux(',0.5*mass*weight*aux3(:),`,:)')
#endif
        endif
      endif
#ifdef mult_species
    endif
#endif
  enddo

! transfer pressure in boundary layer to adjacent PEs
! Keep old, misleading routine name for historical continuity.
  do i = 1,3
    call bound_rho_j(pressure(:,:,:,i))
    call bound_rho_j(pressure(:,:,:,i+3))
    call bound_rho_j(momentum(:,:,:,i))
    call bound_rho_j(velocity(:,:,:,i))
#ifdef heatfluxmovies
    call bound_rho_j(heatflux(:,:,:,i))
#endif
  enddo
  call bound_rho_j(density)

! The previous calculations have actually found the stress tensor
! (saved in the variable pressure) and Q, the energy flux density.
! Both include contributions from advective motions and are less
! useful than the pressure tensor and heat flux vector, which are
! calculated in the rest frame of the plasma (i.e., the frame with no
! net advective motions).  Making that transformation in the most
! straightforward way involves dividing by the density, hence the need
! for a check if density = 0.

! It is sometimes useful (particularly for sparse components such as a
! second ion species) to avoid this subtraction because it produces a
! great deal of noise.  Hence, if the stress_tensor flag is set when
! calling this routine the output variables are the stress tensor and
! energy flux density instead.

! Note that the heatflux calculation, in the form used below, must come 
! first because it depends on whether the "pressure" variable is
! actually the stress tensor or the pressure tensor.  As written the
! pressure variable in the calculation of the heatflux is the stress
! tensor, but, of course, it could be redone.

! Finally, the heatflux calculation is not relativistically correct
! (the pressure calculation is).  

  if (.not. stress_tensor) then

! Convert the equivalent of the heat flux stress tensor to the heat flux 
! we want.  Note that the "pressure" is actually the stress tensor in this 
! calculation.
#ifdef heatfluxmovies
    vel2 = sum(velocity**2,4)
    do z=0,nz+1; do y=0,ny+1; do x=0,nx+1
      if (density(x,y,z) .ne. 0.) then
	heatflux(x,y,z,1) = heatflux(x,y,z,1) + &
			    mass*vel2(x,y,z)*velocity(x,y,z,1)/density(x,y,z)**2 - &
			    (velocity(x,y,z,1)*pressure(x,y,z,1)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,2)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,3)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,1) + &
			     velocity(x,y,z,2)*pressure(x,y,z,4) + &
			     velocity(x,y,z,3)*pressure(x,y,z,6) )/density(x,y,z)
	heatflux(x,y,z,2) = heatflux(x,y,z,2) + &
			    mass*vel2(x,y,z)*velocity(x,y,z,2)/density(x,y,z)**2 - &
			    (velocity(x,y,z,2)*pressure(x,y,z,1)*0.5 + &
			     velocity(x,y,z,2)*pressure(x,y,z,2)*0.5 + &
			     velocity(x,y,z,2)*pressure(x,y,z,3)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,4) + &
			     velocity(x,y,z,2)*pressure(x,y,z,2) + &
			     velocity(x,y,z,3)*pressure(x,y,z,5) )/density(x,y,z)
	heatflux(x,y,z,3) = heatflux(x,y,z,3) + &
			    mass*vel2(x,y,z)*velocity(x,y,z,3)/density(x,y,z)**2 - &
			    (velocity(x,y,z,3)*pressure(x,y,z,1)*0.5 + &
			     velocity(x,y,z,3)*pressure(x,y,z,2)*0.5 + &
			     velocity(x,y,z,3)*pressure(x,y,z,3)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,6) + &
			     velocity(x,y,z,2)*pressure(x,y,z,5) + &
			     velocity(x,y,z,3)*pressure(x,y,z,3) )/density(x,y,z)
      else
        heatflux(x,y,z,:) = 0.
      endif
    enddo; enddo; enddo
#endif

! Convert the stress tensor to the pressure tensor.  Off-diagonal terms need to 
! have symmetric dyad subtracted off, hence the multiple terms.  Diagonal 
! components are simpler.
    do z=0,nz+1; do y=0,ny+1; do x=0,nx+1
      if (density(x,y,z) .ne. 0.) then
	pressure(x,y,z,1) = pressure(x,y,z,1) - &
			    velocity(x,y,z,1)*momentum(x,y,z,1)/density(x,y,z)
	pressure(x,y,z,2) = pressure(x,y,z,2) - &
			    velocity(x,y,z,2)*momentum(x,y,z,2)/density(x,y,z)
        pressure(x,y,z,3) = pressure(x,y,z,3) - &
			    velocity(x,y,z,3)*momentum(x,y,z,3)/density(x,y,z)
	pressure(x,y,z,4) = pressure(x,y,z,4) - ( &
			    velocity(x,y,z,2)*momentum(x,y,z,1) + &
			    velocity(x,y,z,1)*momentum(x,y,z,2))*0.5/density(x,y,z)
	pressure(x,y,z,5) = pressure(x,y,z,5) - ( &
			    velocity(x,y,z,2)*momentum(x,y,z,3) + &
			    velocity(x,y,z,3)*momentum(x,y,z,2))*0.5/density(x,y,z)
	pressure(x,y,z,6) = pressure(x,y,z,6) - ( &
			    velocity(x,y,z,1)*momentum(x,y,z,3) + &
			    velocity(x,y,z,3)*momentum(x,y,z,1))*0.5/density(x,y,z)
      else
        pressure(x,y,z,:) = 0.
      endif
    enddo; enddo; enddo
  endif

  call stop_timer(t_calc_p,n_calc_p)
End Subroutine calc_p

!-----------------------------------------------------------------------------
!                      calculate charge density
!-----------------------------------------------------------------------------

Subroutine calc_rho2(rv,np,charge,mass,reset)

! calculates charge density due to particle species with charge "charge"
! rv vector with positions and velocities, np number of particles on PE
! charge is added to rho(x,y,z), rho is initialized to zero if reset=.true.
! MS: "mass" only matters if mult_species is set.

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(rvtype) :: rv
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk) :: xm, ym, zm, xp, yp, zp, tmp, xpr, xpl, ypr, ypl, zpr, zpl
  Integer :: np,i,x,y,z,mc
  Logical :: reset
  Integer :: charge,mass
  Integer :: tag_fact,mpi_err
#ifdef useweights
  Real(kind=drk) :: weight
#endif

  call start_timer()

! reset array for charge density
  if (reset) then
    rho = 0.
  else
! reset boundary layers only
    rho(:,:,0) = 0.; rho(:,:,nz+1) = 0.
    rho(:,0,:) = 0.; rho(:,ny+1,:) = 0.
    rho(0,:,:) = 0.; rho(nx+1,:,:) = 0.
  endif

  call virtual_charge(mc)
! calculate charge density
  tag_fact = 1
  if (charge .lt. 0) tag_fact = -1

  do i=1,np
! When mult_species is called, only calculate rho for those species
! whose charge matches the input.  If mult_species is not defined,
! include every particle.  Note that the endif associated with this
! statement is 10 lines down.

#ifdef useweights
      weight = 1 - ibits(rv%tag(i),48,8)/250.d0
#endif
#ifdef mult_species
    if (abs(weight - weight2) < 0.04) then
#endif
      x = GRIDX
      y = GRIDY
      z = GRIDZ
							   
      TOGRIDTEMPLATE(`rho(',charge*weight,`)')

! Include surface charges in rho.
      if (mc .ne. 0) then
        if ((my_pey==0 .and. y==0) .or. (my_pey==pey-1 .and. y==ny)) then
          tmp=yp; yp=ym; ym=tmp
	  TOGRIDTEMPLATE(`rho(',charge*weight*mc,`)')
        endif
      endif

! Closing the if statement begun above.
#ifdef mult_species
    endif
#endif
  enddo

! transfer charge in boundary layer to adjacent PEs
  call bound_rho_j(rho)
!  call MPI_Barrier(MPI_COMM_WORLD,mpi_err)
  call stop_timer(t_calc_rho,n_calc_rho)
End Subroutine calc_rho2

!-----------------------------------------------------------------------------
!                      calculate current density
!-----------------------------------------------------------------------------

Subroutine calc_j2(rv,np,charge,mass,reset)
! calculates current density due to particle species with charge "charge"
! rv vector with positions and velocities, np number of particles on PE
! current is added to jx,y,z(x,y,z), initialized to zero if reset=.true.

! MS: If mult_species is defined, both charge and mass are used to
! discriminate between species.  If mult_species is not defined, mass
! plays no role and only charge matters.

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(rvtype) :: rv
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk) :: xm, ym, zm, xp, yp, zp, tmp, xpr, xpl, ypr, ypl, zpr, zpl
  Integer :: np,i,x,y,z,mcx,mcy,mcz
  Logical :: reset
  Real(kind=drk), Dimension(3) :: aux
  Integer :: charge,mass
  Integer :: tag_fact
#ifdef useweights
  Real(kind=drk) :: weight
#endif
  
  call start_timer()
! reset arrays for current density
  if (reset) then
    curden = 0.
  else
! reset boundary layers only
    curden(:,:,0,:) = 0.; curden(:,:,nz+1,:) = 0.
    curden(:,0,:,:) = 0.; curden(:,ny+1,:,:) = 0.
    curden(0,:,:,:) = 0.; curden(nx+1,:,:,:) = 0.
  endif

  call virtual_current(mcx,mcy,mcz)

! calculate current density

  tag_fact = 1
  if (charge .lt. 0) tag_fact = -1

  do i=1,np
! When mult_species is called, only calculate for those species
! whose charge matches the input.  If mult_species is not defined,
! include every particle.  Note that the endif associated with this
! statement is 10 lines down.
#ifdef useweights
      weight = 1 - ibits(rv%tag(i),48,8)/250.d0
#endif
#ifdef mult_species
    if (abs(weight - weight2) < 0.04) then
#endif

      x = GRIDX
      y = GRIDY
      z = GRIDZ
      aux = (/ rv%inf(4,i),rv%inf(5,i),rv%inf(6,i) /)

      TOGRIDTEMPLATE(`curden(',charge*weight*aux(:),`,:)')

! Include surface currents in J.
      if ((mcx.ne.0) .or. (mcy.ne.0) .or. (mcz.ne.0)) then
        if ((my_pey==0 .and. y==0) .or. (my_pey==pey-1 .and. y==ny)) then
          tmp=yp; yp=ym; ym=tmp
          aux = aux*(/ mcx,mcy,mcz/)
          TOGRIDTEMPLATE(`curden(',charge*weight*aux(:),`,:)')
        endif
      endif
#ifdef mult_species
    endif
#endif
  enddo
! transfer current in boundary layer to adjacent PEs
  call bound_rho_j(curden(:,:,:,1))
  call bound_rho_j(curden(:,:,:,2))
  call bound_rho_j(curden(:,:,:,3))

  call stop_timer(t_calc_j,n_calc_j)
End Subroutine calc_j2

!-----------------------------------------------------------------------------
!                      Calculate Pressure Tensor
!-----------------------------------------------------------------------------
Subroutine calc_p2(rv,np,charge,mass_in,reset,stress_tensor)

! calculates pressure tensor due to particle species with
! rv vector with positions and velocities; initialized to
! zero if reset=.true.  Originally written by M. Shay based on
! calc_rho and calc_j.  Here modified by M. Swisdak to fix a few bugs.
! Helpful reference: Relativistic distribution functions and
! applications to electron beams, Thomas P. Wright and G. Ronald
! Hadley, PRA, 12, 2, 686--697, (1975). **** See note below ****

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

! MS: 10/2013.  Added flag to output the full stress tensor rather
! than the pressure tensor, the difference being the inclusion of the
! convective velocity in the former.  Note: Triggering this flag is
! potentially dangerous as there will be no indication in the name of
! the movie file that something different has been plotted.  A note
! will be written in p3d.stdout

! MS: 8/2014.  Add calculation of the heat flux vector.  The
! calculation is only valid in the non-relativistic limit and is
! controlled by a flag in the param file.  

! MS: 12/2017: Corrected the pressure tensor calculation so that the 
! result is symmetric (P_ij = P_ji).  Version promoted in Wright and 
! Hadley was not because the terms subtracted off the (symmetric) 
! stress tensor were not.  The new version agree with calculations 
! based on moments of the Vlasov equation (see my rel_fluid.pdf).

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(rvtype) :: rv
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1,3) :: momentum  
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1,3) :: velocity
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: density
#ifdef heatfluxmovies
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: vel2
#endif
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk) :: xm, ym, zm, xp, yp, zp, tmp, gamma, mass, xpr, xpl, ypr, ypl, zpr, zpl
  Integer :: np,i,x,y,z,mpx,mpy,mpz
  Logical :: reset,stress_tensor
  Real(kind=drk), Dimension(6) :: aux
  Real(kind=drk), Dimension(3) :: aux2,aux3
  Integer :: mass_in,charge
  Integer :: tag_fact
#ifdef useweights
  Real(kind=drk) :: weight
#endif  

  call start_timer()

  if (myproc .eq. 0 .and. stress_tensor) &
     write(6,*) 'WARNING: Pressure tensor calculation actually gives stress tensor.'

! reset arrays 
  if (reset) then
    pressure = 0.; momentum = 0.; velocity = 0.; density = 0.
#ifdef heatfluxmovies
    heatflux = 0.; vel2 = 0.
#endif
  else
! reset boundary layers only
    pressure(:,:,0,:) = 0.; pressure(:,:,nz+1,:) = 0.
    pressure(:,0,:,:) = 0.; pressure(:,ny+1,:,:) = 0.
    pressure(0,:,:,:) = 0.; pressure(nx+1,:,:,:) = 0.
    momentum(:,:,0,:) = 0.; momentum(:,:,nz+1,:) = 0.
    momentum(:,0,:,:) = 0.; momentum(:,ny+1,:,:) = 0.
    momentum(0,:,:,:) = 0.; momentum(nx+1,:,:,:) = 0.
    velocity(:,:,0,:) = 0.; velocity(:,:,nz+1,:) = 0.
    velocity(:,0,:,:) = 0.; velocity(:,ny+1,:,:) = 0.
    velocity(0,:,:,:) = 0.; velocity(nx+1,:,:,:) = 0.
    density (  :,:,0) = 0.; density (  :,:,nz+1) = 0.
    density (  :,0,:) = 0.; density (  :,ny+1,:) = 0.
    density (  0,:,:) = 0.; density (  nx+1,:,:) = 0.
#ifdef heatfluxmovies 
    heatflux(:,:,0,:) = 0.; heatflux(:,:,nz+1,:) = 0.
    heatflux(:,0,:,:) = 0.; heatflux(:,ny+1,:,:) = 0.
    heatflux(0,:,:,:) = 0.; heatflux(nx+1,:,:,:) = 0.
    vel2    (  :,:,0) = 0.; vel2    (  :,:,nz+1) = 0.
    vel2    (  :,0,:) = 0.; vel2    (  :,ny+1,:) = 0.
    vel2    (  0,:,:) = 0.; vel2    (  nx+1,:,:) = 0.
#endif
  endif

! Negative charged particles have mass normalized to m_e
  tag_fact = 1
  mass = real(mass_in,kind=drk)
  if (charge .lt. 0) then
    mass = m_e*mass
    tag_fact = -1
  endif

  call virtual_pressure(mpx,mpy,mpz)
! calculate pressure tensors
  do i=1,np
! When mult_species is called, only calculate for those species
! whose charge and mass match the input.  If mult_species is not defined,
! include every particle.  Note that the endif associated with this
! statement is 30 lines down.
#ifdef useweights
      weight = 1 - ibits(rv%tag(i),48,8)/250.d0
#endif
#ifdef mult_species
    if (abs(weight - weight2) < 0.04) then
#endif

      x = GRIDX
      y = GRIDY
      z = GRIDZ
      aux = (/ rv%inf(4,i)*rv%inf(4,i),rv%inf(5,i)*rv%inf(5,i),&
               rv%inf(6,i)*rv%inf(6,i),rv%inf(4,i)*rv%inf(5,i),&
               rv%inf(5,i)*rv%inf(6,i),rv%inf(4,i)*rv%inf(6,i) /)
! For relativistically correct pressure, gamma is needed
#ifdef relativistic
      gamma=1/sqrt(1-(rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2)
#else
      gamma = 1.
#endif

      TOGRIDTEMPLATE(`pressure(',mass*weight*gamma*aux(:),`,:)')

! Calculate the fluid velocity and momentum.  To be subtracted off below.
! Note that "velocity" is actually "density*velocity", etc.
      aux2 = (/ rv%inf(4,i),rv%inf(5,i),rv%inf(6,i) /)
    
      TOGRIDTEMPLATE(`momentum(',mass*weight*gamma*aux2(:),`,:)')
      TOGRIDTEMPLATE(`velocity(',weight*aux2(:),`,:)')
      TOGRIDTEMPLATE(`density(',weight*1.,`)')

#ifdef heatfluxmovies
      aux3 = aux2 * (rv%inf(4,i)**2 + rv%inf(5,i)**2 + rv%inf(6,i)**2)
      TOGRIDTEMPLATE(`heatflux(',0.5*mass*weight*aux3(:),`,:)')
#endif
 
      if ((mpx.ne.0) .or. (mpy.ne.0) .or. (mpz.ne.0)) then
        if ((my_pey==0 .and. y==0) .or. (my_pey==pey-1 .and. y==ny)) then
          tmp=yp; yp=ym; ym=tmp
! MS: Since pressure is only output to the movies this bit of code
! (which treats image particles in non-periodic boundaries) largely
! does not matter.  The idea is that mpx, mpy, and mpz give the parity
! of the velocities of the image particles.  Note that none of the
! terms includes the charge.
          aux = aux*(/ mpx*mpx,mpy*mpy,mpz*mpz,mpx*mpy,mpy*mpz,mpx*mpz /)
          aux2 = aux2*(/ mpx,mpy,mpz /)
          TOGRIDTEMPLATE(`pressure(',mass*weight*gamma*aux(:),`,:)')
          TOGRIDTEMPLATE(`momentum(',mass*weight*gamma*aux2(:),`,:)')
	  TOGRIDTEMPLATE(`velocity(',weight*aux2(:),`,:)')
          TOGRIDTEMPLATE(`density(',weight,`)')
#ifdef heatfluxmovies
          aux3 = aux2 * (rv%inf(4,i)**2 + rv%inf(5,i)**2 + rv%inf(6,i)**2)
          TOGRIDTEMPLATE(`heatflux(',0.5*mass*weight*aux3(:),`,:)')
#endif
        endif
      endif
#ifdef mult_species
    endif
#endif
  enddo

! transfer pressure in boundary layer to adjacent PEs
! Keep old, misleading routine name for historical continuity.
  do i = 1,3
    call bound_rho_j(pressure(:,:,:,i))
    call bound_rho_j(pressure(:,:,:,i+3))
    call bound_rho_j(momentum(:,:,:,i))
    call bound_rho_j(velocity(:,:,:,i))
#ifdef heatfluxmovies
    call bound_rho_j(heatflux(:,:,:,i))
#endif
  enddo
  call bound_rho_j(density)

! The previous calculations have actually found the stress tensor
! (saved in the variable pressure) and Q, the energy flux density.
! Both include contributions from advective motions and are less
! useful than the pressure tensor and heat flux vector, which are
! calculated in the rest frame of the plasma (i.e., the frame with no
! net advective motions).  Making that transformation in the most
! straightforward way involves dividing by the density, hence the need
! for a check if density = 0.

! It is sometimes useful (particularly for sparse components such as a
! second ion species) to avoid this subtraction because it produces a
! great deal of noise.  Hence, if the stress_tensor flag is set when
! calling this routine the output variables are the stress tensor and
! energy flux density instead.

! Note that the heatflux calculation, in the form used below, must come 
! first because it depends on whether the "pressure" variable is
! actually the stress tensor or the pressure tensor.  As written the
! pressure variable in the calculation of the heatflux is the stress
! tensor, but, of course, it could be redone.

! Finally, the heatflux calculation is not relativistically correct
! (the pressure calculation is).  

  if (.not. stress_tensor) then

! Convert the equivalent of the heat flux stress tensor to the heat flux 
! we want.  Note that the "pressure" is actually the stress tensor in this 
! calculation.
#ifdef heatfluxmovies
    vel2 = sum(velocity**2,4)
    do z=0,nz+1; do y=0,ny+1; do x=0,nx+1
      if (density(x,y,z) .ne. 0.) then
	heatflux(x,y,z,1) = heatflux(x,y,z,1) + &
			    mass*vel2(x,y,z)*velocity(x,y,z,1)/density(x,y,z)**2 - &
			    (velocity(x,y,z,1)*pressure(x,y,z,1)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,2)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,3)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,1) + &
			     velocity(x,y,z,2)*pressure(x,y,z,4) + &
			     velocity(x,y,z,3)*pressure(x,y,z,6) )/density(x,y,z)
	heatflux(x,y,z,2) = heatflux(x,y,z,2) + &
			    mass*vel2(x,y,z)*velocity(x,y,z,2)/density(x,y,z)**2 - &
			    (velocity(x,y,z,2)*pressure(x,y,z,1)*0.5 + &
			     velocity(x,y,z,2)*pressure(x,y,z,2)*0.5 + &
			     velocity(x,y,z,2)*pressure(x,y,z,3)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,4) + &
			     velocity(x,y,z,2)*pressure(x,y,z,2) + &
			     velocity(x,y,z,3)*pressure(x,y,z,5) )/density(x,y,z)
	heatflux(x,y,z,3) = heatflux(x,y,z,3) + &
			    mass*vel2(x,y,z)*velocity(x,y,z,3)/density(x,y,z)**2 - &
			    (velocity(x,y,z,3)*pressure(x,y,z,1)*0.5 + &
			     velocity(x,y,z,3)*pressure(x,y,z,2)*0.5 + &
			     velocity(x,y,z,3)*pressure(x,y,z,3)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,6) + &
			     velocity(x,y,z,2)*pressure(x,y,z,5) + &
			     velocity(x,y,z,3)*pressure(x,y,z,3) )/density(x,y,z)
      else
        heatflux(x,y,z,:) = 0.
      endif
    enddo; enddo; enddo
#endif

! Convert the stress tensor to the pressure tensor.  Off-diagonal terms need to 
! have symmetric dyad subtracted off, hence the multiple terms.  Diagonal 
! components are simpler.
    do z=0,nz+1; do y=0,ny+1; do x=0,nx+1
      if (density(x,y,z) .ne. 0.) then
	pressure(x,y,z,1) = pressure(x,y,z,1) - &
			    velocity(x,y,z,1)*momentum(x,y,z,1)/density(x,y,z)
	pressure(x,y,z,2) = pressure(x,y,z,2) - &
			    velocity(x,y,z,2)*momentum(x,y,z,2)/density(x,y,z)
        pressure(x,y,z,3) = pressure(x,y,z,3) - &
			    velocity(x,y,z,3)*momentum(x,y,z,3)/density(x,y,z)
	pressure(x,y,z,4) = pressure(x,y,z,4) - ( &
			    velocity(x,y,z,2)*momentum(x,y,z,1) + &
			    velocity(x,y,z,1)*momentum(x,y,z,2))*0.5/density(x,y,z)
	pressure(x,y,z,5) = pressure(x,y,z,5) - ( &
			    velocity(x,y,z,2)*momentum(x,y,z,3) + &
			    velocity(x,y,z,3)*momentum(x,y,z,2))*0.5/density(x,y,z)
	pressure(x,y,z,6) = pressure(x,y,z,6) - ( &
			    velocity(x,y,z,1)*momentum(x,y,z,3) + &
			    velocity(x,y,z,3)*momentum(x,y,z,1))*0.5/density(x,y,z)
      else
        pressure(x,y,z,:) = 0.
      endif
    enddo; enddo; enddo
  endif

  call stop_timer(t_calc_p,n_calc_p)
End Subroutine calc_p2

!-----------------------------------------------------------------------------
!                      calculate charge density
!-----------------------------------------------------------------------------

Subroutine calc_rho3(rv,np,charge,mass,reset)
  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(rvtype) :: rv
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk) :: xm, ym, zm, xp, yp, zp, tmp, xpr, xpl, ypr, ypl, zpr, zpl
  Integer :: np,i,x,y,z,mc
  Logical :: reset
  Integer :: charge,mass
  Integer :: tag_fact,mpi_err
#ifdef useweights
  Real(kind=drk) :: weight
#endif
  call start_timer()

  if (reset) then
    rho = 0.
  else
    rho(:,:,0) = 0.; rho(:,:,nz+1) = 0.
    rho(:,0,:) = 0.; rho(:,ny+1,:) = 0.
    rho(0,:,:) = 0.; rho(nx+1,:,:) = 0.
  endif
  call virtual_charge(mc)

  tag_fact = 1
  if (charge .lt. 0) tag_fact = -1
  
do i=1,np
#ifdef mult_species 
    if (charge      .eq. tag_fact*ibits(rv%tag(i),60,3) .and. &
        mass        .eq.          ibits(rv%tag(i),56,4)) then
#endif
#ifdef useweights
    weight = 1 - ibits(rv%tag(i),48,8)/250.d0
    if (weight > weight2+0.25) then
#endif
    x = GRIDX
    y = GRIDY
    z = GRIDZ
    TOGRIDTEMPLATE(`rho(',charge*weight,`)')
    if (mc .ne. 0) then
        if ((my_pey==0 .and. y==0) .or. (my_pey==pey-1 .and. y==ny)) then
            tmp=yp; yp=ym; ym=tmp
            TOGRIDTEMPLATE(`rho(',charge*weight*mc,`)')
        endif
    endif
#ifdef useweights
    endif
#endif
#ifdef mult_species
    endif
#endif
enddo

  call bound_rho_j(rho)
  call stop_timer(t_calc_rho,n_calc_rho)
End Subroutine calc_rho3

!-----------------------------------------------------------------------------
!                      calculate current density
!-----------------------------------------------------------------------------

Subroutine calc_j3(rv,np,charge,mass,reset)
! calculates current density due to particle species with charge "charge"
! rv vector with positions and velocities, np number of particles on PE
! current is added to jx,y,z(x,y,z), initialized to zero if reset=.true.

! MS: If mult_species is defined, both charge and mass are used to
! discriminate between species.  If mult_species is not defined, mass
! plays no role and only charge matters.

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(rvtype) :: rv
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk) :: xm, ym, zm, xp, yp, zp, tmp, xpr, xpl, ypr, ypl, zpr, zpl
  Integer :: np,i,x,y,z,mcx,mcy,mcz
  Logical :: reset
  Real(kind=drk), Dimension(3) :: aux
  Integer :: charge,mass
  Integer :: tag_fact
#ifdef useweights
  Real(kind=drk) :: weight, effective_weight
#endif

  call start_timer()
! reset arrays for current density
  if (reset) then
    curden = 0.
  else
! reset boundary layers only
    curden(:,:,0,:) = 0.; curden(:,:,nz+1,:) = 0.
    curden(:,0,:,:) = 0.; curden(:,ny+1,:,:) = 0.
    curden(0,:,:,:) = 0.; curden(nx+1,:,:,:) = 0.
  endif

  call virtual_current(mcx,mcy,mcz)

! calculate current density

  tag_fact = 1
  if (charge .lt. 0) tag_fact = -1

do i=1,np
#ifdef mult_species 
    if (charge      .eq. tag_fact*ibits(rv%tag(i),60,3) .and. &
        mass        .eq.          ibits(rv%tag(i),56,4)) then
#endif
#ifdef useweights
      weight = 1 - ibits(rv%tag(i),48,8)/250.d0
      if (weight > weight2+0.25) then
#endif
        x = GRIDX
        y = GRIDY
        z = GRIDZ
        aux = (/ rv%inf(4,i),rv%inf(5,i),rv%inf(6,i) /)
        TOGRIDTEMPLATE(`curden(',charge*weight*aux(:),`,:)')
! Include surface currents in J.
        if ((mcx.ne.0) .or. (mcy.ne.0) .or. (mcz.ne.0)) then
          if ((my_pey==0 .and. y==0) .or. (my_pey==pey-1 .and. y==ny)) then
            tmp=yp; yp=ym; ym=tmp
            aux = aux*(/ mcx,mcy,mcz/)
            TOGRIDTEMPLATE(`curden(',charge*weight*aux(:),`,:)')
          endif
        endif
#ifdef useweights
      endif
#endif
#ifdef mult_species
    endif
#endif
enddo

! transfer current in boundary layer to adjacent PEs
  call bound_rho_j(curden(:,:,:,1))
  call bound_rho_j(curden(:,:,:,2))
  call bound_rho_j(curden(:,:,:,3))

  call stop_timer(t_calc_j,n_calc_j)
End Subroutine calc_j3

!-----------------------------------------------------------------------------
!                      Calculate Pressure Tensor
!-----------------------------------------------------------------------------
Subroutine calc_p3(rv,np,charge,mass_in,reset,stress_tensor)

! calculates pressure tensor due to particle species with
! rv vector with positions and velocities; initialized to
! zero if reset=.true.  Originally written by M. Shay based on
! calc_rho and calc_j.  Here modified by M. Swisdak to fix a few bugs.
! Helpful reference: Relativistic distribution functions and
! applications to electron beams, Thomas P. Wright and G. Ronald
! Hadley, PRA, 12, 2, 686--697, (1975). **** See note below ****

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

! MS: 10/2013.  Added flag to output the full stress tensor rather
! than the pressure tensor, the difference being the inclusion of the
! convective velocity in the former.  Note: Triggering this flag is
! potentially dangerous as there will be no indication in the name of
! the movie file that something different has been plotted.  A note
! will be written in p3d.stdout

! MS: 8/2014.  Add calculation of the heat flux vector.  The
! calculation is only valid in the non-relativistic limit and is
! controlled by a flag in the param file.  

! MS: 12/2017: Corrected the pressure tensor calculation so that the 
! result is symmetric (P_ij = P_ji).  Version promoted in Wright and 
! Hadley was not because the terms subtracted off the (symmetric) 
! stress tensor were not.  The new version agree with calculations 
! based on moments of the Vlasov equation (see my rel_fluid.pdf).

  Use pe_env
  Use partfield
  Use timer
  Implicit none
  Type(rvtype) :: rv
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1,3) :: momentum  
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1,3) :: velocity
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: density
#ifdef heatfluxmovies
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: vel2
#endif
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk) :: xm, ym, zm, xp, yp, zp, tmp, gamma, mass, xpr, xpl, ypr, ypl, zpr, zpl
  Integer :: np,i,x,y,z,mpx,mpy,mpz
  Logical :: reset,stress_tensor
  Real(kind=drk), Dimension(6) :: aux
  Real(kind=drk), Dimension(3) :: aux2,aux3
  Integer :: mass_in,charge
  Integer :: tag_fact
#ifdef useweights
  Real(kind=drk) :: weight,effective_weight
#endif  

  call start_timer()

  if (myproc .eq. 0 .and. stress_tensor) &
     write(6,*) 'WARNING: Pressure tensor calculation actually gives stress tensor.'

! reset arrays 
  if (reset) then
    pressure = 0.; momentum = 0.; velocity = 0.; density = 0.
#ifdef heatfluxmovies
    heatflux = 0.; vel2 = 0.
#endif
  else
! reset boundary layers only
    pressure(:,:,0,:) = 0.; pressure(:,:,nz+1,:) = 0.
    pressure(:,0,:,:) = 0.; pressure(:,ny+1,:,:) = 0.
    pressure(0,:,:,:) = 0.; pressure(nx+1,:,:,:) = 0.
    momentum(:,:,0,:) = 0.; momentum(:,:,nz+1,:) = 0.
    momentum(:,0,:,:) = 0.; momentum(:,ny+1,:,:) = 0.
    momentum(0,:,:,:) = 0.; momentum(nx+1,:,:,:) = 0.
    velocity(:,:,0,:) = 0.; velocity(:,:,nz+1,:) = 0.
    velocity(:,0,:,:) = 0.; velocity(:,ny+1,:,:) = 0.
    velocity(0,:,:,:) = 0.; velocity(nx+1,:,:,:) = 0.
    density (  :,:,0) = 0.; density (  :,:,nz+1) = 0.
    density (  :,0,:) = 0.; density (  :,ny+1,:) = 0.
    density (  0,:,:) = 0.; density (  nx+1,:,:) = 0.
#ifdef heatfluxmovies 
    heatflux(:,:,0,:) = 0.; heatflux(:,:,nz+1,:) = 0.
    heatflux(:,0,:,:) = 0.; heatflux(:,ny+1,:,:) = 0.
    heatflux(0,:,:,:) = 0.; heatflux(nx+1,:,:,:) = 0.
    vel2    (  :,:,0) = 0.; vel2    (  :,:,nz+1) = 0.
    vel2    (  :,0,:) = 0.; vel2    (  :,ny+1,:) = 0.
    vel2    (  0,:,:) = 0.; vel2    (  nx+1,:,:) = 0.
#endif
  endif

! Negative charged particles have mass normalized to m_e
  tag_fact = 1
  mass = real(mass_in,kind=drk)
  if (charge .lt. 0) then
    mass = m_e*mass
    tag_fact = -1
  endif

  call virtual_pressure(mpx,mpy,mpz)
! calculate pressure tensors
do i=1,np
#ifdef mult_species 
    if (charge      .eq. tag_fact*ibits(rv%tag(i),60,3) .and. &
        mass_in     .eq.          ibits(rv%tag(i),56,4)) then
#endif
#ifdef useweights
    weight = 1 - ibits(rv%tag(i),48,8)/250.d0
    if (weight > weight2+0.25) then
#endif
    x = GRIDX
    y = GRIDY
    z = GRIDZ
    aux = (/ rv%inf(4,i)*rv%inf(4,i),rv%inf(5,i)*rv%inf(5,i),&
             rv%inf(6,i)*rv%inf(6,i),rv%inf(4,i)*rv%inf(5,i),&
             rv%inf(5,i)*rv%inf(6,i),rv%inf(4,i)*rv%inf(6,i) /)
#ifdef relativistic
    gamma=1/sqrt(1-(rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2)
#else
    gamma = 1.
#endif
    TOGRIDTEMPLATE(`pressure(',mass*weight*gamma*aux(:),`,:)')
    aux2 = (/ rv%inf(4,i),rv%inf(5,i),rv%inf(6,i) /)
    TOGRIDTEMPLATE(`momentum(',mass*weight*gamma*aux2(:),`,:)')
    TOGRIDTEMPLATE(`velocity(',weight*aux2(:),`,:)')
    TOGRIDTEMPLATE(`density(',weight*1.,`)')
#ifdef heatfluxmovies
    aux3 = aux2 * (rv%inf(4,i)**2 + rv%inf(5,i)**2 + rv%inf(6,i)**2)
    TOGRIDTEMPLATE(`heatflux(',0.5*mass*weight*aux3(:),`,:)')
#endif
    if ((mpx.ne.0) .or. (mpy.ne.0) .or. (mpz.ne.0)) then
        if ((my_pey==0 .and. y==0) .or. (my_pey==pey-1 .and. y==ny)) then
            tmp=yp; yp=ym; ym=tmp
            aux = aux*(/ mpx*mpx,mpy*mpy,mpz*mpz,mpx*mpy,mpy*mpz,mpx*mpz /)
            aux2 = aux2*(/ mpx,mpy,mpz /)
            TOGRIDTEMPLATE(`pressure(',mass*weight*gamma*aux(:),`,:)')
            TOGRIDTEMPLATE(`momentum(',mass*weight*gamma*aux2(:),`,:)')
            TOGRIDTEMPLATE(`velocity(',weight*aux2(:),`,:)')
            TOGRIDTEMPLATE(`density(',weight,`)')
#ifdef heatfluxmovies
            aux3 = aux2 * (rv%inf(4,i)**2 + rv%inf(5,i)**2 + rv%inf(6,i)**2)
            TOGRIDTEMPLATE(`heatflux(',0.5*mass*weight*aux3(:),`,:)')
#endif
        endif
    endif
#ifdef useweights
    endif
#endif
#ifdef mult_species
    endif
#endif
enddo

! transfer pressure in boundary layer to adjacent PEs
! Keep old, misleading routine name for historical continuity.
  do i = 1,3
    call bound_rho_j(pressure(:,:,:,i))
    call bound_rho_j(pressure(:,:,:,i+3))
    call bound_rho_j(momentum(:,:,:,i))
    call bound_rho_j(velocity(:,:,:,i))
#ifdef heatfluxmovies
    call bound_rho_j(heatflux(:,:,:,i))
#endif
  enddo
  call bound_rho_j(density)

! The previous calculations have actually found the stress tensor
! (saved in the variable pressure) and Q, the energy flux density.
! Both include contributions from advective motions and are less
! useful than the pressure tensor and heat flux vector, which are
! calculated in the rest frame of the plasma (i.e., the frame with no
! net advective motions).  Making that transformation in the most
! straightforward way involves dividing by the density, hence the need
! for a check if density = 0.

! It is sometimes useful (particularly for sparse components such as a
! second ion species) to avoid this subtraction because it produces a
! great deal of noise.  Hence, if the stress_tensor flag is set when
! calling this routine the output variables are the stress tensor and
! energy flux density instead.

! Note that the heatflux calculation, in the form used below, must come 
! first because it depends on whether the "pressure" variable is
! actually the stress tensor or the pressure tensor.  As written the
! pressure variable in the calculation of the heatflux is the stress
! tensor, but, of course, it could be redone.

! Finally, the heatflux calculation is not relativistically correct
! (the pressure calculation is).  

  if (.not. stress_tensor) then

! Convert the equivalent of the heat flux stress tensor to the heat flux 
! we want.  Note that the "pressure" is actually the stress tensor in this 
! calculation.
#ifdef heatfluxmovies
    vel2 = sum(velocity**2,4)
    do z=0,nz+1; do y=0,ny+1; do x=0,nx+1
      if (density(x,y,z) .ne. 0.) then
	heatflux(x,y,z,1) = heatflux(x,y,z,1) + &
			    mass*vel2(x,y,z)*velocity(x,y,z,1)/density(x,y,z)**2 - &
			    (velocity(x,y,z,1)*pressure(x,y,z,1)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,2)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,3)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,1) + &
			     velocity(x,y,z,2)*pressure(x,y,z,4) + &
			     velocity(x,y,z,3)*pressure(x,y,z,6) )/density(x,y,z)
	heatflux(x,y,z,2) = heatflux(x,y,z,2) + &
			    mass*vel2(x,y,z)*velocity(x,y,z,2)/density(x,y,z)**2 - &
			    (velocity(x,y,z,2)*pressure(x,y,z,1)*0.5 + &
			     velocity(x,y,z,2)*pressure(x,y,z,2)*0.5 + &
			     velocity(x,y,z,2)*pressure(x,y,z,3)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,4) + &
			     velocity(x,y,z,2)*pressure(x,y,z,2) + &
			     velocity(x,y,z,3)*pressure(x,y,z,5) )/density(x,y,z)
	heatflux(x,y,z,3) = heatflux(x,y,z,3) + &
			    mass*vel2(x,y,z)*velocity(x,y,z,3)/density(x,y,z)**2 - &
			    (velocity(x,y,z,3)*pressure(x,y,z,1)*0.5 + &
			     velocity(x,y,z,3)*pressure(x,y,z,2)*0.5 + &
			     velocity(x,y,z,3)*pressure(x,y,z,3)*0.5 + &
			     velocity(x,y,z,1)*pressure(x,y,z,6) + &
			     velocity(x,y,z,2)*pressure(x,y,z,5) + &
			     velocity(x,y,z,3)*pressure(x,y,z,3) )/density(x,y,z)
      else
        heatflux(x,y,z,:) = 0.
      endif
    enddo; enddo; enddo
#endif

! Convert the stress tensor to the pressure tensor.  Off-diagonal terms need to 
! have symmetric dyad subtracted off, hence the multiple terms.  Diagonal 
! components are simpler.
    do z=0,nz+1; do y=0,ny+1; do x=0,nx+1
      if (density(x,y,z) .ne. 0.) then
	pressure(x,y,z,1) = pressure(x,y,z,1) - &
			    velocity(x,y,z,1)*momentum(x,y,z,1)/density(x,y,z)
	pressure(x,y,z,2) = pressure(x,y,z,2) - &
			    velocity(x,y,z,2)*momentum(x,y,z,2)/density(x,y,z)
        pressure(x,y,z,3) = pressure(x,y,z,3) - &
			    velocity(x,y,z,3)*momentum(x,y,z,3)/density(x,y,z)
	pressure(x,y,z,4) = pressure(x,y,z,4) - ( &
			    velocity(x,y,z,2)*momentum(x,y,z,1) + &
			    velocity(x,y,z,1)*momentum(x,y,z,2))*0.5/density(x,y,z)
	pressure(x,y,z,5) = pressure(x,y,z,5) - ( &
			    velocity(x,y,z,2)*momentum(x,y,z,3) + &
			    velocity(x,y,z,3)*momentum(x,y,z,2))*0.5/density(x,y,z)
	pressure(x,y,z,6) = pressure(x,y,z,6) - ( &
			    velocity(x,y,z,1)*momentum(x,y,z,3) + &
			    velocity(x,y,z,3)*momentum(x,y,z,1))*0.5/density(x,y,z)
      else
        pressure(x,y,z,:) = 0.
      endif
    enddo; enddo; enddo
  endif

  call stop_timer(t_calc_p,n_calc_p)
End Subroutine calc_p3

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
  Type(mpi_status) :: status
  Integer :: mpi_err

! delete exterior boundary layers in y
  if (non_periodic()) then
    if (my_pey==0) then
      do z=0,nz+1; do x=0,nx+1; f(x,0,z)=0.; enddo; enddo
    endif
    if (my_pey==pey-1) then
      do z=0,nz+1; do x=0,nx+1; f(x,ny+1,z)=0.; enddo; enddo
    endif
  endif

! Exchange in X-Direction
  icnt = (ny+2)*(nz+2)

  tmpxs(0:ny+1,0:nz+1) = f(0,0:ny+1,0:nz+1)
  call MPI_Sendrecv(tmpxs,icnt,mpi_drk,nb_pe(-1,0,0),111, &
                    tmpxr,icnt,mpi_drk,nb_pe( 1,0,0),111, &
                    MPI_COMM_WORLD,status,mpi_err)
  f(nx,0:ny+1,0:nz+1) = f(nx,0:ny+1,0:nz+1) + tmpxr(0:ny+1,0:nz+1)

  tmpxs(0:ny+1,0:nz+1) = f(nx+1,0:ny+1,0:nz+1)
  call MPI_Sendrecv(tmpxs,icnt,mpi_drk,nb_pe( 1,0,0),222, &
                    tmpxr,icnt,mpi_drk,nb_pe(-1,0,0),222, &
                    MPI_COMM_WORLD,status,mpi_err)
  f(1,0:ny+1,0:nz+1) = f(1,0:ny+1,0:nz+1) + tmpxr(0:ny+1,0:nz+1)


! Exchange in Y-Direction
  icnt = nx*(nz+2)

  tmpys(1:nx,0:nz+1) = f(1:nx,0,0:nz+1)
  call MPI_Sendrecv(tmpys,icnt,mpi_drk,nb_pe(0,-1,0),333, &
                    tmpyr,icnt,mpi_drk,nb_pe(0, 1,0),333, &
                    MPI_COMM_WORLD,status,mpi_err)
  f(1:nx,ny,0:nz+1) = f(1:nx,ny,0:nz+1) + tmpyr(1:nx,0:nz+1)

  tmpys(1:nx,0:nz+1) = f(1:nx,ny+1,0:nz+1)
  call MPI_Sendrecv(tmpys,icnt,mpi_drk,nb_pe(0, 1,0),444, &
                    tmpyr,icnt,mpi_drk,nb_pe(0,-1,0),444, &
                    MPI_COMM_WORLD,status,mpi_err)
  f(1:nx,1,0:nz+1) = f(1:nx,1,0:nz+1) + tmpyr(1:nx,0:nz+1)

! Exchange in Z-Direction
  icnt = nx*ny

  tmpzs(1:nx,1:ny) = f(1:nx,1:ny,0)
  call MPI_Sendrecv(tmpzs,icnt,mpi_drk,nb_pe(0,0,-1),555, &
                    tmpzr,icnt,mpi_drk,nb_pe(0,0, 1),555, &
                    MPI_COMM_WORLD,status,mpi_err)
  f(1:nx,1:ny,nz) = f(1:nx,1:ny,nz) + tmpzr(1:nx,1:ny)

  tmpzs(1:nx,1:ny) = f(1:nx,1:ny,nz+1)
  call MPI_Sendrecv(tmpzs,icnt,mpi_drk,nb_pe(0,0, 1),666, &
                    tmpzr,icnt,mpi_drk,nb_pe(0,0,-1),666, &
                    MPI_COMM_WORLD,status,mpi_err)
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

  Type(rvtype), Intent(inout) :: rv
  Integer, Intent(inout) :: np

! maxbuff should be much smaller than maxparticles to avoid memory
! issues.  Ideally, it is also larger than the number of particles
! moving in one call to stepx.  That is roughly given by
! ppg_c*vth*(dt/2)*(fac)/delta/4, where vth is the thermal velocity,
! ppg_c is the number of particles in the cell, delta is the grid
! scale, and fac is the number of gridpoints at the edge of a PE.  fac
! is roughly 2*(nx+ny) in 2D and 2*(nx*ny + nx*nz + ny*nz) in 3D

  Integer, Parameter :: maxbuff = 20000
  Integer, Dimension(maxbuff) :: send_index, rp
  Type dertype2
    Real(kind=prk), Dimension(6,maxbuff) :: inf 
    Integer(kind=8) :: tag(maxbuff)
  End Type dertype2
  Type(dertype2) :: sendbuff,recvbuff

  Integer :: i, ip, iprocs, iprocr, i_final
  Integer, Dimension(0:pex*pey*pez-1) :: ipsend, ipstart, ipsort
  Type(mpi_status) :: status
  Integer :: mpi_err
  Integer :: nps, npr, maxi, dest_pe, procval
  Logical :: slow_ex, again, bigjump

  ! No particle passing needed if only one processor
  if (n_pes .eq. 1) return

  call start_timer()

  again = .true.
  i_final = np

! Loop until redistribution is done
  do
    if(.not. again) exit
    again = .false.

    nps = 0		! Number of particles to be sent
    send_index(:) = 0	! Indices of sent particles
    ipsend(:) = 0	! Number of particles to each PE
    ipstart(:) = 0	! Start of particles to a PE in recvbuff

! Loop through particles, identify those that need to be moved, and
! save their particulars (index, destination PE).  The backwards loop
! makes the filling-in operation later easier.  Also, i_final gets
! smaller with each iteration so that each particle is only examined
! once.
    do i=i_final,1,-1
#if (nz ==1 && pez ==1)
      dest_pe = int((rv%inf(1,i)/lx)*pex)+&
  	        int((rv%inf(2,i)/ly)*pey)*pex
#else
      dest_pe = int((rv%inf(1,i)/lx)*pex)+&
                int((rv%inf(2,i)/ly)*pey)*pex+&
                int((rv%inf(3,i)/lz)*pez)*pex*pey
#endif
      if(dest_pe < 0 .or. dest_pe >= nprocs) then
        write(6,*) &
        '***** redistribute: dest_pe out of bounds *****', &
	     myproc,i,rv%inf(:,i),rv%tag(i),dest_pe
        call flush(6)
        call exitallpes()
      endif

      if (dest_pe .ne. myproc .and. nps .lt. maxbuff) then
        nps = nps+1
        send_index(nps) = i
        rp(nps) = dest_pe
        ipsend(dest_pe) = ipsend(dest_pe) + 1
! Stop counting when buffer is full.  Will get other particles on
! future passes.
        if (nps .eq. maxbuff) then 
          again = .true.
          exit
        endif
      endif
    enddo

    if (nps .eq. 0) then
      i_final = 0
    else 
      i_final = send_index(nps)-1
    endif

    do i = 1,nprocs-1
      ipstart(i) = ipsend(i-1) + ipstart(i-1)
    enddo

! Sort particles to be sent into the send buffer.
! At the same time, fill in the gaps left by particles moving to the
! send buffer by inserting particles from the bottom of the particle
! array.  If a to-be-moved particle is at the bottom, do nothing.  If
! not, insert the bottom-most particle.
    ipsort(:) = 0  ! Auxiliary array for sorting.  
  		   ! Equal to no. of particles going to a remote PE.

    maxi = np
    do i = 1,nps
      ip = rp(i)
      ipsort(ip) = ipsort(ip)+1
      sendbuff%inf(:,ipstart(ip)+ipsort(ip)) = rv%inf(:,send_index(i))
      sendbuff%tag(ipstart(ip)+ipsort(ip)) = rv%tag(send_index(i))
      if(send_index(i) < maxi) then
        rv%inf(:,send_index(i)) = rv%inf(:,maxi)
        rv%tag(send_index(i)) = rv%tag(maxi)
      endif
      maxi = maxi-1
    enddo
    np = np-nps

! MS: The quicker version runs if relativistic and t > 0.
#ifdef relativistic
    slow_ex = .false.
#else
    slow_ex = .true.
#endif
    if (t .eq. 0.) slow_ex = .true.

! MS: Even if non-relativistic, the fast model is still possible.
    if (slow_ex) then
      slow_ex = .false.
      ! NEW.  If any particles are to be passed to a processor other than a
      ! neighbor, default to the old passing model.  This should be rare, 
      ! except at t = 0 (if the init routine has dumped particles on the 
      ! grid willy-nilly).
      bigjump = .false.
      do i = 0,nprocs-1
        if (.not. any(nb_pe==i)) then
          if (ipsend(i) .gt. 0) bigjump = .true.
            exit     ! No need to waste time once one is found.
        endif
      enddo
      ! Combine info from all PEs
      call MPI_AllReduce(MPI_IN_PLACE,bigjump,1,mpi_logical,&
                         MPI_LOR,MPI_COMM_WORLD,mpi_err)
      if (bigjump) slow_ex = .true.
    endif

! NEW.  If the slow exchange model is necessary, step over every processor.
      procval  = size(uniq_border_pes)
      if (slow_ex) procval = nprocs-1

!   Exchange particles
      do i=1,procval
! NEW.  Step over processors correctly.  For slow case, step over
! everything but myself, for fast case step over nearest neighbors
! (defined in modules.F90)
        if (slow_ex) then
          iprocs = mod(myproc+i,nprocs)         ! Number of PE to send to
          iprocr = mod(myproc+nprocs-i,nprocs)  ! Number of PE to receive from
        else
          iprocs = uniq_border_pes(i)
          iprocr = uniq_border_rev(i)
        endif

        npr = 0	! Number of particles to receive.

! Exchange the number of particles we will send in this turn
        call MPI_Sendrecv (ipsend(iprocs),1,MPI_INTEGER,iprocs,i, &
          npr,1,MPI_INTEGER,iprocr,i,MPI_COMM_WORLD, &
          status,mpi_err)

! Exchange particle data.  rv and tag are sent separately, although it
! would make more sense to define a new MPI type and send them at the
! same time.
        call MPI_Sendrecv ( &
          sendbuff%inf(:,ipstart(iprocs)+1),6*ipsend(iprocs),mpi_prk,iprocs,i, &
          recvbuff%inf,6*npr,mpi_prk,iprocr,i,MPI_COMM_WORLD, &
          status,mpi_err)

        call MPI_Sendrecv ( &
          sendbuff%tag(ipstart(iprocs)+1),ipsend(iprocs),mpi_integer8,iprocs,i, &
          recvbuff%tag,npr, mpi_integer8, iprocr, i, MPI_COMM_WORLD, &
          status, mpi_err)

! Check for particle buffer overflow, exit if that happens
        if (np+npr > maxparticles) then
          write(6,*) &
            '***** redistribute: particle buffer overflow, abort *****', &
		np, npr, myproc,i,slow_ex,ipsend(iprocs)
          call flush(6)
          call exitallpes()
        endif

! Put the received particles into rv.
        rv%inf(1:6,np+1:np+npr) = recvbuff%inf(1:6,1:npr)
        rv%tag(np+1:np+npr) = recvbuff%tag(1:npr)
        np = np+npr
        npr = 0
      enddo

! Are we doing this loop again?
      call MPI_AllReduce(MPI_IN_PLACE,again,1,mpi_logical,&
                         MPI_LOR,MPI_COMM_WORLD,mpi_err)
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
  Type(rvtype) :: rv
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
! The tricky part here is that we have to do that inplace.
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
