!******************************************************************************
!             3D particle code: dipolarization front 
!                           James Drake, 2013
!
!                      LATEST CHANGE:
!
!******************************************************************************

#include "param"
#ifndef b0
#define b0 0.1
#endif
#ifndef psi0
#define psi0 0.
#endif
#ifndef w0
#define w0 1.
#endif
#ifndef T_i
#define T_i 0.
#endif
#ifndef T_e
#define T_e 0.
#endif
#ifndef n_0
#define n_0 1.0
#define no_background_density
#endif

Subroutine initialize()
  Use pe_env
  Use partfield
  Implicit None

  Real(kind=drk) gx,gy,gz,xx,yy,bx,by,bz,bp,n,nsup,j,gg,TT,vx,hh
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez),&
                   pi2=6.2831853, pi4=2.*pi2 , ly2=ly/2., lx2=lx/2., wx=lx/4.,&
                   wy=ly*0.1, psi00=0.5/(1.-wy/ly2), vx0=1.0/sqrt(n_0)
  Integer, Parameter :: nxx = 8
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: curl_x,curl_y,curl_z
  Integer i,x,y,z,pe,mpi_err
  Real(kind=drk) :: realx,realy,realz
  Integer :: xval,yval,zval
  Real(kind=drk) :: xp,yp,zp,xm,ym,zm,inter_n,inter_jx,inter_jy,inter_jz,&
                    inter_vx,inter_vy,inter_vz,inter_T 

  Real(kind=prk) :: rand_num

  gx(x)=((x-0.5)+my_pex*nx)*dx
  gy(y)=((y-0.5)+my_pey*ny)*dy
  gz(z)=((z-0.5)+my_pez*nz)*dz
 

! Structure of the exhaust

  hh(xx)=exp(-((xx-lx2)/wx)**nxx)
 
  bx(xx,yy)=psi00*hh(xx)*(-tanh((yy-ly2+wy)/w0)+tanh((yy-ly2-wy)/w0)+&
	(wy/ly2)*(tanh(yy/w0)-tanh((yy-ly)/w0)))+1.0

! Rewrite by to avoid overflow errors in the cosh terms for large y.
  by(xx,yy)=(psi00*w0*nxx/wx)*((xx-lx2)/wx)**(nxx-1)*hh(xx)*&
           (alog( 1./(exp(2*wy/w0) + exp(-(2*yy-ly)/w0)) + &
	   	  1./(exp(-2*wy/w0) + exp((2*yy-ly)/w0))) + &	          
           (wy/ly2)*( (2*yy-ly)/w0 + &
	   alog( (1+exp(-2*yy/w0))/(1+exp(-2*(ly-yy)/w0)))))

  bp(xx,yy)=sqrt(bx(xx,yy)**2+by(xx,yy)**2)

! Define a function that is unity in the exhaust and zero elsewhere to help 
! calculate the exhaust structure

  gg(xx,yy)=1./(1.+(bp(xx,yy)/0.1)**4)

! bz is nonzero only in the exhaust

  bz(xx,yy)=b0*gg(xx,yy)

! The density is reduced to n_0 in the exhaust and is unity outside

  n(xx,yy)=1.-(1.-n_0)*gg(xx,yy)

! Use pressure balance to calculate T with the ambient pressure equal to  the 
! magnetic pressure

!  TT(xx,yy)=(1.0-bp(xx,yy)**2/2.-bz(xx,yy)**2/2.)/n(xx,yy)
  TT(xx,yy)=(1.0-0.*bp(xx,yy)**2/2.-bz(xx,yy)**2/2.)/n(xx,yy)

! The velocity in the exhaust is given by the upstream Alfven speed

  vx(xx,yy)=-vx0*gg(xx,yy)


! j(yy) = -(sech((yy-ly*.375)/w0)**2-sech((yy-ly*.625)/w0)**2+&
!        sech((yy-ly*1.375)/w0)**2-sech((yy+ly*.375)/w0)**2)/w0

  nsup = 1.

! Anything processor dependent must be done after this next line.
  call init_pe_env()
  if (nprocs .ne. n_pes .and. myproc == 0) then
    write(6,*) '***** init: compiled for different number of PEs *****'
    call exitallpes()
  endif

! write parameters to log-file
  if (myproc==0) then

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
    write(6,*) '     m_e = ',m_e
    write(6,*) '     part./gridp. = ',ppg
    write(6,*) '     T_i = ',T_i
    write(6,*) '     T_e = ',T_e
#ifndef no_background_density
    write(6,*) '     n_0 = ',n_0
#else
    write(6,*) '     n_0 = 0'
#endif
    write(6,*) '     b0 = ',b0
    write(6,*) '     w0 = ',w0
    write(6,*) '     wx = ',wx
    write(6,*) '     wy = ',wy
#ifdef relativistic
    write(6,*) '     relativistic initialization'
#endif
    write(6,*) '********** parameters **********'
  endif

! set electric and magnetic field (no kinetic equilibrium with guide field bz)
  do z=1,nz; do y=1,ny; do x=1,nx

!    b1x(x,y,z)=bx(gx(x),gy(y)); b1y(x,y,z)=by(gx(x),gy(y))
    b1x(x,y,z)=0.; b1y(x,y,z)=0.
    b1z(x,y,z)=bz(gx(x),gy(y))
    e1x(x,y,z)=0.; e1y(x,y,z)=0.; e1z(x,y,z)=0.
  enddo; enddo; enddo 

!this updates the ghost_cells x=0,x=nx+1,...
  call bound_b(b1x,b1y,b1z)
  do z=1,nz; do y=1,ny; do x=1,nx
    curl_x(x,y,z)=(b1z(x,y+1,z)-b1z(x,y-1,z))/(2.*dy)- &
                  (b1y(x,y,z+1)-b1y(x,y,z-1))/(2.*dz) 
    curl_y(x,y,z)=(b1x(x,y,z+1)-b1x(x,y,z-1))/(2.*dz)- &
                  (b1z(x+1,y,z)-b1z(x-1,y,z))/(2.*dx) 
    curl_z(x,y,z)=(b1y(x+1,y,z)-b1y(x-1,y,z))/(2.*dx)- &
                  (b1x(x,y+1,z)-b1x(x,y-1,z))/(2.*dy)
  enddo; enddo; enddo
  call bound_j(curl_x,curl_y,curl_z)

  np_i=0; np_e=0
! load particles. 

  do i=1,nx*ny*nz*ppg
    np_i=np_i+1
    if (np_i .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif

    call location(rvi%inf(1,np_i),rvi%inf(2,np_i),rvi%inf(3,np_i))

! Move the particle to current processor.  Need to be careful
! that particles are not slightly shifted across boundaries due
! to arithmetic.  
    rvi%inf(1,np_i) = (lx*my_pex)/pex + mod(rvi%inf(1,np_i),lx/pex)
    rvi%inf(2,np_i) = (ly*my_pey)/pey + mod(rvi%inf(2,np_i),ly/pey)
    rvi%inf(3,np_i) = (lz*my_pez)/pez + mod(rvi%inf(3,np_i),lz/pez)
    if(rvi%inf(1,np_i) .ge. lx*(my_pex+1)/pex) then
      rvi%inf(1,np_i) = rvi%inf(1,np_i) - lx/pex
    endif
    if(rvi%inf(2,np_i) .ge. ly*(my_pey+1)/pey) then
      rvi%inf(2,np_i) = rvi%inf(2,np_i) - ly/pey
    endif
    if(rvi%inf(3,np_i) .ge. lz*(my_pez+1)/pez) then
      rvi%inf(3,np_i) = rvi%inf(3,np_i) - lz/pez
    endif

! Use rejection method to control the number of particls
 if (rand_num()*real(nsup,prk) .ge. n(real(rvi%inf(1,np_i),prk),real(rvi%inf(2,np_i),prk))) then
      np_i=np_i-1 
    else

! Include the shift in velocity due to the current and flow.
! Interpolate current.  First find gridpoint _below_ point.
    xval = int(rvi%inf(1,np_i)/dx-my_pex*nx+0.5)
    yval = int(rvi%inf(2,np_i)/dy-my_pey*ny+0.5)
    zval = int(rvi%inf(3,np_i)/dz-my_pez*nz+0.5)
    xm=rvi%inf(1,np_i)/dx-my_pex*nx+0.5-xval; xp=1.-xm
    ym=rvi%inf(2,np_i)/dy-my_pey*ny+0.5-yval; yp=1.-ym
    zm=rvi%inf(3,np_i)/dz-my_pez*nz+0.5-zval; zp=1.-zm

    inter_jx = (curl_x(xval,yval,zval)*xp*yp*zp + &
      curl_x(xval,yval,zval+1)        *xp*yp*zm + &
      curl_x(xval+1,yval,zval)        *xm*yp*zp + &
      curl_x(xval+1,yval,zval+1)      *xm*yp*zm + &
      curl_x(xval,yval+1,zval)        *xp*ym*zp + &
      curl_x(xval,yval+1,zval+1)      *xp*ym*zm + &
      curl_x(xval+1,yval+1,zval)      *xm*ym*zp + &
      curl_x(xval+1,yval+1,zval+1)    *xm*ym*zm) 
    inter_vx = inter_jx/n(real(rvi%inf(1,np_i),prk),real(rvi%inf(2,np_i),prk)) & 
      *T_i/(T_i+T_e) + &
      vx(real(rvi%inf(1,np_i),prk),real(rvi%inf(2,np_i),prk))
 

    inter_jy = (curl_y(xval,yval,zval)*xp*yp*zp + &
      curl_y(xval,yval,zval+1)        *xp*yp*zm + &
      curl_y(xval+1,yval,zval)        *xm*yp*zp + &
      curl_y(xval+1,yval,zval+1)      *xm*yp*zm + &
      curl_y(xval,yval+1,zval)        *xp*ym*zp + &
      curl_y(xval,yval+1,zval+1)      *xp*ym*zm + &
      curl_y(xval+1,yval+1,zval)      *xm*ym*zp + &
      curl_y(xval+1,yval+1,zval+1)    *xm*ym*zm)
    inter_vy = inter_jy/n(real(rvi%inf(1,np_i),prk),real(rvi%inf(2,np_i),prk))* &
      T_i/(T_i+T_e)

    inter_jz = (curl_z(xval,yval,zval)*xp*yp*zp + &
      curl_z(xval,yval,zval+1)*xp*yp*zm + &
      curl_z(xval+1,yval,zval)*xm*yp*zp + & 
      curl_z(xval+1,yval,zval+1)*xm*yp*zm + &
      curl_z(xval,yval+1,zval)*xp*ym*zp + & 
      curl_z(xval,yval+1,zval+1)*xp*ym*zm + &
      curl_z(xval+1,yval+1,zval)*xm*ym*zp + & 
      curl_z(xval+1,yval+1,zval+1)*xm*ym*zm) 
    inter_vz = inter_jz/n(real(rvi%inf(1,np_i),prk),real(rvi%inf(2,np_i),prk))* &   
      T_i/(T_i+T_e)

 
    inter_T = TT(real(rvi%inf(1,np_i),prk),real(rvi%inf(2,np_i),prk))* &
      T_i/(T_i+T_e)


    call maxwellian(real(inter_T,drk), real(1.,drk), &
                    rvi%inf(4,np_i), rvi%inf(5,np_i), rvi%inf(6,np_i))

    call veloadd(rvi%inf(4,np_i),rvi%inf(5,np_i),rvi%inf(6,np_i), &
	inter_vx, inter_vy, inter_vz)
    endif

  enddo

  do i=1,nx*ny*nz*ppg
    np_e=np_e+1
    if (np_e .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
    call location(rve%inf(1,np_e),rve%inf(2,np_e),rve%inf(3,np_e))
! Move the particle to current processor.  Need to be careful
! that particles are not slightly shifted across boundaries due
! to arithmetic. 
    rve%inf(1,np_e) = lx*my_pex/pex + mod(rve%inf(1,np_e),lx/pex)
    rve%inf(2,np_e) = ly*my_pey/pey + mod(rve%inf(2,np_e),ly/pey)
    rve%inf(3,np_e) = lz*my_pez/pez + mod(rve%inf(3,np_e),lz/pez)
    if(rve%inf(1,np_e) .ge. lx*(my_pex+1)/pex) then
      rve%inf(1,np_e) = rve%inf(1,np_e) - lx/pex
    endif
    if(rve%inf(2,np_e) .ge. ly*(my_pey+1)/pey) then
      rve%inf(2,np_e) = rve%inf(2,np_e) - ly/pey
    endif
    if(rve%inf(3,np_e) .ge. lz*(my_pez+1)/pez) then
      rve%inf(3,np_e) = rve%inf(3,np_e) - lz/pez
    endif

! Use rejection method to control the number of particles
 if (rand_num()*real(nsup,prk) .ge. n(real(rve%inf(1,np_e),prk),real(rve%inf(2,np_e),prk))) then
      np_e=np_e-1 
    else

! Include the shift in the velocity due to current and flow.
! Interpolate current.  First find gridpoint _below_ point.
    xval = int(rve%inf(1,np_e)/dx-my_pex*nx+0.5)
    yval = int(rve%inf(2,np_e)/dy-my_pey*ny+0.5)
    zval = int(rve%inf(3,np_e)/dz-my_pez*nz+0.5)
    xm=rve%inf(1,np_e)/dx-my_pex*nx+0.5-xval; xp=1.-xm
    ym=rve%inf(2,np_e)/dy-my_pey*ny+0.5-yval; yp=1.-ym
    zm=rve%inf(3,np_e)/dz-my_pez*nz+0.5-zval; zp=1.-zm

    inter_jx = (curl_x(xval,yval,zval)*xp*yp*zp + &
      curl_x(xval,yval,zval+1)*xp*yp*zm + &
      curl_x(xval+1,yval,zval)*xm*yp*zp + &
      curl_x(xval+1,yval,zval+1)*xm*yp*zm + &
      curl_x(xval,yval+1,zval)*xp*ym*zp + &
      curl_x(xval,yval+1,zval+1)*xp*ym*zm + &
      curl_x(xval+1,yval+1,zval)*xm*ym*zp + &
      curl_x(xval+1,yval+1,zval+1)*xm*ym*zm) 
    inter_vx = -inter_jx/n(real(rve%inf(1,np_e),prk),real(rve%inf(2,np_e),prk))* & 
      T_e/(T_i+T_e) + &
      vx(real(rve%inf(1,np_e),prk),real(rve%inf(2,np_e),prk))
 

    inter_jy = (curl_y(xval,yval,zval)*xp*yp*zp + &
      curl_y(xval,yval,zval+1)*xp*yp*zm + &
      curl_y(xval+1,yval,zval)*xm*yp*zp + &
      curl_y(xval+1,yval,zval+1)*xm*yp*zm + &
      curl_y(xval,yval+1,zval)*xp*ym*zp + &
      curl_y(xval,yval+1,zval+1)*xp*ym*zm + &
      curl_y(xval+1,yval+1,zval)*xm*ym*zp + &
      curl_y(xval+1,yval+1,zval+1)*xm*ym*zm)
    inter_vy = -inter_jy/n(real(rve%inf(1,np_e),prk),real(rve%inf(2,np_e),prk))* & 
      T_e/(T_i+T_e)

    inter_jz = (curl_z(xval,yval,zval)*xp*yp*zp + &
      curl_z(xval,yval,zval+1)*xp*yp*zm + &
      curl_z(xval+1,yval,zval)*xm*yp*zp + &
      curl_z(xval+1,yval,zval+1)*xm*yp*zm + &
      curl_z(xval,yval+1,zval)*xp*ym*zp + &
      curl_z(xval,yval+1,zval+1)*xp*ym*zm + &
      curl_z(xval+1,yval+1,zval)*xm*ym*zp + &
      curl_z(xval+1,yval+1,zval+1)*xm*ym*zm)
    inter_vz = -inter_jz/n(real(rve%inf(1,np_e),prk),real(rve%inf(2,np_e),prk))* & 
      T_e/(T_i+T_e)

    inter_T = TT(real(rve%inf(1,np_e),prk),real(rve%inf(2,np_e),prk))* &
      T_e/(T_i+T_e)

    call maxwellian(real(inter_T,drk), real(m_e,drk), &
                    rve%inf(4,np_e), rve%inf(5,np_e), rve%inf(6,np_e))
    call veloadd(rve%inf(4,np_e),rve%inf(5,np_e),rve%inf(6,np_e), &
      inter_vx,  inter_vy, inter_vz)

  endif
 enddo

!  n_avg=ppg/n_0
  n_avg=ppg
#ifndef subtract_average_rho
! force global charge neutrality
  np_i=min(np_i,np_e)
  np_e = np_i
#endif
  call redistribute(rvi,np_i)
  call redistribute(rve,np_e)

  call output(0,.true.)
End Subroutine initialize
