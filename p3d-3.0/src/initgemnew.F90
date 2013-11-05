!******************************************************************************
!            3D particle code: single harris sheet initialization
!                           Andreas Zeiler, 1999
!
!                        LATEST CHANGE: July 16, 2001
!
!******************************************************************************

#include "param"
#define initgem 1
#define initgem2 2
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
#define n_0 1.
#define no_background_density
#endif

Subroutine initialize()
  Use pe_env
  Use partfield
  Implicit None

  Real(kind=drk) gx,gy,gz,yy,b,n,sech
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey),dz=lz/(nz*pez),&
                               pi2=6.2831853, pi1=pi2/2
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: curl_x,curl_y,curl_z
  Real(kind=drk) :: xp,yp,zp,xm,ym,zm,inter_jx,inter_jy,inter_jz
  Real(kind=prk) :: rand_num
  Integer i,x,y,z,pe,nsup,xval,yval,zval

  gx(x)=((x-0.5)+my_pex*nx)*dx
  gy(y)=((y-0.5)+my_pey*ny)*dy
  gz(z)=((z-0.5)+my_pez*nz)*dz
  sech(yy)=1/cosh(yy)

! shape of the sheet
  b(yy)=tanh((yy-ly*.5)/w0)
  n(yy)=(sech(real(((yy-ly*.5)/w0),drk))**2)/(2*(T_i+T_e))
  nsup=int(1./(2*(T_i+T_e))+1.)

  call init_pe_env()
  if (nprocs .ne. n_pes .and. myproc == 0) then
    write(6,*) '***** init: compiled for different number of PEs *****'
    call exitallpes()
  endif

! write parameters to log-file
  if (myproc==0) then
     write(6,*) '**********  initgem   **********'
     write(6,*) '********** parameters **********'
     write(6,*) '     grid points nx = ',nx
     write(6,*) '     grid points ny = ',ny
     write(6,*) '     grid points nz = ',nz
     write(6,*) '     processors pex = ',pex
     write(6,*) '     processors pey = ',pey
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
     write(6,*) '     w0 = ',w0
     write(6,*) '     psi0 = ',psi0
#ifdef relativistic
     write(6,*) '     relativistic initialization'
#endif
     write(6,*) '********** parameters **********'
  endif

! set electric and magnetic field
  do z=1,nz; do y=1,ny; do x=1,nx
    b1x(x,y,z)=b(gy(y)); b1y(x,y,z)=0.; b1z(x,y,z)=0.
    e1x(x,y,z)=0.; e1y(x,y,z)=0.; e1z(x,y,z)=0.
  enddo; enddo; enddo

! add perturbation to magnetic field to start reconnection
  do z=1,nz; do y=1,ny; do x=1,nx
    b1x(x,y,z)=b1x(x,y,z)-psi0*pi1/ly*cos(pi2*gx(x)/lx)*cos(pi1*gy(y)/ly)
    b1y(x,y,z)=b1y(x,y,z)-psi0*pi2/lx*sin(pi2*gx(x)/lx)*sin(pi1*gy(y)/ly)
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
! load particles, background density
#ifndef no_background_density
  do i=1,nx*ny*nz*ppg
    np_i=np_i+1
    if (np_i .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
    call location(rvi%inf(1,np_i),rvi%inf(2,np_i),rvi%inf(3,np_i))

! Interpolate density and current.  First find gridpoint _below_ point.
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

    inter_jy = (curl_y(xval,yval,zval)*xp*yp*zp + &
      curl_y(xval,yval,zval+1)        *xp*yp*zm + &
      curl_y(xval+1,yval,zval)        *xm*yp*zp + &
      curl_y(xval+1,yval,zval+1)      *xm*yp*zm + &
      curl_y(xval,yval+1,zval)        *xp*ym*zp + &
      curl_y(xval,yval+1,zval+1)      *xp*ym*zm + &
      curl_y(xval+1,yval+1,zval)      *xm*ym*zp + &
      curl_y(xval+1,yval+1,zval+1)    *xm*ym*zm)

    inter_jz = (curl_z(xval,yval,zval)*xp*yp*zp + &
      curl_z(xval,yval,zval+1)*xp*yp*zm + &
      curl_z(xval+1,yval,zval)*xm*yp*zp + & 
      curl_z(xval+1,yval,zval+1)*xm*yp*zm + &
      curl_z(xval,yval+1,zval)*xp*ym*zp + & 
      curl_z(xval,yval+1,zval+1)*xp*ym*zm + &
      curl_z(xval+1,yval+1,zval)*xm*ym*zp + & 
      curl_z(xval+1,yval+1,zval+1)*xm*ym*zm)

    call maxwellian(real(T_i,drk), real(1.,drk), &
                    rvi%inf(4,np_i), rvi%inf(5,np_i), rvi%inf(6,np_i))

    call veloadd(rvi%inf(4,np_i),rvi%inf(5,np_i),rvi%inf(6,np_i), T_i/(T_i+T_e)*&
        inter_jx/n_0, T_i/(T_i+T_e)*inter_jy/n_0, &
        T_i/(T_i+T_e)*(inter_jz + 2.*(T_i+T_e)*n(real(rvi%inf(2,np_i),drk))/w0)/n_0 )

  enddo
  do i=1,nx*ny*nz*ppg
    np_e=np_e+1
    if (np_e .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
    call location(rve%inf(1,np_e),rve%inf(2,np_e),rve%inf(3,np_e))
! Interpolate density.  First find gridpoint _below_ point.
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

    inter_jy = (curl_y(xval,yval,zval)*xp*yp*zp + &
      curl_y(xval,yval,zval+1)*xp*yp*zm + &
      curl_y(xval+1,yval,zval)*xm*yp*zp + &
      curl_y(xval+1,yval,zval+1)*xm*yp*zm + &
      curl_y(xval,yval+1,zval)*xp*ym*zp + &
      curl_y(xval,yval+1,zval+1)*xp*ym*zm + &
      curl_y(xval+1,yval+1,zval)*xm*ym*zp + &
      curl_y(xval+1,yval+1,zval+1)*xm*ym*zm)

    inter_jz = (curl_z(xval,yval,zval)*xp*yp*zp + &
      curl_z(xval,yval,zval+1)*xp*yp*zm + &
      curl_z(xval+1,yval,zval)*xm*yp*zp + &
      curl_z(xval+1,yval,zval+1)*xm*yp*zm + &
      curl_z(xval,yval+1,zval)*xp*ym*zp + &
      curl_z(xval,yval+1,zval+1)*xp*ym*zm + &
      curl_z(xval+1,yval+1,zval)*xm*ym*zp + &
      curl_z(xval+1,yval+1,zval+1)*xm*ym*zm)

    call maxwellian(real(T_e,drk), real(m_e,drk), &
                    rve%inf(4,np_e), rve%inf(5,np_e), rve%inf(6,np_e))
    call veloadd(rve%inf(4,np_e),rve%inf(5,np_e),rve%inf(6,np_e), -T_e/(T_i+T_e)*&
      inter_jx/n_0,  -T_e/(T_i+T_e)*inter_jy/n_0,  -T_e/(T_i+T_e)*&
      (inter_jz + 2*(T_e+T_i)*n(real(rve%inf(2,np_e),drk))/w0)/n_0 )
  enddo
#endif

! load ions in current sheet
  do i=1,nx*ny*nz*ppg*nsup/n_0
    np_i=np_i+1
    if (np_i .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
!        accept or reject particle according to local density
    call location(rvi%inf(1,np_i),rvi%inf(2,np_i),rvi%inf(3,np_i))
    if (rand_num()*nsup .ge. n(real(rvi%inf(2,np_i),drk))) then!!
      np_i=np_i-1
    else
      call maxwellian(real(T_i,drk), real(1.,drk), &
                      rvi%inf(4,np_i), rvi%inf(5,np_i), rvi%inf(6,np_i))
      call veloadd(rvi%inf(4,np_i),rvi%inf(5,np_i),rvi%inf(6,np_i), &
                   real(0.,drk), real(0.,drk), real(-2*T_i/w0,drk))
    endif
  enddo
! load electrons in current sheet
  do i=1,nx*ny*nz*ppg*nsup/n_0
    np_e=np_e+1
    if (np_e .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
!        accept or reject particle according to local density
    call location(rve%inf(1,np_e),rve%inf(2,np_e),rve%inf(3,np_e))
    if (rand_num()*nsup .ge. n(real(rve%inf(2,np_e),drk))) then
      np_e=np_e-1
    else
      call maxwellian(real(T_e,drk), real(m_e,drk), &
                      rve%inf(4,np_e), rve%inf(5,np_e), rve%inf(6,np_e))
      call veloadd(rve%inf(4,np_e),rve%inf(5,np_e),rve%inf(6,np_e), &
                   real(0.,drk), real(0.,drk), real(2*T_e/w0,drk))
    endif
  enddo
  n_avg=ppg/n_0
#ifndef subtract_average_rho
! force global charge neutrality
  np_i=min(np_i,np_e); np_e=min(np_i,np_e)
#endif

  call assigntag(rvi,np_i,1)
  call assigntag(rve,np_e,-1)

  call redistribute(rvi,np_i)
  call redistribute(rve,np_e)

  call output(0,.true.)

End Subroutine initialize
