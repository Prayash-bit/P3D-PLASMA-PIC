!******************************************************************************
!             3D particle code: simple constant B field for scaling
!                           Andreas Zeiler, 1999
!
!                      LATEST CHANGE: February 1, 2007
!
!******************************************************************************

#include "param"
#ifndef b0
#define b0 0.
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

  Real(kind=drk) gy,yy,b,n,gx,xx,gauss1,gauss2,bx,by,jz,a_par
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: curl_x,curl_y,curl_z
  Integer i,x,y,z,pe
  Real(kind=prk) rand_num
  Real(kind=drk) :: inter_jx,inter_jy,inter_jz
  Integer :: xval,yval,zval

  gx(x)=((x-0.5)+my_pex*nx)*dx
  gy(y)=((y-0.5)+my_pey*ny)*dy
  gauss1(xx,yy) = psi0*exp(-( (xx-0.3*lx)**2 + (yy-ly/2)**2)/w0**2)
  gauss2(xx,yy) = psi0*exp(-( (xx-0.7*lx)**2 + (yy-ly/2)**2)/w0**2)
!  gauss1(xx,yy) = psi0*exp(-( (xx-0.275*lx)**2 + (yy-ly/2)**2)/w0**2)
!  gauss2(xx,yy) = psi0*exp(-( (xx-0.725*lx)**2 + (yy-ly/2)**2)/w0**2)
!  gauss1(xx,yy) = 0.00161*exp(-( (xx-0.275*lx)**2+(yy-ly/2)**2)*(2*3.14159)**2)
!  gauss2(xx,yy) = 0.00161*exp(-( (xx-0.725*lx)**2+(yy-ly/2)**2)*(2*3.14159)**2)
  a_par(xx,yy) = gauss1(xx,yy) + gauss2(xx,yy)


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
#ifdef relativistic
    write(6,*) '     relativistic initialization'
#endif
    write(6,*) '********** parameters **********'
  endif

! Calculate B from psi
  do z=1,nz; do y=1,ny; do x=1,nx
    b1x(x,y,z)=(a_par(gx(x),gy(y+1))-a_par(gx(x),gy(y-1)))/(2.*dy)
    b1y(x,y,z)=-1*(a_par(gx(x+1),gy(y))-a_par(gx(x-1),gy(y)))/(2.*dx)
    b1z(x,y,z) = b0
  enddo; enddo; enddo
  call bound_b(b1x,b1y,b1z)

! set electric and magnetic field (no kinetic equilibrium with guide field bz)
  do z=1,nz; do y=1,ny; do x=1,nx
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
! load particles, background density.  
  do i=1,nx*ny*nz*ppg
    np_i=np_i+1
    if (np_i .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif

    call location(rvi%inf(1,np_i),rvi%inf(2,np_i),rvi%inf(3,np_i))
    call maxwellian2(real(T_i,drk), real(1.,drk),real(0.,drk),&
         real(0.,drk),real(0.,drk), &
                    rvi%inf(4,np_i), rvi%inf(5,np_i), rvi%inf(6,np_i))

! Place electrons on top of ions.
    rve%inf(1,np_i) = rvi%inf(1,np_i)
    rve%inf(2,np_i) = rvi%inf(2,np_i)
    rve%inf(3,np_i) = rvi%inf(3,np_i)

    call interpolate(rve%inf(1:3,np_i),curl_x,inter_jx)
    call interpolate(rve%inf(1:3,np_i),curl_y,inter_jy)
    call interpolate(rve%inf(1:3,np_i),curl_z,inter_jz)

!    call maxwellian(real(T_e,drk), real(m_e,drk), &
!         rve%inf(4,np_i), rve%inf(5,np_i), rve%inf(6,np_i))
!    call veloadd(rve%inf(4,np_i), rve%inf(5,np_i), rve%inf(6,np_i), &
!    	 	real(0.,drk),real(0.,drk),-1*real(inter_jz,drk))

    call maxwellian2(real(T_e,drk), real(m_e,drk), real(0.,drk), &
         real(0.,drk),-1*real(inter_jz,drk),&
         rve%inf(4,np_i), rve%inf(5,np_i), rve%inf(6,np_i))

    rvi%tag(np_i) = ishft(ishft(int(1,8),4)+int(1,8),56)
    rve%tag(np_i) = ishft(ishft(int(1,8),4)+int(1,8),56)
  enddo
  np_e = np_i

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
