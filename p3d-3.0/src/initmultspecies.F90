!******************************************************************************
!             3D particle code: Multiple ion species in double Harris
!                      Extra species added as uniform background
!******************************************************************************

#include "param"
#ifndef b0
#define b0 0.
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
#define n_0 1.
#define no_background_density
#endif

Subroutine initialize()
  Use pe_env
  Use partfield
  Implicit None

  Real(kind=drk) gx,gy,gz,yy,b,n,sech,j
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez),&
                          pi2=6.2831853, pi4=2.*pi2
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: curl_x,curl_y,curl_z
  Integer i,x,y,z,pe,mpi_err,nsup
  Integer :: xval,yval,zval
  Real(kind=drk) :: xp,yp,zp,xm,ym,zm,inter_n,inter_jx,inter_jy,inter_jz
  Real(kind=prk) :: rand_num

  gx(x)=((x-0.5)+my_pex*nx)*dx
  gy(y)=((y-0.5)+my_pey*ny)*dy
  gz(z)=((z-0.5)+my_pez*nz)*dz
  sech(yy)=1/cosh(yy)

! shape of the sheet
  b(yy)=tanh((yy-ly*.25)/w0)-tanh((yy-ly*.75)/w0)+&
	tanh((yy-ly*1.25)/w0)-tanh((yy+ly*.25)/w0)+1
  j(yy) = -1.*(sech((yy-ly*.25)/w0)**2-sech((yy-ly*.75)/w0)**2+&
        sech((yy-ly*1.25)/w0)**2-sech((yy+ly*.25)/w0)**2)/w0
  n(yy) = (1-(b(yy))**2)/(2*(T_i+T_e))
! nsup is the global density maximum
  nsup = 1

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
    write(6,*) '     psi0 = ',psi0
#ifdef relativistic
    write(6,*) '     relativistic initialization'
#endif
    write(6,*) '********** parameters **********'
  endif

! set electric and magnetic field (no kinetic equilibrium with guide field bz)
  do z=1,nz; do y=1,ny; do x=1,nx
    b1x(x,y,z)=b(gy(y)); b1y(x,y,z)=0.; b1z(x,y,z)=b0
    e1x(x,y,z)=0.; e1y(x,y,z)=0.; e1z(x,y,z)=0.
  enddo; enddo; enddo 

! add perturbation to magnetic field to start reconnection
#ifdef bxpert
  do z=1,nz; do y=1,ny; do x=1,nx
    b1x(x,y,z)=b1x(x,y,z)-bxpert*sin(pi2*gx(x)/lx)*sin(pi4*gy(y)/ly)
    b1y(x,y,z)=b1y(x,y,z)+bxpert*ly/(2.*lx)*cos(pi2*gx(x)/lx)*(1-cos(pi4*gy(y)/ly))
  enddo; enddo; enddo 
#else
  do z=1,nz; do y=1,ny; do x=1,nx
!    b1x(x,y,z)=b1x(x,y,z)-psi0*pi4/ly*sin(pi2*gx(x)/lx)*sin(pi4*gy(y)/ly)
!    b1y(x,y,z)=b1y(x,y,z)+psi0*pi2/lx*cos(pi2*gx(x)/lx)*(1-cos(pi4*gy(y)/ly))
    b1y(x,y,z)=b1y(x,y,z)+psi0*pi2/lx*cos(pi2*gx(x)/lx)
  enddo; enddo; enddo
#endif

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
! load particles, background density.  Note that the perturbation is
! made in the background density.  If there is no such thing, J will not
! be curl B.
#ifndef no_background_density
! First ion species
  do i=1,nx*ny*nz*ppg
    np_i=np_i+1
    if (np_i .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif

    call location(rvi%inf(1,np_i),rvi%inf(2,np_i),rvi%inf(3,np_i))

! Find value of J (curl_x, etc.) at position of particle
    call interpolate(rvi%inf(1:3,np_i),curl_x,inter_jx)
    call interpolate(rvi%inf(1:3,np_i),curl_y,inter_jy)
    call interpolate(rvi%inf(1:3,np_i),curl_z,inter_jz)

    call maxwellian(real(T_i,drk), real(1.,drk), &
                    rvi%inf(4,np_i), rvi%inf(5,np_i), rvi%inf(6,np_i))
    call veloadd(rvi%inf(4,np_i),rvi%inf(5,np_i),rvi%inf(6,np_i), T_i/(T_i+T_e)*&
	inter_jx/n_0, T_i/(T_i+T_e)*inter_jy/n_0, &
	T_i/(T_i+T_e)*(inter_jz-j(real(rvi%inf(2,np_i),drk)))/n_0 )

    rvi%tag(np_i) = ishft(ishft(int(1,8),4)+int(1,8),56)
    rvi%tag(np_i) = rvi%tag(np_i) + ishft(int(250,8),48)
  enddo

! Second species.  Note that it does not help balance the current
! density.
!  do i=nx*ny*nz*ppg+1,nx*ny*nz*ppg*(1+pop2)
  do i=nx*ny*nz*ppg+1,nx*ny*nz*ppg*2
    np_i=np_i+1
    if (np_i .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif

    call location(rvi%inf(1,np_i),rvi%inf(2,np_i),rvi%inf(3,np_i))
    call maxwellian(real(T_i,drk), real(massi2,drk), &
                    rvi%inf(4,np_i), rvi%inf(5,np_i), rvi%inf(6,np_i))

    rvi%tag(np_i) = ishft(ishft(int(abs(qi2),8),4)+int(massi2,8),56)
!    rvi%tag(np_i) = rvi%tag(np_i) + ishft(int(250,8),48)
    rvi%tag(np_i) = rvi%tag(np_i) + ishft(int(2,8),48)
  enddo

! Note added electrons to keep charge neutrality
  do i=1,nx*ny*nz*ppg*(1+pop2*qi2)
    np_e=np_e+1
    if (np_e .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
    call location(rve%inf(1,np_e),rve%inf(2,np_e),rve%inf(3,np_e))

! Find value of J (curl_x, etc.) at position of particle
    call interpolate(rve%inf(1:3,np_e),curl_x,inter_jx)
    call interpolate(rve%inf(1:3,np_e),curl_y,inter_jy)
    call interpolate(rve%inf(1:3,np_e),curl_z,inter_jz)

    call maxwellian(real(T_e,drk), real(m_e,drk), &
                    rve%inf(4,np_e), rve%inf(5,np_e), rve%inf(6,np_e))
    call veloadd(rve%inf(4,np_e),rve%inf(5,np_e),rve%inf(6,np_e), &
      -T_e/(T_i+T_e)*inter_jx/(n_0*(1+pop2*qi2)),  &
      -T_e/(T_i+T_e)*inter_jy/(n_0*(1+pop2*qi2)), &
      -T_e/(T_i+T_e)*(inter_jz-j(real(rve%inf(2,np_e),drk))) / &
                (n_0*(1+pop2*qi2)) )

    rve%tag(np_e) = ishft(ishft(int(1,8),4)+int(1,8),56)
    rve%tag(np_e) = rve%tag(np_e) + ishft(int(250,8),48)
  enddo

#endif

! load ions in current sheets
  do i=1,nx*ny*nz*ppg*nsup/n_0
    np_i=np_i+1
    if (np_i .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
! accept or reject particle according to local density
    call location(rvi%inf(1,np_i),rvi%inf(2,np_i),rvi%inf(3,np_i))

    if (rand_num()*nsup .ge. n(real(rvi%inf(2,np_i),drk))) then
      np_i=np_i-1 
    else
      call maxwellian(real(T_i,drk), real(1.,drk), &
                      rvi%inf(4,np_i), rvi%inf(5,np_i), rvi%inf(6,np_i))
      call veloadd(rvi%inf(4,np_i),rvi%inf(5,np_i),rvi%inf(6,np_i), &
        real(0.,drk),real(0.,drk), T_i/(T_i+T_e)* &
        j(real(rvi%inf(2,np_i),drk))/n(real(rvi%inf(2,np_i),drk)))

      rvi%tag(np_i) = ishft(ishft(int(1,8),4)+int(1,8),56)
      rvi%tag(np_i) = rvi%tag(np_i) + ishft(int(250,8),48)
    endif
  enddo

! load electrons in current sheets
  do i=1,nx*ny*nz*ppg*nsup/n_0
    np_e=np_e+1
    if (np_e .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
! accept or reject particle according to local density
    call location(rve%inf(1,np_e),rve%inf(2,np_e),rve%inf(3,np_e))

    if (rand_num()*nsup .ge. n(real(rve%inf(2,np_e),drk))) then
      np_e=np_e-1 
    else
      call maxwellian(real(T_e,drk), real(m_e,drk), &
                      rve%inf(4,np_e), rve%inf(5,np_e), rve%inf(6,np_e))
      call veloadd(rve%inf(4,np_e),rve%inf(5,np_e),rve%inf(6,np_e), &
        real(0.,drk), real(0.,drk), -T_e/(T_i+T_e)*&
        j(real(rve%inf(2,np_e),drk))/n(real(rve%inf(2,np_e),drk)))

      rve%tag(np_e) = ishft(ishft(int(1,8),4)+int(1,8),56)
      rve%tag(np_e) = rve%tag(np_e) + ishft(int(250,8),48)
    endif
  enddo

  n_avg=ppg/n_0

! Forcing global charge neutrality is harder since particles can have
! different charges.  Uncomment and fix this up if deemed necessary.
!#ifndef subtract_average_rho
!! force global charge neutrality
!  np_i=min(np_i,np_e)
!  np_e = np_i
!#endif

  call assigntag(rvi,np_i,1)
  call assigntag(rve,np_e,-1)

  call redistribute(rvi,np_i)
  call redistribute(rve,np_e)

  call output(0,.true.)
End Subroutine initialize
