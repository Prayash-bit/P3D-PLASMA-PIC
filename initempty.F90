!******************************************************************************
!             3D particle code: empty box, no E or B field
!                           Andreas Zeiler, 1999
!
!                      LATEST CHANGE: April 16, 2003
!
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

Subroutine init_empty()
  Use pe_env
  Use partfield
  Implicit None

  Real(kind=drk) gx,gy,gz,yy,b,n,sech
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Integer :: i,x,y,z,maxx,maxy,maxz


  gx(x)=((x-0.5)+my_pex*nx)*dx
  gy(y)=((y-0.5)+my_pey*ny)*dy
  gz(z)=((z-0.5)+my_pez*nz)*dz
  sech(yy)=1/cosh(yy)

! Anything processor dependent must be done after this next line.
  call init_pe_env()

  if (nprocs .ne. n_pes .and. myproc == 0) then
    write(6,*) '***** init: compiled for different number of PEs *****'
    call exitallpes()
  endif

! write parameters to log-file
  if (myproc==0) then
    write(6,*) '********** empty **********'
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

! set electric and magnetic field
  do z=1,nz; do y=1,ny; do x=1,nx
    b1x(x,y,z)=0.; b1y(x,y,z)=0.; b1z(x,y,z)=0.
    e1x(x,y,z)=0.; e1y(x,y,z)=0.; e1z(x,y,z)=0.
  enddo; enddo; enddo 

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
    call maxwellian(real(T_i,drk), real(1.,drk), &
                    rvi%inf(4,np_i), rvi%inf(5,np_i), rvi%inf(6,np_i))
    call veloadd(rvi%inf(4,np_i),rvi%inf(5,np_i),rvi%inf(6,np_i),real(20.,drk),0.,0.)

  enddo
  do i=1,nx*ny*nz*ppg
    np_e=np_e+1
    if (np_e .gt. maxparticles) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
    call location(rve%inf(1,np_e),rve%inf(2,np_e),rve%inf(3,np_e))
    call maxwellian(real(T_e,drk), real(m_e,drk), &
                    rve%inf(4,np_e), rve%inf(5,np_e), rve%inf(6,np_e))
    call veloadd(rve%inf(4,np_e),rve%inf(5,np_e),rve%inf(6,np_e),real(20.,drk),0.,0.)
  enddo
#endif

  n_avg=ppg/n_0

#ifndef subtract_average_rho
! force global charge neutrality
  np_i=min(np_i,np_e); np_e=min(np_i,np_e)
#endif

  call assigntag(rvi,np_i,1)
  call assigntag(rve,np_e,-1)

  call redistribute(rvi,np_i)
  call redistribute(rve,np_e)

write(6,*) myproc,rvi%tag(1)
write(6,*) myproc,rve%tag(1)

!maxx = 1000000; maxy = 100000; maxz = 100000
!  do i=1,np_i
!    x=int((rvi%inf(1,i)*2)/dx)
!    y=int((rvi%inf(2,i)*2)/dy)
!    z=int((rvi%inf(3,i)*2)/dz)
!    rvi%cell(i) = x + y*(2*nx*pex) + z*(2*nx*pex)*(2*ny*pey)
!    if (rvi%cell(i) .eq. 262143) then
!	maxx = mod(mod(rvi%cell(i),2*nx*pex*2*ny*pey),2*nx*pex)/(2*nx)
!	maxy = mod(rvi%cell(i),2*nx*pex*2*ny*pey)/(2*nx*pex*2*ny)
!	maxz = rvi%cell(i)/(2*nx*pex*2*ny*pey*2*nz)
!write(6,*) maxx,maxy,maxz,myproc
!    endif
!  enddo

  call output(0,.true.)
End Subroutine init_empty
