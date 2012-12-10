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

Subroutine init_speed()
  Use pe_env
  Use partfield
  Implicit None

  Real(kind=drk) gy,yy,b,n
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
  Integer i,x,y,z,pe
  Real(kind=prk) rand_num

  gy(y)=((y-0.5)+my_pey*ny)*dy

! shape of the sheet
  b(yy) = 1.
!  b(yy) = sin(2*3.14149265358979d0/ly*yy)

! Anything processor dependent must be done after this next line.
  call init_pe_env()
  if (nprocs .ne. n_pes .and. myproc == 0) then
    write(6,*) '***** init: compiled for different number of PEs *****'
    call exitallpes()
  endif

! write parameters to log-file
  if (myproc==0) then
    write(6,*) '********** speed **********'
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

! set electric and magnetic field (no kinetic equilibrium with guide field bz)
  do z=1,nz; do y=1,ny; do x=1,nx
    b1x(x,y,z)=b(gy(y)); b1y(x,y,z)=0.; b1z(x,y,z)=b0
    e1x(x,y,z)=0.; e1y(x,y,z)=0.; e1z(x,y,z)=0.
  enddo; enddo; enddo 

  np_i=0; np_e=0
! load particles, background density.  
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
    rvi%inf(1,np_i) = lx*my_pex/pex + mod(rvi%inf(1,np_i),real(lx,prk)/pex)
    rvi%inf(2,np_i) = ly*my_pey/pey + mod(rvi%inf(2,np_i),real(ly,prk)/pey)
    rvi%inf(3,np_i) = lz*my_pez/pez + mod(rvi%inf(3,np_i),real(lz,prk)/pez)
    if(rvi%inf(1,np_i) .ge. lx*(my_pex+1)/pex) then
      rvi%inf(1,np_i) = rvi%inf(1,np_i) - lx/pex
    endif
    if(rvi%inf(2,np_i) .ge. ly*(my_pey+1)/pey) then
      rvi%inf(2,np_i) = rvi%inf(2,np_i) - ly/pey
    endif
    if(rvi%inf(3,np_i) .ge. lz*(my_pez+1)/pez) then
      rvi%inf(3,np_i) = rvi%inf(3,np_i) - lz/pez
    endif

    call maxwellian(real(T_i,drk), real(1.,drk), &
                    rvi%inf(4,np_i), rvi%inf(5,np_i), rvi%inf(6,np_i))

    rve%inf(1,np_i) = rvi%inf(1,np_i)
    rve%inf(2,np_i) = rvi%inf(2,np_i)
    rve%inf(3,np_i) = rvi%inf(3,np_i)
    call maxwellian(real(T_e,drk), real(m_e,drk), &
                    rve%inf(4,np_i), rve%inf(5,np_i), rve%inf(6,np_i))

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
End Subroutine init_speed
