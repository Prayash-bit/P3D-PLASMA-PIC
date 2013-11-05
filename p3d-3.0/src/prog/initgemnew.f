!******************************************************************************
! 3D particle code: single harris sheet initialization
! Andreas Zeiler, 1999
!
! LATEST CHANGE: July 16, 2001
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
Subroutine initialize()
  Use pe_env
  Use partfield
  Implicit None

  Real(kind=8) gx,gy,gz,yy,b,n,sech
  Real(kind=8), Parameter :: dx=25.6/(64*8), dy=12.8/(64*4),dz=1./(1*1),&
                               pi2=6.2831853, pi1=pi2/2
  Real(kind=8), Dimension(0:64 +1,0:64 +1,0:1 +1) :: curl_x,curl_y,curl_z
  Real(kind=8) :: xp,yp,zp,xm,ym,zm,inter_jx,inter_jy,inter_jz
  Real(kind=4) :: rand_num
  Integer i,x,y,z,pe,nsup,xval,yval,zval

  gx(x)=((x-0.5)+my_pex*64)*dx
  gy(y)=((y-0.5)+my_pey*64)*dy
  gz(z)=((z-0.5)+my_pez*1)*dz
  sech(yy)=1/cosh(yy)

! shape of the sheet
  b(yy)=tanh((yy-12.8*.5)/0.5)
  n(yy)=(sech(real(((yy-12.8*.5)/0.5),8))**2)/(2*(5./12 +1./12))
  nsup=int(1./(2*(5./12 +1./12))+1.)

  call init_pe_env()
  if (nprocs .ne. n_pes .and. myproc == 0) then
    write(6,*) '***** init: compiled for different number of PEs *****'
    call exitallpes()
  endif

! write parameters to log-file
  if (myproc==0) then
     write(6,*) '**********  initgem   **********'
     write(6,*) '********** parameters **********'
     write(6,*) '     grid points nx = ',64
     write(6,*) '     grid points ny = ',64
     write(6,*) '     grid points nz = ',1
     write(6,*) '     processors pex = ',8
     write(6,*) '     processors pey = ',4
     write(6,*) '     edge length lx = ',25.6
     write(6,*) '     edge length ly = ',12.8
     write(6,*) '     edge length lz = ',1.
     write(6,*) '     m_e = ',0.04
     write(6,*) '     part./gridp. = ',500
     write(6,*) '     T_i = ',5./12
     write(6,*) '     T_e = ',1./12

     write(6,*) '     n_0 = ',0.2



     write(6,*) '     w0 = ',0.5
     write(6,*) '     psi0 = ',0.1

     write(6,*) '     relativistic initialization'

     write(6,*) '********** parameters **********'
  endif

! set electric and magnetic field
  do z=1,1; do y=1,64; do x=1,64
    b1x(x,y,z)=b(gy(y)); b1y(x,y,z)=0.; b1z(x,y,z)=0.
    e1x(x,y,z)=0.; e1y(x,y,z)=0.; e1z(x,y,z)=0.
  enddo; enddo; enddo

! add perturbation to magnetic field to start reconnection
  do z=1,1; do y=1,64; do x=1,64
    b1x(x,y,z)=b1x(x,y,z)-0.1*pi1/12.8*cos(pi2*gx(x)/25.6)*cos(pi1*gy(y)/12.8)
    b1y(x,y,z)=b1y(x,y,z)-0.1*pi2/25.6*sin(pi2*gx(x)/25.6)*sin(pi1*gy(y)/12.8)
  enddo; enddo; enddo

!this updates the ghost_cells x=0,x=64 +1,...
  call bound_b(b1x,b1y,b1z)
  do z=1,1; do y=1,64; do x=1,64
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

  do i=1,64*64*1*500
    np_i=np_i+1
    if (np_i .gt. 10000000) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
    call location(rvi%inf(1,np_i),rvi%inf(2,np_i),rvi%inf(3,np_i))

! Interpolate density and current. First find gridpoint _below_ point.
    xval = int(rvi%inf(1,np_i)/dx-my_pex*64 +0.5)
    yval = int(rvi%inf(2,np_i)/dy-my_pey*64 +0.5)
    zval = int(rvi%inf(3,np_i)/dz-my_pez*1 +0.5)
    xm=rvi%inf(1,np_i)/dx-my_pex*64 +0.5-xval; xp=1.-xm
    ym=rvi%inf(2,np_i)/dy-my_pey*64 +0.5-yval; yp=1.-ym
    zm=rvi%inf(3,np_i)/dz-my_pez*1 +0.5-zval; zp=1.-zm

    inter_jx = (curl_x(xval,yval,zval)*xp*yp*zp + &
      curl_x(xval,yval,zval+1) *xp*yp*zm + &
      curl_x(xval+1,yval,zval) *xm*yp*zp + &
      curl_x(xval+1,yval,zval+1) *xm*yp*zm + &
      curl_x(xval,yval+1,zval) *xp*ym*zp + &
      curl_x(xval,yval+1,zval+1) *xp*ym*zm + &
      curl_x(xval+1,yval+1,zval) *xm*ym*zp + &
      curl_x(xval+1,yval+1,zval+1) *xm*ym*zm)

    inter_jy = (curl_y(xval,yval,zval)*xp*yp*zp + &
      curl_y(xval,yval,zval+1) *xp*yp*zm + &
      curl_y(xval+1,yval,zval) *xm*yp*zp + &
      curl_y(xval+1,yval,zval+1) *xm*yp*zm + &
      curl_y(xval,yval+1,zval) *xp*ym*zp + &
      curl_y(xval,yval+1,zval+1) *xp*ym*zm + &
      curl_y(xval+1,yval+1,zval) *xm*ym*zp + &
      curl_y(xval+1,yval+1,zval+1) *xm*ym*zm)

    inter_jz = (curl_z(xval,yval,zval)*xp*yp*zp + &
      curl_z(xval,yval,zval+1)*xp*yp*zm + &
      curl_z(xval+1,yval,zval)*xm*yp*zp + &
      curl_z(xval+1,yval,zval+1)*xm*yp*zm + &
      curl_z(xval,yval+1,zval)*xp*ym*zp + &
      curl_z(xval,yval+1,zval+1)*xp*ym*zm + &
      curl_z(xval+1,yval+1,zval)*xm*ym*zp + &
      curl_z(xval+1,yval+1,zval+1)*xm*ym*zm)

    call maxwellian(real(5./12,8), real(1.,8), &
                    rvi%inf(4,np_i), rvi%inf(5,np_i), rvi%inf(6,np_i))

    call veloadd(rvi%inf(4,np_i),rvi%inf(5,np_i),rvi%inf(6,np_i), 5./12/(5./12 +1./12)*&
        inter_jx/0.2, 5./12/(5./12 +1./12)*inter_jy/0.2, &
        5./12/(5./12 +1./12)*(inter_jz + 2.*(5./12 +1./12)*n(real(rvi%inf(2,np_i),8))/0.5)/0.2 )

  enddo
  do i=1,64*64*1*500
    np_e=np_e+1
    if (np_e .gt. 10000000) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
    call location(rve%inf(1,np_e),rve%inf(2,np_e),rve%inf(3,np_e))
! Interpolate density. First find gridpoint _below_ point.
    xval = int(rve%inf(1,np_e)/dx-my_pex*64 +0.5)
    yval = int(rve%inf(2,np_e)/dy-my_pey*64 +0.5)
    zval = int(rve%inf(3,np_e)/dz-my_pez*1 +0.5)
    xm=rve%inf(1,np_e)/dx-my_pex*64 +0.5-xval; xp=1.-xm
    ym=rve%inf(2,np_e)/dy-my_pey*64 +0.5-yval; yp=1.-ym
    zm=rve%inf(3,np_e)/dz-my_pez*1 +0.5-zval; zp=1.-zm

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

    call maxwellian(real(1./12,8), real(0.04,8), &
                    rve%inf(4,np_e), rve%inf(5,np_e), rve%inf(6,np_e))
    call veloadd(rve%inf(4,np_e),rve%inf(5,np_e),rve%inf(6,np_e), -1./12/(5./12 +1./12)*&
      inter_jx/0.2, -1./12/(5./12 +1./12)*inter_jy/0.2, -1./12/(5./12 +1./12)*&
      (inter_jz + 2*(1./12 +5./12)*n(real(rve%inf(2,np_e),8))/0.5)/0.2 )
  enddo


! load ions in current sheet
  do i=1,64*64*1*500*nsup/0.2
    np_i=np_i+1
    if (np_i .gt. 10000000) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
! accept or reject particle according to local density
    call location(rvi%inf(1,np_i),rvi%inf(2,np_i),rvi%inf(3,np_i))
    if (rand_num()*nsup .ge. n(real(rvi%inf(2,np_i),8))) then!!
      np_i=np_i-1
    else
      call maxwellian(real(5./12,8), real(1.,8), &
                      rvi%inf(4,np_i), rvi%inf(5,np_i), rvi%inf(6,np_i))
      call veloadd(rvi%inf(4,np_i),rvi%inf(5,np_i),rvi%inf(6,np_i), &
                   real(0.,8), real(0.,8), real(-2*5./12/0.5,8))
    endif
  enddo
! load electrons in current sheet
  do i=1,64*64*1*500*nsup/0.2
    np_e=np_e+1
    if (np_e .gt. 10000000) then
      write(6,*) '***** init: particle buffer overflow *****'
      call exitallpes()
    endif
! accept or reject particle according to local density
    call location(rve%inf(1,np_e),rve%inf(2,np_e),rve%inf(3,np_e))
    if (rand_num()*nsup .ge. n(real(rve%inf(2,np_e),8))) then
      np_e=np_e-1
    else
      call maxwellian(real(1./12,8), real(0.04,8), &
                      rve%inf(4,np_e), rve%inf(5,np_e), rve%inf(6,np_e))
      call veloadd(rve%inf(4,np_e),rve%inf(5,np_e),rve%inf(6,np_e), &
                   real(0.,8), real(0.,8), real(2*1./12/0.5,8))
    endif
  enddo
  n_avg=500/0.2





  call assigntag(rvi,np_i,1)
  call assigntag(rve,np_e,-1)

  call redistribute(rvi,np_i)
  call redistribute(rve,np_e)

  call output(0,.true.)

End Subroutine initialize
