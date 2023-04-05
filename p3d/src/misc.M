!******************************************************************************
!                   3D particle code: miscellaneous routines
!                         Andreas Zeiler, 1999-2001
!
!                        LATEST CHANGE: May 11, 2001
!
!******************************************************************************

#include "param"

#ifndef hybrid
#ifndef twofluid
#define fullparticle
#endif
#endif
#ifndef useweights
#define weight 1
#endif

define(DX,`(&
  ($1(x+1,y,z)-$1(x-1,y,z))/(2*dx)&
  )')
define(DY,`(&
  ($1(x,y+1,z)-$1(x,y-1,z))/(2*dy)&
  )')
define(DZ,`(&
  ($1(x,y,z+1)-$1(x,y,z-1))/(2*dz)&
  )')

!------------------------------------------------------------------------------
!                                total energy
!------------------------------------------------------------------------------


Subroutine energy()
! calculate and print total energy denstity

  Use pe_env
  Use partfield
  Use timer
!  Use ieee
  Implicit none

  Integer :: i,x,y,z
  Real(kind=drk) :: eem, ekini, ekine, eges, gamma, fact
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey), dz=lz/(nz*pez)
#ifdef twofluid
  Real(kind=drk), Save, Dimension(0:nx+1,0:ny+1,0:nz+1) :: jtx,jty,jtz
#endif
#ifndef twofluid
  Integer :: ionmass
#endif
#ifdef useweights
  Real(kind=drk) :: weight
#endif

  Real(kind=drk) :: rhosum,intersum,totrho,residsum

  call start_timer()

#ifdef fullparticle
! full particle version
!   electromagnetic field energy
  eem=0.
  eem = (sum(b1x(1:nx,1:ny,1:nz)**2)+sum(b1y(1:nx,1:ny,1:nz)**2)+&
	sum(b1z(1:nx,1:ny,1:nz)**2))/2+(sum(e1x(1:nx,1:ny,1:nz)**2)+&
	sum(e1y(1:nx,1:ny,1:nz)**2)+sum(e1z(1:nx,1:ny,1:nz)**2))/(2*c_2)
! kinetic energy
! MS: Note that this is total kinetic energy, i.e., it includes
! drifting motions _and_ thermal motions.  Only drifting motions appear
! in the jx/y/z movies, while thermal motion is recorded in the pressure.
  ekini=0.; ekine = 0.
  ionmass = 1

  do i=1,np_i
  #ifdef useweights
    weight = 1 - ibits(rvi%tag(i),48,8)/250.d0
  #endif

  #ifdef mult_species
    ionmass = ibits(rvi%tag(i),56,4)
  #endif

  #ifdef relativistic
! MS: gamma and fact are prone to round-off error (especially for
! ions).  But they are still better than KE = (gamma-1)mc^2.
    gamma=1/sqrt(1-(rvi%inf(4,i)**2+rvi%inf(5,i)**2+rvi%inf(6,i)**2)/c_2)
    fact=gamma**2/(gamma+1)
    ekini=ekini+ionmass*weight*(rvi%inf(4,i)**2+rvi%inf(5,i)**2+rvi%inf(6,i)**2)*fact/n_avg
  #else
    ekini=ekini+ionmass*weight*sum(rvi%inf(4:6,i)**2)/(2*n_avg)
  #endif
  enddo

  do i=1,np_e
  #ifdef useweights
    weight = 1 - ibits(rve%tag(i),48,8)/250.d0
  #endif

  #ifdef relativistic
    gamma=1/sqrt(1-(rve%inf(4,i)**2+rve%inf(5,i)**2+rve%inf(6,i)**2)/c_2)
    fact=gamma**2/(gamma+1)
    ekine=ekine+m_e*weight*(rve%inf(4,i)**2+rve%inf(5,i)**2+rve%inf(6,i)**2)*fact/n_avg
  #else
    ekine = ekine+m_e*weight*sum(rve%inf(4:6,i)**2)/(2*n_avg)
  #endif
  enddo

! total energy density
  eem=totalsum(eem)*(dx*dy*dz)/(lx*ly*lz) 
  ekini=totalsum(ekini)*(dx*dy*dz)/(lx*ly*lz) 
  ekine=totalsum(ekine)*(dx*dy*dz)/(lx*ly*lz) 
  eges=eem+ekini+ekine
#endif

#ifdef hybrid
! hybrid version
!   magnetic field energy, electron kinetic energy, electron thermal energy
!   1/2 B**2/2 + 1/2 d_e**2 j**2 + p_e/(gamma-1)
!   use esx, esy, esz as temporary arrays to store jx, jy, jz
  eem=0.
  call bound_b(b1x,b1y,b1z)
  do z=1,nz; do y=1,ny; do x=1,nx
    esx(x,y,z)=DY(b1z)-DZ(b1y)
    esy(x,y,z)=DZ(b1x)-DX(b1z)
    esz(x,y,z)=DX(b1y)-DY(b1x)
    eem=eem+0.5*(b1x(x,y,z)**2+b1y(x,y,z)**2+b1z(x,y,z)**2)+ &
            0.5*d_e2*(esx(x,y,z)**2+esy(x,y,z)**2+esz(x,y,z)**2)+ &
            pe1(x,y,z)/(gam-1.)
  enddo; enddo; enddo
!   ion kinetic energy
  ekini=0.
  ionmass = 1
  do i=1,np_i
  #ifdef mult_species
    ionmass = ibits(rvi%tag(i),56,4)
  #endif
    ekini=ekini+ionmass*(rvi%inf(4,i)**2+rvi%inf(5,i)**2+rvi%inf(6,i)**2)/(2*n_avg)
  enddo
!   total energy density
  eem=totalsum(eem)*(dx*dy*dz)/(lx*ly*lz) 
  ekini=totalsum(ekini)*(dx*dy*dz)/(lx*ly*lz) 
  eges=eem+ekini
#endif

#ifdef twofluid
! two-fluid version
!   magnetic field energy, electron kinetic energy, electron thermal energy
!   ion kinetic energy, ion thermal energy
!   1/2 B**2/2 + 1/2 d_e**2 j**2 + p_e/(gam_e-1) + 1/2 ji**2/n +p_i/(gam_i-1)
  eges=0.
  call bound_b(b1x,b1y,b1z)
  do z=1,nz; do y=1,ny; do x=1,nx
    jtx(x,y,z)=DY(b1z)-DZ(b1y)
    jty(x,y,z)=DZ(b1x)-DX(b1z)
    jtz(x,y,z)=DX(b1y)-DY(b1x)
    eges=eges+0.5*(b1x(x,y,z)**2+b1y(x,y,z)**2+b1z(x,y,z)**2)+ &
              0.5*d_e2*(jtx(x,y,z)**2+jty(x,y,z)**2+jtz(x,y,z)**2)+ &
              pe1(x,y,z)/(gam_e-1.)+ pi1(x,y,z)/(gam_i-1.)+ &
              0.5*(j1x(x,y,z)**2+j1y(x,y,z)**2+j1z(x,y,z)**2)/n1(x,y,z)
  enddo; enddo; enddo
  eges=totalsum(eges)*(dx*dy*dz)/(lx*ly*lz) 
#endif

! Comment out mostly useless diagnostic for now
!call calc_rho(rvi%inf,np_i,real(+1.,drk),.true.)
!call calc_rho(rve%inf,np_e,real(-1.,drk),.false.)
!intersum = 0.
!rhosum = 0.
!  do z=1,nz; do y=1,ny; do x=1,nx
!!    intersum=intersum+abs(c_2*rho(x,y,z)-(dx(e1x)+dy(e1y)+dz(e1z)))
!    rhosum = rhosum + abs(c_2*rho(x,y,z))
!  enddo; enddo; enddo
!if (rhosum == 0.) rhosum = 1.
!totrho = totalsum(rhosum)
!residsum = totalsum(intersum)/totrho

  if (myproc == 0) then
#ifdef twofluid
    write(6,"(A,E15.8,A,G12.5,A)") 'ENERGY', eges,'  (t=',t,')'
#endif
#ifdef hybrid
    write(6,"(A,3E15.8,A,G12.5,A)") 'ENERGY', eges,eem,ekini,'  (t=',t,')'
#endif
#ifdef fullparticle
!    write(6,"(A,2E15.8,A,G12.5,A)") 'RESID', residsum,totrho,'  (t=',t,')'
    write(6,"(A,4E15.8,A,G12.5,A)") 'ENERGY', eges,eem,ekini,ekine,'  (t=',t,')'
#endif
    call flush(6)
  endif
  call stop_timer(t_energy,n_energy)
End Subroutine energy

!------------------------------------------------------------------------------
!                      load balance statistics
!------------------------------------------------------------------------------

#ifdef fullparticle
Subroutine load_balance()
  Use pe_env
  Use partfield
  Implicit None
  Real(kind=drk) :: tempavg_i,tempavg_e,avgnp_i,avgnp_e
  Integer :: minnp_i,maxnp_i,minnp_e,maxnp_e,pe
  Integer :: mpi_err

! MS: With many particles computing the average with MPI_SUM and then
! dividing by n_pes can cause the total to wrap around.  Fix that by
! dividing by the number of processors first and then adding the
! total.
  tempavg_i = real(np_i,drk)/n_pes
  tempavg_e = real(np_e,drk)/n_pes
  call MPI_Allreduce(np_i,minnp_i,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(np_i,maxnp_i,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(tempavg_i,avgnp_i,1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(np_e,minnp_e,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(np_e,maxnp_e,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(tempavg_e,avgnp_e,1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)

  if (myproc == 0) then
    write(6,*) '--- load balance statistics ---'
    write(6,*) 'ions per PE (avg/min/max):',int(avgnp_i),'/',minnp_i,'/',maxnp_i
    write(6,*) (maxnp_i*100.)/maxparticles,'% of ion buffer used'
    write(6,*) 'electrons per PE (avg/min/max):',int(avgnp_e),'/',minnp_e,'/',maxnp_e
    write(6,*) (maxnp_e*100.)/maxparticles,'% of electron buffer used'
    call flush(6)
  endif
End Subroutine load_balance
#endif

#ifdef hybrid
Subroutine load_balance()
  Use pe_env
  Use partfield
  Implicit None
  Real(kind=drk) :: tempavg_i,avgnp_i
  Integer :: minnp_i,maxnp_i,pe
  Integer :: mpi_err

! See fullparticle version for comments
  tempavg_i = real(np_i,drk)/n_pes
  call MPI_Allreduce(np_i,minnp_i,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(np_i,maxnp_i,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(tempavg_i,avgnp_i,1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)

  if (myproc == 0) then
    write(6,*) '--- load balance statistics ---'
    write(6,*) 'ions per PE (avg/min/max):',int(avgnp_i),'/',minnp_i,'/',maxnp_i
    write(6,*) (maxnp_i*100.)/maxparticles,'% of ion buffer used'
    call flush(6)
  endif
End Subroutine load_balance
#endif

!------------------------------------------------------------------------------
!                             subtract average
!------------------------------------------------------------------------------

Subroutine subtract_average(data)

  Use pe_env
  Implicit None
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: data
  Real(kind=drk) avg
  Integer :: x,y,z

  avg=0.
  do z=1,nz; do y=1,ny; do x=1,nx
    avg=avg+data(x,y,z)
  enddo; enddo; enddo
  avg=totalsum(avg)/(nx*ny*nz*pex*pey*pez)
  do z=1,nz; do y=1,ny; do x=1,nx
    data(x,y,z)=data(x,y,z)-avg
  enddo; enddo; enddo
End Subroutine subtract_average


Subroutine subtract_average_general(data,sizexy)

  Use pe_env
  Implicit None
  Integer :: x,y,z,sizexy
  Real(kind=drk), Dimension(0:nx/2**sizexy+1,0:ny/2**sizexy+1,0:nz+1) :: data
  Real(kind=drk) avg

  avg=0.
  do z=1,nz; do y=1,ny/2**sizexy; do x=1,nx/2**sizexy
    avg=avg+data(x,y,z)
  enddo; enddo; enddo
  avg=totalsum(avg)/((nx/2**sizexy)*(ny/2**sizexy)*nz*pex*pey*pez)
  do z=1,nz; do y=1,ny/2**sizexy; do x=1,nx/2**sizexy
    data(x,y,z)=data(x,y,z)-avg
  enddo; enddo; enddo
End Subroutine subtract_average_general
 
!------------------------------------------------------------------------------
!                             really miscellaneous
!------------------------------------------------------------------------------
!
!Function is_it_nan(input)
!  Implicit None
!  Logical :: is_it_nan
!  Real(kind=drk) :: input
!
! MS: This has not been tested and relies on a possible trick that
!  only NaNs are not equal to themselves.  This may not work for all
!  compilers.
!
!  is_it_nan = .false.
!  if (input .ne. input) is_it_nan = .true.
!End Function is_it_nan




