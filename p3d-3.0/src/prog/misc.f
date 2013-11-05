!******************************************************************************
! 3D particle code: miscellaneous routines
! Andreas Zeiler, 1999-2001
!
! LATEST CHANGE: May 11, 2001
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
!------------------------------------------------------------------------------
! total energy
!------------------------------------------------------------------------------


Subroutine energy()
! calculate and print total energy denstity

  Use pe_env
  Use partfield
  Use timer
! Use ieee
  Implicit none

  Integer :: i,x,y,z
  Real(kind=8) :: eem, ekin, eges, gamma, fact
  Real(kind=8), Parameter :: dx=25.6/(64*8), dy=12.8/(64*4), dz=1./(1*1)




  Real(kind=8) :: rhosum,intersum,totrho,residsum

  call start_timer()


! full particle version
! electromagnetic field energy
  eem=0.
  eem = (sum(b1x(1:64,1:64,1:1)**2)+sum(b1y(1:64,1:64,1:1)**2)+&
 sum(b1z(1:64,1:64,1:1)**2))/2+(sum(e1x(1:64,1:64,1:1)**2)+&
 sum(e1y(1:64,1:64,1:1)**2)+sum(e1z(1:64,1:64,1:1)**2))/(2*400.)
! kinetic energy
! MS: Note that this is total kinetic energy, i.e., it includes
! drifting motions _and_ thermal motions. Only drifting motions appear
! in the (usual) movies.
  ekin=0.

  do i=1,np_i
! MS: gamma and fact are prone to round-off error (especially for
! ions). But they are still better than KE = (gamma-1)mc^2.
    gamma=1/sqrt(1-(rvi%inf(4,i)**2+rvi%inf(5,i)**2+rvi%inf(6,i)**2)/400.)
    fact=gamma**2/(gamma+1)
    ekin=ekin+(rvi%inf(4,i)**2+rvi%inf(5,i)**2+rvi%inf(6,i)**2)*fact/n_avg
  enddo
  do i=1,np_e
    gamma=1/sqrt(1-(rve%inf(4,i)**2+rve%inf(5,i)**2+rve%inf(6,i)**2)/400.)
    fact=gamma**2/(gamma+1)
    ekin=ekin+(rve%inf(4,i)**2+rve%inf(5,i)**2+rve%inf(6,i)**2)*fact/n_avg*0.04
  enddo



! total energy density
  eem=totalsum(eem)*(dx*dy*dz)/(25.6*12.8*1.)
  ekin=totalsum(ekin)*(dx*dy*dz)/(25.6*12.8*1.)
  eges=eem+ekin
! Comment out mostly useless diagnostic for now
!call calc_rho(rvi%inf,np_i,real(+1.,8),.true.)
!call calc_rho(rve%inf,np_e,real(-1.,8),.false.)
!intersum = 0.
!rhosum = 0.
! do z=1,1; do y=1,64; do x=1,64
!! intersum=intersum+abs(400.*rho(x,y,z)-(dx(e1x)+dy(e1y)+dz(e1z)))
! rhosum = rhosum + abs(400.*rho(x,y,z))
! enddo; enddo; enddo
!if (rhosum == 0.) rhosum = 1.
!totrho = totalsum(rhosum)
!residsum = totalsum(intersum)/totrho

  if (myproc == 0) then



! write(6,"(A,E16.8,E16.8,A,G13.5,A)") 'RESID', residsum,totrho,'  (t=',t,')'
    write(6,"(A,E16.8,E16.8,E16.8,A,G13.5,A)") 'ENERGY', eges,eem,ekin,'  (t=',t,')'

    call flush(6)
  endif
  call stop_timer(t_energy,n_energy)
End Subroutine energy

!------------------------------------------------------------------------------
! load balance statistics
!------------------------------------------------------------------------------


Subroutine load_balance()
  Use pe_env
  Use partfield
  Implicit None
  Real(kind=8) :: tempavg_i,tempavg_e,avgnp_i,avgnp_e
  Integer :: minnp_i,maxnp_i,minnp_e,maxnp_e,pe
  Integer :: mpi_err

! MS: With many particles computing the average with MPI_SUM and then
! dividing by n_pes can cause the total to wrap around. Fix that by
! dividing by the number of processors first and then adding the
! total.
  tempavg_i = real(np_i,8)/n_pes
  tempavg_e = real(np_e,8)/n_pes
  call MPI_Allreduce(np_i,minnp_i,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(np_i,maxnp_i,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(tempavg_i,avgnp_i,1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(np_e,minnp_e,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(np_e,maxnp_e,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(tempavg_e,avgnp_e,1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)

  if (myproc == 0) then
    write(6,*) '--- load balance statistics ---'
    write(6,*) 'ions per PE (avg/min/max):',int(avgnp_i),'/',minnp_i,'/',maxnp_i
    write(6,*) (maxnp_i*100.)/10000000,'% of ion buffer used'
    write(6,*) 'electrons per PE (avg/min/max):',int(avgnp_e),'/',minnp_e,'/',maxnp_e
    write(6,*) (maxnp_e*100.)/10000000,'% of electron buffer used'
    call flush(6)
  endif
End Subroutine load_balance
!------------------------------------------------------------------------------
! subtract average
!------------------------------------------------------------------------------

Subroutine subtract_average(data)

  Use pe_env
  Implicit None
  Real(kind=8), Dimension(0:64 +1,0:64 +1,0:1 +1) :: data
  Real(kind=8) avg
  Integer :: x,y,z

  avg=0.
  do z=1,1; do y=1,64; do x=1,64
    avg=avg+data(x,y,z)
  enddo; enddo; enddo
  avg=totalsum(avg)/(64*64*1*8*4*1)
  do z=1,1; do y=1,64; do x=1,64
    data(x,y,z)=data(x,y,z)-avg
  enddo; enddo; enddo
End Subroutine subtract_average


Subroutine subtract_average_general(data,sizexy)

  Use pe_env
  Implicit None
  Integer :: x,y,z,sizexy
  Real(kind=8), Dimension(0:64/2**sizexy+1,0:64/2**sizexy+1,0:1 +1) :: data
  Real(kind=8) avg

  avg=0.
  do z=1,1; do y=1,64/2**sizexy; do x=1,64/2**sizexy
    avg=avg+data(x,y,z)
  enddo; enddo; enddo
  avg=totalsum(avg)/((64/2**sizexy)*(64/2**sizexy)*1*8*4*1)
  do z=1,1; do y=1,64/2**sizexy; do x=1,64/2**sizexy
    data(x,y,z)=data(x,y,z)-avg
  enddo; enddo; enddo
End Subroutine subtract_average_general

!------------------------------------------------------------------------------
! really miscellaneous
!------------------------------------------------------------------------------

!Function is_it_nan(input)
! Implicit None
! Logical :: is_it_nan
! Real(kind=8) :: input
!
! is_it_nan = ieee_is_nan(data)
!End Function is_it_nan
