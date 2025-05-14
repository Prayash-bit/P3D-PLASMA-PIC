!******************************************************************************
!                   3D particle code: module definition
!                           Andreas Zeiler, 1999
!
!                        LATEST CHANGE: May 9, 2001
!
!******************************************************************************

#include "param"

#ifndef hybrid
#ifndef twofluid
#define fullparticle
#endif
#endif
#ifndef extra_ran_seed
#define extra_ran_seed 0
#endif

! assign unique number to each set of boundary conditions
! MS: For now only klein is used below.
#define periodic 0
#define gem_reconnection 1
#define gem_3d 2
#define klein 3


!------------------------------------------------------------------------------
!           standard PE related information, global sum/min/max
!------------------------------------------------------------------------------

Module pe_env
  Use mpi_f08
  Implicit None

  Integer, Save :: myproc, nprocs
  Type(mpi_datatype), Save :: mpi_drk, mpi_prk

  Integer,Save	:: my_pex, my_pey, my_pez
  Integer, Dimension (-1:+1,-1:+1,-1:+1), Save :: nb_pe
  Integer, Parameter :: n_pes=pex*pey*pez

  Integer, Dimension(26), Save :: alt_nb, rev_nb
  Integer, Allocatable, Save :: uniq_border_pes(:), uniq_border_rev(:)

  Logical, Save :: exchange_z_boundary

  Integer, Dimension (-2:+2,-2:+2,-2:+2), Save :: nb2_pe

! my_pex, my_pey, my_pez: index of my_pe in x,y,z direction
! nb_pe(x,y,z): PE number of next neighbour (periodic boundaries)

Contains
  Subroutine init_pe_env
    Use ran_state
    Implicit None

    Integer :: s_pex, s_pey, s_pez, x, y, z
    Integer :: mpi_err
    Integer :: seedarray, k
    Logical, Dimension(26) :: mask

    s_pex(x) = Mod(x+pex,pex)
    s_pey(y) = Mod(y+pey,pey)
    s_pez(z) = Mod(z+pez,pez)

!   Set up MPI

    Call MPI_Init(mpi_err)
    if(mpi_err /= 0) then
      print *,'Error calling MPI_Init'
      stop
    endif
    call MPI_Errhandler_set(MPI_COMM_WORLD,MPI_ERRORS_ARE_FATAL,mpi_err)
    call MPI_Comm_size(MPI_COMM_WORLD,nprocs,mpi_err)
    call MPI_Comm_rank(MPI_COMM_WORLD,myproc,mpi_err)

    if (drk==4) then
      mpi_drk = MPI_REAL
    else if(drk==8) then
      mpi_drk = MPI_DOUBLE_PRECISION
    else
      if(myproc==0) write(6,*) 'Default real kind = ',drk,' should be 4 or 8'
      stop
    endif

    if (prk==4) then
      mpi_prk = MPI_REAL
    else if(prk==8) then
      mpi_prk = MPI_DOUBLE_PRECISION
    else
      if(myproc==0) write(6,*) 'Particle real kind = ',prk,' should be 4 or 8'
      stop
    endif

    my_pex = Mod(myproc,pex)
    my_pey = Mod(myproc,pex*pey)/pex
    my_pez = myproc/(pex*pey)
    do x=-1,1; do y=-1,1; do z=-1,1
       nb_pe(x,y,z) = &
         s_pex(my_pex+x)+pex*s_pey(my_pey+y)+(pex*pey)*s_pez(my_pez+z)
    enddo; enddo; enddo

!MS: Shifted Klein processor map.  At the top and bottom boundaries a
!processor maps to a counterpart shifted by pex/2 processors in the
!horizontal direction.
#if (boundary_condition == klein)
    if (my_pey == 0) then
      do x=-1,1; do z=-1,1
        nb_pe(x,-1,z) = &
          s_pex((pex/2-1)-(my_pex+x))+pex*s_pey(my_pey-1)+ &
             (pex*pey)*s_pez(my_pez+z)
      enddo; enddo
    endif

    if (my_pey == pey-1) then
      do x=-1,1; do z=-1,1
        nb_pe(x,1,z) = &
          s_pex((pex/2-1)-(my_pex+x))+pex*s_pey(my_pey+1)+ &
            (pex*pey)*s_pez(my_pez+z)
      enddo; enddo
    endif
#endif

!   Nearest neighbors in 1-D, not including the processor itself
    alt_nb = (/ reshape(nb_pe(:,:,-1),(/9/)), &
                reshape(nb_pe(:,-1,0),(/3/)),nb_pe(-1,0,0),nb_pe(1,0,0),&
	        reshape(nb_pe(:,1,0),(/3/)), &
                reshape(nb_pe(:,:,1),(/9/)) /)

! Reverse of alt_nb.
    rev_nb = alt_nb(ubound(alt_nb,1):lbound(alt_nb,1):-1)

! mask gives the unique elements of alt_nb and will used to find the
! unique neighboring elements of a processor.  The same mask applies
! to both alt_nb and rev_nb.
    mask = .true.
    do k = 26,2,-1
      mask(k) = .NOT.(ANY( (alt_nb(:k-1)==alt_nb(k)) .OR. &
      	       	 	      alt_nb(k)==myproc ))
    enddo

! uniq_border_pes are the unique bordering processors working from the
! lower left to the upper right.  uniq_border_rev moves in the
! opposite direction.  Usually these are the reverse of each other,
! but for small numbers of processors in each direction it can be more
! complicated.
    allocate(uniq_border_pes(size(alt_nb(PACK([(k,k=1,26)],mask)))))
    uniq_border_pes = alt_nb(PACK([(k,k=1,26)],mask))

    allocate(uniq_border_rev(size(rev_nb(PACK([(k,k=1,26)],mask)))))
    uniq_border_rev = rev_nb(PACK([(k,k=1,26)],mask))

! NEW
    do x=-2,2; do y=-2,2; do z=-2,2
      nb2_pe(x,y,z) = &
             s_pex(my_pex+x)+pex*s_pey(my_pey+y)+(pex*pey)*s_pez(my_pez+z)
    enddo; enddo; enddo

    exchange_z_boundary = .true.

!   Set the random seed so that every PE will get a different random number 
!       sequence
!   RJ: I dont know if just setting the seed value to myproc will do that also,
!       the following formula is completely arbitrary
! MS: Rather than use intrinsic random_number(), use NR ran1/ran2 
! routine, which only needs a single integer to seed it.  Keep the
! arbitrary formula for historical reasons, though just using myproc+1
! might be easier. (myproc will not work because a seed of 0 breaks the
! routine.)
! MS: Added extra_ran_seed to param file to allow user to change, if
!  desired.
! MS: The myproc*myproc term adds little, at least for myproc < 12345.
    seedarray = myproc*12345 + myproc*myproc + 54321 + extra_ran_seed
    call ran_seed(sequence=seedarray)
    return
  End Subroutine init_pe_env

  Function totalsum(sum)
    Implicit None
    Real(kind=drk) :: sum, totalsum
    Integer :: mpi_err
    call MPI_Allreduce(sum,totalsum,1,mpi_drk,MPI_SUM,&
         MPI_COMM_WORLD,mpi_err)
  End Function totalsum

  Function reducesum_logical(sum)
    ! MS: Reduction on processor 0.  This routine is obsolete, but kept for
    ! historical purposes.
    Implicit None
    Logical :: sum, reducesum_logical
    Integer :: mpi_err
    call MPI_Reduce(sum,reducesum_logical,1,mpi_logical,&
	MPI_LOR,0,MPI_COMM_WORLD,mpi_err)
  End Function reducesum_logical

  Function totalmax(data)
    Implicit None
    Real(kind=drk) :: data, totalmax
    Integer :: mpi_err
    call MPI_Allreduce(data,totalmax,1,mpi_drk,MPI_MAX,&
         MPI_COMM_WORLD,mpi_err)
  End Function totalmax

  Function totalmin(data)
    Implicit None
    Real(kind=drk) :: data, totalmin
    Integer :: mpi_err
    call MPI_Allreduce(data,totalmin,1,mpi_drk,MPI_MIN,&
         MPI_COMM_WORLD,mpi_err)
  End Function totalmin

  Subroutine exitallpes()
    Implicit None
    Integer mpi_err
    Call MPI_Abort(MPI_COMM_WORLD,1,mpi_err)
  End Subroutine exitallpes

End Module pe_env

!------------------------------------------------------------------------------
!                     global data: fields and particles
!------------------------------------------------------------------------------

Module partfield
  Implicit None

#ifdef fullparticle
! run as full particle code
  Real(kind=drk), Save, Dimension(0:nx+1,0:ny+1,0:nz+1) :: &
    e1x,e1y,e1z,b1x,b1y,b1z,e2x,e2y,e2z,b2x,b2y,b2z,esx,esy,esz,rho
  Real(kind=drk), Save, Dimension(0:nx+1,0:ny+1,0:nz+1,3) :: curden
  Real(kind=drk), Save, Dimension(0:nx+1,0:ny+1,0:nz+1,6) :: pressure
#ifdef heatfluxmovies
  Real(kind=drk), Save, Dimension(0:nx+1,0:ny+1,0:nz+1,3) :: heatflux
#endif
!     electric and magnetic field ([eb]..), smoothed electric field (es.)
!     at two different times (.[12].), three components (..[xyz]), 
!     j., rho current and charge density
!     MS: p[??] components of the pressure tensor
!     MS: heatflux: components of heat flux vector

! Define the derived datatype for the rve and rvi arrays. 6 columns
! (the position/velocity values) are real, and the 7th (tag) is an
! integer. It has to be kind=8 because we often have more than 2^32
! particles.
  Type rvtype
    Real(kind=prk), Dimension(6,maxparticles) :: inf
    Integer(kind=8), Dimension(maxparticles) :: tag
  End Type rvtype
  Type(rvtype) :: rve, rvi

! Arrays for tracking particles of interest (specified in the param file).
! The second index is a hard-coded limit on the number of tracked
! particles.
  Real(kind=prk), Dimension(6,1000) :: part_data,p_data

! Number of particles on PE
  Integer, Save :: np_e, np_i

! Comment out when using Seaborg data
  Real(kind=drk), Save :: t, n_avg
! uncomment when using Seaborg data
!  Double Precision, Save :: t, n_avg
! global time, number of particles per grid point (one species) according to
! normalization (n_avg=n0*dx*dy*dz)

#endif

#ifdef hybrid
! run as hybrid code (particle ions, fluid electrons)
  Real(kind=drk), Save, Dimension(0:nx+1,0:ny+1,0:nz+1) :: &
    b1x,b1y,b1z,b2x,b2y,b2z,e1x,e1y,e1z,esx,esy,esz,pe1,pe2,jx,jy,jz,rho
!     magnetic field (b..), and electron pressure (pe.)
!     at two different times, three components (..[xyz]), 
!     e1x,e1y,e1z is used as array for Ep and Epp (temporary)
!     esx,esy,esz is used for the smoothed electric field and as
!     temporary array for Bprime
!     jx,jy,jz is the ion current, and rho the ion density
!     (variable names had to be kept for compatibility with particle code)
  Real(kind=prk), Save, Dimension(6,maxparticles) :: rvi
!     ion particle coordinates (data fields 1-3)
!      and velocities (data fields 4-6)
  Integer, Save :: np_i
!     number of particles on PE
  Real(kind=drk), Save :: t, n_avg
! global time, number of particles per grid point (one species) according to
! normalization (n_avg=n0*dx*dy*dz)
#endif

#ifdef twofluid
! run as two-fluid code
  Real(kind=drk), Save, Dimension(0:nx+1,0:ny+1,0:nz+1) :: &
    b1x,b1y,b1z,b2x,b2y,b2z,pe1,pe2,pi1,pi2,n1,n2,j1x,j1y,j1z,j2x,j2y,j2z
!     magnetic field (b..), pressure (p..), density (n.), and ion current (j..)
!     at two different times, three components (..[xyz]), 
!     e1x,e1y,e1z is used as array for Ep and Epp (temporary)
  Real(kind=drk), Save :: t,n_avg
! global time, dummy
#endif

End Module partfield

!------------------------------------------------------------------------------
!                     run time statistics of subroutines
!------------------------------------------------------------------------------

Module timer

  Use pe_env

  Implicit none

  Real(kind=8) :: time_start, time_stop
  Real(kind=drk) :: t_stepfield, t_stepx, t_calc_rho, t_smooth_rho, &
                    t_divergence, t_stepv, t_calc_j, t_smooth_j, t_energy, &
                    t_movie, t_partsort, t_stephybrid, t_calc_e, &
		    t_step2fluid,t_redis,t_calc_p,t_printpart
  Integer :: n_stepfield, n_stepx, n_calc_rho, n_smooth_rho, n_divergence, &
             n_stepv, n_calc_j, n_smooth_j, n_energy, n_movie, n_partsort, &
             n_stephybrid, n_calc_e, n_step2fluid,n_redis,n_calc_p,&
             n_printpart

Contains
  Subroutine init_timer()
    Implicit None
    t_stepfield=0.; n_stepfield=0
    t_stepx=0.; n_stepx=0
    t_calc_rho=0.; n_calc_rho=0
    t_smooth_rho=0.; n_smooth_rho=0
    t_divergence=0.; n_divergence=0
    t_stepv=0.; n_stepv=0
    t_calc_j=0.; n_calc_j=0
    t_smooth_j=0.; n_smooth_j=0
    t_energy=0.; n_energy=0
    t_movie=0.; n_movie=0
    t_partsort=0.; n_partsort=0
    t_stephybrid=0.; n_stephybrid=0
    t_calc_e=0.; n_calc_e=0
    t_step2fluid=0.; n_step2fluid=0
    t_redis = 0.; n_redis = 0
    t_calc_p =0.; n_calc_p = 0
    t_printpart =0.; n_printpart = 0
  End Subroutine init_timer

  Subroutine start_timer()
    Implicit None
    time_start = MPI_Wtime()
  End Subroutine start_timer

  Subroutine stop_timer(t,n)
    Implicit None
    Real(kind=drk) :: t
    Integer :: n
    time_stop = MPI_Wtime()
    t=t+(time_stop-time_start)
    n=n+1
  End Subroutine stop_timer

  Subroutine read_timer()
    Implicit None
    Real(kind=drk) :: total_time, maxtotal_time, mintotal_time
    Real(kind=drk) :: maxstepfield, maxstepx, maxcalc_rho, maxsmooth_rho, &
                    maxdivergence, maxstepv, maxcalc_j, maxsmooth_j, &
		    maxenergy, maxmovie, maxpartsort, maxstephybrid, &
		    maxcalc_e, maxstep2fluid,maxredis,maxcalc_p,&
                    maxprintpart
    Real(kind=drk) :: minstepfield, minstepx, mincalc_rho, minsmooth_rho, &
                    mindivergence, minstepv, mincalc_j, minsmooth_j, &
		    minenergy, minmovie, minpartsort, minstephybrid, &
		    mincalc_e, minstep2fluid,minredis,mincalc_p,&
                    minprintpart
!    Integer :: total_n

    ! MS: Each processor has their own clock.  Rather than rely on the
    ! timing from just one (which can be severly biased by its location
    ! in the domain), accumulate data from all.

    total_time = t_stepfield+t_stepx+t_calc_rho+t_smooth_rho+ &
                   t_divergence+t_stepv+t_calc_j+t_smooth_j+t_energy+&
                   t_movie+t_partsort+t_stephybrid+t_calc_e+t_step2fluid+&
		   t_redis+t_calc_p+t_printpart

    maxtotal_time = totalmax(total_time)
    mintotal_time = totalmin(total_time)
    total_time = totalsum(total_time)/nprocs

! MS: I believe it is true that each n_* is the same for all processors.
!    total_n = n_stepfield+n_stepx+n_calc_rho+n_smooth_rho+ &
!                   n_divergence+n_stepv+n_calc_j+n_smooth_j+n_energy+&
!                   n_movie+n_partsort+n_stephybrid+n_calc_e+n_step2fluid+&
!		   n_redis+n_calc_p

    maxstepfield = 	totalmax(t_stepfield)	
    maxstepx = 		totalmax(t_stepx)	
    maxcalc_rho = 	totalmax(t_calc_rho)	
    maxsmooth_rho = 	totalmax(t_smooth_rho)	
    maxdivergence = 	totalmax(t_divergence)	
    maxstepv = 		totalmax(t_stepv)	
    maxcalc_j = 	totalmax(t_calc_j)	
    maxsmooth_j = 	totalmax(t_smooth_j)	
    maxenergy = 	totalmax(t_energy)	
    maxmovie = 		totalmax(t_movie)	
    maxpartsort = 	totalmax(t_partsort)	
    maxstephybrid = 	totalmax(t_stephybrid)	
    maxcalc_e = 	totalmax(t_calc_e)	
    maxstep2fluid = 	totalmax(t_step2fluid)	
    maxredis = 		totalmax(t_redis)	
    maxcalc_p = 	totalmax(t_calc_p)
    maxprintpart = 	totalmax(t_printpart)	

    minstepfield = 	totalmin(t_stepfield)	
    minstepx = 		totalmin(t_stepx)	
    mincalc_rho = 	totalmin(t_calc_rho)	
    minsmooth_rho = 	totalmin(t_smooth_rho)	
    mindivergence = 	totalmin(t_divergence)	
    minstepv = 		totalmin(t_stepv)	
    mincalc_j = 	totalmin(t_calc_j)	
    minsmooth_j = 	totalmin(t_smooth_j)	
    minenergy = 	totalmin(t_energy)	
    minmovie = 		totalmin(t_movie)	
    minpartsort = 	totalmin(t_partsort)	
    minstephybrid = 	totalmin(t_stephybrid)	
    mincalc_e = 	totalmin(t_calc_e)	
    minstep2fluid = 	totalmin(t_step2fluid)	
    minredis = 		totalmin(t_redis)	
    mincalc_p = 	totalmin(t_calc_p)
    minprintpart = 	totalmin(t_printpart)	

    ! MS: Note that t_* changes meaning here.
    t_stepfield = 	totalsum(t_stepfield)	/nprocs
    t_stepx = 		totalsum(t_stepx)	/nprocs
    t_calc_rho = 	totalsum(t_calc_rho)	/nprocs
    t_smooth_rho = 	totalsum(t_smooth_rho)	/nprocs
    t_divergence = 	totalsum(t_divergence)	/nprocs
    t_stepv = 		totalsum(t_stepv)	/nprocs
    t_calc_j = 		totalsum(t_calc_j)	/nprocs
    t_smooth_j = 	totalsum(t_smooth_j)	/nprocs
    t_energy = 		totalsum(t_energy)	/nprocs
    t_movie = 		totalsum(t_movie)	/nprocs
    t_partsort = 	totalsum(t_partsort)	/nprocs
    t_stephybrid = 	totalsum(t_stephybrid)	/nprocs
    t_calc_e = 		totalsum(t_calc_e)	/nprocs
    t_step2fluid = 	totalsum(t_step2fluid)	/nprocs
    t_redis = 		totalsum(t_redis)	/nprocs
    t_calc_p = 		totalsum(t_calc_p)	/nprocs
    t_printpart = 	totalsum(t_printpart)	/nprocs

    if (myproc==0) then
	  write(6,*) '******************* performance ********************'
      write(6,*) '**** average run time of subroutines ***'
      if (n_stepfield .ne. 0) &
        write(6,"(A,F9.5,A)") '  stepfield:  ',t_stepfield/n_stepfield,' s'
      if (n_stephybrid .ne. 0) &
        write(6,"(A,F9.5,A)") '  stephybrid: ',t_stephybrid/n_stephybrid,' s'
      if (n_step2fluid .ne. 0) &
        write(6,"(A,F9.5,A)") '  step2fluid: ',t_step2fluid/n_step2fluid,' s'
      if (n_stepx .ne. 0) &
        write(6,"(A,F9.5,A)") '  stepx:      ',t_stepx/n_stepx,' s'
      if (n_calc_rho .ne. 0) &
        write(6,"(A,F9.5,A)") '  calc_rho:   ',t_calc_rho/n_calc_rho,' s'
      if (n_smooth_rho .ne. 0) &
        write(6,"(A,F9.5,A)") '  smooth_rho: ',t_smooth_rho/n_smooth_rho,' s'
      if (n_divergence .ne. 0) &
        write(6,"(A,F9.5,A)") '  divergence: ',t_divergence/n_divergence,' s'
      if (n_stepv .ne. 0) &
        write(6,"(A,F9.5,A)") '  stepv:      ',t_stepv/n_stepv,' s'
      if (n_calc_j .ne. 0) &
        write(6,"(A,F9.5,A)") '  calc_j:     ',t_calc_j/n_calc_j,' s'
      if (n_smooth_j .ne. 0) &
        write(6,"(A,F9.5,A)") '  smooth_j:   ',t_smooth_j/n_smooth_j,' s'
      if (n_calc_p .ne. 0) &
        write(6,"(A,F9.5,A)") '  calc_p:     ',t_calc_p/n_calc_p,' s'
      if (n_calc_e .ne. 0) &
        write(6,"(A,F9.5,A)") '  calc_e:     ',t_calc_e/n_calc_e,' s'
      if (n_energy .ne. 0) &
        write(6,"(A,F9.5,A)") '  energy:     ',t_energy/n_energy,' s'
      if (n_movie .ne. 0) &
        write(6,"(A,F9.5,A)") '  movie:      ',t_movie/n_movie,' s'
      if (n_partsort .ne. 0) &
        write(6,"(A,F9.5,A)") '  partsort:   ',t_partsort/n_partsort,' s'
      if (n_redis .ne. 0) &
           write(6,"(A,F9.5,A)") '  redistrib.: ',t_redis/n_redis,' s'
      if (n_printpart .ne. 0) &
        write(6,"(A,F9.5,A)") '  print_part: ',t_printpart/n_printpart,' s'

      if (total_time .ne. 0.) then
        write(6,*) '***** time spent in subroutines (avg, max, min) ****'
        write(6,"(A,F9.1,A,F9.1,A,F9.1,A)") '  diagnosed time: ', &
             total_time,' s', maxtotal_time,' s  ', mintotal_time,' s'
        if (t_stepfield .ne. 0.) &
          write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") &
          '  stepfield:  ',t_stepfield/total_time*100.,' %', &
          maxstepfield/total_time*100.,' %',minstepfield/total_time*100.,' %'
        if (t_stepx .ne. 0.) &
          write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") &
	  '  stepx:      ',t_stepx/total_time*100.,' %',maxstepx/total_time*100.,&
          ' %',minstepx/total_time*100.,' %'
        if (t_calc_rho .ne. 0.) &
             write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") '  calc_rho:   ',&
             t_calc_rho/total_time*100.,' %',maxcalc_rho/total_time*100.,' %',&
             mincalc_rho/total_time*100.,' %'
        if (t_smooth_rho .ne. 0.) &
          write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") & 
          '  smooth_rho: ',t_smooth_rho/total_time*100.,' %',&
          maxsmooth_rho/total_time*100.,' %',minsmooth_rho/total_time*100.,' %'
        if (t_divergence .ne. 0.) &
          write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") &
          '  divergence: ',t_divergence/total_time*100.,' %',&
          maxdivergence/total_time*100.,' %',mindivergence/total_time*100.,' %'
        if (t_stepv .ne. 0.) &
             write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") '  stepv:      ',&
             t_stepv/total_time*100.,' %',maxstepv/total_time*100.,' %',minstepv/total_time*100.,' %'
        if (t_calc_j .ne. 0.) &
             write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") '  calc_j:     ',&
             t_calc_j/total_time*100.,' %',maxcalc_j/total_time*100.,' %',&
             mincalc_j/total_time*100.,' %'
        if (t_calc_p .ne. 0.) &
             write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") '  calc_p:     ',&
             t_calc_p/total_time*100.,' %',maxcalc_p/total_time*100.,' %',&
             mincalc_p/total_time*100.,' %'
        if (t_smooth_j .ne. 0.) &
             write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") '  smooth_j:   ',&
             t_smooth_j/total_time*100.,' %',maxsmooth_j/total_time*100.,' %',&
             minsmooth_j/total_time*100.,' %'
        if (t_calc_e .ne. 0.) &
             write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") '  calc_e:     ',&
             t_calc_e/total_time*100.,' %',maxcalc_e/total_time*100.,' %',&
             mincalc_e/total_time*100.,' %'
        if (t_energy .ne. 0.) &
             write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") '  energy:     ',&
             t_energy/total_time*100.,' %',maxenergy/total_time*100.,' %',&
             minenergy/total_time*100.,' %'
        if (t_movie .ne. 0.) &
             write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") '  movie:      ',t_movie/total_time*100.,&
             ' %',maxmovie/total_time*100.,' %',minmovie/total_time*100.,' %'
        if (t_partsort .ne. 0.) &
             write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") '  partsort:   ',&
             t_partsort/total_time*100.,' %',maxpartsort/total_time*100.,' %',&
             minpartsort/total_time*100.,' %'
        if (t_redis .ne. 0.) &
             write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") '  redistrib.: ',t_redis/total_time*100.,&
             ' %',maxredis/total_time*100.,' %',minredis/total_time*100.,' %'
        if (t_printpart .ne. 0.) &
             write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") '  print_part: ',t_printpart/total_time*100.,&
             ' %',maxprintpart/total_time*100.,' %',minprintpart/total_time*100.,' %'
        if (t_stephybrid .ne. 0.) &
          write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") &
          '  stephybrid: ',t_stephybrid/total_time*100.,' %',&
          maxstephybrid/total_time*100.,' %',minstephybrid/total_time*100.,' %'
        if (t_step2fluid .ne. 0.) &
          write(6,"(A,F11.2,A,F11.2,A,F11.2,A)") &
          '  step2fluid: ',t_step2fluid/total_time*100.,' %',&
          maxstep2fluid/total_time*100.,' %',minstep2fluid/total_time*100.,' %'
	    write(6,*) '******************* performance ********************'
      endif
    endif
  End Subroutine read_timer
End Module timer

Module track_particles
  Implicit None
  Integer(kind=8), Allocatable :: poi(:)

Contains
  Subroutine track_pois
    Include "particle_tags.txt"
  End Subroutine track_pois

End Module track_particles


