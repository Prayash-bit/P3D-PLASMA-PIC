!******************************************************************************
!             3D particle code: initialization - support routines
!                            Andreas Zeiler, 1999
!
!                        LATEST CHANGE: July 16, 2001
!
!******************************************************************************

#include "param"

!#define nsteps 1000

!------------------------------------------------------------------------------
!                       Maxwellian velocity distribution
!------------------------------------------------------------------------------

Subroutine maxwellian(t,m,vx,vy,vz)
! returns random velocity vector for particle with mass m
! series of random numbers consistent with relativistic / non-relativistic
! Maxwell distribution at temperature t
Use pe_env
  Implicit None
  Real(kind=drk) :: t,m,v,f,ekin,gamma,tmp,rx,ry,rz,r,gaussian,beta
  Real(kind=drk) :: Q,beta_max,alpha
  Real(kind=prk) :: vx,vy,vz,rand_num
  Integer :: i
  Logical :: reject
  Logical, Save :: normalize=.true.
  Real(kind=drk), Save :: norm,t_old=0.,m_old=0.

#ifdef relativistic
! Define some useful functions
  gamma(beta)=1./sqrt(1-beta**2)
! Rewrite "gamma-1" to avoid numerical problems.
  ekin(beta)=m*c_2*( gamma(beta)*beta )**2 / (gamma(beta) + 1)

! Corrected version of the velocity dependence of the relativistic
! Maxwellian.  The whole shebang is f(gamma) = Q/K_2(Q)*gamma*
! sqrt(gamma^2-1)*exp(-gamma*Q) where Q is mc^2/kT and K_2 is an
! modified Bessel function.  In the limits of Q large, K_2(Q) is 
! exp(-Q)*sqrt(pi/(2*Q)).  

! Since beta varies between 0 and 1, use it instead.  Converting 
! to f(v) gives a gamma^5*beta^2.  f(beta) = 
! sqrt(2/pi)*(m*c_2/t)^1.5*beta^2*gamma^5*exp(-m*c_2/t*gamma).
! Use ekin rather than etotal (gamma*mc^2) to avoid underflow errors 
! on the exponential.  Only difference is a factor of exp(mc^2/T) --- 
! which does not depend on v.
  f(beta) = norm*beta**2*gamma(beta)**5*exp(-ekin(beta)/t)

! We want to normalize f(beta) so that the maximum value is one.
! This is a pain as df/d(beta) is a cubic: 
! 4+8*beta^2-(Q^2+3)*beta^4-9*beta^6=0.
! Use the auxilliary tmp to store an intervening calculation.
  Q = m*c_2/t
  tmp = sqrt(225 + 6*Q**2 + Q**4) * &
      cos( atan2( 54*sqrt(3.)*Q*sqrt(375+13*Q**2+Q**4),  &
                  3375 - Q**2*(351+9*Q**2+Q**4)        ) / 3)
  beta_max = sqrt( (-3 - Q**2 + 2*tmp) /27. )
! Make sure norm is non-zero first time through.
  norm = 1.
  norm = 1./f(beta_max)

! MS: All of the below is now legacy code.  It used to default to a 
! non-relativistic calculation when Q was too large and had various 
! (ugly) hacks to deal with normalizing f(beta).
! The above code should fix that.  Note that there is an associated
! legacy endif about 50 lines lower.
!! First, if m*c^2/t is bigger than 100, calculate a non-relativistic 
!! distribution.  Do this to eliminate loss-of precision in large Q
!! limit.  As a sense of the degree of approximation, the most probable
!! velocity for mc^2/t = 100 is 0.14*c.
!!  if (Q .ge. 100.) then
!!    vx=gaussian()*sqrt(t/m)
!!    vy=gaussian()*sqrt(t/m)
!!    vz=gaussian()*sqrt(t/m)
!!  else 
!! normalize distribution such that max(f(beta)) = 1.
!! For a spatially dependent temperature this can cause problems 
!! because with (t .ne. t_old) the normalization is done for every
!! particle.  Replace instead with (t .gt. t_old).  Unless the
!! temperature has a huge variation across a processor that should not
!! cause a sampling problem.
!!
!!   if (m .ne. m_old .or. max(t,t_old)/min(t,t_old) .gt. 2.) &
!!	normalize=.true.
!!    if (normalize) then
!!      norm=1.
!!      tmp=0.
!!      do i=0,nsteps-1
!!        tmp=max(tmp,f(real(1.,drk)*i/nsteps))
!!      enddo
!!      norm=1./tmp
!!      t_old=t
!!      m_old=m
!!      normalize=.false.
!!    endif

! randomly generate beta
    reject =.true.
    do while (reject)
      beta=rand_num()
      reject = (rand_num()>f(beta))
    enddo

! randomly generate direction for v
! MS: I have niggling doubts that this method may be biased
! in some way, perhaps by making it less likely to create
! particles with velocities almost parallel to x,y, or z.  
! Making three call to rand_num (when only two should be 
! needed to specify a direction) bothers me.

!    reject =.true.
!    do while (reject)
!      rx=rand_num()*2.-1.
!      ry=rand_num()*2.-1.
!      rz=rand_num()*2.-1.
!      r=sqrt(rx**2+ry**2+rz**2)
!      reject = (r .ge. 1 .or. r .eq. 0)
!    enddo
!    v = beta*sqrt(c_2)
!    vx=v*rx/r
!    vy=v*ry/r
!    vz=v*rz/r

! MS: The new method has a better pedigree, coming from Knop 
! (CACM 13, 326 (1970)) and Knuth, The Art of Scientific
! Computing, vol. 2, 3rd ed., p. 136.  It generates a 
! direction vector distributed uniformly over the 
! unit sphere and, as a bonus, uses fewer compares and
! calls to rand_num.
    reject =.true.
    do while (reject)
      rx=rand_num()*2.-1.
      ry=rand_num()*2.-1.
      r=rx**2+ry**2
      reject = (r .gt. 1)
    enddo
    alpha = 2.*sqrt(1.-r)
    v = beta*sqrt(c_2)
    vx=v*alpha*rx
    vy=v*alpha*ry
    vz=v*(2.*r-1.)
!!  endif
#else
! non-relativistic distribution
  vx=gaussian()*sqrt(t/m)
  vy=gaussian()*sqrt(t/m)
  vz=gaussian()*sqrt(t/m)
#endif
  return
End Subroutine maxwellian

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Function gaussian()
! returns a normally distributed deviate with zero mean and unit variance
! (algorithm gasdev from Numerical Recipes)

  Implicit none
  Real(kind=drk) gaussian
  Real(kind=prk) :: rand_num 
  Logical, Save :: iset=.true.
  Real(kind=drk), Save :: gset
  Real(kind=drk) :: fac,rsq,v1,v2
  if (iset) then
    rsq=0.
    do while (rsq.ge.1 .or. rsq == 0.)
      v1=2.*rand_num()-1.
      v2=2.*rand_num()-1.
      rsq=v1**2+v2**2
    enddo
    fac=sqrt(-2.*log(rsq)/rsq)
    gset=v1*fac
    gaussian=v2*fac
    iset=.false.
  else
    gaussian=gset
    iset=.true.
  endif
  return
End Function gaussian

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Function rand_num()
! returns a random number
! a single call to the intrinsic "random_number" is incredibly slow on the IBM,
! so we do it more efficiently here

! MS: To keep portability (and guard against bad intrinsic
! random_number() routines), use the NR routines ran1/2 instead.  Note that
! rand_num is now prk and not drk.

! MS: To change from ran2 to ran1, or back, just change the call here.
! The type SP is defined in nraux.F90

  Use pe_env
  Use nrtype
  Use nr, Only: ran2
  Implicit none
  Real(kind=prk) rand_num
  Integer, Parameter :: lran=10000
  Real(SP), Save, Dimension(lran) :: rnumbers
  Integer, Save :: num = lran

  if (num>=lran) then
    call ran2(rnumbers)
    num=0
  endif

  num = num+1
  rand_num = real(rnumbers(num),prk)

End Function rand_num
!------------------------------------------------------------------------------
!                       Random particle location
!------------------------------------------------------------------------------

Subroutine location(x,y,z)
! returns random location in space
! MS: Changed.  Rather than a random location in the entire domain, return
! a random location on the current processor.

  Use pe_env
  Implicit None
  Real(kind=prk) :: x,y,z
  Real(kind=prk) rand_num

! MS: Changed rand_num to prk; see rand_num().

!  x=rand_num()*real(lx,prk)
!  y=rand_num()*real(ly,prk) 
!  z=rand_num()*real(lz,prk)

  x = lx/pex*(rand_num()+my_pex)
  y = ly/pey*(rand_num()+my_pey)
  z = lz/pez*(rand_num()+my_pez)

! MS: Protect against particles being placed outside the
! boundaries of the box due to computer arithmetic issues. 
! Note that this is not a problem for init --- the last point of the grid 
! is offset a half-cell --- but it can vex redistribute
! when a particle is placed on the edge (or outside) of the entire 
! domain.  In that case the code will try to put it on a non-existent
! processor, with unfortunate side-effects.  We only need to check for
! the right side of boxes because the definitions of x,y,z
! involve positive-definite quantities --- if we manage to move
! off the left edges another, bigger, issue needs to be addressed.

! MS: spacing is an intrinsic F90 routine returning the absolute
! spacing of numbers near x.  This jiggering will lead to an
! asymmetry in particle numbers, but at an unnoticeable (I hope) level.
  if (my_pex == pex-1 .and. x .ge. lx) then
    write(6,*) myproc,'location: Particle moved from x=',x
    x = lx - spacing(lx)
  endif
  if (my_pey == pey-1 .and. y .ge. ly) then
    write(6,*) myproc,'location: Particle moved from y=',y
    y = ly - spacing(ly)
  endif
  if (my_pez == pez-1 .and. z .ge. lz) then
    write(6,*) myproc,'location: Particle moved from z=',z
    z = lz - spacing(lz)
  endif

!  x=mod(x,real(lx,prk)); y=mod(y,real(ly,prk)); z=mod(z,real(lz,prk))

End Subroutine location

!------------------------------------------------------------------------------
!                     summation of velocities
!------------------------------------------------------------------------------

Subroutine veloadd(ux,uy,uz,vx,vy,vz)
! add velocity v relativistically / nonrelativistically  correct to vector u
  Use pe_env
  Implicit None
  Real(kind=prk) :: ux,uy,uz
  Real(kind=drk) :: vx,vy,vz,uxp,uyp,uzp,igamma,tmp

#ifdef relativistic
  if (vx**2+vy**2+vz**2 == 0) return
! check whether v is smaller than c; if so, fail or normalize
! MS: If v equals or exceeds c, just fail (but print a warning
! message).
  if ((vx**2+vy**2+vz**2) .ge. c_2) then
    write(6,*) 'PE ',myproc,' *** warning: velocity exceeds speed of light' 
    write(6,*) 'PE ',myproc,' vx,vy,vz:',vx,vy,vz 
! MS: Calling flush after every instance may have been the cause of some bad
! crashes on franklin.  Comment this out to let the computer take care
! of unloading the buffer when it wants.
!    call flush(6)
  endif

! MS: Relativistic addition gives result = (v + u_par + u_perp/gamma) /
! (1 + [v dot u] / c^2), where v and u are the original vectors and u_par
! and u_perp are the vector components of u parallel and perp to v.
! calculate parallel component of u
  tmp=(ux*vx+uy*vy+uz*vz)/(vx**2+vy**2+vz**2)
  uxp=tmp*vx; uyp=tmp*vy; uzp=tmp*vz
! calculate inverse of gamma
  igamma=sqrt(1-(vx**2+vy**2+vz**2)/c_2)
! calculate new velocity
  tmp=1+(ux*vx+uy*vy+uz*vz)/c_2
!  ux=(ux*igamma+vx+uxp*(1-igamma))/tmp
!  uy=(uy*igamma+vy+uyp*(1-igamma))/tmp
!  uz=(uz*igamma+vz+uzp*(1-igamma))/tmp
! MS: Rewritten to make the formula clearer.  The numerical difference between the
! two is (probably) negligible.
  ux=(vx+uxp+(ux-uxp)*igamma)/tmp
  uy=(vy+uyp+(uy-uyp)*igamma)/tmp
  uz=(vz+uzp+(uz-uzp)*igamma)/tmp
#else
  ux=ux+vx; uy=uy+vy; uz=uz+vz
#endif
  return
End Subroutine veloadd


!------------------------------------------------------------------------------
!                     assign particle tag numbers
!------------------------------------------------------------------------------

Subroutine assigntag(rv,np,speciesmult)
  Use pe_env
  Use partfield
  Implicit None

  Type(partdata) :: rv
  Integer :: np,speciesmult,mpi_err,i
  Integer :: number(nprocs), num(nprocs)
  Integer(kind=8) :: totalpart(-1:nprocs)

! Define array to store number of particles in each processor
  number(:) = 0
  number(myproc+1)=np

! Use MPI to put all numbers into one array
! Right now we have something like:
! arr1=(np_processor1,0,0...), arr2=(0,np_processor2,0,0...),
! arr3=(0,0,np_processor3,0...), etc
! and want to get: arr=(np_proc1, np_proc2, np_proc3, etc)
! The array num will be an array of the number of particles in each processor
  call MPI_allreduce(number, num, nprocs, MPI_integer, MPI_SUM, MPI_COMM_WORLD,&
   	mpi_err)

! Now assign numbers to each particle in each processor Before we had
! an array with number of particles in each processor (e.g., [12, 5,
! 9, 3, 15, ...]).  Now create an array that sums the number of
! particles in preceding indices, inclusive (e.g., [12, 17, 26, 29,
! 44,...]) .
  totalpart(-1)=0
  totalpart(0)=num(1)
  do i=1, nprocs-1
    totalpart(i)=totalpart(i-1)+num(i+1)
  enddo

! Now number the particles
! If myproc = 0, they are numbered from 1-12
! If myproc = 1, they are numbered from 13-17
! If myproc = 2, they are numbered from 18-26, etc
! Note that the second do loop MUST be done
! Otherwise the allocation will not work
! In other words, if maxparticles=4000, and there happen
! to be 3000 particles on the processor, the first loop
! numbers them. The second loop makes sure that elements 3001-4000
! are 0. 
  do i=1,np
!    rv%tag(i)=speciesmult*(totalpart(myproc-1)+i)
! Attempt to get mass and charge in there.
    rv%tag(i)=speciesmult*(totalpart(myproc-1)+i+ishft(ishft(int(1,8),8)+int(1,8),48))
  enddo
  do i=np+1,maxparticles
    rv%tag(i)=0    ! Assign unused values to zero (see comment above)
  enddo
  return

End Subroutine assigntag

