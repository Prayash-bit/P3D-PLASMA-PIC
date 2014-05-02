!******************************************************************************
!             3D particle code: initialization - support routines
!                            Andreas Zeiler, 1999
!
!                        LATEST CHANGE: July 16, 2001
!
!******************************************************************************

#include "param"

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
! Rewrite (gamma-1) to avoid numerical problems.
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

! randomly generate beta
    reject =.true.
    do while (reject)
      beta=rand_num()
      reject = (rand_num()>f(beta))
    enddo

! randomly generate direction for v
! MS: This method has a better pedigree, coming from Knop (CACM 13,
! 326 (1970)) and Knuth, The Art of Scientific Computing, vol. 2, 3rd
! ed., p. 136.  It generates a direction vector distributed uniformly
! over the unit sphere and, as a bonus, uses fewer compares and calls
! to rand_num.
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
#else
! non-relativistic distribution
  vx=gaussian()*sqrt(t/m)
  vy=gaussian()*sqrt(t/m)
  vz=gaussian()*sqrt(t/m)
#endif
  return
End Subroutine maxwellian

!------------------------------------------------------------------------------
!                Second version of Maxwellian distribution
!------------------------------------------------------------------------------

! EXPERIMENTAL
! This does not currently work, but will soon ...


Module distribution
  Implicit None

  Real(kind=drk) :: magu,gammau,pu,A,Agam,pm,gammapar

Contains
  Subroutine maxwellian2(t,m,ux,uy,uz,vx,vy,vz)
    Implicit None

! Returns Maxwellian distribution of velocities.  Algorithm based on
! that found in Swisdak, The generation of random variates from a
! relativistic Maxwellian distribution, Phys. Plasmas, 20, 062110
! (2013): doi:10.1063/1.4812459.  Takes temperature, mass, and drift
! velocity and returns velocities drawn from a Maxwellian. As detailed
! in the paper, the method works for essentially any combination of
! parameters and so can be used in either the relativistic or
! non-relativistic limits.


    Real(kind=drk) :: t,m,f,tolerance
    Real(kind=prk) :: ux,uy,uz,vx,vy,vz,rand_num
    Real(kind=drk) :: pminus,pplus,gammam
    Real(kind=drk), Dimension(3) :: uhat,perp1,perp2
    Real(kind=drk), Parameter :: twopi = 6.2831853d0
    Real(kind=drk) :: outpar,outperp,vpar,vperp,outps,theta
    Real(kind=drk) :: r,rx,ry,rz,alpha
    Real(kind=drk), External :: rtnewt
    Logical :: reject
    Integer :: i

    magu = sqrt(ux**2+uy**2+uz**2)
    gammau = 1./sqrt(1-magu**2)
    pu = magu*gammau
    A = m*c_2/t
    Agam = A*gammau

! Newton-Raphson tolerance
    tolerance = 1.e-8

! Life is simpler with no drift velocity.
    if (magu .eq. 0.) then 

      pm = sqrt( 2*(1 + sqrt(1+A**2)) ) / A
      pminus = rtnewt(piso, pm - pm/exp(1.), tolerance*pm )
      pplus = rtnewt(piso, pm + pm/exp(1.), tolerance*pm )

      outpar = devroye(piso,pm,pplus,pminus)
      vpar = outpar / sqrt( 1 + outpar**2 )

! randomly generate direction for v
! MS: This method has a better pedigree, coming from Knop (CACM 13,
! 326 (1970)) and Knuth, The Art of Scientific Computing, vol. 2, 3rd
! ed., p. 136.  It generates a direction vector distributed uniformly
! over the unit sphere and, as a bonus, uses fewer compares and calls
! to rand_num.
      reject =.true.
      do while (reject)
        rx=rand_num()*2.-1.
        ry=rand_num()*2.-1.
        r=rx**2+ry**2
        reject = (r .gt. 1)
      enddo
      alpha = 2.*sqrt(1.-r)
      vx=vpar*alpha*rx
      vy=vpar*alpha*ry 
      vz=vpar*(2.*r-1.)

    else

! Mode of the parallel distribution.  Positive-definite in this branch
! since magu is greater than 0.
      pm = pu/A*( 1 + sqrt(magu**2+A**2) )
      gammam = sqrt(1+pm**2)

! Find the joining points for the covering function.
      pminus = rtnewt(ppar, pm - abs(pm/exp(1.)), tolerance*pm )
      pplus = rtnewt(ppar, pm + abs(pm/exp(1.)), tolerance*pm )

      outpar = devroye(ppar,pm,pplus,pminus)
      gammapar = sqrt(1 + outpar**2)

! Given p_parallel we now ned to calculate the two components of pperp
! conditional on that value.
      pm = 1/(Agam*gammapar)*sqrt( ( 1+sqrt(1+2*Agam*gammapar)**2)/2.)

! Newton again
      pminus = rtnewt(ppar, pm/exp(1.), tolerance*pm )
      pplus = rtnewt(ppar, pm*exp(1.), tolerance*pm )

      outps = devroye(pperp,pm,pplus,pminus)
      outperp = outps*gammapar

      vpar = outpar / (1+outpar**2)
      vperp = outperp / (1+outperp**2)

! The problem: I have a vector u giving the direction of the flow and
! two randomly generated components, vpar and vperp, relative to u.  I
! need to rewrite v in Cartesian coordinates.

      uhat = (/ ux, uy, uz /) / magu
! The first and second uhat(1) in perp1 are not correct, but fix a
! compiler problem with leaving them as 0.
      if ( uz .ne. 0.) then
        perp1 = (/ -uhat(3), uhat(1), uhat(1) /)
      else
        perp1 = (/ -uhat(2), uhat(1), uhat(1) /)
      endif
      perp2 = (/ uhat(2)*perp1(3) - uhat(3)*perp1(2), &
                 uhat(3)*perp1(1) - uhat(1)*perp1(3), &
                 uhat(1)*perp1(2) - uhat(2)*perp1(1) /)
      perp1 = perp1 / sqrt(perp1(1)**2 + perp1(2)**2 + perp1(3)**2)
      perp2 = perp2 / sqrt(perp2(1)**2 + perp2(2)**2 + perp2(3)**2)

! At this point uhat, perp1, and perp2 are unit vectors in Cartesian
! coordinates.
      theta = twopi * rand_num()
      vx = vpar * uhat(1) + vperp * ( perp1(1)*cos(theta) + perp2(1)*sin(theta))
      vy = vpar * uhat(2) + vperp * ( perp1(2)*cos(theta) + perp2(2)*sin(theta))
      vz = vpar * uhat(3) + vperp * ( perp1(3)*cos(theta) + perp2(3)*sin(theta))

    endif ! End of u .ne. 0 branch.

    return
  End Subroutine maxwellian2


  Function devroye(funcd,pm,pplus,pminus)
    Implicit None

    Real(kind=prk) :: rand_num,ranu,ranv
    Real(kind=drk) :: qm,qplus,qminus,lambdaminus,lambdaplus,pplus,pminus,fm,pm
    Real(kind=drk) :: y,e,devroye,gammapar
    Real(kind=drk) :: valueplus,valueminus,fprimehigh,fprimelow,foo
    External :: funcd
    Logical :: reject

! Establish derivatives at these points.
! foo equals 0., ideally.
    call funcd(pm,fm,foo)
    call funcd(pminus,valueminus,fprimelow)
    call funcd(pplus,valueplus,fprimehigh)

    lambdaplus = -1/fprimehigh
    lambdaminus = 1/fprimelow

    qminus = lambdaminus/(pplus-pminus)
    qplus = lambdaplus/(pplus-pminus)
    qm = 1 - (qminus+qplus)

    reject = .true.
    do while (reject)
      ranu = rand_num()
      ranv = rand_num()
      if (ranu .le. qm) then
        y = ranu/qm
        devroye = (pminus+lambdaminus)*(1-y) + y*( pplus -  lambdaplus )
        gammapar = sqrt(1+devroye**2)
        if (ranv .le. (1+Agam*gammapar) * &
            exp(-A*(devroye-pu)**2/(1+gammau*gammapar+devroye*pu))/fm) then
          reject = .false.
        endif
      else if ( ranu .le. (qm+qplus) ) then
        e = -log((ranu - qm)/qplus)
        devroye = pplus - lambdaplus*(1-e)
        gammapar = sqrt(1+devroye**2)
        if (ranv .le. exp(e)*(1+Agam*gammapar) * &
            exp(-A*(devroye-pu)**2/(1+gammau*gammapar+devroye*pu))/fm) then
          reject = .false.
        endif
      else
        e = -log( ( real(ranu,drk) -(qm+qplus))/qminus)
        devroye = pminus + lambdaminus*(1-e)
        gammapar = sqrt(1+devroye**2)
        if (ranv .le. exp(e)*(1+Agam*gammapar) * &
            exp(-A*(devroye-pu)**2/(1+gammau*gammapar+devroye*pu))/fm) then
          reject = .false.
        endif
      endif
    enddo

  End Function devroye


  Subroutine piso(p_in,func,deriv)
    Implicit None

  ! THIS IS NOT piso
  ! Returns the value of the root-finding function and its derivative
  ! for the parallel momentum for the general drifting case.

    Real(kind=drk), Intent(In) :: p_in
    Real(kind=drk), Intent(Out) :: func,deriv
  
    func = 2.*log(p_in/pm) - A*(p_in-pm)**2/(sqrt(1+p_in**2)+sqrt(1+pm**2))
    deriv = 2/p_in - A*p_in/sqrt(1+p_in**2)
  End Subroutine piso


  Subroutine ppar(p_in,func,deriv)
    Implicit None

  ! Returns the value of the root-finding function and its derivative
  ! for the parallel momentum for the general drifting case.

    Real(kind=drk), Intent(In) :: p_in
    Real(kind=drk), Intent(Out) :: func,deriv
  
    func = log( (1 + Agam*sqrt(1+p_in**2)) / (1+Agam*sqrt(1+pm**2))) - &
                Agam*(p_in-pm)*( (p_in+pm)/(sqrt(1+p_in**2) + sqrt(1+p_in**2)) - magu)
    deriv = -Agam**2*p_in / (1 + Agam*sqrt(1+p_in**2)) + Agam*magu
  End Subroutine ppar


  Subroutine pperp(p_in,func,deriv)
    Implicit None

  ! NOT REALLY pperp
  ! Returns the value of the root-finding function and its derivative
  ! for the parallel momentum for the general drifting case.

    Real(kind=drk), Intent(In) :: p_in
    Real(kind=drk), Intent(Out) :: func,deriv
  
    func = log(p_in/pm) - Agam*gammapar* (p_in-pm)**2 / (sqrt(1+p_in**2) + sqrt(1+pm**2))
    deriv = 1/p_in - Agam *gammapar * p_in/sqrt(1+p_in**2)
  End Subroutine pperp

End Module distribution


Function rtnewt(funcd,init,xacc)
  Implicit None

  ! A dangerous implementation of the Newton-Raphson method.  The root
  ! is not initially bracketed, there is no checking for being sent
  ! out-of-bounds, there is no checking for how fast convergence is
  ! occurring.  The saving grace is that the relativistic Maxwellian
  ! is very well-behaved.  This is stolen from Numerical Recipes, but
  ! slightly modified.

  ! The root will be refined until its accuracy is known within xacc.
  ! funcd is a user-supplied subroutine that returns both the function
  ! value and the first derivative at the point x. jmax is the maximum
  ! number of iterations.

  Real :: rtnewt,init,xacc
  External :: funcd
  Integer, Parameter :: jmax = 40
  Integer :: j
  Real :: dx,f,df

  rtnewt = init
  do j = 1,jmax
    call funcd(rtnewt,f,df)
    dx = f/df
    rtnewt = rtnewt - dx
    if (abs(dx) .lt. xacc) return
  enddo
  write(6,*) 'rtnewt exceeded maximum iterations'
  stop
End Function rtnewt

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
! a single call to the intrinsic random_number is incredibly slow on the IBM,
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
! spacing of numbers near x.  This jiggering will lead to an asymmetry
! in particle numbers, but at an unnoticeable (I hope) level.
! Commented lines will spam init.stdout when a particle is moved.  It
! is likely possible to be clever and present only a total of
! moved particles.  
  if (my_pex == pex-1 .and. x .ge. lx) then
!    write(6,*) myproc,'location: Particle moved from x=',x
    x = lx - spacing(real(lx,prk))
  endif
  if (my_pey == pey-1 .and. y .ge. ly) then
!    write(6,*) myproc,'location: Particle moved from y=',y
    y = ly - spacing(real(ly,prk))
  endif
  if (my_pez == pez-1 .and. z .ge. lz) then
!    write(6,*) myproc,'location: Particle moved from z=',z
    z = lz - spacing(real(lz,prk))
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
!       particle mass and charge are encoded within init routine
!------------------------------------------------------------------------------

Subroutine assigntag(rv,np,speciesmult)
  Use pe_env
  Use partfield
  Implicit None

  Type(rvtype) :: rv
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
    rv%tag(i)=speciesmult*(rv%tag(i) + i + totalpart(myproc-1))
  enddo
  do i=np+1,maxparticles
    rv%tag(i)=0    ! May be overwritten by later calls of assigntag
  enddo
  return

End Subroutine assigntag


!------------------------------------------------------------------------------
!             Interpolate quantities to particle positions
!------------------------------------------------------------------------------

! Given a position (x,y,z) and a quantity defined on grid points
! (e.g., jx), find the value of the quantity at that position via
! interpolation.

Subroutine interpolate(position,quantity,output)
  Use pe_env
  Implicit None

  Real(kind=prk), Dimension(3) :: position
  Real(kind=drk), Dimension(0:nx+1,0:ny+1,0:nz+1) :: quantity
  Integer :: xval,yval,zval
  Real(kind=drk) :: xm,ym,zm,xp,yp,zp,output
  Real(kind=drk), Parameter :: dx=lx/(nx*pex), dy=ly/(ny*pey),dz=lz/(nz*pez)

! Interpolate density and current.  First find gridpoint _below_ point.
  xval = int(position(1)/dx-my_pex*nx+0.5)
  yval = int(position(2)/dy-my_pey*ny+0.5)
  zval = int(position(3)/dz-my_pez*nz+0.5)
  xm=position(1)/dx-my_pex*nx+0.5-xval; xp=1.-xm
  ym=position(2)/dy-my_pey*ny+0.5-yval; yp=1.-ym
  zm=position(3)/dz-my_pez*nz+0.5-zval; zp=1.-zm

  output = (quantity(xval,yval,zval)          *xp*yp*zp + &
            quantity(xval,yval,zval+1)        *xp*yp*zm + &
            quantity(xval+1,yval,zval)        *xm*yp*zp + &
            quantity(xval+1,yval,zval+1)      *xm*yp*zm + &
            quantity(xval,yval+1,zval)        *xp*ym*zp + &
            quantity(xval,yval+1,zval+1)      *xp*ym*zm + &
            quantity(xval+1,yval+1,zval)      *xm*ym*zp + &
            quantity(xval+1,yval+1,zval+1)    *xm*ym*zm)

  return
End Subroutine interpolate
