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

  Real(kind=drk), Intent(In) :: t,m
  Real(kind=drk) :: A,v,f,ekin,gamma,tmp,gaussian,beta,beta_max
  Real(kind=prk) :: rand_num
  Real(kind=prk), Intent(Out) :: vx,vy,vz
  Logical :: reject
  Real(kind=drk), Save :: norm

#ifdef relativistic
! Define some useful functions
  gamma(beta)=1./sqrt(1-beta**2)
! Rewrite (gamma-1) to avoid numerical problems.
  ekin(beta)=m*c_2*( gamma(beta)*beta )**2 / (gamma(beta) + 1)

! Corrected version of the velocity dependence of the relativistic
! Maxwellian.  The whole shebang is f(gamma) = A/K_2(A)*gamma*
! sqrt(gamma^2-1)*exp(-gamma*A) where A is mc^2/kT and K_2 is an
! modified Bessel function.  In the limits of A large, K_2(A) is 
! exp(-A)*sqrt(pi/(2*A)).  

! Since beta varies between 0 and 1, use it instead.  Converting 
! to f(v) gives a gamma^5*beta^2.  f(beta) = 
! sqrt(2/pi)*(m*c_2/t)^1.5*beta^2*gamma^5*exp(-m*c_2/t*gamma).
! Use ekin rather than etotal (gamma*mc^2) to avoid underflow errors 
! on the exponential.  Only difference is a factor of exp(mc^2/T) --- 
! which does not depend on v.
  f(beta) = norm*beta**2*gamma(beta)**5*exp(-ekin(beta)/t)

! We want to normalize f(beta) so that the maximum value is one.
! This is a pain as df/d(beta) is a cubic: 
! 4+8*beta^2-(A^2+3)*beta^4-9*beta^6=0.

! WARNING: If A is larger than 10^5 the result becomes inaccurate
! (loss of precision in the trig functions) and if it exceeds 10^8
! beta_max can be zero.

  A = m*c_2/t
  if (A .le. 1e5) then

    tmp = sqrt(225 + 6*A**2 + A**4) * &
      cos( atan2( 54*sqrt(3.)*A*sqrt(375+13*A**2+A**4),  &
                  3375 - A**2*(351+9*A**2+A**4)        ) / 3)
    beta_max = sqrt( (-3 - A**2 + 2*tmp) /27. )
! Make sure norm is non-zero first time through.
    norm = 1.
    norm = 1./f(beta_max)

! randomly generate beta
      reject =.true.
      do while (reject)
        beta=rand_num()
        reject = (rand_num()>f(beta))
      enddo

! Randomly distribute direction of velocity vector
    call unisph(beta*sqrt(c_2),vx,vy,vz)

  else
! Revert to the non-relativistic case.  This unfortunately duplicates
! code below, but it seems overkill to create a new subroutine.
    vx=gaussian()*sqrt(t/m)
    vy=gaussian()*sqrt(t/m)
    vz=gaussian()*sqrt(t/m)
  endif

  
#else
! non-relativistic distribution
  vx=gaussian()*sqrt(t/m)
  vy=gaussian()*sqrt(t/m)
  vz=gaussian()*sqrt(t/m)
#endif
  return
End Subroutine maxwellian


!------------------------------------------------------------------------------
!               Generate random 3-D direction for a vector
!------------------------------------------------------------------------------

Subroutine unisph(v,vx,vy,vz)
  Implicit None

  Real(kind=drk), Intent(In) :: v
  Real(kind=prk), Intent(Out) :: vx,vy,vz
  Logical :: reject
  Real(kind=drk) :: r,rx,ry,alpha
  Real(kind=prk) :: rand_num

! Given an input magnitude, output the components of a vector with
! that magnitude and randomly distributed in direction over the
! surface of a sphere. Used here for generating velocity components
! vx,vy,vz given the magnitude v.

! Output is single precision to agree with particle array.

! This method comes from Knop (CACM 13, 326 (1970)) and the
! improvement noted in Knuth, The Art of Scientific Computing, vol. 2,
! 3rd ed., p. 136, the latter of which references Schrack (CACM, 15,
! 468 (1972)).  It generates a direction vector distributed uniformly
! over the unit sphere and, as a bonus, uses fewer compares and calls
! to rand_num than previous methods.

  reject =.true.
  do while (reject) 
    rx=rand_num()*2.-1.  
    ry=rand_num()*2.-1.
    r=rx**2+ry**2 
    reject = (r .gt. 1) 
  enddo 
  alpha = 2.*sqrt(1.-r) 
  vx=v*alpha*rx 
  vy=v*alpha*ry 
  vz=v*(2.*r-1.)
  return
End Subroutine unisph



!------------------------------------------------------------------------------
!   Generate a ring / donut velocity distribution around the local B field
!------------------------------------------------------------------------------
!
!   Inputs:
!     v_ring    = central perpendicular ring speed
!     sig_perp  = spread (thickness) in perpendicular speed
!     sig_par   = spread in parallel speed
!     Bx,By,Bz  = local magnetic field at the particle position
!
!   Outputs:
!     vx,vy,vz  = velocity kick for this particle
!
!   The ring is constructed so that:
!     - the main velocity lies in the plane perpendicular to B
!     - the gyro-angle around B is random
!     - the ring can have finite thickness through sig_perp and sig_par
!
!------------------------------------------------------------------------------

Subroutine uniringB(v_ring, sig_perp, sig_par, Bx, By, Bz, vx, vy, vz)
  Use pe_env
  Implicit none

  !------------------------------------------------------------------
  ! Arguments
  !------------------------------------------------------------------
  Real(kind=drk), Intent(In)  :: v_ring
  Real(kind=drk), Intent(In)  :: sig_perp, sig_par
  Real(kind=drk), Intent(In)  :: Bx, By, Bz
  Real(kind=prk), Intent(Out) :: vx, vy, vz

  !------------------------------------------------------------------
  ! External functions (declared with their return types)
  !------------------------------------------------------------------
  Real(kind=drk) :: gaussian
  Real(kind=prk) :: rand_num

  !------------------------------------------------------------------
  ! Local variables
  !------------------------------------------------------------------
  Real(kind=drk) :: Bmag
  Real(kind=drk) :: bhx, bhy, bhz
  Real(kind=drk) :: ax, ay, az
  Real(kind=drk) :: e1x, e1y, e1z
  Real(kind=drk) :: e2x, e2y, e2z
  Real(kind=drk) :: cx, cy, cz, cmag
  Real(kind=drk) :: phi, pi
  Real(kind=drk) :: vperp, vpar

  !-------------------------------------------
  ! Step 1: compute magnitude of local B field
  !-------------------------------------------
  Bmag = sqrt(Bx*Bx + By*By + Bz*Bz)

  !------------------------------------------------------------
  ! Step 2: if B is too small, fall back to isotropic shell
  !------------------------------------------------------------
  if (Bmag .lt. 1.0d-12) then
    call unisph(v_ring, vx, vy, vz)
    return
  endif

  !----------------------------------------------------
  ! Step 3: define unit vector bhat = B / |B|
  !----------------------------------------------------
  bhx = Bx / Bmag
  bhy = By / Bmag
  bhz = Bz / Bmag

  !------------------------------------------------------------------
  ! Step 4: choose a reference vector 'a' not parallel to bhat
  !
  ! If bhat is too close to x-axis, use y-axis; otherwise use x-axis.
  !------------------------------------------------------------------
  if (abs(bhx) .gt. 0.9d0) then
    ax = 0.0d0
    ay = 1.0d0
    az = 0.0d0
  else
    ax = 1.0d0
    ay = 0.0d0
    az = 0.0d0
  endif

  !-------------------------------------------------------------
  ! Step 5: construct first perpendicular unit vector e1
  !         e1 = (a x bhat) / |a x bhat|
  !-------------------------------------------------------------
  cx = ay*bhz - az*bhy
  cy = az*bhx - ax*bhz
  cz = ax*bhy - ay*bhx
  cmag = sqrt(cx*cx + cy*cy + cz*cz)

  e1x = cx / cmag
  e1y = cy / cmag
  e1z = cz / cmag

  !-------------------------------------------------------------
  ! Step 6: construct second perpendicular unit vector e2
  !         e2 = bhat x e1
  !
  ! {e1, e2, bhat} is now a right-handed orthonormal triad.
  ! No normalisation needed since bhat and e1 are already unit vectors.
  !-------------------------------------------------------------
  e2x = bhy*e1z - bhz*e1y
  e2y = bhz*e1x - bhx*e1z
  e2z = bhx*e1y - bhy*e1x

  !-------------------------------------------------------------
  ! Step 7: choose random gyro-phase phi uniformly in [0, 2*pi)
  !-------------------------------------------------------------
  pi  = 3.14159265358979323846264338327950288d0
  phi = 2.0d0 * pi * real(rand_num(), drk)

  !-------------------------------------------------------------
  ! Step 8: choose perpendicular and parallel speeds
  !
  ! Thin ring  (sig_perp = 0):  vperp = v_ring,  vpar = 0
  ! Thick ring (sig_perp > 0):  vperp = v_ring + Gaussian spread
  !                              vpar  = Gaussian spread
  !-------------------------------------------------------------
  vperp = v_ring
  vpar  = 0.0d0

  if (sig_perp .gt. 0.0d0) vperp = v_ring + sig_perp * gaussian()
  if (sig_par  .gt. 0.0d0) vpar  = sig_par * gaussian()

  !-------------------------------------------------------------
  ! Step 9: keep perpendicular speed non-negative
  !-------------------------------------------------------------
  if (vperp .lt. 0.0d0) vperp = -vperp

  !-------------------------------------------------------------
  ! Step 10: build the ring velocity in Cartesian coordinates
  !
  ! v = vperp*(cos(phi)*e1 + sin(phi)*e2) + vpar*bhat
  !-------------------------------------------------------------
  vx = real( vperp*(cos(phi)*e1x + sin(phi)*e2x) + vpar*bhx, prk )
  vy = real( vperp*(cos(phi)*e1y + sin(phi)*e2y) + vpar*bhy, prk )
  vz = real( vperp*(cos(phi)*e1z + sin(phi)*e2z) + vpar*bhz, prk )

  return
End Subroutine uniringB


!------------------------------------------------------------------------------
!                Correct relativistic Maxwellian distribution
!------------------------------------------------------------------------------

Module distribution
  Implicit None

  Real(kind=drk) :: magu,gammau,pu,A,Agam,pm,gammapar

Contains
  Subroutine maxwellian2(t,m,ux,uy,uz,vx,vy,vz)
    Implicit None

! Returns correct relativistic Maxwellian distribution of velocities.
! Algorithm based on that found in Swisdak, _The generation of random
! variates from a relativistic Maxwellian distribution_, PoP, 20,
! 062110 (2013): doi:10.1063/1.4812459.  Takes temperature, mass, and
! drift velocity and returns three velocity components. The method
! works for essentially any combination of parameters and so can be
! used in either the relativistic or non-relativistic limits.

    Real(kind=drk), Intent(In) :: t,m,ux,uy,uz
    Real(kind=prk), Intent(Out) :: vx,vy,vz
    Real(kind=drk) :: plow,phigh,error,tol
    Real(kind=drk) :: f,pminus,pplus,gammam,px,py,pz
    Real(kind=prk) :: rand_num
    Real(kind=drk), Dimension(3) :: uhat,perp1,perp2
    Real(kind=drk), Parameter :: twopi = 6.28318530718d0
    Real(kind=drk) :: outpar,outperp,vpar,vperp,outps,theta
    Real(kind=drk), External :: rtsafe

    A = m*real(c_2,drk)/t

    magu = sqrt((ux**2+uy**2+uz**2)/real(c_2,drk))
    if (magu**2 .ge. 1.) then
      write(6,*) ' *** warning: drift velocity exceeds c in maxwellian2'
      write(6,*) ' ux,uy,uz:',ux,uy,uz
    endif
! MS: Perhaps non-standard test to see if magu is NaN.
    if (magu .ne. magu) then
      write(6,*) ' *** warning: drift velocity is NaN in maxwellian2'
      write(6,*) ' ux,uy,uz:',ux,uy,uz
    endif
    gammau = 1./sqrt(1-magu**2)
    pu = magu*gammau

! MS: If one follows the definitions of the relativistic Maxwellian
!    and evaluation of the pressure in Wright and Hadley, then the
!    lab-frame temperature (the temperature one would normally put
!    into maxwellian2) needs to be raised by a factor of gammau to
!    give the correct results.  Rather than expect the user to realize
!    this, take care of it here.  It has the nice side benefit of
!    making Agam = A Agam = A*gammau
    Agam = A

! Newton-Raphson tolerance
    tol = 1.d-12

    if (magu .eq. 0.) then ! The simpler case: No drift

! The maximum p of the distribution
      pm = sqrt( 2*(1 + sqrt(1+A**2)) ) / A
! Newton-Raphson to find points where f = f(pm)/e

! pminus and pplus are the points at which the distribution is down by
! 1/e from its values at the peak.  plow and phigh must bound the
! root. The non-pm values are empirical, but can be justified by
! consdering the form of the function.
      plow = pm/exp(2.d0); phigh = pm
      error = tol*(abs(plow)+abs(phigh))
      pminus = rtsafe(piso,plow,phigh,error)

      plow = pm; phigh = pm*exp(2.d0)
      error = tol*(abs(plow)+abs(phigh))
      pplus =  rtsafe(piso,plow,phigh,error)

! Devroye method to generate a momentum variate
      outpar = devroye(piso,pplus,pminus)

! Convert momentum to velocity and restore units.
      vpar = outpar / sqrt( 1 + outpar**2 )
      vpar = vpar*sqrt(real(c_2,drk))
! Randomly distribute direction
      call unisph(vpar,vx,vy,vz)

    else  ! The more complicated drifting Maxwellian case

! Mode of the parallel distribution.  Positive-definite in this branch
! since magu is greater than 0.
      pm = pu/A*( 1 + sqrt(magu**2+A**2) )
      gammam = sqrt(1+pm**2)

! pm is always greater than zero since magu is greater than zero.
      plow = pm - (sqrt( (2*A + 1)/A**2)*exp(2.d0) + &
      	   gammau*sqrt(1/A**2*(3+2*A**2)/(1+A/3)))
      phigh = pm
      error = tol*(abs(plow)+abs(phigh))
      pminus = rtsafe(ppar, plow, phigh, error)

      plow = pm
      phigh = pm + (sqrt( (2*A + 1)/A**2)*exp(2.d0) + &
      	   3.d0*gammau*sqrt(1/A**2*(3+2*A**2)/(1+A/3)))
      error = tol*(abs(plow)+abs(phigh))
      pplus = rtsafe(ppar, plow, phigh, error)
     
      outpar = devroye(ppar,pplus,pminus)
      gammapar = sqrt(1 + outpar**2)

! Given p_parallel we now need to calculate the two components of pperp
! conditional on that value.
      pm = 1/(Agam*gammapar)*sqrt( ( 1+sqrt(1+(2*Agam*gammapar)**2))/2.)

! Newton again
      plow = pm/exp(2.d0); phigh = pm
      error = tol*(abs(plow)+abs(phigh))
      pminus = rtsafe(pperp, plow, phigh, error)

      plow = pm; phigh = pm*exp(2.d0)
      error = tol*(abs(plow)+abs(phigh))
      pplus = rtsafe(pperp, plow, phigh, error)

      outps = devroye(pperp,pplus,pminus)
      outperp = outps*gammapar

! Status: outpar and outperp have been generated relative to the direction
! of u.  Now rewrite in Cartesian coordinates.
      uhat = (/ ux, uy, uz /) / sqrt(ux**2+uy**2+uz**2)

! The phase of the two perpendicular axes is irrelevant since the
! output vector will be a random direction with respect to them.
      if ( uhat(3) .ne. 0.) then
        perp1 = (/ -uhat(3), 0.d0, uhat(1) /)
      else
        perp1 = (/ -uhat(2), uhat(1), 0.d0 /)
      endif
      perp2 = (/ uhat(2)*perp1(3) - uhat(3)*perp1(2), &
                 uhat(3)*perp1(1) - uhat(1)*perp1(3), &
                 uhat(1)*perp1(2) - uhat(2)*perp1(1) /)
      perp1 = perp1 / sqrt(perp1(1)**2 + perp1(2)**2 + perp1(3)**2)
      perp2 = perp2 / sqrt(perp2(1)**2 + perp2(2)**2 + perp2(3)**2)

! At this point uhat, perp1, and perp2 are unit vectors in Cartesian
! coordinates.
      theta = twopi * rand_num()
      px = outpar * uhat(1) + outperp * ( perp1(1)*cos(theta) + perp2(1)*sin(theta))
      py = outpar * uhat(2) + outperp * ( perp1(2)*cos(theta) + perp2(2)*sin(theta))
      pz = outpar * uhat(3) + outperp * ( perp1(3)*cos(theta) + perp2(3)*sin(theta))

! Convert from momentum to velocity.
      vx = px / sqrt(1 + px**2+py**2+pz**2) * sqrt(real(c_2,drk))
      vy = py / sqrt(1 + px**2+py**2+pz**2) * sqrt(real(c_2,drk))
      vz = pz / sqrt(1 + px**2+py**2+pz**2) * sqrt(real(c_2,drk))

    endif ! End of u .ne. 0 branch.

! Sanity check.
    #ifdef relativistic
      if ((vx**2+vy**2+vz**2) .ge. c_2) then
        write(6,*) 'maxwellian2: Output velocity greater than or equal to c'
        write(6,*) '(perhaps due to loss of precision).'
        write(6,*) 'vx,vy,vz:',vx,vy,vz
      endif
    #endif

    return
  End Subroutine maxwellian2



  Function devroye(funcd,pplus,pminus)
    Implicit None

    Real(kind=prk) :: rand_num,ranu,ranv
    Real(kind=drk) :: qm,qplus,qminus,lambdaminus,lambdaplus,pplus,pminus,fx
    Real(kind=drk) :: y,e,devroye,gammapar
    Real(kind=drk) :: fprimehigh,fprimelow,foo
    External :: funcd
    Logical :: reject

! Implement the algorithm givne in the Appendix of the Swisdak paper.
! Takes as input a function (funcd), the mode (pm), and two points
! (pplus and pminus) satisfying f(pplus/pminus) = f(pm/e)

! Establish derivatives at these points.  foo equals 0., ideally since
! it is the mode (i.e., local maximum)
    call funcd(pminus,foo,fprimelow)
    call funcd(pplus,foo,fprimehigh)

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
        call funcd(devroye,fx,foo)
        if (log(ranv) .le. (fx-1)) then
          reject = .false.
        endif
      else if ( ranu .le. (qm+qplus) ) then
        e = -log((ranu - qm)/qplus)
        devroye = pplus - lambdaplus*(1-e)
        call funcd(devroye,fx,foo)
        if (log(ranv) .le. (e + fx -1)) then
          reject = .false.
        endif
      else
        e = -log( ( real(ranu,drk) -(qm+qplus))/qminus)
        devroye = pminus + lambdaminus*(1-e)
        call funcd(devroye,fx,foo)
        if (log(ranv) .le. (e + fx -1)) then
          reject = .false.
        endif
      endif
    enddo
  End Function devroye


  Subroutine piso(p_in,func,deriv)
    Implicit None

    ! Given an input momentum p_in, return the function and derivative
    ! of the log of the stationary relativistic Maxwellian.  f(p) =
    ! p^2*exp(-A*sqrt(1+p^2)), so ln(f) = 2ln(p) - A*sqrt(1+p^2). Note
    ! that this ignores the exp(-A) term in f (see equation 5 in
    ! Swisdak) since it is just a multiplicative constant.

    ! Because of sneakery, the above is not quite true.  This routine
    ! actually returns log(f) - (log(f(pm)) - 1) and the derivative,
    ! where pm is the mode of the stationary relativistic Maxwellian.
    ! Doing so allows the use of this function in multiple places
    ! rather than defining multiple copies that only differ in the
    ! details.

    Real(kind=drk), Intent(In) :: p_in
    Real(kind=drk), Intent(Out) :: func,deriv

    func = 2*log(p_in/pm) - A*(p_in**2-pm**2)/(sqrt(1+p_in**2)+sqrt(1+pm**2)) + 1
    deriv = 2/p_in - A*p_in/sqrt(1+p_in**2)

    return
  End Subroutine piso

  Subroutine ppar(p_in,func,deriv)
    Implicit None

  ! See the comments for piso.  This returns the analogous results for
  ! the parallel momentum in the drifting Maxwellian case.

    Real(kind=drk), Intent(In) :: p_in
    Real(kind=drk), Intent(Out) :: func,deriv
  
    func = log( (1 + Agam*sqrt(1+p_in**2)) / (1 + Agam*sqrt(1+pm**2)) ) - &
          Agam*(p_in-pm)*( (p_in+pm)/(sqrt(1+p_in**2)+sqrt(1+pm**2)) - magu) + 1
    deriv = -Agam**2*p_in / (1 + Agam*sqrt(1+p_in**2)) + Agam*magu

    return
  End Subroutine ppar

  Subroutine pperp(p_in,func,deriv)
    Implicit None

    ! See the comments for piso.  This returns the analogous results
    ! for the scaled perpendicular momentum (ps in Swisdak) in the
    ! drifting Maxwellian case.

    Real(kind=drk), Intent(In) :: p_in
    Real(kind=drk), Intent(Out) :: func,deriv
  
    func = log( p_in / pm ) - &
            Agam*gammapar*(p_in**2-pm**2)/( sqrt(1+p_in**2) + sqrt(1+pm**2) ) + 1
    deriv = 1/p_in - Agam *gammapar * p_in/sqrt(1+p_in**2)

    return
  End Subroutine pperp

End Module distribution


!------------------------------------------------------------------------------
!                     Safe Newton-Raphson root finder
!------------------------------------------------------------------------------

Function rtsafe(funcd,x1,x2,xacc)
  Implicit None

  ! Stolen from Numerical Recipes: A combination of Newton-Raphson and
  ! bisection that returns the root of a function bracketed between x1
  ! and x2.  The root, returned as the function value rtsafe, will be
  ! refined until its accuracy is known within xacc.  funcd is a
  ! user-supplied subroutine that returns both the function value and
  ! its first derivative.

  Real(kind=drk) :: rtsafe,x1,x2,xacc
  External :: funcd
  Integer, Parameter :: maxit=100
  Integer :: j
  Real(kind=drk) :: dx,dxold,f,df,fh,fl,temp,xh,xl
  
  call funcd(x1,fl,df)
  call funcd(x2,fh,df)

  if( (fl .gt. 0. .and. fh .gt. 0.) .or. (fl .lt. 0. .and. fh .lt. 0.)) then
    write(6,*) 'rtsafe: Root must be bracketed',x1,x2,fl,fh
    stop
  endif

  if (fl .eq. 0.) then 
    rtsafe = x1
    return
  else if (fh .eq. 0.) then
    rtsafe = x2
    return
  else if (fl .lt. 0.) then
    xl = x1
    xh = x2
  else
    xl = x2
    xh = x1
  endif

  rtsafe = 0.5*(x1+x2)
  dxold = abs(x2-x1)
  dx = dxold
  call funcd(rtsafe,f,df)

  do j = 1,maxit
    ! Bisect if Newton goes out of range or the root does not converge
    ! fast enough.
    if ( ((rtsafe-xh)*df -f)*((rtsafe - xl)*df - f) .ge. 0. .or. &
       abs(2.*f) .gt. abs(dxold*df) ) then
       dxold = dx
       dx = 0.5*(xh-xl)
       rtsafe = xl+dx
! write(6,*) 'bi',j,rtsafe
       if (xl .eq. rtsafe) return
    else
      dxold = dx
      dx = f/df
      temp = rtsafe
      rtsafe = rtsafe - dx
! write(6,*) 'nr',j,rtsafe
      if (temp .eq. rtsafe) return
    endif
    if (abs(dx) .lt. xacc) return
    call funcd(rtsafe,f,df)
    if (f .lt. 0.) then
      xl = rtsafe
    else
      xh = rtsafe
    endif
  enddo
  write(6,*) 'rtsafe exceeded maximum iterations; xlo,xhi,root',x1,x2,rtsafe
  stop
End Function rtsafe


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

! Later note: Certain combination of n(xyz)/pe(xyz)/l(xyz) can cause
! problems because (I think) the binary representation can produce
! round-off errors when q-spacing(q) is not sufficiently removed from
! the boundary.  This can be easily fixed here by multiplying the
! spacing calls by, say, 2, but the same problem will likely pop up in
! redistribute later.  A larger fix is probably needed to completely
! eliminate the issue.

  if (my_pex == pex-1 .and. x .ge. lx) then
!    write(6,*) myproc,'location: Particle moved from x=',x
    x = lx - spacing(real(lx,prk))
  endif
  if (my_pey == pey-1 .and. y .ge. ly) then
!    write(6,*) myproc,'location: Particle moved from y=',y
    y = ly - spacing(real(ly,prk))
  endif
  if (my_pez == pez-1 .and. z .ge. lz) then
!     write(6,*) myproc,'location: Particle moved from z=',z
    z = lz - spacing(real(lz,prk))
  endif

!  x=mod(x,real(lx,prk)); y=mod(y,real(ly,prk)); z=mod(z,real(lz,prk))

End Subroutine location

!------------------------------------------------------------------------------
!                     summation of velocities
!------------------------------------------------------------------------------

Subroutine veloadd(ux,uy,uz,vx,vy,vz)
! add velocity v relativistically / nonrelativistically  correct to vector u
! u is the rv velocity and v is the drift to be added.
  Use pe_env
  Implicit None
  Real(kind=prk) :: ux,uy,uz
  Real(kind=drk) :: vx,vy,vz,uxp,uyp,uzp,igamma,tmp

#ifdef relativistic
  if (vx**2+vy**2+vz**2 == 0) return
! check whether v or u is smaller than c; if so, fail.
! MS: If v equals or exceeds c, fail (but print a warning
! message).
  if ((vx**2+vy**2+vz**2) .ge. c_2) then
    write(6,*) 'PE ',myproc,' *** veloadd: velocity exceeds speed of light' 
    write(6,*) 'PE ',myproc,' vx,vy,vz:',vx,vy,vz 
! MS: Calling flush after every instance may have been the cause of some bad
! crashes on franklin.  Comment this out to let the computer take care
! of unloading the buffer when it wants.
!    call flush(6)
    stop
  endif
 ! MS: If v equals or exceeds c, just fail (but print a warning
! message).
  if ((ux**2+uy**2+uz**2) .ge. c_2) then
    write(6,*) 'PE ',myproc,' *** veloadd: velocity exceeds speed of light' 
    write(6,*) 'PE ',myproc,' ux,uy,uz:',ux,uy,uz 
    stop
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

! Set the charge bit (the leftmost) to be negative if necessary.
  if (speciesmult .lt. 0) then
    rv%tag(1:np) = ibset(rv%tag(1:np),63)
  endif 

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
    rv%tag(i) = rv%tag(i) + i + totalpart(myproc-1)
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

!------------------------------------------------------------------------------
!                          kappa velocity distribution
!------------------------------------------------------------------------------

Module kappa
  Implicit None

Contains
  Subroutine kappavel(t,m,kappa,ux,uy,uz,vx,vy,vz)

! Return a random velocity vector for particle with mass m,
! temperature t, and drift ux, uy, uz drawn from a kappa distribution
! with index kappa.

! The distribution function is not relativistically correct, but this
! code ensures that the total velocity does not exceed c.  Hence, the
! results do not agree with the theoretical distribution as v
! approaches c.

! Method based on the relation between a kappa distribution and the
! Student t distribution desribed in Abdul and Mace,
! Comp. Phys. Comm., 185, 2383-2386, (2014).  However, that paper only
! gives result for a 1-D distribution.  To get a 3-D version, one
! needs to do a little more work.  See notes from Swisdak.
    Use pe_env
    Implicit None

    Real(kind=drk), Intent(In) :: t,m,kappa,ux,uy,uz
    Real(kind=prk), Intent(Out) :: vx,vy,vz
    Real(kind=prk) :: rand_num
    Real(kind=drk), Parameter :: twopi = 6.283185307
    Real(kind=drk) :: nu,a1,a2,b,vthsq
    Logical :: reject

    if (kappa .le. 1.5) then
      write(6,*) 'kappa must be greater than 1.5. kappa=',kappa
      stop
    endif

    vthsq = 2*t/m

    reject = .true.
    do while (reject)
      nu = 2*kappa - 1
      a1 = rand_num()
      a2 = rand_num()
      b = sqrt(nu*(a1**(-2/nu)-1))*cos(twopi*a2)
      vx = b*sqrt( vthsq*(kappa-1.5)/(2*kappa - 1.) )

      nu = 2*kappa
      a1 = rand_num()
      a2 = rand_num()
      b = sqrt(nu*(a1**(-2/nu)-1))*cos(twopi*a2)
      vy = b*sqrt( vthsq/(2*kappa)*((kappa-1.5) + vx**2/vthsq) )

      nu = 2*kappa + 1
      a1 = rand_num()
      a2 = rand_num()
      b = sqrt(nu*(a1**(-2/nu)-1))*cos(twopi*a2)
      vz = b*sqrt( vthsq/(2*kappa + 1.)*((kappa-1.5)+(vx**2+vy**2)/vthsq) )

      vx = vx + ux
      vy = vy + uy
      vz = vz + uz
       
      if ( (vx**2+vy**2+vz**2) .lt. c_2) reject=.false.
    enddo

    return
  End Subroutine kappavel


!------------------------------------------------------------------------------
!                          kappa velocity distribution                         
!------------------------------------------------------------------------------

  Subroutine kappavel2(tx,ty,tz,m,kappa,ux,uy,uz,vx,vy,vz)

! Return a random velocity vector for particle with mass m,
! temperature components tx, ty, tz, and drift ux, uy, uz drawn from a
! kappa distribution with index kappa.  Only difference from kappavel
! is multiple components of temperature.

! The distribution function is not relativistically correct, but this
! code ensures that the total velocity does not exceed c.  Hence, the
! results do not agree with the theoretical distribution as v
! approaches c.

! Method based on the relation between a kappa distribution and the
! Student t distribution desribed in Abdul and Mace,
! Comp. Phys. Comm., 185, 2383-2386, (2014).  However, that paper only
! gives result for a 1-D distribution.  To get a 3-D version, one
! needs to do a little more work.  See notes from Swisdak.
    Use pe_env
    Implicit None

    Real(kind=drk), Intent(In) :: tx,ty,tz,m,kappa,ux,uy,uz
    Real(kind=prk), Intent(Out) :: vx,vy,vz
    Real(kind=prk) :: rand_num
    Real(kind=drk), Parameter :: twopi = 6.283185307
    Real(kind=drk) :: nu,a1,a2,b,vxthsq, vythsq, vzthsq
    Logical :: reject

    if (kappa .le. 1.5) then
      write(6,*) 'kappa must be greater than 1.5.'
      stop
    endif

    vxthsq = 2*tx/m
    vythsq = 2*ty/m
    vzthsq = 2*tz/m
    reject = .true.

    do while (reject)
      nu = 2*kappa - 1.
      a1 = rand_num()
      a2 = rand_num()
      b = sqrt(nu*(a1**(-2/nu)-1))*cos(twopi*a2)
      vx = b*sqrt( vxthsq/(2*kappa - 1.)*(kappa-1.5) )

      nu = 2*kappa
      a1 = rand_num()
      a2 = rand_num()
      b = sqrt(nu*(a1**(-2/nu)-1))*cos(twopi*a2)
      vy = b*sqrt( vythsq/(2*kappa)*((kappa-1.5) + vx**2/vxthsq) )

      nu = 2*kappa + 1.
      a1 = rand_num()
      a2 = rand_num()
      b = sqrt(nu*(a1**(-2/nu)-1))*cos(twopi*a2)
      vz = b*sqrt( vzthsq/(2*kappa + 1.)*((kappa-1.5)+ vx**2/vxthsq + vy**2/vythsq) )

      vx = vx + ux
      vy = vy + uy
      vz = vz + uz

      if ( (vx**2+vy**2+vz**2) .lt. c_2) reject=.false.
    enddo

    return
  End Subroutine kappavel2


  Function gammagen(k,lambda)
    Implicit None

! Calculate variates from a gamma distribution with arbitrary k>1.
! Originally seen in Zenitani and Nakano (2022) but the actual method
! comes from Marsaglia and Tsang (2000).
    Real(kind=drk) :: k,lambda,d,c,v,x,gaussian,gammagen
    Real(kind=prk) :: u,rand_num

    if (k .le. 1.) then
      write(6,*) 'k must be >1 in gammagen. k=',k
      stop
    endif

    d = k - 1./3
    c = 1/sqrt(9*d)

    do
      u = rand_num()
      do
        x= gaussian()
        v = 1+c*x
        if (v .gt. 0.) exit
      enddo

      v = v**3
      if ((1-0.0331d0*x**4) .gt. u .or. (0.5*x**2+d*(1-v+log(v))) .gt. log(u)) exit
    enddo

    gammagen = lambda*d*v
  End Function gammagen


  Function gammln(xx)
    Implicit None
!  gammln returns the natural logarithm of Gamma(xx).  From
!  Section 6.1, p 207 of Numerical Recipes in Fortran, 2nd ed.
!  xx > 0
    Real(kind=drk) :: gammln,xx
    Integer :: j
    Real(kind=drk) :: ser,stp,tmp,x,y,cof(6)
    SAVE :: cof,stp
    DATA cof,stp/76.18009172947146e0,-86.50532032941677e0, &
      24.01409824083091e0,-1.231739572450155e0,.1208650973866179e-2, &
      -.5395239384953e-5,2.5066282746310005e0/

    x=xx
    y=x
    tmp=x+5.5e0
    tmp=(x+0.5e0)*log(tmp)-tmp
    ser=1.000000000190015e0
    do j= 1, 6
      y=y+1.e0
      ser=ser+cof(j)/y
    enddo
    gammln=tmp+log(stp*ser/x)
    return
  End function gammln


  Subroutine relkappa(t,m,kappa,vx,vy,vz)
    Implicit None

! Return a random velocity vector for particle with mass m and
! temperature t, drawn from a relativistic kappa distribution with
! index kappa.  No drift at the moment.

! Method taken from Zenitani and Nakano (2022).

    Real(kind=drk), Intent(In) :: t,m,kappa
    Real(kind=drk), Parameter :: a = 0.56, b = 0.35, R0 = 0.95, &
         pi2=6.2831853
    Real(kind=drk) :: t_norm
    Real(kind=drk) :: w3,w4,w5,w6,pow4,pow5,pow6,S,pi3,pi4,pi5
    Real(kind=drk) :: x3,x4,x,R,mod_momentum,mod_vel
    Real(kind=prk) :: rand_num,x1,x2
    Real(kind=prk), Intent(Out) :: vx,vy,vz
    Integer :: i

    if (kappa .le. 3.) then
      write(6,*) 'kappa must be >3 in relkappa. kappa=',kappa
      stop
    endif

    t_norm = t/(m*real(c_2,drk))

    w3 = sqrt(2*pi2)/2
    w4 = a *                 sqrt(kappa*t_norm)
    w5 = 3*b*sqrt(2*pi2)/4 * (kappa*t_norm)
    w6 = 2 *                 (kappa*t_norm)**1.5

    pow4 = exp(gammln(kappa-1.) -gammln(kappa-0.5))
    pow5 = exp(gammln(kappa-1.5)-gammln(kappa-0.5))
    pow6 = exp(gammln(kappa-2.) -gammln(kappa-0.5))

    S = w3 + w4*pow4 + w5*pow5 + w6*pow6

    pi3 = w3/S; pi4 = w4*pow4/S; pi5 = w5*pow5/S

    do
      x1 = rand_num()
      x2 = rand_num()
      if (x1 .lt. pi3) then
         i = 3
      else if (x1 .lt. (pi3+pi4)) then
         i = 4
      else if (x1 .lt. (pi3+pi4+pi5)) then
         i = 5
      else
         i = 6
      endif

      x3 = gammagen(0.5d0*i,real(1,drk))
      x4 = gammagen(kappa + 1 - 0.5d0*i,real(1,drk))

      x = kappa*t_norm*x3/x4

      R = (1+x)*sqrt(2+x)/(sqrt(2.d0) + a*sqrt(x) + b*x*sqrt(2.d0) + x**1.5)
      if (x2 .lt. R0 .or. x2 .lt. R) exit
    enddo

    mod_momentum = sqrt(x*(x+2))
    mod_vel = (mod_momentum / sqrt(1+mod_momentum**2))*sqrt(c_2)

    call unisph(mod_vel,vx,vy,vz)

    return
  End Subroutine relkappa

End Module kappa
