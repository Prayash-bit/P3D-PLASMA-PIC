!******************************************************************************
!                    3D particle code: consistency check
!                           Andreas Zeiler, 1999
!
!                      LATEST CHANGE: July 13, 2001
!
!******************************************************************************

#include "param"

#define periodic 0
#define gem_reconnection 1
#define gem_3d 2
#define klein 3

#define initgem 1

Program consistency_check
! check consistency of parameter file
  Real :: tmp1,tmp2,tmp3  
  Integer :: tmp4

#ifdef mult_species
  if (qi2 .eq. 1 .and. massi2 .eq. 1) then
    write(6,*)
    write(6,*) '*************************************************'
    write(6,*) '   qi2 and massi2 are both equal to proton       '
    write(6,*) '      values.  Unwanted double-counting          '
    write(6,*) '      in moment calculations may occur.          '
    write(6,*) '*************************************************'
    write(6,*)
  endif
#endif

#ifdef double_byte
#ifdef four_byte
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '   Both double_byte and four_byte defined in     '
  write(6,*) '     param file.  double_byte assumed to         '
  write(6,*) '       take precedence in p3d.                   '
  write(6,*) '*************************************************'
  write(6,*)
#endif
#endif

#ifdef heatfluxmovies
#ifdef relativistic
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '          heatflux calculation is not            '
  write(6,*) '           relativistically correct.             '
  write(6,*) '*************************************************'
  write(6,*)
#endif
#endif

#if (init_scheme == initgem)
#if (boundary_condition != gem_reconnection && boundary_condition != gem_3d)
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** init routine "initgem" should be combined'
  write(6,*) '    with "boundary_condition gem_reconnection"'
  write(6,*) '    or "boundary_condition gem_3d"'
  write(6,*) '*************************************************'
  write(6,*)
#endif
#endif

#if (boundary_condition == periodic)
#ifndef alt_restrict_prolong
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** for better multigrid performance you might'
  write(6,*) '    want to use the switch "alt_restrict_prolong"'
  write(6,*) '*************************************************'
  write(6,*)
#endif
#else
#ifdef alt_restrict_prolong
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** use switch "alt_restrict_prolong" only in'
  write(6,*) '    combination with "boundary_condition periodic"'
  write(6,*) '*************************************************'
  write(6,*)
#endif
#ifdef hybrid
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** hybrid code currently implemented with'
  write(6,*) '    periodic boundary conditions only'
  write(6,*) '*************************************************'
  write(6,*)
#endif
#ifdef twofluid
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** twofluid code currently implemented with'
  write(6,*) '    periodic boundary conditions only'
  write(6,*) '*************************************************'
  write(6,*)
#endif
#endif
#if (boundary_condition == gem_reconnection)
#if (nz != 1 || pez != 1)
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** boundary conditions "gem_reconnection" are'
  write(6,*) '    inconsistent in three-dimensional case'
  write(6,*) '    for 2-D run set "nz 1" and "pez 1"'
  write(6,*) '*************************************************'
  write(6,*)
#endif
#endif

  tmp1=nx*pex/lx
  tmp2=ny*pey/ly
  tmp3=nz*pez/lz
  if (tmp1/tmp2 .gt. 1.2 .or. tmp2/tmp1 .gt. 1.2) then
    write(6,*)
    write(6,*) '*************************************************'
    write(6,*) '*** resolutions in x and y differ substantially'
    write(6,*) '    presumably bad multigrid performance'
    write(6,*) '*************************************************'
    write(6,*)
  endif
  if (nz.ne.1 .or. pez.ne.1) then
    if (tmp1/tmp3 .gt. 1.2 .or. tmp3/tmp1 .gt. 1.2) then
      write(6,*)
      write(6,*) '*************************************************'
      write(6,*) '*** resolutions in x and z differ substantially'
      write(6,*) '    presumably bad multigrid performance'
      write(6,*) '*************************************************'
      write(6,*)
    endif
    if (tmp2/tmp3 .gt. 1.2 .or. tmp3/tmp2 .gt. 1.2) then
      write(6,*)
      write(6,*) '*************************************************'
      write(6,*) '*** resolutions in y and z differ substantially'
      write(6,*) '    presumably bad multigrid performance'
      write(6,*) '*************************************************'
      write(6,*)
    endif
  endif
 
#ifdef n_0
  if (n_0 .le. 1e-5) then
      write(6,*)
      write(6,*) '*************************************************'
      write(6,*) '*** to run without background density "n_0"'
      write(6,*) '    must be undefined'
      write(6,*) '*************************************************'
      write(6,*)
  endif
#endif
  tmp4=nx
  do while(mod(tmp4,2)==0)
    tmp4=tmp4/2
  enddo
  if (tmp4 .ne. 1) then
    write(6,*)
    write(6,*) '*************************************************'
    write(6,*) '*** for best multigrid performance nx should be a power of 2'
    write(6,*) '*************************************************'
    write(6,*)
  endif
  tmp4=ny
  do while(mod(tmp4,2)==0)
    tmp4=tmp4/2
  enddo
  if (tmp4 .ne. 1) then
    write(6,*)
    write(6,*) '*************************************************'
    write(6,*) '*** for best multigrid performance ny should be a power of 2'
    write(6,*) '*************************************************'
    write(6,*)
  endif
  tmp4=nz
  do while(mod(tmp4,2)==0)
    tmp4=tmp4/2
  enddo
  if (tmp4 .ne. 1) then
    write(6,*)
    write(6,*) '*************************************************'
    write(6,*) '*** nz must be a power of 2'
    write(6,*) '*************************************************'
    write(6,*)
  endif
#ifdef particle
#ifndef coarsegrid_sor
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** for better multigrid performance you might'
  write(6,*) '    want to use the switch "coarsegrid_sor"'
  write(6,*) '*************************************************'
  write(6,*)
#endif
#ifndef skip_poisson
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** for better performance you might'
  write(6,*) '    want to use the switch "skip_poisson"'
  write(6,*) '*************************************************'
  write(6,*)
#endif
#endif
#ifndef miniter
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** for safer multigrid convergence you might'
  write(6,*) '    want to use the switch "miniter"'
  write(6,*) '*************************************************'
  write(6,*)
#endif
#ifndef JACOBI
#ifndef GS_LEX
#ifndef GS_RB
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** using JACOBI smoother for multigrid (default)'
  write(6,*) '*************************************************'
  write(6,*)
#endif
#endif
#endif

#ifdef hybrid
#ifdef twofluid
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** "twofluid" and "hybrid" must not be used simultaneously'
  write(6,*) '*************************************************'
  write(6,*)
#endif
#endif

#ifdef movieout
#ifdef n_movieout
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** Both movieout and n_movieout are defined.'
  write(6,*) '*** n_movieout is assumed to take precedence.'
  write(6,*) '*************************************************'
  write(6,*)
#endif
#endif

#ifdef w0
  if (w0 .le. 1e-5) then
      write(6,*)
      write(6,*) '*************************************************'
      write(6,*) '    Small values of w0 may led to unphysical     '
      write(6,*) '                current densities.               '
      write(6,*) '*************************************************'
      write(6,*)
  endif
#endif

#ifndef USE_IO_V1
  #ifndef USE_IO_V2
      write(6,*)
      write(6,*) '*************************************************'
      write(6,*) '      No IO version defined in param file.       '
      write(6,*) ' Default is USE_IO_V1, but USE_IO_V2 is faster.  '
      write(6,*) '*************************************************'
      write(6,*)
  #endif
#endif

! MS: huge returns a large number of the same type as the input.  The
! +10 is enough to prevent reals or doubles from equaling zero.
if ( (lx+10)/huge(lx) .eq. 0 .or. (ly+10)/huge(ly) .eq. 0 &
   .or. (lz+10)/huge(lz) .eq. 0) then
      write(6,*)
      write(6,*) '*************************************************'
      write(6,*) ' lx, ly, and/or lz may be an integer (not real). '
      write(6,*) '    This will probably cause the code to crash.  '
      write(6,*) '*************************************************'
      write(6,*)
endif

#if (boundary_condition != periodic)
#ifdef qspline
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) ' qspline with non-periodic boundary conditions   '
  write(6,*) ' is not treated correctly at the boundaries.     '
  write(6,*) ' (image particles only exist one cell from edge) '
  write(6,*) '*************************************************'
  write(6,*)
#endif
#endif

#ifdef qspline
  #ifdef zspline
    write(6,*)
    write(6,*) '*************************************************'
    write(6,*) ' qspline and zspline are both defined.           '
    write(6,*) ' qspline will take precedence.                   '
    write(6,*) '*************************************************'
    write(6,*)
  #endif
#endif

if (pez .eq. 2 .and. nz .le. 2) then
   write(6,*)
   write(6,*) '*************************************************'
   write(6,*) '*** pez=2 and nz=1 or nz=2 will cause            '
   write(6,*) '*** multigrid failures.                          '
   write(6,*) '*************************************************'
   write(6,*)
endif

#if (boundary_condition != gem_reconnection && boundary_condition != gem_3d && boundary_condition != periodic && boundary_condition != klein)
  write(6,*)
  write(6,*) '*************************************************'
  write(6,*) '*** No recognizable boundary condition in param  '
  write(6,*) '*** file.  Check for typos                       '
  write(6,*) '*************************************************'
  write(6,*)
#endif

End Program consistency_check
