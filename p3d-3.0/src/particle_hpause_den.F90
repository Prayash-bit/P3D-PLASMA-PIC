! Having found the tags associated with all particles that start in
!  the ISM and in the heliosheath, I can now calculate the density of
!  those particles.  The output of this routine is a file ploc.* that
!  contains a 1024 x 512 (values set in expart_hpause_den) ASCII file
!  of the density at each point.  Read it into IDL with openr and go
!  from there.
!
! For some reason I was having problems loading particles.  There
!  would be vertical stripes where each successive stripe would have
!  fewer and fewer particles.  I eventually discovered that the number
!  of stripes was equal to the number of passes the processors made
!  through the dumpfiles.  (So 16 processors on 128 dumpfiles lead to
!  8 stripes).  Rather than find the problem I took the easy way and
!  just ran it with 128 processors.

!******************************************************************************
!                   3D particle code: particle locations
!                           Andreas Zeiler, 1999
!
!                        LATEST CHANGE: November 2, 2012
!
!******************************************************************************

#include "param"
#define vbin 200

Module channels
  Implicit  None
  Integer, Dimension(nchannels) :: unit
  Real(kind=drk) :: xmin,xmax,ymin,ymax,zmin,zmax
End Module channels

!------------------------------------------------------------------------------

Program particle_hpause_den
  Use pe_env
  Use channels
  Implicit None
  Character*16 :: filename, argbuf
  Integer :: count,n1,n2,n3,n4,n5,ch,i,j,totali,totale
! Hard-code these by hand.  Lert read them from input.
  Real(kind=4), Dimension(1024,512) :: density,fooden,dene,sumdeni,sumdene
  Real(kind=drk) :: t,n_avg,emin,emax

  Integer :: mpi_err,loopcount,ch1,y,z,py,pz,counter,temp,xsize,ysize
  Integer, Dimension(MPI_STATUS_SIZE) :: mpi_status

  call init_pe_env()

! read filenumber, vmax and subvolume
  call our_getarg(1,argbuf)
  if (argbuf == ' ') then
    write(6,*) '***** partloc_par: missing number of input file *****'
    stop
  endif
  read(argbuf,*) count
  emin = 0.; emax = 100.; xmin=0.; xmax=1.; ymin=0.; ymax=1.; zmin=0.; zmax=1.
  xsize = 1024; ysize = 512
! vmaxe has no meaning in hybrid code, read anyway to keep interface compatible
  call our_getarg(2,argbuf); if (argbuf.ne.' ') read(argbuf,*) xsize
  call our_getarg(3,argbuf); if (argbuf.ne.' ') read(argbuf,*) ysize

  call MPI_Bcast(xsize,1,mpi_int,0,MPI_COMM_WORLD,mpi_err)
  call MPI_Bcast(ysize,1,mpi_int,0,MPI_COMM_WORLD,mpi_err)

  density = 0.; sumdene = 0.; dene=0.; sumdeni = 0.
  do loopcount = 1,ceiling(nchannels*1./nprocs)
    ch = (myproc+1) + (loopcount-1)*nprocs
    if (ch .gt. nchannels) exit 
    unit(ch)=30+ch
    write(filename,"(a,'-',i3.3,'.',i3.3)") head, ch, count
    open(unit=unit(ch),file=filename,action='read',form='unformatted')
    read(unit(ch)) t,n_avg,n1,n2,n3,n4,n5
    if (n1 .ne. nx*pex .or. n2 .ne. ny*pey .or. n3 .ne. nz*pez &
                     .or. n4 .ne. bufsize .or. n5 .ne. nchannels) then
      write(6,*) '***** partloc_par: input-file incompatible *****'
      write(6,*) n1,nx,pex,n2,ny,pey,n3,nz,pez,n4,bufsize,n5,nchannels
      call MPI_Finalize(mpi_err)
      stop
    endif

! skip field data.  More complicated than serial code: do loops have
! been moved from skipfield to here
    do pz=0,pez-1; do z=1,nz; do py=0,pey-1; do y=1,ny
      ch1=mod(pz*nz+z-1,nchannels)+1 ! New I/O Scheme
      if (ch == ch1) call skipfield(ch1)
    enddo; enddo; enddo; enddo
    
! read and diagnose ions
    call diagparticles(sumdeni,xsize,ysize,ch)
    density = density+sumdeni    

! read and diagnose electrons
    call diagparticles(sumdene,xsize,ysize,ch)
    dene = dene + sumdene

    close(unit(ch))
  enddo

  call MPI_Allreduce(density,sumdeni,xsize*ysize,mpi_prk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(dene,sumdene,xsize*ysize,mpi_prk,MPI_SUM,MPI_COMM_WORLD,mpi_err)

  if(myproc == 0) then
    write(6,*) sumdeni
!#ifndef hybrid
 !   write(6,*)
 !   write(6,"(A)") '** Electron velocity distribution: v, vx(v), vy(v), vz(v) **'
 !   write(6,*) totale 
 !   write(6,*) locatione(:,1:totale)
 !   write(6,*) etags(1:totale)
!#endif
  endif

  call MPI_Finalize(mpi_err)
End Program particle_hpause_den

!------------------------------------------------------------------------------

Subroutine skipfield(ch)
  Use channels
  Implicit None
  Integer x,y,z,px,py,pz,ch,fields
  Real(kind=drk), Dimension(1:nx*pex) :: tmp

! read E and B fields from original files and discard them (no use here)
! This parallel version is different than original serial version.  Several
! do loops have been moved to the main code.
#ifndef hybrid
  do fields=1,6
#else
  do fields=1,4
#endif
      read(unit(ch)) tmp
  enddo
  return
End Subroutine skipfield

!------------------------------------------------------------------------------

Subroutine diagparticles(denout,xsize,ysize,inchannel)
  Use pe_env
  Use channels
  Implicit None
  Real(kind=4), Dimension(xsize,ysize) :: denout
  Type dertyperv
    Real(kind=prk), Dimension(6,maxparticles) :: inf
    Integer(kind=8), Dimension(maxparticles) :: tag
  End type dertyperv
  Type(dertyperv), Save :: rv
  Type bufftype
    Real(kind=prk), Dimension(6,bufsize) :: inf
    Integer(kind=8), Dimension(bufsize) :: tag
  End type bufftype
  Type(bufftype) :: buffer
 
  Real(kind=drk) :: vmax,tot
  Integer :: np,pos,n_pes_in,ch,i,j,bin,xsize,ysize
  Real(kind=prk) :: dx,dy,xm,xp,ym,yp

  Integer :: inchannel,fudge,foo,posx,posy

! read number of original PEs
  read(unit(inchannel)) n_pes_in

! Need to do something a little fancy to make sure we read the correct
! amount of data from each dump file.
  fudge = 0
  if (inchannel .le. mod(n_pes_in,nchannels)) fudge = 1

foo = 0
dx = 409.6/xsize
dy = 204.8/ysize
  do j = 0, n_pes_in/nchannels - 1 + fudge
! read particle buffer of all PEs in given dump file
    read(unit(inchannel)) np
    pos=0
    do while (pos<np)
      read(unit(inchannel)) buffer%inf
      read(unit(inchannel)) buffer%tag
      rv%inf(:,pos+1:pos+bufsize) = buffer%inf(:,:)
      rv%tag(pos+1:pos+bufsize) = buffer%tag(:)
      pos=pos+bufsize
        if (pos+bufsize .gt. maxparticles) then
          write(6,*) '***** partloc_par: particle buffer overflow *****'
          stop
        endif
    enddo
! analyse particle buffer

    do i=1,np
! ISM plasma: First is old boundary, second is newer.  Second is the better choice
! because it makes the top and bottom ISM plasmas look similar.
!      if(rv%tag(i) .gt. 72339069142064917 .and. rv%tag(i) .lt. 72339070557251299) then
      if(rv%tag(i) .gt. 72339069142064917 .and. rv%tag(i) .lt. 72339070608608370) then
! HS plasma
!      if(rv%tag(i) .gt. 72339070608608370 .or. rv%tag(i) .lt. 72339069130498723) then
        posx=int(rv%inf(1,i)/dx + 0.5)
        posy=int(rv%inf(2,i)/dy + 0.5)
        xm=rv%inf(1,i)/dx+0.5-posx; xp=1.-xm
        ym=rv%inf(2,i)/dy+0.5-posy; yp=1.-ym

    denout(posx  ,posy  )=denout(posx  ,posy  )+xp*yp
    denout(posx+1,posy  )=denout(posx+1,posy  )+xm*yp
    denout(posx  ,posy+1)=denout(posx  ,posy+1)+xp*ym
    denout(posx+1,posy+1)=denout(posx+1,posy+1)+xm*ym
      endif
    enddo
  enddo
  return 
End Subroutine diagparticles



Subroutine our_getarg(num,buf)

  Implicit none
  Integer num
  Character*(*) buf
#ifdef CRAY
  Integer ilen, ierr
#endif

  buf = ' '

#ifdef CRAY
  call pxfgetarg(num,buf,ilen,ierr)
#endif
#ifdef AIX
  call getarg(num,buf)
#endif
#ifdef HITACHI
  call getarg(num+1,buf)
#endif
  call getarg(num,buf)

End Subroutine our_getarg
