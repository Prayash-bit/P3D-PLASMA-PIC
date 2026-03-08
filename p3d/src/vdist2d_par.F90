!******************************************************************************
!               3D particle code: 2-D velocity distribution
!                           Andreas Zeiler, 1999
!
!                        LATEST CHANGE: Nov 20, 2009
!
!******************************************************************************

#include "param"
! These values are hard-coded here (bad coder) and represent the number of bins
! in velocity and configuration space for the various distribution functions.
! At some point this should be moved to the script.
#define vbin 500
#define xbin 1000
#define ybin 1000
#define zbin 1000

Module channels
  Implicit  None
  Integer, Dimension(nchannels) :: unit
  Real(kind=drk) :: xmin,xmax,ymin,ymax,zmin,zmax
End Module channels

!------------------------------------------------------------------------------

Program vdist2d_par
  Use pe_env
  Use channels
  Implicit None
  Character*16 :: filename, argbuf
  Integer :: count,nn1,nn2,n3,n4,n5,ch,i,j
  Real(kind=drk), Dimension(-vbin:vbin,-vbin:vbin) :: vixy,viyz,vixz
  Real(kind=drk), Dimension(-vbin:vbin,-vbin:vbin) :: vexy,veyz,vexz
  Real(kind=drk), Dimension(0:xbin,-vbin:vbin) :: xvxi,xvxe
  Real(kind=drk), Dimension(0:ybin,-vbin:vbin) :: yvyi,yvye
  Real(kind=drk), Dimension(0:zbin,-vbin:vbin) :: zvzi,zvze
  Real(kind=drk) :: t,vmaxe,vmaxi,n_avg
  Integer :: massi,masse,chargei,chargee,weighti,weighte
  
  Integer :: mpi_err,loopcount,ch1,y,z,py,pz
  Real(kind=drk), Dimension(-vbin:vbin,-vbin:vbin) :: sumvixy,sumviyz,sumvixz
  Real(kind=drk), Dimension(-vbin:vbin,-vbin:vbin) :: sumvexy,sumveyz,sumvexz
  Real(kind=drk), Dimension(0:xbin ,-vbin:vbin) :: sumxvxi,sumxvxe
  Real(kind=drk), Dimension(0:ybin,-vbin:vbin) :: sumyvyi,sumyvye
  Real(kind=drk), Dimension(0:zbin,-vbin:vbin) :: sumzvzi,sumzvze
  Real(kind=drk) :: tot

  call init_pe_env()

! read filenumber, vmax and subvolume
  call our_getarg(1,argbuf)
  if (argbuf == ' ') then
    write(6,*) '***** vdist2d_par: missing number of input file *****'
    stop
  endif
  read(argbuf,*) count
  vmaxi=1.; vmaxe=1.; xmin=0.; xmax=1.; ymin=0.; ymax=1.; zmin=0.; zmax=1.
! vmaxe has no meaning in hybrid code, read anyway to keep interface compatible
  call our_getarg(2,argbuf); if (argbuf.ne.' ') read(argbuf,*) vmaxi
  call our_getarg(3,argbuf); if (argbuf.ne.' ') read(argbuf,*) vmaxe
  call our_getarg(4,argbuf); if (argbuf.ne.' ') read(argbuf,*) xmin
  call our_getarg(5,argbuf); if (argbuf.ne.' ') read(argbuf,*) xmax
  call our_getarg(6,argbuf); if (argbuf.ne.' ') read(argbuf,*) ymin
  call our_getarg(7,argbuf); if (argbuf.ne.' ') read(argbuf,*) ymax
  call our_getarg(8,argbuf); if (argbuf.ne.' ') read(argbuf,*) zmin
  call our_getarg(9,argbuf); if (argbuf.ne.' ') read(argbuf,*) zmax
  call our_getarg(10,argbuf); if (argbuf.ne.' ') read(argbuf,*) massi
  call our_getarg(11,argbuf); if (argbuf.ne.' ') read(argbuf,*) masse
  call our_getarg(12,argbuf); if (argbuf.ne.' ') read(argbuf,*) chargei
  call our_getarg(13,argbuf); if (argbuf.ne.' ') read(argbuf,*) chargee
  call our_getarg(14,argbuf); if (argbuf.ne.' ') read(argbuf,*) weighti
  call our_getarg(15,argbuf); if (argbuf.ne.' ') read(argbuf,*) weighte

  if (myproc == 0) then
    write(filename,"(a,'-xxx.',i3.3)") head, count
    write(6,*) 'input from ', filename
    write(6,*) 'diagnosed volume:'
    write(6,*) '    ',xmin,'<= x/lx <=',xmax
    write(6,*) '    ',ymin,'<= y/ly <=',ymax
    write(6,*) '    ',zmin,'<= z/lz <=',zmax
#ifndef hybrid
    write(6,*) 'vmax_i/c:',vmaxi
    write(6,*) 'vmax_e/c:',vmaxe
#else
    write(6,*) 'vmax_i:',vmaxi
#endif
    write(6,*) '# of bins in x:',xbin
    write(6,*) '# of bins in y:',ybin
    write(6,*) '# of bins in z:',zbin
    write(6,*) '(xmax-xmin)*lx:',(xmax-xmin)*lx
    write(6,*) '(ymax-ymin)*ly:',(ymax-ymin)*ly
    write(6,*) '(zmax-zmin)*lz:',(zmax-zmin)*lz
    write(6,*) ' xmin*lx:',xmin*lx
    write(6,*) ' ymin*ly:',ymin*ly
    write(6,*) ' zmin*lz:',zmin*lz
    write(6,*) 'massi:',massi
    write(6,*) 'chargei:',chargei
    write(6,*) 'weighti:',weighti
    write(6,*) 'masse:',masse
    write(6,*) 'chargee:',chargee
    write(6,*) 'weighte:',weighte
  endif

#ifndef hybrid
  vmaxi=vmaxi*sqrt(c_2); vmaxe=vmaxe*sqrt(c_2)
#else
  vmaxi=vmaxi*sqrt(c_2)
#endif

  sumvixy = 0.; sumviyz = 0.; sumvixz = 0.; sumvexy = 0.
  sumveyz = 0.; sumvexz = 0.
  sumxvxi = 0.; sumyvyi = 0.; sumzvzi = 0.; sumxvxe = 0.
  sumyvye = 0.; sumzvze = 0.
  do loopcount = 1,ceiling(nchannels*1./nprocs)
    ch = (myproc+1) + (loopcount-1)*nprocs
    if (ch .gt. nchannels) exit
    unit(ch)=30+ch
    write(filename,"(a,'-',i3.3,'.',i3.3)") head, ch, count
    open(unit=unit(ch),file=filename,action='read',form='unformatted')
    read(unit(ch)) t,n_avg,nn1,nn2,n3,n4,n5
    if (nn1 .ne. nx*pex  .or. nn2 .ne. ny*pey .or. n3 .ne. nz*pez &
                       .or. n4 .ne. bufsize .or. n5 .ne. nchannels) then
      write(6,*) '***** vdist2d_par: input-file incompatible *****'
      write(6,*) nn1,nx,pex,nn2,ny,pey,n3,nz,pez,n4,bufsize,n5,nchannels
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
    call diagparticles(vixy,viyz,vixz,vmaxi,xvxi,yvyi,zvzi,massi,chargei,weighti,ch)
    sumvixy = sumvixy+vixy; sumviyz = sumviyz+viyz
    sumvixz = sumvixz+vixz
    sumxvxi = sumxvxi+xvxi; sumyvyi = sumyvyi+yvyi
    sumzvzi = sumzvzi+zvzi
#ifndef hybrid
! read and diagnose electrons
    call diagparticles(vexy,veyz,vexz,vmaxe,xvxe,yvye,zvze,masse,chargee,weighte,ch)
    sumvexy = sumvexy+vexy; sumveyz = sumveyz+veyz
    sumvexz = sumvexz+vexz
    sumxvxe = sumxvxe+xvxe; sumyvye = sumyvye+yvye
    sumzvze = sumzvze+zvze
#endif
    close(unit(ch))
  enddo

! Combine data. Note that I get tricky here by reusing vixy, viyz,  etc.
! Here they become the _result_ of summing sumvixy over all processors.
  call MPI_Allreduce(sumvixy,vixy,(2*vbin+1)**2,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumvexy,vexy,(2*vbin+1)**2,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumviyz,viyz,(2*vbin+1)**2,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumveyz,veyz,(2*vbin+1)**2,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumvixz,vixz,(2*vbin+1)**2,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumvexz,vexz,(2*vbin+1)**2,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumxvxi,xvxi,(2*vbin+1)*(xbin+1),mpi_drk,MPI_SUM,&
	MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumxvxe,xvxe,(2*vbin+1)*(xbin+1),mpi_drk,MPI_SUM,&
	MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumyvyi,yvyi,(2*vbin+1)*(ybin+1),mpi_drk,MPI_SUM,&
	MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumyvye,yvye,(2*vbin+1)*(ybin+1),mpi_drk,MPI_SUM,&
	MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumzvzi,zvzi,(2*vbin+1)*(zbin+1),mpi_drk,MPI_SUM,&
	MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumzvze,zvze,(2*vbin+1)*(zbin+1),mpi_drk,MPI_SUM,&
	MPI_COMM_WORLD,mpi_err)  

! Normalize distribution functions
  if(myproc == 0) then
! MS: Old version had normalization of any component equal to 
! vbin/vmax = vbin/sqrt(c^2).  Changed to make it 1.
    tot=0.; do i=-vbin,vbin; do j=-vbin,vbin
      tot=tot+vixy(i,j)
    enddo; enddo
    if (tot .ne. 0) then
      vixy(:,:)=vixy(:,:)/tot
    endif
    tot=0.; do i=-vbin,vbin; do j=-vbin,vbin
       tot=tot+viyz(i,j)
    enddo; enddo
    if (tot .ne. 0) then
      viyz(:,:)=viyz(:,:)/tot
    endif
    tot=0.; do i=-vbin,vbin; do j=-vbin,vbin
      tot=tot+vixz(i,j)
    enddo; enddo
    if (tot .ne. 0) then
      vixz(:,:)=vixz(:,:)/tot
    endif

    tot=0.; do i=-vbin,vbin; do j=-vbin,vbin
      tot=tot+vexy(i,j)
    enddo; enddo
    if (tot .ne. 0) then
      vexy(:,:)=vexy(:,:)/tot
    endif
    tot=0.; do i=-vbin,vbin; do j=-vbin,vbin
      tot=tot+veyz(i,j)
    enddo; enddo
    if (tot .ne. 0) then
      veyz(:,:)=veyz(:,:)/tot
    endif
    tot=0.; do i=-vbin,vbin; do j=-vbin,vbin
      tot=tot+vexz(i,j)
    enddo; enddo
    if (tot .ne. 0) then
      vexz(:,:)=vexz(:,:)/tot
    endif


! Normalize position-velocity distribution functions
  tot=0.; do  i=0,xbin ; do j=-vbin,vbin
     tot=tot+xvxi(i,j)
   enddo; enddo
   if (tot .ne. 0) then
     xvxi(:,:)=xvxi(:,:)/tot
   endif
   tot=0.; do  i=0,ybin; do j=-vbin,vbin
     tot=tot+yvyi(i,j)
   enddo; enddo
   if (tot .ne. 0) then
     yvyi(:,:)=yvyi(:,:)/tot
   endif
  tot=0.; do  i=0,zbin; do j=-vbin,vbin
     tot=tot+zvzi(i,j)
   enddo; enddo
   if (tot .ne. 0) then
     zvzi(:,:)=zvzi(:,:)/tot
   endif

  tot=0.; do  i=0,xbin ; do j=-vbin,vbin
     tot=tot+xvxe(i,j)
   enddo; enddo
   if (tot .ne. 0) then
     xvxe(:,:)=xvxe(:,:)/tot
   endif
   tot=0.; do  i=0,ybin; do j=-vbin,vbin
     tot=tot+yvye(i,j)
   enddo; enddo
   if (tot .ne. 0) then
     yvye(:,:)=yvye(:,:)/tot
   endif
  tot=0.; do  i=0,zbin; do j=-vbin,vbin
     tot=tot+zvze(i,j)
   enddo; enddo
   if (tot .ne. 0) then
     zvze(:,:)=zvze(:,:)/tot
   endif


! write distribution
    write(filename,"('vdixy.',i3.3)") count
    open(unit=20,file=filename,action='write')
    write(filename,"('vdiyz.',i3.3)") count
    open(unit=21,file=filename,action='write')
    write(filename,"('vdixz.',i3.3)") count
    open(unit=22,file=filename,action='write')
    do j=-vbin,vbin; do i=-vbin,vbin
      write(20,*) vixy(i,j); write(21,*) viyz(i,j); write(22,*) vixz(i,j)
    enddo; enddo
    close(20); close(21); close(22)
#ifndef hybrid
    write(filename,"('vdexy.',i3.3)") count
    open(unit=20,file=filename,action='write')
    write(filename,"('vdeyz.',i3.3)") count
    open(unit=21,file=filename,action='write')
    write(filename,"('vdexz.',i3.3)") count
    open(unit=22,file=filename,action='write')
    do j=-vbin,vbin; do i=-vbin,vbin
      write(20,*) vexy(i,j); write(21,*) veyz(i,j); write(22,*) vexz(i,j)
    enddo; enddo
    close(20); close(21); close(22)
#endif

! write position-velocity distribution
    write(filename,"('xvxdi.',i3.3)") count
    open(unit=20,file=filename,action='write')
    write(filename,"('yvydi.',i3.3)") count
    open(unit=21,file=filename,action='write')
    write(filename,"('zvzdi.',i3.3)") count
    open(unit=22,file=filename,action='write')
    do j=-vbin,vbin; do i=0,xbin 
      write(20,*) xvxi(i,j)
    enddo; enddo
    do j=-vbin,vbin; do i=0,ybin
      write(21,*) yvyi(i,j) 
    enddo; enddo
    do j=-vbin,vbin; do i=0,zbin
      write(22,*) zvzi(i,j)
    enddo; enddo
    close(20); close(21); close(22)
#ifndef hybrid
    write(filename,"('xvxde.',i3.3)") count
    open(unit=20,file=filename,action='write')
    write(filename,"('yvyde.',i3.3)") count
    open(unit=21,file=filename,action='write')
    write(filename,"('zvzde.',i3.3)") count
    open(unit=22,file=filename,action='write')
    do j=-vbin,vbin; do i=0,xbin 
      write(20,*) xvxe(i,j)
    enddo; enddo
    do j=-vbin,vbin; do i=0,ybin
      write(21,*) yvye(i,j) 
    enddo; enddo
    do j=-vbin,vbin; do i=0,zbin
      write(22,*) zvze(i,j)
    enddo; enddo
    close(20); close(21); close(22)
#endif
  endif

  call MPI_Finalize(mpi_err)
End Program vdist2d_par

!------------------------------------------------------------------------------

Subroutine skipfield(ch)
  Use channels
  Implicit None
  Integer :: ch,fields
  Real(kind=drk), Dimension(1:nx*pex) :: tmp

! read E and B fields from original files and discard them (no use here)
! This parallel version is different than original serial version.  Several
! do loops have been moved to the main code.
#ifndef hybrid
  do fields=1,6
#else
  do fields=1,4
#endif
      read (unit(ch)) tmp
  enddo
  return
End Subroutine skipfield

!------------------------------------------------------------------------------

!------------------------------------------------------------------------------

Subroutine diagparticles(vxy,vyz,vxz,vmax,xvx,yvy,zvz,mass,charge,weight,inchannel)
  Use channels
  Implicit None
  Real(kind=drk), Dimension(-vbin:vbin,-vbin:vbin) :: vxy,vyz,vxz
  Real(kind=drk), Dimension(0:xbin ,-vbin:vbin) :: xvx
  Real(kind=drk), Dimension(0:ybin,-vbin:vbin) :: yvy
  Real(kind=drk), Dimension(0:zbin,-vbin:vbin) :: zvz
  
  ! Modified to use allocatable arrays instead of static arrays
  Type dertyperv
    Real(kind=prk), Allocatable, Dimension(:,:) :: inf
    Integer(kind=8), Allocatable, Dimension(:) :: tag
  End type dertyperv
  
  Type(dertyperv) :: rv
  
  Type bufftype
    Real(kind=prk), Dimension(6,bufsize) :: inf
    Integer(kind=8), Dimension(bufsize) :: tag
  End type bufftype
  
  Type(bufftype) :: buffer
  Real(kind=drk) :: vmax,tot,xlen,ylen,zlen
  Integer :: np,ppe,pos,n_pes_in,ch,i,j,binx,biny,binz,rbinx,rbiny,rbinz
  Integer :: mass,charge,weight,massp,chargep,weightp
  Integer :: inchannel, fudge, ierr
  
  ! Allocate the arrays in rv
  Allocate(rv%inf(6,maxparticles), rv%tag(maxparticles), stat=ierr)
  if (ierr /= 0) then
    write(6,*) '***** vdist2d_par: allocation failed *****'
    stop
  endif

! define length of interest along position axes
  xlen=(xmax-xmin)*lx
  ylen=(ymax-ymin)*ly
  zlen=(zmax-zmin)*lz
 
! delete velocity bins
  do i=-vbin,vbin; do j=-vbin,vbin
    vxy(i,j)=0.; vyz(i,j)=0.; vxz(i,j)=0.
  enddo; enddo

! delete position bins
  do i=0,xbin ; do j=-vbin,vbin
    xvx(i,j)=0.
  enddo;enddo
  do i=0,ybin; do j=-vbin,vbin
    yvy(i,j)=0.
  enddo;enddo
  do i=0,zbin; do j=-vbin,vbin
    zvz(i,j)=0.
  enddo;enddo

! read number of original PEs
  read(unit(inchannel)) n_pes_in

! Need to do something a little fancy to make sure we read the correct
! amount of data from each dump file.
  fudge = 0
  if (inchannel .le. mod(n_pes_in,nchannels)) fudge = 1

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
          write(6,*) '***** vdist2d_par: particle buffer overflow *****'
          stop
        endif
    enddo
! analyse particle buffer
    do i=1,np
      if (rv%inf(1,i) .ge. xmin*lx .and. rv%inf(1,i) .le. xmax*lx .and. &
          rv%inf(2,i) .ge. ymin*ly .and. rv%inf(2,i) .le. ymax*ly .and. &
          rv%inf(3,i) .ge. zmin*lz .and. rv%inf(3,i) .le. zmax*lz) then
        binx=int(abs(rv%inf(4,i))/vmax*vbin+0.5)*sign(real(1.0,prk),rv%inf(4,i))
        biny=int(abs(rv%inf(5,i))/vmax*vbin+0.5)*sign(real(1.0,prk),rv%inf(5,i))
        binz=int(abs(rv%inf(6,i))/vmax*vbin+0.5)*sign(real(1.0,prk),rv%inf(6,i))  

! If weights are defined then perhaps refine search by weight.
! Include particles only if weight is -1 (i.e., no weight refining) or
! weight equals weightp.
#ifdef useweights
        weightp = 250-ibits(rv%tag(i),48,8)
        if (weight .eq. -1 .or. weightp .eq. weight) then
#endif
          chargep = ibits(rv%tag(i),60,3)
          massp = ibits(rv%tag(i),56,4)
          if (massp .eq. mass .and. chargep .eq. charge) then
            if (abs(binx) .le. vbin .and. abs(biny) .le. vbin) &
              vxy(binx,biny)=vxy(binx,biny)+weight
            if (abs(biny) .le. vbin .and. abs(binz) .le. vbin) &
               vyz(biny,binz)=vyz(biny,binz)+weight
            if (abs(binx) .le. vbin .and. abs(binz) .le. vbin) &
               vxz(binx,binz)=vxz(binx,binz)+weight

            rbinx=int((rv%inf(1,i)-xmin*lx)*xbin/xlen+0.5)
            rbiny=int((rv%inf(2,i)-ymin*ly)*ybin/ylen+0.5)
            rbinz=int((rv%inf(3,i)-zmin*lz)*zbin/zlen+0.5)
            if (rbinx .ge. 0 .and. rbinx .le. xbin .and. abs(binx) .le. vbin) &
                 xvx(rbinx,binx)=xvx(rbinx,binx)+weight
            if (rbiny .ge. 0 .and. rbiny .le. ybin .and. abs(biny) .le. vbin) &
                 yvy(rbiny,biny)=yvy(rbiny,biny)+weight
            if (rbinz .ge. 0 .and. rbinz .le. zbin .and. abs(binz) .le. vbin) &
                 zvz(rbinz,binz)=zvz(rbinz,binz)+weight
          endif
#ifdef useweights
        endif
#endif
      endif
    enddo
  enddo

  ! Deallocate the arrays before returning
  Deallocate(rv%inf, rv%tag)
  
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

  call getarg(num,buf)
#ifdef CRAY
  call pxfgetarg(num,buf,ilen,ierr)
#endif
#ifdef AIX
  call getarg(num,buf)
#endif
#ifdef HITACHI
  call getarg(num+1,buf)
#endif

End Subroutine our_getarg
