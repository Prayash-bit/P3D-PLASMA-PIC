!******************************************************************************
!               3D particle code: 3-D velocity distribution
!                           Marc Swisdak, 2002
!
!                        LATEST CHANGE: October 7, 2022
!
!******************************************************************************

#include "param"
! These values are hard-coded here (bad coder) and represent the number of bins
! in velocity and configuration space for the various distribution functions.
! At some point this should be moved to the script.
#define vbin 100
#define xbin 200
#define ybin 200
#define zbin 200

Module channels
  Implicit  None
  Integer, Dimension(nchannels) :: unit
  Real(kind=drk) :: xmin,xmax,ymin,ymax,zmin,zmax
End Module channels

!------------------------------------------------------------------------------

Program vdist3d_par
  Use pe_env
  Use channels
  Implicit None
  Character*16 :: filename, argbuf
  Integer :: count,nn1,nn2,n3,n4,n5,ch,i,j,k
  Real(kind=drk), Dimension(-vbin:vbin,-vbin:vbin,-vbin:vbin) :: fi_xyz
  Real(kind=drk), Dimension(-vbin:vbin,-vbin:vbin,-vbin:vbin) :: fe_xyz
  Real(kind=drk) :: t,vmaxe,vmaxi,n_avg
  Integer :: massi,masse,chargei,chargee,weighti,weighte

  Integer :: mpi_err,loopcount,ch1,y,z,py,pz
  Real(kind=drk), Dimension(-vbin:vbin,-vbin:vbin,-vbin:vbin) :: sumfi_xyz
  Real(kind=drk), Dimension(-vbin:vbin,-vbin:vbin,-vbin:vbin) :: sumfe_xyz
  Real(kind=drk) :: tot
  
  call init_pe_env()

! read filenumber, vmax and subvolume
  call our_getarg(1,argbuf)
  if (argbuf == ' ') then
    write(6,*) '***** vdist3d_par: missing number of input file *****'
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

  
  if (myproc==0) then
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

  sumfi_xyz = 0.; sumfe_xyz = 0.
  do loopcount = 1,ceiling(nchannels*1./nprocs)
    ch = (myproc+1) + (loopcount-1)*nprocs
    if (ch .gt. nchannels) exit
    unit(ch)=30+ch
    write(filename,"(a,'-',i3.3,'.',i3.3)") head, ch, count
    open(unit=unit(ch),file=filename,action='read',form='unformatted')
    read(unit(ch)) t,n_avg,nn1,nn2,n3,n4,n5
    if (nn1 .ne. nx*pex  .or. nn2 .ne. ny*pey .or. n3 .ne. nz*pez &
                       .or. n4 .ne. bufsize .or. n5 .ne. nchannels) then
      write(6,*) '***** vdist3d_par: input-file incompatible *****'
      write(6,*) nn1,nx,pex,nn2,ny,pey,n3,nz,pez,n4,bufsize,n5,nchannels
      call MPI_Finalize(mpi_err)
      stop
    endif

! skip field data. More complicated than serial code: do loops have
! been moved from skipfield to here
    do pz=0,pez-1; do z=1,nz; do py=0,pey-1; do y=1,ny
      ch1=mod(pz*nz+z-1,nchannels)+1 ! New I/O Scheme
      if (ch == ch1) call skipfield(ch1)
    enddo; enddo; enddo; enddo
    
! read and diagnose ions
    call diagparticles(fi_xyz,vmaxi,massi,chargei,weighti,ch)
    sumfi_xyz = sumfi_xyz+fi_xyz

#ifndef hybrid
! read and diagnose electrons
    call diagparticles(fe_xyz,vmaxe,masse,chargee,weighte,ch)
    sumfe_xyz = sumfe_xyz+fe_xyz
#endif
    close(unit(ch))
  enddo

! Combine data. Note that I get tricky here by reusing fi_xyz and fe_xyz
! Here they become the _result_ of summing sumf... over all processors.
  call MPI_Allreduce(sumfi_xyz,fi_xyz,(2*vbin+1)**3,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumfe_xyz,fe_xyz,(2*vbin+1)**3,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)

! Normalize distribution functions
  if(myproc == 0) then
! MS: Old version had normalization of any component equal to
! vbin/vmax = vbin/sqrt(c^2).  Changed to make it 1.
    tot=0.; do i=-vbin,vbin; do j=-vbin,vbin; do k=-vbin,vbin;
      tot=tot+fi_xyz(i,j,k)
    enddo; enddo; enddo
    if (tot .ne. 0) then
      fi_xyz(:,:,:)=fi_xyz(:,:,:)/tot
    endif
   
    tot=0.; do i=-vbin,vbin; do j=-vbin,vbin; do k=-vbin,vbin;
      tot=tot+fe_xyz(i,j,k)
    enddo; enddo; enddo
    if (tot .ne. 0) then
      fe_xyz(:,:,:)=fe_xyz(:,:,:)/tot
    endif
  
! write distribution
    write(filename,"('fi_xyz.',i3.3)") count
    open(unit=20,file=filename,action='write')
    do k=-vbin,vbin; do j=-vbin,vbin; do i=-vbin,vbin
       write(20,*) fi_xyz(i,j,k)
    enddo; enddo; enddo
    close(20)
#ifndef hybrid
    write(filename,"('fe_xyz.',i3.3)") count
    open(unit=20,file=filename,action='write')
    do k=-vbin,vbin; do j=-vbin,vbin; do i=-vbin,vbin
       write(20,*) fe_xyz(i,j,k)
    enddo; enddo; enddo
    close(20)
#endif
  endif

  call MPI_Finalize(mpi_err)
End Program vdist3d_par

!------------------------------------------------------------------------------

Subroutine skipfield(ch)
  Use channels
  Implicit None
  Integer ch,fields
  Real(kind=drk), Dimension(1:nx*pex) :: tmp

! read E and B fields from original files and discard them (no use here)
! This parallel version is different than original serial version. Several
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

Subroutine diagparticles(f_xyz,vmax,mass,charge,weight,inchannel)
  Use channels
  Implicit None
  Real(kind=drk), Dimension(-vbin:vbin,-vbin:vbin,-vbin:vbin) :: f_xyz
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
  Real(kind=drk) :: vmax,tot,xlen,ylen,zlen
  Real(kind=prk) :: gamma,vxfrompx,vyfrompy,vzfrompz
  Integer :: np,ppe,pos,n_pes_in,ch,i,j,k,binx,biny,binz
  Integer :: mass,charge,weight,massp,chargep,weightp
  
  Integer :: inchannel,fudge
  
  
! define length of interest along position axes
  xlen=(xmax-xmin)*lx
  ylen=(ymax-ymin)*ly
  zlen=(zmax-zmin)*lz
  
! delete velocity bins
  do i=-vbin,vbin; do j=-vbin,vbin; do k=-vbin,vbin
    f_xyz(i,j,k)=0.
  enddo; enddo; enddo
  
! read number of original PEs
  read(unit(inchannel)) n_pes_in
  
! Need to do something a little fancy to make sure we read the correct
! amount of data from each dump file.
  fudge = 0
  if (inchannel .le. mod(n_pes_in,nchannels)) fudge = 1
  
  do j = 0, n_pes_in/nchannels - 1 + fudge
! read particle buffer of all PEs in a given dump file
    read(unit(inchannel)) np
    pos=0
    do while (pos<np)
      read(unit(inchannel)) buffer%inf
      read(unit(inchannel)) buffer%tag
      rv%inf(:,pos+1:pos+bufsize) = buffer%inf(:,:)
      rv%tag(pos+1:pos+bufsize) = buffer%tag(:)
      pos=pos+bufsize
        if (pos+bufsize .gt. maxparticles) then
          write(6,*) '***** vdist3d_par: particle buffer overflow *****'
          stop
        endif
     enddo
    
! analyse particle buffer
    do i=1,np
      if (rv%inf(1,i) .ge. xmin*lx .and. rv%inf(1,i) .le. xmax*lx .and. &
          rv%inf(2,i) .ge. ymin*ly .and. rv%inf(2,i) .le. ymax*ly .and. &
          rv%inf(3,i) .ge. zmin*lz .and. rv%inf(3,i) .le. zmax*lz) then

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

#ifdef relativistic
            gamma = sqrt(1+ (rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2)
#else
            gamma = 1.
#endif
            vxfrompx = rv%inf(4,i)/gamma
            vyfrompy = rv%inf(5,i)/gamma
            vzfrompz = rv%inf(6,i)/gamma

            binx=int(abs(vxfrompx)/vmax*vbin+0.5)*sign(real(1.0,prk),vxfrompx)
            biny=int(abs(vyfrompy)/vmax*vbin+0.5)*sign(real(1.0,prk),vyfrompy)
            binz=int(abs(vzfrompz)/vmax*vbin+0.5)*sign(real(1.0,prk),vzfrompz)

            if (abs(binx) .le. vbin .and. abs(biny) .le. vbin .and. &
                 abs(binz) .le. vbin) &
                f_xyz(binx,biny,binz)=f_xyz(binx,biny,binz)+weight

          endif

#ifdef useweights
        endif
#endif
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
