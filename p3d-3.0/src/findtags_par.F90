!******************************************************************************
!                   3D particle code: Identify particles
!                           Marc Swisdak, 2012
!
!                        LATEST CHANGE: December 12, 2012
!
!******************************************************************************

#include "param"

Module channels
  Implicit  None
  Integer, Dimension(nchannels) :: unit
  Real(kind=drk) :: xmin,xmax,ymin,ymax,zmin,zmax,emin
End Module channels

!------------------------------------------------------------------------------

Program findtags_par
  Use pe_env
  Use channels
  Implicit None
  Character*16 :: filename, argbuf
  Integer :: count,n1,n2,n3,n4,n5,ch,i,k,chkk,opench
  Real(kind=drk) :: t,n_avg,emini,emine

  Integer :: mpi_err,loopcount,ch1,y,z,py,pz,massi,masse,chargei,chargee
 
  call init_pe_env()

! read filenumber, vmax and subvolume
  call our_getarg(1,argbuf)
  if (argbuf == ' ') then
    write(6,*) '***** vdist_par_tag: missing number of input file *****'
    stop
  endif
  read(argbuf,*) count

! vmaxe has no meaning in hybrid code, read anyway to keep interface compatible
  call our_getarg(2,argbuf); if (argbuf.ne.' ') read(argbuf,*) xmin
  call our_getarg(3,argbuf); if (argbuf.ne.' ') read(argbuf,*) xmax
  call our_getarg(4,argbuf); if (argbuf.ne.' ') read(argbuf,*) ymin
  call our_getarg(5,argbuf); if (argbuf.ne.' ') read(argbuf,*) ymax
  call our_getarg(6,argbuf); if (argbuf.ne.' ') read(argbuf,*) zmin
  call our_getarg(7,argbuf); if (argbuf.ne.' ') read(argbuf,*) zmax
  ! KK
  call our_getarg(8,argbuf); if (argbuf .ne.' ') read(argbuf,*) emini
  call our_getarg(9,argbuf); if (argbuf .ne.' ') read(argbuf,*) massi
  call our_getarg(10,argbuf); if (argbuf .ne.' ') read(argbuf,*) chargei
  call our_getarg(11,argbuf); if (argbuf .ne.' ') read(argbuf,*) emine
  call our_getarg(12,argbuf); if (argbuf .ne.' ') read(argbuf,*) masse
  call our_getarg(13,argbuf); if (argbuf .ne.' ') read(argbuf,*) chargee
  
  call MPI_Bcast(xmin,1,mpi_drk,0,MPI_COMM_WORLD,mpi_err)
  call MPI_Bcast(xmax,1,mpi_drk,0,MPI_COMM_WORLD,mpi_err)
  call MPI_Bcast(ymin,1,mpi_drk,0,MPI_COMM_WORLD,mpi_err)
  call MPI_Bcast(ymax,1,mpi_drk,0,MPI_COMM_WORLD,mpi_err)
  call MPI_Bcast(zmin,1,mpi_drk,0,MPI_COMM_WORLD,mpi_err)
  call MPI_Bcast(zmax,1,mpi_drk,0,MPI_COMM_WORLD,mpi_err)
  call MPI_Bcast(emini,1,mpi_drk,0,mpi_comm_world,mpi_err)
  call MPI_Bcast(massi,1,mpi_int,0,mpi_comm_world,mpi_err)
  call MPI_Bcast(chargei,1,mpi_int,0,mpi_comm_world,mpi_err)
#ifndef hybrid
  call MPI_Bcast(emine,1,mpi_drk,0,mpi_comm_world,mpi_err)
  call MPI_Bcast(masse,1,mpi_int,0,mpi_comm_world,mpi_err)
  call MPI_Bcast(chargee,1,mpi_int,0,mpi_comm_world,mpi_err)
#endif

  do loopcount = 1,ceiling(nchannels*1./nprocs)
    ch = (myproc+1) + (loopcount-1)*nprocs
    if (ch .gt. nchannels) exit 
    unit(ch)=30+ch  
    write(filename,"(a,'-',i3.3,'.',i3.3)") head, ch, count    
    open(unit=unit(ch),file=filename,action='read',form='unformatted')  
    read(unit(ch)) t,n_avg,n1,n2,n3,n4,n5
    if (n1 .ne. nx*pex .or. n2 .ne. ny*pey .or. n3 .ne. nz*pez &
                     .or. n4 .ne. bufsize .or. n5 .ne. nchannels) then
      write(6,*) '***** vdist_par: input-file incompatible *****'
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
    call diagparticles(ch,emini,massi,chargei)
#ifndef hybrid
! read and diagnose electrons
    call diagparticles(ch,emine,masse,chargee)
#endif
    close(chkk)
    close(unit(ch))
  enddo

  call MPI_Finalize(mpi_err)
End Program findtags_par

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

Subroutine diagparticles(inchannel,elow,mass,charge)
  Use channels
  Use pe_env
  Implicit None
  
  Type dty1
    Real(kind=prk), Dimension(6,maxparticles) :: inf
    Integer(kind=drk), Dimension(maxparticles) :: tag
  end type dty1
  Type(dty1) :: rv

  Type dty
    Real(kind=prk), Dimension(6,bufsize) :: inf
    Integer(kind=drk), Dimension(bufsize) :: tag
  End Type dty
  Type(dty) :: buffer
  
  Real(kind=drk) :: elow
  Integer :: np,pos,n_pes_in,ch,i,j,bin,chkk,opench, mass,charge,massp,chargep
  Real(kind=drk) :: kin_en,vbyc_sq,gamma
  Integer :: inchannel,fudge

! KK
  chkk=opench(myproc)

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
    ! KK
      read(unit(inchannel)) buffer%inf
      read(unit(inchannel)) buffer%tag
      rv%inf(:,pos+1:pos+bufsize) = buffer%inf(:,:)
      rv%tag(pos+1:pos+bufsize)=buffer%tag(:)
      pos=pos+bufsize
        if (pos+bufsize .gt. maxparticles) then
          write(6,*) '***** vdist_par: particle buffer overflow *****'
          stop
        endif
    enddo
! analyse particle buffer
    do i=1,np
      if (rv%inf(1,i) .ge. xmin*lx .and. rv%inf(1,i) .le. xmax*lx .and. &
          rv%inf(2,i) .ge. ymin*ly .and. rv%inf(2,i) .le. ymax*ly .and. &
          rv%inf(3,i) .ge. zmin*lz .and. rv%inf(3,i) .le. zmax*lz) then

! MS: Mass (for case with different species) is added below.
        vbyc_sq = (rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2
#ifdef relativistic
        if (vbyc_sq .ge. 1) write(6,*) 'Problem:',rv%inf(1:6,i)
        gamma = 1./sqrt(1.-vbyc_sq)
        kin_en = gamma**2*vbyc_sq/(gamma+1)
#else
        kin_en = vbyc_sq/2.
#endif
	if (kin_en .gt. elow) then
	  if (rv%tag(i) .gt. 0) then
 	    massp=ishft(rv%tag(i),-56)
	    chargep=ishft(ishft(rv%tag(i),8),-56)
	  else
	    rv%tag(i)=-1*rv%tag(i)
	    massp=ishft(rv%tag(i),-56)
	    chargep=ishft(ishft(rv%tag(i),8),-56)
	    rv%tag(i)=-1*rv%tag(i)
	  endif
! MS: Add mass contribution here.
          kin_en = kin_en * massp
	  if (massp .eq. mass .and. chargep .eq. charge) then
	    write(chkk,"(I20,2I,7G14.6)") &
  	      rv%tag(i),massp,chargep,kin_en,rv%inf(1:6,i)
	  endif
        endif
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


Function opench(proc)
  Implicit none
  Character*50 :: filename
  Integer :: opench, proc,dunit

  dunit=100+proc
  write(filename,'(A,i3)') "par_findtags",100+proc
  open(unit=dunit,file=filename,action='write')
  opench=dunit
  return
End Function opench
