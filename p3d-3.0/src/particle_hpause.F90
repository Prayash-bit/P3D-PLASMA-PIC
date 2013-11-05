! Special version of particle_locate for use in the heliopause
! simulations.  Output is a massive file containing: (1) The number of
! particles; (2) Their positions; and (3) The tags of particles within
! the range given by exp3d_hpause.  Again, this can be very large is
! care is not taken in restricting the range in exp3d_hpause.  I do
! not have special software to analyze ploc.* (the output), so it just
! needs to be read into IDL by hand.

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

Program particle_locate_par
  Use pe_env
  Use channels
  Implicit None
  Character*16 :: filename, argbuf
  Integer :: count,n1,n2,n3,n4,n5,ch,i,j,totali,totale
  Real(kind=prk), Dimension(6,maxparticles) :: locationi,locatione
  Real(kind=prk), Dimension(6,maxparticles) :: barloc
  Integer(kind=8), Dimension(maxparticles) :: footags  
  Integer(kind=8), Dimension(maxparticles) :: itags,etags
  Real(kind=drk) :: t,n_avg,emin,emax

  Integer :: mpi_err,loopcount,ch1,y,z,py,pz,counter,temp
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
! vmaxe has no meaning in hybrid code, read anyway to keep interface compatible
  call our_getarg(2,argbuf); if (argbuf.ne.' ') read(argbuf,*) emin
  call our_getarg(3,argbuf); if (argbuf.ne.' ') read(argbuf,*) emax
  call our_getarg(4,argbuf); if (argbuf.ne.' ') read(argbuf,*) xmin
  call our_getarg(5,argbuf); if (argbuf.ne.' ') read(argbuf,*) xmax
  call our_getarg(6,argbuf); if (argbuf.ne.' ') read(argbuf,*) ymin
  call our_getarg(7,argbuf); if (argbuf.ne.' ') read(argbuf,*) ymax
  call our_getarg(8,argbuf); if (argbuf.ne.' ') read(argbuf,*) zmin
  call our_getarg(9,argbuf); if (argbuf.ne.' ') read(argbuf,*) zmax

  if (myproc == 0) then
    write(filename,"(a,'-xxx.',i3.3)") head, count
    write(6,*) 'input from ', filename
    write(6,*) 'diagnosed volume:'
    write(6,*) '    ',xmin,'<= x/lx <=',xmax
    write(6,*) '    ',ymin,'<= y/ly <=',ymax
    write(6,*) '    ',zmin,'<= z/lz <=',zmax
    write(6,*) 'emin/mc^2:',emin
    write(6,*) 'emax/mc^2:',emax
  endif

  totale = 0
  totali = 0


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
    call diagparticles(barloc,footags,emin,emax,ch,counter)

    if (myproc .ne. 0) then
      call MPI_Send(counter,1,mpi_int,0,967+myproc,MPI_COMM_WORLD,mpi_err)
      if (counter .ne. 0) then 
        call MPI_Send(barloc,counter*6,mpi_prk,0,1233+myproc,MPI_COMM_WORLD,mpi_err)
        call MPI_Send(footags,counter,mpi_integer8,0,1089+myproc,MPI_COMM_WORLD,mpi_err)
      endif
    endif
    if (myproc .eq. 0) then 
      if (counter .ne. 0) then
        locationi(:,totali+1:totali+1+counter) = barloc(:,1:counter)
         itags(totali+1:totali+1+counter) = footags(1:counter)
        totali = totali+counter
      endif 
      do j = 1,15 
        call MPI_Recv(temp,1,mpi_int,j,967+j,MPI_COMM_WORLD,mpi_status,mpi_err)
        if (temp .ne. 0) then 
          call MPI_Recv(barloc,temp*6,mpi_prk,j,1233+j,MPI_COMM_WORLD,mpi_status,mpi_err)
          call MPI_Recv(footags,temp,mpi_integer8,j,1089+j,MPI_COMM_WORLD,mpi_status,mpi_err)
          locationi(:,totali+1:totali+1+temp) = barloc(:,1:temp)  
          itags(totali+1:totali+1+temp) = footags(1:temp)
          totali = totali+temp
        endif
      enddo
    endif

!#ifndef hybrid
! read and diagnose electrons
!    call diagparticles(barloc,footags,emin,emax,ch,counter)
!
!    if (myproc .ne. 0) then
!      call MPI_Send(counter,1,mpi_int,0,767+myproc,MPI_COMM_WORLD,mpi_err)
!      if (counter .ne. 0) then 
!        call MPI_Send(barloc,counter*6,mpi_prk,0,1496+myproc,MPI_COMM_WORLD,mpi_err)
!        call MPI_Send(footags,counter,mpi_integer8,0,2405+myproc,MPI_COMM_WORLD,mpi_err)
!      endif
!    endif
!    if (myproc .eq. 0) then 
!      if (counter .ne. 0) then
!        locatione(:,totale+1:totale+1+counter) = barloc(:,1:counter)
!         etags(totale+1:totale+1+counter) = footags(1:counter)  
!        totale = totale+counter
!      endif 
!      do j = 1,15 
!        call MPI_Recv(temp,1,mpi_int,j,767+j,MPI_COMM_WORLD,mpi_status,mpi_err)
!        if (temp .ne. 0) then 
!          call MPI_Recv(barloc,temp*6,mpi_prk,j,1496+j,MPI_COMM_WORLD,mpi_status,mpi_err)
!          call MPI_Recv(footags,temp,mpi_integer8,j,2405+j,MPI_COMM_WORLD,mpi_status,mpi_err)
!          locatione(:,totale+1:totale+1+temp) = barloc(:,1:temp)
!          etags(totale+1:totale+1+temp) = footags(1:temp)  
!          totale = totale+temp
!        endif
!      enddo
!    endif
!#endif


    close(unit(ch))
  enddo

  if(myproc == 0) then
    write(6,*)
    write(6,"(A)") '** Ion velocity distribution: v, vx(v), vy(v), vz(v) **'
    write(6,*) totali 
    write(6,*) locationi(:,1:totali)
    write(6,*) itags(1:totali)
!#ifndef hybrid
 !   write(6,*)
 !   write(6,"(A)") '** Electron velocity distribution: v, vx(v), vy(v), vz(v) **'
 !   write(6,*) totale 
 !   write(6,*) locatione(:,1:totale)
 !   write(6,*) etags(1:totale)
!#endif
  endif

  call MPI_Finalize(mpi_err)
End Program particle_locate_par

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

Subroutine diagparticles(location,parttags,emin,emax,inchannel,foo)
  Use pe_env
  Use channels
  Implicit None
  Real(kind=drk) :: emin,emax
  Real(kind=prk), Dimension(6,maxparticles) :: location
  Integer(kind=8), Dimension(maxparticles) :: parttags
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
  Integer :: np,pos,n_pes_in,ch,i,j,bin

  Real(kind=drk), Dimension(0:vbin) :: energy
  Integer :: bin_en
  Real(kind=drk) :: kin_en,vbyc_sq,gamma

  Integer :: inchannel,fudge,foo

! read number of original PEs
  read(unit(inchannel)) n_pes_in

! Need to do something a little fancy to make sure we read the correct
! amount of data from each dump file.
  fudge = 0
  if (inchannel .le. mod(n_pes_in,nchannels)) fudge = 1

foo = 0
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
      if (rv%inf(1,i) .ge. xmin*lx .and. rv%inf(1,i) .le. xmax*lx .and. &
          rv%inf(2,i) .ge. ymin*ly .and. rv%inf(2,i) .le. ymax*ly .and. &
          rv%inf(3,i) .ge. zmin*lz .and. rv%inf(3,i) .le. zmax*lz) then
! Add bit to calculate energy.  Relativistic KE/mc^2 = (gamma-1) = 
! gamma^2*beta^2/(gamma+1).
! MS: In non-relativistic case, KE (normalized to mc^2) is beta^2/2
        vbyc_sq = (rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2
        #ifdef relativistic
          if (vbyc_sq .ge. 1) write(6,*) 'Problem:',rv%inf(1:6,i)
          gamma = 1./sqrt(1.-vbyc_sq)
          kin_en = gamma**2*vbyc_sq/(gamma+1)
        #else
          kin_en = vbyc_sq/2.
	#endif
         if (kin_en .ge. emin .and. kin_en .le. emax) then 
             foo = foo + 1
             location(:,foo) = rv%inf(1:6,i)
             parttags(foo) = rv%tag(i)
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
