! Because this code loads all of the magnetic fields to every
! processor it can cause memory overflows for very large runs.  The
! scalefactor parameter below controls how much the grid is coarsened.

! Note: This only works for 2D dumpfiles

!******************************************************************************
!                   3D particle code: vpar/vperp; ppar/perp; mu
!                           Andreas Zeiler, 1999
!                             M. Swisdak, 2014
!
!                        LATEST CHANGE: June 9, 2014
!
!******************************************************************************

#include "param"
#define vbin 2400

! Amount by which the B field arrays are coarsened (1 is none).
#define scalefactor 2

Module channels
  Implicit  None
  Integer, Dimension(nchannels) :: unit
  Real(kind=drk) :: xmin,xmax,ymin,ymax,zmin,zmax
End Module channels

Module Bfields
  Implicit None
  Real(kind=drk), &
     Dimension(0:(nx*pex)/scalefactor+1,0:(ny*pey)/scalefactor+1,1) :: bx,by,bz
End Module Bfields

!------------------------------------------------------------------------------

Program vdistgyro_par
  Use pe_env
  Use channels
  Use Bfields
  Implicit None
  Character*16 :: filename, argbuf
  Integer :: count,nn1,nn2,n3,n4,n5,ch,i
  Real(kind=drk), Dimension(-vbin:vbin) :: vipar,vepar
  Real(kind=drk), Dimension(-vbin:vbin) :: pipar,pepar
  Real(kind=drk), Dimension(0:vbin) :: viperp,veperp
  Real(kind=drk), Dimension(0:vbin) :: piperp,peperp
  Real(kind=drk), Dimension(0:vbin) :: mui,mue
  Real(kind=drk) :: t,vmaxe,vmaxi,n_avg
  Integer :: massi,masse,chargei,chargee,weighti,weighte
  
  Integer :: mpi_err,loopcount,ch1,y,z,py,pz
  Real(kind=drk), Dimension(-vbin:vbin) :: sumvipar,sumvepar
  Real(kind=drk), Dimension(-vbin:vbin) :: sumpipar,sumpepar
  Real(kind=drk), Dimension(0:vbin) :: sumviperp,sumveperp
  Real(kind=drk), Dimension(0:vbin) :: sumpiperp,sumpeperp
  Real(kind=drk), Dimension(0:vbin) :: summui,summue
  Real(kind=drk) :: tot

  call init_pe_env()

! Because the fields are spread across multiple dump files in 3D, this
! code only works for 2D data.  Check for that and stop if necessary.
  if (nz .ne. 1 .or. pez .ne. 1) then
    write(6,*) '***** vdistgyro_par: Does not work for 3D data *****'
    write(6,*) myproc,nz,pez
    call MPI_Finalize(mpi_err)
    stop
  endif

! read filenumber, vmax and subvolume
  call our_getarg(1,argbuf)
  if (argbuf == ' ') then
    write(6,*) '***** vdistgyro_par: missing number of input file *****'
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

  sumvipar = 0.; sumviperp = 0.; sumvepar = 0.; sumveperp = 0.
  do loopcount = 1,ceiling(nchannels*1./nprocs)
    ch = (myproc+1) + (loopcount-1)*nprocs
    if (ch .gt. nchannels) exit 
    unit(ch)=30+ch
    write(filename,"(a,'-',i3.3,'.',i3.3)") head, ch, count
    open(unit=unit(ch),file=filename,action='read',form='unformatted')
    read(unit(ch)) t,n_avg,nn1,nn2,n3,n4,n5
    if (nn1 .ne. nx*pex .or. nn2 .ne. ny*pey .or. n3 .ne. nz*pez &
                     .or. n4 .ne. bufsize .or. n5 .ne. nchannels) then
      write(6,*) '***** vdistgyro_par: input-file incompatible *****'
      write(6,*) nn1,nx,pex,nn2,ny,pey,n3,nz,pez,n4,bufsize,n5,nchannels
      call MPI_Finalize(mpi_err)
      stop
    endif

! skip field data.  More complicated than serial code: do loops have
! been moved from skipfield to here
    if (loopcount == 1) then
      if (ch == 1) then
        call skipfield(1)
      endif
      call MPI_Bcast(bx,(nx*pex/scalefactor+2)*(ny*pey/scalefactor+2),mpi_drk,0,&
      	             MPI_COMM_WORLD,mpi_err)
      call MPI_Bcast(by,(nx*pex/scalefactor+2)*(ny*pey/scalefactor+2),mpi_drk,0,&
		     MPI_COMM_WORLD,mpi_err)
      call MPI_Bcast(bz,(nx*pex/scalefactor+2)*(ny*pey/scalefactor+2),mpi_drk,0,&
                     MPI_COMM_WORLD,mpi_err)
   endif

! read and diagnose ions
    call diagparticles(vipar,viperp,pipar,piperp,mui,vmaxi,massi,chargei,weighti,ch)
    sumvipar = sumvipar+vipar; sumviperp = sumviperp+viperp
    sumpipar = sumpipar+pipar; sumpiperp = sumpiperp+piperp
    summui = summui+mui

#ifndef hybrid
! read and diagnose electrons
    call diagparticles(vepar,veperp,pepar,peperp,mue,vmaxe,masse,chargee,weighte,ch)
    sumvepar = sumvepar+vepar; sumveperp = sumveperp+veperp
    sumpepar = sumpepar+vepar; sumpeperp = sumpeperp+peperp
    summue = summue+mue
#endif
    close(unit(ch))
  enddo

! Combine data. Note that I get tricky here by reusing variables.
! Here they become the _result_ of summing over all processors.
  call MPI_Allreduce(sumvipar,vipar,2*vbin+1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumvepar,vepar,2*vbin+1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumpipar,pipar,2*vbin+1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumpepar,pepar,2*vbin+1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumviperp,viperp,vbin+1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumveperp,veperp,vbin+1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumpiperp,piperp,vbin+1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(sumpeperp,peperp,vbin+1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(summui,mui,vbin+1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)
  call MPI_Allreduce(summue,mue,vbin+1,mpi_drk,MPI_SUM,MPI_COMM_WORLD,mpi_err)

! Normalize distribution functions
  if(myproc == 0) then
    tot=0.; do i=-vbin,vbin; tot=tot+vipar(i); enddo
    if (tot .ne. 0) then
      do i=-vbin,vbin; vipar(i)=vipar(i)/tot; enddo
    endif
    tot=0.; do i=0,vbin; tot=tot+viperp(i); enddo
    if (tot .ne. 0) then
      do i=0,vbin; viperp(i)=viperp(i)/tot; enddo
    endif
    tot=0.; do i=-vbin,vbin; tot=tot+pipar(i); enddo
    if (tot .ne. 0) then
      do i=-vbin,vbin; pipar(i)=pipar(i)/tot; enddo
    endif
    tot=0.; do i=0,vbin; tot=tot+piperp(i); enddo
    if (tot .ne. 0) then
      do i=0,vbin; piperp(i)=piperp(i)/tot; enddo
    endif
    tot=0.; do i=0,vbin; tot=tot+mui(i); enddo
    if (tot .ne. 0) then
      do i=0,vbin; mui(i)=mui(i)/tot; enddo
    endif

    tot=0.; do i=-vbin,vbin; tot=tot+vepar(i); enddo
    if (tot .ne. 0) then
      do i=-vbin,vbin; vepar(i)=vepar(i)/tot; enddo
    endif
    tot=0.; do i=0,vbin; tot=tot+veperp(i); enddo
    if (tot .ne. 0) then
      do i=0,vbin; veperp(i)=veperp(i)/tot; enddo
    endif
    tot=0.; do i=-vbin,vbin; tot=tot+pepar(i); enddo
    if (tot .ne. 0) then
      do i=-vbin,vbin; pepar(i)=pepar(i)/tot; enddo
    endif
    tot=0.; do i=0,vbin; tot=tot+peperp(i); enddo
    if (tot .ne. 0) then
      do i=0,vbin; peperp(i)=peperp(i)/tot; enddo
    endif
    tot=0.; do i=0,vbin; tot=tot+mue(i); enddo
    if (tot .ne. 0) then
      do i=0,vbin; mue(i)=mue(i)/tot; enddo
    endif

    write(6,*)
    write(6,"(A)") '** Ion velocity distribution: v, vpar(v), vperp(v) **'
    do i=-vbin,vbin
      write(6,"(G13.5,E13.5)") (i*vmaxi)/vbin,vipar(i)
    enddo
    write(6,*)
    do i=0,vbin
      write(6,"(G13.5,E13.5)") (i*vmaxi)/vbin,viperp(i)
    enddo
    write(6,*)
    do i=-vbin,vbin
      write(6,"(G13.5,E13.5)") (i*vmaxi)/vbin,pipar(i)
    enddo
    write(6,*)
    do i=0,vbin
      write(6,"(G13.5,E13.5)") (i*vmaxi)/vbin,piperp(i)
    enddo
    write(6,*)
    do i=0,vbin
      write(6,"(G13.5,E13.5)") (i*vmaxi)/vbin,mui(i)
    enddo

#ifndef hybrid
    write(6,*)
    write(6,"(A)") '** Electron velocity distribution: v, vpar(v), vperp(v) **'
    do i=-vbin,vbin
      write(6,"(G13.5,E13.5)") (i*vmaxe)/vbin,vepar(i)
    enddo
    write(6,*)
    do i=0,vbin
      write(6,"(G13.5,E13.5)") (i*vmaxe)/vbin,veperp(i)
    enddo
    write(6,*)
    do i=-vbin,vbin
      write(6,"(G13.5,E13.5)") (i*vmaxe)/vbin,pepar(i)
    enddo
    write(6,*)
    do i=0,vbin
      write(6,"(G13.5,E13.5)") (i*vmaxe)/vbin,peperp(i)
    enddo
    write(6,*)
    do i=0,vbin
      write(6,"(G13.5,E13.5)") (i*vmaxe)/vbin,mue(i)
    enddo
#endif
  endif

  call MPI_Finalize(mpi_err)
End Program vdistgyro_par

!------------------------------------------------------------------------------

Subroutine skipfield(ch)
  Use channels
  Use Bfields
  Implicit None
  Integer x,y,z,px,py,pz,ch,fields
  Real(kind=drk), Dimension(1:nx*pex) :: tmp  

#ifndef hybrid
  do fields=1,3
    do py=0,pey-1; do y=1,ny
      read(unit(ch)) tmp
    enddo; enddo
  enddo
#endif

  do py=0,pey-1; do y=1,ny
    read(unit(ch)) tmp
    if (mod(py*ny +y,scalefactor) .eq. 1) then 
      do x = 0,nx*pex-1,scalefactor
        bx(x/scalefactor+1,(py*ny + y -1)/scalefactor+1,1) = tmp(x+1)
      enddo
    endif
  enddo; enddo
  bx(0,1:ny*pey/scalefactor,1) = bx(nx*pex/scalefactor,1:ny*pey/scalefactor,1)
  bx(nx*pex/scalefactor+1,1:ny*pey/scalefactor,1) = bx(1,1:ny*pey/scalefactor,1)
  bx(:,0,1) = bx(:,ny*pey/scalefactor,1)
  bx(:,ny*pey/scalefactor+1,1) = bx(:,1,1)

  do py=0,pey-1; do y=1,ny
    read(unit(ch)) tmp
    if (mod(py*ny +y,scalefactor) .eq. 1) then 
      do x = 0,nx*pex-1,scalefactor
        by(x/scalefactor+1,(py*ny + y-1)/scalefactor+1,1) = tmp(x+1)
      enddo
    endif
  enddo; enddo
  by(0,1:ny*pey/scalefactor,1) = by(nx*pex/scalefactor,1:ny*pey/scalefactor,1)
  by(nx*pex/scalefactor+1,1:ny*pey/scalefactor,1) = by(1,1:ny*pey/scalefactor,1)
  by(:,0,1) = by(:,ny*pey/scalefactor,1)
  by(:,ny*pey/scalefactor+1,1) = by(:,1,1)

  do py=0,pey-1; do y=1,ny
    read(unit(ch)) tmp
    if (mod(py*ny +y,scalefactor) .eq. 1) then 
      do x = 0,nx*pex-1,scalefactor
        bz(x/scalefactor+1,(py*ny + y-1)/scalefactor+1,1) = tmp(x+1)
      enddo
    endif
  enddo; enddo
  bz(0,1:ny*pey/scalefactor,1) = bz(nx*pex/scalefactor,1:ny*pey/scalefactor,1)
  bz(nx*pex/scalefactor+1,1:ny*pey/scalefactor,1) = bz(1,1:ny*pey/scalefactor,1)
  bz(:,0,1) = bz(:,ny*pey/scalefactor,1)
  bz(:,ny*pey/scalefactor+1,1) = bz(:,1,1)

  return
End Subroutine skipfield

!------------------------------------------------------------------------------

Subroutine diagparticles(vpar,vperp,ppar,pperp,mu,vmax,mass,charge,weight,inchannel)
  Use channels
  Use Bfields
  Implicit None
  Real(kind=drk), Dimension(-vbin:vbin) :: vpar  
  Real(kind=drk), Dimension(0:vbin) :: vperp
  Real(kind=drk), Dimension(-vbin:vbin) :: ppar  
  Real(kind=drk), Dimension(0:vbin) :: pperp
  Real(kind=drk), Dimension(0:vbin) :: mu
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
  Real(kind=prk) :: gamma,vbyc_sq
  Integer :: np,pos,n_pes_in,ch,i,j,bin
  Integer :: mass,charge,weight,massp,chargep,weightp
  
  Integer :: inchannel,fudge

  Real(kind=drk), Parameter :: dx=lx/(nx*pex)*scalefactor, &
                               dy=ly/(ny*pey)*scalefactor
  Integer :: x,y
  Real(kind=drk) :: xp,yp,xm,ym,bxint,byint,bzint,bmag
  Real(kind=drk) :: vpartemp,vperptemp,ppartemp,pperptemp,mutemp

! delete velocity bins
  do i=-vbin,vbin
    vpar(i)=0.
    ppar(i)=0.
  enddo
  do i=0,vbin
    vperp(i)=0.
    pperp(i)=0.
    mu(i)=0.
  enddo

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
          write(6,*) '***** vdistgyro_par: particle buffer overflow *****'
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

! interpolate magnetic field
            x=int(rv%inf(1,i)/dx + 0.5)
            y=int(rv%inf(2,i)/dy + 0.5)
            xm=rv%inf(1,i)/dx + 0.5 - x; xp=1.-xm
            ym=rv%inf(2,i)/dy + 0.5 - y; yp=1.-ym

! Since this routine only works for 2D, this part is simplified.  Note
! that it also helps resolve an ambiguity with there being no ghost
! cells in z.
            bxint =   bx(x  ,y  ,1)*xp*yp + &
                      bx(x+1,y  ,1)*xm*yp + &
                      bx(x  ,y+1,1)*xp*ym + &
                      bx(x+1,y+1,1)*xm*ym 
            byint =   by(x  ,y  ,1)*xp*yp + &
                      by(x+1,y  ,1)*xm*yp + &
                      by(x  ,y+1,1)*xp*ym + &
                      by(x+1,y+1,1)*xm*ym 
            bzint =   bz(x  ,y  ,1)*xp*yp + &
                      bz(x+1,y  ,1)*xm*yp + &
                      bz(x  ,y+1,1)*xp*ym + &
                      bz(x+1,y+1,1)*xm*ym

            bmag = sqrt(bxint**2 + byint**2 + bzint**2)
            if (bmag .le. 1.e-4) bmag = 1.e-4

            vbyc_sq = (rv%inf(4,i)**2+rv%inf(5,i)**2+rv%inf(6,i)**2)/c_2
#ifdef relativistic
            if (vbyc_sq .ge. 1) write(6,*) 'Problem:',rv%inf(1:6,i)
            gamma = 1./sqrt(1.-vbyc_sq)
#else
            gamma = 1.
#endif

            vpartemp = (rv%inf(4,i)*bxint + rv%inf(5,i)*byint + &
                 rv%inf(6,i)*bzint) / bmag
            ppartemp = gamma*vpartemp
            vperptemp = sqrt( (rv%inf(4,i)**2 + rv%inf(5,i)**2 + &
                 rv%inf(6,i)**2) - vpartemp**2)
            pperptemp = sqrt( gamma**2*(rv%inf(4,i)**2 + rv%inf(5,i)**2 + &
                 rv%inf(6,i)**2) - ppartemp**2)
            mutemp = pperptemp**2/2/bmag

            bin=int(abs(vpartemp)/vmax*vbin+0.5)*sign(real(1.0,drk),vpartemp)
            if (bin .ge. -vbin .and. bin .le. vbin) vpar(bin)=vpar(bin)+weight
            bin=int(vperptemp/vmax*vbin+0.5)
            if (bin .ge. 0 .and. bin .le. vbin) vperp(bin)=vperp(bin)+weight
            bin=int(abs(ppartemp)/vmax*vbin+0.5)*sign(real(1.0,drk),ppartemp)
            if (bin .ge. -vbin .and. bin .le. vbin) ppar(bin)=ppar(bin)+weight
            bin=int(pperptemp/vmax*vbin+0.5)
            if (bin .ge. 0 .and. bin .le. vbin) pperp(bin)=pperp(bin)+weight
            bin=int(mutemp/vmax*vbin+0.5)
            if (bin .ge. 0 .and. bin .le. vbin) mu(bin)=mu(bin)+weight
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
