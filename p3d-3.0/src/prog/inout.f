!******************************************************************************
! 3D particle code: input/output package
! Andreas Zeiler, 1999
!
! LATEST CHANGE: May 9, 2001
!
!******************************************************************************

! Precision of Real Numbers
! default:

! Particles:


! box dimensions
! processors in each space directions



! grid points per processor (power of two in each direction highly recommended)
! nz must be power of two, nx and should be powers of two for multigrid
! if nz=1 set 1=1 (2D case)



! box dimensions




! physical and numerical parameters







!#define electrostatic


! initialization parameters
!#define extra_ran_seed 9245

! movie parameters


!#define four_byte



! other definitions: diagnostic and miscellaneous
! multigrid parameters







!#define mgverbose2
!#define alt_restrict_prolong




!#define GS_RB
!#define WCYCLE

! multiple species parameters
! The following parameters will only matter if mult_species is defined.
! The code is faster with mult_species commented out, so do not turn on
! unless necessary.
!#define mult_species







Module channels
  Implicit None
  Integer, Dimension(16) :: pe,unit
End Module channels

!------------------------------------------------------------------------------
! output
!------------------------------------------------------------------------------

Subroutine output(count,verbose)
  Use pe_env
  Use partfield
  Use channels
  Implicit None
  Character*16 :: filename
  Integer :: count,ch
  Logical :: verbose
  Real(kind=8) :: time1,time2
  Integer :: mpi_err


  call MPI_Barrier(MPI_COMM_WORLD,mpi_err)
  time1 = MPI_Wtime()
  if (verbose .and. myproc == 0) then
    write(filename,"(a,'-xxx.',i3.3)") 'p3d', count
    write(6,*) 'time t=',t,'   output (kind=',4,') to ', filename
  endif
! assign output channels to PEs and open files
  do ch=1,16
    pe(ch)=mod(ch-1,n_pes)
    unit(ch)=30+ch
    if (myproc == pe(ch)) then
      write(filename,"(a,'-',i3.3,'.',i3.3)") 'p3d', ch, count
      open(unit=unit(ch),file=filename,action='write',form='unformatted')
      write(unit(ch)) t,n_avg,64*8,64*4,1*1,5000,16
    endif
  enddo
! write data

  call writefield(e1x); call writefield(e1y); call writefield(e1z)
  call writefield(b1x); call writefield(b1y); call writefield(b1z)
  call writeparticles(rvi,np_i); call writeparticles(rve,np_e)
! close files
  do ch=1,16
    if (myproc == pe(ch)) close(unit(ch))
  enddo
  call MPI_Barrier(MPI_COMM_WORLD,mpi_err)
  time2 = MPI_Wtime()
  if (myproc == 0) write(6,*) 'output took ',(time2-time1),' seconds'
  return
End Subroutine output

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine writefield(f)
  Use pe_env
  Use channels
  Implicit None
  Integer x,y,z,px,py,pz,ch
  Real(kind=8), Dimension(0:64 +1,0:64 +1,0:1 +1) :: f
  Real(kind=8), Dimension(1:64*8) :: tmp
  Integer, Dimension(MPI_STATUS_SIZE) :: mpi_status
  Integer :: mpi_err
  Integer npe
! New I/O scheme: slices of data are distributed across the output files

  Integer :: mpi_request
  Real(kind=8), Dimension(0:64 +1,1:64,0:8 -1) :: tmpr

! Every PE sends all of its slices to the receiving PE using MPI_Isend
! Important:
! There may be a limit on outstanding MPI_Isend requests depending
! on the MPI implementation. If 1 is bigger than this limit, the
! following code may fail !!!!
! In this case the limit should be increased.
! (On SGI/Cray systems by setting the environment variable MPI_REQUEST_MAX)

  do z=1,1
    ch = mod(my_pez*1 +z-1,16)+1
    call MPI_Isend(f(0,1,z),(64 +2)*64,mpi_drk,pe(ch),123,MPI_COMM_WORLD,mpi_request,mpi_err)
    call MPI_Request_free(mpi_request,mpi_err)
  enddo

! The PEs responsible for output gather the slices and write them out

  do ch = 1,16
    if (myproc == pe(ch)) then
      do z=ch,1*1,16
        pz = (z-1)/1
        do py=0,4 -1
          do px=0,8 -1
            npe = px+8*py+8*4*pz
            call MPI_Recv(tmpr(0,1,px),(64 +2)*64,mpi_drk,npe,123,MPI_COMM_WORLD,mpi_status,mpi_err)
          enddo
          do y=1,64
            do px=0,8 -1
              tmp(px*64 +1:px*64 +64) = tmpr(1:64,y,px)
            enddo
            write (unit(ch)) tmp
          enddo
        enddo
      enddo
    endif
  enddo

! MS: Not, I believe, necessary.
  call MPI_Barrier(MPI_COMM_WORLD,mpi_err)


  return
End Subroutine writefield

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -


Subroutine writeparticles(rv,np)
  Use pe_env
  Use partfield
  Use channels
  Implicit None

  Type(rvtype) :: rv
  Type derivedtype
    Real(kind=4), Dimension(6,5000) :: inf
    Integer(kind=8) :: tag(5000)
  End Type derivedtype
  Type(derivedtype) :: buffer

  Integer :: npp
  Integer :: np,ppe,pos,i,j,ch
  Integer, Dimension(MPI_STATUS_SIZE) :: mpi_status
  Integer :: mpi_err

  do i=np+1,10000000; do j=1,6
    rv%inf(j,i)=0.
  enddo; enddo
  do ch=1,16
    if (myproc == pe(ch)) write(unit(ch)) n_pes
  enddo

! We use the fact that: pe(ch)=mod(ch-1,n_pes)

  if(myproc < 16) then

    ! We have to write, first our own stuff, then the stuff
    ! from PEs myproc+16, myproc+2*16 ...

    ch = myproc+1

    do ppe=myproc,n_pes-1,16
      if(ppe /= myproc) then
        call MPI_Recv(npp,1,MPI_INTEGER,ppe,456,MPI_COMM_WORLD,mpi_status,mpi_err)
      else
        npp = np
      endif
      write(unit(ch)) npp
      pos=0
      do while (pos<npp)
        if(ppe /= myproc) then
          call MPI_Recv(buffer%inf,6*5000,mpi_prk,ppe,456,&
                 MPI_COMM_WORLD,mpi_status,mpi_err)
          call MPI_Recv(buffer%tag, 5000,mpi_integer8,ppe,457,&
                        MPI_COMM_WORLD, mpi_status, mpi_err)
        else
          buffer%inf(:,:) = rv%inf(:,pos+1:pos+5000)
          buffer%tag(:)=rv%tag(pos+1:pos+5000)
        endif
        write(unit(ch)) buffer%inf
        write(unit(ch)) buffer%tag
        pos=pos+5000
      enddo
    enddo

  else

    ! We have to send our stuff to PE mod(myproc,16)

    ! Use MPI_Ssend here to avoid congestion on the receiving side

    call MPI_Ssend(np,1,MPI_INTEGER,mod(myproc,16),456,MPI_COMM_WORLD,mpi_err)
    pos=0
    do while (pos<np)
      call MPI_Ssend(rv%inf(1,pos+1),6*5000,mpi_prk,mod(myproc,16), &
                     456,MPI_COMM_WORLD,mpi_err)
      call MPI_Ssend(rv%tag(pos+1), 5000, mpi_integer8, mod(myproc,16), &
                     457, MPI_COMM_WORLD, mpi_err)
      pos=pos+5000
    enddo

  endif

  return
End Subroutine writeparticles


!------------------------------------------------------------------------------
! input
!------------------------------------------------------------------------------

Subroutine input(count,verbose)
  Use pe_env
  Use partfield
  Use channels
  Implicit None
  Character*16 :: filename
  Integer :: count,ppe,nn1,nn2,n3,n4,n5,ch
  Logical :: verbose
  Real(kind=8) :: time1,time2
  Integer mpi_err
  Double Precision :: dummy
  Real :: dummy2

  call MPI_Barrier(MPI_COMM_WORLD,mpi_err)

  time1 = MPI_Wtime()
  if (verbose .and. myproc == 0) then
    write(filename,"(a,'-xxx.',i3.3)") 'p3d', count
    write(6,*) 'output (kind=',4,') from ', filename
  endif

! assign input channels to PEs and open files
  do ch=1,16
    pe(ch)=mod(ch-1,n_pes)
    unit(ch)=30+ch
    if (myproc == pe(ch)) then
      write(filename,"(a,'-',i3.3,'.',i3.3)") 'p3d', ch, count
      open(unit=unit(ch),file=filename,action='read',form='unformatted')
      read(unit(ch)) t,n_avg,nn1,nn2,n3,n4,n5
      if (myproc == 0) then
        if (nn1 .ne. 64*8 .or. nn2 .ne. 64*4 .or. n3 .ne. 1*1 &
                           .or. n4 .ne. 5000 .or. n5 .ne. 16) then
          write(6,*) '***** input: input-file incompatible *****'
          write(6,*) nn1,64,8,nn2,64,4,n3,1,1,n4,5000,n5,16
          call exitallpes()
        endif
      endif
    endif
  enddo
  call MPI_Bcast(t,1,mpi_drk,0,MPI_COMM_WORLD,mpi_err)
  call MPI_Bcast(n_avg,1,mpi_drk,0,MPI_COMM_WORLD,mpi_err)
! read data

  call readfield(e1x); call readfield(e1y); call readfield(e1z)
  call readfield(b1x); call readfield(b1y); call readfield(b1z)
  call readparticles(rvi,np_i); call readparticles(rve,np_e)
! close files
  do ch=1,16
    if (myproc == pe(ch)) close(unit(ch))
  enddo
  call MPI_Barrier(MPI_COMM_WORLD,mpi_err)
  time2 = MPI_Wtime()
  if (myproc == 0) write(6,*) 'input took ',(time2-time1),' seconds'
  return
End Subroutine input

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine readfield(f)
  Use pe_env
  Use channels
  Implicit None
  Integer x,y,z,px,py,pz,ch
  Real(kind=8), Dimension(0:64 +1,0:64 +1,0:1 +1) :: f
  Real(kind=8), Dimension(1:64*8) :: tmp
  Integer :: mpi_err
  Integer npe
! New I/O scheme: slices of data are distributed across the output files

  Integer, Dimension(MPI_STATUS_SIZE,1) :: mpi_status
  Integer, Dimension(1) :: mpi_request
  Real(kind=8), Dimension(0:64 +1,1:64,0:8 -1) :: tmps

! Every PE sets up a nonblocking receive for all of its slices using MPI_Irecv
! Important:
! There may be a limit on outstanding MPI_Irecv requests depending
! on the MPI implementation. If 1 is bigger than this limit, the
! following code may fail !!!!
! In this case the limit should be increased.
! (On SGI/Cray systems by setting the environment variable MPI_REQUEST_MAX)

  do z=1,1
    ch = mod(my_pez*1 +z-1,16)+1
    call MPI_Irecv(f(0,1,z),(64 +2)*64,mpi_drk,pe(ch),789,MPI_COMM_WORLD,mpi_request(z),mpi_err)
  enddo

! The PEs responsible for input read and scatter the slices

  do ch = 1,16
    if (myproc == pe(ch)) then
      do z=ch,1*1,16
        pz = (z-1)/1
        do py=0,4 -1
          do y=1,64
            read (unit(ch)) tmp
            do px=0,8 -1
              tmps(1:64,y,px) = tmp(px*64 +1:px*64 +64)
            enddo
          enddo
          do px=0,8 -1
            npe = px+8*py+8*4*pz
            call MPI_Send(tmps(0,1,px),(64 +2)*64,mpi_drk,npe,789,MPI_COMM_WORLD,mpi_err)
          enddo
        enddo
      enddo
    endif
  enddo

! All PEs have to wait until all requests are completed

  call MPI_Waitall(1,mpi_request,mpi_status,mpi_err)

! MS: Not, I believe, necessary.
  call MPI_Barrier(MPI_COMM_WORLD,mpi_err)



  return
End Subroutine readfield

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -


Subroutine readparticles(rv,np)
  Use pe_env
  Use partfield
  Use channels
  Implicit None

  Type(rvtype) :: rv
  Type derivedtype
    Real(kind=4), Dimension(6,5000) :: inf
    Integer(kind=8) :: tag(5000)
  End Type derivedtype
  Type(derivedtype) :: buffer

  Integer :: npp, n_pes_in
  Integer :: np,ppe,pos,ch
  Integer, Dimension(MPI_STATUS_SIZE) :: mpi_status
  Integer :: mpi_err, dest_pe, num

  np=0
  n_pes_in=0
  do ch=1,16
    if (myproc == pe(ch)) read(unit(ch)) n_pes_in
  enddo

! We use the fact that: pe(ch)=mod(ch-1,n_pes)

  call MPI_Bcast(n_pes_in,1,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_err)
  do ppe=0,n_pes_in-1

    ch=mod(ppe,16)+1

    if (n_pes <= 16) then
      dest_pe = pe(ch)
    else
      !
      ! For performance reasons, n_pes should be a multiple of 16
      ! in this case, since otherwise a PE which is reading has to send
      ! the data to another PE which is reading, which causes the I/O
      ! to get serialized.
      ! The code should work for any number of n_pes/16, however
      !
      dest_pe = mod(ppe,n_pes)
    endif

    if (myproc == pe(ch)) then
      read(unit(ch)) npp
      if(myproc /= dest_pe) then
        call MPI_Ssend(npp,1,MPI_INTEGER,dest_pe,1234,MPI_COMM_WORLD,mpi_err)
      else
        if(np+npp .gt. 10000000) then
          write(6,*) '***** input: particle buffer overflow *****'
          call exitallpes()
        endif
      endif
      pos=0
      do while (pos<npp)
        read(unit(ch)) buffer%inf
        read(unit(ch)) buffer%tag
        num = min(5000,npp-pos)
        if(myproc /= dest_pe) then
          call MPI_Ssend(buffer%inf,6*num,mpi_prk,dest_pe,5678,MPI_COMM_WORLD,mpi_err)
          call MPI_Ssend(buffer%tag, num, mpi_integer8, dest_pe, 5679, MPI_COMM_WORLD, mpi_err)
        else
          rv%inf(:,np+pos+1:np+pos+num) = buffer%inf(:,:)
          rv%tag(np+pos+1:np+pos+num) = buffer%tag(:)
        endif
        pos=pos+5000
      enddo
      if(myproc == dest_pe) np=np+npp
    elseif(myproc == dest_pe) then
      call MPI_Recv(npp,1,MPI_INTEGER,pe(ch),1234,MPI_COMM_WORLD,mpi_status,mpi_err)
      if(np+npp .gt. 10000000) then
        write(6,*) '***** input: particle buffer overflow *****'
        call exitallpes()
      endif
      pos=0
      do while (pos<npp)
        num = min(5000,npp-pos)
        call MPI_Recv(rv%inf(1,np+pos+1),6*num,mpi_prk,pe(ch),5678,MPI_COMM_WORLD, &
                      mpi_status,mpi_err)
        call MPI_Recv(rv%tag(np+pos+1), num,mpi_integer8,pe(ch),5679,MPI_COMM_WORLD, &
               mpi_status,mpi_err)
        pos=pos+5000
      enddo
      np=np+npp
    endif
  enddo

! MS: Not, I believe, necessary.
  call MPI_Barrier(MPI_COMM_WORLD,mpi_err)
  call redistribute(rv,np)
  return
End Subroutine readparticles


! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

Subroutine print_particles
  Use pe_env
  Use partfield
  Use track_particles
  Implicit None

  Integer :: i,j
! MS: Filename is so long to accommodate the maximum possible 8-byte integer.
! For small masses/charges, the first digits will usually be zeroes.
  Character(len=28) :: filename
  Character(len=3) :: prei="ion"
  Character(len=4) :: pree="elec"
  Character(len=5) :: suf=".data"

  if (myproc == 0 .and. poi(1) .ne. 0) then
    do j=1, size(poi)
      if (poi(j) .lt. 0) then
        write(filename, '(I19.19,A4,A5)') abs(poi(j)),pree,suf
      else
        write(filename, '(I19.19,A3,A5)') poi(j),prei,suf
      endif
        open(unit=777,file=filename,action='write',form='formatted', &
      access='append')
        write(777, "(6E14.6)") p_data(1:6,j)
        call flush(777)
        close(777)
     enddo
  endif

End Subroutine print_particles
