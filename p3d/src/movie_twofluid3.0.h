!******************************************************************************
!             3D particle code: header file for 2-D movie output
!                           Andreas Zeiler, 2000
!
!                        LATEST CHANGE: May 14, 2001
!
!******************************************************************************

#ifdef movie_variables
! define variables that are needed for the movie generation
  #ifdef n_movieout
    Integer :: n_movie_offset
  #else
    Real(kind=drk) :: t_movieout
  #endif

    Integer, Parameter :: nmovies = 9
    Integer :: fileinfo,filetype,i_movie,moviecount,fh_ind
    Integer, Dimension(3) :: sizes,subsizes,starts
    Integer, Dimension(nmovies) :: fh
    Integer(kind=MPI_OFFSET_KIND) :: disp,offset
#endif

#ifdef movie_open
! open movie files
  if (myproc == 0) then
    open(unit=10,file='log',action='write',form='formatted')
  endif

! Initialize movie counter
  moviecount=0

! Define three arrays so that MPI can create the correct movie template.
  sizes = (/ pex*nx,pey*ny,pez*nz /)
  subsizes=(/ nx,ny,nz /)
  starts=(/my_pex*nx,my_pey*ny,my_pez*nz/)

  #ifdef double_byte
    call MPI_TYPE_CREATE_SUBARRAY(3,sizes,subsizes,starts,MPI_ORDER_FORTRAN, &
                                MPI_INTEGER2,filetype,mpi_err)
  #elif defined four_byte
    call MPI_TYPE_CREATE_SUBARRAY(3,sizes,subsizes,starts,MPI_ORDER_FORTRAN, &
                                MPI_INTEGER4,filetype,mpi_err)
  #else
    call MPI_TYPE_CREATE_SUBARRAY(3,sizes,subsizes,starts,MPI_ORDER_FORTRAN, &
                                MPI_CHARACTER,filetype,mpi_err)
  #endif

  call MPI_TYPE_COMMIT(filetype,mpi_err)
  call MPI_INFO_CREATE(fileinfo,mpi_err)

  call MPI_FILE_OPEN(MPI_COMM_WORLD,'n',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
                     fileinfo,fh(1),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'jix',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
                     fileinfo,fh(2),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'jiy',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
                     fileinfo,fh(3),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'jiz',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
                     fileinfo,fh(4),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'bx',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
                     fileinfo,fh(5),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'by',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
                     fileinfo,fh(6),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'bz',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
                     fileinfo,fh(7),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'pe',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
                     fileinfo,fh(8),mpi_err)
  call MPI_FILE_OPEN(MPI_COMM_WORLD,'pi',IOR(MPI_MODE_WRONLY,MPI_MODE_CREATE),&
                     fileinfo,fh(9),mpi_err)

! The displacement must be of the type specified in the header.
  disp = 0
! Apply the template to each movie file.
  do i_movie = 1,nmovies
    #ifdef double_byte
      call MPI_FILE_SET_VIEW(fh(i_movie),disp,MPI_INTEGER2,filetype,&
                           'native',fileinfo,mpi_err)
    #elif defined four_byte
      call MPI_FILE_SET_VIEW(fh(i_movie),disp,MPI_INTEGER4,filetype,&
                           'native',fileinfo,mpi_err)
    #else
      call MPI_FILE_SET_VIEW(fh(i_movie),disp,MPI_CHARACTER,filetype,&
                           'native',fileinfo,mpi_err)
    #endif
  enddo

! initialize movie timer
  #ifdef n_movieout
    n = 0
    n_movie_offset = mod( nint(abs(t)/abs(dt)),n_movieout )
  #else
    t_movieout=0.
    do while (abs(t) > abs(t_movieout))
       t_movieout = t_movieout+sign(movieout,dt)
    enddo
  #endif
#endif

#ifdef movie_write
! write to movie files
  #ifdef n_movieout
  if ( mod( n+n_movie_offset ,n_movieout) == 0) then
  #else
  if (abs(t) >= abs(t_movieout)) then
  #endif

! offset advances the file pointer for each timestep.
    offset = nx*ny*nz*moviecount
    moviecount=moviecount+1

    if (myproc==0) write(6,*) 'movie output, t=',t
    call volume_z(n1,fh(1),10,offset)
    call volume_z(j1x,fh(2),10,offset)
    call volume_z(j1y,fh(3),10,offset)
    call volume_z(j1z,fh(4),10,offset)
    call volume_z(b1x,fh(5),10,offset) 
    call volume_z(b1y,fh(6),10,offset)
    call volume_z(b1z,fh(7),10,offset)
    call volume_z(pe1,fh(8),10,offset)
    call volume_z(pi1,fh(9),10,offset)

! An XLF routine that flushes the I/O buffer. This way on a code crash
! the log file still has something useful in it.
    call flush(10)

    #ifdef n_movieout
    #else
      t_movieout=t+sign(movieout,dt)
    #endif
  endif
#endif

#ifdef movie_close
! close movie files
  if (myproc == 0) close(10)
  do i_movie = 1,nmovies
    call MPI_FILE_CLOSE(fh(i_movie),mpi_err)
  enddo
#endif
