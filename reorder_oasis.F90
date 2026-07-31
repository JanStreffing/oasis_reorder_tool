! reorder_oasis.F90
!
! Take an OASIS coupling directory (rmp_*.nc, rstos.nc, ...) whose FESOM-side
! data is laid out in PE-contiguous order for one FESOM partition (e.g. 5120
! ranks) and rewrite it for a different partition (e.g. 4096 ranks).
!
! How: rpart.out in each FESOM dist_NPROC dir maps natural global node n to its
! position in the PE-contiguous file ordering (see fesom-2.7/src/oce_local.F90
! lines ~296-328). The FESOM-OASIS driver registers an "Apple" partition with
! offset = sum of preceding ranks' myDim_nod2D and extent = myDim_nod2D
! (cpl_driver.F90 ~520-531), and myList_nod2D is built by iterating natural
! global IDs in order (gen_comm.F90 ~40-46). So the global file ordering OASIS
! sees is exactly rpart.out's mapping. To go from old -> new we just need:
!   remap(old_pos) = new_pos   for every natural global node.
!
! Then:
!   - 1D / 2D variables with a dim of size nod2D get reordered along that dim.
!   - src_address / dst_address (rmp files) get their integer values remapped
!     iff the matching grid_size equals nod2D (1-based addresses).
!
! Parallelism:
!   - MPI distributes files across ranks (one file per rank at a time).
!   - OpenMP parallelises the reorder loops within a file.
!
! Build (Levante, Intel + Intel MPI + NetCDF):
!   make
!
! Run:
!   mpiexec -n <N> ./reorder_oasis <dist_old> <dist_new> <oasis_in> <oasis_out>
!
! Example:
!   mpiexec -n 6 ./reorder_oasis \
!     /work/ab0246/a270092/input/fesom2/dars2/dist_5120 \
!     /work/ab0246/a270092/input/fesom2/dars2/dist_4096 \
!     /work/ab0246/a270092/input/oasis/cy48r1/TCO319-DARS2/5120 \
!     /work/ab0246/a270092/input/oasis/cy48r1/TCO319-DARS2/4096

program reorder_oasis
  use mpi
  use netcdf
  use omp_lib
  implicit none

  integer :: ierr, mpi_rank, mpi_size
  integer :: nod2d, nod2d_check
  integer, allocatable :: map_old(:), map_new(:)   ! natural_global -> pe_contig pos (1-based)
  integer, allocatable :: remap(:)                 ! old_pe_contig_pos -> new_pe_contig_pos

  character(len=4096) :: dist_old_dir, dist_new_dir, oasis_in_dir, oasis_out_dir
  character(len=256), allocatable :: files(:)
  integer :: nfiles, ifile, n
  real(8) :: t0, t1
  integer :: cstat
  integer :: u, ios
  character(len=256) :: line

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, mpi_size, ierr)

  if (command_argument_count() < 4) then
    if (mpi_rank == 0) then
      write(*,*) "Usage: reorder_oasis <dist_old_dir> <dist_new_dir> <oasis_in_dir> <oasis_out_dir>"
    end if
    call MPI_Finalize(ierr); stop
  end if

  call get_command_argument(1, dist_old_dir)
  call get_command_argument(2, dist_new_dir)
  call get_command_argument(3, oasis_in_dir)
  call get_command_argument(4, oasis_out_dir)

  t0 = MPI_Wtime()

  ! --- Read both rpart.out files on rank 0, broadcast -------------------------
  if (mpi_rank == 0) then
    write(*,'(A)') "[rank 0] reading "//trim(dist_old_dir)//"/rpart.out"
    call read_rpart_mapping(trim(dist_old_dir)//"/rpart.out", map_old, nod2d)
    write(*,'(A)') "[rank 0] reading "//trim(dist_new_dir)//"/rpart.out"
    call read_rpart_mapping(trim(dist_new_dir)//"/rpart.out", map_new, nod2d_check)
    if (nod2d /= nod2d_check) then
      write(*,*) "ERROR: nod2D mismatch between rpart.out files: ", nod2d, nod2d_check
      call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    end if
    write(*,'(A,I0)') "[rank 0] nod2D = ", nod2d
  end if

  call MPI_Bcast(nod2d, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
  if (mpi_rank /= 0) then
    allocate(map_old(nod2d), map_new(nod2d))
  end if
  call MPI_Bcast(map_old, nod2d, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
  call MPI_Bcast(map_new, nod2d, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

  ! --- Build remap: remap(map_old(n)) = map_new(n) ----------------------------
  allocate(remap(nod2d))
  remap = -1
  !$omp parallel do default(shared) private(n)
  do n = 1, nod2d
    remap(map_old(n)) = map_new(n)
  end do
  !$omp end parallel do

  if (mpi_rank == 0) then
    if (any(remap < 1) .or. any(remap > nod2d)) then
      write(*,*) "ERROR: remap permutation is invalid"
      call MPI_Abort(MPI_COMM_WORLD, 2, ierr)
    end if
    write(*,'(A,F8.2,A)') "[rank 0] remap built (", MPI_Wtime()-t0, " s)"
  end if

  ! --- Files to process: discover rmp_*.nc (+ fixed coupling files) at runtime -
  ! Resolution/map-name agnostic: matches rmp files for any grid names
  ! (A320, A640, ...) and any map suffix (GAUSWGT, GAUSWGT_25, BICUBIC, ...).
  ! Anything not present in oasis_in_dir is silently skipped.
  if (mpi_rank == 0) then
    call execute_command_line("mkdir -p "//trim(oasis_out_dir), wait=.true., exitstat=cstat)
    call execute_command_line("cd "//trim(oasis_in_dir)//" && ls -1 rmp_*.nc "// &
         "rstos.nc rstos.nc_recv rstas.nc rstas.nc_recv vegin.nc 2>/dev/null > "// &
         trim(oasis_out_dir)//"/.reorder_filelist.txt", wait=.true., exitstat=cstat)
    nfiles = 0
    open(newunit=u, file=trim(oasis_out_dir)//"/.reorder_filelist.txt", &
         status='old', action='read', iostat=ios)
    if (ios == 0) then
      do
        read(u,'(A)',iostat=ios) line
        if (ios /= 0) exit
        if (len_trim(line) > 0) nfiles = nfiles + 1
      end do
      rewind(u)
    end if
    if (nfiles == 0) then
      if (ios == 0) close(u)
      call execute_command_line("rm -f "//trim(oasis_out_dir)//"/.reorder_filelist.txt", &
                                wait=.true., exitstat=cstat)
      write(*,*) "ERROR: no files to reorder in ", trim(oasis_in_dir)
      write(*,*) "       expected rmp_*.nc, rstos.nc, rstos.nc_recv, rstas.nc,"
      write(*,*) "       rstas.nc_recv or vegin.nc"
      call MPI_Abort(MPI_COMM_WORLD, 3, ierr)
    end if
  end if
  call MPI_Bcast(nfiles, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
  allocate(files(max(nfiles,1)))
  if (mpi_rank == 0) then
    do ifile = 1, nfiles
      read(u,'(A)') files(ifile)
    end do
    close(u)
    call execute_command_line("rm -f "//trim(oasis_out_dir)//"/.reorder_filelist.txt", &
                              wait=.true., exitstat=cstat)
    write(*,'(A,I0,A)') "[rank 0] processing ", nfiles, " files round-robin across ranks"
  end if
  do ifile = 1, nfiles
    call MPI_Bcast(files(ifile), len(files(1)), MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr)
  end do
  call MPI_Barrier(MPI_COMM_WORLD, ierr)

  ! --- Process files: round-robin ---------------------------------------------
  do ifile = mpi_rank+1, nfiles, mpi_size
    call process_file( &
         trim(oasis_in_dir)//"/"//trim(files(ifile)), &
         trim(oasis_out_dir)//"/"//trim(files(ifile)), &
         remap, nod2d, mpi_rank)
  end do

  call MPI_Barrier(MPI_COMM_WORLD, ierr)
  t1 = MPI_Wtime()
  if (mpi_rank == 0) then
    write(*,'(A,F8.2,A)') "[rank 0] all done in ", t1-t0, " s"
  end if

  call MPI_Finalize(ierr)

contains

  ! ---------------------------------------------------------------------------
  subroutine ncheck(status, where)
    integer, intent(in) :: status
    character(len=*), intent(in), optional :: where
    if (status /= NF90_NOERR) then
      if (present(where)) then
        write(*,*) "NetCDF error at ", trim(where), ": ", trim(nf90_strerror(status))
      else
        write(*,*) "NetCDF error: ", trim(nf90_strerror(status))
      end if
      call MPI_Abort(MPI_COMM_WORLD, 99, ierr)
    end if
  end subroutine ncheck

  ! ---------------------------------------------------------------------------
  ! rpart.out format (see fesom-2.7/src/oce_local.F90:295-328):
  !   line 1:        npes
  !   next:          ncount(1:npes)         (free format, multi per line)
  !   next nod2D:    mapping(n), n=1..nod2D (one per line, free format)
  ! mapping(n) = position in PE-contiguous numbering of natural global node n.
  subroutine read_rpart_mapping(filename, mapping, nod2d_out)
    character(len=*), intent(in) :: filename
    integer, allocatable, intent(out) :: mapping(:)
    integer, intent(out) :: nod2d_out
    integer :: u, npes, n, ios
    integer, allocatable :: ncount(:)

    open(newunit=u, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      write(*,*) "ERROR opening ", trim(filename); stop 1
    end if
    read(u, *) npes
    allocate(ncount(npes))
    read(u, *) ncount(1:npes)
    nod2d_out = sum(ncount)
    deallocate(ncount)
    allocate(mapping(nod2d_out))
    do n = 1, nod2d_out
      read(u, *) mapping(n)
    end do
    close(u)
  end subroutine read_rpart_mapping

  ! ---------------------------------------------------------------------------
  subroutine process_file(filename_in, filename_out, remap, nod2d, mpi_rank)
    character(len=*), intent(in) :: filename_in, filename_out
    integer, intent(in) :: remap(:), nod2d, mpi_rank
    integer :: ncid, nvars, varid, ndims, dimids(NF90_MAX_VAR_DIMS)
    integer :: i, dimlen, target_dim
    character(len=NF90_MAX_NAME) :: varname
    logical :: file_exists
    integer :: cstat
    real(8) :: ts, te

    inquire(file=filename_in, exist=file_exists)
    if (.not. file_exists) then
      write(*,'(A,I0,A)') "[rank ", mpi_rank, "] skip (missing): "//trim(filename_in)
      return
    end if

    ts = MPI_Wtime()
    write(*,'(A,I0,A)') "[rank ", mpi_rank, "] processing "//trim(filename_in)

    call execute_command_line("cp -f "//trim(filename_in)//" "//trim(filename_out), &
                              wait=.true., exitstat=cstat)
    if (cstat /= 0) then
      write(*,'(A,I0,A)') "[rank ", mpi_rank, "] ERROR copying file"
      return
    end if

    call ncheck( nf90_open(filename_out, NF90_WRITE, ncid), "open" )
    call ncheck( nf90_inquire(ncid, nVariables=nvars), "inq nvars" )

    do varid = 1, nvars
      call ncheck( nf90_inquire_variable(ncid, varid, name=varname, &
                   ndims=ndims, dimids=dimids), "inq var" )
      write(*,'(A,I0,A,I0,A,A,A,I0)') "[rank ", mpi_rank, "]   varid=", varid, &
           " name=", trim(varname), " ndims=", ndims

      if (trim(varname) == "src_address" .or. trim(varname) == "dst_address") then
        call remap_address_var(ncid, varid, varname, remap, nod2d, mpi_rank)
        cycle
      end if

      ! Otherwise: find the first dim (CDL order) of length nod2d, if any.
      target_dim = 0
      do i = 1, ndims
        call ncheck( nf90_inquire_dimension(ncid, dimids(i), len=dimlen), "inq dim" )
        if (dimlen == nod2d) then
          target_dim = i
          exit
        end if
      end do

      if (target_dim > 0) then
        if (ndims == 1) then
          call remap_data_1d(ncid, varid, varname, nod2d, remap, mpi_rank)
        else if (ndims == 2) then
          call remap_data_2d(ncid, varid, varname, dimids, target_dim, &
                             nod2d, remap, mpi_rank)
        else
          write(*,'(A,I0,A,A,I0)') "[rank ", mpi_rank, &
               "] WARNING: skipping >2D var ", trim(varname), " ndims=", ndims
        end if
      end if
    end do

    call ncheck( nf90_close(ncid), "close" )
    te = MPI_Wtime()
    write(*,'(A,I0,A,F8.2,A,A)') "[rank ", mpi_rank, "] done in ", te-ts, " s: ", trim(filename_out)
  end subroutine process_file

  ! ---------------------------------------------------------------------------
  ! Remap an integer address array (src_address or dst_address) iff its
  ! corresponding grid_size equals nod2D. Values are 1-based.
  subroutine remap_address_var(ncid, varid, varname, remap, nod2d, mpi_rank)
    integer, intent(in) :: ncid, varid, remap(:), nod2d, mpi_rank
    character(len=*), intent(in) :: varname
    integer :: addr_dimids(1), nlinks, grid_dimid, grid_size
    integer, allocatable :: addr(:)
    integer :: i, status, oldval
    character(len=32) :: gname

    call ncheck( nf90_inquire_variable(ncid, varid, dimids=addr_dimids), "inq addr dims" )
    call ncheck( nf90_inquire_dimension(ncid, addr_dimids(1), len=nlinks), "inq nlinks" )

    if (varname(1:3) == "src") then
      gname = "src_grid_size"
    else
      gname = "dst_grid_size"
    end if
    status = nf90_inq_dimid(ncid, trim(gname), grid_dimid)
    if (status /= NF90_NOERR) return  ! no such grid_size dimension - skip
    call ncheck( nf90_inquire_dimension(ncid, grid_dimid, len=grid_size), "inq grid_size" )
    if (grid_size /= nod2d) return    ! address points to non-FEOM grid - leave alone

    write(*,'(A,I0,A,A,A,I0)') "[rank ", mpi_rank, "]   remap address ", &
         trim(varname), " nlinks=", nlinks
    allocate(addr(nlinks))
    call ncheck( nf90_get_var(ncid, varid, addr), "get addr" )

    !$omp parallel do default(shared) private(i, oldval)
    do i = 1, nlinks
      oldval = addr(i)
      if (oldval >= 1 .and. oldval <= nod2d) then
        addr(i) = remap(oldval)
      end if
    end do
    !$omp end parallel do

    call ncheck( nf90_put_var(ncid, varid, addr), "put addr" )
    deallocate(addr)
  end subroutine remap_address_var

  ! ---------------------------------------------------------------------------
  subroutine remap_data_1d(ncid, varid, varname, nod2d, remap, mpi_rank)
    integer, intent(in) :: ncid, varid, nod2d, remap(:), mpi_rank
    character(len=*), intent(in) :: varname
    integer :: xtype, i
    real(8), allocatable :: dbuf(:), dnew(:)
    real(4), allocatable :: fbuf(:), fnew(:)
    integer, allocatable :: ibuf(:), inew(:)

    call ncheck( nf90_inquire_variable(ncid, varid, xtype=xtype), "inq xtype" )
    write(*,'(A,I0,A,A)') "[rank ", mpi_rank, "]   remap 1D var ", trim(varname)

    select case (xtype)
    case (NF90_DOUBLE)
      allocate(dbuf(nod2d), dnew(nod2d))
      call ncheck( nf90_get_var(ncid, varid, dbuf), "get dbuf" )
      !$omp parallel do default(shared) private(i)
      do i = 1, nod2d
        dnew(remap(i)) = dbuf(i)
      end do
      !$omp end parallel do
      call ncheck( nf90_put_var(ncid, varid, dnew), "put dbuf" )
      deallocate(dbuf, dnew)
    case (NF90_FLOAT)
      allocate(fbuf(nod2d), fnew(nod2d))
      call ncheck( nf90_get_var(ncid, varid, fbuf), "get fbuf" )
      !$omp parallel do default(shared) private(i)
      do i = 1, nod2d
        fnew(remap(i)) = fbuf(i)
      end do
      !$omp end parallel do
      call ncheck( nf90_put_var(ncid, varid, fnew), "put fbuf" )
      deallocate(fbuf, fnew)
    case (NF90_INT)
      allocate(ibuf(nod2d), inew(nod2d))
      call ncheck( nf90_get_var(ncid, varid, ibuf), "get ibuf" )
      !$omp parallel do default(shared) private(i)
      do i = 1, nod2d
        inew(remap(i)) = ibuf(i)
      end do
      !$omp end parallel do
      call ncheck( nf90_put_var(ncid, varid, inew), "put ibuf" )
      deallocate(ibuf, inew)
    case default
      write(*,'(A,I0,A,A,I0)') "[rank ", mpi_rank, &
           "] WARNING: unsupported xtype for ", trim(varname), xtype
    end select
  end subroutine remap_data_1d

  ! ---------------------------------------------------------------------------
  ! 2D var with one dim of size nod2D. nf90_inquire_variable returns dimids
  ! in Fortran storage order (leftmost = fastest), so target_dim (the index
  ! into dimids where the nod2d-sized dim sits) IS the Fortran dim position.
  subroutine remap_data_2d(ncid, varid, varname, dimids, target_dim, &
                           nod2d, remap, mpi_rank)
    integer, intent(in) :: ncid, varid, dimids(:), target_dim
    integer, intent(in) :: nod2d, remap(:), mpi_rank
    character(len=*), intent(in) :: varname
    integer :: xtype, fortran_target_dim, other_dimid, other_len, i, j
    real(8), allocatable :: db2(:,:), dn2(:,:)
    real(4), allocatable :: fb2(:,:), fn2(:,:)
    integer, allocatable :: ib2(:,:), in2(:,:)

    fortran_target_dim = target_dim

    if (target_dim == 1) then
      other_dimid = dimids(2)
    else
      other_dimid = dimids(1)
    end if
    call ncheck( nf90_inquire_dimension(ncid, other_dimid, len=other_len), "inq other dim" )
    call ncheck( nf90_inquire_variable(ncid, varid, xtype=xtype), "inq xtype 2d" )

    write(*,'(A,I0,A,A,A,I0,A,I0)') "[rank ", mpi_rank, "]   remap 2D var ", &
         trim(varname), " (other_len=", other_len, ", fdim_target=", fortran_target_dim, ")"

    select case (xtype)
    case (NF90_DOUBLE)
      if (fortran_target_dim == 2) then
        ! Fortran shape: (other, nod2d)
        allocate(db2(other_len, nod2d), dn2(other_len, nod2d))
        call ncheck( nf90_get_var(ncid, varid, db2), "get db2" )
        !$omp parallel do default(shared) private(j)
        do j = 1, nod2d
          dn2(:, remap(j)) = db2(:, j)
        end do
        !$omp end parallel do
        call ncheck( nf90_put_var(ncid, varid, dn2), "put db2" )
      else
        ! Fortran shape: (nod2d, other)
        allocate(db2(nod2d, other_len), dn2(nod2d, other_len))
        call ncheck( nf90_get_var(ncid, varid, db2), "get db2" )
        !$omp parallel do default(shared) private(i, j)
        do j = 1, other_len
          do i = 1, nod2d
            dn2(remap(i), j) = db2(i, j)
          end do
        end do
        !$omp end parallel do
        call ncheck( nf90_put_var(ncid, varid, dn2), "put db2" )
      end if
      deallocate(db2, dn2)
    case (NF90_FLOAT)
      if (fortran_target_dim == 2) then
        allocate(fb2(other_len, nod2d), fn2(other_len, nod2d))
        call ncheck( nf90_get_var(ncid, varid, fb2), "get fb2" )
        !$omp parallel do default(shared) private(j)
        do j = 1, nod2d
          fn2(:, remap(j)) = fb2(:, j)
        end do
        !$omp end parallel do
        call ncheck( nf90_put_var(ncid, varid, fn2), "put fb2" )
      else
        allocate(fb2(nod2d, other_len), fn2(nod2d, other_len))
        call ncheck( nf90_get_var(ncid, varid, fb2), "get fb2" )
        !$omp parallel do default(shared) private(i, j)
        do j = 1, other_len
          do i = 1, nod2d
            fn2(remap(i), j) = fb2(i, j)
          end do
        end do
        !$omp end parallel do
        call ncheck( nf90_put_var(ncid, varid, fn2), "put fb2" )
      end if
      deallocate(fb2, fn2)
    case (NF90_INT)
      if (fortran_target_dim == 2) then
        allocate(ib2(other_len, nod2d), in2(other_len, nod2d))
        call ncheck( nf90_get_var(ncid, varid, ib2), "get ib2" )
        !$omp parallel do default(shared) private(j)
        do j = 1, nod2d
          in2(:, remap(j)) = ib2(:, j)
        end do
        !$omp end parallel do
        call ncheck( nf90_put_var(ncid, varid, in2), "put ib2" )
      else
        allocate(ib2(nod2d, other_len), in2(nod2d, other_len))
        call ncheck( nf90_get_var(ncid, varid, ib2), "get ib2" )
        !$omp parallel do default(shared) private(i, j)
        do j = 1, other_len
          do i = 1, nod2d
            in2(remap(i), j) = ib2(i, j)
          end do
        end do
        !$omp end parallel do
        call ncheck( nf90_put_var(ncid, varid, in2), "put ib2" )
      end if
      deallocate(ib2, in2)
    case default
      write(*,'(A,I0,A,A,I0)') "[rank ", mpi_rank, &
           "] WARNING: unsupported 2D xtype for ", trim(varname), xtype
    end select
  end subroutine remap_data_2d

end program reorder_oasis
