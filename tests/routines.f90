module routines
  use ira_mod, only: ira_rp
  implicit none
  public

  type t_settings
     integer :: ntry = 50
     integer :: nfiles = 0
     logical :: log_each = .false.
     logical :: log_file = .false.
     character(len=4096), allocatable :: fnames(:)
     real(ira_rp) :: remove_percent = 0.0_ira_rp
     logical :: repeatable = .true.
     real(ira_rp) :: kmax = 1.2_ira_rp
     ! random distortion added to struc1, in rmsd units (0 = none)
     real(ira_rp) :: distortion = 0.0_ira_rp
     integer :: ndistort = 1
     ! SOFI_bm: reference data, set by '#ref'/'#dataset' list headers or --ref/--dataset
     character(len=4096) :: ref_file = ""
     character(len=256)  :: dataset = ""
     logical :: pre_ih = .false.
   contains
     procedure :: parse_args
  end type t_settings


  ! SOFI reference results (reference/results.dat), rows of one dataset only
  type t_sofi_ref
     integer :: n = 0
     character(len=64), allocatable :: name(:)   ! structure name = xyz basename w/o extension
     character(len=10), allocatable :: pg1(:)    ! pg in column col1 (e.g. SOFI:0.001)
     character(len=10), allocatable :: pg2(:)    ! pg in column col2 (e.g. SOFI:0.05)
   contains
     procedure :: read => sofi_ref_read
     procedure :: find => sofi_ref_find
  end type t_sofi_ref


  type t_sym
     integer :: &
          nbas = 0, &
          n_prin_ax = 0

     character(len=10) :: pg
     real(ira_rp), allocatable :: &
          bas_list(:,:,:), &
          ax_out(:,:), &
          angle_out(:), &
          prin_ax(:,:), &
          dHausdorff_out(:)

     character(len=1), allocatable :: op_out(:)

     integer, allocatable :: &
          perm_list(:,:), &
          n_out(:), &
          p_out(:)
  end type t_sym

contains

  subroutine parse_args( self )
    implicit none
    class( t_settings ), intent(inout) :: self
    integer :: narg, nfiles
    integer :: i, u0, ios
    character(len=4096) :: arg, line
    character(len=4096), allocatable :: tmp(:)
    nfiles = 0
    narg = command_argument_count()

    allocate( tmp(1:max(narg,16)) )
    i = 1
    do while( i <= narg )
       call get_command_argument(i, arg)

       select case( arg )
       case( "--log-file" )
          self%log_file = .true.
          i = i + 1

       case( "--log-each" )
          self%log_each = .true.
          i = i + 1

       case( "--ntry" )
          call get_command_argument(i+1, arg)
          read(arg, *) self%ntry
          i = i + 2

       case( "--non-repeatable" )
          self%repeatable = .false.
          i = i + 1

       case( "--kmax" )
          call get_command_argument( i+1, arg )
          read(arg,*) self%kmax
          i = i + 2

       case( "--remove-percent" )
          call get_command_argument( i+1, arg )
          read(arg,*) self%remove_percent
          i = i + 2

       case( "--distortion" )
          call get_command_argument( i+1, arg )
          read(arg,*) self%distortion
          i = i + 2

       case( "--ndistort" )
          call get_command_argument( i+1, arg )
          read(arg,*) self%ndistort
          i = i + 2

       case( "--ref" )
          call get_command_argument( i+1, self%ref_file )
          i = i + 2

       case( "--dataset" )
          call get_command_argument( i+1, self%dataset )
          i = i + 2

       case( "--pre-ih" )
          self%pre_ih = .true.
          i = i + 1

       case( "--list" )
          ! read filenames from a list file, one per line
          if( i + 1 > narg ) then
             write(*,*) "--list requires a filename"
             error stop 1
          end if
          call get_command_argument(i+1, arg)
          open( newunit=u0, file=trim(arg), status="old", action="read", iostat=ios )
          if( ios /= 0 ) then
             write(*,*) "cannot open list file: "//trim(arg)
             error stop 1
          end if
          do
             read( u0, "(a)", iostat=ios ) line
             if( ios /= 0 ) exit
             line = adjustl(line)
             if( len_trim(line) == 0 ) cycle
             if( line(1:1) == "#" ) then
                call parse_header( line )
                cycle
             end if
             call push( line )
          end do
          close( u0 )
          i = i + 2

       case default
          call push( arg )
          i = i + 1
       end select
    end do
    ! save from tmp to list
    allocate( self%fnames(1:nfiles) )
    self%fnames = tmp(1:nfiles)
    self%nfiles = nfiles
    deallocate(tmp)

  contains

    subroutine push( fname )
      character(len=*), intent(in) :: fname
      character(len=4096), allocatable :: grow(:)
      if( nfiles == size(tmp) ) then
         allocate( grow(1:2*size(tmp)) )
         grow(1:nfiles) = tmp(1:nfiles)
         call move_alloc( grow, tmp )
      end if
      nfiles = nfiles + 1
      tmp(nfiles) = fname
    end subroutine push

    ! '#<key> <value>' header lines of a list file; unknown keys are comments
    subroutine parse_header( hline )
      character(len=*), intent(in) :: hline
      integer :: k
      k = index( hline, " " )
      if( k < 2 ) return
      select case( hline(1:k-1) )
      case( "#ref" )
         self%ref_file = adjustl( hline(k:) )
      case( "#dataset" )
         self%dataset = adjustl( hline(k:) )
      end select
    end subroutine parse_header

  end subroutine parse_args

  ! split line on blanks/tabs. List-directed read can't be used for this:
  ! '/' (as in 'bin_LJ/1.05') terminates a list-directed record.
  ! ntok counts all tokens, only the first size(tok) are stored.
  subroutine split_ws( line, tok, ntok )
    implicit none
    character(len=*), intent(in)  :: line
    character(len=*), intent(out) :: tok(:)
    integer,          intent(out) :: ntok
    integer :: i, i0, n
    ntok = 0
    n = len_trim( line )
    i = 1
    do while( i <= n )
       if( line(i:i) == " " .or. line(i:i) == achar(9) ) then
          i = i + 1
          cycle
       end if
       i0 = i
       do while( i <= n )
          if( line(i:i) == " " .or. line(i:i) == achar(9) ) exit
          i = i + 1
       end do
       ntok = ntok + 1
       if( ntok <= size(tok) ) tok(ntok) = line(i0:i-1)
    end do
  end subroutine split_ws


  ! 'a/b/42.xyz' -> '42'
  function basename_noext( path )result(name)
    implicit none
    character(len=*), intent(in) :: path
    character(:), allocatable :: name
    integer :: i0, i1
    i0 = index( path, "/", back=.true. ) + 1
    i1 = index( path, ".", back=.true. ) - 1
    if( i1 < i0 ) i1 = len_trim( path )   ! no extension (dot was in a dir name)
    name = path(i0:i1)
  end function basename_noext


  ! read reference/results.dat, keep rows whose 1st column equals `dataset`.
  ! Columns are found by their header name (col1, col2, e.g. "SOFI:0.001").
  ! File format, one header line, then one row per structure:
  !   dataset name SYVA:0.001 ... SOFI:0.001 SOFI:0.05 dotp
  !   bin_LJ/1.05  5  D3h ...
  ! ierr: 0 ok; >0 io error; -1 column not found; -2 no rows for dataset
  function sofi_ref_read( self, fname, dataset, col1, col2 )result(ierr)
    implicit none
    class( t_sofi_ref ), intent(out) :: self
    character(len=*),    intent(in)  :: fname, dataset, col1, col2
    integer :: ierr
    integer, parameter :: maxtok = 32
    character(len=64)   :: tok(maxtok)
    character(len=1024) :: line
    integer :: u0, ntok, ic1, ic2, i, ipass, n, ios

    open( newunit=u0, file=trim(fname), status="old", action="read", iostat=ierr )
    if( ierr /= 0 ) then
       write(*,*) "cannot open reference file: '"//trim(fname)//"'"
       return
    end if

    ! header: locate the requested columns
    read( u0, "(a)", iostat=ierr ) line
    if( ierr /= 0 ) then
       write(*,*) "cannot read header of reference file: "//trim(fname)
       close( u0 )
       return
    end if
    call split_ws( line, tok, ntok )
    ic1 = 0
    ic2 = 0
    do i = 1, min( ntok, maxtok )
       if( tok(i) == col1 ) ic1 = i
       if( tok(i) == col2 ) ic2 = i
    end do
    if( ic1 == 0 .or. ic2 == 0 ) then
       write(*,*) "columns '"//col1//"', '"//col2//"' not both in header of "//trim(fname)
       ierr = -1
       close( u0 )
       return
    end if

    ! pass 1 counts the rows of dataset, pass 2 stores them
    do ipass = 1, 2
       n = 0
       do
          read( u0, "(a)", iostat=ios ) line
          if( ios /= 0 ) exit
          call split_ws( line, tok, ntok )
          if( ntok < max( ic1, ic2 ) ) cycle
          if( tok(1) /= dataset ) cycle
          n = n + 1
          if( ipass == 2 ) then
             self%name(n) = tok(2)
             self%pg1(n)  = tok(ic1)
             self%pg2(n)  = tok(ic2)
          end if
       end do
       if( ipass == 1 ) then
          self%n = n
          allocate( self%name(n), self%pg1(n), self%pg2(n) )
          rewind( u0 )
          read( u0, * )   ! skip header
       end if
    end do
    close( u0 )

    ierr = 0
    if( self%n == 0 ) then
       write(*,*) "no rows for dataset '"//trim(dataset)//"' in "//trim(fname)
       ierr = -2
    end if
  end function sofi_ref_read


  ! index of structure `name` in the reference, 0 if absent
  function sofi_ref_find( self, name )result(idx)
    implicit none
    class( t_sofi_ref ), intent(in) :: self
    character(len=*),    intent(in) :: name
    integer :: idx
    do idx = 1, self%n
       if( self%name(idx) == name ) return
    end do
    idx = 0
  end function sofi_ref_find


  function read_xyz( fname, nat, ctyp, pos )result(ios)
    use ira_mod, only: ira_rp
    implicit none
    character(*), intent(in) :: fname
    integer, intent(out) :: nat
    character(len=4), allocatable, intent(out) :: ctyp(:)
    real(ira_rp), allocatable, intent(out) :: pos(:,:)
    integer :: ios
    integer :: u0, i
    open(newunit=u0, file=fname, status="old", iostat=ios)
    if(ios/=0)return
    read(u0,*) nat
    read(u0,*)
    allocate( pos(1:3,1:nat))
    allocate( ctyp(1:nat))
    do i = 1, nat
       read(u0,*) ctyp(i), pos(:,i)
    end do
    close(u0, status="keep")
  end function read_xyz

  ! read two structures from the same file, one after another
  function read_xyz2( fname, nat1, ctyp1, pos1, nat2, ctyp2, pos2 )result(ios)
    use ira_mod, only: ira_rp
    implicit none
    character(*), intent(in) :: fname
    integer, intent(out) :: nat1, nat2
    character(len=4), allocatable, intent(out) :: ctyp1(:), ctyp2(:)
    real(ira_rp), allocatable, intent(out) :: pos1(:,:), pos2(:,:)
    integer :: ios
    integer :: u0, i
    open(newunit=u0, file=fname, status="old", iostat=ios)
    if(ios/=0)return
    read(u0,*) nat1
    read(u0,*)
    allocate( pos1(1:3,1:nat1))
    allocate( ctyp1(1:nat1))
    do i = 1, nat1
       read(u0,*) ctyp1(i), pos1(:,i)
    end do
    read(u0,*) nat2
    read(u0,*)
    allocate( pos2(1:3,1:nat2))
    allocate( ctyp2(1:nat2))
    do i = 1, nat2
       read(u0,*) ctyp2(i), pos2(:,i)
    end do
    close(u0, status="keep")
  end function read_xyz2




  subroutine str_to_int( str_arr1, str_arr2, int_arr1, int_arr2 )

    implicit none
    character(len=*), dimension(:), intent(in) :: str_arr1, str_arr2
    integer, dimension(:), intent(out) :: int_arr1, int_arr2

    integer :: i, j, n1, n2, wlen1, wlen2, wlen
    character(:), allocatable :: old(:)
    logical :: isnew
    integer :: nnew, nnew1, nnew2

    ! if( size(int_arr1) /= size(str_arr1) ) then
    !    write(*,*) "unequal size arrays1 in str_to_int. Stopping"
    !    stop
    ! end if
    ! if( size(int_arr2) /= size(str_arr2) ) then
    !    write(*,*) "unequal size arrays2 in str_to_int. Stopping"
    !    stop
    ! end if

    wlen1 = len(str_arr1(1))
    wlen2 = len(str_arr2(1))
    wlen = max( wlen1, wlen2 )

    n1 = size(int_arr1, 1)
    n2 = size(int_arr2, 1)
    allocate( character(len=wlen)::old(n1+n2) )

    !! check on str_arr1
    old(:) = "xcba"
    nnew = 1
    old(nnew) = str_arr1(1)
    do i = 2, n1
       !! check if element is new
       isnew = .not. any( old .eq. str_arr1(i) )
       if( isnew ) then
          nnew = nnew + 1
          old( nnew ) = str_arr1(i)
       end if
    end do
    !! keep how many were new in str_arr1
    nnew1 = nnew

    !! check on str_arr2
    do i = 1, n2
       !! check if element is new
       isnew = .not. any( old .eq. str_arr2(i) )
       if( isnew ) then
          nnew = nnew + 1
          old( nnew ) = str_arr2(i)
       end if
    end do
    !! keep nnew2
    nnew2 = nnew


    !! assign int_arr1
    do i = 1, n1
       do j = 1, nnew1
          if( str_arr1(i) .eq. old(j) ) int_arr1(i) = j
       end do
    end do

    !! assign int_arr2
    do i = 1, n2
       do j = 1, nnew2
          if( str_arr2(i) .eq. old(j) ) int_arr2(i) = j
       end do
    end do

    deallocate(old)
  end subroutine str_to_int

  function sofi_compute( nat, typ, coords, sym_thr, ierr, prescreen_ih )result(sym)
    use ira_mod, only: nmax => sofi_nmax
    implicit none
    integer, intent(in) :: nat
    integer, intent(in) :: typ(:)
    real(ira_rp), intent(in) :: coords(:,:)
    real(ira_rp), intent(in) :: sym_thr
    integer, intent(out) :: ierr
    logical, intent(in), optional :: prescreen_ih
    type( t_sym ) :: sym

    logical :: prescr_ih
    real(ira_rp) :: gc(3)
    integer :: i
    real(ira_rp), allocatable :: pos(:,:)

    allocate( sym%bas_list(1:3, 1:3, 1:nmax))
    allocate( sym%perm_list(1:nat, 1:nmax))
    allocate( sym%op_out(1:nmax))
    allocate( sym%n_out(1:nmax))
    allocate( sym%p_out(1:nmax))
    allocate( sym%ax_out(1:3, 1:nmax))
    allocate( sym%angle_out(1:nmax))
    allocate( sym%dHausdorff_out(1:nmax))
    allocate( sym%prin_ax(1:3, 1:nmax))
    prescr_ih = .false.
    if(present(prescreen_ih))prescr_ih = prescreen_ih

    allocate(pos, mold=coords)
    gc = sum(coords,2)/nat
    do i = 1, nat
       pos(:,i) = coords(:,i) - gc
    end do

    call sofi_compute_all( nat, typ, pos, sym_thr, prescr_ih, &
         sym%nbas, sym%bas_list, sym%perm_list, &
         sym%op_out, sym%n_out, sym%p_out, &
         sym%ax_out, sym%angle_out, sym%dHausdorff_out, sym%pg, &
         sym%n_prin_ax, sym%prin_ax, ierr )

  end function sofi_compute

  ! remove atoms from 'pos' by furthest distance,
  ! return list of ids which survive
  subroutine remove_portion_d( nat, pos, percent_remove, ids_survive )
    use sorting_module, only: sort
    implicit none
    integer, intent(in) :: nat
    real(ira_rp), intent(in) :: pos(3,nat)
    real(ira_rp), intent(in) :: percent_remove
    integer, allocatable, intent(out) :: ids_survive(:)
    integer :: i, n_remove
    real(ira_rp), allocatable :: d_o(:,:)
    real(ira_rp) :: gc(3)
    integer, allocatable :: ord(:)
    if( allocated(ids_survive))deallocate(ids_survive)
    ! sort by size from origin
    gc = sum(pos,2)/nat
    allocate( d_o(1:2,1:nat))
    do i = 1, nat
       d_o(1,i) = norm2( pos(:,i)-gc )
       d_o(2,i) = real(i,ira_rp)
    end do
    call sort(nat, 2, d_o, 1)
    ord = nint(d_o(2,:))
    ! how many atoms to remove
    n_remove = nint( nat*percent_remove/100.0_ira_rp )
    allocate( ids_survive, source=ord(1:nat-n_remove) )
  end subroutine remove_portion_d

  subroutine clock( time )
    use, intrinsic :: iso_fortran_env, only: int64
    real(ira_rp), intent(out) :: time

    integer( int64 ) :: tick, rate

    call system_clock( tick, rate )
    time = real( tick, kind(time) ) / real( rate, kind(time) )
  end subroutine clock


  subroutine add_distortion( nat, pos, amount )
    ! amount is in rmsd units
    implicit none
    integer, intent(in) :: nat
    real(ira_rp), intent(inout) :: pos(3,nat)
    real(ira_rp), intent(in) :: amount

    real(ira_rp), allocatable :: distortion_vec(:,:)
    integer :: i
    real(ira_rp) :: r(3)

    allocate( distortion_vec(1:3,1:nat) )
    do i = 1, nat
       call random_number( r )
       ! shift to -0.5:0.5
       r = r - [ 0.5_ira_rp, 0.5_ira_rp, 0.5_ira_rp ]
       distortion_vec(:,i) = r
    end do
    ! normalize such that rmsd of distortion is 'amount'
    ! rmsd has a sqrt(nat) inside
    distortion_vec = distortion_vec/norm2(distortion_vec) * amount * sqrt(real(nat, ira_rp))
    pos = pos + distortion_vec
    deallocate( distortion_vec )
  end subroutine add_distortion

end module routines
