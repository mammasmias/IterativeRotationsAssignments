!!
!! Copyright (C) 2021, MAMMASMIAS Consortium
!! Written by: Miha Gunde
!!
!! SPDX-License-Identifier: GPL-3.0-or-later
!! SPDX-License-Identifier: Apache-2.0
!! See the file LICENSE.txt for further information.
!!
!! Unless required by applicable law or agreed to in writing, software
!! distributed under the License is distributed on an "AS IS" BASIS,
!! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
!! See the License for the specific language governing permissions and
!! limitations under the License.
!!


! CShDA: Constrained Shortest Distance Assignment.
!
! Words used in this file:
!  - row:      an atom of conf 1 (a row of the distance matrix of the old code).
!  - slot:     the index of a type in the list of distinct types of conf 2
!              (typ_list), in the order in which the types first appear in typ2.
!  - segment:  the atoms of conf 2 of one type, stored next to each other in the
!              sorted copy of conf 2 (x2, y2, z2): positions
!              typ_start(slot) .. typ_start(slot+1)-1.
!  - proposal: the atom of conf 2 that a row currently asks for (prop_pos, prop_d2).
!  - holder:   the row that currently has an atom of conf 2.
!
! Call tree:
!  cshda, cshda_rot -> c_run
!     c_run -> struc2_toarrays    sorted copy of conf 2, one segment per type
!               -> c_prescreen    early exit: a row with no atom of its type near
!               -> c_assign       the assignment, one row after the other
!                    -> c_row        squared distances of one row to its segment
!                    -> c_firstmin   the first proposal of a row (its nearest atom)
!                    -> c_lexnext    the next proposal after a refusal
!  cshda_from_cost, cshda_pbc -> c_da_matrix (the same process on a given matrix)
!                                   -> c_lexnext
!
! What CShDA computes: each atom i of conf 1 "proposes" to the closest atom j of
! conf 2 (same type) that has not refused it yet. If j is free, i takes it; if
! j is held by k, the one closer to j keeps it (ties: the newcomer i wins), and
! the loser is refused j for good and proposes again. Rows are inserted in order
! 1..nat1, a displaced row is re-inserted at once. This is Gale-Shapley deferred
! acceptance with both sides ranking by the same distance; on distinct distances
! the result is the greedy "closest pair first" assignment.
! CShDA thus computes the greedy matching (the lexicographic-min assignment)
! using row-proposing deferred acceptance.
!
module m_cshda

  implicit none
  private
  public :: cshda, cshda_rot, cshda_from_cost, cshda_pbc


  ! number of atms in block of the row minima
  ! fits in L1
  integer, parameter, private :: blk_len = 64

contains

  !> @details
  !! Linear Assignment Problem (LAP) algorithm:
  !! Constrained Shortest Distance Assignment (CShDA).
  !!
  !! Assign atoms of configuration 1 to atoms of configuration 2 based on
  !! the CShDA algorithm.
  !!
  !! @note
  !!  WARNING nat1 must be lower or equal nat2!
  !!
  !!================================================
  !! @param[in]    nat1    -> number of atoms in conf 1;
  !! @param[in]    typ1    -> atomic types in conf 1;
  !! @param[in]    coords1 -> coordinates of conf 1;
  !! @param[in]    nat2    -> number of atoms in conf 2;
  !! @param[in]    typ2    -> atomic types in conf 2;
  !! @param[in]    coords2 -> coordinates of conf 2;
  !! @param[in]    some_threshold -> threshold for the Hausdorff distance, used for early exit;
  !! @param[out]   found   -> list of assigned atoms of conf 2 to conf 1:
  !!                          e.g. found(3) = 9 means atom 3 from conf 1 is assigned
  !!                          to atom 9 in conf 2;
  !! @param[out]   dists   -> distances from atom i in conf 1 to atom found(i) in conf 2;
  !!
  subroutine cshda( nat1, typ1, coords1, &
                    nat2, typ2, coords2, &
                    some_threshold, found, dists )
    use ira_precision
    implicit none
    integer(ip),                  intent(in) :: nat1
    integer(ip), dimension(nat1), intent(in) :: typ1
    real(rp), dimension(3,nat1),  intent(in) :: coords1
    integer(ip),                  intent(in) :: nat2
    integer(ip), dimension(nat2), intent(in) :: typ2
    real(rp), dimension(3,nat2),  intent(in) :: coords2
    real(rp),                     intent(in) :: some_threshold
    integer(ip), dimension(nat2), intent(out) :: found
    real(rp), dimension(nat2),    intent(out) :: dists
    call c_run( nat1, typ1, coords1, &
                    nat2, typ2, coords2, &
                    some_threshold, found, dists )
  end subroutine cshda



  ! cshda on conf 1 rotated by rmat: coords1(:,i) -> rmat . coords1(:,i).
  ! The same as rotating coords1 first and calling cshda (up to the rounding of the
  ! rotation), but the early-exit screening rotates only the rows it looks at.
  ! @param[in]    rmat    -> 3x3 rotation applied to coords1;
  ! other arguments as in cshda.
  subroutine cshda_rot( nat1, typ1, coords1, &
                        nat2, typ2, coords2, &
                        some_threshold, found, dists, rmat )
    use ira_precision
    implicit none
    integer(ip),                  intent(in) :: nat1
    integer(ip), dimension(nat1), intent(in) :: typ1
    real(rp), dimension(3,nat1),  intent(in) :: coords1
    integer(ip),                  intent(in) :: nat2
    integer(ip), dimension(nat2), intent(in) :: typ2
    real(rp), dimension(3,nat2),  intent(in) :: coords2
    real(rp),                     intent(in) :: some_threshold
    integer(ip), dimension(nat2), intent(out) :: found
    real(rp), dimension(nat2),    intent(out) :: dists
    real(rp), dimension(3,3),     intent(in) :: rmat
    call c_run( nat1, typ1, coords1, &
                    nat2, typ2, coords2, &
                    some_threshold, found, dists, rmat )
  end subroutine cshda_rot



  ! The driver of cshda and cshda_rot: conf 2 by type, the screen on it, and the
  ! assignment if the screen passes. All work arrays are allocatable (heap); those of
  ! the assignment are allocated only after a passed screen.
  ! @param[in]   nat1, typ1, coords1 -> conf 1, as in cshda;
  ! @param[in]   nat2, typ2, coords2 -> conf 2, as in cshda;
  ! @param[in]   thr   -> the threshold on the Hausdorff distance (some_threshold);
  ! @param[out]  found, dists -> as in cshda. found = 0, dists = huge on early exit,
  !                    when no assignment exists, or when its Hausdorff distance is
  !                    > thr (the exit inside the assignment);
  ! @param[in]   rmat (optional) -> conf 1 rotated, coords1(:,i) -> rmat . coords1(:,i).
  subroutine c_run( &
       nat1, typ1, coords1, &
       nat2, typ2, coords2, &
       thr, found, dists, rmat )
    use ira_precision
    implicit none
    integer(ip), intent(in) :: nat1
    integer(ip), intent(in) :: typ1(nat1)
    real(rp),    intent(in) :: coords1(3,nat1)
    integer(ip), intent(in) :: nat2
    integer(ip), intent(in) :: typ2(nat2)
    real(rp),    intent(in) :: coords2(3,nat2)
    real(rp),    intent(in) :: thr
    integer(ip), intent(out) :: found(nat2)
    real(rp),    intent(out) :: dists(nat2)
    real(rp), intent(in), optional :: rmat(3,3)
    ! struc2 by typ
    integer(ip) :: ntyp
    integer(ip), allocatable :: typ_list(:), typ_start(:), idx2(:)
    real(rp),    allocatable :: x2(:), y2(:), z2(:)
    ! work arrays of the assignment
    integer(ip), allocatable :: slot1(:), prop_pos(:), holder(:)
    real(rp),    allocatable :: prop_d2(:), row_d2(:), blk_min2(:)
    ! conf 1 rotated (cshda_rot only)
    real(rp),    allocatable :: coords1_rot(:,:)
    integer(ip) :: i
    logical :: success


    allocate( x2(nat2), y2(nat2), z2(nat2), idx2(nat2), typ_list(nat2), typ_start(nat2+1) )
    ! set struc2 as array
    call struc2_toarrays( nat2, typ2, coords2, ntyp, typ_list, typ_start, x2, y2, z2, idx2 )

    ! first early exit: some row has no atom of its type within thr
    if( .not. c_prescreen( nat1, typ1, coords1,  &
                            nat2, ntyp, typ_list, typ_start, x2, y2, z2, &
                            thr, rmat ) ) then
       found(:) = 0
       dists(:) = huge(1.0_rp)
       return
    end if

    ! work arrays for assign
    allocate( holder(nat2), row_d2(nat2), blk_min2((nat2+blk_len-1)/blk_len), &
              slot1(nat1), prop_pos(nat1), prop_d2(nat1) )
    !
    if( present(rmat) ) then
       ! rotate conf 1 once; the assignment then works on the rotated copy
       allocate( coords1_rot(3,nat1) )
       do i = 1, nat1
          call c_rotate( rmat, coords1(1,i), coords1(2,i), coords1(3,i), &
                         coords1_rot(1,i), coords1_rot(2,i), coords1_rot(3,i) )
       end do
       call c_assign( nat1, typ1, coords1_rot, &
                      nat2, ntyp, typ_list, typ_start, x2, y2, z2, &
                      idx2, thr, found, dists, success, &
                      slot1, prop_pos, prop_d2, holder, row_d2, blk_min2 )
    else
       ! work directly on input coords1
       call c_assign( nat1, typ1, coords1, &
                      nat2, ntyp, typ_list, typ_start, x2, y2, z2, &
                      idx2, thr, found, dists, success, &
                      slot1, prop_pos, prop_d2, holder, row_d2, blk_min2 )
    end if

    ! no assignment, or the exit inside the assignment: the same output as the screen
    if( .not. success ) then
       found(:) = 0
       dists(:) = huge(1.0_rp)
    end if


  end subroutine c_run


  ! find slot of type t in typ_list(1:ntyp).
  ! return the slot where: typ_list(slot) == t, or 0 if t not in list
  function c_type_slot( t, ntyp, typ_list ) result(slot)
    use ira_precision
    implicit none
    integer(ip), intent(in) :: t
    integer(ip), intent(in) :: ntyp
    integer(ip), intent(in) :: typ_list(ntyp)
    integer(ip) :: slot
    integer(ip) :: k
    slot = 0
    do k = 1, ntyp
       if( typ_list(k) == t ) then
          slot = k
          return
       end if
    end do
  end function c_type_slot


  ! write struc 2 as arrays sorted by typ
  ! (x2, y2, z2 separate, so the distance loops have unit stride,
  ! and avoid branching if for testing the type).
  ! The order is: within a type, keep the order of coords2.
  ! method: count the atoms of each type, turn counts into
  ! start positions, and put every atom in place
  ! @param[in]   nat2      -> number of atoms in conf 2;
  ! @param[in]   typ2      -> atomic types in conf 2;
  ! @param[in]   coords2   -> coordinates of conf 2;
  ! @param[out]  ntyp      -> number of distinct types in conf 2;
  ! @param[out]  typ_list  -> typ_list(1:ntyp): the distinct types, in the order in
  !                           which they first appear in typ2 (the slot of a type is
  !                           its index here);
  ! @param[out]  typ_start -> typ_start(1:ntyp+1): the atoms of slot s are at positions
  !                           typ_start(s) .. typ_start(s+1)-1 of x2, y2, z2, idx2;
  ! @param[out]  x2, y2, z2 -> coordinates of conf 2 in the sorted order;
  ! @param[out]  idx2      -> idx2(pos): the index in coords2 of the atom at position pos.
  subroutine struc2_toarrays( &
       nat2, typ2, coords2, &
       ntyp, typ_list, typ_start, x2, y2, z2, idx2 )
    use ira_precision
    implicit none
    integer(ip), intent(in) :: nat2
    integer(ip), intent(in) :: typ2(nat2)
    real(rp),    intent(in) :: coords2(3,nat2)
    integer(ip), intent(out) :: ntyp
    integer(ip), intent(out) :: typ_list(nat2)
    integer(ip), intent(out) :: typ_start(nat2+1)
    real(rp), intent(out) :: x2(nat2)
    real(rp), intent(out) :: y2(nat2)
    real(rp), intent(out) :: z2(nat2)
    integer(ip), intent(out) :: idx2(nat2)
    !
    integer(ip) :: j, slot, pos, n_of_typ

    ! get the ntypes and typ list
    ntyp = 0
    slot = 0
    do j = 1, nat2
       ! reset slot only if next atm is actually different from prev slot
       if( slot > 0 ) then
          if( typ_list(slot) /= typ2(j) ) slot = 0
       end if
       ! get slot index for this typ
       if( slot == 0 ) slot = c_type_slot( typ2(j), ntyp, typ_list )
       ! returned 0: new typ
       if( slot == 0 ) then
          ! add/zero new data
          ntyp = ntyp + 1
          typ_list(ntyp) = typ2(j)
          typ_start(ntyp) = 0
          slot = ntyp
       end if
       ! count how many for this slot (cumsum kinda..)
       typ_start(slot) = typ_start(slot) + 1
    end do

    ! get the start positions for each typ from cumsum
    pos = 1
    do slot = 1, ntyp
       n_of_typ = typ_start(slot)
       typ_start(slot) = pos
       pos = pos + n_of_typ
    end do
    typ_start(ntyp+1) = pos

    ! set positions and idx2
    do j = 1, nat2
       ! slot idx for typ
       slot = c_type_slot( typ2(j), ntyp, typ_list )
       ! starting position for this slot
       pos = typ_start(slot)
       ! move it up by 1, for next. temporarily.
       typ_start(slot) = pos + 1
       ! set positions
       x2(pos) = coords2(1,j)
       y2(pos) = coords2(2,j)
       z2(pos) = coords2(3,j)
       ! save the idx for backward transform
       idx2(pos) = j
    end do
    ! reset typ_start back
    do slot = ntyp, 2, -1
       typ_start(slot) = typ_start(slot-1)
    end do
    if( ntyp > 0 ) typ_start(1) = 1
  end subroutine struc2_toarrays

  ! most of the time, cshda called by ira will early-return.
  ! This routine makes this as fast as possible without the assignment.
  ! Since we enter with conf2 sorted per typ, a row i scans
  ! only the segment of its equal typ.
  ! Like this we avoid branching if() for typ test, and the code vectorises.
  ! Return .true. if every row of conf1 has an atom of its typ in conf2 within thr.
  ! Test from last atom, since it has higher chance of being off (faster exit).
  function c_prescreen( &
       nat1, typ1, coords1, &
       nat2, ntyp, typ_list, typ_start, x2, y2, z2, &
       some_threshold, rmat ) result(passed)
    use ira_precision
    implicit none
    integer(ip), intent(in) :: nat1
    integer(ip), intent(in) :: typ1(nat1)
    real(rp),    intent(in) :: coords1(3,nat1)
    integer(ip), intent(in) :: nat2
    integer(ip), intent(in) :: ntyp
    integer(ip), intent(in) :: typ_list(ntyp)
    integer(ip), intent(in) :: typ_start(ntyp+1)
    real(rp),    intent(in) :: x2(nat2)
    real(rp),    intent(in) :: y2(nat2)
    real(rp),    intent(in) :: z2(nat2)
    real(rp),    intent(in) :: some_threshold
    real(rp), optional, intent(in) :: rmat(3,3)
    logical :: passed
    !
    real(rp), parameter :: big = huge(1.0_rp)
    integer(ip), parameter :: chunk_len = 32
    real(rp) :: thr2, xi, yi, zi, chunk_min2
    integer(ip) :: i, slot, q, chunk_first, chunk_last
    logical :: near
    ! thr at, or above this mean "no threshold". Its square could overflow (+Inf)
    real(rp), parameter :: thr_no_limit = sqrt( huge(1.0_rp) )/2


    thr2 = big
    ! massage the some_threshold a bit, since due to finite arithmetic it can happen:
    ! thr2 <= some_threshold**2
    if( some_threshold < thr_no_limit ) thr2 = ( some_threshold*(1.0_rp+1e-12_rp) )**2

    passed = .false.
    ! in reverse order, since atoms at end are more likely to fail
    do i = nat1, 1, -1
       ! find slot of typ1
       slot = c_type_slot( typ1(i), ntyp, typ_list )
       if( slot == 0 ) return ! typ completely absent
       ! pre-rotate
       if( present(rmat) )then
          call c_rotate( rmat, coords1(1,i), coords1(2,i), coords1(3,i), xi, yi, zi )
       else
          xi = coords1(1,i)
          yi = coords1(2,i)
          zi = coords1(3,i)
       end if
       ! segment of this typ, work in chunks of 32
       near = .false.
       chunk_: do chunk_first = typ_start(slot), typ_start(slot+1)-1, chunk_len
          ! last idx in the chunk
          chunk_last = min( chunk_first+chunk_len-1, typ_start(slot+1)-1 )
          chunk_min2 = big
          ! compute min distance in chunk
          do q = chunk_first, chunk_last
             chunk_min2 = min( chunk_min2, (xi-x2(q))**2 + (yi-y2(q))**2 + (zi-z2(q))**2 )
          end do
          if( chunk_min2 <= thr2 ) then
             ! we got an atom within thr, exit chunk
             near = .true.
             exit chunk_
          end if
       end do chunk_
       ! the early-exit: no atom in conf2 is within thr of i in conf1
       if( .not. near ) return
    end do
    ! if we reach the, the prescreen is passed and we should do full calc
    ! of assignment
    passed = .true.
  end function c_prescreen

  ! r = rmat.v, written out.
  ! Not matmul, since for 3-vectors it can be runtime call or heap temporary
  ! depending on compiler.
  ! return rotated vector by components x,y,z
  subroutine c_rotate( rmat, vx,vy,vz, x,y,z )
    use ira_precision
    implicit none
    real(rp), intent(in)  :: rmat(3,3)
    real(rp), intent(in) :: vx, vy, vz
    real(rp), intent(out) :: x, y, z
    x = rmat(1,1)*vx + rmat(1,2)*vy + rmat(1,3)*vz
    y = rmat(2,1)*vx + rmat(2,2)*vy + rmat(2,3)*vz
    z = rmat(3,1)*vx + rmat(3,2)*vy + rmat(3,3)*vz
  end subroutine c_rotate

  ! The assignment of cshda:
  ! - Rows enter in the order 1..nat1
  ! - A row proposes to the nearest atom of its type that has not refused it yet
  ! - a free atom is taken
  ! - a held atom goes to the closer of the two rows (equal distance: the newcomer),
  !   and the other row is refused that atom for good, and proposes again at once.
  ! - Then the next row enters.
  ! Work arrays are dummies (no aliasing between them: the loops vectorise).
  ! @param[in]   nat1, typ1, coords1 -> conf 1 (already rotated, if at all);
  ! @param[in]   nat2   -> number of atoms in conf 2;
  ! @param[in]   ntyp, typ_list, typ_start, x2, y2, z2, idx2 -> conf 2 by type;
  ! @param[in]   thr    -> the threshold on the Hausdorff distance;
  ! @param[out]  found, dists -> as in cshda; set only when success;
  ! @param[out]  success -> .false. when no assignment exists (a type has more atoms in
  !                         conf 1 than in conf 2, or is absent from it), or when a row
  !                         proposes at a distance > thr (the Hausdorff distance would
  !                         be > thr);
  ! work arrays allocated by caller (contents on return: no use to the caller):
  ! @param[out]  slot1    -> slot1(i): the slot of the type of row i;
  ! @param[out]  prop_pos -> prop_pos(i): the current proposal of row i, as a position
  !                          inside the segment of its type (1 = the first atom of the
  !                          type); 0 when the row has no atom left;
  ! @param[out]  prop_d2  -> prop_d2(i): its squared distance;
  ! @param[out]  holder   -> holder(pos): the row holding the atom at position pos of
  !                          the sorted conf 2, 0 if free;
  ! @param[out]  row_d2   -> squared distances of one row to its segment (c_row);
  ! @param[out]  blk_min2 -> the minimum of each block of blk_len of row_d2.
  subroutine c_assign( &
       nat1, typ1, coords1, &
       nat2, ntyp, typ_list, typ_start, x2, y2, z2, idx2, &
       thr, found, dists, success, slot1, prop_pos, prop_d2, holder, row_d2, blk_min2 )
    use ira_precision
    implicit none
    integer(ip), intent(in) :: nat1
    integer(ip), intent(in) :: typ1(nat1)
    real(rp),    intent(in) :: coords1(3,nat1)
    integer(ip), intent(in) :: nat2
    integer(ip), intent(in) :: ntyp
    integer(ip), intent(in) :: typ_list(ntyp)
    integer(ip), intent(in) :: typ_start(ntyp+1)
    real(rp),    intent(in) :: x2(nat2)
    real(rp),    intent(in) :: y2(nat2)
    real(rp),    intent(in) :: z2(nat2)
    integer(ip), intent(in) :: idx2(nat2)
    real(rp),    intent(in) :: thr
    integer(ip), intent(out) :: found(nat2)
    real(rp),    intent(out) :: dists(nat2)
    logical,     intent(out) :: success
    integer(ip), intent(out) :: slot1(nat1)
    integer(ip), intent(out) :: prop_pos(nat1)
    real(rp),    intent(out) :: prop_d2(nat1)
    integer(ip), intent(out) :: holder(nat2)
    real(rp),    intent(out) :: row_d2(nat2)
    real(rp),    intent(out) :: blk_min2((nat2+blk_len-1)/blk_len)
    real(rp), parameter :: big = huge(1.0_rp)
    integer(ip) :: i, j, k
    integer(ip) :: new_row    ! the row that enters next, 1..nat1
    integer(ip) :: row        ! the row that proposes now (new_row, or a displaced row)
    integer(ip) :: old_row    ! the row holding the atom that row asks for
    integer(ip) :: pos        ! position of that atom in the sorted conf 2
    integer(ip) :: seg_off    ! the segment of the type of row: positions
    integer(ip) :: seg_len    !   seg_off+1 .. seg_off+seg_len of the sorted conf 2

    success = .false.
    ! check if typ2 has equal typs
    do i = 1, nat1
       slot1(i) = c_type_slot( typ1(i), ntyp, typ_list )
       if( slot1(i) == 0 ) return
    end do

    holder(:) = 0
    do new_row = 1, nat1
       row = new_row
       ! first proposal: nearest atm of its type
       ! get segment
       seg_off = typ_start( slot1(row) ) - 1
       seg_len = typ_start( slot1(row)+1 ) - typ_start( slot1(row) )
       ! compute distances for row (segment)
       call c_row( seg_len, coords1(1,row), coords1(2,row), coords1(3,row), &
            x2(seg_off+1:seg_off+seg_len), &
            y2(seg_off+1:seg_off+seg_len), &
            z2(seg_off+1:seg_off+seg_len), &
            row_d2, blk_min2 )
       call c_firstmin( seg_len, row_d2, blk_min2, prop_pos(row), prop_d2(row) )

       ! loop until the proposing row gets a free atm
       row_prop_: do
          ! every atm of the typ refused this row
          ! (happens when number of atms of each typ different in conf1 and conf2)
          if( prop_pos(row) == 0 ) return
          ! second early exit
          if( sqrt(prop_d2(row)) > thr ) return

          ! current idx
          pos = seg_off + prop_pos(row)
          ! its current holder
          old_row = holder(pos)
          ! atm is free
          if( old_row == 0 ) then
             holder(pos) = row
             exit row_prop_
          end if
          ! row is closer than old_row
          if( prop_d2(old_row) >= prop_d2(row) ) then
             ! refuse old_row, row take atom
             holder(pos) = row
             row = old_row
          end if
          ! else old_row is closer, keeps it, row is refused

          ! next proposal of row:
          seg_off = typ_start(slot1(row)) - 1
          seg_len = typ_start(slot1(row)+1) - typ_start(slot1(row))
          call c_row( seg_len, coords1(1,row), coords1(2,row), coords1(3,row), &
            x2(seg_off+1:seg_off+seg_len), &
            y2(seg_off+1:seg_off+seg_len), &
            z2(seg_off+1:seg_off+seg_len), &
            row_d2, blk_min2 )
          call c_lexnext( seg_len, row_d2, prop_pos(row), prop_d2(row) )
       end do row_prop_
    end do

    ! every row has a proposal, back to idx of coords2
    do i = 1, nat1
       found(i) = idx2( typ_start(slot1(i)) - 1 + prop_pos(i) )
       dists(i) = sqrt( prop_d2(i) )
    end do
    ! atms of struc2 not assigned
    if( nat2 > nat1 ) then
       holder(:) = 0
       do i = 1, nat1
          holder( found(i) ) = 1
       end do
       k = nat1
       do j = 1, nat2
          if( holder(j) /= 0 ) cycle
          k = k + 1
          found(k) = j
       end do
       ! unassigned, return big dists
       dists(nat1+1:nat2) = sqrt(big)
    end if
    success = .true.
  end subroutine c_assign


  ! Squared distances from one atom (x1,y1,z1) to the n atoms (x2,y2,z2), and the
  ! minimum of each block of blk_len of them.
  ! @param[in]   n          -> number of atoms in (x2,y2,z2) (one segment);
  ! @param[in]   x1, y1, z1 -> the atom of conf 1 (the row);
  ! @param[in]   x2, y2, z2 -> the atoms of conf 2 of the same type;
  ! @param[out]  row_d2     -> row_d2(q): squared distance to atom q;
  ! @param[out]  blk_min2   -> blk_min2(b): the minimum of row_d2 over block b, that is
  !                            over q = (b-1)*blk_len+1 .. min(b*blk_len, n).
  subroutine c_row(n, x1, y1, z1, x2, y2, z2, row_d2, blk_min2 )
    use ira_precision
    implicit none
    integer(ip), intent(in)  :: n
    real(rp),    intent(in)  :: x1, y1, z1, x2(n), y2(n), z2(n)
    real(rp),    intent(out) :: row_d2(n), blk_min2((n+blk_len-1)/blk_len)
    integer(ip) :: q, blk_first, iblk
    real(rp) :: dx, dy, dz, d2, blk_min

    iblk = 0
    do blk_first = 1, n, blk_len
       blk_min = huge(1.0_rp)
       ! fill and minimum in one loop
       do q = blk_first, min( blk_first+blk_len-1, n )
          dx = x1 - x2(q)
          dy = y1 - y2(q)
          dz = z1 - z2(q)
          d2 = dx*dx + dy*dy + dz*dz
          row_d2(q) = d2
          blk_min = min( blk_min, d2 )
       end do
       iblk = iblk + 1
       blk_min2(iblk) = blk_min
    end do
  end subroutine c_row


  ! The first position of the minimum of row_d2 (= minloc): the smallest block
  ! minimum, the first block that has it, then a scan of that block only.
  ! @param[in]   n        -> length of row_d2;
  ! @param[in]   row_d2   -> squared distances of a row (c_row);
  ! @param[in]   blk_min2 -> their block minima (c_row);
  ! @param[out]  pos      -> the first q with row_d2(q) = minimum;
  ! @param[out]  d2       -> that minimum.
  subroutine c_firstmin( n, row_d2, blk_min2, pos, d2 )
    use ira_precision
    implicit none
    integer(ip), intent(in) :: n
    real(rp),    intent(in) :: row_d2(n)
    real(rp),    intent(in) :: blk_min2((n+blk_len-1)/blk_len)
    integer(ip), intent(out) :: pos
    real(rp),    intent(out) :: d2
    integer(ip) :: q, iblk, nblk

    nblk = (n+blk_len-1)/blk_len
    ! the smallest block minimum
    d2 = huge(1.0_rp)
    do iblk = 1, nblk
       d2 = min( d2, blk_min2(iblk) )
    end do
    ! the first block that has it
    do iblk = 1, nblk
       if( blk_min2(iblk) == d2 ) exit
    end do
    ! the first position in that block
    do q = (iblk-1)*blk_len+1, min( iblk*blk_len, n )
       if( row_d2(q) == d2 ) exit
    end do
    pos = q
  end subroutine c_firstmin


  ! The next proposal of a row after a refusal. The row proposes in the order
  ! (row_d2(q), q), and every refused entry comes before its last proposal in that
  ! order, so the entries not refused yet are exactly those after the last proposal
  ! (last_d2, last_pos): row_d2(q) > last_d2, or row_d2(q) = last_d2 with q > last_pos.
  ! The next proposal is the smallest of them, the first one on a tie.
  ! Each block is split at last_pos: up to last_pos an entry equal to last_d2 is
  ! refused (<=), after it not (<). (One loop with "d2 < last_d2 .or. (d2 == last_d2
  ! .and. q <= last_pos)" stays scalar in gfortran: a 32-bit index compared in a mask
  ! on doubles.) Entries >= huge are never proposed.
  ! @param[in]     n      -> length of row_d2;
  ! @param[in]     row_d2 -> the values of the row (squared distances, or costs);
  ! @param[inout]  pos    -> in: the last proposal (0 with d2 = -huge: none yet, then
  !                          the result is the first minimum); out: the next one, 0
  !                          when there is none;
  ! @param[inout]  d2     -> in: row_d2(pos) of the last proposal; out: of the next
  !                          one, huge when there is none.
  subroutine c_lexnext( n, row_d2, pos, d2 )
    use ira_precision
    implicit none
    integer(ip), intent(in)    :: n
    real(rp),    intent(in)    :: row_d2(n)
    integer(ip), intent(inout) :: pos
    real(rp),    intent(inout) :: d2
    real(rp), parameter :: big = huge(1.0_rp)
    integer(ip) :: q, blk_first, blk_last, best_blk_first, last_pos
    real(rp) :: last_d2, blk_min, best_d2, v

    last_pos = pos
    last_d2 = d2
    best_d2 = big
    best_blk_first = 0 ! the first position of the block that has best_d2
    do blk_first = 1, n, blk_len
       blk_last = min( blk_first+blk_len-1, n )
       ! the minimum over the block of the entries not refused yet (refused: big)
       blk_min = big
       do q = blk_first, min( blk_last, last_pos ) ! up to the last proposal
          v = row_d2(q)
          if( v <= last_d2 ) v = big
          blk_min = min( blk_min, v )
       end do
       do q = max( blk_first, last_pos+1 ), blk_last ! after it
          v = row_d2(q)
          if( v < last_d2 ) v = big
          blk_min = min( blk_min, v )
       end do
       if( blk_min < best_d2 ) then ! strict: the first block wins
          best_d2 = blk_min
          best_blk_first = blk_first
       end if
    end do

    pos = 0
    d2 = big
    if( best_blk_first == 0 ) return ! nothing left
    ! the first position in that block with the value, not refused
    do q = best_blk_first, min( best_blk_first+blk_len-1, n )
       v = row_d2(q)
       if( v == best_d2 .and. (v > last_d2 .or. q > last_pos) ) exit
    end do
    pos = q
    d2 = best_d2
  end subroutine c_lexnext


  !> @details
  !! Linear Assignment Problem (LAP) algorithm:
  !! Constrained Shortest Distance Assignment (CShDA).
  !! Solve it based on given cost matrix.
  !!
  !! Assign atoms of configuration 1 to atoms of configuration 2 based on
  !! the CShDA algorithm.
  !!
  !! The same deferred acceptance as cshda (see there), on the columns of cost: column i
  !! is read in place, nothing is copied, and the proposals of a column come in the
  !! order (cost, j) from c_lexnext.
  !! Entries >= huge(1.0) are not allowed pairs. When some atom of conf 1 is left with
  !! no allowed entry (or n1 > n2), there is no assignment: found = 0, dists = huge.
  !! Costs must not be NaN.
  !!
  !! @note
  !!  WARNING nat1 must be lower or equal nat2!
  !!
  !!================================================
  !! @param[in]    n2    -> dimension 1 (rows) of cost matrix (number of atoms in conf 2);
  !! @param[in]    n1    -> dimension 2 (columns) of cost matrix (number of atoms in conf 1);
  !! @param[in]    cost[n2,n1] -> the cost matrix to assign:
  !!                              cost(j,i) = cost of j \in struc2 -> i \in struc1
  !! @param[out]   found   -> list of assigned atoms of conf 2 to conf 1:
  !!                          e.g. found(3) = 9 means atom 3 from conf 1 is assigned
  !!                          to atom 9 in conf 2; found(n1+1:n2) are the atoms of
  !!                          conf 2 left over, in increasing order;
  !! @param[out]   dists   -> assigned values of the cost matrix, i.e.:
  !!                          distances from atom i in conf 1 to atom found(i) in conf 2;
  !!                          dists(n1+1:n2) = huge;
  !!
  subroutine cshda_from_cost( n2, n1, cost, found, dists )
    use ira_precision
    implicit none
    integer(ip), intent(in) :: n2
    integer(ip), intent(in) :: n1
    real(rp), intent(in) :: cost(n2,n1)
    integer(ip), intent(out) :: found(n2)
    real(rp), intent(out) :: dists(n2)
    integer(ip), allocatable :: prop_pos(:), holder(:)
    real(rp),    allocatable :: prop_cost(:)
    integer(ip) :: i, j, k
    logical :: ok

    found(:) = 0
    dists(:) = huge(dists)
    allocate( prop_pos(max(1,n1)), prop_cost(max(1,n1)), holder(max(1,n2)) )
    call c_da_matrix( n2, n1, cost, prop_pos, prop_cost, holder, ok )
    if( .not. ok ) return
    ! every column holds its last proposal
    do i = 1, n1
       found(i) = prop_pos(i)
       dists(i) = prop_cost(i)
    end do
    if( n1 == n2 ) return
    ! the atoms of conf 2 not assigned, in increasing order, after the assigned ones
    k = n1
    do j = 1, n2
       if( holder(j) /= 0 ) cycle
       k = k + 1
       found(k) = j
    end do
  end subroutine cshda_from_cost


  ! Deferred acceptance on the columns of a matrix cost(n2,n1)
  subroutine c_da_matrix( n2, n1, cost, prop_pos, prop_cost, holder, ok )
    use ira_precision
    implicit none
    integer(ip), intent(in)  :: n2, n1
    real(rp),    intent(in)  :: cost(n2,n1)
    integer(ip), intent(out) :: prop_pos(n1), holder(n2)
    real(rp),    intent(out) :: prop_cost(n1)
    logical,     intent(out) :: ok
    integer(ip) :: new_col    ! the column that enters next, 1..n1
    integer(ip) :: col        ! the column that proposes now
    integer(ip) :: old_col    ! the column holding the atom that col asks for
    integer(ip) :: j          ! that atom of conf 2

    ok = .false.
    if( n1 > n2 ) return
    holder(:) = 0
    do new_col = 1, n1
       col = new_col
       ! no proposal yet: c_lexnext then gives the first minimum
       prop_pos(col) = 0
       prop_cost(col) = -huge(1.0_rp)
       do
          call c_lexnext( n2, cost(:,col), prop_pos(col), prop_cost(col) )
          if( prop_pos(col) == 0 ) return ! no allowed entry left: no assignment
          j = prop_pos(col)
          old_col = holder(j)
          if( old_col == 0 ) then ! free: col takes it, the next column enters
             holder(j) = col
             exit
          end if
          if( prop_cost(old_col) >= prop_cost(col) ) then
             ! col is closer (or as close): old_col is displaced and proposes next
             holder(j) = col
             col = old_col
          end if
          ! (else old_col keeps it: col is refused and proposes next)
       end do
    end do
    ok = .true.
  end subroutine c_da_matrix


  !> @details
  !! Linear Assignment Problem (LAP) algorithm:
  !! Constrained Shortest Distance Assignment (CShDA).
  !!
  !! Assign atoms of configuration 1 to atoms of configuration 2 based on
  !! the CShDA algorithm. The configuration 2 is periodic with given lattice.
  !!
  !! @note
  !!  WARNING nat1 must be lower or equal nat2!
  !!
  !!================================================
  !! @param[in]  nat1    -> number of atoms in conf 1;
  !! @param[in]  typ1    -> atomic types in conf 1;
  !! @param[in]  coords1 -> coordinates of conf 1;
  !! @param[in]  nat2    -> number of atoms in conf 2;
  !! @param[in]  typ2    -> atomic types in conf 2;
  !! @param[in]  coords2 -> coordinates of conf 2;
  !! @param[in]  lat2    -> lattice vectors of conf 2 in rows;
  !! @param[in]  some_thr -> threshold for hd: if some atom of conf 1 has no atom of
  !!                         conf 2 within it, early exit (found = 0, dists = 999.9);
  !! @param[out]  found   -> list of paired atoms of conf 2 to conf 1:
  !!                         e.g. found(3) = 9 means atom 3 from conf 1 is paired
  !!                         to atom 9 in conf 2; found(nat1+1:nat2) are the atoms
  !!                         of conf 2 left over, in increasing order;
  !! @param[out]  dists   -> distances from atom i in conf 1 to atom found(i) in conf 2;
  !!
  subroutine cshda_pbc( nat1, typ1, coords1, &
                   nat2, typ2, coords2, lat2, &
                   some_thr, found, dists )

    use ira_precision
    use m_ira_tools, only: pbc_vec
    implicit none
    integer(ip),                  intent(in) :: nat1
    integer(ip), dimension(nat1), intent(in) :: typ1
    real(rp), dimension(3,nat1),  intent(in) :: coords1
    integer(ip),                  intent(in) :: nat2
    integer(ip), dimension(nat2), intent(in) :: typ2
    real(rp), dimension(3,nat2),  intent(in) :: coords2
    real(rp), dimension(3,3), intent(in) :: lat2
    real(rp),                     intent(in) :: some_thr
    integer(ip), dimension(nat2), intent(out) :: found
    real(rp), dimension(nat2),    intent(out) :: dists
    real(rp), dimension(3) :: rij
    real(rp), allocatable :: dmat(:,:), prop_dist(:)
    integer(ip), allocatable :: prop_pos(:), holder(:)
    integer(ip) :: i, j, k
    real(rp) :: dist
    logical :: ok

    dists(:) = 999.9_rp
    found(:) = 0

    ! dmat(j,i): the distance from atom i of conf 1 to atom j of conf 2, with conf 2
    ! periodic (the matrix is not symmetric: all pairs). An atom of another type gets
    ! 99990.0: it is taken only when no atom of the type is left
    allocate( dmat(nat2,nat1) )
    do i = 1, nat1
       do j = 1, nat2
          rij = coords1(:,i) - coords2(:,j)
          call pbc_vec( rij, lat2 )
          dist = sqrt( dot_product(rij, rij) )
          if( typ1(i) /= typ2(j) ) dist = 99990.0_rp
          dmat(j,i) = dist
       end do
       ! early exit: if every atom of conf 2 is farther than some_thr from atom i,
       ! the final hd cannot be below some_thr
       if( minval(dmat(:,i)) > some_thr ) return
    end do

    allocate( prop_pos(max(1,nat1)), prop_dist(max(1,nat1)), holder(max(1,nat2)) )
    call c_da_matrix( nat2, nat1, dmat, prop_pos, prop_dist, holder, ok )
    if( .not. ok ) return
    ! every atom of conf 1 holds its last proposal
    do i = 1, nat1
       found(i) = prop_pos(i)
       dists(i) = prop_dist(i)
    end do
    ! the atoms of conf 2 not assigned, in increasing order, after the assigned ones
    k = nat1
    do j = 1, nat2
       if( holder(j) /= 0 ) cycle
       k = k + 1
       found(k) = j
    end do
  end subroutine cshda_pbc


end module m_cshda
