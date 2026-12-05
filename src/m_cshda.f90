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

module m_cshda

  implicit none
  private
  public :: cshda, cshda_from_cost, cshda_pbc

contains

  !> @details
  !! Linear Assignment Problem (LAP) algorithm:
  !! Constrained Shortest Distance Assignment (CShDA).
  !!
  !! Assign atoms of configuration 1 to atoms of configuration 2 based on
  !! the CShDA algorithm.
  !!
  !! Optionally, pre-rotate the coords1 with `rmat`.
  !! This is used for early returns, to only rotate the current atom
  !! being computed not the whole struc. When early return condition
  !! is met, this avoids computing rotations when we wont use it anyway.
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
  !! @param[in]    rmat    -> optional 3x3 rotation, applied to coords1 on the fly
  !!                          (useful in early return, to not rotate whole struc);
  !!
  subroutine cshda( nat1, typ1, coords1, &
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
    real(rp), dimension(3,3), optional, intent(in) :: rmat
    !!
    !! local
    !!
    real(rp), dimension(3) :: rij
    real(rp), dimension(3) :: ci, cj
    real(rp) :: dx, dy, dz, th, m_th, th2
    real(rp), allocatable :: chkmat(:,:)
    logical, dimension(nat1) :: lsearch
    integer(ip), dimension(nat2) :: assigned
    integer(ip) :: i, j, k, ti, tj
    integer(ip) :: idx_old
    integer(ip) :: n_count, nmax
    real(rp) :: dist, dist_old, dmin
    integer(ip), dimension(nat1) :: tmpmin
    real(rp), parameter :: big = huge(1.0_rp)

    !! init output
    dists = huge(dists)
    found = 0

    !!
    !! set up distance matrix, compute elements as dist^2, do sqrt at the end
    !!
    !! ATTENTION: the double loop needs to go from 1 to nat, for i and j
    !!    because there are permutations in the set, so the distance matrix is
    !!    not symmetric!!!
    !!
    th = some_threshold
    th2 = th*th
    !! prescreen for early return.
    !! Computation is cheaper than memory, so do a "blank"
    !! pass over the distances, without saving them,
    !! but computing condition for early return.
    if(.not.cshda_pre(nat1,typ1,coords1,nat2,typ2,coords2,th2,rmat))return

    m_th = -th
    allocate(chkmat(1:nat2,1:nat1))
    do i = 1, nat1
       ! write(*,*) "i",i
       ti = typ1(i)
       if(present(rmat))then
          call cshda_rotate( rmat, coords1(:,i), ci(1), ci(2), ci(3) )
       else
          ci = coords1(:,i)
       end if
       dmin = big
       do j = 1, nat2
          !!
          !! if the atoms are not of same typ, set large value for distance:
          !! like this they will not be found assigned
          !!
          cj = coords2(:,j)
          !!
          dx = ci(1) - cj(1)
          dy = ci(2) - cj(2)
          dz = ci(3) - cj(3)
          !!
          !! dist squared
          dist = dx*dx + dy*dy + dz*dz
          !!
          ! write(*,*) j, dist
          if( ti /= typ2(j) ) dist = big
          !! write to matrix
          chkmat(j,i) = dist
          !!
          !! keep for minimum row
          dmin = min( dmin, dist )
          ! if( dist < dmin ) then
          !    dmin = dist
          !    tmpmin(i) = j
          ! end if
          !!
       end do
       !!
       !! Early exit:
       !! if any row chkmat(i,:) has all values above some_threshold,
       !! then there is no way that Hausdorff distance be lower than some_threshold.
       !! This criterion is used for early return of cshda.
       if( dmin > th2 ) then
          return
      end if
       !!
    end do

    !! assign chkmat
    call cshda_from_cost( nat2, nat1, chkmat, found, dists, th2 )
    !! do sqrt of dists
    dists = sqrt(dists)
  end subroutine cshda

  ! most of the time, cshda called by ira will early-return.
  ! This function computes the conditions for early return, without
  ! storing the distances in matrix (since storage is expensive).
  ! The threshold th2 is the some_threshold squared.
  ! Return ok = .true. when prescreen is successful, meaning we need
  ! a full calculation. When ok=.false., caller can early-exit.
  function cshda_pre(nat1, typ1, coords1, nat2, typ2, coords2, th2, rmat )result(ok)
    use ira_precision
    implicit none
    integer(ip), intent(in) :: nat1, nat2
    integer(ip), intent(in) :: typ1(nat1), typ2(nat2)
    real(rp), intent(in) :: coords1(3,nat1), coords2(3,nat2)
    real(rp), intent(in) :: th2 ! directly some_threshold**2
    real(rp), intent(in), optional :: rmat(3,3)
    logical :: ok
    real(rp), parameter :: big = huge(1.0_rp)
    integer(ip) :: i, j, ti
    real(rp) :: x,y,z, dx, dy, dz, d, dmin

    ok = .true.
    ! Atoms in ira are sorted, the most probable atoms to
    ! be wrong are far from origin.
    ! To catch them as fast as possible, loop in reverse order
    do i = nat1, 1, -1
       ti = typ1(i)
       if( present(rmat) )then
          call cshda_rotate( rmat, coords1(:,i), x,y,z)
       else
          x = coords1(1,i)
          y = coords1(2,i)
          z = coords1(3,i)
       end if
       ok = .false.
       jloop_: do j = 1, nat2
          if( typ2(j) /= ti ) cycle
          dx = x - coords2(1,j)
          dy = y - coords2(2,j)
          dz = z - coords2(3,j)
          if( dx*dx + dy*dy + dz*dz <= th2 ) then
             ok = .true.
             exit jloop_
          end if
       end do jloop_
       ! row i is not ok, return
       if( .not. ok ) return
    end do
  end function cshda_pre

  ! r = rmat.v, written out.
  ! Not matmul, since for 3-vectors it can be runtime call or heap temporary
  ! depending on compiler.
  ! return rotated vector by components x,y,z
  subroutine cshda_rotate( rmat, v, x,y,z )
    use ira_precision
    implicit none
    real(rp), intent(in)  :: rmat(3,3), v(3)
    real(rp), intent(out) :: x, y, z
    x = rmat(1,1)*v(1) + rmat(1,2)*v(2) + rmat(1,3)*v(3)
    y = rmat(2,1)*v(1) + rmat(2,2)*v(2) + rmat(2,3)*v(3)
    z = rmat(3,1)*v(1) + rmat(3,2)*v(2) + rmat(3,3)*v(3)
  end subroutine cshda_rotate

  !> @details
  !! Linear Assignment Problem (LAP) algorithm:
  !! Constrained Shortest Distance Assignment (CShDA).
  !! Solve it based on given cost matrix.
  !!
  !! Assign atoms of configuration 1 to atoms of configuration 2 based on
  !! the CShDA algorithm.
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
  !!                          to atom 9 in conf 2;
  !! @param[out]   dists   -> assigned values of the cost matrix, i.e.:
  !!                          distances from atom i in conf 1 to atom found(i) in conf 2;
  !! @param[in]    thr     -> optional early exit threshold, in units of cost. When passed from cshda, it is squared
  !!
  ! subroutine cshda_from_cost( n2, n1, chkmat, found, dists )
  subroutine cshda_from_cost( n2, n1, cost, found, dists, thr )
    use ira_precision
    use m_sofi_tools, only: findloc
    implicit none
    integer(ip), intent(in) :: n2
    integer(ip), intent(in) :: n1
    ! real(rp), intent(inout) :: chkmat(n2,n1)
    real(rp), intent(in) :: cost(n2,n1)
    integer(ip), intent(out) :: found(n2)
    real(rp), intent(out) :: dists(n2)
    real(rp), intent(in), optional :: thr

    real(rp) :: chkmat(n2,n1)
    logical :: lsearch(n1)
    integer(ip) :: assigned(n2), tmpmin(n1)
    integer(ip) :: n_count, i, j, idx_old, k, nmax
    real(rp) :: dist, dist_old
    !! copy input cost
    chkmat(:,:) = cost(:,:)

    !! init output
    found = 0
    dists=huge(dists)

    !! init tmpmin
    do i = 1, n1
       tmpmin(i) = minloc( chkmat(:,i), 1)
    end do

    !! set up the queue of searches
    lsearch(:) = .true.

    assigned(:) = 0

    !! set first search index
    i = 1

    n_count = 1
    nmax = n1*n2
    !! in worst case do n searches on each of the n sites -> nmax = n**2
    do n_count = 1, nmax
       !!
       !! set index of next search
       !!
       i = findloc( lsearch(:), .true., 1)
       if( i == 0 ) exit
       ! write(*,*) "next i",i
       !!
       !! set next search on this index to .false.
       !!
       lsearch(i) = .false.
       !!
       !!
       !! find minimum distance and its index
       !!
       j = tmpmin(i)
       dist = chkmat(j,i)
       ! write(*,*) "tmpmin j", j, dist
       ! prescreen condition
       if( present(thr) ) then
          if( dist > thr ) then
             found = 0
             dists = huge(dists)
             return
          end if
       end if

       !!
       !!
       !! check the if we already have this j
       !!
       if( assigned(j) > 0 ) then
       ! if( any(found == j) ) then
          !!
          !!
          !! find the old index where its used, and the old distance
          !!
          idx_old = assigned(j)
          ! idx_old = minloc( abs(found - j), 1)
          ! idx_old = findloc( found, j, 1)
          dist_old = dists(idx_old)
          ! write(*,*) "j already assigned at", idx_old, dist_old
          ! write(*,"(*(f4.2,:,1x))") dists
          !!
          if( dist_old < dist ) then
             !!
             !!
             !! if the previous found is closer, set the current distance
             !! to smth big, so its not found ever again!
             !!
             chkmat(j,i) = huge(1.0_rp)
             tmpmin(i) = minloc(chkmat(:,i),1)
             !!
             !!
             !! and the current index should be searched again
             !!
             lsearch(i) = .true.
             cycle
             !!
          else
             !!
             !!
             !! if the previous found is larger then the new, the old idx should
             !! be searched again and the same distance should not be found!
             !!
             chkmat(j, idx_old) = huge(1.0_rp)
             lsearch( idx_old ) = .true.
             tmpmin(idx_old) = minloc( chkmat(:,idx_old), 1)
             ! assigned(idx_old) = 0
             !!
         end if
      end if
       !!
       !! set found data
       !!
       found(i) = j
       dists(i) = dist
       assigned(j) = i
       ! write(*,*) "found now"
       ! write(*,"(10i3)") found

       !!
    end do

    !! for equal sizes of structures we should be done
    if( n1 == n2 ) return

    !! if any found maps to zero, cshda has exited
    if( any(found(1:n1) == 0) ) return

    ! write(*,*) "found now"
    ! write(*,"(10i3)") found

    !! find indices of conf2 not represented in found,
    !! and put them at end
    k = n1
    do i = 1, n2
       !! if this i is already found, do nothing
       if( any(i == found(:) ) ) cycle
       !! add this i to last spot
       ! write(*,*) "adding ",i,"to idx k=", k
       k = k + 1
       found(k) = i
       ! write(*,*) "found now"
       ! write(*,"(10i3)") found

    end do

  end subroutine cshda_from_cost


  !> @details
  !! Linear Assignment Problem (LAP) algorithm:
  !! Constrained Shortest Distance Assignment (CShDA).
  !!
  !! Assign atoms of configuration 1 to atoms of configuration 2 based on
  !! the CShDA algorithm. The configuration 2 is periodic with given lattice.
  !!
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
  !! @param[in]  some_thr -> threshold for hd;
  !! @param[out]  found   -> list of paired atoms of conf 2 to conf 1:
  !!                         e.g. found(3) = 9 means atom 3 from conf 1 is paired
  !!                         to atom 9 in conf 2;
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
    !!
    !! local
    !!
    real(rp), dimension(3) :: rij, rj
    real(rp), allocatable :: chkmat(:,:)
    integer(ip), dimension(nat1) :: search
    integer(ip) :: i, j, k
    integer(ip) :: idx_old
    integer(ip) :: n_count
    real(rp) :: dist, dist_old

    dists(:) = 999.9_rp
    !! set found to zero
    found(:) = 0
    !!
    !! set up distance matrix
    allocate( chkmat(1:nat1,1:nat2), source=0.0_rp)
    !!
    !! ATTENTION: the double loop needs to go from 1 to nat, for i and j
    !!    because there are permutations in the set, so the distance matrix is
    !!    not symmetric!!!
    !!
    !! compute distances from struc1 to struc2, where struc2 is in pbc
    !!
    do i = 1, nat1
       do j = 1, nat2
          !!
          ! rj(:) = coords2(:,j)
          rij = coords1(:,i) - coords2(:,j)
          call pbc_vec( rij, lat2 )
          dist = sqrt( dot_product(rij, rij) )
          !!
          !! if the atoms are not of same typ, set some large distance:
          !! like this they will not be found paired
          !!
          if( typ1(i) /= typ2(j) ) dist = 99990.0_rp
          !!
          chkmat(i,j) = dist
          !!
       end do
       !!
       !! Early return method:
       !! if all values in the row chkmat(i,:) are above some_threshold, there
       !! is no way that final dH could be below that threshold
       if( minval(chkmat(i,:)) > some_thr ) then
          return
      end if
       !!
    end do

    !! set up the queue of searches
    search(:) = 1

    !! set first search
    i = 1
    j = minloc( chkmat(i,:), 1 )

    n_count = 1
    do while( search(i) > 0 )
       !!
       !! return on huge number of searches
       !! ( in worst case do n searches on each of the n sites )
       !!
       if( n_count > nat1**2) then
          found(i) = 0
          dists(i) = 999.9_rp
          write(*,*) " PROBLEM in cshda_pbc: huge number of searches"
          return
      end if
       !!
       !!
       !! set next search on this index to 0
       !!
       search(i) = 0
       !!
       !!
       !! find minimum distance and its index
       !!
       j = minloc( chkmat(i,:), 1)
       dist = chkmat(i,j)
       !!
       !!
       !! check the found indices if we already have this j
       !!
       if( any(found == j) ) then
          !!
          !!
          !! find the old index where its used, and the old distance
          !!
          idx_old = minloc( abs( found - j) , 1)
          dist_old = minval( chkmat(idx_old,:), 1)
          !!
          if( dist_old < dist ) then
             !!
             !!
             !! if the previous found is closer, set the current distance
             !! to smth big, so its not found ever again!
             !!
             chkmat(i,j) = 999.9_rp
             !!
             !!
             !! and the current index should be searched again
             !!
             search(i) = 1
             !!
          else
             !!
             !!
             !! if the previous found is larger then the new, the old idx should
             !! be searched again and the same distance should not be found!
             !!
             chkmat(idx_old, j) = 999.9_rp
             search( idx_old ) = 1
             !!
         end if
      end if
       !!
       !!
       !! set found data
       !!
       found(i) = j
       dists(i) = dist
       !!
       !!
       !! set index of next search
       !!
       i = maxloc( search(:), 1 )
       !!
       n_count = n_count + 1
       !!
    end do

    !! find indices of conf2 not represented in found
    k = nat1
    do i = 1, nat2
       !! if this i is already found, do nothing
       if( any(i == found(:) ) ) cycle
       !! add this i to last spot
       k = k + 1
       found(k) = i
    end do

  end subroutine cshda_pbc


end module m_cshda
