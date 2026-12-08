#include "dbg.h"
program test_ira_unify_basis
  !! Tests for the search of the basis in structure 1 of ira_unify, when
  !! some or all candidate centers give no valid basis.
  use dbg
  use ira_mod
  use m_ira_error, only: ERR_BETA

  implicit none

  real(ira_rp) :: rmat(3,3), tr(3), hd
  integer :: ierr


  write(*,*) repeat("=",60)
  write(*,*) "Test ira_unify on a linear structure"
  write(*,*) "Expecting ierr = ERR_BETA."
  write(*,*) repeat("=",60)
  block
    integer, parameter :: nat = 3
    integer :: typ(nat), cand(nat), perm(nat)
    real(ira_rp) :: coords(3,nat)

    !! all atoms on the x axis
    typ = [1, 2, 2]
    coords = 0.0_ira_rp
    coords(1,:) = [0.0_ira_rp, 1.16_ira_rp, -1.16_ira_rp]
    !! geometric center as the only candidate
    cand = 0; cand(1) = -1

    call ira_unify( nat, typ, coords, cand, &
                    nat, typ, coords, cand, &
                    1.8_ira_rp, rmat, tr, perm, hd, ierr )
    write(*,*) "ierr=",ierr

    ASSERT( ierr == ERR_BETA, "unexpected ierr:"//tostr(ierr) )
  end block


  write(*,*) repeat("=",60)
  write(*,*) "Test ira_unify when the first candidate center gives no basis"
  write(*,*) "Expecting perfect match from the second candidate."
  write(*,*) repeat("=",60)
  block
    integer, parameter :: nat = 4
    integer :: typ(nat), cand(nat), perm(nat)
    real(ira_rp) :: coords(3,nat)

    !! seen from atom 1, all other atoms are within a narrow cone, such that
    !! any pair of them is collinear to within the threshold. This is not the
    !! case when seen from atom 2.
    typ = 1
    coords = reshape( [ &
         0.0_ira_rp,  0.0_ira_rp, 0.0_ira_rp, &
         5.0_ira_rp,  0.5_ira_rp, 0.0_ira_rp, &
         5.0_ira_rp, -0.5_ira_rp, 0.0_ira_rp, &
         6.0_ira_rp,  0.0_ira_rp, 0.3_ira_rp ], [3,nat] )
    !! atoms 1 and 2 as candidates, in this order
    cand = 0; cand(1) = 1; cand(2) = 2

    call ira_unify( nat, typ, coords, cand, &
                    nat, typ, coords, cand, &
                    1.8_ira_rp, rmat, tr, perm, hd, ierr )
    write(*,*) "ierr=",ierr
    write(*,*) "hd:",hd
    write(*,*) "permutation"
    write(*,"(10(i3,1x))") perm

    ASSERT( ierr == 0, "unexpected ierr:"//tostr(ierr) )
    ASSERT( within(hd, 0.0_ira_rp, 1e-5), "unexpected hd:"//tostr(hd) )
    ASSERT( all(perm == [1, 2, 3, 4]), "unexpected perm:"//tostr(perm,"(*(i3,1x))") )
  end block

end program test_ira_unify_basis
