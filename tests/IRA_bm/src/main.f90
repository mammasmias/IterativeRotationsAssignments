#include "dbg.h"
program main
  !! Test ira_svd with nat1 < nat2:
  !!  - read struc (full, nat2 atoms)
  !!  - struc1 = full struc with the portion furthest from its gc removed (nat1 atoms)
  !!  - struc2 = full struc, randomly permuted + rotated(/inverted) + translated
  !!  - match struc1 into struc2, expect a perfect match of all nat1 atoms
  use ira_mod, only: ira_rp, ira_svd, sofi_construct_operation
  use dbg
  use routines
  implicit none
  integer :: nat1, nat2
  character(len=4), allocatable :: ctyp1(:), ctyp2(:)
  integer, allocatable :: ityp1(:), ityp2(:), ityp_full(:)
  real(ira_rp), allocatable :: pos1(:,:), pos2(:,:), pos_full(:,:)

  type( t_settings ) :: settings
  integer :: i, ifile, ierr, itry, ntry
  real(ira_rp) :: dt0, dt1, dtfile
  real(ira_rp) :: rmat(3,3), tr(3), expected_rmat(3,3), expected_tr(3), &
       rmat_out(3,3), tr_out(3)
  integer, allocatable :: perm(:), expected_perm(:), perm_out(:)
  real(ira_rp) :: hd, rmsd, time_tot
  real(ira_rp) :: ax(3), an, z

  integer :: nat_min
  real(ira_rp) :: percent_remove
  integer, allocatable :: ids_survive(:)

  call settings%parse_args()

  ! same random sequence on every run, so failures are reproducible
  call random_init( repeatable=settings%repeatable, image_distinct=.true. )

  ! what portion of the struc should be deleted to create smaller
  percent_remove = settings%remove_percent

  ntry = settings%ntry
  time_tot = 0.0_ira_rp
  file_: do ifile = 1, settings%nfiles
     !
     dtfile = 0.0_ira_rp
     ! read full struc from file
     ierr = read_xyz( trim(settings%fnames(ifile)), nat2, ctyp2, pos_full )
     if( ierr /= 0 ) then
        write(*,*) "problem with file: "//trim(settings%fnames(ifile))
        error stop 1
     end if
     ! NOTE: add other removal mechanisms: random, at origin?, ...
     call remove_portion_d( nat2, pos_full, percent_remove, ids_survive )

     ! struc1 = the atoms of the full struc which survived
     nat1 = size( ids_survive )
     allocate( ityp1(nat1), ityp_full(nat2), ctyp1(nat1), pos1(3,nat1) )
     ctyp1 = ctyp2(ids_survive)
     pos1 = pos_full(:,ids_survive)
     ! convert ctyp to ityp (same mapping for both)
     call str_to_int( ctyp1, ctyp2, ityp1, ityp_full )

     ! permutations act on the full (larger) struc
     allocate( perm(nat2), perm_out(nat2), expected_perm(nat1) )
     allocate( pos2(3,nat2), ityp2(nat2) )

     do itry = 1, ntry

        ! generate random transformations of the full struc:
        ! > permutation
        call random_permutation( nat2, perm )
        pos2 = pos_full(:,perm)
        ityp2 = ityp_full(perm)

        ! > rotation/inversion
        call random_number( ax )
        ax = 2.0_ira_rp*ax - 1.0_ira_rp   ! axis in any direction, not only the +++ octant
        call random_number( an )
        call sofi_construct_operation( "C", ax, an, rmat, ierr )
        call random_number(z)
        if( z > 0.5_ira_rp ) rmat(:,3)=-rmat(:,3)
        ! > translation
        call random_number(tr)
        tr = tr*10.0

        ! transform
        do i = 1, nat2
           pos2(:,i) = matmul( rmat, pos2(:,i) ) + tr
        end do

        ! save info, plain solution (without symmetry):
        !   pos2(:,j) = rmat*pos_full(:,perm(j)) + tr,  pos1(:,i) = pos_full(:,ids_survive(i))
        !   => atom i of struc1 is atom inv(perm)(ids_survive(i)) of struc2
        expected_rmat = transpose(rmat)
        expected_tr = -matmul(transpose(rmat), tr)
        expected_perm = inverse_perm( perm )
        expected_perm = expected_perm( ids_survive )

        call clock(dt0)
        ! call match
        call ira_svd( nat1, ityp1, pos1, &
             nat2, ityp2, pos2, &
             settings%kmax, rmat_out, tr_out, perm_out, hd, rmsd, ierr )
        call clock(dt1)

        ! check outcome
        if( settings%log_each ) then
           write(*,*) "> itry:",itry, "ierr=",ierr, "nat1, nat2:", nat1, nat2
           write(*,*) "hd, rmsd:",hd, rmsd
           write(*,*) "rotation matrix;         expected (no sym):"
           write(*,"(3(f12.6,1x),3x,'|',3x,3(f12.6,1x))") rmat_out(1,:), expected_rmat(1,:)
           write(*,"(3(f12.6,1x),3x,'|',3x,3(f12.6,1x))") rmat_out(2,:), expected_rmat(2,:)
           write(*,"(3(f12.6,1x),3x,'|',3x,3(f12.6,1x))") rmat_out(3,:), expected_rmat(3,:)
           write(*,*) "translation vector; expected (no sym):"
           write(*,"(3(f12.6,1x),3x,'|',3x,3(f12.6,1x))") tr_out, expected_tr
           write(*,*) "permutation(1:nat1)"
           write(*,"(10(i3,1x))") perm_out(1:nat1)
           write(*,*) "permutation(1:nat1) expected (no sym)"
           write(*,"(10(i3,1x))") expected_perm
        end if

        ! assert
        ASSERT( ierr == 0, "ira_svd failed, ierr="//tostr(ierr) )
        !! expecting perfect match always
        ASSERT( within(hd, 0.0_ira_rp, 1e-5), "unexpected hd:"//tostr(hd))
        ASSERT( within(rmsd, 0.0_ira_rp, 1e-5), "unexpected rmsd:"//tostr(rmsd))
        ASSERT( check_permutation(perm_out)==0, "permutation is not a bijection:"//tostr(perm_out,"(*(i3,1x))") )

        block
          ! Independent geometric check of the solution. With nat1 < nat2 the set of
          ! valid solutions is not the symmetry group of either struc (any op mapping
          ! struc1 *into* struc2 is valid), so check the definition directly:
          !   rmat_out * pos2(:,perm_out(i)) + tr_out == pos1(:,i),  i = 1..nat1
          real(ira_rp) :: eye(3,3), dmax
          integer :: j
          eye = 0.0_ira_rp
          do j = 1, 3
             eye(j,j) = 1.0_ira_rp
          end do
          ASSERT( all(within(matmul(transpose(rmat_out),rmat_out), eye, 1e-6)), "rmat_out not orthogonal:"//tostr(reshape(rmat_out,[9]),fmt="(9(g0.6,1x))") )
          dmax = 0.0_ira_rp
          do i = 1, nat1
             j = perm_out(i)
             ASSERT( ityp2(j) == ityp1(i), "type mismatch at i="//tostr(i)//" perm_out(i)="//tostr(j) )
             dmax = max( dmax, norm2( matmul(rmat_out, pos2(:,j)) + tr_out - pos1(:,i) ) )
          end do
          ASSERT( dmax < 1e-5_ira_rp, "transformed struc2 does not match struc1, max dist:"//tostr(dmax) )
        end block

        dtfile = dtfile + (dt1-dt0)

     end do
     deallocate( ctyp1, ityp1, pos1 )
     deallocate( ctyp2, ityp2, pos2, ityp_full, pos_full )
     deallocate( perm, expected_perm, perm_out )
     time_tot = time_tot + dtfile
     if( settings%log_file ) then
        write(*,"(a,2x, f12.8, 2x, f12.8)") &
             trim(settings%fnames(ifile)), dtfile, dtfile/real(ntry,ira_rp)
     end if
  end do file_

  write(*,"(a,2x,g0.8)") "time_tot", time_tot

end program main
