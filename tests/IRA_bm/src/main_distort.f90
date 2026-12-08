#include "dbg.h"
program main_distort
  !! Benchmark ira_svd on distorted structures:
  !!  - read struc (full, nat2 atoms)
  !!  - struc1 = full struc with the portion furthest from its gc removed (nat1 atoms),
  !!             plus a random distortion of rmsd = settings%distortion
  !!             (ndistort different distortions, each matched in ntry random orientations)
  !!  - struc2 = full struc, randomly permuted + rotated(/inverted) + translated
  !!  - match struc1 into struc2.
  !! The true transformation maps struc2 onto struc1 with rmsd = distortion, and the svd fit
  !! can only lower that, so an optimal match gives rmsd <= distortion. IRA does not always
  !! find the optimal match (CShDA minimises the max hd distance, not the rmsd), so instead of
  !! stopping, count the tries where:
  !!  - ira_svd returns ierr /= 0
  !!  - rmsd > distortion
  !! Checks that would indicate a bug (not a sub-optimal match) still stop the program.
  use ira_mod, only: ira_rp, ira_svd, sofi_construct_operation
  use dbg
  use routines
  implicit none
  integer :: nat1, nat2
  character(len=4), allocatable :: ctyp1(:), ctyp2(:)
  integer, allocatable :: ityp1(:), ityp2(:), ityp_full(:)
  real(ira_rp), allocatable :: pos1(:,:), pos1_clean(:,:), pos2(:,:), pos_full(:,:)

  type( t_settings ) :: settings
  integer :: i, ifile, ierr, itry, ntry, nrun
  real(ira_rp) :: dt0, dt1, dtfile
  real(ira_rp) :: rmat(3,3), tr(3), rmat_out(3,3), tr_out(3)
  integer, allocatable :: perm(:), perm_out(:)
  real(ira_rp) :: hd, rmsd, time_tot
  real(ira_rp) :: ax(3), an, z

  real(ira_rp) :: percent_remove
  integer, allocatable :: ids_survive(:)

  ! tolerance on: rmsd <= distortion
  real(ira_rp), parameter :: tol = 1e-5_ira_rp

  ! counters: per file (f_) and total (t_)
  integer :: f_ierr, f_above, t_ierr, t_above, t_try, idistort
  real(ira_rp) :: f_rmsd_max, t_rmsd_max

  call settings%parse_args()

  ! same random sequence on every run, so failures are reproducible
  call random_init( repeatable=settings%repeatable, image_distinct=.true. )

  ! what portion of the struc should be deleted to create smaller
  percent_remove = settings%remove_percent

  ntry = settings%ntry
  if( settings%ndistort < 1 ) then
     write(*,*) "--ndistort must be >= 1"
     error stop 1
  end if
  ! number of ira_svd calls per file
  nrun = settings%ndistort*ntry
  time_tot = 0.0_ira_rp
  t_try = 0; t_ierr = 0; t_above = 0
  t_rmsd_max = 0.0_ira_rp

  if( settings%log_file ) then
     write(*,"(a)") "# fname  nrun  n_ierr  n_above  rmsd_max  time  time/nrun"
  end if

  file_: do ifile = 1, settings%nfiles
     !
     dtfile = 0.0_ira_rp
     f_ierr = 0; f_above = 0
     f_rmsd_max = 0.0_ira_rp

     ! read full struc from file
     ierr = read_xyz( trim(settings%fnames(ifile)), nat2, ctyp2, pos_full )
     if( ierr /= 0 ) then
        write(*,*) "problem with file: "//trim(settings%fnames(ifile))
        error stop 1
     end if
     call remove_portion_d( nat2, pos_full, percent_remove, ids_survive )

     ! struc1 = the atoms of the full struc which survived
     nat1 = size( ids_survive )
     allocate( ityp1(nat1), ityp_full(nat2), ctyp1(nat1), pos1(3,nat1), pos1_clean(3,nat1) )
     ctyp1 = ctyp2(ids_survive)
     pos1_clean = pos_full(:,ids_survive)
     ! convert ctyp to ityp (same mapping for both)
     call str_to_int( ctyp1, ctyp2, ityp1, ityp_full )

     ! permutations act on the full (larger) struc
     allocate( perm(nat2), perm_out(nat2) )
     allocate( pos2(3,nat2), ityp2(nat2) )

     do idistort = 1, settings%ndistort
        ! distortion of struc1
        pos1 = pos1_clean
        call add_distortion( nat1, pos1, settings%distortion )

        do itry = 1, ntry

           ! generate random transformations of the full struc:
           ! > permutation
           call random_permutation( nat2, perm )
           pos2 = pos_full(:,perm)
           ityp2 = ityp_full(perm)

           ! > rotation/inversion
           call random_number( ax )
           ax = 2.0_ira_rp*ax - 1.0_ira_rp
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

           call clock(dt0)
           ! call match
           call ira_svd( nat1, ityp1, pos1, &
                nat2, ityp2, pos2, &
                settings%kmax, rmat_out, tr_out, perm_out, hd, rmsd, ierr )
           call clock(dt1)
           dtfile = dtfile + (dt1-dt0)

           if( settings%log_each ) then
              write(*,*) "> idistort, itry:",idistort, itry, "ierr=",ierr, "nat1, nat2:", nat1, nat2
              write(*,*) "hd, rmsd, distortion:",hd, rmsd, settings%distortion
           end if

           if( ierr /= 0 ) then
              f_ierr = f_ierr + 1
              cycle
           end if

           ! the output must be a valid solution, even if not the optimal one
           ASSERT( check_permutation(perm_out)==0, "permutation is not a bijection:"//tostr(perm_out,"(*(i3,1x))") )

           block
             ! Independent check: rmsd of rmat_out * pos2(:,perm_out(i)) + tr_out vs pos1(:,i)
             real(ira_rp) :: eye(3,3), d, rmsd_chk
             integer :: j
             eye = 0.0_ira_rp
             do j = 1, 3
                eye(j,j) = 1.0_ira_rp
             end do
             ASSERT( all(within(matmul(transpose(rmat_out),rmat_out), eye, 1e-6)), "rmat_out not orthogonal:"//tostr(reshape(rmat_out,[9]),fmt="(9(g0.6,1x))") )
             rmsd_chk = 0.0_ira_rp
             do i = 1, nat1
                j = perm_out(i)
                ASSERT( ityp2(j) == ityp1(i), "type mismatch at i="//tostr(i)//" perm_out(i)="//tostr(j) )
                d = norm2( matmul(rmat_out, pos2(:,j)) + tr_out - pos1(:,i) )
                rmsd_chk = rmsd_chk + d*d
             end do
             rmsd_chk = sqrt( rmsd_chk/real(nat1, ira_rp) )
             ASSERT( within(rmsd_chk, rmsd, 1e-6), "returned rmsd differs from recomputed:"//tostr(rmsd)//" "//tostr(rmsd_chk) )
           end block

           f_rmsd_max = max( f_rmsd_max, rmsd )
           if( rmsd > settings%distortion + tol ) then
              f_above = f_above + 1
              ! if( settings%log_each ) write(*,*) "rmsd above distortion"
              write(*,"(a,1x,g0.8)") "rmsd above distortion:", rmsd
           end if

        end do
     end do
     deallocate( ctyp1, ityp1, pos1, pos1_clean )
     deallocate( ctyp2, ityp2, pos2, ityp_full, pos_full )
     deallocate( perm, perm_out )

     time_tot = time_tot + dtfile
     t_try = t_try + nrun
     t_ierr = t_ierr + f_ierr
     t_above = t_above + f_above
     t_rmsd_max = max( t_rmsd_max, f_rmsd_max )

     if( settings%log_file ) then
        write(*,"(a,3(2x,i0),2x,g0.6,2x,f12.8,2x,f12.8)") &
             trim(settings%fnames(ifile)), nrun, f_ierr, f_above, f_rmsd_max, &
             dtfile, dtfile/real(nrun,ira_rp)
     end if
  end do file_

  write(*,"(a,2x,g0.6)") "distortion", settings%distortion
  write(*,"(a,2x,i0)") "n_try     ", t_try
  write(*,"(a,2x,i0,2x,'percent:',1x,f8.4)") "n_ierr    ", t_ierr, real(t_ierr,ira_rp)/real(max(t_try,1),ira_rp)*100.0_ira_rp
  write(*,"(a,2x,i0,2x,'percent:',1x,f8.4)") "n_above   ", t_above,real(t_above,ira_rp)/real(max(t_try,1),ira_rp)*100.0_ira_rp
  write(*,"(a,2x,g0.6)") "rmsd_max  ", t_rmsd_max
  write(*,"(a,2x,g0.8)") "time_tot  ", time_tot

end program main_distort
