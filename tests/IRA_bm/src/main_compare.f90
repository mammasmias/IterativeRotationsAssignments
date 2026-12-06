#include "dbg.h"
program main
  use ira_mod
  use dbg
  use routines
  implicit none
  type( t_settings ) :: settings
  integer :: nat1, nat2
  character(len=4), allocatable :: ctyp1(:), ctyp2(:)
  integer, allocatable :: ityp1(:), ityp2(:), ityp_full(:)
  real(ira_rp), allocatable :: pos1(:,:), pos2(:,:), pos_full(:,:)

  integer :: ifile, i
  integer, allocatable :: perm(:)
  real(ira_rp), allocatable :: dists(:)
  real(ira_rp) :: rmat(3,3), tr(3), hd, rmsd
  integer :: ierr
  real(ira_rp) :: dt0, dt1

  call settings%parse_args()

  file_: do ifile = 1, settings%nfiles

     ierr = read_xyz2( trim(settings%fnames(ifile)), &
          nat1, ctyp1, pos1 , &
          nat2, ctyp2, pos2 )
     if( ierr /= 0 ) then
        write(*,*) "problem with file: "//trim(settings%fnames(ifile))
        error stop 1
     end if

     allocate( ityp1(nat1), ityp2(nat2) )
     allocate( perm(1:nat2) )

     call str_to_int( ctyp1, ctyp2, ityp1, ityp2 )

     call clock( dt0 )
     call ira_svd( nat1, ityp1, pos1, &
          nat2, ityp2, pos2, &
          settings%kmax, rmat, tr, perm, hd, rmsd, ierr )
     call clock(dt1)

     ! let errors pass, this is not a real "test" but just comparison
     write(*,"(a,2x,i0,1x,2(g0.6,1x),1x,g0.8)") trim(settings%fnames(ifile)), ierr, hd, rmsd, dt1-dt0
     deallocate( ityp1, ctyp1, pos1 )
     deallocate( ityp2, ctyp2, pos2 )
     deallocate(perm)
  end do file_
end program main
