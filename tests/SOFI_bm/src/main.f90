#include "dbg.h"
program main
  use ira_mod
  use dbg
  use routines
  implicit none

  type( t_settings ) :: settings
  type( t_sofi_ref ) :: ref
  real(ira_rp) :: dt0, dt1, dtfile, time_tot
  integer :: ifile, iref, i, ierr, nfail
  type( t_sym ) :: sym1, sym2
  integer :: nat
  character(len=4), allocatable :: ctyp(:)
  integer, allocatable :: ityp(:)
  real(ira_rp), allocatable :: pos(:,:)
  character(:), allocatable :: name

  ! thresholds, and the results.dat columns holding their reference pg
  real(ira_rp), parameter :: sym_thr1 = 0.001_ira_rp
  real(ira_rp), parameter :: sym_thr2 = 0.05_ira_rp
  character(*), parameter :: col1 = "SOFI:0.001"
  character(*), parameter :: col2 = "SOFI:0.05"

  call settings%parse_args()

  ! reference: path and dataset come from the '#ref' / '#dataset' list headers
  ASSERT( len_trim(settings%ref_file) > 0, "no reference file: give a list with '#ref' header, or --ref" )
  ASSERT( len_trim(settings%dataset) > 0, "no dataset: give a list with '#dataset' header, or --dataset" )
  ierr = ref%read( settings%ref_file, settings%dataset, col1, col2 )
  ASSERT( ierr == 0, "reading reference failed, ierr="//tostr(ierr) )

  time_tot = 0.0_ira_rp
  nfail = 0

  file_: do ifile = 1, settings%nfiles
     dtfile = 0.0_ira_rp
     !
     ierr = read_xyz( trim(settings%fnames(ifile)), nat, ctyp, pos )
     if( ierr /= 0 ) then
        write(*,*) "problem with file: "//trim(settings%fnames(ifile))
        error stop 1
     end if
     ! convert ctyp to ityp: index of first atom with the same type
     ! (SOFI only compares types for equality)
     if( allocated(ityp) ) deallocate( ityp )
     allocate( ityp(nat) )
     do i = 1, nat
        ityp(i) = findloc( ctyp(1:i), ctyp(i), dim=1 )
     end do

     ! reference row for this structure
     name = basename_noext( trim(settings%fnames(ifile)) )
     iref = ref%find( name )
     ASSERT( iref > 0, "no reference for "//trim(settings%dataset)//" "//name )

     ! compute with first sym_thr
     call clock(dt0)
     sym1 = sofi_compute( nat, ityp, pos, sym_thr1, ierr, settings%pre_ih )
     call clock(dt1)
     ASSERT( ierr==0, "sofi_compute failed, ierr="//tostr(ierr) )
     dtfile = dtfile + dt1 - dt0
     call check( sym1%pg, ref%pg1(iref), col1 )

     ! compute with second sym_thr
     call clock(dt0)
     sym2 = sofi_compute( nat, ityp, pos, sym_thr2, ierr, settings%pre_ih )
     call clock(dt1)
     ASSERT( ierr==0, "sofi_compute failed, ierr="//tostr(ierr) )
     dtfile = dtfile + dt1 - dt0
     call check( sym2%pg, ref%pg2(iref), col2 )

     time_tot = time_tot + dtfile
  end do file_

  write(*,"(a,2x,g0.8)") "time_tot", time_tot
  write(*,"(a,2x,i0,a,i0)") "nfail", nfail, " / ", 2*settings%nfiles
  if( nfail > 0 ) error stop 1

contains

  ! report every mismatch, fail at the end, so one run shows all of them
  subroutine check( pg, pg_ref, col )
    character(len=*), intent(in) :: pg, pg_ref, col
    if( trim(pg) == trim(pg_ref) ) return
    nfail = nfail + 1
    write(*,"(a,1x,a,1x,a,2x,a,1x,a,2x,a,1x,a)") "MISMATCH", trim(settings%dataset), name, &
         col, "ref="//trim(pg_ref), "got="//trim(pg)
  end subroutine check

end program main
