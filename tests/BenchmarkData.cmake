# BenchmarkData.cmake
#
# Download and unpack the IRA / SOFI benchmark datasets from Zenodo, using only
# CMake (file(DOWNLOAD) + file(ARCHIVE_EXTRACT)), so no curl/wget/md5sum/tar is
# needed: works the same on Linux, macOS and Windows. Requires CMake >= 3.18.
#
# Use from a CMakeLists.txt:
#
#   include( BenchmarkData )
#   ira_bm_ensure_data( "${IRA_BM_DATA_DIR}" _have_data )
#   sofi_bm_ensure_data( "${SOFI_BM_DATA_DIR}" _have_data )
#
# or standalone (script mode):
#
#   cmake -DWHICH=ira  -DDEST=bm_data/ira_bm    -P BenchmarkData.cmake
#   cmake -DWHICH=sofi -DDEST=bm_data/sofi_bm   -P BenchmarkData.cmake
#
# A failed download or a wrong md5 is a warning, not an error: RESULT_VAR is
# FALSE and the caller can skip the tests.
#
# A non-empty DEST is taken as "data present" and left untouched, so a manually
# unpacked dataset is never overwritten. To re-download, delete DEST.
#
# The archive is unpacked into "<DEST>.part" first and renamed to DEST only once
# everything is extracted, so an interrupted run never leaves a half-filled DEST.

include_guard( GLOBAL )

# The pinned Zenodo URLs and md5s are set inside the functions, not at file
# level: with include_guard(GLOBAL) the file is read only in the first directory
# that includes it, and file-level variables would not be seen in the others.


# bm_ensure_data(
#   NAME <name>          label for messages and the archive file name
#   URL <url>
#   MD5 <md5>
#   DEST <dir>           where the data ends up
#   [STRIP_TOP]          the archive has one top-level directory: its contents go to DEST
#   [NESTED_DIR <rel>]   also unpack every *.tar.gz found in DEST/<rel> into DEST/<rel>
#   [RESULT_VAR <var>]   set to TRUE in caller scope if the data is available afterwards
# )
function( bm_ensure_data )
  cmake_parse_arguments( A "STRIP_TOP" "NAME;URL;MD5;DEST;NESTED_DIR;RESULT_VAR" "" ${ARGN} )
  foreach( _req NAME URL MD5 DEST )
    if( NOT A_${_req} )
      message( FATAL_ERROR "bm_ensure_data: missing ${_req}" )
    endif()
  endforeach()

  get_filename_component( _dest "${A_DEST}" ABSOLUTE )
  set( _ok FALSE )

  # already there (downloaded earlier, or provided by hand)
  file( GLOB _existing "${_dest}/*" )
  if( _existing )
    message( STATUS "${A_NAME}: data present in ${_dest}" )
    set( _ok TRUE )
  else()
    set( _part    "${_dest}.part" )
    set( _archive "${_dest}.download/${A_NAME}.tar.gz" )

    # hash checked by hand: EXPECTED_HASH would turn a mismatch into a
    # configure error, here it is only a warning (tests are then skipped)
    message( STATUS "${A_NAME}: downloading ${A_URL}" )
    file( DOWNLOAD "${A_URL}" "${_archive}"
          TLS_VERIFY ON
          INACTIVITY_TIMEOUT 60
          STATUS _st )
    list( GET _st 0 _code )
    list( GET _st 1 _msg )
    if( _code EQUAL 0 )
      file( MD5 "${_archive}" _md5 )
      if( NOT _md5 STREQUAL A_MD5 )
        set( _code -1 )
        set( _msg "md5 mismatch: expected ${A_MD5}, got ${_md5}" )
      endif()
    endif()

    if( NOT _code EQUAL 0 )
      message( WARNING "${A_NAME}: download failed (${_code}: ${_msg})" )
      file( REMOVE_RECURSE "${_dest}.download" )
    else()
      message( STATUS "${A_NAME}: extracting into ${_dest}" )
      file( REMOVE_RECURSE "${_part}" )
      file( ARCHIVE_EXTRACT INPUT "${_archive}" DESTINATION "${_part}" )

      # root of the data inside the staging dir
      set( _root "${_part}" )
      if( A_STRIP_TOP )
        file( GLOB _top LIST_DIRECTORIES true "${_part}/*" )
        list( LENGTH _top _ntop )
        if( NOT _ntop EQUAL 1 OR NOT IS_DIRECTORY "${_top}" )
          message( FATAL_ERROR "${A_NAME}: STRIP_TOP expects one top-level directory, got: ${_top}" )
        endif()
        set( _root "${_top}" )
      endif()

      # datasets packed as archives inside the archive
      if( A_NESTED_DIR )
        file( GLOB _nested "${_root}/${A_NESTED_DIR}/*.tar.gz" )
        foreach( _n IN LISTS _nested )
          file( ARCHIVE_EXTRACT INPUT "${_n}" DESTINATION "${_root}/${A_NESTED_DIR}" )
        endforeach()
      endif()

      # move into place: DEST may exist only as an empty directory here
      file( REMOVE_RECURSE "${_dest}" )
      get_filename_component( _parent "${_dest}" DIRECTORY )
      file( MAKE_DIRECTORY "${_parent}" )
      file( RENAME "${_root}" "${_dest}" )

      file( REMOVE_RECURSE "${_part}" "${_dest}.download" )
      message( STATUS "${A_NAME}: done" )
      set( _ok TRUE )
    endif()
  endif()

  if( A_RESULT_VAR )
    set( ${A_RESULT_VAR} ${_ok} PARENT_SCOPE )
  endif()
endfunction()


# DEST will contain data/<dataset>/xyz/*.xyz  (what IRA_BM_DATA_DIR expects)
function( ira_bm_ensure_data dest )
  set( _url "https://zenodo.org/api/records/10568514/files/benchmark_test.tar.gz/content" )
  set( _md5 "be2583e592f03ed127176e9948c1a4f9" )
  bm_ensure_data( NAME ira_bm
                  URL "${_url}" MD5 "${_md5}"
                  DEST "${dest}"
                  NESTED_DIR data
                  RESULT_VAR _ok )
  if( ARGC GREATER 1 )
    set( ${ARGV1} ${_ok} PARENT_SCOPE )
  endif()
endfunction()

# DEST will contain strucs/ and reference/  (what SOFI_BM_DATA_DIR expects)
function( sofi_bm_ensure_data dest )
  set( _url "https://zenodo.org/api/records/12773914/files/comparison_test.tar.gz/content" )
  set( _md5 "ce868ff30cb411ae2083ef0563a2e914" )
  bm_ensure_data( NAME sofi_bm
                  URL "${_url}" MD5 "${_md5}"
                  DEST "${dest}"
                  STRIP_TOP
                  RESULT_VAR _ok )
  if( ARGC GREATER 1 )
    set( ${ARGV1} ${_ok} PARENT_SCOPE )
  endif()
endfunction()


# script mode: cmake -DWHICH=ira|sofi -DDEST=<dir> -P BenchmarkData.cmake
if( CMAKE_SCRIPT_MODE_FILE STREQUAL CMAKE_CURRENT_LIST_FILE )
  if( NOT DEFINED DEST OR NOT DEFINED WHICH )
    message( FATAL_ERROR "usage: cmake -DWHICH=ira|sofi -DDEST=<dir> -P ${CMAKE_CURRENT_LIST_FILE}" )
  endif()
  if( WHICH STREQUAL "ira" )
    ira_bm_ensure_data( "${DEST}" _ok )
  elseif( WHICH STREQUAL "sofi" )
    sofi_bm_ensure_data( "${DEST}" _ok )
  else()
    message( FATAL_ERROR "WHICH must be 'ira' or 'sofi', got '${WHICH}'" )
  endif()
  if( NOT _ok )
    message( FATAL_ERROR "data not available in ${DEST}" )
  endif()
endif()
