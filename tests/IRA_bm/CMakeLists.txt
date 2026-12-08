add_executable( ira_bm src/main.f90 )
set_target_properties( ira_bm PROPERTIES
  Fortran_FORMAT FREE
  Fortran_PREPROCESS ON )
# ira_test_dbg provides dbg.mod and dbg.h (defined in tests/CMakeLists.txt)
target_link_libraries( ira_bm PRIVATE ira ira_test_dbg )
target_compile_options( ira_bm
  PRIVATE
  $<$<Fortran_COMPILER_ID:GNU>:-ffree-line-length-0>
)

add_executable( ira_compare src/main_compare.f90 )
set_target_properties( ira_compare PROPERTIES
  Fortran_FORMAT FREE
  Fortran_PREPROCESS ON )
target_link_libraries( ira_compare PRIVATE ira ira_test_dbg )
target_compile_options( ira_compare
  PRIVATE
  $<$<Fortran_COMPILER_ID:GNU>:-ffree-line-length-0>
)

add_executable( ira_bm_distort src/main_distort.f90 )
set_target_properties( ira_bm_distort PROPERTIES
  Fortran_FORMAT FREE
  Fortran_PREPROCESS ON )
target_link_libraries( ira_bm_distort PRIVATE ira ira_test_dbg )
target_compile_options( ira_bm_distort
  PRIVATE
  $<$<Fortran_COMPILER_ID:GNU>:-ffree-line-length-0>
)

option( IRA_BM_DOWNLOAD_DATA "Download IRA benchmark data from Zenodo if missing" ON )

# data is not in git (Zenodo); point to it explicitly
set( IRA_BM_DATA_DIR "${PROJECT_SOURCE_DIR}/benchmark_test/ira_bm"
     CACHE PATH "Root of IRA benchmark datasets (<dataset>/xyz/*.xyz)" )
option( IRA_BM_INCLUDE_LARGE "Also run large datasets (lj_clusters)" OFF )

# downloads only when IRA_BM_DATA_DIR is missing or empty, otherwise no-op
if( IRA_BM_DOWNLOAD_DATA )
  include( "${CMAKE_CURRENT_SOURCE_DIR}/../BenchmarkData.cmake" )
  ira_bm_ensure_data( "${IRA_BM_DATA_DIR}" )
endif()

if( NOT IS_DIRECTORY "${IRA_BM_DATA_DIR}/data" )
  message( WARNING "IRA_BM_DATA_DIR='${IRA_BM_DATA_DIR}' has no data/; no ira_bm tests added. Download the structures and specify path manually, or set -DIRA_BM_DOWNLOAD_DATA=ON." )
  return()
endif()

# every <dataset>/xyz directory becomes one test
file( GLOB _bm_xyz_dirs LIST_DIRECTORIES true "${IRA_BM_DATA_DIR}/data/*/xyz" )

# all files of all datasets included below, written to all.list after the loop
set( _all_files "" )

foreach( _xyz_dir IN LISTS _bm_xyz_dirs )
  get_filename_component( _dataset_dir "${_xyz_dir}" DIRECTORY )
  get_filename_component( _dataset "${_dataset_dir}" NAME )

  if( _dataset STREQUAL "lj_clusters" AND NOT IRA_BM_INCLUDE_LARGE )
    continue()
  endif()

  # absolute paths (like `realpath`), re-glob when files are added
  file( GLOB _files CONFIGURE_DEPENDS "${_xyz_dir}/*.xyz" )
  if( NOT _files )
    continue()
  endif()
  list( SORT _files COMPARE NATURAL )   # equivalent of `sort -V`

  list( LENGTH _files _n )
  message( STATUS "ira_bm: ${_dataset} (${_n} files)" )

  # write the file list to the build dir, keeps the test command short
  set( _listfile "${CMAKE_CURRENT_BINARY_DIR}/${_dataset}.list" )
  list( JOIN _files "\n" _content )
  file( WRITE "${_listfile}" "${_content}\n" )
  list( APPEND _all_files ${_files} )

  add_test( NAME ira_bm_${_dataset}
            # COMMAND ira_bm --log-file --log-each --list "${_listfile}" )
            # COMMAND ira_bm --log-file --list "${_listfile}" )
            COMMAND ira_bm --list "${_listfile}" )
  set_tests_properties( ira_bm_${_dataset} PROPERTIES
            LABELS "ira"
            TIMEOUT 300 )

  # add_test( NAME ira_noneq_${_dataset}
  #           COMMAND ira_bm --remove-percent 30 --ntry 2 --list "${_listfile}" )
  # set_tests_properties( ira_noneq_${_dataset} PROPERTIES
  #           LABELS "ira_noneq"
  #           TIMEOUT 300 )

  # add_test( NAME ira_distort_${_dataset}
  #   COMMAND ira_bm_distort --ntry 1 --distort 0.01 --ndistort 50 --list "${_listfile}" )
  # set_tests_properties( ira_distort_${_dataset} PROPERTIES
  #   LABELS "ira_bm_distort"
  #   TIMEOUT 300 )

endforeach()

# every file of every dataset above (lj_clusters only with IRA_BM_INCLUDE_LARGE)
list( LENGTH _all_files _n )
message( STATUS "ira_bm: all.list (${_n} files)" )
list( JOIN _all_files "\n" _content )
file( WRITE "${CMAKE_CURRENT_BINARY_DIR}/all.list" "${_content}\n" )
