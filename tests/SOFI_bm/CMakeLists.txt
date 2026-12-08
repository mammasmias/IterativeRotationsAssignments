add_executable( sofi_bm src/main.f90 )
set_target_properties( sofi_bm PROPERTIES
  Fortran_FORMAT FREE
  Fortran_PREPROCESS ON )
target_link_libraries( sofi_bm PRIVATE ira ira_test_dbg )
target_compile_options( sofi_bm
  PRIVATE
  $<$<Fortran_COMPILER_ID:GNU>:-ffree-line-length-0>
)

option( SOFI_BM_DOWNLOAD_DATA "Download SOFI comparison test data from Zenodo if missing" ON )

# data is not in git (Zenodo); point to it explicitly
set( SOFI_BM_DATA_DIR "${PROJECT_SOURCE_DIR}/benchmark_test/comparison_test_SOFI"
     CACHE PATH "Root of SOFI benchmark datasets (<dataset>[/<variant>]/points/*.xyz)" )

# downloads only when SOFI_BM_DATA_DIR is missing or empty, otherwise no-op
if( SOFI_BM_DOWNLOAD_DATA )
  include( "${CMAKE_CURRENT_SOURCE_DIR}/../BenchmarkData.cmake" )
  sofi_bm_ensure_data( "${SOFI_BM_DATA_DIR}" )
endif()

if( NOT IS_DIRECTORY "${SOFI_BM_DATA_DIR}/strucs" )
  message( WARNING "SOFI_BM_DATA_DIR='${SOFI_BM_DATA_DIR}' has no strucs/; no sofi_bm tests added. Download the structures and specify path manually, or set -DSOFI_BM_DOWNLOAD_DATA=ON." )
  return()
endif()

# reference results (SOFI publication), one row per structure, keyed by
# dataset (relative path, e.g. bin_LJ/1.05) and structure name
get_filename_component( _ref_default "${SOFI_BM_DATA_DIR}/reference/results.dat" ABSOLUTE )
set( SOFI_BM_REF_FILE "${_ref_default}"
     CACHE FILEPATH "SOFI reference results file (reference/results.dat)" )
if( NOT EXISTS "${SOFI_BM_REF_FILE}" )
  message( WARNING "SOFI_BM_REF_FILE='${SOFI_BM_REF_FILE}' not found; lists will point to a missing reference." )
endif()

# datasets live either at <dataset>/points or one level deeper at
# <dataset>/<variant>/points (bin_LJ/1.2, gupta/Na, NaCl_N/CBM, ...).
# every points directory becomes one list (and one test)
file( GLOB _bm_pts_dirs LIST_DIRECTORIES true
      "${SOFI_BM_DATA_DIR}/strucs/*/points"
      "${SOFI_BM_DATA_DIR}/strucs/*/*/points" )
list( SORT _bm_pts_dirs COMPARE NATURAL )

foreach( _pts_dir IN LISTS _bm_pts_dirs )
  if( NOT IS_DIRECTORY "${_pts_dir}" )
    continue()
  endif()

  # dataset name = path relative to data dir, without /points, '/' -> '_'
  #   LJ/points         -> LJ
  #   bin_LJ/1.2/points -> bin_LJ_1.2
  get_filename_component( _dataset_dir "${_pts_dir}" DIRECTORY )
  file( RELATIVE_PATH _dataset_key "${SOFI_BM_DATA_DIR}/strucs" "${_dataset_dir}" )  # key in results.dat
  string( REPLACE "/" "_" _dataset "${_dataset_key}" )

  # absolute paths (like `realpath`), re-glob when files are added
  file( GLOB _files CONFIGURE_DEPENDS "${_pts_dir}/*.xyz" )
  if( NOT _files )
    continue()
  endif()
  list( SORT _files COMPARE NATURAL )   # equivalent of `sort -V`

  list( LENGTH _files _n )
  message( STATUS "sofi_bm: ${_dataset} (${_n} files)" )

  # write the file list to the build dir, keeps the test command short.
  # header lines start with '#':
  #   #ref <abs path to results.dat>
  #   #dataset <dataset key as in results.dat, e.g. bin_LJ/1.05>
  # followed by one abs path to .xyz per line
  set( _listfile "${CMAKE_CURRENT_BINARY_DIR}/${_dataset}.list" )
  list( JOIN _files "\n" _content )
  file( WRITE "${_listfile}"
        "#ref ${SOFI_BM_REF_FILE}\n#dataset ${_dataset_key}\n${_content}\n" )

  add_test( NAME sofi_bm_${_dataset}
            COMMAND sofi_bm --list "${_listfile}" )
  set_tests_properties( sofi_bm_${_dataset} PROPERTIES
            LABELS "sofi"
            TIMEOUT 300 )

endforeach()
