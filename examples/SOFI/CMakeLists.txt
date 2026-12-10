add_executable( SOFI_f90_program f90_program.f90 )
set_target_properties( SOFI_f90_program
  PROPERTIES
  Fortran_FORMAT FREE
)
target_link_libraries( SOFI_f90_program ira )


add_executable( SOFI_c_program c_program.c )
target_link_libraries( SOFI_c_program ira )
