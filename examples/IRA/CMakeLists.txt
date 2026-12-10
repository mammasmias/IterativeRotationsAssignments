add_executable( IRA_f90_program f90_program.f90 )
set_target_properties( IRA_f90_program
  PROPERTIES
  Fortran_FORMAT FREE
)
target_link_libraries( IRA_f90_program ira )


add_executable( IRA_c_program c_program.c )
target_link_libraries( IRA_c_program ira )
