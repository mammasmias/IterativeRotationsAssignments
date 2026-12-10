#ifndef IRALIB_H
#define IRALIB_H

#ifndef __cplusplus
/* for using bool type in C, but in cpp its built-in */
#include <stdbool.h>
#endif


/*
 * Output arrays
 * -------------
 * Arguments of the form `T **out` are NOT allocated by the library.
 * The caller allocates each output buffer, then passes the address of
 * its pointer, i.e.:
 *
 *     int *found = malloc( nat2 * sizeof(int) );
 *     libira_cshda( ..., &found, &dists );
 *
 * The library writes into the buffer given by the pointer, and never
 * reallocates, frees, or reassigns the pointer itself.
 * The buffers must be allocated large enough.
 * For SOFI routines this is `nmax` (query with: nmax=libira_get_nmax())
 * the number of useful data returned is then `n_mat` (also returned).
 *
 * Matrices are in C (row-major) order, and
 * returned indices start at 0.
 */


#ifdef __cplusplus
extern "C"
{
#endif

/* declare functions from library_ira.f90 */
void libira_cshda( int nat1, const int *typ1, const double *coords1, \
                   int nat2, const int *typ2, const double *coords2, \
                   double thr, int **found, double **dists);

void libira_cshda_from_cost( int n2, int n1, const double *cost, \
                             int **found, double **dists);

void libira_cshda_pbc( int nat1, const int *typ1, const double *coords1, \
                       int nat2, const int *typ2, const double *coords2, const double * lat2, \
                       double thr, int **found, double **dists);

void libira_match(int nat1, const int *typ1, const double *coords1, const int *cand1,\
                  int nat2, const int *typ2, const double *coords2, const int *cand2, \
                  double km_factor, double **rmat, double **tr, int **perm, double *hd, int *cerr);

void libira_svdrot(int nat1, const int *typ1, const double *coords1, \
                   int nat2, const int *typ2, const double *coords2, \
                   double **rotation, double **translation, int *ierr );

void libira_cshda_svd( int nat1, const int* typ1, const double* coords1, \
                       int nat2, const int* typ2, const double* coords2, \
                       double dthr, bool recenter, \
                       int** perm, double** dists, \
                       double** rmat, double** tr, int* ierr );

/* string must have room for at least 6 characters */
void libira_get_version( char *string, long *date );


/* declare functions from library_sofi.f90 */

int libira_get_nmax( void );

void libira_compute_all( int nat, const int *typ, const double *coords, double sym_thr, bool prescreen_ih, \
                         int *n_mat, double **mat_data, int **perm_data, \
                         char **op_data, int **n_data, int **p_data,       \
                         double **ax_data, double **angle_data, double **dHausdorff_data, char **pg, \
                         int* n_prin_ax, double **prin_ax, int *cerr );

void libira_get_symm_ops( int nat, const int *typ, const double *coords, double sym_thr, bool prescreen_ih, \
                          int *nmat, double **mat_data, int *cerr );

void libira_get_pg( int n_mat, const double *mat_data, char **pg, int* n_prin_ax, double **prin_ax, bool verb, int *cerr);

void libira_unique_ax_angle( int nmat, const double *mat_data, \
                             char **op_data, double **ax_data, double **angle_data, int *cerr);

void libira_analmat( const double *mat, char **op, int *n, int *p, double **ax, double *angle, int *cerr);

void libira_get_perm( int nat, const int *typ, const double *coords, \
                      int nmat, const double *mat_data, int **perm_data, double **dHausdorff_data);

void libira_get_combos( int nat, const int *typ, const double *coords, int nmat, const double *mat_data, \
                        int *nmat_out, double **mat_out, int *cerr );

void libira_try_mat( int nat, const int *typ, const double *coords, const double *rmat, double *dh, int **perm);

void libira_construct_operation( const char *op, const double *axis, double angle, double **rmat, int *cerr);

void libira_mat_combos( int nmat, const double *mat_data, int *nmat_out, double **mat_out);

void libira_ext_bfield( int nmat, const double *mat_data, const double *b_vec, \
                        int *nmat_out, double **mat_out);

/* *msg must have room for at least 129 characters */
void libira_get_err_msg( int ierr, char** msg );

void libira_matrix_distance( const double *mat1, const double *mat2, double *dist);

void libira_check_collinear( int nat, const double *coords, bool *collinear, double **ax );


#ifdef __cplusplus
}
#endif

#endif
