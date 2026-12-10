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


/*
 * CShDA assignment (LAP) of struc1 to struc2:
 * Expected input:
 *   typ1[nat1]
 *   coords1[nat1][3] OR &coords[0] followed by 3*nat contiguous values
 * Expected output buffer sizes at call time:
 *   found[nat2]: found[i] = j --> atm i of struc1 assigned to atm j of struc2
 *   dists[nat2]: dists[i] = d --> distance between i of s1 and found[i] of s2
 * when nat1 < nat2:
 *   found[nat1:nat2] --> unassigned atms of stuc2, in increasing order
 *   dists[nat1:nat2] --> not meaningful (sqrt(HUGE))
 * on early exit (no atm of 2 found within thr of some atm in 1):
 *   found[:] = -1, dists[:] = DBL_MAX
 */
void libira_cshda( int nat1, const int *typ1, const double *coords1, \
                   int nat2, const int *typ2, const double *coords2, \
                   double thr, int **found, double **dists);

/*
 * CShDA on a given cost matrix.
 * NOTE the order of arguments: n2 comes first, n1 second.
 * Expected input:
 *   cost[n1][n2], cost[i][j] = cost of assigning i (of 1) to j (of 2);
 *         entry cost[p][q] >= DBL_MAX are forbidden/masked pairs.
 *         Requirement: n1 <= n2.
 * Results
 *   found[n2], dists[n2]: as in libira_cshda;
 *   dists[n1:n2] = DBL_MAX.
 * On no assignment: found[:] = -1, dists[:] = DBL_MAX.
 */
void libira_cshda_from_cost( int n2, int n1, const double *cost, \
                             int **found, double **dists);

void libira_cshda_pbc( int nat1, const int *typ1, const double *coords1, \
                       int nat2, const int *typ2, const double *coords2, const double * lat2, \
                       double thr, int **found, double **dists);

/*
 * IRA match (ira_unify + SVD).
 *   cand1[nat1], cand2[nat2]: candidate central atoms, given 1-based (Fortran
 *     style). The list is terminated by the first 0.
 *     cand[0] = -1 means: use the geometric center.
 *     Default for nat1 == nat2: cand1[0] = cand2[0] = -1, rest 0.
 *     Default for nat1 <  nat2: cand1[0] = 1, cand2 = all atoms of struc2 with
 *     the same type as atom 1 of struc1 (1-based), rest 0.
 *   km_factor: kmax_factor for search radius, should > 1.0.
 *   rmat[9] (row-major), tr[3], perm[nat2] (0-based), apply to struc2 as:
 *     coords2[i] = rmat . coords2[perm[i]] + tr
 *   hd: Hausdorff distance after the match.
 */
void libira_match(int nat1, const int *typ1, const double *coords1, const int *cand1,\
                  int nat2, const int *typ2, const double *coords2, const int *cand2, \
                  double km_factor, double **rmat, double **tr, int **perm, double *hd, int *cerr);

/*
 * SVD rotation for fixed permutation.
 *   Requirement: nat1 == nat2.
 *   rotation[9] (row-major), translation[3], apply to struc2 as:
 *     coords2[i] = rotation . coords2[i] + translation
 *   The rotation can be improper (det = -1).
 */
void libira_svdrot(int nat1, const int *typ1, const double *coords1, \
                   int nat2, const int *typ2, const double *coords2, \
                   double **rotation, double **translation, int *ierr );
/*
 * Single-shot CShDA+SVD (for structures expected to be in almost exact
 * rotational state on input, just need permutation + small correction to Rmat).
 *   dthr: threshold for the CShDA (large value, e.g. 999.9, if unsure).
 *   recenter: recenter both structures to their geometric center for the CShDA.
 *   perm[nat2] (0-based), dists[nat2], rmat[9] (row-major), tr[3];
 *   apply to struc2 as in libira_match.
 *   ierr = -2 when the CShDA found no assignment (perm[:] = -1).
 */
void libira_cshda_svd( int nat1, const int* typ1, const double* coords1, \
                       int nat2, const int* typ2, const double* coords2, \
                       double dthr, bool recenter, \
                       int** perm, double** dists, \
                       double** rmat, double** tr, int* ierr );

/*
 * Version.
 *   string: buffer of at least 6 chars.
 *   date: format YYYYmmdd.
 */
void libira_get_version( char *string, long *date );


/* declare functions from library_sofi.f90 */


/* value of nmax, which is expected size for many output buffer sizes */
int libira_get_nmax( void );

/*
 * Full SOFI computation.
 *   buffers:  mat_data[nmax*9], perm_data[nmax*nat], op_data[nmax+1],
 *             n_data[nmax], p_data[nmax], ax_data[nmax*3], angle_data[nmax],
 *             dHausdorff_data[nmax], pg[11], prin_ax[nmax*3].
 *   output:   the first n_mat entries of each list; the first n_prin_ax of prin_ax.
 *   op_data:  single string, op of operation i is op_data[i].
 *   angle:    in units of 2pi.
 */
void libira_compute_all( int nat, const int *typ, const double *coords, double sym_thr, bool prescreen_ih, \
                         int *n_mat, double **mat_data, int **perm_data, \
                         char **op_data, int **n_data, int **p_data,       \
                         double **ax_data, double **angle_data, double **dHausdorff_data, char **pg, \
                         int* n_prin_ax, double **prin_ax, int *cerr );

/* symmetry operations only; mat_data[nmax*9] */
void libira_get_symm_ops( int nat, const int *typ, const double *coords, double sym_thr, bool prescreen_ih, \
                          int *nmat, double **mat_data, int *cerr );
/* point group of a list of n_mat matrices; pg[11], prin_ax[n_mat*3] */
void libira_get_pg( int n_mat, const double *mat_data, char **pg, int* n_prin_ax, double **prin_ax, bool verb, int *cerr);

/* op_data[nmat+1] (single string), ax_data[nmat*3], angle_data[nmat] */
void libira_unique_ax_angle( int nmat, const double *mat_data, \
                             char **op_data, double **ax_data, double **angle_data, int *cerr);

/* analyse one matrix: op[2], ax[3], angle in units of 2pi */
void libira_analmat( const double *mat, char **op, int *n, int *p, double **ax, double *angle, int *cerr);

/* get permutations of a list of matrices
 *   perm_data[nmat*nat] (0-based), dHausdorff_data[nmat]
 */
void libira_get_perm( int nat, const int *typ, const double *coords, \
                      int nmat, const double *mat_data, int **perm_data, double **dHausdorff_data);

/* combinations of structure symmetry matrices,
 * with "accept anything" thr=5.0.
 * nmat <= nmax; mat_out[nmax*9]
 */
void libira_get_combos( int nat, const int *typ, const double *coords, int nmat, const double *mat_data, \
                        int *nmat_out, double **mat_out, int *cerr );

/* apply rmat[9] to the struc: dh, perm[nat] (0-based) */
void libira_try_mat( int nat, const int *typ, const double *coords, const double *rmat, double *dh, int **perm);

/*
 * construct a matrix of orthoinormal operation following the
 * Schoenflies notation:
 *  op is a null-terminated string of length 1:
 *  - "E" for identity;
 *  - "I" for inversion;
 *  - "C" for proper rotation;
 *  - "S" for improper rotation/(roto-)reflection: S0^1 is a reflection (sigma)
 * angle in units of 2pi
 * output: rmat[9]. Unknown or longer op: cerr = -8.
 */
void libira_construct_operation( const char *op, const double *axis, double angle, double **rmat, int *cerr);

/* group completion for a list of orthonormal matrix operations,
 * without structure.
 * nmat <= nmax; mat_out[nmax*9]
 * cerr is nonzero when number of matrices generated > nmax
 */
void libira_mat_combos( int nmat, const double *mat_data, int *nmat_out, double **mat_out, int *cerr);

/* constrain by magnetic field b_vec[3]; mat_out[nmat*9], nmat_out <= nmat */
void libira_ext_bfield( int nmat, const double *mat_data, const double *b_vec, \
                        int *nmat_out, double **mat_out);

/* error message of ierr; msg[129] */
void libira_get_err_msg( int ierr, char** msg );

/* distance between two 3x3 matrices, as used internally by SOFI */
void libira_matrix_distance( const double *mat1, const double *mat2, double *dist);

/* collinearity check; ax[3] is the axis when collinear */
void libira_check_collinear( int nat, const double *coords, bool *collinear, double **ax );


#ifdef __cplusplus
}
#endif

#endif
