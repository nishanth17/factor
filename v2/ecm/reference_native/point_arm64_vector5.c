/* Replace the five-limb product in the polynomial image's PRAC formulas.
 * Other limb widths and the continuation's own point arithmetic use the
 * ordinary kernels. */
#define ref_prac_mul5_arm64 ref_prac_vector_unroll5_arm64
#include "point.c"
