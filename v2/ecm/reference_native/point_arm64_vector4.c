/* Compile the existing PRAC point formulas with the alternate four-limb
 * product. Other widths, canonical products and recovery keep their normal
 * entry points. This unit is linked only in the explicit vector image. */
#define ref_prac_mul4_arm64 ref_prac_vector_loop4_arm64
#include "point.c"
