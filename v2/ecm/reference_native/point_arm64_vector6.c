/* Select the six-limb product within polynomial PRAC. A combined image
 * also substitutes the separately verified five-limb product. */
#define ref_prac_mul6_arm64 ref_prac_vector_stream_left6_arm64
#ifdef REF_PRAC_VECTOR_ROW5
#define ref_prac_mul5_arm64 ref_prac_vector_unroll5_arm64
#endif
#include "point.c"
