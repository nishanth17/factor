# Native F3 continuation

The C sources in this directory originate in the Factor implementation at
`827f30d556d75d2cb12a3067c553ca0c1c4d5537`. The experimental ECM
[polynomial image](../reference_native/README.md#polynomial-continuation)
builds them with the B4c owner. The C interface is in [f3.h](f3.h).
B4c's opt-in direct codec adds packed coefficient transport through the
public GMP limb API. It decodes the requested coefficient windows and lifts
the polynomial reciprocal by computing only the newly required coefficients.
For final evaluation, it descends the product tree with transposed coefficient
products using the reciprocal already owned by the continuation.

F3 receives checked canonical Montgomery X, Z and a24. It generates
affine baby and giant roots, reduces one giant block at a time against
the baby product, and uses exact composite-ring checks to recover
factors from nonunit normalization or a saturated evaluation. Its
scratch and product trees belong to one modulus-specific context.
