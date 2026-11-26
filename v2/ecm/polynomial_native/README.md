# Native F3 continuation

The C sources in this directory are the Factor implementation from
`827f30d556d75d2cb12a3067c553ca0c1c4d5537`. The experimental ECM
[polynomial image](../reference_native/README.md#polynomial-continuation)
builds them with the B4c owner. The C interface is in [f3.h](f3.h).

F3 receives checked canonical Montgomery X, Z and a24. It generates
affine baby and giant roots, reduces one giant block at a time against
the baby product, and uses exact composite-ring checks to recover
factors from nonunit normalization or a saturated evaluation. Its
scratch and product trees belong to one modulus-specific context.
