# Native polynomial continuation

The C sources in this directory originate in the Factor implementation at
`827f30d556d75d2cb12a3067c553ca0c1c4d5537`. The experimental ECM
[polynomial image](../reference_native/README.md#polynomial-continuation)
builds them with the reference ECM owner. The C interface is in [polynomial.h](polynomial.h).
The reference ECM direct codec adds packed coefficient transport through the
public GMP limb API. It decodes the requested coefficient windows and lifts
the polynomial reciprocal by computing only the newly required coefficients.
For final evaluation, it descends the product tree with transposed coefficient
products using the reciprocal already owned by the continuation.
For odd four- and five-limb moduli on 64-bit GMP, direct packed decoding
retains one Barrett inverse per modulus. It reduces slots of at most twice
the modulus limb count and uses GMP division for wider slots.

The explicit RNS codec uses the same continuation and final evaluator.
It selects cyclic periods that keep wrapped terms outside the requested
coefficient window. An ordinary full product needs a period that holds
all its terms. When a shorter transform is unavailable, the selector
admits a binary period with at most one quarter padding above the
required length. Word-prime transforms and integer CRT reconstruct the
requested coefficients modulo the original composite.
The transform length can be a power of two or three times a power of two.
The mixed transform indexes coefficients by their two residue classes so
that the radix-three and binary transforms run independently.
The selector uses 24–42-byte moduli and operands up to 8,192 coefficients.
The general selector requires at least 512 and 192 coefficients in
the longer and shorter operands. At widths of 33–42 bytes, it also
admits the middle coefficients [128, 256) of a 256-by-129 product
using a 256-term cyclic convolution. The same width range admits
balanced monic full products with 129 or 257 coefficients per operand.
Eligible periods reach 12,288 terms. Other windows use the direct packed
path. One modulus owns the transform scratch.
A single table per prime supplies both the forward and inverse powers.
Each continuation owner also retains the sorted coprime baby offsets for
its most recent wheel. The offsets depend only on the wheel and are reused
when later curves use that geometry.

Work completed over each transform
prime stays charged if the curve stops. The published polynomial work
counter includes the incurred transforms, projections and per-prime accumulation.

The opt-in fused radix-four mode keeps two adjacent binary passes in
registers. It preserves the same redundant modular residues, twiddle
ordering, coefficient reconstruction and measured work counters.
The explicit `rns-montgomery-crt` mode keeps the ordinary RNS transforms.
It accumulates CRT terms in a reusable fixed-limb buffer and uses one
Montgomery reduction per output coefficient. Transform and settlement
charges follow the ordinary RNS path.

The explicit `POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE` enables nine
additional transform shapes on 30–32-byte moduli with a cubic 4,620
wheel and 480-term block. Low windows use a period containing the full
product. The selected high windows keep cyclic wrap below their first
coefficient. The 129-by-129 monic product restores its leading terms
after the shorter transform. [Matched benchmark results](../../benchmarks/RESULTS.md#short-exact-transforms-at-40k3m)

The separate `--short-32k-products` reference image adds five
periods in that geometry. Two longer products fit period 768 and
the 225-by-225 low window fits period 512. The two smaller
middle windows admit periods 64 and 128 because their wrapped
terms land below the requested output.
[32K comparison](../../benchmarks/RESULTS.md#five-more-short-transforms-at-32k3m)

The optional `--cubic-cursor-32k` image starts the second giant block
from the first block's last 48 lanes. It retains only the four active
Montgomery limbs per coordinate and shares the constant third
difference across lanes. A canceled block can retry from the
committed predecessor without mutating it.

Factor applies FFTW-style fixed-size codelets with exact modular
arithmetic. The binary Cooley–Tukey passes leave frequencies in
bit-reversed order through pointwise multiplication. The mixed lengths
use a Good–Thomas index mapping for the radix-three and binary passes.
The product selector chooses supported periods from the operand shape
and requested window. Each owner reuses the corresponding twiddle
tables and scratch. [FFTW transform algorithms](https://www.fftw.org/doc/Introduction.html)

Fusing two binary passes saves 1.1–2.4% stage-two CPU across six fresh
balanced continuations. The same fusion on the short 40K/3M tail
has a median CPU ratio of 0.999 and higher aggregate wall time in the
tested eight-worker batches. The packaged short-transform codec uses
the ordinary binary passes. [Fused-codelet comparison](../../benchmarks/RESULTS.md#fused-codelets-with-short-transforms-and-fixed-limb-crt)

A reference-only comparison prices NTL's truncated small-prime FFT
against Factor's packed and RNS paths on the same composite-ring
products. A separate binary truncated-transform prototype improves
selected full products, with mixed complete-call results. The packaged
selector continues to use shorter cyclic periods where the output window
permits them. [NTL polynomial timings](../../benchmarks/RESULTS.md#ntl-exact-polynomial-arithmetic-reference),
[binary truncated-transform results](../../benchmarks/RESULTS.md#exact-truncated-transforms-for-zero-tail-products)

The RNS owner also stores each retained baby-tree level in one coefficient
buffer with read-only GMP views. The views borrow the level's fixed-width
limb slots and share a constant for each monic leading term. Root-only
giant trees use their existing storage. The owner releases the views and
limb buffers together. Logical tree copies retain their polynomial charge.

Full products of monic nodes can use a smaller transform when removing
their two leading coefficients crosses a power-of-two boundary. The
RNS path restores the two shifted lower operands and leading coefficient
over the composite ring. Completed reconstruction groups remain charged
if a poll stops the product before publication.

Regenerate the certified table with
`pypy3 -m v2.ecm.polynomial_native.generate_rns_basis`. Pass `--check`
to verify the checked-in header.

The polynomial kernel receives checked canonical Montgomery X, Z and a24. It generates
affine baby and giant roots, reduces one giant block at a time against
the baby product, and uses exact composite-ring checks to recover
factors from nonunit normalization or a saturated evaluation. Its
scratch and product trees belong to one modulus-specific context.
The C entry point `polynomial_begin_square13` selects positive quadratic indices.
A wheel multiple of 210 supplies the
baby representative congruent to 1 modulo 6. The coprime stride 13
scales that representative, with divisible giant rows omitted both
in evaluation and saturation recovery.

An RNS pthread team shares one immutable twiddle table for each prime
and binary length it uses. Each lane retains its own transform buffers,
CRT coefficients, reciprocal and trees. The team releases its tables
after the contexts stop using them. `polynomial_retained_bytes` counts private
context storage, and `polynomial_rns_tables_bytes` reports the shared capacity.

The explicit `rns-short-root-projection` codec shortens the baby
reciprocal when the single giant product fits below the baby degree.
The low product has a known zero prefix from reversing the giant
coefficients. It restores those zeros before transposed descent.
Select `execution="rns-short-root-projection"` and scaled evaluation
for standalone polynomial execution, or select the codec through the reference executor.

## Standalone continuation

The standalone Python owner in [native_polynomial.py](../native_polynomial.py)
loads the existing reference ECM polynomial build and checks its source, binary,
GMP dependency and native ABI. `NativePolynomialKernel` exposes the
coarse polynomial operations. `NativeContinuation` accepts a checked
degree-one stage-one point and retains paid block progress, state export
and resume. The checked curve family adapter can construct it through
`curve_state.make_continuation`. The original P and G reference
implementations remain available through the same adapter.

C callers can use `polynomial_begin_translated_cubic` for a supplied stage-one
point on `y² = x(x² + alpha*x + beta)`. This starts the degree-three
continuation from canonical `X, Z, alpha, beta` fields. The
[reference ECM C source](../reference_native/README.md#translated-cubic-source)
also executes stage one on this chart.

## Algorithm source map

| Source | Algorithm |
| --- | --- |
| [continuation.c](continuation.c), [points.c](points.c), [cubic.c](cubic.c) | The linear path walks Montgomery X:Z multiples and normalizes them by batch inversion. Dickson degree three applies a cubic to the scalar indices and uses finite-difference progressions to generate the roots. |
| [trees.c](trees.c), [arithmetic.c](arithmetic.c) | A rolling product tree builds each giant polynomial. The retained baby tree supports remainder descent or scaled evaluation by transposed middle products. Monic remainders use a Newton reciprocal over the composite ring. |
| [packing.c](packing.c), [simd.c](simd.c) | Kronecker substitution sends packed products to GMP. The alternative packings separate even and odd coefficients or combine forward and reversed products. Available NEON paths handle byte conversion and pairs of root negations. |
| [rns.c](rns.c), [generate_rns_basis.py](generate_rns_basis.py) | Radix-2 Cooley–Tukey transforms use Shoup twiddle products modulo certified word-size primes. The Good–Thomas index mapping combines coprime binary and radix-three dimensions. A separate CRT reconstructs requested coefficients before reduction modulo the input composite. |

The packed multiplication path inherits GMP’s size-dependent integer
multiplication, including its [Fermat-style FFT](https://gmplib.org/manual/FFT-Multiplication.html).
The transform in [rns.c](rns.c) instead works directly on polynomial coefficients
in word-prime fields.
