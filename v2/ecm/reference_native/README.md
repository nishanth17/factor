# Opt-in native ECM

The standalone native search owns Suyama setup, both stages, nonunit recovery
and curve batches in C. The public C entry points are in [ecm.h](ecm.h).
[transport.h](transport.h) provides an unsigned big-endian boundary for PyPy.
Plans contain the exact stage-one prime powers and stage-two primes. Each
owner retains one plan and private scratch. Every batch initializes its own
modulus state.

## Choosing an image and search recipe

The reference ECM backend is selected explicitly through `NativeECM`, `ReferenceECMExecutor`, or
one of the documented `ECMAllocation` modes. Ordinary Factor calls keep
the existing Python and whole-native ECM dispatch. The selected build, ordered starts,
and numerical options govern checkpoint compatibility. Use the same
settings when resuming a paid prefix.

| Use | Build and execution | Scope of the evidence |
| --- | --- | --- |
| Paired Suyama | Base reference image with `prime-powers` or `prac` and an explicit worker count. Use the [ARM64 image](#padded-point-radix) only with its matching stage-one selection. | The paired plan led the early 80-digit 50K/5M component comparison. The packed and prepared wheel variants have separate build and resume identities. |
| Polynomial Suyama | Add `--polynomial` and select bounds, wheel, block, codec, extension and workers explicitly. | Wide bounds increase feasible coverage. Linear, cubic and square continuations cover different orders, even with the same requested bounds. |
| Square continuation | Use the [square-13 recipe](#polynomial-continuation). At 80 digits the measured geometry was 80K/32.5M, wheel 9,240, block 960, 17 Suyama starts and four workers. | The wider square layout preserved 10 observed splits across 32 enriched inputs. It used 13.545 s CPU on 19 shared misses, versus 16.055 s for cubic and 25.210 s for the pinned GMP-ECM arm. Those are pretest costs for that panel. |
| Explicit curve sources | Use [ordered charts](#ordered-chart-records), [native Edwards](#native-edwards-curve-source), or [curve family families](#quotient-and-cd-curve-tiers) with their specified image and geometry. | Author starts, prepared points, and ordinary sigma assignments have different setup costs and hit distributions. A representation comparison holds the curve fixed. |
| ECM before native SIQS | Use the [portfolio options](#portfolio-use) with a matching native SIQS image and a finite pretest allowance. | Descendant size, actual factor finds, prior work and fallback determine whether the pretest pays for itself. Confirm complete calls under the intended grants. |

The portable owner uses C, GMP and pthreads. The explicit macOS ARM64
variants add their own multiplication or continuation kernels. Factor's
exact polynomial transforms live in [the polynomial kernel](../polynomial_native/README.md).
The measured recipes are documented in the [benchmark results](../../benchmarks/RESULTS.md).

Build explicitly under the shared performance lock from the repository root.

```sh
pypy3 -B -m v2.ecm.reference_native.build --gmp-prefix /opt/homebrew/opt/gmp
```

Add `--prepared-abi` to generate the CFFI binding during the build.
This skips declaration parsing on the first search. The owner checks
the declaration version and file checksum before loading the binding.
Builds created without the flag parse the declarations on first use.

Run one explicitly selected search.

```python
from v2.ecm.reference_native.owner import NativeECM
from v2.execution.budget import Budget

n = 137 * 1009
with Budget(seconds=10, cpu_seconds=10, rss_bytes=256 * 2**20) as budget:
    with NativeECM(11, 47, budget) as ecm:
        result = ecm.run(n, [7], budget)

assert (result.factor or 1) * result.cofactor == n
```

The initial bounds are odd moduli from 3 through 1024 bits, inclusive
(2 le B_1 le B_2 le 10^7), and up to 4096 explicit sigma values per batch.
One worker is selected unless the caller passes `workers=2..16`.
The pthread option uses separate curve scratch for every worker and shares the
immutable plan. It settles each native slice in the caller before publishing a
contiguous prefix. If several curves find factors, the first curve in the
stream wins. Work from later curves stays charged. Idle threads park and the
owner joins them on close.

A split returns a proper divisor and its quotient. An exhausted or interrupted
search returns the unresolved cofactor. The ECM
search makes no primality classification.

### Ordered chart records

`NativeECM.run_charts(n, records, budget, checkpoint=...)` accepts ordered
Montgomery and translated cubic charts alongside ordinary Suyama
parameters through one variable-base pthread team. Select at least two
workers. A translated record requires a polynomial plan with
`polynomial_extension="dickson-3"`. Montgomery and Suyama records also
work with paired continuation.

Pass a single immutable `bytes` buffer containing between one and 4,096
fixed-width records. Each record starts with a model byte and a setup
status byte. The payload is four times the width of `n` in bytes.

| Model | Setup status | Payload |
| --- | --- | --- |
| 0, Montgomery | 1, curve | Four big-endian fields of the modulus width. `X`, `Z`, `a24`, unused. |
| 1, translated cubic | 1, curve | Four big-endian fields of the modulus width. `X`, `Z`, `alpha`, `beta`. |
| 2, Suyama | 1, curve | One big-endian sigma in the full payload, between 6 and `2**64 - 1` and small enough to fit. |

Montgomery and translated records also accept terminal setup statuses.
Suyama records run the same native setup and nonunit checks as an ordinary
sigma-only batch.

| Setup status | Payload |
| --- | --- |
| 2, setup factor | Proper divisor in the first field. Remaining fields unused. |
| 3, skip | All fields unused. |
| 4, saturated | All fields unused. |

A saved checkpoint binds the complete original buffer and the settled
prefix. Supply the same buffer on resume. The owner binds only the
unsettled suffix and preserves already charged work. C callers can use
[`ref_team_begin_charts_bytes`](team.h) and keep the records immutable
until the team drains or is abandoned.

`ReferenceECMExecutor(chart_tiers={(n, tier_index): records}, ...)`
uses the same format in a complete Factor call. Index tiers from zero
in `PortfolioConfig.ecm_tiers`. The number of records must match the
tier quota, and that tier must use at least two workers. The specified
modulus and index select the chart packet. Other cofactors and tiers
use the ordinary configured sources. An ECM pretest can clip the paid
prefix. The saved executor binds the original packet and its identity
through cancellation and resume.

Select `curve_family="batch-square"` on the direct owner to use
`a24 = sigma**2 / 2**64` and starting point `(2 : 1)`. That family uses
`6 <= sigma < 2**32`. It checks the curve and twist factors during
setup and retains the same stage-one prime powers. Its limb-size
numerator speeds up doubling. Suyama remains the default and the
portfolio assignment policy.

Select `curve_family="batch-2"` for the fixed point `(2 : 1)` with
the GMP-ECM parameter-2 curve map. Its auxiliary curve is
`y**2 = x**3 + 36` with generator `(-3, 3)`. The implementation
checks Jacobian denominators and uses the homogeneous parameter map
with one modular inverse.

For either fixed-point family, `stage_one="batch-ladder"` selects a
retained LCM of the stage-one prime powers. The starting point reduces the
cost of differential addition. The owner advances the ladder in bounded
groups of bits. A saturated whole-exponent GCD replays the existing
ordered prime-power recovery from the original point. The curve family
and stage-one program both bind the saved search.

For Suyama, `stage_one="prac"` retains a differential addition
program for prime powers whose program costs less than the binary
ladder in modular products. The plan stores two instructions per byte
and keeps the same prime powers and bounds.
An exceptional difference falls back to the original ladder in a
separately charged action.

On macOS ARM64, pass `--prac-arm64` to the build command and select
`stage_one="prac-arm64"` on `NativeECM` or `ReferenceECMExecutor`.
The separate image can be built with or without `--polynomial`.
For a four-, five-, or six-limb modulus with at least four bits of
headroom, PRAC products and squares use coarsely integrated operand
scanning with the accumulator resident in ARM64 registers. A square
passes the same operand twice to avoid storing and separately reducing
an intermediate double-width product. Paired point sums and differences
share operand loads, with a correction by twice the modulus on borrow.
The polynomial image also uses these products to advance affine Dickson
roots. It reduces their results to canonical residues before testing for
zero or using ordinary affine addition and subtraction.
Other widths and moduli with less headroom use GMP. The search receipt binds
the selected stage-one option and image. Verify the checked-in kernels with
`pypy3 -B -m v2.ecm.reference_native.generate_prac_arm64 --check`.
[Montgomery multiplication algorithms](https://www.microsoft.com/en-us/research/wp-content/uploads/1996/01/j37acmon.pdf)

### Five-limb PRAC carry chains

Build with `--prac-arm64 --polynomial --vector-row5` and select
`stage_one="prac-arm64", vector_row5=True` on `NativeECM` or
`ReferenceECMExecutor`. The executor applies this image to its explicit
polynomial tiers. The five-limb multiplication and squaring calls in PRAC
use an unrolled Montgomery row with separate carry chains for the low and
shifted high words. The normal PRAC headroom check governs dispatch. Other
limb widths and affine stage-two arithmetic use their existing kernels.

The image lives under `prac-arm64/polynomial/vector-row5` and its build
identity binds saved searches. Use the same image and executor option when
resuming. Add `--edwards-source` to the build and `edwards_source=True` to
the owner to use native Edwards setup with this kernel. Verify the generated
assembly with
`pypy3 -B -m v2.ecm.reference_native.generate_prac_vector_row5 --check`.
[Matched measurements](../../benchmarks/RESULTS.md#five-limb-prac-with-separate-carry-chains)

### Six-limb PRAC carry chains

Build with `--prac-arm64 --polynomial --vector-row6` and select
`stage_one="prac-arm64", vector_row6=True` on `NativeECM` or
`ReferenceECMExecutor`. The executor uses the image on its explicit
polynomial tiers. For six-limb PRAC products within the existing headroom
bound, the kernel keeps the modulus in registers and streams the other
operand. It sums the low and shifted high products in separate carry chains.

The image lives under `prac-arm64/polynomial/vector-row6`. Build with
`--vector-row5 --vector-row6` and set both Python options for the combined
image under `prac-arm64/polynomial/vector-row5/vector-row6`. Resume with the
same image and options. Verify the generated six-limb assembly with
`pypy3 -B -m v2.ecm.reference_native.generate_prac_vector_row6 --check`.
[Matched measurements](../../benchmarks/RESULTS.md#six-limb-prac-with-one-streamed-input)

### Padded point radix

For the five-word point radix, build with both `--prac-arm64` and
`--padded-point-radix`, then select `stage_one="prac-arm64-padded"` on
`NativeECM` or `ReferenceECMExecutor`. Build the polynomial variant with
`--polynomial` when you use polynomial tiers or bind paired tiers with
`paired_in_polynomial_image=True`. On 253–256-bit cofactors the alternate
image represents the modulus with a high zero word, which lets the
five-limb ARM64 kernels retain their PRAC headroom. Scalar setup, native
teams and affine Dickson roots use the larger point radix. Polynomial CRT
keeps its normalized modulus width. Other widths use their ordinary point
radix. The alternate build has its own directory and saved identity.

Add `--padded-zero-word` to the padded build to select the specialized
ARM64 products with `stage_one="prac-arm64-padded-zero-word"`.
The five-word Montgomery radix is the same. Relaxed PRAC omits the
known zero word of the modulus. The canonical product also omits the
zero input words and reduces its result before returning. Use the same
stage-one option and native image when resuming. The build supports
paired, polynomial and curve family images.

C callers can submit one existing Montgomery curve with
`ref_batch_begin_mapped`, supplying the canonical `(X, Z, a24)` residues.
The call uses the ordinary ladder or PRAC plan and its selected
continuation. Its first paid action checks the projective coordinates and
curve discriminant for proper factors before entering stage one. The
caller owns the curve construction and any state needed to resume.
`ref_batch_begin_mapped_bytes` accepts four equal-width unsigned
big-endian fields in order `N, X, Z, a24`.

Use `ref_batch_begin_source` to supply a sequence of mapped curves from a
native owner. The scalar batch binds the modulus and plan once and requests
setup for its current attempt during `ref_batch_step`. Each call to the
source consumes an action. A pending result repeats the same index on a
later action. A supplied curve goes through the same mapped guards, and a
source-provided factor must pass exact divisor validation. Skipped and
saturated attempts advance the completed prefix. The source is never asked
to prepare the next attempt while the current one is still running.

The source owns its setup state and remains alive until the batch reaches a
terminal status or is abandoned. Long setup uses bounded actions so the
batch can observe cancellation between them. Resume uses a source initialized
for the unsearched suffix and starts its local index at zero. The caller
charges work already incurred by incomplete attempts. For consumers that
transport the modulus as canonical bytes, `ref_batch_begin_source_bytes`
imports it once while the curve residues stay in C.

### Translated cubic source

Polynomial images accept a C source of canonical `(X, Z, alpha, beta)`
residues on `y² = x(x² + alpha*x + beta)`. Bind it with
`ref_batch_begin_translated_source` and a Dickson degree-three plan.
The normal and PRAC prime-power schedules share their existing ordered
recovery logic with this chart. The first paid setup action checks the
projective coordinates and the two discriminant factors separately.
`ref_batch_translated_stage_one` exports all four residues at the
stage-one boundary. The polynomial kernel lifts the supplied x-coordinate and uses the
same polynomial and recovery owner for the continuation.

With `--prac-arm64`, translated PRAC uses the integrated products for
four- to six-limb moduli satisfying `N < R/64`, where `R = 2^(64*limbs)`.
Other translated curves use canonical products. Point coordinates leave
each chain in canonical form.

Scalar batches and `ref_team_begin_translated_source_bytes` share the
Montgomery source's borrowing, cancellation, attempt accounting and
suffix rules. The team calls the source in assignment order on the
stepping thread and searches prepared curves on its pthread lanes.
The caller supplies the chart and its point provenance.

### Native Edwards curve source

Add `--edwards-source` to the build command and select
`NativeECM(..., edwards_source=True)`. The option builds into a separate
image directory. It supports scalar and pthread Suyama plans with paired
or polynomial continuation.

`run_edwards(n, records, budget, checkpoint=...)` accepts an immutable
`bytes` buffer of 1–4,096 records. Each record contains the canonical
residues `(d, a, X, Y, Z)` of the twisted Edwards model
`a*x² + y² = 1 + d*x²*y²`, in five unsigned big-endian fields of the
modulus width. The caller supplies the curve and point provenance.
The native source checks the setup guards in order and maps the resulting
projective Montgomery point. It uses `(Z+Y : Z−Y)` to save a modular
inversion. Each reached record consumes a native setup action. A setup
factor is reported at stage zero.

Resume with the original records, bounds and image. The checkpoint binds
the complete input buffer and the settled prefix. Only the unsearched
suffix enters the native source after restoration. C callers can use
[edwards_source.h](edwards_source.h) and retain the record buffer and
source through drain or abandonment.

<a id="f2-quotient-and-cd-tiers"></a>
<a id="quotient-and-cd-curve-tiers"></a>

### Quotient and Cd curve tiers

Build a separate image with `--curve-families`. Combine it with `--polynomial`
for polynomial tiers and `--prac-arm64` to use the ARM64 PRAC kernels.
Choose `curve_family="suyama11-quotient"`, `"gkl4-quotient"`, or `"cd"` on
`NativeECM`. The curve family image accepts odd moduli up to 384 bits and quotas of up
to 1,024 curve attempts per tier. C consumers use
[curve_family_source.h](curve_family_source.h).

The portfolio selects the family by explicit `(B1, B2)` bounds. For example,
with the ARM64 polynomial curve family image installed:

```python
from v2.ecm.reference_native.executor import ReferenceECMExecutor

executor = ReferenceECMExecutor(
    seed=17,
    stage_one="prac-arm64",
    polynomial_tiers=((80_000, 13_000_000, 6930, 720, "rns"),),
    polynomial_extension="dickson-3",
    curve_tiers={(80_000, 13_000_000): "suyama11-quotient"},
)
```

The selected tier derives a deterministic parameter permutation from the
modulus and ordered assignments. The curve provider supplies the Montgomery
chart, and the reference ECM plan runs both stages. Checkpoints bind the
family, image, assignment stream and completed prefix. Resume replays the
prefix's setup to restore auxiliary and duplicate state, then searches the suffix.
The replay and fresh setup both consume bounded actions on the same ledger.
Tier receipts report curve family setup work, replay actions and duplicates separately
from reference ECM's action ledger. The scalar owner starts one curve at a time.
With explicit `workers` or `polynomial_workers`, one native source prepares
the next wave in assignment order before running independent ECM lanes.
Setup observes the wave's action and wall allowance. A setup factor prevents
later charts from being prepared, and the earliest successful curve wins.
Any work already done on later lanes stays charged.

Polynomial pthread lanes using either RNS codec borrow read-only
twiddles from the team. Each lane keeps its own transform operands
and reconstruction state. The C counter `ref_team_rns_table_bytes`
reports shared capacity while the lanes are idle.

For Suyama with paired continuation, the direct owner accepts
`paired_wheel=630` or `paired_wheel=2310`. The default wheel is 210.
The wheel changes how primes are reflected around giant steps while
preserving coverage of the requested prime interval. Scalar and pthread
owners retain their baby-point table across curves. Saved searches bind the
selected wheel.

Resume passes `checkpoint=result.checkpoint`, the same input and entire sigma
stream, and a budget with sufficient cumulative wall, CPU and RSS allowance.
The receipt binds the build, input, bounds, stream, worker count and prefix. An
incomplete curve restarts from setup, and saved work, wall and CPU charges
carry over. The library checks root resources between slices and before
publication. An incomplete slice uses the root budget's regular sampling
cadence. A completed prefix or terminal outcome forces a current tree
sample. Each slice targets four milliseconds. Initial plan creation and
individual native actions are indivisible observation intervals, so bounds
are cooperative. Native workers do not run during cleanup or between calls.

The arithmetic uses [Montgomery reduction](https://doi.org/10.1090/S0025-5718-1985-0777282-X)
with public GMP limb operations, and [Montgomery x-coordinate formulas](https://doi.org/10.1090/S0025-5718-1987-0866113-7)
with the project's Suyama and independent ladder controls. Continuation uses baby and giant steps with checked batch normalization.
The affine difference is equivalent to the projective cross product up to a
unit, and detects both signs of each wheel offset. The immutable plan groups
reflected primes with the same determinant. Saturated products replay the
admitted primes individually.
Denominator checks can expose additional proper divisors, and recoverable
exceptional coordinates can change the stage that first exposes a split.

## Algorithm source map

| Source | Algorithm |
| --- | --- |
| [curve.c](curve.c), [auxiliary.c](auxiliary.c) | Suyama and fixed-base curve setup. Batch parameter 2 walks an auxiliary short Weierstrass curve in Jacobian coordinates. The paired continuation combines baby and giant points and checks product GCDs. |
| [plan.c](plan.c), [chain.c](chain.c), [point.c](point.c) | Prime-power plans encode the stage-one LCM. Montgomery PRAC chooses differential chains and the x-only ladder supplies the fallback and recovery path. |
| [residue.c](residue.c), [reduction.h](reduction.h), [prac_residue.h](prac_residue.h) | Montgomery limb reduction. The PRAC kernel uses redundant residues where the modulus leaves enough word headroom. |
| [prac_arm64.S](prac_arm64.S) | Generated ARM64 multiplication cancels one low word per operand row. Paired addition and subtraction share the two operand loads. |
| [prac_first_row5.S](prac_first_row5.S) | Generated five-limb startup row uses the multiplication frame and continues at the shared loop. The builder links it last to keep the measured code addresses fixed. |
| [curve_arm64_packed4.c](curve_arm64_packed4.c), [paired_term4.S](paired_term4.S) | The explicit packed image shares the standard curve phases. Its paired continuation stores a canonical four-word difference while accumulating its Montgomery product, with exact recovery on a saturated GCD. |
| [batch.c](batch.c), [team.c](team.c), [owner.py](owner.py) | Each native worker owns modulus-dependent scratch. The controller charges every lane and publishes complete curves in assignment order. |
| [wide.c](wide.c) | Export the checked stage-one point to the polynomial product-tree continuation. |

## Polynomial continuation

Build the separate continuation image with `--polynomial` and select it with
`NativeECM(B1, B2, budget, polynomial=(wheel, block))`. It uses the same
Suyama curve and stage-one prime powers. The [polynomial continuation](../polynomial_native/README.md)
adopts the canonical stage-one point and searches the degree-one baby and
giant rectangle. That rectangle covers the admitted interval and can expose
additional factors outside its prime coverage.

The image supports odd moduli up to 512 bits, B1 up to 2 million and B2 up
to 1 billion. The even wheel is at most B1 and at most 100,000. Its half
totient and the giant block are each at most 8192, and the block is at
most the half totient. Geometry is an explicit caller choice. For example,
the 250000/130000000 feasibility screen used `polynomial=(30030, 2160)`.

Polynomial work can exceed the outer four-millisecond slice. A coalesced
callback observes the root budget inside polynomial preparation, block
evaluation, recovery and finalization. An individual GMP operation can
run to completion before the next poll. The owner counts outer batch
actions on the root ledger and exposes the polynomial arithmetic count separately
as `polynomial_work`. On checkpoint resume, an unfinished curve restarts
and the input, geometry, build and completed prefix remain bound. The
wide image retains scratch for repeated curves on one modulus, releases
it on a modulus change and closes it on owner exit.
Select `workers=2..16` explicitly for a polynomial team. Each lane owns
its continuation scratch. The caller polls the budget while lanes run,
and only a settled contiguous prefix can be saved. A polled PRAC team
spends a finite action grant per lane in stage one and checks the slice
before starting polynomial preparation. Later incurred work stays
charged. The owner joins all lanes before returning to SIQS.
Use `polynomial_codec="c"`, `"neon"`, `"direct"` or `"rns"` to select an
available polynomial limb codec explicitly. Direct mode reads and writes packed
coefficient slots in little-endian, nail-free 64-bit GMP limb arrays.
The ordinary packed product uses one reusable integer to reduce each
slot directly into the canonical polynomial output.
The `"rns"` codec uses exact cyclic number-theoretic transforms for
eligible middle product windows and direct packing elsewhere. Each
lane retains its transform tables and scratch for one modulus. Canonical
GMP limbs project directly into the transform's Montgomery domain.
Select `polynomial_codec="rns-short-root-projection"` to shorten the
root reciprocal and initial scaled product when one giant block fits
below the baby degree. It restores the zero prefix before descending
the same evaluation tree. Multi-block and unscaled evaluations use
the ordinary RNS projection. Select the same codec in the final field
of a `polynomial_tiers` entry and on checkpoint resume.
[Matched measurements](../../benchmarks/RESULTS.md#short-root-projection-for-a-single-giant-block)

Select `polynomial_extension="square-13"` for the positive quadratic
continuation. It squares the baby and giant indices before scalar
multiplication. The baby stride is 13, and giant rows divisible by 13
are omitted. Use a wheel divisible by 210 and coprime to 13 with a
Montgomery starting point. For the measured 80-digit schedule, set
`polynomial=(9240, 960)` at `B1=80000`, `B2=32500000`, and use
`polynomial_codec="rns-short-root-projection"`. The portfolio API accepts
the same extension with `polynomial_tiers=((80000, 32500000, 9240, 960,
"rns-short-root-projection"),)`. Set `polynomial_workers=4` for the measured
team. The square search binds its own versioned checkpoint identity and
settles the ordered curve prefix before handoff. Giant reuse and translated
cubic charts require their existing dedicated continuations.
[Wide quadratic measurements](../../benchmarks/RESULTS.md#wider-quadratic-geometry-on-fresh-starts)

The experimental `"rns-radix4"` codec keeps the same coverage and uses
register-fused pairs of Cooley–Tukey stages for the binary transform.
Select `polynomial_codec="rns-montgomery-crt"` to use the ordinary RNS
transform selection with fixed-limb coefficient reconstruction. Each
lane owns the accumulation buffer. The same option can be selected in
the codec field of a polynomial tier.
Use `polynomial_codec="rns-short-montgomery-crt"` to add the measured
shorter transforms for five product shapes on 28-byte moduli. The
two monic products restore their leading terms separately. Cyclic
wraparound stays outside the requested coefficients in the three
windowed products. This codec also binds a distinct saved search.
Use `polynomial_codec="rns-late-short-montgomery-crt"` to select the
nine short transform shapes for 30–32-byte moduli with Dickson degree
three and `polynomial=(4620, 480)`. Other inputs use this codec's
ordinary fixed-limb CRT selection. Pass the same codec in an explicit
executor's `polynomial_tiers` and retain its name when resuming.
Select `polynomial_codec="rns-late-short-32k"` with
`stage_one="prac-arm64"` to use the five additional product periods
measured at 32K. Build this image with
`--prac-arm64 --polynomial --short-32k-products`. The image
and codec are bound to its saved searches.
The default `"gmp"` uses GMP's byte codec. The selected codec is bound
to a saved search.

The explicit codecs `"roots-c"`, `"roots-neon"` and `"codec-roots-neon"`
exercise the polynomial root kernels by themselves or with NEON byte conversion.

Pass `polynomial_options={"tree_layout": 1, "giant_reuse": 1}` to
`NativeECM` to override polynomial settings for a linear continuation. The keys
are the fields of [polynomial_options](../polynomial_native/polynomial.h). Unspecified
fields use the selected codec’s settings. Tree layouts are nested (0),
flat (1) and compact (2). Compact trees store limb counts for lower
nodes and form read-only GMP views as each node is read. The root keeps
its views for reuse across continuation blocks. Use 0 or 1 for flags.
Giant reuse requires the linear extension. A nonstandard middle cutoff requires windowed or
clipped products. Explicit overrides are saved with the search identity.

Set `polynomial_extension="dickson-3"` to use a cubic Dickson continuation
for Suyama curves with a polynomial wheel divisible by 210. The option
changes search coverage and binds the saved search. The default
`"linear"` retains the degree-one continuation. Both continuations
support prime-power and PRAC stage one. Cubic roots use finite differences
in native affine coordinates with batched inversion and checked
denominator recovery.

## Portfolio use

Supply `ReferenceECMExecutor(seed=..., workers=...)` as the explicit
`ecm_executor` to `factorize_bounded`. The executor uses the existing manifest's curve
assignments and releases its native state at the end of each tier. The
portfolio's usual preprocessing, certainty, checked split and fallback
logic apply. `run.ecm_execution` records the actual backend and tier
progress. To override options by tier, pass
`polynomial_options={(B1, B2): {"tree_layout": 1}}` with the matching
`polynomial_tiers` entry. The tier receipt records the explicit overrides.
A portfolio resume requires the same executor settings and numerical
configuration as the saved call. The executor follows an explicit
`ECMAllocation` and charges native actions on the shared root ledger.
When a pretest ceiling hands off during a native tier, the execution
receipt includes the settled curve prefix and the actions paid in that tier.

For a paired Suyama schedule, set `reuse_checked_image=True` to verify
and load the native image on the first visited tier and reuse the handle
through the remaining tiers of that search. Each tier still destroys its
plan and workers before the next tier. The executor closes the handle
before returning, including on cancellation and handoff to SIQS. The same
checked build identity and tier progress govern resume in either mode.

Set `polynomial_tiers=((B1, B2, wheel, block, codec), ...)` on the executor
to select polynomial continuation for matching configured numerical tiers.
Set `paired_tiers=((B1, B2, wheel), ...)` for explicit paired geometry.
Pick one continuation per pair of bounds. Both selections preserve the
portfolio's curve assignments and bind the saved search.
To use threads for the selected polynomial tiers, set
`polynomial_workers=2..16` explicitly. Select
`polynomial_extension="dickson-3"` for the configured polynomial tiers
to record the cubic continuation in tier receipts.
Set `stage_one="prac"` to use the retained Suyama programs in both
paired and polynomial tiers. With four spare bits in the modulus's limb
radix, PRAC keeps intermediate residues in a redundant range and restores
canonical coordinates before returning the completed scalar product.
The outstanding paired and polynomial work shares the same curve manifest
and both build identities are recorded when engaged. Polynomial tiers use
one compute thread by default. Paired tiers use the requested worker count.

With `stage_one="prac-arm64"`, set `paired_in_polynomial_image=True` to bind
ordinary paired Suyama tiers to the checked ARM64 polynomial image. This
also applies to paired tiers in the sized-child allocation. Each tier
keeps its continuation and independently owned buffers and library handles.
The setting binds checkpoint identity. The first-load benefit was measured
on 64–69-digit children that reach both tiers.

Set `sized_child_short_transforms=True` on the reference executor to use
the short transform codec on 28-byte cofactors in the existing sized-child
allocations. The child curve assignments, numerical bounds and outer work
cap are the same. The reported polynomial work reflects the selected
products. Resume requires the same setting and native build.

An explicit `ECMAllocation(mode="native-siqs-pretest", pretest_work=...,
pretest_seconds=...)` starts its allowance at the current cofactor's ECM
boundary after checking the native SIQS recipe and build. The preflight
load and release are billed in that allowance. Off-size cofactors and
fresh calls without an available native recipe retain their full ECM
schedule. Resumed, explicitly Python, and custom worker QS calls follow
their existing fallback path. This mode works with either explicit ECM
executor.

Set `ReferenceECMExecutor(native_pretest_curve_limit=10)` with that
allocation mode to allow at most the first ten scheduled curves on each
cofactor that admits native SIQS. The prefix can end within a tier. It keeps
the original Suyama assignments and curve family chart order, along with the caller's
work and time allowances. The checkpoint records whether the cap applied to the
interrupted cofactor, and resume requires the same executor settings.

The same prefix is available on the ordinary native route under
`mode="native-siqs-root-and-small-child-pretest"`. Supported 49–63-digit
descendants skip ECM after the checked native SIQS admission.

With `ECMAllocation(mode="native-siqs-extended-range-child-pretest", ...)`,
pass `native_child_pretest_curve_limits={71: 18}` to the reference executor.
The same option works with `mode="native-siqs-short-descendant-pretest"`.
The mapping supplies a curve limit by decimal width after native SIQS admits
the descendant. Calls without a matching limit use their configured schedules.
For the measured
two-tier schedule with six shallow curves followed by 24 wide curves, 18
permits six shallow and twelve wide starts. Fresh admissions also keep
their work and time guards. A resumed ECM batch keeps its saved prefix and
requires the same executor options.

### Padded late-child ECM

Select `ECMAllocation(mode="native-siqs-72-77-child-reference-ecm-padded",
pretest_work=0, pretest_seconds=0)` with the automatic whole-native owner.
Build both the ordinary `--prac-arm64` paired image and the image with
`--prac-arm64 --padded-point-radix --padded-zero-word`. The latter is used
only on admitted 253–256-bit cofactors. In that range the final tier uses
paired wheel 630. The ordered 140 assignments and the late and short
SIQS recipes are the same as in the short-fallback mode. Resume using
the portfolio checkpoint and its recorded ECM image.

### Late-child ECM tail

Select `ECMAllocation(mode="native-siqs-72-77-child-reference-ecm-tail",
pretest_work=0, pretest_seconds=0)` with the automatic whole-native owner.
On odd 72–77-digit descendants of 80-digit inputs, the measured 140-start
schedule keeps its existing manifest. Only complete exhaustion admits the
16 additional starts at B1=40,000 and B2=3,000,000.

Build the paired image with `--prac-arm64`, the ordinary polynomial
image with `--prac-arm64 --polynomial`, and the 253–256-bit variant with
`--prac-arm64 --polynomial --padded-point-radix`. The extra pass uses the
short-transform codec and eight workers. Both passes share the root budget.
The tail closes before publishing a factor or handing off to SIQS.

For a paused search, resume from the portfolio checkpoint. A checkpoint
at the start of the tail records that the prefix is complete. After the
tail begins, the checkpoint also records its last settled curve and the
native build, stage-one program and codec. Already incurred work remains
charged, including actions on an unfinished curve that must restart.

### 32K ordinary-width Suyama tail

Select
`ECMAllocation(mode="native-siqs-72-77-child-reference-ecm-suyama-32k", pretest_work=0, pretest_seconds=0)`
with the automatic whole-native owner. Build the two paired images
for padded late-child ECM and the ordinary `--prac-arm64 --polynomial`
image. An admitted child of up to 252 bits receives 16 ordered
Suyama starts at B1=32,000 and B2=3,000,000 after all 140 original
starts exhaust. The eight-worker tail keeps the 4,620/480 cubic
geometry and `rns-late-short-montgomery-crt`. At 253–256 bits, the
allocation uses the padded ARM64 prefix and its usual SIQS handoff.

The tail has its own versioned checkpoint identity. Resume through
the portfolio checkpoint, which records the allocation and paid
prefix. The selected search binds its curve stream, bounds, geometry,
codec and native image. [Measured calibration](../../benchmarks/RESULTS.md#reducing-the-stage-one-bound-of-the-cubic-tail)

### Canonical four-limb paired prefix

Build the paired image with `--prac-arm64 --canonical-four-limb`
and the usual GMP prefix. `NativeECM` and `ReferenceECMExecutor` select
it with `stage_one="prac-arm64-canonical"` for paired Suyama work.
The integrated product applies to four-limb moduli below `2**252`.
Other widths use the portable canonical product. The image has its
own verified build identity.

Select `ECMAllocation(mode="native-siqs-72-77-child-reference-ecm-canonical", pretest_work=0, pretest_seconds=0)`
to use this image on the ordinary paired prefix of the 32K policy.
Build the ordinary ARM64 polynomial image for the unchanged cubic tail
and the zero-word padded paired image for 253–256-bit cofactors.
The numerical schedule and downstream SIQS recipes match the 32K
policy. Resume with this allocation's own portfolio checkpoint.

### Additional short transforms at 32K

Select `ECMAllocation(mode="native-siqs-72-77-child-reference-ecm-short-32k", pretest_work=0, pretest_seconds=0)`
with the canonical paired and zero-word padded paired builds. Install
the `--prac-arm64 --polynomial --short-32k-products` image for the
ordinary-width cubic tail. It keeps the same 16 ordered starts at
32K/3M, wheel 4,620 and block 480. The portfolio checkpoint records
this allocation and the new tail image.
[Measured scope](../../benchmarks/RESULTS.md#five-more-short-transforms-at-32k3m)

For the compact giant recurrence, build with
`--prac-arm64 --polynomial --short-32k-products --cubic-cursor-32k`.
Select `polynomial_codec="rns-late-short-32k-cursor"` with Dickson degree
three at B1=32,000, B2=3,000,000, wheel 4,620 and block 480. The allocation
mode `native-siqs-72-77-child-reference-ecm-short-32k-cursor` pairs that
codec with the same 140-start prefix and SIQS handoff. It has a separate
checkpoint identity. The compact cursor is local to the active curve.

### Short transforms for 33-byte cubic cofactors

Build with `--prac-arm64 --polynomial --short-32k-products
--cubic-cursor-32k --direct-short-33` to select twelve exact coefficient
windows for the 33-byte 32K/3M wave. Their transform periods keep cyclic
wrap below each requested window. The codec is
`rns-late-short-32k-cursor-direct-33` at wheel 4,620, block 480 and
Dickson degree three. This image has a separate build and checkpoint
identity. The `-direct-cubic-rns33` allocation suffix enables it on the
78–79 digit direct SIQS handoff.

### Four-limb PRAC carry chains

Add `--vector-row4` to the paired `--prac-arm64 --canonical-four-limb`
build and select `stage_one="prac-arm64-canonical-vector4"` in `NativeECM`
or `ReferenceECMExecutor`. The separate image uses two carry chains per
Montgomery product row on four-limb stage-one moduli below `2**252`.
The generated assembly can be checked with
`pypy3 -B -m v2.ecm.reference_native.generate_prac_vector_row4 --check`.

Select `mode="native-siqs-72-77-child-reference-ecm-vector-32k"` in
`ECMAllocation` with `pretest_work=0` and `pretest_seconds=0` to try
this image on the ordinary paired prefix. This allocation selects
wheel 630 at 10K/554K. It uses the compact cubic image on ordinary
prefix misses and the existing zero-word paired image at 253–256
bits. Resume using this allocation's own checkpoint.
[Measured kernel scope](../../benchmarks/RESULTS.md#separate-carry-chains-in-four-limb-prac)

### Packed paired stage two

Build the vector paired image with the additional `--packed-paired4`
flag and select `stage_one="prac-arm64-canonical-vector4-packed"`.
The separate image fuses affine subtraction with Montgomery accumulation
on wheel 630 for four-limb moduli below `2**252`. It stores 512 terms in
the ordinary recovery buffer and recovers individual terms when an
accumulated GCD equals the modulus.

Select `mode="native-siqs-72-77-child-reference-ecm-packed-600k-32k"`
with the same allocation allowances and other native images as the
vector mode. The last ordinary paired tier executes at 10K/600K, with
the original 10K/554K manifest retained for curve assignment. ECM job
records show both bounds. Prefix and cubic-tail resume use this mode's
own checkpoint identity.
[Prototype measurements](../../benchmarks/RESULTS.md#packed-gcd-batches-for-wider-paired-coverage)

#### Fused terms at wheel 210

Build with `--prac-arm64 --canonical-four-limb --vector-row4 --packed-paired4
--fused-wheel210` and select
`stage_one="prac-arm64-canonical-vector4-packed-wheel210"` in `NativeECM`
or `ReferenceECMExecutor`. At wheel 210, eligible four-limb moduli
use fused affine subtraction and Montgomery accumulation with the
existing 128-term GCD sequence. The image keeps the chosen bounds,
curve assignments and saturation recovery order. Saved progress
binds the explicit program and checked image.

#### Prepared wheel-630 continuation

Build with `--prac-arm64 --canonical-four-limb --vector-row4 --packed-paired4
--repacked-wheel630 --prepared-abi` and select
`stage_one="prac-arm64-canonical-vector4-packed-repacked630"`. The optional
image expands its generated byte descriptors for wheel 630 at 10K/554K
and 10K/618K. The 554K table covers the same intended primes as the
ordinary paired plan. The 618K table adds the prime orders represented
by the measured linear reference grid. It includes the strict 600K
interval and extends to order 617,959. Other bounds use the ordinary
paired constructors and continuation.

In a `ReferenceECMExecutor`, pass `paired_tiers=((10000, 554000, 630),)`.
To widen that tier with the original curve assignments, also pass
`paired_stage_two_bounds=((10000, 554000, 618000),)`. The
`reuse_checked_image=True` option scopes a single checked image across
the paired tiers of one call. The explicit stage-one program and the
selected build bind saved progress. The native image retains the
ordinary bounded drain and reclaim behavior before downstream work.

The generated descriptors assign each checked prime to a signed affine
comparison. The compact affine table keeps the needed offsets. The
omitted projective denominators still participate in the batched GCD
and ordered recovery.
[Measured scope](../../benchmarks/RESULTS.md#independent-10k-coverage-and-compact-point-storage)

#### Prepared strict 600K

Add `--strict-repacked600` to the prepared wheel-630 build above and
select `stage_one="prac-arm64-canonical-vector4-packed-repacked630-strict600"`.
This checked image selects the prepared plan at 10K/600K with wheel 630.
It covers the strict prime interval and copies the generated native
records into the plan. Other bounds in this image use the ordinary
paired plan. Use the preceding image for prepared 554K or extended 618K.

In a `ReferenceECMExecutor`, set `paired_tiers=((10000, 554000, 630),)`
and `paired_stage_two_bounds=((10000, 554000, 600000),)` to preserve the
original curve assignments. The strict image has its own saved progress
identity. [Matched 600K measurements](../../benchmarks/RESULTS.md#prepared-versus-ordinary-strict-600k)

Select `mode="native-siqs-72-77-child-reference-ecm-prepared-600k-32k"`
to use this image for the ordinary-width late-child prefix in Factor.
The route shares one checked image across the three paired tiers.
After 140 exhausted prefix starts, the existing cursor build runs the
16-start 32K/3M cubic tail before native SIQS. The cubic tail has a
separate resume identity for this route.

### Paired suffix after the compact tail

Select `mode="native-siqs-72-77-child-reference-ecm-packed-600k-32k-paired24"`
with the packed prefix, compact cubic and padded images described above.
After all sixteen ordinary-width cubic starts exhaust, the mode uses
the next 24 Suyama assignments at 10K/600K on wheel 630. The cubic owner
closes before the packed owner opens. A packed miss hands off to the
existing native SIQS recipe after its owner closes.

The mode binds its own cubic and paired checkpoint versions. A stop in
the paired pass retains the paid prefix and cubic phase along with the
completed paired waves. The Factor execution record reports the cubic
phase under `extension` and the paired pass under `paired_suffix`.
Use the same allocation to resume a saved Factor job.
Resumed calls use Factor's Python SIQS fallback when a remaining
cofactor reaches SIQS.
[Measurements](../../benchmarks/RESULTS.md#packed-paired-work-after-the-compact-cubic-tail)

### Optional follow-up on a composite quotient

Select `mode="native-siqs-72-77-child-reference-ecm-packed-600k-32k-paired24-followup"`
with the paired24 builds. After a 2K/81K split on an ordinary-width child,
a strong compositeness witness at base two admits quotients of 60 digits
or more. The same paired team resets to the quotient and tests the winning
start. After a miss it tests one deterministic independent start at the
same bounds. The attempt ends after a second proper divisor or both
starts. Factor validates the combined divisor and classifies the resulting
cofactors through its usual portfolio.

The winning tier's `quotient_followup` record includes both assignment
identities and their paid actions when reached. A resource stop during
the optional search settles the already published first split. Resume
starts with its two pending cofactors and the charged history. The prefix,
cubic tail and paired suffix have checkpoint versions specific to this
ordinary-width mode.
[Prototype measurements](../../benchmarks/RESULTS.md#held-out-retained-replay-on-composite-quotients)

#### Direct handoff of both divisors

The `native-siqs-72-77-child-reference-ecm-packed-600k-32k-paired24-followup-parts`
mode uses the same 2K rule and also tries one deterministic independent
start after a 10K/600K split leaves a 55–59-digit quotient with a base-two
compositeness witness. It reuses the retained 10K plan for that attempt.

When either rule finds a second proper divisor, Factor validates the
parent split and the known component of its divisor. It queues the two
divisors and the remaining cofactor separately, with the remaining
cofactor first in execution order. Each piece passes through ordinary
classification and keeps the original multiplicity. An interruption
during an extra curve preserves the primary two-way split. The optional
mode has separate prefix, cubic and paired-suffix checkpoint versions.
[Measured 10K quotient cases](../../benchmarks/RESULTS.md#replaying-the-10k-tier-and-handing-off-both-divisors)

#### Short point radix in the packed image

Build with `--prac-arm64 --canonical-four-limb --vector-row4 --packed-paired4
--short-point-radix` and select
`stage_one="prac-arm64-canonical-vector4-packed-short"` in `NativeECM` or
`ReferenceECMExecutor`. Three-word moduli use the four-word ARM64 point
and residue routines with Montgomery radix `2^256`. Existing widths and
the sequence of GCD checks for each width are preserved. The point radix
is selected each time the owner binds a modulus, including retained
quotient replays. Stage-two setup selects the recovery layout for that
curve. Saved state binds the explicit program and image.
