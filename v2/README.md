# Factor v2

Factor is an integer-factorization library and command-line tool for **PyPy
implementing Python 3.11**. It combines small-factor searches with relation
engines, validates every split and recursively factors the remaining pieces.
Results preserve multiplicities, signs and unresolved cofactors, and distinguish
probable primes from proven primes.

The default Python-integer backend uses only the standard library. The active
implementation lives here; [v1](https://github.com/nishanth17/factor/blob/23458a52e409add326c9fd63cf1f322c6e605569/v2/history/V1_BASELINE.md) is the preserved
Python 2 baseline.

## Setup and first run

With PyPy implementing Python 3.11 installed, run from the repository root:

```sh
make -C v2 runtime
pypy3 -m v2.factor 626100403 --bounded --seed 7 \
  --seconds 30 --cpu-seconds 30
pypy3 -m v2.factor --help
```

Omit the number for an interactive prompt. The engine guides below describe
explicit selection and fallback. Budgets can return a partial factorization
with unfinished cofactors; a digit count alone does not guarantee completion.

The [CLI guide](docs/CLI.md) describes methods, output and resource flags.
[Current defaults](STATUS.md#current-automatic-defaults) document automatic
routing; explicit settings and saved configurations take precedence.

## Algorithms available

| Area | Implementation |
| --- | --- |
| Preprocessing and certainty | Trial division, exact perfect-power detection, integer roots, prime sieves and primality classification. |
| Pollard rho | Seeded Brent cycle search with batched GCDs, retries and saturation recovery. |
| Pollard p−1 | Two-stage smoothness search with finite bounds and reusable prime-gap arithmetic. |
| Elliptic-curve method | Suyama Montgomery curves, binary ladders and verified PRAC/Lucas/continued-fraction plans; classical and paired stage two. Explicit curve packages include twisted Edwards, Hessian and quotient charts, with checked maps and nonunit recovery. |
| Native reference ECM | C/GMP scalar and pthread owners; explicit ARM64 PRAC multiplication/squaring, ordered chart sources, and linear, Dickson cubic or square-13 polynomial continuation. |
| Exact polynomial arithmetic | Packed GMP coefficient products, reciprocal lifting, product/remainder trees and scaled evaluation; RNS number-theoretic transforms, radix-two/radix-three Good–Thomas composition and exact CRT reconstruction. |
| Quadratic-sieve family | QS, multiple-polynomial QS and self-initializing QS; CRT/Gray root reuse, prime-power scores, sparse hit queues and single/double-large-prime relations. |
| Experimental relation search | SSS/SSSf use CRT collision candidates and exact smooth-part recovery; optional collector policies extend intake, compact storage and graph processing. |
| Shared relation processing | Checked provenance, graph cycles, duplicate/singleton/weight-two filtering, GF(2) dependencies and congruence-of-squares extraction. |
| Native SIQS | C/GMP setup, polynomial families, root updates, sieving, cofactor recovery and graph processing; cached elimination and sparse block Lanczos, with pthread collection and selected NEON kernels. |

These methods have different selection and resource contracts. Experimental
collectors and family workers are explicit options; GNFS is roadmap work.
The package guides below describe the available techniques and configuration.

## Native kernels and parallel execution

| Route | Work and ownership |
| --- | --- |
| Python process ECM | Spawned PyPy workers search independent assigned curves. The parent validates results and accounts for startup, useful work and discarded work under the root budget. |
| Whole-native ECM | Scalar C or pthread curve teams run the classical stages. Optional OpenMP requires an explicitly supplied compatible runtime. Automatic admission uses the documented size, recipe and lifetime scope. |
| Explicit reference ECM | Each pthread lane owns curve and continuation scratch. The team shares immutable plans and eligible RNS twiddle tables, parks idle workers, publishes a settled ordered prefix and joins before SIQS. |
| Python SIQS processes | Workers collect polynomial packets. The parent owns verified relations, partials, cycles and extraction. Explicit pools retain processes across jobs. |
| Native SIQS | Pthreads take polynomial families from a shared work counter and retain private sieve/recovery buffers. Collection drains before graph/matrix postprocessing and factor publication. |

ARM64 PRAC multiplication uses dedicated scalar assembly for eligible limb
widths. NEON accelerates selected SIQS root, recovery and matrix operations,
and explicit polynomial coefficient/root kernels. Kernel availability depends
on the chosen build and recipe. The older two-curve multiprecision NEON ECM
prototype remains an explicit measured control.

Builds are optional and explicit. Normal calls can use the checked native
ECM and SIQS routes within their admission rules. Selecting the reference
ECM executor, a nondefault continuation, a curve package or a packed SIQS
image requires the corresponding options. Each guide documents source/build
identity, cooperative limits, cancellation, and the applicable resume contract.

## Explicit ECM continuations and curve sources

The [opt-in native ECM search](ecm/reference_native/README.md)
accepts explicit Suyama curve batches through Python and C and can be selected
through the portfolio's executor interface. The executor accepts explicit
paired wheels, polynomial continuation geometry, and per-tier polynomial
options for selected numerical tiers. The [image and recipe guide](ecm/reference_native/README.md#choosing-an-image-and-search-recipe)
summarizes build requirements, resume identities and measured scopes.
Exact RNS middle products and a
cubic Dickson continuation are
independent explicit options. Select `stage_one="prac-arm64"` with the
separate macOS ARM64 image to use register-resident PRAC products and
squares for eligible four-, five-, and six-limb moduli. The portfolio
receipt records each active native build and the paid prefix at pretest
handoff.

On macOS ARM64 the explicit `stage_one="prac-arm64-padded"` option uses
five-word point arithmetic for 253–256-bit cofactors. Build it with
`--prac-arm64 --padded-point-radix`. Resume with that same stage-one
selection and native build. [Reference ECM build instructions](ecm/reference_native/README.md)

Add `--padded-zero-word` to that build and select
`stage_one="prac-arm64-padded-zero-word"` to specialize arithmetic for the
zero modulus word. This choice has a separate checked image and checkpoint
identity.

For explicit polynomial tiers on macOS ARM64, build with
`--prac-arm64 --polynomial --vector-row5` and select
`stage_one="prac-arm64", vector_row5=True` on the owner or reference
executor. The option uses a separate five-limb PRAC kernel and binds
its image on resume. [Build and resume details](ecm/reference_native/README.md#five-limb-prac-carry-chains)

Build with `--prac-arm64 --polynomial --vector-row6` and select
`stage_one="prac-arm64", vector_row6=True` for the separate six-limb kernel.
Select both vector options for the combined image.
[Build and resume details](ecm/reference_native/README.md#six-limb-prac-carry-chains)

The explicit polynomial codec `rns-late-short-montgomery-crt` enables
shorter transforms for 30–32-byte moduli in the cubic 4,620-wheel,
480-block layout. [Reference ECM polynomial options](ecm/reference_native/README.md#polynomial-continuation)

The explicit codec `rns-short-root-projection` shortens the reciprocal
and scaled root product for eligible single-block polynomial tiers.
Pass it in the codec field of `ReferenceECMExecutor(polynomial_tiers=...)`.
[Reference ECM polynomial options](ecm/reference_native/README.md#polynomial-continuation)

Select `polynomial_extension="square-13"` with explicit polynomial tiers
to use the positive quadratic continuation on Montgomery points.
[Geometry and resume](ecm/reference_native/README.md#polynomial-continuation)

The explicit `--prepared-abi` build option generates the reference ECM
CFFI declarations ahead of time to reduce first-search setup cost.

The `--f2-curves` image accepts explicit `curve_tiers` for Suyama-11
quotient, GKL4 quotient and Cd with scalar or pthread ECM. The provider
constructs charts in C and
rebuilds its duplicate history when a saved tier resumes. The native ECM
guide includes the build flags and portfolio example.

Polynomial images also accept a [translated cubic C source](ecm/reference_native/README.md#translated-cubic-source)
for caller-supplied two-torsion charts and Dickson continuation.
The direct owner accepts [ordered chart records](ecm/reference_native/README.md#ordered-chart-records)
to mix Montgomery charts, translated charts and Suyama parameters in
a single pthread batch.
The explicit [Edwards source image](ecm/reference_native/README.md#native-edwards-curve-source)
maps ordered twisted Edwards points to Montgomery coordinates inside
scalar or pthread setup. Saved searches bind the original records.

The [curve packages](ecm/native/README.md#explicit-f2-curve familys)
are available as a separate explicit native build. Checked stage-one exports
can continue in the [standalone polynomial owner](ecm/polynomial_native/README.md#standalone-continuation).

An explicit `ECMAllocation(mode="native-siqs-short-child-pretest", ...)`
uses the checked short native SIQS image for fresh 46–49-digit children of
a larger input. It applies the caller's ECM ceiling to those children after
native admission and bills preflight and search to the root budget. The
usual configured SIQS fallback applies when the short image is unavailable.
Checkpoint resumes keep the existing Python SIQS fallback.

Use `mode="native-siqs-61-child-pretest"` for a fresh 61-digit child of
a larger input. It uses the short image's bit-length parameter interpolation
and the same root resource ledger. Set only `pretest_work` to allow ECM up
to the specified work ceiling before handoff.

Use `mode="native-siqs-off-anchor-child-pretest"` to try the four-thread
short image on odd 53-digit cofactors or the ten-thread larger image on odd
78-digit cofactors. The current cofactor must be smaller than the original
input. This mode can add a SIQS stage when the original input selected no
relation engine. Before native admission the child keeps its ECM schedule.
An unavailable native image or a checkpoint resume uses the configured
Python SIQS policy or, when none was configured, the child's Python recipe.

Use `mode="native-siqs-expanded-child-pretest"` to include 54- and
79-digit children in the same scope. The 53–54-digit children use the
four-thread short recipe, and the 78–79-digit children use the ten-thread
larger recipe. Each admitted child gets the caller's ECM allowance.

Use `mode="native-siqs-ranged-child-pretest"` to extend that scope to
49–69-digit children. The other sizes in this band use the four-thread
numeric image and its bit-length interpolation. Each admitted child gets
the caller's ECM allowance and shares the original input's budget.

Use `mode="native-siqs-extended-range-child-pretest"` to add odd 42- and
71-digit descendants to the ranged-child policy. The 42-digit recipe
uses the short image and the 71-digit recipe uses the larger image,
each with four workers and bit-length interpolation. Set
`pretest_work=0, pretest_seconds=0` for immediate handoff after admission.

Use `mode="native-siqs-short-descendant-pretest"` to add odd 41-, 46-,
47-, and 48-digit proper descendants to the extended range. Once admitted,
these four sizes go straight to the four-worker short image. Other admitted
sizes keep the extended range's recipes and the caller's ECM allowance,
including any configured reference ECM curve limit.

Use `mode="native-siqs-72-77-child-fallback"` to add odd 72–77-digit
descendants to the short-descendant policy. These six widths keep the
full configured ECM schedule under the shared factorization budget.
After schedule exhaustion they use the larger native SIQS image with
four workers. Other admitted child widths use the usual short-descendant
rules and honor the caller’s pretest allowance. Use
`mode="native-siqs-72-77-child-fallback-10-workers"` to run the same late
handoff with ten SIQS workers at those six widths.

Use `mode="native-siqs-72-77-child-fallback-10-workers-wide-100"`
with `ReferenceECMExecutor(seed=seed, workers=4, stage_one="prac-arm64")`
for the experimental 100-digit extension. After the standard
140-curve schedule exhausts on the first proper odd cofactor
of at least 72 digits, it tries eight Suyama curves at 80K/130M
with cubic RNS continuation. The original input must have
100 digits. A hit uses the normal divisor recovery and
descendant dispatch. A miss uses the existing handoff if the
cofactor qualifies. The extension shares the current work, wall,
CPU, and memory allowances. Resume carries the paid prefix and
the native continuation state.

Use `mode="native-siqs-72-77-child-fallback-10-workers-wide-100-followup"`
with the same explicit executor to add four independently seeded Suyama
starts at 80K/73M. The follow-up starts only after all eight 80K/130M
curves exhaust on a cofactor without a configured native SIQS recipe.
It uses one cubic RNS block with wheel 30,030 and a 2,432-row limit,
under the same root resource allowances. Its separate checkpoint
preserves the completed wide search and the follow-up's settled
curves. A canceled in-flight curve can be retried with its earlier
work still charged. See the
[whole-call comparison](benchmarks/RESULTS.md#four-more-suyama-starts-on-unsupported-descendants).

Use
`mode="native-siqs-72-77-child-fallback-10-workers-wide-100-followup-short"`
to add the checked four-worker short SIQS image for odd proper descendants
of 100-digit inputs, from 120 bits through 45 decimal digits. Successful
native admission sends these descendants directly to SIQS. An unavailable
image permits the original ECM search. The wide curve plans are the same
as the follow-up mode, and the short allocation has a separate saved identity.

Use `mode="native-siqs-72-77-child-reference-ecm"` with automatic
whole-native ECM to try the reference ECM reference engine on odd 72–77-digit
descendants of 80-digit inputs. It uses eight workers, ARM64 PRAC and
paired continuation with wheel 210 on the 140-start schedule
`((200, 7700, 10), (2000, 81000, 30), (10000, 554000, 100))`, using the
same curve assignments as the matched incumbent run. Build the ARM64
paired image with `v2.ecm.reference_native.build --prac-arm64` as described
in the [reference ECM build instructions](ecm/reference_native/README.md).
Other inputs and schedules follow the ten-worker late handoff mode's usual
policy. Resumed calls keep the standard Python SIQS resume path.

Use `mode="native-siqs-72-77-child-reference-ecm-with-short-fallback"`
for the same 140-start route with immediate four-worker short SIQS on
proper odd descendants of 80-digit inputs from 120 bits through 44 decimal
digits. The immediate handoff requires successful short-image admission.
The late 72–77-digit handoff still uses the ten-worker larger image.

Use `mode="native-siqs-72-77-child-reference-ecm-padded"` to try the
zero-word ARM64 image on 253–256-bit cofactors admitted by that same
policy. It retains the 140 ordered curve assignments and uses paired
wheel 630 for the final tier. Build both the ordinary ARM64 paired
image and the zero-word padded paired image when using this mode.
[Build and resume details](ecm/reference_native/README.md#portfolio-use)

Use `mode="native-siqs-72-77-child-reference-ecm-tail"` to try an extra
16 Suyama starts at B1=40,000 and B2=3,000,000 after that same 140-start
prefix exhausts. The eight-lane cubic tail uses wheel 4,620, block 480 and
`rns-late-short-montgomery-crt`. Tail cofactors of 253–256 bits use padded
ARM64 PRAC. Build the ordinary paired image and the ordinary and padded
polynomial images. Both stages share the root budget. An interrupted tail
resumes from its saved curve boundary, keeping the completed prefix paid.
An exhausted tail hands off to the same ten-worker native SIQS recipe.
[Build options and resume details](ecm/reference_native/README.md#late-child-ecm-tail)

Use `mode="native-siqs-72-77-child-reference-ecm-suyama-32k"` with the
padded late-child allocation's builds and short SIQS fallback. It adds
16 ordered Suyama starts at B1=32,000 and B2=3,000,000 on admitted children
of up to 252 bits, after the existing 140 starts exhaust. Build the
ordinary ARM64 polynomial image for the cubic tail. The 253–256-bit
children use the padded prefix and its usual handoff.
[Build and checkpoint details](ecm/reference_native/README.md#32k-ordinary-width-suyama-tail)

Use `mode="native-siqs-72-77-child-reference-ecm-canonical"` to try
integrated ARM64 canonical multiplication in the ordinary-width paired
prefix. It uses the same ordered prefix, 32K cubic tail and SIQS handoff.
Build the separate paired image with `--prac-arm64 --canonical-four-limb`.
[Build and resume details](ecm/reference_native/README.md#canonical-four-limb-paired-prefix)

Use `mode="native-siqs-72-77-child-reference-ecm-vector-32k"` to try
the alternate four-limb PRAC image and wheel 630 for the last paired
tier. Build it with `--prac-arm64 --canonical-four-limb --vector-row4`.
The allocation uses the compact cubic continuation on ordinary-width
prefix misses. [Build and resume details](ecm/reference_native/README.md#four-limb-prac-carry-chains)

Use `mode="native-siqs-72-77-child-reference-ecm-packed-600k-32k"`
to try the packed paired image with wheel 630 and a 600K stage-two
bound on the last ordinary-width tier. Add `--packed-paired4` to the
vector paired build. [Build and resume details](ecm/reference_native/README.md#packed-paired-stage-two)

Use `mode="native-siqs-72-77-child-reference-ecm-packed-600k-32k-paired24"`
with the same builds to append 24 packed paired starts after the
ordinary-width cubic tail exhausts.
[Checkpoint and handoff details](ecm/reference_native/README.md#paired-suffix-after-the-compact-tail)

Use `mode="native-siqs-72-77-child-reference-ecm-packed-600k-32k-paired24-followup"`
to reuse the winning 2K/81K team for up to two starts on a composite
quotient of at least 60 digits after the first split.
[Eligibility and resume details](ecm/reference_native/README.md#optional-follow-up-on-a-composite-quotient)

The paired reference executor also accepts
`stage_one="prac-arm64-canonical-vector4-packed-short"` to use
four-word ARM64 arithmetic for three-word moduli.
[Build and checkpoint details](ecm/reference_native/README.md#short-point-radix-in-the-packed-image)

Select `stage_one="prac-arm64-canonical-vector4-packed-wheel210"`
in the paired reference executor to fuse wheel-210 arithmetic on
eligible four-limb moduli with the existing GCD sequence.
[Build and checkpoint details](ecm/reference_native/README.md#fused-terms-at-wheel-210)

The experimental `mode="native-siqs-72-77-child-reference-ecm-packed-600k-32k-paired24-followup-parts"`
also tries one independent start after a 10K/600K split leaves a composite
55–59-digit quotient. A successful follow-up queues both validated divisors
and the remaining cofactor separately.
[Eligibility and resume details](ecm/reference_native/README.md#direct-handoff-of-both-divisors)

Use `mode="native-siqs-72-77-child-reference-ecm-short-32k"` to select
the canonical prefix and the five additional short transforms in the
ordinary 32K cubic tail. Build the polynomial image with
`--prac-arm64 --polynomial --short-32k-products`. Its direct codec
name is `rns-late-short-32k`.

Append `--cubic-cursor-32k` to the build command to select the separate
`rns-late-short-32k-cursor` codec. The corresponding allocation is
`native-siqs-72-77-child-reference-ecm-short-32k-cursor`. It uses the same
bounds and persists its own checkpoint identity.
[Build and resume details](ecm/reference_native/README.md#additional-short-transforms-at-32k)

Use `mode="native-siqs-root-and-small-child-pretest"` to keep the ordinary
native SIQS pretest on eligible roots and hand off supported 49–63-digit
descendants immediately after child admission. The root keeps the caller's
allowance, including the reference executor's optional curve prefix.

Use `mode="native-siqs-root-and-sized-child-pretest"` with an explicit
`ReferenceECMExecutor` to extend this policy on 70-digit parents. After
native SIQS admission, a proper 64–69-digit child uses scalar ARM64 PRAC
and cubic RNS continuation. The schedule is six Suyama starts at
`(200, 7700)` and up to 24 at `(80000, 13000000)`, with wheel 6,930 and
block 720. The child ECM allowance is 48,000 work units at 64–65 digits
and 118,000 at 66–69. The four-worker numeric SIQS image receives misses.
The caller's pretest allowance applies to the ordinary root route.
The child and all other stages share the original factorization budget and
its fallback reserves. Use `ReferenceECMExecutor(seed=seed,
stage_one="prac-arm64")` to match the executor used outside the new child
route in the comparison.

Resume with the same config and reference executor settings. A saved child
ECM search keeps its plan and remaining work. Resumed SIQS uses the existing
Python resume path.

Set `sized_child_short_transforms=True` on that executor to use the
[short stage-two transforms](ecm/reference_native/README.md#portfolio-use)
for 28-byte sized-child cofactors. The setting binds the checkpoint identity.

For explicitly supplied paired Suyama schedules,
`ReferenceECMExecutor(reuse_checked_image=True)` shares the checked
native library across tiers of one search. The executor releases it
before returning to the portfolio.

Use `ReferenceECMExecutor(chart_tiers={(n, tier_index): records}, ...)`
to supply [ordered chart records](ecm/reference_native/README.md#ordered-chart-records)
for an explicit ECM tier. The tier index starts at zero. Set the
record count to the configured quota and select at least two workers
for that tier. Resume requires the same ordered packet.

The [prepared wheel-630 image](ecm/reference_native/README.md#prepared-wheel-630-continuation)
offers an explicit checked 10K continuation at either the ordinary 554K
coverage or the measured wider reference geometry.
The separate [prepared strict 600K image](ecm/reference_native/README.md#prepared-strict-600k)
keeps the strict prime interval and binds its own checkpoint identity.
Use `mode="native-siqs-72-77-child-reference-ecm-prepared-600k-32k"`
for the prepared prefix and the 16-start cubic tail on ordinary-width
late children.
The explicit `mode="native-siqs-72-77-child-reference-ecm-prepared-600k-32k-winning-followup"`
also replays the winning 2K/81K curve on an ordinary-width child
when the quotient has at least 60 digits and a base-2 compositeness
witness. The replay reuses the active paired plan and queues any second
proper divisor directly for classification. An interruption keeps the
first split. The mode has its own checkpoint identity.

Use `mode="native-siqs-72-79-child-reference-ecm-prepared-600k-32k"`
to add a fixed 140-curve ECM prefix at the automatic native SIQS
handoff for 78- or 79-digit cofactors of 80-digit inputs. It tries 10
curves at 200/7,700, 30 at 2,000/81,000 and 100 at 10,000/554,000
with eight workers. The fixed prefix has a separate checkpoint identity
and shares the caller's root budget and SIQS time and CPU reserves.
The 72–77-digit handoff uses the prepared prefix and cubic tail.
[Complete factoring results](benchmarks/RESULTS.md#complete-ecm-to-siqs-comparison-at-78-and-79-digits).

Three experimental modes extend this allocation. Append `-direct-600k`
to widen the last 10K continuation to 600,000 with the same 100 curve
starts. Append `-direct-cubic` to try 16 independent Suyama curves at
32,000/3,000,000 with cubic continuation after the paired prefix runs out.
Append `-direct-600k-cubic` to combine them. Each choice has its own
direct-handoff checkpoint identity. A cubic checkpoint resumes with
the paired prefix already paid, and SIQS receives the original fallback
reserves. These choices apply to the 78–79-digit direct handoff.
[Exploratory measurements](benchmarks/RESULTS.md#supplemental-cubic-ecm-at-direct-siqs-handoffs).

Append `-direct-cubic-rns33` to use the separately built short-transform
image for 33-byte direct cubic cofactors. It uses the same 16 starts and
32K/3M bounds. The ordinary cursor image takes the 256-bit handoff.
The RNS33 policy has its own saved checkpoint identity.
[Build instructions](ecm/reference_native/README.md#short-transforms-for-33-byte-cubic-cofactors).

Append `-direct-cubic-rns33-32-curves` to extend the direct cubic
allowance to 32 ordered Suyama starts at the same bounds. The native
owner keeps the first 16 starts in place and continues with 16 fresh
starts after exhaustion. Its checkpoint binds the complete ordered
stream, including progress into the second wave. The original SIQS
time and CPU reserves apply across both waves.
[Family and allowance measurements](benchmarks/RESULTS.md#curve-family-coverage-after-the-direct-cubic-wave).

Append `-direct-cubic-rns33-32-curves-hessian` to try 16 independent
Hessian charts after all 32 Suyama curves are exhausted. The same native
owner and 32K/3M continuation serve both waves. The checkpoint preserves
the paid Suyama prefix, any completed chart setup and the ordered
Hessian suffix. The caller's SIQS time and CPU reserves apply throughout.
[Hessian follow-up measurements](benchmarks/RESULTS.md#curve-diversity-after-32-settled-suyama-misses).

Append `-direct-cubic-rns33-32-curves-hessian-24` to use the first
16 Hessian charts followed by eight distinct charts from the same
catalogue. This allowance has its own checkpoint identity and uses
the same native images and SIQS reserves.

Append `-direct-cubic-rns33-32-curves-hessian-24-suyama-24` to
also try 24 independent Suyama starts at 32K/3M after all 24
Hessian charts miss. The third wave uses the same owner and
fallback reserves. A distinct checkpoint resumes its settled
curve prefix without rebuilding the completed chart packet. On resume,
untouched descendants retain automatic native SIQS admission when eligible.
[Fresh suffix measurements](benchmarks/RESULTS.md#fresh-suyama-suffix-after-the-24-chart-wave).

Append `-with-70-digit-fallback` to that allocation to also admit proper
odd 70-digit descendants of 80-digit inputs after their usual ECM
schedule exhausts. Automatic SIQS uses the calibrated ten-worker numeric
recipe. The option retains the caller's fallback reserves and has its own
direct ECM checkpoint identity.
[70-digit fallback measurements](benchmarks/RESULTS.md#70-digit-native-siqs-after-the-direct-ecm-split).

Use `mode="native-siqs-root-and-sized-child-with-short-fallback"` with
the same reference executor to also hand odd 41-, 46-, 47- and 48-digit
proper descendants of 70-digit parents directly to the four-worker short
SIQS image after admission. The 64–69-digit ECM plan and child allowance
are the same as in the sized policy.

Use `mode="native-siqs-root-and-sized-child-with-extended-short-fallback"`
to also admit odd proper descendants from 120 bits through 44 decimal
digits for 70-digit parents. Admission uses the same short image and four
workers. The root and sized-child ECM policies are inherited from the
short-fallback mode.

With `mode="native-siqs-sized-child-pretest"`, a 53-digit child goes
directly to SIQS after admission. A 78-digit child gets the caller's
ECM allowance. The uniform-input trial used `pretest_work=48_000`
with six curves at (200, 7,700) and up to 24 at (80,000, 13 million).
The useful allowance depends on the ECM schedule.

The explicit reference ECM executor also accepts a
`native_pretest_curve_limit` for `mode="native-siqs-pretest"`. On a
cofactor admitted to native SIQS, the limit takes a prefix of the saved
ECM schedule while preserving its curve assignments. In the extended-range
child mode, use `native_child_pretest_curve_limits={71: 18}` to cap
admitted 71-digit descendants at 18 scheduled starts. The
[reference backend guide](ecm/reference_native/README.md) describes its
checkpoint behavior.
An explicit polynomial tier can select `rns-montgomery-crt` for fixed-limb
CRT reconstruction with the ordinary RNS transform geometry.

## Python usage

Use the bounded portfolio when stages and recursive children must share one
root resource owner:

```python
from v2.execution.budget import Budget
from v2.portfolio import factorize_bounded

n = 626100403
run = factorize_bounded(
    n,
    seed=7,
    budget=Budget(seconds=30, cpu_seconds=30),
)
assert run.result.reconstruct() == n
print(run.reason, run.result.complete)
for factor in run.result.factors:
    print(factor.value, factor.exponent, factor.certainty.value)
print("Unresolved:", run.result.remaining)
```

`run.result.complete` means no unresolved cofactors remain; `proven` additionally
requires proven certainty for every factor. The compatibility API
`v2.factor.factorize()` remains available. Individual rho, p−1, ECM and QS jobs
return splits; recursive classification belongs to the portfolio.

The [API guide](docs/API.md) covers result types and low-level imports.
[Checkpoint guidance](docs/CHECKPOINTS.md) explains portable resume, total
allowances and charged validation. Saved jobs retain their arithmetic backend,
configuration and consumed work.

## Resource API

`Budget(seconds=None, cpu_seconds=None)` leaves wall and aggregate CPU unlimited.
The default RSS guard is `floor(4 * physical_memory / 5)`. Set `rss_bytes` to an
integer byte cap or explicitly pass `rss_bytes=None` to disable it. CLI equivalents
are `--seconds`, `--cpu-seconds`, `--rss-bytes` and `--no-rss-limit`. Library calls
remain quiet. `used` counts algorithmic work for diagnostics; it cannot refuse work.

macOS uses libproc through ctypes to sum current RSS over the owned process tree.
The parent is included; shared pages can be counted multiple times. Samples run
at entry and publication boundaries. Ordinary cooperative polls throttle
sampling to once per 50 ms; a long atomic operation can delay the next sample. Allocations, native operations and active worker stages can
overshoot the guard. Denied live libproc observations raise
`ProcessObservationDeniedError`. If the final libproc query is denied, the
worker's reaper uses `wait4` CPU seconds. Retained workers start from their
current lifetime counter, including a separate baseline for reaped descendants.

Only root wall, aggregate CPU, observed RSS and an optional checkpoint save cap
refuse resources. Internal stores, graphs, matrices and scratch grow as needed.
Partial FIFO capacities, caches, packet widths, numerical search effort and exact
representation/provenance checks retain their policies. Stage allocations order
work: exhausting a stage share hands remaining root resources to the next stage;
an underfunded fallback reserve no longer vetoes that handoff.

Removed arguments raise `RemovedResourceLimitError`, naming the argument and its
replacement. This includes `work_limit`, internal `memory_bytes`, `max_atoms`,
`max_relations`, child `checkpoint_bytes`, worker grants and the former CLI flags
`--work-limit`, `--memory-mib`, `--ecm-memory-mib`. Cache byte capacities remain
supported where they control retention.

Resource stops expose the limit name, observed/requested value, limit value and
scope. Cancellation, finite numerical exhaustion, `allocation_failure`, I/O
failure and unsupported encoding retain distinct identities. Interrupted
publication poisons its owner; it cannot be reused or checkpointed.

Checkpoints use resource version `observed-resources/saved-history-v3`. Older
resource schemas raise `UnsupportedResourceVersionError`; there is no migration.
Resumes inherit recorded cumulative charges plus the current invocation. Work
and resource consumption after the last valid save are **not recovered** after
a crash or skipped save. A caller retaining the live `Budget` keeps those unsaved
charges across retries. No durable ledger is built; benchmark/study ledgers remain
the authority for experiment charges. Paused intervals are excluded.

Saving is optional. `atomic_save(path, snapshot, checkpoint_bytes=None)` has no
size cap by default; CLI `--checkpoint-bytes` supplies one. Oversize records
`checkpoint_size_skip` with requested/limit bytes, preserves the old file and
continues factoring. Saves use only published state, a temporary sibling,
flush/fsync, atomic `os.replace` and directory fsync. Before replacement, an interrupted write leaves the previous checkpoint valid.
Atomic replacement exposes a complete old or new file; a later directory-fsync
failure can leave the complete new file installed. Allocation or I/O failure retains its own cause.

## Optional GMP backend

Install into the selected PyPy environment:

```sh
pypy3 -m venv v2/.venv
v2/.venv/bin/python -m pip install -r v2/requirements-gmp.txt
v2/.venv/bin/python -m v2.factor 626100403 --bounded --backend gmpy2-mpz
```

The default remains `python-int`; explicit `gmpy2-mpz` selection requires the
optional dependency. See [arithmetic backends](common/README.md#arithmetic-backends)
for compatible configurations and checkpoints.

## Engine guides

<!-- Compatibility fragments for engine sections moved out of this overview. -->
<a id="automatic-ecm-execution-scope"></a>
<a id="automatic-ecm-workers"></a>
<a id="explicit-pthread-ecm-owner-on-b4a"></a>
<a id="remaining-native-ecm-delivery-9-november-2026"></a>
<a id="whole-curve-openmp-experiment-10-november-2026"></a>
<a id="explicit-production-openmp-ecm-owner"></a>

- [ECM](ecm/README.md): algorithms and standalone use;
  [execution and native owners](ecm/EXECUTION.md) cover automatic routing,
  workers, builds, resource accounting and checkpoints.

<a id="current-qs-workers-and-selected-defaults"></a>

- [QS/MPQS/SIQS](qs/README.md): algorithms, configuration, process workers,
  selected numerical policies and resume contracts.

<a id="explicit-native-siqs"></a>

- [Native SIQS](qs/native_siqs/README.md): build commands, packaged recipes,
  the opt-in packed atom build, automatic admission, explicit selection,
  Python fallback and resume limits.

## Methods and packages

| Path | Contents |
| --- | --- |
| [factor.py](factor.py), [portfolio.py](portfolio.py) | Public API/CLI, recursive bounded factoring and stage/fallback coordination. |
| [common/](common/README.md) | Exact arithmetic, preprocessing, prime generation and primality certainty. |
| [rho/](rho/README.md) | Brent rho splitting. |
| [pm1/](pm1/README.md) | Pollard p−1 and bounded campaigns. |
| [ecm/](ecm/README.md) | Montgomery ECM, verified chains and continuation programs. |
| [qs/](qs/README.md) | QS/MPQS/SIQS, SSS/SSSf, relation stores, filtering and extraction. |
| [execution/](execution/README.md) | Shared budgets, stage jobs, schedules and resource allocation. |
| [docs/](docs/) | CLI, API and checkpoint guides. |
| [tests/](tests/README.md) | Arithmetic, ownership, continuation and integration checks. |
| [benchmarks/](benchmarks/README.md) | Reusable runners, versioned inputs and measurement summaries. |

Collector configuration and storage contracts live in
[QS configuration](qs/CONFIGURATION.md) and [collector policies](qs/COLLECTORS.md).
[STATUS](STATUS.md), [ROADMAP](ROADMAP.md) and [POLICY](POLICY.md) track current
behavior, future work and experiment rules. [Results](benchmarks/RESULTS.md)
and the [changelog](../CHANGELOG.md) retain scoped decisions. Generated evidence,
research and scratch remain local in ignored results/audit directories.

## Development

```sh
pypy3 -m venv v2/.venv
v2/.venv/bin/python -m pip install ruff==0.14.14 pycodestyle==2.14.0
make -C v2 test
make -C v2 lint
```

Use the shared performance lock for full suites and measurements. See
[tests](tests/README.md) and [contributor guidance](../AGENTS.md) for the workflow.

## License

Active v2 code is licensed under the [MIT License](LICENSE). It permits reuse,
modification and redistribution, including commercial use, with the copyright
and permission notices retained. It is supplied without warranty.

This grant covers v2 project code and documentation. External dependencies
and linked papers retain their own terms. The preserved v1 baseline is outside
this new grant; its original source notices and provenance remain unchanged.
