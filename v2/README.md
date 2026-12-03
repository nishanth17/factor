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

Native interfaces use descriptive namespaces. ECM packets expose `ecm_*`,
curve-family operations expose `ecm_curve_family_*`, polynomial continuation
exposes `polynomial_*`, and SIQS matrix interfaces use `matrix_*` and
`lanczos_*`. Python wrappers, manifest fields and source filenames follow
the same names. Build curve packages with `--curve-families`; the standalone
ECM build places them under `native/build/curve_family/`.

Rebuild optional libraries when updating from the milestone-named interfaces.
The checked source, ABI declarations and manifest must come from the same
checkout. Native saved searches remain bound to their original build and
must use that build to resume. Durable historical schema tags and immutable
benchmark fixture names retain their recorded values.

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

Use `ReferenceECMExecutor` as the bounded portfolio's explicit
`ecm_executor`. It accepts paired wheels and polynomial tiers identified
by `(B1, B2, wheel, block, codec)`. The numerical schedule still comes from
`PortfolioConfig.ecm_tiers`; geometry and execution choices bind the saved
search. A resumed call needs the same source/build and configuration.

| Selection | Supported path and guide |
| --- | --- |
| Stage one | Prime powers and PRAC, with explicit macOS ARM64 images for ordinary, padded, canonical or packed arithmetic. [Native ECM](ecm/reference_native/README.md) |
| Polynomial stage two | Linear, Dickson cubic and `square-13` extensions. The caller selects geometry, worker count and coefficient codec. [Continuation options](ecm/reference_native/README.md#polynomial-continuation) |
| Exact transforms | Packed GMP products and exact RNS transforms; explicit fixed-limb CRT, short products and scaled root projection. [Polynomial arithmetic](ecm/polynomial_native/README.md) |
| Curve construction | Native Suyama-11/GKL quotient and Cd providers; ordered twisted Edwards points mapped to Montgomery charts; supplied Montgomery and translated cubic records. [Chart formats](ecm/reference_native/README.md#ordered-chart-records) |
| Full-point curves | Separate checked curve-package build with Edwards, Hessian and differential formulas, resident scalar programs and checked state exports. [Curve packages](ecm/native/README.md#explicit-curve_family-curve-packages) |
| ECM before SIQS | Explicit pretest allowances, curve prefixes and selected descendant modes. Each preserves paid work and the documented fallback/resume boundary. [Portfolio choices](ecm/reference_native/README.md#portfolio-use) |

The public APIs validate geometry and supported combinations. For example,
translated cubic charts require their dedicated continuation. The measured
80-digit square schedule uses 17 Suyama starts at 80K/32.5M, wheel 9,240,
block 960 and four polynomial workers. This is an opt-in measured recipe.
Its covered curve orders differ from the cubic and linear continuations.
[Recipe evidence](benchmarks/RESULTS.md#wider-quadratic-geometry-on-fresh-starts)

The standalone `NativePolynomialKernel` and `NativeContinuation` accept
checked polynomial inputs or an exported stage-one point. They share the
polynomial image with reference ECM and validate the source, GMP dependency
and ABI. [Standalone continuation](ecm/polynomial_native/README.md#standalone-continuation)

Native builds are explicit developer actions. The build commands, required
GMP headers, compiler options, prepared CFFI bindings and image directories
are in the engine guides. Missing builds can decline automatic admission
before work begins; explicit backend requests report an unavailable build.
After admission, arithmetic or native failures propagate with their charges.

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
