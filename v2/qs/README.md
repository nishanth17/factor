# Quadratic-sieve and relation engines

QS/MPQS, self-initializing quadratic sieve (SIQS), experimental Smooth Subsum
Search (SSS/SSSf), and shared relation/filtering/extraction machinery for
PyPy implementing Python 3.11. The Python-integer backend needs no third-party
packages.

The [native SIQS engine](native_siqs/README.md) documents
its C/GMP/NEON builds, packaged recipes and automatic admission. Eligible fresh
SIQS calls use it when the checked optional build is available; otherwise they
use Python. `--qs-kernel python`, explicit worker settings and checkpoint calls
retain the Python engines and process-worker settings described below.

## Setup and run

Run from the repository root with a PyPy installation implementing Python 3.11:

```sh
make -C v2 runtime
pypy3 -m v2.factor 626100403 --method siqs --bounded --seed 7 \
  --seconds 30 --cpu-seconds 30
pypy3 -m v2.factor --help
```

| Engine | Role |
| --- | --- |
| QS | Fixed-polynomial reference collector |
| MPQS | Independent polynomials, including external-square coefficients; [Silverman, *The Multiple Polynomial Quadratic Sieve* (1987)](https://doi.org/10.1090/S0025-5718-1987-0866119-8). |
| SIQS | CRT/Gray families, reused roots and shared verified relations; [Alford–Pomerance, *Implementing the Self Initializing Quadratic Sieve on a Distributed Network*](https://math.dartmouth.edu/~carlp/implementing.pdf). |
| SSS | CRT collision candidates and exact smoothness recovery; [Hittmeir, *Smooth Subsum Search* (2023)](https://arxiv.org/abs/2301.10529v2). |
| SSSf | SSS with an optional lossy candidate filter |

The CLI accepts `--method qs|mpqs|siqs|sss|sssf`; `--siqs` enables portfolio
fallback. See the [CLI guide](../docs/CLI.md) for resource and checkpoint flags.

For a bounded library job:

```python
from v2.execution.budget import Budget
from v2.qs import SIQSConfig, SIQSJob

n = 4001 * 5003
job = SIQSJob(
    n, seed=7,
    config=SIQSConfig(base_bound=200, half_width=256),
    budget=Budget(seconds=30, cpu_seconds=30),
)
result = job.run()
assert (result.divisor or 1) * result.cofactor == n
print(result.reason)
```

Jobs return a split and remaining cofactor. Recursive terminal classification
belongs to [`factorize_bounded`](../docs/API.md). Omitting the SIQS configuration
uses automatic selection; explicit `SIQSConfig()` keeps reference fields.
The [configuration guide](CONFIGURATION.md) describes defaults, optional
policies and supported combinations; [collector policies](COLLECTORS.md)
document the detailed intake, storage and checkpoint contracts.

`default_siqs_config(recipe="calibrated")`
retains the omitted-grant recipe; `recipe="reference"` selects the former explicit
non-calibrated recipe without making a resource cap select mathematics.

## Techniques

The engines combine exact arithmetic with bounded collection and reuse.
The papers linked here describe algorithmic foundations; buffer layouts,
resource accounting and policy combinations are specific to this implementation.

The native SIQS route also implements Knuth–Schroeppel multiplier scoring,
Tonelli–Shanks roots, word-root and GMP polynomial paths, generated cofactor
ECM with shared baby steps, and bounded Brent fallback. Its short/numeric
recipes use cached GF(2) elimination. The larger recipe uses sparse block
Lanczos with exact dependency recovery and a dense fallback. Selected NEON
kernels accelerate root setup, candidate recovery and matrix XOR operations.
The native guide lists the complete recipe flags and their eligibility.

Native collection uses pthreads with private polynomial/sieve workspaces and
a shared family counter. Workers join before postprocessing. Python process
collection instead validates returned packets in the authoritative parent
store and supports checked checkpoint resume. An interrupted native one-shot
collection records its spent resources and discards native state before the
portfolio's documented Python resume boundary.

| Area | Techniques available |
| --- | --- |
| Polynomial setup | Exact factor-base roots and eligible-prime counts; parity-aware polynomial forms; coupled multiplier scoring and optional norm previews; streamed A assignments with reachable product windows and paired completion; CRT/Gray families and adjacent sign schedules. |
| Root reuse | Bounded modular Gray-update tables, derivative-inverse reuse, cached prime-power plans and complete same-A higher-root transfers, with ordinary exact lifting for exceptional or capacity-limited cases. |
| Sieving | Conservative integer/fixed-point scores, prime-power marking, periodic presieves, guaranteed two-adic initialization, density/unrolled kernels, fused score/hit updates and candidate scanning. Flat sparse queues use additive offsets; native-width hit words and epochs defer wide-mask construction to selected candidates. |
| Recovery and admission | Separate reporting/product/endpoint bounds; exact impossible-domain rejection; bounded splitter portfolios, batch-GCD and known-endpoint hints, split memoization and candidate-only smooth-part recovery using product/remainder trees ([Bernstein, *How to Find Smooth Parts of Integers*, 2004](https://cr.yp.to/factorization/smoothparts-20040510.pdf)). Admissions reconstruct residuals and verify their declared types. |
| Relation graphs | Single/double-large-prime matching ([Lenstra–Manasse, *Factoring with Two Large Primes*, 1994](https://doi.org/10.1090/S0025-5718-1994-1250773-9)), optional three-endpoint and opaque-residual policies, incidence elimination, shorter-cycle searches, congruence deduplication and checked equal-parity dependencies. Original atoms, repeated primes and square corrections remain recoverable. |
| Records and ownership | Packed/base-index exponents, append-only slabs, integer provenance, lazy combined rows, exact representation witnesses and checked proof reuse. Optional bounded opaque staging/conversion, cheap-factor recomputation and disk-backed cold records control retained ownership. |
| Filtering and extraction | Useful-row/deficit targets and collection-aware solve cadence; duplicate, singleton and weight-two filtering; reversible sparse/component views, fill-aware merges and optional panel kernels; joint exponent products and exact congruence/GCD extraction. |
| Execution | Reused buffers, progress-only internal collection, grouped work reservations and bounded cooperative polling. SSS uses CRT collisions and product/remainder trees; experimental serial/thread/process family workers verify returned relations centrally. |

Some techniques are explicit policy choices. Extra reporting thresholds and
SSSf filters can deliberately lose candidates; growing-DLP and expanded
collectors have narrower worker/SSS compatibility. Public `collect()` returns
owned snapshots while internal jobs can retain the live store.

Every admitted relation retains checked sign, exponents and provenance. Parity
alone is insufficient: dependencies lift to original relations, both GCD signs
remain available, and every returned split must satisfy `1 < g < n` and divide
n exactly. Trivial dependencies permit finite further collection.

## Resume and resource bounds

`job.run(max_blocks=...)` pauses at block boundaries. Save with
`job.checkpoint()` and restore with `SIQSJob.from_checkpoint(...)`, supplying
the total allowance. Restore verifies arithmetic, provenance and saved policy
identities; compatible extensions use `allow_extension=True` and retain consumed
work and traversal progress. `QSJob` supports in-memory continuation; SSS has
its own checked serializer.

Work is diagnostic. Root wall/CPU are optional; sampled RSS defaults to 80%
of physical memory. Internal stores grow under that root guard. Derived root tables, presieves,
queues and hit helpers rebuild with charges and exact fallbacks. A refusal
before publication is resumable. `RelationPublicationError` invalidates the
live store; restore its previous completed checkpoint. Explicit cold-record
storage does not automatically spill the growing relation graph.

## Current QS workers and selected defaults

`v2.qs.current_parallel.CurrentParallelSIQSJob` accepts a concrete current
`SIQSConfig` or `CountedSIQSConfig`, a root `Budget`, and `QSWorkerConfig`.
Growing DLP and the collector-policy cost-report configuration are supported. The interface
preserves width, multiplier, parity/sign, roots, queues and exact recovery,
with one authoritative parent relation/partial/cycle store.

`QSWorkerConfig(workers=1)` through `workers=20` select spawned PyPy3.11
processes; counts above the host's ten cores are explicit oversubscription
experiments. `mode="serial"` executes the same packets locally. Pass an explicit
`CollectionPool` to retain processes across jobs. The portfolio accepts
`factorize_bounded(..., qs_workers=settings, qs_pool=pool)` at SIQS handoff,
including recursive cofactors. Omitted `qs_workers` selects the digit-based
process recipe below; explicit `qs_workers=None` forces serial S0. Retained ECM and QS
processes share the root's observed wall, aggregate CPU and current-tree RSS.
There are no parent/worker memory reservations, provenance/history quotas,
prepaid work/CPU leases or aggregate logical-byte admission checks. Former
resource keywords raise `RemovedResourceLimitError` naming the argument.

Automatic QS with the Python-integer backend uses the Y0 numerical policy
measured by S0 and the worker calibration. Routing uses the original call's decimal input size and
the nearest row; exact ties choose the smaller size. Below 40 remains serial.

| Anchor digits | Workers / polynomials per task |
| --- | --- |
| 40 | C4/p4 |
| 50 | C4/p8 |
| 55 | C4/p16 |
| 60 | C8/p16 |
| 65 | C14/p64 |
| 70 | C8/p64 |

Above 70 inherits C8/p64: **extrapolated**, not validated larger-size
performance. Numerical policy retains Y0's existing 62/75/80 definitions
without adding calibration rows or running probes. Intermediate 50+ numerical
recipes inherit the nearest defined Y0 geometry; above 80 inherits 80. Existing numerical settings below 50,
non-native backends, explicit constructors and `recipe="reference"` remain
available. Automatic portfolio SIQS eligibility is unchanged; explicit
`--siqs` or `--method siqs` selects the engine outside those bands.

The selected worker bundle retains 64 MiB state cache, lookahead 4, packet
transport, worker verification, coefficient caching and private semaphore
stops. It keeps max_batch_atoms 2048 and all frozen capacities. Pools start
only when SIQS is reached. Worker timelines and full profiling stay off.
Use `--qs-workers serial` at the CLI or
`factorize_bounded(..., qs_workers=None)` in Python to force serial QS with
the same numerical policy. Saved automatic calls retain their concrete
worker recipe; saved serial calls stay serial. Explicit worker checkpoints
continue to require their original settings. Changing execution mode mid-resume
is refused. The checkpoint's `qs_routing` marks above-70 extrapolation.

Root wall/CPU limits are optional; RSS defaults to 80% of physical RAM.
For an explicit guard, use `Budget(rss_bytes=18 * 2**30, seconds=...)`.
OS observations include process startup and final CPU at reaping. Reported
work remains diagnostic; missing private reports leave its amount unknown
rather than inventing a full lease. Root limits are cooperative and may
overshoot between observations or indivisible arithmetic operations.

Configuration and execution settings remain fixed across resume. Version-3
current-worker checkpoints carry the H3 resource version, observed saved
history, published prefixes, pending admission, provenance and numerical
split-call allocations. Old resource schemas are rejected. Checkpoint encoding
has no internal size cap; optional file persistence uses
`atomic_save(..., checkpoint_bytes=...)`, which records an oversized-save skip
without discarding the factoring result. Derived solver/root/proof caches
rebuild with their actual execution cost. Width growth, nested recovery and
native threads remain unsupported by this experimental interface.

Scheduling and representation options remain explicit:

- `polynomials_per_task` selects a packet's original Gray prefix.
  `whole_family=True` groups a configured family without adding polynomials.
  `lookahead=N` adds at most four queued/pending credits per worker. Atom and
  wire capacities continue the same unpublished cursor when a packet fills.
- `reuse_state=True` retains an identity-bound context and reusable family and
  collector scratch. `state_cache_bytes` controls retention; an oversized
  context uses uncached packets. Recovery hints and polynomial queues are
  invalidated at their original boundaries. Missing installation acknowledgments
  retire only the owned pool. Retained pools pin worker settings.
- `lease_budget=True` retains the experimental packet-local diagnostic counter
  and 64-action root-cancellation cadence. It no longer introduces resource
  leases. `grouped_lease_charging=True` combines two marking-counter updates
  only within that polling interval and remains disabled by default.
- `packed_transport=True` publishes checked varint rows with private reusable
  buffers, unchanged numerical publication boundaries and strict checkpoint
  base64. `verification="worker"` verifies before publication; the parent still
  checks ordered insertion. `verification="batch"` prevalidates bounded groups.
  A bare `QSWorkerConfig()` uses full parent verification; the selected
  automatic bundle uses worker verification.
- `private_stop=True` gives each process its own stop flag and requires the
  packet-local counter. `stop_backend="semaphore"` replaces each Event with
  an exclusive-reader nonblocking semaphore. Both preserve cooperative polling.
  `cpu_snapshot=True` selects a private coherent counter snapshot; these
  diagnostics do not add worker CPU a second time to the observed root ledger.
- `family_affinity=True` pins a family to one process and requires retained
  state; use the same option on `CollectionPool`. Small credit windows can leave
  workers idle. `arrival_order=True` is a separate trajectory-changing option,
  rejects fixed-work execution and validates its arrival witnesses on restore.
- `coefficient_cache=True` retains a bounded parent CRT template during merge.
  `packed_queue` stores sparse events in 64-bit words; unsupported shapes use
  exact direct marking. `byte_stamps` selects checked byte epochs with charged
  wraparound clears. These mechanisms remain disabled unless selected.
- `wide_hits`, `wide_inverses` and `wide_transfers` enlarge the corresponding
  real cache capacities. `pruned_transfers` replays a complete cached root pair
  after window pruning. Their exact arithmetic and fallback paths are unchanged;
  removed total-memory estimates no longer select or refuse these caches.

The recorder entry point remains `pypy3 -B -m v2.benchmarks.qs.a7a.runner`.
Frozen pre-H3 recipes are translated only at the benchmark boundary; their old
resource fields remain historical metadata. Production constructors and
checkpoint restoration do not accept those fields. Historical G2H/G3 timings
need revalidation on the combined H3 source. No automatic worker selection or
performance adoption follows from this integration. Detailed local evidence
and handoff remain under `v2/audit/a7a/`.

## Source map

| Modules | Responsibility |
| --- | --- |
| [__init__.py](__init__.py), [siqs.py](siqs.py), [defaults.py](defaults.py) | Public exports, QS/MPQS/SIQS orchestration and fresh automatic selection |
| [factor_base.py](factor_base.py), [polynomial.py](polynomial.py), [score.py](score.py) | Exact factor-base roots, norm identities and integer score bounds |
| [multiplier.py](multiplier.py), [norm_multiplier.py](norm_multiplier.py) | Reference/coupled multiplier scoring and explicit bounded norm previews |
| [count_policy.py](count_policy.py), [capacity.py](capacity.py) | Charged eligible-base counts, capacity diagnostics and monotone resume allowances |
| [families.py](families.py), [assignment_stream.py](assignment_stream.py), [product_window.py](product_window.py) | CRT/Gray families, bounded assignment streams and reachable product windows |
| [root_updates.py](root_updates.py), [coordinate_family.py](coordinate_family.py), [sign_schedule.py](sign_schedule.py) | Bounded modular Gray deltas, coordinate views and adjacent sign schedules |
| [external_square.py](external_square.py), [reference_collector.py](reference_collector.py) | External-square MPQS coefficients and exhaustive division control |
| [sieve_collector.py](sieve_collector.py), [power_sieve.py](power_sieve.py), [collector_kernels.py](collector_kernels.py) | Collector policies, exact Hensel lifting, conservative scores and marking/scan kernels |
| [sparse_queue.py](sparse_queue.py), [power_reuse.py](power_reuse.py), [hit_words.py](hit_words.py) | Per-polynomial flat queues, complete same-A higher-root transfers and native-width recovery metadata |
| [relations.py](relations.py), [storage.py](storage.py) | Exact relation/provenance verification and transactional publication contracts |
| [large_primes.py](large_primes.py), [large_prime_collector.py](large_prime_collector.py), [large_prime_checkpoint.py](large_prime_checkpoint.py) | Residual certification, DLP graph admission and checked DLP restore |
| [yield_support.py](yield_support.py), [yield_collector.py](yield_collector.py), [yield_feedback.py](yield_feedback.py) | Checked proof/congruence reuse, useful intake and bounded reporting/target feedback |
| [extended_policy.py](extended_policy.py), [extended_collector.py](extended_collector.py), [residual_relations.py](residual_relations.py) | Expanded/bounded policy classes, generalized transactional admission and residual type contracts |
| [cofactor_policy.py](cofactor_policy.py), [recovery_batch.py](recovery_batch.py) | Finite splitter strategies, batch hints, memoization and candidate smooth-part recovery |
| [opaque_staging.py](opaque_staging.py), [opaque_conversion.py](opaque_conversion.py), [yield_memory.py](yield_memory.py) | Bounded opaque FIFO/conversion and shape-based ownership/scratch reservations |
| [residual_kernel.py](residual_kernel.py), [short_cycles.py](short_cycles.py), [equal_parity.py](equal_parity.py) | Integer-handle residual incidence, bounded shorter paths and checked two-row dependencies |
| [packed_relations.py](packed_relations.py), [indexed_relations.py](indexed_relations.py), [factor_witness.py](factor_witness.py) | Packed/indexed factors, append-only provenance slabs and exact representation witnesses |
| [lazy_relations.py](lazy_relations.py), [cold_factors.py](cold_factors.py) | Deferred combined-row arithmetic, cheap-factor recomputation and bounded persistent cold records |
| [linear_algebra.py](linear_algebra.py), [structured_matrix.py](structured_matrix.py), [incremental_structure.py](incremental_structure.py) | Provenance-preserving GF(2) filtering, sparse/panel kernels and incremental singleton structure |
| [extraction.py](extraction.py), [pipeline.py](pipeline.py) | Verified preparation, dependency/extraction orchestration and validated congruence splits |
| [checkpoint.py](checkpoint.py), [extended_checkpoint.py](extended_checkpoint.py) | Versioned checked SIQS stores and expanded-policy restore |
| [sss.py](sss.py), [smooth_batch.py](smooth_batch.py), [sss_checkpoint.py](sss_checkpoint.py) | SSS/SSSf collision search, exact smooth-part trees and checked SSS continuation |
| [parallel.py](parallel.py) | Experimental bounded family workers and central result verification |

[QS benchmarks](../benchmarks/qs/README.md) describe the runners.

The incumbent collector binds scalar marking, scanning and native sparse
queue implementations at construction. Disabled grouped charging, fused
scanning, packed queues and pruned replay add no option guards to those
selected block/root loops. Optional implementations remain available through
their explicit selectors. `scalar_kernels.py` contains static specializations;
the generic implementations remain the arithmetic and work-accounting oracle.
[Results](../benchmarks/RESULTS.md) retain measurement scope;
[STATUS](../STATUS.md) and [ROADMAP](../ROADMAP.md) track current work.
