# Native SIQS

This backend owns setup, polynomial families and roots, sieving, exact relation
recovery, the relation graph, GF(2) solving and checked factor extraction in C.
Python supplies configuration and coarse resource/cancellation control. Searches
use pthreads and GMP arithmetic, with NEON on admitted ARM builds and a scalar
build for fallback. External factorers are never production delegates.

The collector distributes polynomial families with an atomic counter. Each
pthread retains its own roots, sieve and recovery scratch. Threads drain
before relation postprocessing, matrix solving and factor publication.
NEON is selected per kernel and recipe, including root setup, vector candidate
checks and cached matrix XOR operations. Larger sparse systems use the native
block-Lanczos implementation with verified dependency recovery. The scalar
build retains the same exact arithmetic and validation contracts.

The packaged recipes cover odd positive inputs of exactly 60, 70, 80 or 90
decimal digits. Negative inputs retain their sign through the public interface.
These are the validated regimes, not a claim of optimal parameters or performance
on every input. Explicit native selection rejects other sizes and missing/stale/unselected builds.
The lower-level `NativeSIQSConfig` remains available for exact diagnostic
fixtures; it is not the packaged recipe selector.

For the existing Python QS/MPQS/SIQS engines and process workers, see the
[QS guide](../README.md).

On the admitted macOS/PyPy Python 3.11 toolchain:

```sh
pypy3.11 -m v2.qs.native_siqs.build --gmp-prefix /opt/homebrew/opt/gmp
pypy3.11 -m v2.factor 184588327429134665274371130716524279307810464092225802093243 --method native-siqs --seconds 60
```

The build command creates all three selected image groups under
`v2/qs/native/build/selected`. It uses LLVM Clang at
`/opt/homebrew/opt/llvm/bin/clang` and the Command Line Tools macOS 15.5 SDK;
`--cc`, `--sdk` and `--output` can specify installed alternatives. No dependency
is installed automatically and no build occurs during factoring. Compiler,
source, GMP, ABI and library identities are recorded and checked.

For a separate scalar build, add `--scalar --output /path/to/scalar-build` and
invoke with `--native-siqs-build-root /path/to/scalar-build`. Non-ARM builds
select scalar C. `--native-siqs-threads` overrides the measured ten-thread
configuration explicitly; measurements on other configurations are separate.

Use `--packed-atoms` to build the larger recipe with packed atomic
relation payloads and shared storage for their GMP limbs. These builds go
under `v2/qs/native/build/selected-packed-atoms` by default. Select that
directory with `--native-siqs-build-root` or the public API's `build_root`.
The smaller recipes use their established storage. The larger variant
reduces peak RSS on the measured late handoffs, with similar wall time.

```python
from v2.execution.budget import Budget
from v2.factor import factorize_native_siqs

with Budget(seconds=60, cpu_seconds=600, rss_bytes=8 * 2**30) as budget:
    run = factorize_native_siqs(n, budget=budget)
assert run.result.reconstruct() == n
print(run.backend, run.recipe, run.build["library_sha256"])
```

The library stays quiet. The CLI reports the actual backend, recipe, build hash,
directory and thread count. A split can still contain unresolved cofactors;
`run.result` preserves them and distinguishes probable from proven primes.
The default library call grants 60 wall seconds and 8 GiB RSS. The CLI uses
its common RSS default (80% of physical memory unless overridden) and a
60-second native wall allowance unless `--seconds` is supplied. Explicit or
ambient library budgets retain their resource policy. Stops are cooperative. All native
threads join and native state is released before a stopped call returns or
raises. Final publication remains budget checked.

Native collections cannot checkpoint or resume. Exhausted/cancelled calls retain
the unresolved input in their result; they do not serialize a continuation.
Existing Python checkpoints use their original Python route.

Fresh automatic portfolio calls and `--method siqs` now prefer the packaged
native recipe for eligible 60/70/80/90-digit cofactors when its checked build,
GMP image and CFFI binding are available. Admission is lazy at the SIQS stage;
there is no runtime build or dependency installation. Missing/stale builds,
unsupported inputs, custom numerical configurations, explicit worker/pool
settings and callback/custom-clock budgets retain Python. The Python numerical
recipes remain unchanged. ECM retains its existing independent admission policy.

Use `factorize_bounded(..., qs_kernel="python")` or `--qs-kernel python` to
force Python. `--qs-workers serial` also retains Python. The direct
`--method native-siqs` and `factorize_native_siqs` interfaces still require
native execution and report optional-build failures explicitly. Automatic
receipts are available as `run.qs_execution` and with CLI `--verbose`.
Mathematical setup and execution errors after native admission propagate;
they never trigger a hidden Python retry.

CLI `--checkpoint`/`--resume` use Python throughout. For a fresh library call,
a native resource stop joins/releases the native team, retains all root
wall/CPU/RSS history and diagnostic positions, and records
`collection_discarded` in the schema-15 trial receipt. Its returned checkpoint
contains a fresh Python SIQS boundary with the same parent assignment seed,
not a native continuation. Resume retains the saved Python configuration and
workers, rebuilding collection from that boundary and paying for the new work.
No native collection or progress is claimed to survive. Callers requiring
partial-collection preservation should select `qs_kernel="python"` up front.

The frozen numerical recipes use seed 104729, an eight-million-polynomial cap,
one-million-relation capacity and 64 excess rows. The 60/70 recipes use one
32-KiB block per half interval; 80 uses two and 90 three. Factor-base transforms
and reporting/large-prime policies are defined in `recipes.py`, independently
of audit files. The short and numeric images use cached matrix elimination;
the larger image uses the native block-Lanczos path with the exact shared
matrix fallback. The selected cofactor path is independently generated word ECM with a
bounded Brent fallback; the 60-digit recipe is single-large-prime-only.

Source lineage starts at native SIQS `f6b830177a765191a3890efcce23567bab134ef5` from
mainline `0bf2c3e0abf9a11c91b6fa210c94be1cea956628`. The standalone engine,
matrix dependencies, independent generator and tests are selectively integrated.
The earlier packet/parent executor and its Python collector modifications are
not part of this route. Detailed source/experiment records stay local; concise
decisions and qualifications belong in the benchmark results.

The selected DLP gate uses a strong base-two probable-prime predicate only to
reject oversized residues early. Composite pseudoprimes can therefore be skipped.
This trades discovery coverage for speed; it never certifies a published prime
or relaxes exact relation, endpoint, proper-divisor or reconstruction checks.
The native engine does not promise exhaustive relation discovery.

The selected numerical work is:

| Digits | Image | Factor-base transform | Blocks | Threshold | LP multiplier | DLP exponent |
| ---: | --- | --- | ---: | ---: | ---: | --- |
| 60 | short | round down 3/4 of starting size to 16, minus 1 | 1 | 69 | 300 | off |
| 70 | numeric | round down 9/8 of starting size to 16, minus 1 | 1 | 73 | 300 | 1.62 |
| 80 | larger | starting size | 2 | 80 | 300 | 1.76 |
| 90 | larger | starting size | 3 | 89 | 325 | 1.74 |

The selected independent cofactor executor uses eight generated curves,
verified prime-power/continuation schedules and shared baby steps, with a
bounded ladder and exact singular/nonunit/width fallbacks. Superseded adapted
word-ECM controls, compact/full-word plans, presieve and alternate allocation
options are absent from this distribution. The old `v2.qs.native.siqs_build`
module forwards to the recipe builder; historical experimental flags error.
Resource observation uses 2 ms waits plus cooperative setup/native-operation
overshoot; this is not a hard real-time deadline. No factoring work occurs in
an external reference process.

## Algorithm source map

| Source | Algorithm |
| --- | --- |
| [setup.c](../native/siqs/setup.c) | Knuth–Schroeppel multiplier scoring, factor-base selection and Tonelli–Shanks roots. |
| [polynomial.c](../native/siqs/polynomial.c) | Choose a smooth leading coefficient. Combine roots with CRT and traverse their signs in Gray order, updating roots by modular translations. |
| [sieve.c](../native/siqs/sieve.c), [large_recovery.h](../native/siqs/large_recovery.h) | Logarithmic root marking, compressed buckets for sparse hits, and exact candidate recovery. |
| [cofactor.c](../native/siqs/cofactor.c), [word_ecm_plan.py](../native/word_ecm_plan.py) | Word-size primality certificates, Brent rho, and generated small-cofactor ECM plans with verified prime-power and wheel coverage. |
| [relations.c](../native/siqs/relations.c) | Build full relations from large-prime cycles, retaining original factor exponents and the square corrections. |
| [matrix_cached.c](../native/siqs/matrix_cached.c), [lanczos/solver.c](../native/siqs/lanczos/solver.c) | Cached dense elimination and sparse homogeneous block Lanczos over GF(2). Both produce masks over the original relation order. |
| [postprocess.c](../native/siqs/postprocess.c), [team.c](../native/siqs/team.c) | Native family collection, exact dependency verification, square reconstruction and factor extraction. |

See the [quadratic sieve overview](../README.md#techniques) for the SIQS and
double-large-prime references.
