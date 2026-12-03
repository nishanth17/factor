# Factor

Integer factorization in Python, running on **PyPy implementing Python 3.11**.
The active implementation is [v2](v2/README.md); [v1 baseline](https://github.com/nishanth17/factor/blob/23458a52e409add326c9fd63cf1f322c6e605569/v2/history/V1_BASELINE.md) preserves
the original Python 2 baseline.

Factor combines exact preprocessing, Brent rho, Pollard p−1 and Montgomery
ECM with quadratic-sieve and experimental relation engines. Results preserve
factor multiplicities and unfinished cofactors, and distinguish probable
primes from proven primes.

The optional native engines execute ECM and SIQS in C with GMP arithmetic
and pthread teams. Eligible ordinary ECM calls use the checked scalar or
threaded owner. The explicit reference ECM backend adds curve families,
polynomial continuation, exact modular transforms and ARM64 multiplication
kernels. Native SIQS runs polynomial collection, relation recovery and
matrix solving in C, with selected NEON kernels and scalar builds.

| Engine | Algorithms and execution |
| --- | --- |
| ECM | Montgomery ladders and verified PRAC chains; Suyama curves; explicit Edwards, Hessian and quotient packages; classical, paired and polynomial stage two. Process workers and native curve teams have checked cancellation and ordered results. |
| Polynomial continuation | Product/remainder trees, scaled evaluation, packed GMP products, exact number-theoretic transforms with CRT reconstruction, and explicit linear, Dickson cubic and positive quadratic extensions. |
| SIQS | CRT/Gray polynomial families, root reuse, sparse sieving and hit recovery, large-prime relation graphs, cached elimination and block Lanczos. Python process collectors and native pthread collectors use their own resource and resume contracts. |

The package guides describe automatic admission and explicit selections.
Timing and completion claims apply to the measured inputs and grants in
the [benchmark results](v2/benchmarks/RESULTS.md).

## Quick start

With PyPy 3.11 installed, run from the repository root:

```sh
make -C v2 runtime
pypy3 -m v2.factor 626100403 --bounded --seed 7 \
  --seconds 30 --cpu-seconds 30
```

Omit the number for an interactive prompt. The Python-integer backend uses
only the standard library; GMP is optional.

## Documentation

| Guide | Use it for |
| --- | --- |
| [Getting started](v2/README.md) | Setup, methods and development commands |
| [Command line](v2/docs/CLI.md) | Engine selection and resource options |
| [Python API](v2/docs/API.md) | Results, bounded calls and library imports |
| [QS/SIQS](v2/qs/README.md) | Relation engines, configuration and process workers |
| [Native SIQS](v2/qs/native_siqs/README.md) | Native builds, automatic admission and Python fallback |
| [ECM](v2/ecm/README.md) | Curve algorithms, execution and native builds |
| [Checkpoints](v2/docs/CHECKPOINTS.md) | Saving progress and cumulative resume limits |
| [Current status](v2/STATUS.md) | Default routing, evidence limits and next work |
| [Benchmarks](v2/benchmarks/README.md) | Runners, measured results and reproduction |
| [Changelog](CHANGELOG.md) | Accepted changes |
| [Contributor guidance](AGENTS.md) | Project rules and experiment design |

Start with `v2/` for current usage. Its package guides describe each engine
and shared execution layer.

## License

Active v2 project code and documentation use the [MIT License](v2/LICENSE).
External dependencies and linked papers keep their own terms. The preserved v1
baseline is outside this new grant; its original provenance is unchanged.
