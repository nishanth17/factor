"""Measure the packaged explicit native SIQS call; no backend substitution."""

import argparse
import json
import resource
import time
from dataclasses import asdict
from pathlib import Path

from ...execution.budget import Budget
from ...factor import factorize_native_siqs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("--threads", type=int, default=10)
    parser.add_argument("--seconds", type=float, default=60)
    parser.add_argument("--cpu-seconds", type=float, default=600)
    parser.add_argument("--rss", type=int, default=8 * 2**30)
    parser.add_argument("--build-root", type=Path)
    parser.add_argument("--seed", type=int, default=104729)
    args = parser.parse_args()
    wall, cpu = time.monotonic(), time.process_time()
    budget = Budget(
        seconds=args.seconds, cpu_seconds=args.cpu_seconds, rss_bytes=args.rss
    )
    try:
        run = factorize_native_siqs(
            args.n,
            build_root=args.build_root,
            threads=args.threads,
            seed=args.seed,
            budget=budget,
        )
        record = asdict(run)
        assert run.result.reconstruct() == args.n
        assert not run.stats["verification_failures"]
        assert run.backend in ("native-siqs-neon", "native-siqs-scalar")
        code = 0 if run.result.complete else 1
    except Exception as error:
        record = dict(
            status="error",
            error=type(error).__name__ + ": " + str(error),
            requested_backend="native-siqs",
        )
        code = 1
    finally:
        budget.close()
    record.update(
        n=str(args.n),
        call_wall=time.monotonic() - wall,
        call_cpu=time.process_time() - cpu,
        process_peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        observed_rss=budget.observed_rss,
        timing_scope=(
            "Call including budget/setup/search/result validation/close; "
            "interpreter startup and module imports excluded."
        ),
    )
    print(json.dumps(record, sort_keys=True), flush=True)
    return code


if __name__ == "__main__":
    raise SystemExit(main())
