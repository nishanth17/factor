"""Drive the committed B4a scalar owner with externally reproducible seeds."""

import argparse
import json
import sys
import time

from ....execution import stage_jobs
from ....execution.budget import Budget
from ....execution.portfolio_config import (
    PortfolioConfig,
    _execution_context,
    close_execution_context,
)


def run(b1, b2, cases, *, clocks=False, stage_one_state=False):
    """Yield preparation, complete curves and cleanup separately."""
    started = time.monotonic()
    config = PortfolioConfig(
        trial_bound=2,
        rho_attempts=0,
        pm1_attempts=0,
        siqs=None,
        ecm_tiers=((b1, b2, 8),),
        ecm_kernel="c-gmp-full",
    )
    budget = Budget(
        seconds=12,
        cpu_seconds=12,
        rss_bytes=256 * 2**20,
    )
    context = None
    try:
        sieve, programs = _execution_context({}, config, budget)
        context = programs or sieve
        packet = context.native_packet
        packet.phase_clocks = clocks
        yield {"owner_setup": time.monotonic() - started}
        for n, seed in cases:
            started = time.monotonic()
            job = stage_jobs.new_job("ecm", n, seed, b1, b2)
            preparation = time.monotonic() - started
            cpu = time.process_time()
            wall = time.monotonic()
            while not job["done"]:
                stage_jobs.advance_job(job, budget, context, config)
            wall = time.monotonic() - wall
            cpu = time.process_time() - cpu
            factor = job["factor"]
            if factor and not (1 < factor < n and n % factor == 0):
                raise ArithmeticError("invalid native factor")
            state = {}
            if stage_one_state and factor is None:
                x, z = packet._field(1), packet._field(2)
                state["stage_one_x"] = x * pow(z, -1, n) % n
            yield {
                **state,
                "sigma": job["sigma"],
                "preparation": preparation,
                "wall": wall,
                "cpu": cpu,
                "phase_ns": packet.phase_times,
                "actions": packet.statistics.copy(),
                "factor": factor,
                "chain_chunks": job.get("chain_chunks", 0),
            }
    finally:
        cleanup = time.monotonic()
        if context is not None:
            close_execution_context(context)
        budget.close()
    yield {"close": time.monotonic() - cleanup}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("b1", type=int)
    parser.add_argument("b2", type=int)
    parser.add_argument("--clocks", action="store_true")
    parser.add_argument("--stage-one-state", action="store_true")
    args = parser.parse_args()
    cases = [tuple(map(int, line.split())) for line in sys.stdin]
    for record in run(
        args.b1,
        args.b2,
        cases,
        clocks=args.clocks,
        stage_one_state=args.stage_one_state,
    ):
        print(json.dumps(record))


if __name__ == "__main__":
    main()
