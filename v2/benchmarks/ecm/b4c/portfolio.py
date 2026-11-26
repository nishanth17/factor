"""Measure complete bounded portfolios with separate ECM and SIQS receipts."""

import argparse
import json
import time
from contextlib import ExitStack
from dataclasses import asdict, replace

from ....ecm.reference_native.executor import ReferenceECMExecutor
from ....ecm.workers import ECMExecutor
from ....execution.allocation import ECMAllocation
from ....execution.budget import Budget
from ....execution.worker_contract import WorkerSettings
from ....portfolio import PortfolioConfig, factorize_bounded


def run(
    n,
    arm,
    *,
    seed,
    seconds,
    cpu_seconds,
    pretest_seconds,
    pretest_scope,
    workers,
):
    """Use the committed preprocessing and the observed SIQS admission path."""
    started, cpu = time.monotonic(), time.process_time()
    with ExitStack() as stack:
        budget = stack.enter_context(
            Budget(
                seconds=seconds,
                cpu_seconds=cpu_seconds,
                rss_bytes=2 * 2**30,
            )
        )
        options = {}
        if arm != "automatic":
            selected = PortfolioConfig().for_input(n)
            config = replace(
                selected,
                ecm_tiers=() if arm == "skip" else selected.ecm_tiers,
                ecm_kernel="c-gmp-full" if arm == "b4a" else "python",
            )
            if pretest_seconds is not None:
                config = replace(
                    config,
                    allocation=ECMAllocation(
                        mode="native-siqs-pretest"
                        if pretest_scope == "native-siqs"
                        else "pretest",
                        pretest_work=2**60,
                        pretest_seconds=pretest_seconds,
                    ),
                )
            executor = None
            if arm == "b4a":
                executor = stack.enter_context(
                    ECMExecutor(seed=seed, settings=WorkerSettings(workers=1))
                )
            if arm == "b4c":
                executor = ReferenceECMExecutor(seed=seed, workers=workers)
            options.update(config=config, ecm_executor=executor)

        result = factorize_bounded(n, seed=seed, budget=budget, **options)
        if result.result.reconstruct() != n:
            raise ArithmeticError("invalid portfolio reconstruction")

    snapshot = result.checkpoint["payload"]
    return dict(
        n=n,
        wall=time.monotonic() - started,
        cpu=time.process_time() - cpu,
        work=result.work_used,
        observed_rss=budget.observed_rss,
        complete=result.result.complete,
        reason=result.reason,
        factors=[asdict(factor) for factor in result.result.factors],
        unresolved=result.result.remaining,
        stages=snapshot["state"]["stage_seconds"],
        handoffs=[
            event for event in result.events if event["stage"] == "handoff"
        ],
        ecm_pretest_events=[
            event for event in result.events if event["stage"] == "ecm_pretest"
        ],
        qs_events=[
            event for event in result.events if event["stage"] == "siqs"
        ],
        dropped_events=result.dropped_events,
        ecm=result.ecm_execution,
        qs=result.qs_execution,
        config=snapshot["config"],
        resource_stop=result.resource_stop,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("arm", choices=("automatic", "skip", "b4a", "b4c"))
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--seconds", type=float, required=True)
    parser.add_argument("--cpu-seconds", type=float, required=True)
    parser.add_argument("--pretest-seconds", type=float)
    parser.add_argument(
        "--pretest-scope", choices=("global", "native-siqs"), default="global"
    )
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.pretest_seconds is not None and args.arm not in ("b4a", "b4c"):
        parser.error("a pretest ceiling requires an explicit ECM arm")
    if args.workers != 1 and args.arm != "b4c":
        parser.error("worker count is explicit for B4c only")

    result = run(
        args.n,
        args.arm,
        seed=args.seed,
        seconds=args.seconds,
        cpu_seconds=args.cpu_seconds,
        pretest_seconds=args.pretest_seconds,
        pretest_scope=args.pretest_scope,
        workers=args.workers,
    )
    print(
        json.dumps(
            dict(arm=args.arm, pretest_seconds=args.pretest_seconds, **result)
        )
    )


if __name__ == "__main__":
    main()
