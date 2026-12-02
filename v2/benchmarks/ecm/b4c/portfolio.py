"""Measure complete bounded portfolios with separate ECM and SIQS receipts."""

import argparse
import json
import time
from contextlib import ExitStack
from dataclasses import asdict, replace

from ....ecm.reference_native.executor import ReferenceECMExecutor
from ....ecm.reference_native.owner import WIDE_EXTENSIONS
from ....ecm.workers import ECMExecutor
from ....execution.allocation import (
    CHILD_61_PRETEST,
    SHORT_CHILD_PRETEST,
    ECMAllocation,
)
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
    ecm_tiers=None,
    polynomial_tiers=(),
    paired_tiers=(),
    polynomial_workers=1,
    polynomial_extension="linear",
    stage_one="prime-powers",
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
            if ecm_tiers is not None:
                selected = replace(selected, ecm_tiers=ecm_tiers)
            config = replace(
                selected,
                ecm_tiers=() if arm == "skip" else selected.ecm_tiers,
                ecm_kernel="c-gmp-full" if arm == "b4a" else "python",
            )
            if pretest_seconds is not None:
                mode = {
                    "global": "pretest",
                    "native-siqs": "native-siqs-pretest",
                    "native-short-child": SHORT_CHILD_PRETEST,
                    "native-61-child": CHILD_61_PRETEST,
                }[pretest_scope]
                config = replace(
                    config,
                    allocation=ECMAllocation(
                        mode=mode,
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
                executor = ReferenceECMExecutor(
                    seed=seed,
                    workers=workers,
                    polynomial_tiers=polynomial_tiers,
                    paired_tiers=paired_tiers,
                    polynomial_workers=polynomial_workers,
                    polynomial_extension=polynomial_extension,
                    stage_one=stage_one,
                )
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
        "--pretest-scope",
        choices=(
            "global",
            "native-siqs",
            "native-short-child",
            "native-61-child",
        ),
        default="global",
    )
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--polynomial-workers", type=int, default=1)
    parser.add_argument(
        "--polynomial-extension",
        choices=WIDE_EXTENSIONS,
        default="linear",
    )
    parser.add_argument(
        "--stage-one", choices=("prime-powers", "prac"), default="prime-powers"
    )
    parser.add_argument(
        "--tier",
        nargs=3,
        type=int,
        action="append",
        metavar=("B1", "B2", "CURVES"),
    )
    parser.add_argument(
        "--polynomial-tier",
        nargs=5,
        action="append",
        metavar=("B1", "B2", "WHEEL", "BLOCK", "CODEC"),
    )
    parser.add_argument(
        "--paired-tier",
        nargs=3,
        type=int,
        action="append",
        metavar=("B1", "B2", "WHEEL"),
    )
    args = parser.parse_args()
    if args.pretest_seconds is not None and args.arm not in ("b4a", "b4c"):
        parser.error("a pretest ceiling requires an explicit ECM arm")
    if args.workers != 1 and args.arm != "b4c":
        parser.error("worker count is explicit for B4c only")
    if args.stage_one != "prime-powers" and args.arm != "b4c":
        parser.error("PRAC requires B4c")
    if args.tier and args.arm not in ("b4a", "b4c"):
        parser.error("explicit numerical tiers require B4a or B4c")
    if args.polynomial_tier and args.arm != "b4c":
        parser.error("polynomial continuation requires B4c")
    if args.polynomial_workers != 1 and (
        args.arm != "b4c" or not args.polynomial_tier
    ):
        parser.error("polynomial workers require explicit B4c tiers")
    if args.polynomial_extension != "linear" and (
        args.arm != "b4c" or not args.polynomial_tier
    ):
        parser.error("polynomial extensions require explicit B4c tiers")
    if args.paired_tier and args.arm != "b4c":
        parser.error("paired geometry requires B4c")
    try:
        polynomial = tuple(
            (*map(int, recipe[:4]), recipe[4])
            for recipe in args.polynomial_tier or ()
        )
    except ValueError:
        parser.error("polynomial B1, B2, wheel and block must be integers")

    result = run(
        args.n,
        args.arm,
        seed=args.seed,
        seconds=args.seconds,
        cpu_seconds=args.cpu_seconds,
        pretest_seconds=args.pretest_seconds,
        pretest_scope=args.pretest_scope,
        workers=args.workers,
        ecm_tiers=args.tier,
        polynomial_tiers=polynomial,
        paired_tiers=args.paired_tier or (),
        polynomial_workers=args.polynomial_workers,
        polynomial_extension=args.polynomial_extension,
        stage_one=args.stage_one,
    )
    print(
        json.dumps(
            dict(arm=args.arm, pretest_seconds=args.pretest_seconds, **result)
        )
    )


if __name__ == "__main__":
    main()
