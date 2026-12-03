"""Price an explicit retained native ECM owner over complete curve batches."""

import argparse
import json
import sys
import time

from ....ecm.reference_native.owner import (
    CURVE_FAMILIES,
    PAIRED_WHEELS,
    STAGE_ONE_PROGRAMS,
    WIDE_CODECS,
    WIDE_EXTENSIONS,
    NativeECM,
)
from ....execution.budget import Budget


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("b1", type=int)
    parser.add_argument("b2", type=int)
    parser.add_argument("curves", type=int)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument(
        "--polynomial", nargs=2, type=int, metavar=("WHEEL", "BLOCK")
    )
    parser.add_argument(
        "--polynomial-codec", choices=WIDE_CODECS, default="gmp"
    )
    parser.add_argument(
        "--polynomial-extension", choices=WIDE_EXTENSIONS, default="linear"
    )
    parser.add_argument(
        "--paired-wheel", type=int, choices=PAIRED_WHEELS, default=210
    )
    parser.add_argument(
        "--curve-family", choices=CURVE_FAMILIES, default="suyama"
    )
    parser.add_argument(
        "--stage-one",
        choices=STAGE_ONE_PROGRAMS,
        default="prime-powers",
    )
    args = parser.parse_args()
    if not 1 <= args.curves <= 4096:
        parser.error("expected 1..4096 curves per batch")

    budget = Budget(seconds=12, cpu_seconds=12, rss_bytes=256 * 2**20)
    try:
        started = time.monotonic()
        with NativeECM(
            args.b1,
            args.b2,
            budget,
            workers=args.workers,
            polynomial=tuple(args.polynomial) if args.polynomial else None,
            polynomial_codec=args.polynomial_codec,
            polynomial_extension=args.polynomial_extension,
            curve_family=args.curve_family,
            stage_one=args.stage_one,
            paired_wheel=args.paired_wheel,
        ) as owner:
            print(json.dumps({"owner_setup": time.monotonic() - started}))
            for line in sys.stdin:
                n, *sigmas = map(int, line.split())
                if len(sigmas) != args.curves:
                    raise ValueError("batch input does not match curve count")
                before = budget.used
                cpu = time.process_time()
                wall = time.monotonic()
                result = owner.run(n, sigmas, budget)
                wall = time.monotonic() - wall
                cpu = time.process_time() - cpu
                if (result.factor or 1) * result.cofactor != n:
                    raise ArithmeticError("invalid candidate reconstruction")
                print(
                    json.dumps(
                        {
                            "wall": wall,
                            "cpu": cpu,
                            "actions": budget.used - before,
                            "peak_workers": owner.peak_workers,
                            "discarded_actions": owner.discarded_actions,
                            "polynomial_work": owner.polynomial_work,
                            "discarded_polynomial_work": (
                                owner.discarded_polynomial_work
                            ),
                            **vars(result),
                        }
                    )
                )
            cleanup = time.monotonic()
    finally:
        budget.close()
    print(json.dumps({"close": time.monotonic() - cleanup}))


if __name__ == "__main__":
    main()
