"""Generate independent semiprime cohorts for ECM effectiveness screens."""

import argparse
import json
import random
from pathlib import Path

from ....common.utils import Primality, classify_prime

SEED = 2026112507
ROUNDS = 32


def prime(digits, generator):
    """Use bounded reproducible sampling and retain the reported certainty."""
    lower, upper = 10 ** (digits - 1), 10**digits
    for _ in range(4096):
        candidate = generator.randrange(lower + 1, upper, 2)
        certainty = classify_prime(
            candidate, tolerance=ROUNDS, rng=random.Random(candidate)
        )
        if certainty != Primality.COMPOSITE:
            return candidate, certainty.value
    raise RuntimeError("bounded prime sampling exhausted")


def generate(*, seed=SEED):
    """Cross modulus length and the latent smaller-factor length."""
    generator = random.Random(seed)
    cases = []
    for digits in (60, 80, 100):
        for smaller in (20, 25, 30):
            for ordinal in range(3):
                for _ in range(128):
                    p, p_certainty = prime(smaller, generator)
                    q, q_certainty = prime(digits - smaller, generator)
                    n = p * q
                    if p != q and len(str(n)) == digits:
                        break
                else:
                    raise RuntimeError("bounded stratum sampling exhausted")
                cases.append(
                    dict(
                        id=f"{digits}-{smaller}-{ordinal}",
                        digits=digits,
                        smaller_factor_digits=smaller,
                        n=n,
                        factors=[p, q],
                        certainty=[p_certainty, q_certainty],
                        curve_seed=generator.getrandbits(63),
                    )
                )
    return dict(
        schema="b4c-independent-strata-v1",
        seed=seed,
        primality_rounds=ROUNDS,
        fixtures=cases,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    with args.output.open("x") as stream:
        json.dump(generate(seed=args.seed), stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
