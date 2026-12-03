"""Exact scalar coverage metadata for the curve-package-owned stage-one
export.
"""

import hashlib
import json
from dataclasses import asdict, is_dataclass
from math import isqrt


def canonical(value):
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), allow_nan=False
    )


def digest(value):
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def prime_powers(bound, budget):
    """Compute independent bounded prime-power certificate metadata."""
    if type(bound) is not int or not 2 <= bound <= 250000:
        raise ValueError("unsupported CURVE_FAMILY coverage bound")
    budget.consume(bound + 1)
    sieve = bytearray(b"\1") * (bound + 1)
    sieve[:2] = b"\0\0"
    for prime in range(2, isqrt(bound) + 1):
        if sieve[prime]:
            count = (bound - prime * prime) // prime + 1
            sieve[prime * prime :: prime] = b"\0" * count
    result = []
    for prime in range(2, bound + 1):
        if not sieve[prime]:
            continue
        power = prime
        while power * prime <= bound:
            power *= prime
        result.append([prime, power])
    budget.consume(len(result) * (bound.bit_length() + 1))
    return result


def valuations(scalar, powers, budget):
    result = []
    for prime, _ in powers:
        budget.consume(1)
        part = 1
        while scalar % prime == 0:
            part *= prime
            scalar //= prime
        if part > 1:
            result.append([prime, part])
        if scalar == 1:
            break
    if scalar != 1:
        raise ValueError("scalar has undeclared prime coverage")
    return result


def make_plan(owner, package):
    powers = prime_powers(owner.config.b1, owner.budget)
    prefix = []
    if package == "exact-chains-v5":
        if powers != [list(pair) for pair in owner.powers]:
            raise ArithmeticError(
                "CURVE_FAMILY prime plan differs from independent sieve"
            )
        for chain in owner.prefix:
            prefix.append(
                dict(
                    scalar=chain.scalar,
                    powers=valuations(chain.scalar, powers, owner.budget),
                    graph=digest(asdict(chain)),
                )
            )
        residual = [list(pair) for pair in owner.remaining]
    else:
        residual = powers
    plan = dict(
        version="f2-maximal-power-coverage-v1",
        package=package,
        b1=owner.config.b1,
        powers=powers,
        prefix=prefix,
        residual=residual,
    )
    verify_plan(plan, owner.budget, expected=powers)
    return plan


def verify_plan(plan, budget, *, expected=None):
    if (
        type(plan) is not dict
        or set(plan)
        != {"version", "package", "b1", "powers", "prefix", "residual"}
        or plan["version"] != "f2-maximal-power-coverage-v1"
    ):
        raise ValueError("invalid CURVE_FAMILY coverage certificate")
    if plan["package"] not in ("exact-chains-v5", "optimized-v4"):
        raise ValueError("unknown CURVE_FAMILY coverage package")
    expected = expected or prime_powers(plan["b1"], budget)
    if plan["powers"] != expected:
        raise ValueError("maximal prime-power coverage changed")
    totals = dict.fromkeys((prime for prime, _ in expected), 1)
    for entry in plan["prefix"]:
        if type(entry) is not dict or set(entry) != {
            "scalar",
            "powers",
            "graph",
        }:
            raise ValueError("invalid prefix coverage")
        if (
            type(entry["scalar"]) is not int
            or not 1 <= entry["scalar"] < 2**512
        ):
            raise ValueError("invalid prefix scalar")
        if valuations(entry["scalar"], expected, budget) != entry["powers"]:
            raise ValueError("prefix valuations changed")
        if not isinstance(entry["graph"], str) or len(entry["graph"]) != 64:
            raise ValueError("invalid graph identity")
        for prime, power in entry["powers"]:
            totals[prime] *= power
    for pair in plan["residual"]:
        if type(pair) is not list or len(pair) != 2:
            raise ValueError("invalid residual coverage")
        prime, power = pair
        if prime not in totals or type(power) is not int or power <= 1:
            raise ValueError("invalid residual power")
        residual = power
        while residual > 1 and residual % prime == 0:
            residual //= prime
        if residual != 1:
            raise ValueError("residual has another prime divisor")
        totals[prime] *= power
    if list(totals.items()) != [tuple(pair) for pair in expected]:
        raise ValueError(
            "prefix/residual coverage is not the exact stage-one lcm"
        )
    if plan["package"] == "optimized-v4" and (
        plan["prefix"] or plan["residual"] != expected
    ):
        raise ValueError("v4 coverage must preserve original prime order")


def program_identity(program, budget):
    """Hash the actual checked program, including long streaming scalars."""

    def encode(value):
        if is_dataclass(value):
            return encode(asdict(value))
        if isinstance(value, dict):
            return {key: encode(item) for key, item in value.items()}
        if isinstance(value, (tuple, list)):
            return [encode(item) for item in value]
        if isinstance(value, bytes):
            return dict(bytes_hex=value.hex())
        if type(value) is int and value.bit_length() > 512:
            return dict(integer_hex=hex(value))
        return value

    raw = canonical(encode(program))
    budget.consume(len(raw) + 64)
    return hashlib.sha256(raw.encode()).hexdigest()
