"""Checked Hessian-to-cubic adapter for the existing classical continuation.

Translate a rational two-torsion root to obtain y²=x(x²+alpha*x+beta).
The differential product identity is
x(P+Q)*x(P-Q)=(x(P)*x(Q)-beta)²/(x(P)-x(Q))².
No square root of beta or unproved canonical Montgomery map is required.
"""

from dataclasses import dataclass

from ..execution import stage_jobs
from .curve_families import _units
from .curve_optimized_setup import invert_batch
from .stage_two import StageTwoSchedule, advance_prepared_job


@dataclass(frozen=True)
class CubicImage:
    point: tuple
    alpha: int
    beta: int


def image(point, row, n, budget):
    """Prove the full cubic image and the rational 2-torsion translation."""
    tn, td, a, d, _, _, _ = row
    # The catalogue publishes a perfect integer cube; extracting this small
    # known integer root is unrelated to root finding modulo the composite.
    h = next((k for k in range(1, 1025) if k**3 == a), None)
    if h is None:
        raise ValueError("uncertified Hessian scale")
    x, y, z = point
    budget.consume(128)
    itd, itden, ihx = invert_batch((td, 3 * tn * tn, h * x % n), n, budget)
    t = tn * itd % n
    mu = (2 * tn**3 + td**3) * itden * itd % n
    xx, yy = z * ihx % n, y * ihx % n
    imap, iroot = invert_batch(
        ((xx + yy + mu) % n, (2 * t + mu) % n), n, budget
    )
    m = (mu**3 - 1) % n
    u = (12 * m * imap - 9 * mu * mu) % n
    v = 3 * (u + 9 * mu * mu) * (yy - xx) % n
    aa, bb = -27 * mu * (mu**3 + 8) % n, 54 * (mu**6 - 20 * mu**3 - 8) % n
    r = (12 * m * iroot - 9 * mu * mu) % n
    if (v * v - u**3 - aa * u - bb) % n or (r**3 + aa * r + bb) % n:
        raise ArithmeticError("invalid cubic map or two-torsion root")
    alpha, beta = 3 * r % n, (3 * r * r + aa) % n
    u = (u - r) % n
    if (v * v - u * (u * u + alpha * u + beta)) % n:
        raise ArithmeticError("invalid translated cubic point")
    _units(
        (
            (beta, "cubic beta"),
            (alpha * alpha - 4 * beta, "cubic discriminant"),
            (u, "cubic starting point"),
        ),
        n,
        budget,
    )
    return CubicImage((u, 1), alpha, beta)


class CubicContext:
    """Delegate all prime/index storage; change only curve point arithmetic."""

    def __init__(self, context, alpha, beta, budget):
        self.context, self.alpha, self.beta, self.budget = (
            context,
            alpha,
            beta,
            budget,
        )
        self.stage_two_schedule = getattr(context, "stage_two_schedule", None)
        if self.stage_two_schedule is None:
            self.stage_two_schedule = StageTwoSchedule(
                context.segment_size, 1024**2
            )

    def __getattr__(self, name):
        return getattr(self.context, name)

    def point_double(self, x, z, n, unused=None):
        self.budget.consume(16)
        xx, zz, xz = x * x % n, z * z % n, x * z % n
        bzz = self.beta * zz % n
        return (xx - bzz) ** 2 % n, 4 * xz * (xx + self.alpha * xz + bzz) % n

    def point_add(self, x, z, u, w, xd, zd, n):
        self.budget.consume(16)
        difference = (x * w - u * z) % n
        product = (x * u - self.beta * z * w) % n
        return zd * product * product % n, xd * difference * difference % n

    def multiply(self, scalar, point, n):
        if not scalar:
            return 1, 0
        left, right = point, self.point_double(*point, n)
        for bit in bin(scalar)[3:]:
            added = self.point_add(*left, *right, *point, n)
            if bit == "0":
                left, right = self.point_double(*left, n), added
            else:
                left, right = added, self.point_double(*right, n)
        return left


def advance(job, context, budget, config):
    """Reuse production baby steps, index recurrence, products and replay.

    Two production branches call the Montgomery ladder directly. Intercept
    those branches locally so no cubic point reaches a Montgomery formula.
    """
    if (
        config.ecm_pair_distance is not None
        or config.ecm_pair_wheel is not None
    ):
        raise ValueError("cubic pairing adapter is not certified")
    if job["phase"] == "giant_setup":
        job.update(
            giant=list(
                context.multiply(job["center"], tuple(job["value"]), job["n"])
            ),
            previous=list(
                context.multiply(
                    job["center"] - 2 * job["distance"],
                    tuple(job["value"]),
                    job["n"],
                )
            ),
            phase="stage_two",
        )
    elif job["phase"] == "stage_two" and job["distance"] < 2:
        if len(job["terms"]) == config.gcd_batch:
            stage_jobs._batch_check(job, budget)
            return
        prime = stage_jobs.peek_prime(job["cursor"], context, budget)
        if prime is None:
            stage_jobs._batch_check(job, budget)
            if not job["terms"] and not job["done"]:
                stage_jobs._finish(job)
            return
        term = context.multiply(prime, tuple(job["value"]), job["n"])[1]
        job["terms"].append(term)
        job["product"] = job["product"] * term % job["n"]
        stage_jobs.take_prime(job["cursor"])
    else:
        advance_prepared_job(job, budget, context, config)
