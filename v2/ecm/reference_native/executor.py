"""Explicit portfolio adapter for the native reference ECM search."""

import threading
from collections.abc import Mapping
from hashlib import sha256

from ...execution.allocation import (
    EXTENDED_RANGE_CHILD_PRETEST_MODES,
    NATIVE_ROOT_PRETEST_MODES,
    HandoffRequiredError,
    PretestBudget,
)
from ...execution.budget import BudgetExhaustedError
from ...execution.worker_contract import Manifest, digest, integer
from ..workers import WorkerRun, arithmetic_options
from .owner import (
    ARM64_PRAC_PROGRAMS,
    CANONICAL_PRAC_PROGRAMS,
    CURVE_FAMILY_MAX_BITS,
    CURVE_FAMILY_MAX_CURVES,
    MAX_B2,
    MAX_CURVES,
    MAX_WORKERS,
    PAIRED_WHEELS,
    POLYNOMIAL_CODECS,
    PRAC_PROGRAMS,
    QUOTIENT_CURVE_FAMILIES,
    SQUARE_EXTENSION,
    WIDE_EXTENSIONS,
    WIDE_MAX_B1,
    WIDE_MAX_B2,
    WIDE_MAX_BITS,
    NativeECM,
    _CheckedImage,
    normalize_wide_options,
)

VERSION = "reference-native-portfolio-v2"
POLYNOMIAL_VERSION = "reference-native-portfolio-polynomial-v1"
GEOMETRY_VERSION = "reference-native-portfolio-paired-geometry-v1"
POLYNOMIAL_TEAM_VERSION = "reference-native-portfolio-polynomial-team-v1"
STAGE_ONE_VERSION = "reference-native-portfolio-stage-one-v1"
EXTENSION_VERSION = "reference-native-portfolio-polynomial-extension-v1"
SQUARE_VERSION = "reference-native-portfolio-square-13-v1"
CURVE_FAMILY_VERSION = "reference-native-portfolio-f2-source-v1"
PRETEST_PREFIX_VERSION = "reference-native-portfolio-pretest-prefix-v1"
CHILD_PRETEST_PREFIX_VERSION = "reference-native-portfolio-child-prefix-v1"
CHART_TIER_VERSION = "reference-native-portfolio-chart-tiers-v1"
BACKEND = "reference-native"


class ReferenceECMExecutor:
    """Use the portfolio's assignment stream and release ECM before handoff."""

    _after_factor = None

    def __init__(
        self,
        *,
        seed=0,
        workers=1,
        polynomial_tiers=(),
        paired_tiers=(),
        paired_stage_two_bounds=(),
        polynomial_workers=1,
        polynomial_extension="linear",
        polynomial_options=None,
        stage_one="prime-powers",
        curve_tiers=None,
        native_pretest_curve_limit=None,
        native_child_pretest_curve_limits=None,
        paired_in_polynomial_image=False,
        sized_child_short_transforms=False,
        reuse_checked_image=False,
        vector_row5=False,
        vector_row6=False,
        chart_tiers=None,
    ):
        self.seed = integer(seed, "method seed", 0, 2**256 - 1)
        self.workers = integer(workers, "workers", 1, MAX_WORKERS)
        self.native_pretest_curve_limit = (
            None
            if native_pretest_curve_limit is None
            else integer(
                native_pretest_curve_limit,
                "native pretest curve limit",
                1,
                4096,
            )
        )
        child_limits = {}
        if native_child_pretest_curve_limits is not None:
            if not isinstance(native_child_pretest_curve_limits, Mapping):
                raise TypeError(
                    "native child pretest curve limits require a mapping"
                )
            for digits, limit in native_child_pretest_curve_limits.items():
                digits = integer(digits, "native child decimal width", 1, 309)
                child_limits[digits] = integer(
                    limit, "native child pretest curve limit", 1, 4096
                )
        self.native_child_pretest_curve_limits = tuple(
            sorted(child_limits.items())
        )
        if stage_one not in ("prime-powers", *PRAC_PROGRAMS):
            raise ValueError(
                "unsupported reference portfolio stage-one program"
            )
        self.stage_one = stage_one
        if type(paired_in_polynomial_image) is not bool:
            raise ValueError("paired_in_polynomial_image requires a boolean")
        if paired_in_polynomial_image and stage_one not in ARM64_PRAC_PROGRAMS:
            raise ValueError(
                "paired use of the polynomial image requires ARM64 PRAC"
            )
        self.paired_in_polynomial_image = paired_in_polynomial_image
        if type(sized_child_short_transforms) is not bool:
            raise ValueError("sized_child_short_transforms requires a boolean")
        self.sized_child_short_transforms = sized_child_short_transforms
        if polynomial_extension not in WIDE_EXTENSIONS:
            raise ValueError("unknown polynomial ECM extension")
        self.polynomial_extension = polynomial_extension
        geometry = {}
        for b1, b2, wheel, block, codec in polynomial_tiers:
            b1 = integer(b1, "polynomial B1", 6, WIDE_MAX_B1)
            b2 = integer(b2, "polynomial B2", b1 + 1, WIDE_MAX_B2)
            wheel = integer(wheel, "polynomial wheel", 6, min(100_000, b1))
            block = integer(block, "polynomial block", 1, 8192)
            if (
                wheel & 1
                or not isinstance(codec, str)
                or codec not in POLYNOMIAL_CODECS
            ):
                raise ValueError("invalid polynomial tier geometry or codec")
            if polynomial_extension != "linear" and wheel % 210:
                raise ValueError(
                    "nonlinear continuation requires a wheel multiple of 210"
                )
            if polynomial_extension == SQUARE_EXTENSION and wheel % 13 == 0:
                raise ValueError("square-13 requires a wheel coprime to 13")
            if (b1, b2) in geometry:
                raise ValueError("duplicate polynomial tier bounds")
            geometry[b1, b2] = (wheel, block, codec)
        self.polynomial_tiers = tuple(sorted(geometry.items()))
        if type(vector_row5) is not bool:
            raise TypeError("vector_row5 requires a boolean")
        if vector_row5 and (not geometry or stage_one != "prac-arm64"):
            raise ValueError(
                "five-limb vector rows require ARM64 polynomial PRAC"
            )
        self.vector_row5 = vector_row5
        if type(vector_row6) is not bool:
            raise TypeError("vector_row6 requires a boolean")
        if vector_row6 and (not geometry or stage_one != "prac-arm64"):
            raise ValueError(
                "six-limb vector rows require ARM64 polynomial PRAC"
            )
        self.vector_row6 = vector_row6
        options = {}
        if polynomial_options is not None:
            if not isinstance(polynomial_options, Mapping):
                raise TypeError("polynomial tier options require a mapping")
            for bounds, settings in polynomial_options.items():
                if bounds not in geometry:
                    raise ValueError(
                        "polynomial options require explicit tier bounds"
                    )
                overrides = normalize_wide_options(settings)
                if polynomial_extension != "linear" and dict(overrides).get(
                    "giant_reuse"
                ):
                    raise ValueError(
                        "giant reuse requires linear continuation"
                    )
                if overrides:
                    options[bounds] = overrides
        self.polynomial_options = tuple(sorted(options.items()))
        if polynomial_extension != "linear" and not self.polynomial_tiers:
            raise ValueError(
                "nonlinear continuation requires explicit polynomial tiers"
            )
        self.polynomial_workers = integer(
            polynomial_workers, "polynomial workers", 1, MAX_WORKERS
        )
        if self.polynomial_workers != 1 and not self.polynomial_tiers:
            raise ValueError("polynomial workers require explicit tiers")
        paired = {}
        for b1, b2, wheel in paired_tiers:
            b1 = integer(b1, "paired B1", 2, MAX_B2)
            b2 = integer(b2, "paired B2", b1, MAX_B2)
            wheel = integer(wheel, "paired wheel", 1, MAX_B2)
            if wheel not in PAIRED_WHEELS:
                raise ValueError("invalid paired tier wheel")
            if (b1, b2) in paired or (b1, b2) in geometry:
                raise ValueError("duplicate continuation tier bounds")
            paired[b1, b2] = wheel
        self.paired_tiers = tuple(sorted(paired.items()))
        stage_two_bounds = {}
        for b1, nominal, actual in paired_stage_two_bounds:
            b1 = integer(b1, "paired B1", 2, MAX_B2)
            nominal = integer(nominal, "nominal paired B2", b1, MAX_B2)
            bounds = b1, nominal
            if bounds not in paired or bounds in stage_two_bounds:
                raise ValueError(
                    "stage-two bounds require distinct paired tiers"
                )
            stage_two_bounds[bounds] = integer(
                actual, "actual paired B2", b1, MAX_B2
            )
        self.paired_stage_two_bounds = tuple(sorted(stage_two_bounds.items()))
        curves = {}
        if curve_tiers is not None:
            if not isinstance(curve_tiers, Mapping):
                raise TypeError(
                    "curve tiers require a bounds-to-family mapping"
                )
            for (b1, b2), family in curve_tiers.items():
                wide = (b1, b2) in geometry
                maximum = WIDE_MAX_B2 if wide else MAX_B2
                integer(b1, "curve tier B1", 2, maximum)
                integer(b2, "curve tier B2", b1, maximum)
                if family not in QUOTIENT_CURVE_FAMILIES:
                    raise ValueError(
                        "unsupported CURVE_FAMILY curve tier family"
                    )
                curves[b1, b2] = family
        self.curve_tiers = tuple(sorted(curves.items()))
        self._chart_tiers = ()
        if chart_tiers is not None:
            if not isinstance(chart_tiers, Mapping):
                raise TypeError("chart tiers require a mapping")
            if chart_tiers and self._after_factor is not None:
                raise ValueError("chart tiers cannot use a winning-sigma hook")
            charts = {}
            for (modulus, tier), records in chart_tiers.items():
                modulus = integer(modulus, "chart modulus", 3, 2**1024 - 1)
                tier = integer(tier, "chart tier index", 0, 63)
                if not modulus & 1:
                    raise ValueError("chart tiers require an odd modulus")
                if type(records) is not bytes:
                    raise TypeError("chart tiers require immutable records")
                size = 2 + 4 * ((modulus.bit_length() + 7) // 8)
                count, remainder = divmod(len(records), size)
                if remainder or not 1 <= count <= MAX_CURVES:
                    raise ValueError("chart tier records have an invalid size")
                charts[modulus, tier] = (records, sha256(records).hexdigest())
            self._chart_tiers = tuple(sorted(charts.items()))
        if type(reuse_checked_image) is not bool:
            raise ValueError("reuse_checked_image requires a boolean")
        if reuse_checked_image and (
            geometry or curves or paired_in_polynomial_image
        ):
            raise ValueError("image reuse requires a paired Suyama schedule")
        self.reuse_checked_image = reuse_checked_image
        if stage_one in CANONICAL_PRAC_PROGRAMS and (
            geometry or curves or paired_in_polynomial_image
        ):
            raise ValueError(
                "canonical four-limb products require paired Suyama ECM"
            )
        self.identity = self._identity()
        self.lock = threading.Lock()

    @property
    def _version(self):
        if self.polynomial_extension == SQUARE_EXTENSION:
            return SQUARE_VERSION
        if self._chart_tiers:
            return CHART_TIER_VERSION
        if self.native_child_pretest_curve_limits:
            return CHILD_PRETEST_PREFIX_VERSION
        if self.native_pretest_curve_limit is not None:
            return PRETEST_PREFIX_VERSION
        if self.curve_tiers:
            return CURVE_FAMILY_VERSION
        if self.polynomial_extension != "linear":
            return EXTENSION_VERSION
        if self.stage_one != "prime-powers":
            return STAGE_ONE_VERSION
        if self.polynomial_workers != 1:
            return POLYNOMIAL_TEAM_VERSION
        if self.paired_tiers:
            return GEOMETRY_VERSION
        return POLYNOMIAL_VERSION if self.polynomial_tiers else VERSION

    def _identity(self):
        identity = [self._version, self.seed, self.workers]
        if self.polynomial_tiers:
            identity.append(self.polynomial_tiers)
        if self.polynomial_options:
            identity.append(self.polynomial_options)
        if self.paired_tiers:
            identity.append(self.paired_tiers)
        if self.paired_stage_two_bounds:
            identity.append(
                {"paired_stage_two_bounds": self.paired_stage_two_bounds}
            )
        if self.polynomial_workers != 1:
            identity.append(self.polynomial_workers)
        if self.stage_one != "prime-powers":
            identity.append(self.stage_one)
        if self.polynomial_extension != "linear":
            identity.append(self.polynomial_extension)
        if self.curve_tiers:
            identity.append(self.curve_tiers)
        if self._chart_tiers:
            identity.append(
                {
                    "chart_tiers": [
                        (key, pin) for key, (_, pin) in self._chart_tiers
                    ]
                }
            )
        if self.native_pretest_curve_limit is not None:
            identity.append(self.native_pretest_curve_limit)
        if self.native_child_pretest_curve_limits:
            identity.append(self.native_child_pretest_curve_limits)
        if self.paired_in_polynomial_image:
            # Saved tiers bind the image even when their arithmetic agrees.
            identity.append({"paired_image": "polynomial"})
        if self.sized_child_short_transforms:
            identity.append({"sized_child_short_transforms": True})
        if self.vector_row5:
            identity.append({"vector_row5": True})
        if self.vector_row6:
            identity.append({"vector_row6": True})
        return digest(identity)

    @property
    def _uses_pretest_prefix(self):
        return self.native_pretest_curve_limit is not None or bool(
            self.native_child_pretest_curve_limits
        )

    def _child_pretest_curve_limit(self, n):
        if self.native_child_pretest_curve_limits:
            limits = dict(self.native_child_pretest_curve_limits)
            return limits.get(len(str(n)))
        return None

    def run(self, n, *, config, budget, lineage="root", checkpoint=None):
        if (
            config.backend != "python-int"
            or config.ecm_kernel != "python"
            or config.ecm_pair_distance is not None
            or config.ecm_pair_wheel is not None
        ):
            raise ValueError("incompatible native reference ECM configuration")
        if not n & 1 or n.bit_length() > 1024:
            raise ValueError(
                "reference ECM requires an odd 3..1024-bit modulus"
            )
        polynomial = dict(self.polynomial_tiers)
        curves = dict(self.curve_tiers)
        charts = None
        if self._chart_tiers:
            charts = {
                tier: packet
                for (modulus, tier), packet in self._chart_tiers
                if modulus == n
            }
            size = 2 + 4 * ((n.bit_length() + 7) // 8)
            for tier, (records, _) in charts.items():
                if tier >= len(config.ecm_tiers):
                    raise ValueError(
                        "chart tier index is outside the schedule"
                    )
                b1, b2, quota = config.ecm_tiers[tier]
                if len(records) != quota * size:
                    raise ValueError(
                        "chart record count differs from tier quota"
                    )
                if (b1, b2) in curves:
                    raise ValueError(
                        "choose one curve source for a chart tier"
                    )
                workers = (
                    self.polynomial_workers
                    if (b1, b2) in polynomial
                    else self.workers
                )
                if workers < 2:
                    raise ValueError(
                        "chart tiers require at least two workers"
                    )
        for b1, b2, quota in config.ecm_tiers:
            if not quota:
                continue
            if quota > MAX_CURVES:
                raise ValueError("reference ECM tier exceeds its curve limit")
            if (b1, b2) in curves and (
                n.bit_length() > CURVE_FAMILY_MAX_BITS
                or quota > CURVE_FAMILY_MAX_CURVES
            ):
                raise ValueError(
                    "CURVE_FAMILY tier exceeds its modulus or curve limit"
                )
            if (b1, b2) in polynomial:
                if n.bit_length() > WIDE_MAX_BITS:
                    raise ValueError("polynomial ECM modulus exceeds 512 bits")
            elif b2 > MAX_B2:
                raise ValueError(
                    "reference ECM B2 requires polynomial geometry"
                )
        if self.identity != self._identity():
            raise ValueError("reference ECM executor configuration changed")
        if not self.lock.acquire(blocking=False):
            raise RuntimeError("reference ECM executor is active")
        try:
            manifest = Manifest(
                n, self.seed, lineage, arithmetic_options(config, None)
            )
            if self.reuse_checked_image:
                with _CheckedImage() as image:
                    return self._run(
                        manifest,
                        budget,
                        checkpoint,
                        polynomial,
                        image=image,
                        charts=charts,
                    )
            return self._run(
                manifest, budget, checkpoint, polynomial, charts=charts
            )
        finally:
            self.lock.release()

    def _resume(self, manifest, checkpoint):
        if checkpoint is None:
            return 0, None, {}

        payload = (
            checkpoint.get("payload") if isinstance(checkpoint, dict) else None
        )
        if (
            not isinstance(payload, dict)
            or checkpoint.get("version") != self._version
            or checkpoint.get("digest") != digest(payload)
            or payload.get("manifest") != manifest.identity
        ):
            raise ValueError("reference ECM portfolio checkpoint changed")
        tier = integer(payload.get("tier"), "tier", 0, len(manifest.tiers) - 1)
        search, build = payload.get("search"), payload.get("build")
        if self._uses_pretest_prefix:
            if "pretest_curve_limit" not in payload:
                raise ValueError("missing reference ECM pretest curve limit")
            limit = payload["pretest_curve_limit"]
            configured = (
                self.native_pretest_curve_limit,
                self._child_pretest_curve_limit(manifest.n),
            )
            if limit is not None and (
                type(limit) is not int
                or limit not in configured
                or sum(quota for _, _, quota in manifest.tiers[:tier]) >= limit
                or not manifest.tiers[tier][2]
            ):
                raise ValueError("invalid reference ECM pretest curve limit")
        if search is not None and (
            not isinstance(search, dict) or not manifest.tiers[tier][2]
        ):
            raise ValueError("invalid reference ECM portfolio progress")
        if self._version != VERSION:
            families = ("paired", "polynomial")
            if self.curve_tiers:
                families += ("curve_family-paired", "curve_family-polynomial")
            if (
                payload.get("executor") != self.identity
                or not isinstance(build, dict)
                or any(
                    name not in families or not isinstance(value, str)
                    for name, value in build.items()
                )
            ):
                raise ValueError("invalid reference ECM build history")
            return tier, search, dict(build)
        if build is not None and not isinstance(build, str):
            raise ValueError("invalid reference ECM portfolio progress")
        return tier, search, {} if build is None else {"paired": build}

    def _run(
        self,
        manifest,
        budget,
        checkpoint,
        polynomial,
        *,
        image=None,
        charts=None,
    ):
        start_tier, search, builds = self._resume(manifest, checkpoint)
        pretest_limit = None
        if self._uses_pretest_prefix:
            # The saved limit identifies the native batch on this cofactor.
            # A fresh SIQS admission probe is not required to resume it.
            if checkpoint is not None:
                pretest_limit = checkpoint["payload"]["pretest_curve_limit"]
            elif isinstance(budget, PretestBudget):
                mode = budget.policy.mode
                if mode in NATIVE_ROOT_PRETEST_MODES:
                    pretest_limit = self.native_pretest_curve_limit
                elif mode in EXTENDED_RANGE_CHILD_PRETEST_MODES:
                    pretest_limit = self._child_pretest_curve_limit(manifest.n)
        paired = dict(self.paired_tiers)
        stage_two_bounds = dict(self.paired_stage_two_bounds)
        decisions = []
        native_entries, peak_workers, discarded_actions = 0, 0, 0
        polynomial_work = discarded_polynomial_work = 0
        offset = 0
        factor, reason, saved = None, "curves_exhausted", {}
        split_stop = None
        handoff = False
        tier_options = dict(self.polynomial_options)
        curves = dict(self.curve_tiers)
        # Reuse the ordered portfolio assignments for every continuation
        # geometry. A tier owns its native buffers only until it settles.
        for tier, (b1, b2, scheduled) in enumerate(manifest.tiers):
            first, offset = offset, offset + scheduled
            # Clip the visited ordinals after the full search identity has
            # been computed. Rebuilding shorter tiers would change every sigma.
            quota = (
                scheduled
                if pretest_limit is None
                else max(0, min(scheduled, pretest_limit - first))
            )
            # A tuned continuation keeps the ordinary sigma assignments.
            # Changing the manifest's tier would change all three streams.
            native_b2 = stage_two_bounds.get((b1, b2), b2)
            decision = dict(tier=tier, b1=b1, b2=native_b2, quota=quota)
            if native_b2 != b2:
                decision["assignment_b2"] = b2
            decisions.append(decision)
            chart = charts.get(tier) if charts else None
            if chart is not None:
                decision["chart_records"] = dict(
                    count=scheduled, sha256=chart[1]
                )
            geometry = polynomial.get((b1, b2))
            family = "paired" if geometry is None else "polynomial"
            settings = dict(workers=self.workers, stage_one=self.stage_one)
            if image is not None:
                settings["_image"] = image
            if geometry is not None:
                wheel, block, codec = geometry
                settings.update(
                    workers=self.polynomial_workers,
                    polynomial=(wheel, block),
                    polynomial_codec=codec,
                    polynomial_extension=self.polynomial_extension,
                )
                decision["polynomial"] = list(geometry)
                if self.vector_row5:
                    settings["vector_row5"] = decision["vector_row5"] = True
                if self.vector_row6:
                    settings["vector_row6"] = decision["vector_row6"] = True
                if settings_override := tier_options.get((b1, b2)):
                    settings["polynomial_options"] = dict(settings_override)
                    decision["polynomial_options"] = dict(settings_override)
                if self.polynomial_extension != "linear":
                    decision["polynomial_extension"] = (
                        self.polynomial_extension
                    )
            elif (b1, b2) in paired:
                settings["paired_wheel"] = paired[b1, b2]
                decision["paired_wheel"] = settings["paired_wheel"]
            if (b1, b2) in curves:
                settings["curve_family"] = decision["curve_family"] = curves[
                    b1, b2
                ]
                family = "curve_family-" + family
            if self.paired_in_polynomial_image and family == "paired":
                settings["paired_in_polynomial_image"] = True
            if tier < start_tier:
                decision.update(completed=quota, progress="saved")
                continue
            if reason != "curves_exhausted" or not quota:
                decision.update(completed=0, progress="not-reached")
                continue

            owner = None
            before = budget.used
            try:
                budget.consume(0)
                with NativeECM(b1, native_b2, budget, **settings) as owner:
                    if owner.build != builds.setdefault(family, owner.build):
                        raise ValueError(
                            "reference ECM portfolio build changed"
                        )
                    end = first + quota
                    source = {}
                    if quota < scheduled and family.startswith(
                        "curve_family-"
                    ):
                        end = offset
                        source["family_curve_limit"] = quota
                    if chart is None:
                        result = owner.run(
                            manifest.n,
                            (
                                manifest.assignment(i)["sigma"]
                                for i in range(first, end)
                            ),
                            budget,
                            checkpoint=search,
                            **source,
                        )
                    else:
                        records = chart[0]
                        if quota < scheduled:
                            # The allocation clips work after the full chart
                            # identity is bound to the portfolio checkpoint.
                            records = records[
                                : len(records) // scheduled * quota
                            ]
                        result = owner.run_charts(
                            manifest.n, records, budget, checkpoint=search
                        )
                    if result.factor is not None and self._after_factor:
                        result, split_stop = self._after_factor(
                            owner, result, manifest, first, budget, decision
                        )
            except HandoffRequiredError as error:
                reason, handoff = str(error), True
                completed, saturated = (
                    owner._settled_prefix if owner is not None else (0, 0)
                )
                decision.update(
                    completed=completed,
                    saturated=saturated,
                    incurred_actions=budget.used - before,
                    progress=reason,
                )
            except BudgetExhaustedError as error:
                reason = str(error)
                saved = self._save(
                    manifest, tier, search, builds, pretest_limit
                )
                decision.update(completed=0, progress="stopped-before-search")
            else:
                factor, reason = result.factor, result.reason
                decision.update(
                    completed=result.completed,
                    saturated=result.saturated,
                    progress=reason,
                )
                if result.checkpoint is not None:
                    saved = self._save(
                        manifest,
                        tier,
                        result.checkpoint,
                        builds,
                        pretest_limit,
                    )
            finally:
                if owner is not None:
                    native_entries += owner.entries
                    peak_workers = max(peak_workers, owner.peak_workers)
                    discarded_actions += owner.discarded_actions
                    polynomial_work += owner.polynomial_work
                    discarded_polynomial_work += (
                        owner.discarded_polynomial_work
                    )
                    if (
                        family.startswith("curve_family-")
                        and owner.source_progress is not None
                    ):
                        decision["curve_source"] = owner.source_progress
            search = None

        execution = dict(
            requested=BACKEND,
            backend=BACKEND,
            implementation="reference-native",
            topology="scalar" if self.workers == 1 else "threads",
            workers=self.workers,
            actual_workers=peak_workers,
            discarded_actions=discarded_actions,
            native_entries=native_entries,
            build={"library_sha256": builds["paired"]}
            if "paired" in builds
            else None,
            reason="explicit_executor",
            tier_decisions=decisions,
        )
        if pretest_limit is not None:
            execution["pretest_curve_limit"] = pretest_limit
        if self.stage_one != "prime-powers":
            execution["stage_one"] = self.stage_one
        if polynomial:
            if "polynomial" in builds or "curve_family-polynomial" in builds:
                threaded = self.polynomial_workers > 1
                if (
                    "paired" in builds or "curve_family-paired" in builds
                ) and threaded != (self.workers > 1):
                    execution["topology"] = "mixed"
                else:
                    execution["topology"] = "threads" if threaded else "scalar"
            if self.polynomial_workers != 1:
                execution["polynomial_workers"] = self.polynomial_workers
                execution["discarded_polynomial_work"] = (
                    discarded_polynomial_work
                )
            execution["polynomial_work"] = polynomial_work
            execution["polynomial_build"] = (
                {"library_sha256": builds["polynomial"]}
                if "polynomial" in builds
                else None
            )
        if self.curve_tiers:
            execution["curve_family_builds"] = {
                name: build
                for name, build in builds.items()
                if name.startswith("curve_family-")
            }
        stats = {"ecm_execution": execution}
        if handoff:
            stats["pretest_handoff"] = True
        if split_stop is not None:
            stats["settled_split_stop"] = split_stop
        return WorkerRun(
            divisor=factor,
            reason=reason,
            checkpoint=saved,
            stats=stats,
            resource_stop=budget.stop,
        )

    def _save(self, manifest, tier, search, builds, pretest_limit):
        payload = dict(
            manifest=manifest.identity,
            tier=tier,
            search=search,
            build=dict(builds)
            if self._version != VERSION
            else builds.get("paired"),
        )
        if self._version != VERSION:
            payload["executor"] = self.identity
        if self._uses_pretest_prefix:
            payload["pretest_curve_limit"] = pretest_limit
        return dict(
            version=self._version, payload=payload, digest=digest(payload)
        )
