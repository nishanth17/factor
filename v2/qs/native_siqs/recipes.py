"""Frozen explicit native SIQS recipes; automatic defaults are unchanged."""

from dataclasses import dataclass
from pathlib import Path

from .parameters import NativeSIQSConfig

RECIPE_VERSION = 1
SOURCE_FRONTIER = "f6b830177a765191a3890efcce23567bab134ef5"
BUILD_ROOT = Path(__file__).resolve().parents[1] / "native/build/selected"
PACKED_ATOM_BUILD_ROOT = BUILD_ROOT.with_name("selected-packed-atoms")

# These are the validated complete configurations, including the larger
# solver and cofactor choices. They do not depend on local audit records.
_PROFILES = {
    "short": {
        "cached_matrix": True,
        "matrix_fuse2": False,
        "matrix_lanczos": False,
        "lanczos_table4": False,
        "lanczos_table8": False,
        "report_resieve": True,
        "report_inverse": False,
        "batched_resieve": False,
        "compact_query": False,
        "medium_gray_vector": True,
        "quad_report_queries": False,
        "large_recovery_queue": False,
        "short_cycle_factors": True,
        "dlp_base2_reject": True,
        "small_split_sink": True,
        "medium_split_sink": True,
        "wide_sparse_scan": True,
        "small_credit": 0,
        "word_roots": True,
        "wide_word_roots": False,
        "wide_direct": True,
        "branchfree_hits": True,
        "group_hit_filter": False,
        "carried_medium_roots": False,
        "exact_score_exit": False,
        "packed_hit_count": False,
        "hoisted_audit_flag": False,
        "euclid_inverse": False,
        "sparse_hit_compare": False,
        "bounded_wide_hits": False,
        "full_first_hits": False,
        "unroll_root_quarters": False,
        "generated_word_ecm": True,
        "generated_shared_babies": True,
        "generated_word_curves": 8,
    },
    "numeric": {
        "cached_matrix": True,
        "matrix_fuse2": True,
        "matrix_lanczos": False,
        "lanczos_table4": False,
        "lanczos_table8": False,
        "report_resieve": True,
        "report_inverse": True,
        "batched_resieve": True,
        "compact_query": True,
        "medium_gray_vector": True,
        "quad_report_queries": True,
        "large_recovery_queue": True,
        "short_cycle_factors": False,
        "dlp_base2_reject": True,
        "small_split_sink": True,
        "medium_split_sink": True,
        "wide_sparse_scan": True,
        "small_credit": 0,
        "word_roots": True,
        "wide_word_roots": False,
        "wide_direct": True,
        "branchfree_hits": True,
        "group_hit_filter": False,
        "carried_medium_roots": False,
        "exact_score_exit": False,
        "packed_hit_count": False,
        "hoisted_audit_flag": True,
        "euclid_inverse": False,
        "sparse_hit_compare": False,
        "bounded_wide_hits": False,
        "full_first_hits": False,
        "unroll_root_quarters": False,
        "generated_word_ecm": True,
        "generated_shared_babies": True,
        "generated_word_curves": 8,
    },
    "larger": {
        "cached_matrix": True,
        "matrix_fuse2": False,
        "matrix_lanczos": True,
        "lanczos_table4": False,
        "lanczos_table8": True,
        "report_resieve": True,
        "report_inverse": False,
        "batched_resieve": False,
        "compact_query": False,
        "medium_gray_vector": False,
        "quad_report_queries": False,
        "large_recovery_queue": False,
        "short_cycle_factors": False,
        "dlp_base2_reject": True,
        "small_split_sink": True,
        "medium_split_sink": True,
        "wide_sparse_scan": True,
        "small_credit": 21,
        "word_roots": True,
        "wide_word_roots": True,
        "wide_direct": True,
        "branchfree_hits": True,
        "group_hit_filter": True,
        "carried_medium_roots": True,
        "exact_score_exit": True,
        "packed_hit_count": True,
        "hoisted_audit_flag": True,
        "euclid_inverse": True,
        "sparse_hit_compare": True,
        "bounded_wide_hits": True,
        "full_first_hits": True,
        "unroll_root_quarters": True,
        "generated_word_ecm": True,
        "generated_shared_babies": True,
        "generated_word_curves": 8,
    },
}


@dataclass(frozen=True)
class SelectedRecipe:
    """An admitted input regime and its exact numerical work settings."""

    digits: int
    group: str
    config: NativeSIQSConfig


def select_recipe(n, *, threads=10, seed=104729):
    """Select by input only; never inspect factors or previous outcomes."""
    if type(n) is not int or n < 3 or not n & 1:
        raise ValueError(
            "packaged native SIQS requires an odd positive integer"
        )
    digits = len(str(n))
    if digits not in (60, 70, 80, 90):
        raise ValueError(
            "packaged native SIQS supports 60, 70, 80 or 90 decimal digits"
        )
    # The measured recipe chooses factor-base and sieve geometry by
    # decimal width. A separate image binds the selected kernels.
    initial = NativeSIQSConfig.for_input(n)
    size = initial.factor_base_size
    if digits == 60:
        size = (size * 3 // 4) // 16 * 16 - 1
    elif digits == 70:
        size = (size * 9 // 8) // 16 * 16 - 1
    group = (
        "short" if digits == 60 else "numeric" if digits == 70 else "larger"
    )
    config = NativeSIQSConfig.for_input(
        n,
        factor_base_size=size,
        blocks={60: 1, 70: 1, 80: 2, 90: 3}[digits],
        threshold={60: 69, 70: 73, 80: 80, 90: 89}[digits],
        large_prime_multiplier=325 if digits == 90 else 300,
        dlp_exponent100={60: 0, 70: 162, 80: 176, 90: 174}[digits],
        dlp_denominator=1,
        threads=threads,
        seed=seed,
        max_polynomials=8_000_000,
        max_relations=1_000_000,
        row_excess=64,
    )
    return SelectedRecipe(digits, group, config)


def build_options(group, *, scalar=False, packed_atoms=False):
    """Copy immutable recipe options, retaining the exact scalar fallback."""
    if group not in _PROFILES:
        raise ValueError(
            "native SIQS build recipe must be short, numeric or larger"
        )
    values = dict(_PROFILES[group])
    if packed_atoms and group == "larger":
        values["packed_atoms"] = True
    if scalar:
        for name in (
            "medium_gray_vector",
            "quad_report_queries",
            "wide_sparse_scan",
        ):
            values[name] = False
    return values


def build_descriptor(group, *, scalar=False, packed_atoms=False):
    return dict(
        version=RECIPE_VERSION,
        group=group,
        scalar=scalar,
        frontier=SOURCE_FRONTIER,
        options=build_options(group, scalar=scalar, packed_atoms=packed_atoms),
    )


def validate_manifest(data, group):
    """Reject unselected bare builds before starting the native engine."""
    neon = data.get("neon")
    if type(neon) is not bool:
        raise ValueError(
            "native SIQS build does not identify its instruction backend"
        )
    packed_atoms = data.get("packed_atoms", False)
    if type(packed_atoms) is not bool or (packed_atoms and group != "larger"):
        raise ValueError("invalid native SIQS packed atom build")
    expected = build_descriptor(
        group, scalar=not neon, packed_atoms=packed_atoms
    )
    if data.get("selected_recipe") != expected or any(
        data.get(key) != value for key, value in expected["options"].items()
    ):
        raise ValueError(
            "native SIQS build is not the packaged selected recipe; "
            "rebuild with v2.qs.native_siqs.build"
        )
    if data.get("abi_binding") is None:
        raise ValueError(
            "packaged native SIQS build requires its registered ABI binding"
        )
