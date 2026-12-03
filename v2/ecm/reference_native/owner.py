"""Native ECM owner with curve-boundary resume and root accounting."""

import json
import threading
from collections.abc import Mapping
from dataclasses import dataclass
from functools import cache, lru_cache
from hashlib import sha256
from itertools import islice
from pathlib import Path

from ...common.arithmetic import BackendUnavailableError
from ...common.utils import require_integer, valid_divisor
from ...execution.allocation import PretestBudget
from ...execution.budget import BudgetExhaustedError
from ...execution.resources import RESOURCE_VERSION
from ...execution.worker_contract import digest, integer
from .abi import (
    BINDING_FILE,
    CDEF,
    CDEF_SHA256,
    EDWARDS_CDEF,
    EDWARDS_CDEF_SHA256,
    MAX_BINDING_BYTES,
)
from .build import build_directory, library_name, sha, source_hashes

MAX_B2 = 10_000_000
PAIRED_WHEELS = (210, 630, 2310)
WIDE_MAX_B1 = 2_000_000
WIDE_MAX_B2 = 1_000_000_000
WIDE_MAX_BITS = 512
SHORT_32K_CODEC = "rns-late-short-32k"
CURSOR_32K_CODEC = "rns-late-short-32k-cursor"
DIRECT_SHORT_33_CODEC = "rns-late-short-32k-cursor-direct-33"
WIDE_CODECS = {
    "gmp": 0,
    "c": 1,
    "neon": 2,
    "direct": 3,
    "rns": 4,
    "roots-c": 5,
    "roots-neon": 6,
    "codec-roots-neon": 7,
    "rns-radix4": 8,
    "rns-montgomery-crt": 9,
    "rns-short-montgomery-crt": 10,
    "rns-late-short-montgomery-crt": 11,
    "rns-short-root-projection": 12,
}
POLYNOMIAL_CODECS = (
    *WIDE_CODECS,
    SHORT_32K_CODEC,
    CURSOR_32K_CODEC,
    DIRECT_SHORT_33_CODEC,
)
WIDE_OPTION_MAXIMUM = {
    "evaluation": 1,
    "products": 2,
    "packing": 3,
    "tree_layout": 2,
    "monic_products": 1,
    "decode_window": 1,
    "giant_reuse": 1,
    "selective_normalization": 1,
    "tight_inverse": 1,
    "target_inverse": 1,
    "crop_windows": 1,
    "prune_clipped": 1,
    "monic_windows": 1,
    "small_kernels": 1,
    "evaluation_block_size": 8192,
    "middle_cutoff": 256,
    "packed_cache_bytes": 64 * 1024 * 1024,
}
SQUARE_EXTENSION = "square-13"
WIDE_EXTENSIONS = ("linear", "dickson-3", SQUARE_EXTENSION)
QUOTIENT_CURVE_FAMILIES = ("suyama11-quotient", "gkl4-quotient", "cd")
CURVE_FAMILY_MAX_BITS = 384
CURVE_FAMILY_MAX_CURVES = 1024
CURVE_FAMILIES = (
    "suyama",
    "batch-square",
    "batch-2",
    *QUOTIENT_CURVE_FAMILIES,
)
PADDED_PRAC_PROGRAM = "prac-arm64-padded"
PADDED_ZERO_WORD_PROGRAM = "prac-arm64-padded-zero-word"
CANONICAL_PRAC_PROGRAM = "prac-arm64-canonical"
VECTOR4_PRAC_PROGRAM = "prac-arm64-canonical-vector4"
PACKED4_PRAC_PROGRAM = "prac-arm64-canonical-vector4-packed"
SHORT4_PRAC_PROGRAM = "prac-arm64-canonical-vector4-packed-short"
WHEEL210_PRAC_PROGRAM = "prac-arm64-canonical-vector4-packed-wheel210"
REPACKED630_PRAC_PROGRAM = "prac-arm64-canonical-vector4-packed-repacked630"
STRICT600_PRAC_PROGRAM = REPACKED630_PRAC_PROGRAM + "-strict600"
PACKED4_PRAC_PROGRAMS = (
    PACKED4_PRAC_PROGRAM,
    SHORT4_PRAC_PROGRAM,
    WHEEL210_PRAC_PROGRAM,
    REPACKED630_PRAC_PROGRAM,
    STRICT600_PRAC_PROGRAM,
)
CANONICAL_PRAC_PROGRAMS = (
    CANONICAL_PRAC_PROGRAM,
    VECTOR4_PRAC_PROGRAM,
    *PACKED4_PRAC_PROGRAMS,
)
PADDED_PRAC_PROGRAMS = (PADDED_PRAC_PROGRAM, PADDED_ZERO_WORD_PROGRAM)
ARM64_PRAC_PROGRAMS = (
    "prac-arm64",
    *PADDED_PRAC_PROGRAMS,
    *CANONICAL_PRAC_PROGRAMS,
)
PRAC_PROGRAMS = ("prac", *ARM64_PRAC_PROGRAMS)
STAGE_ONE_PROGRAMS = ("prime-powers", "batch-ladder", *PRAC_PROGRAMS)
MAX_CURVES = 4096
MAX_WORKERS = 16
# A durable checkpoint advances only across completed curves. The native
# owner can reconstruct plans and resume the unprocessed sigma suffix.
CHECKPOINT_VERSION = "reference-ecm-scalar-v1"
CURVE_FAMILY_CHECKPOINT_VERSION = "reference-ecm-f2-source-v1"
SQUARE_CHECKPOINT_VERSION = "reference-ecm-square-13-v1"


@dataclass(frozen=True)
class SearchResult:
    """One exact split or the original unresolved cofactor."""

    factor: int | None
    cofactor: int
    completed: int
    saturated: int
    factor_stage: int | None
    reason: str
    checkpoint: dict | None = None


@cache
def _ffi(edwards_source=False):
    """Retain the parsed ABI declarations independently of library handles."""
    from cffi import FFI

    ffi = FFI()
    ffi.cdef(EDWARDS_CDEF if edwards_source else CDEF)
    return ffi


@lru_cache(maxsize=1)
def _prepared_ffi(payload):
    # Identical declarations can be reused across image variants. Each
    # owner still acquires and closes its own native library handle.
    namespace = {}
    exec(compile(payload, BINDING_FILE, "exec"), namespace)
    return namespace["ffi"]


def _checked_binding(directory, metadata, declarations_sha256=CDEF_SHA256):
    if (
        not isinstance(metadata, dict)
        or metadata.get("file") != BINDING_FILE
        or metadata.get("declarations_sha256") != declarations_sha256
    ):
        raise ValueError("native ECM binding metadata changed")
    with (directory / BINDING_FILE).open("rb") as binding:
        payload = binding.read(MAX_BINDING_BYTES + 1)
    if (
        not payload
        or len(payload) > MAX_BINDING_BYTES
        or sha256(payload).hexdigest() != metadata.get("sha256")
    ):
        raise ValueError("native ECM binding content changed")
    return payload


def _build(
    *,
    polynomial=False,
    arm64_prac=False,
    curve_families=False,
    padded_point_radix=False,
    padded_zero_word=False,
    canonical_four_limb=False,
    vector_row4=False,
    vector_row5=False,
    vector_row6=False,
    packed_paired4=False,
    short_point_radix=False,
    fused_wheel210=False,
    repacked_wheel630=False,
    strict_repacked600=False,
    short_32k_products=False,
    cubic_cursor_32k=False,
    direct_short_33=False,
    edwards_source=False,
):
    """Fail explicitly before work if the checked build cannot be used."""
    options = dict(
        polynomial=polynomial,
        arm64_prac=arm64_prac,
        curve_families=curve_families,
        padded_zero_word=padded_zero_word,
        canonical_four_limb=canonical_four_limb,
        short_32k_products=short_32k_products,
        cubic_cursor_32k=cubic_cursor_32k,
        direct_short_33=direct_short_33,
    )
    if vector_row4:
        options["vector_row4"] = True
    if vector_row5:
        options["vector_row5"] = True
    if vector_row6:
        options["vector_row6"] = True
    if packed_paired4:
        options["packed_paired4"] = True
    if short_point_radix:
        options["short_point_radix"] = True
    if fused_wheel210:
        options["fused_wheel210"] = True
    if repacked_wheel630:
        options["repacked_wheel630"] = True
    if strict_repacked600:
        options["strict_repacked600"] = True
    directory = build_directory(
        **options, padded_point_radix=padded_point_radix
    )
    if edwards_source:
        directory /= "edwards-source"
        options["edwards_source"] = True
    library_path = directory / library_name(
        polynomial=polynomial, curve_families=curve_families
    )
    try:
        raw_manifest = (directory / "manifest.json").read_text()
        manifest = json.loads(raw_manifest)
        gmp = Path(manifest["gmp"])
        checked = (
            manifest["abi"] == 1
            and manifest.get("polynomial", False) is polynomial
            and manifest.get("arm64_prac", False) is arm64_prac
            and manifest.get("curve_families", False) is curve_families
            and manifest.get("padded_point_radix", False) is padded_point_radix
            and manifest.get("padded_zero_word", False) is padded_zero_word
            and manifest.get("canonical_four_limb", False)
            is canonical_four_limb
            and manifest.get("vector_row4", False) is vector_row4
            and manifest.get("vector_row5", False) is vector_row5
            and manifest.get("vector_row6", False) is vector_row6
            and manifest.get("packed_paired4", False) is packed_paired4
            and manifest.get("short_point_radix", False) is short_point_radix
            and manifest.get("fused_wheel210", False) is fused_wheel210
            and manifest.get("repacked_wheel630", False) is repacked_wheel630
            and manifest.get("strict_repacked600", False) is strict_repacked600
            and manifest.get("short_32k_products", False) is short_32k_products
            and manifest.get("cubic_cursor_32k", False) is cubic_cursor_32k
            and manifest.get("direct_short_33", False) is direct_short_33
            and manifest.get("edwards_source", False) is edwards_source
            and manifest["sources"] == source_hashes(**options)
            and sha(gmp) == manifest["gmp_sha256"]
            and sha(library_path) == manifest["library_sha256"]
        )
    except (OSError, ValueError, KeyError, TypeError) as error:
        raise BackendUnavailableError(
            "build native reference ECM explicitly before selecting it"
        ) from error
    if not checked:
        raise BackendUnavailableError("reference ECM build identity changed")

    if "abi_binding" in manifest:
        try:
            payload = _checked_binding(
                directory,
                manifest["abi_binding"],
                EDWARDS_CDEF_SHA256 if edwards_source else CDEF_SHA256,
            )
            ffi = _prepared_ffi(payload)
        except (
            ImportError,
            KeyError,
            OSError,
            SyntaxError,
            ValueError,
        ) as error:
            raise BackendUnavailableError(
                "reference ECM prepared binding unavailable or changed"
            ) from error
    else:
        ffi = None

    try:
        if ffi is None:
            ffi = _ffi(True) if edwards_source else _ffi()
        library = ffi.dlopen(str(library_path))
    except (ImportError, OSError) as error:
        raise BackendUnavailableError(
            "cannot load native reference ECM"
        ) from error
    if (
        library.ref_abi() != 1
        or library.ref_wide_supported() != polynomial
        or (
            edwards_source
            and getattr(library, "ref_edwards_source_abi", lambda: 0)() != 1
        )
        or (
            curve_families
            and getattr(library, "ref_curve_family_source_abi", lambda: 0)()
            != 1
        )
    ):
        ffi.dlclose(library)
        raise BackendUnavailableError("reference ECM ABI changed")
    return ffi, library, manifest["library_sha256"]


def normalize_wide_options(options):
    """Freeze explicit overrides in checkpoint-compatible order."""
    if options is None:
        return ()
    if not isinstance(options, Mapping):
        raise TypeError("polynomial options require a mapping")
    result = {}
    for name, value in options.items():
        if name not in WIDE_OPTION_MAXIMUM:
            raise ValueError(f"unknown polynomial option {name!r}")
        minimum = 8 if name == "middle_cutoff" else 0
        if (
            type(value) not in (int, bool)
            or not minimum <= value <= WIDE_OPTION_MAXIMUM[name]
        ):
            raise ValueError(f"invalid polynomial option {name!r}")
        result[name] = int(value)
    if not result.get("products", 0) and result.get("middle_cutoff", 32) != 32:
        raise ValueError(
            "a middle cutoff override requires windowed or clipped products"
        )
    return tuple(sorted(result.items()))


def _restore(checkpoint, identity, budget, version):
    payload = (
        checkpoint.get("payload") if isinstance(checkpoint, dict) else None
    )
    if (
        not isinstance(payload, dict)
        or set(payload) != {"identity", "completed", "saturated", "charges"}
        or checkpoint.get("version") != version
        or checkpoint.get("digest") != digest(payload)
        or payload.get("identity") != identity
    ):
        raise ValueError("reference ECM checkpoint identity changed")

    completed, saturated = payload["completed"], payload["saturated"]
    require_integer(completed, "completed curves", 0)
    require_integer(saturated, "saturated curves", 0)
    if not saturated <= completed < identity["curves"]:
        raise ValueError("invalid reference ECM checkpoint progress")
    charges = payload["charges"]
    if (
        not isinstance(charges, dict)
        or set(charges) != {"resource_version", "work", "wall", "cpu"}
        or charges["resource_version"] != RESOURCE_VERSION
    ):
        raise ValueError("reference ECM checkpoint resources changed")
    budget.restore_charges(
        work=charges["work"], wall=charges["wall"], cpu=charges["cpu"]
    )
    return completed, saturated


def curve_family_permutation(n, stream, family):
    """Derive the same curve-package parameter permutation used in the matched
    probe.
    """
    from ..curve_optimized_setup import GKL, SUYAMA
    from ..curve_quotients import CD_STREAM

    curve = (SUYAMA, GKL, CD_STREAM)[family]
    seed = int(digest(["whole-native-families-r1", n, stream]), 16)
    key = int(digest([curve.sampling, seed]), 16)
    return key & 0xFFFFFFFF, ((key >> 32) & 0xFFFFFFFF) | 1


class _CheckedImage:
    """Hold one verified image for sequential owners within a search."""

    def __init__(self):
        self._lock = threading.Lock()
        self._selection = None
        self._options = None
        self._borrowed = False
        self._closed = False

    def borrow(self, **options):
        with self._lock:
            if self._closed or self._borrowed:
                raise RuntimeError("reference ECM image is closed or borrowed")
            if self._selection is None:
                self._selection = _build(**options)
                self._options = options
            elif self._options != options:
                raise ValueError("reference ECM image options changed")
            self._borrowed = True
            return self._selection

    def release(self):
        with self._lock:
            if not self._borrowed:
                raise RuntimeError("reference ECM image has no borrower")
            self._borrowed = False

    def __enter__(self):
        return self

    def __exit__(self, *exception):
        self.close()

    def close(self):
        with self._lock:
            if self._borrowed:
                raise RuntimeError("close the native ECM owner first")
            if self._selection is not None:
                ffi, library, _ = self._selection
                ffi.dlclose(library)
                self._selection = self._options = None
            self._closed = True


class NativeECM:
    """Use a checked native image, immutable plan and worker-owned scratch.

    This owner permits one active search. Budget polling occurs between
    bounded native slices, including before publishing completed work.
    """

    def __init__(
        self,
        b1,
        b2,
        budget,
        *,
        workers=1,
        polynomial=None,
        polynomial_codec="gmp",
        polynomial_extension="linear",
        polynomial_options=None,
        curve_family="suyama",
        stage_one="prime-powers",
        paired_wheel=210,
        paired_in_polynomial_image=False,
        edwards_source=False,
        vector_row5=False,
        vector_row6=False,
        _image=None,
    ):
        require_integer(workers, "ECM workers", 1)
        if workers > MAX_WORKERS:
            raise ValueError(
                f"reference ECM supports up to {MAX_WORKERS} workers"
            )
        require_integer(b1, "B1", 2)
        require_integer(b2, "B2", b1)
        if curve_family not in CURVE_FAMILIES:
            raise ValueError("unknown native ECM curve family")
        if type(edwards_source) is not bool:
            raise TypeError("edwards_source requires a boolean")
        if edwards_source and curve_family != "suyama":
            raise ValueError(
                "Edwards input requires a variable-base Suyama plan"
            )
        source_family = (
            QUOTIENT_CURVE_FAMILIES.index(curve_family)
            if curve_family in QUOTIENT_CURVE_FAMILIES
            else None
        )
        variable_base = curve_family == "suyama" or source_family is not None
        if stage_one not in STAGE_ONE_PROGRAMS:
            raise ValueError("unknown native ECM stage-one program")
        if type(vector_row5) is not bool:
            raise TypeError("vector_row5 requires a boolean")
        if vector_row5 and (polynomial is None or stage_one != "prac-arm64"):
            raise ValueError(
                "five-limb vector rows require ARM64 polynomial PRAC"
            )
        if type(vector_row6) is not bool:
            raise TypeError("vector_row6 requires a boolean")
        if vector_row6 and (polynomial is None or stage_one != "prac-arm64"):
            raise ValueError(
                "six-limb vector rows require ARM64 polynomial PRAC"
            )
        if stage_one in CANONICAL_PRAC_PROGRAMS and (
            polynomial is not None
            or paired_in_polynomial_image
            or source_family is not None
        ):
            raise ValueError(
                "canonical four-limb products require paired Suyama ECM"
            )
        if type(paired_in_polynomial_image) is not bool:
            raise ValueError("paired_in_polynomial_image requires a boolean")
        if paired_in_polynomial_image and (
            polynomial is not None
            or stage_one not in ARM64_PRAC_PROGRAMS
            or curve_family != "suyama"
        ):
            raise ValueError(
                "paired use of the polynomial image requires ARM64 Suyama ECM"
            )
        if stage_one == "batch-ladder" and variable_base:
            raise ValueError("batch ladder requires a fixed-base curve family")
        prac = stage_one in PRAC_PROGRAMS
        if prac and not variable_base:
            raise ValueError("PRAC requires Suyama curves")
        require_integer(paired_wheel, "paired ECM wheel", 1)
        if paired_wheel not in PAIRED_WHEELS:
            raise ValueError("unsupported paired ECM wheel")
        if paired_wheel != 210 and (
            polynomial is not None or not variable_base
        ):
            raise ValueError(
                "an alternate paired wheel requires paired Suyama"
            )
        if (
            not isinstance(polynomial_codec, str)
            or polynomial_codec not in POLYNOMIAL_CODECS
        ):
            raise ValueError("unknown polynomial ECM codec")
        if polynomial is None and polynomial_codec != "gmp":
            raise ValueError("a polynomial codec requires explicit geometry")
        if polynomial_extension not in WIDE_EXTENSIONS:
            raise ValueError("unknown polynomial ECM extension")
        if polynomial_extension != "linear" and (
            polynomial is None or not variable_base
        ):
            raise ValueError(
                "nonlinear continuation requires polynomial Montgomery curves"
            )
        options = normalize_wide_options(polynomial_options)
        if options and polynomial is None:
            raise ValueError("polynomial options require explicit geometry")
        if polynomial_extension != "linear" and dict(options).get(
            "giant_reuse"
        ):
            raise ValueError("giant reuse requires linear continuation")
        direct_short_33 = polynomial_codec == DIRECT_SHORT_33_CODEC
        cubic_cursor_32k = (
            direct_short_33 or polynomial_codec == CURSOR_32K_CODEC
        )
        short_32k_products = (
            cubic_cursor_32k or polynomial_codec == SHORT_32K_CODEC
        )
        if short_32k_products and (
            stage_one != "prac-arm64" or source_family is not None
        ):
            raise ValueError(
                "32K short products require ordinary ARM64 Suyama ECM"
            )
        # The optional image adds periods to the existing native codec.
        codec = WIDE_CODECS[
            "rns-late-short-montgomery-crt"
            if short_32k_products
            else polynomial_codec
        ]
        wheel = block = 0
        if polynomial is not None:
            if b1 > WIDE_MAX_B1 or b2 > WIDE_MAX_B2:
                raise ValueError("unsupported polynomial ECM configuration")
            if not isinstance(polynomial, tuple) or len(polynomial) != 2:
                raise ValueError("expected polynomial (wheel, block)")
            wheel, block = polynomial
            require_integer(wheel, "polynomial wheel", 6)
            require_integer(block, "polynomial block", 1)
            if wheel > 100_000 or block > 8192:
                raise ValueError("unsupported polynomial ECM geometry")
            if polynomial_extension != "linear" and wheel % 210:
                raise ValueError(
                    "nonlinear continuation requires a wheel multiple of 210"
                )
            if polynomial_extension == SQUARE_EXTENSION and wheel % 13 == 0:
                raise ValueError("square-13 requires a wheel coprime to 13")
            if cubic_cursor_32k and (
                (b1, b2, wheel, block) != (32_000, 3_000_000, 4620, 480)
                or polynomial_extension != "dickson-3"
            ):
                raise ValueError(
                    "32K giant reuse requires the measured cubic geometry"
                )
        elif b2 > MAX_B2:
            raise ValueError(f"reference ECM supports B2 up to {MAX_B2}")

        self.b1, self.b2, self.workers = b1, b2, workers
        self.polynomial = polynomial
        self.polynomial_codec = polynomial_codec
        self.polynomial_extension = polynomial_extension
        self.polynomial_options = options
        self.curve_family = curve_family
        self.edwards_source = edwards_source
        self.source_family = source_family
        self.checkpoint_version = (
            CURVE_FAMILY_CHECKPOINT_VERSION
            if source_family is not None
            else CHECKPOINT_VERSION
        )
        if polynomial_extension == SQUARE_EXTENSION:
            self.checkpoint_version = SQUARE_CHECKPOINT_VERSION
        self.source_progress = None
        self.stage_one = stage_one
        self.paired_wheel = paired_wheel
        self.entries = 0
        self._settled_prefix = (0, 0)
        self.peak_workers = self.discarded_actions = 0
        self.polynomial_work = self.discarded_polynomial_work = 0
        self.lock = threading.Lock()
        budget.consume(0)
        # The selected image may export both continuations. Geometry still
        # determines the plan. A shared image stays checked for the search.
        image_options = {}
        if stage_one in (VECTOR4_PRAC_PROGRAM, *PACKED4_PRAC_PROGRAMS):
            image_options["vector_row4"] = True
        if stage_one in PACKED4_PRAC_PROGRAMS:
            image_options["packed_paired4"] = True
        if stage_one == SHORT4_PRAC_PROGRAM:
            image_options["short_point_radix"] = True
        if stage_one == WHEEL210_PRAC_PROGRAM:
            image_options["fused_wheel210"] = True
        if stage_one in (REPACKED630_PRAC_PROGRAM, STRICT600_PRAC_PROGRAM):
            image_options["repacked_wheel630"] = True
        if stage_one == STRICT600_PRAC_PROGRAM:
            image_options["strict_repacked600"] = True
        if edwards_source:
            image_options["edwards_source"] = True
        if vector_row5:
            image_options["vector_row5"] = True
        if vector_row6:
            image_options["vector_row6"] = True
        self._image = _image
        open_image = _build if _image is None else _image.borrow
        self.ffi, self.lib, self.build = open_image(
            polynomial=polynomial is not None or paired_in_polynomial_image,
            arm64_prac=stage_one in ARM64_PRAC_PROGRAMS,
            curve_families=source_family is not None,
            padded_point_radix=stage_one in PADDED_PRAC_PROGRAMS,
            padded_zero_word=stage_one == PADDED_ZERO_WORD_PROGRAM,
            canonical_four_limb=stage_one in CANONICAL_PRAC_PROGRAMS,
            short_32k_products=short_32k_products,
            cubic_cursor_32k=cubic_cursor_32k,
            direct_short_33=direct_short_33,
            **image_options,
        )
        self.plan = self.batch = self.ffi.NULL
        self.attach_poll = self.read_wide_work = None
        family = "batch" if workers == 1 else "team"
        try:
            self.destroy = getattr(self.lib, f"ref_{family}_destroy")
            self.abandon = getattr(self.lib, f"ref_{family}_abandon")
            self.begin = getattr(self.lib, f"ref_{family}_begin_bytes")
            self.step = getattr(self.lib, f"ref_{family}_step")
            self.factor_bytes = getattr(self.lib, f"ref_{family}_factor_bytes")
            budget.consume(0)
            if polynomial is not None:
                self.attach_poll = getattr(self.lib, f"ref_{family}_set_poll")
                self.read_wide_work = getattr(
                    self.lib, f"ref_{family}_wide_work"
                )
                if self.lib.ref_wide_geometry(b1, b2, wheel, block):
                    raise ValueError("invalid polynomial ECM geometry")
                if not self.lib.ref_wide_codecs() & (1 << codec):
                    raise BackendUnavailableError(
                        "polynomial ECM codec is unavailable"
                    )
            if polynomial_extension == SQUARE_EXTENSION:
                self.plan = self.lib.ref_plan_create_square13(
                    b1, b2, wheel, block, codec, prac
                )
            elif polynomial_extension == "dickson-3":
                self.plan = self.lib.ref_plan_create_dickson3(
                    b1, b2, wheel, block, codec, prac
                )
            elif curve_family == "batch-2":
                self.plan = self.lib.ref_plan_create_batch_2(
                    b1, b2, wheel, block, codec, stage_one == "batch-ladder"
                )
            elif stage_one == "batch-ladder":
                self.plan = self.lib.ref_plan_create_batch_ladder(
                    b1, b2, wheel, block, codec
                )
            elif prac:
                self.plan = self.lib.ref_plan_create_prac(
                    b1, b2, paired_wheel, wheel, block, codec
                )
            elif curve_family == "batch-square":
                self.plan = self.lib.ref_plan_create_batch_square(
                    b1, b2, wheel, block, codec
                )
            elif polynomial is None and paired_wheel != 210:
                self.plan = self.lib.ref_plan_create_paired(
                    b1, b2, paired_wheel
                )
            elif polynomial is None:
                self.plan = self.lib.ref_plan_create(b1, b2)
            else:
                self.plan = self.lib.ref_plan_create_wide_codec(
                    b1, b2, wheel, block, codec
                )
            if self.plan == self.ffi.NULL:
                raise MemoryError("reference ECM plan allocation failed")
            if options:
                native_options = self.ffi.new("polynomial_options *")
                if self.lib.ref_plan_wide_defaults(self.plan, native_options):
                    raise ValueError("invalid polynomial plan")
                for name, value in options:
                    setattr(native_options, name, value)
                status = self.lib.ref_plan_set_wide_options(
                    self.plan, native_options
                )
                if status == -3:
                    raise MemoryError("polynomial option allocation failed")
                if status:
                    raise ValueError("native ECM refused polynomial options")
            self.batch = (
                self.lib.ref_batch_create()
                if workers == 1
                else self.lib.ref_team_create(workers)
            )
            if self.batch == self.ffi.NULL:
                raise MemoryError("reference ECM scratch allocation failed")
            budget.publication()
        except BaseException:
            self.close()
            raise

    def __enter__(self):
        return self

    def __exit__(self, *exception):
        self.close()

    def close(self):
        with self.lock:
            if self.lib is not None:
                if self.batch != self.ffi.NULL:
                    self.destroy(self.batch)
                self.lib.ref_plan_destroy(self.plan)
                self.plan = self.batch = self.ffi.NULL
                # A scope can unload only after its plans and teams drain.
                if self._image is None:
                    self.ffi.dlclose(self.lib)
                else:
                    self._image.release()
                self.lib = self.destroy = self.abandon = None
                self.begin = self.step = self.factor_bytes = None
                self.attach_poll = self.read_wide_work = None

    def _check_modulus(self, n):
        require_integer(n, "modulus", 3)
        if not n & 1 or n.bit_length() > 1024:
            raise ValueError(
                "reference ECM requires an odd 3..1024-bit modulus"
            )
        if self.polynomial is not None and n.bit_length() > WIDE_MAX_BITS:
            raise ValueError("polynomial ECM supports moduli up to 512 bits")
        if self.polynomial_codec == DIRECT_SHORT_33_CODEC and not (
            256 < n.bit_length() <= 264
        ):
            raise ValueError(
                "this short-product image requires 33-byte moduli"
            )

    def run(
        self,
        n,
        sigmas,
        budget,
        *,
        checkpoint=None,
        family_curve_limit=None,
    ):
        self._check_modulus(n)
        maximum = MAX_CURVES
        if self.source_family is not None:
            if n.bit_length() > CURVE_FAMILY_MAX_BITS:
                raise ValueError(
                    "CURVE_FAMILY ECM supports moduli up to 384 bits"
                )
            maximum = CURVE_FAMILY_MAX_CURVES
        stream = tuple(islice(sigmas, maximum + 1))
        if not stream or len(stream) > maximum:
            raise ValueError(f"expected 1..{maximum} curve parameters")
        sigma_bits = 32 if self.curve_family == "batch-square" else 64
        for sigma in stream:
            require_integer(sigma, "sigma", 6)
            if sigma >= 2**sigma_bits:
                raise ValueError(f"native ECM sigma exceeds {sigma_bits} bits")

        source_stream = stream
        if family_curve_limit is not None:
            if self.source_family is None:
                raise ValueError(
                    "CURVE_FAMILY curve limit requires an "
                    "CURVE_FAMILY curve source"
                )
            limit = integer(
                family_curve_limit,
                "CURVE_FAMILY curve limit",
                1,
                len(stream),
            )
            stream = stream[:limit]

        with self.lock:
            if self.lib is None:
                raise RuntimeError("reference ECM owner is closed")
            identity = self._identity(n, len(stream), digest(stream))
            if len(source_stream) != len(stream):
                # curve-package samples from the original tier. The native
                # batch and checkpoint count only the curves permitted by the
                # limit.
                identity["curve_family_source_stream"] = digest(source_stream)
            completed, saturated = (0, 0)
            if checkpoint is not None:
                completed, saturated = _restore(
                    checkpoint, identity, budget, self.checkpoint_version
                )
            return self._run(
                n,
                stream,
                budget,
                identity,
                completed,
                saturated,
                source_stream,
            )

    def run_charts(self, n, records, budget, *, checkpoint=None):
        """Run ordered Montgomery, translated cubic or Suyama records."""
        self._check_modulus(n)
        if self.workers < 2 or self.curve_family != "suyama":
            raise ValueError("chart records require a variable-base team")
        if type(records) is not bytes:
            raise TypeError("expected immutable chart record bytes")
        record_size = 2 + 4 * ((n.bit_length() + 7) // 8)
        count, remainder = divmod(len(records), record_size)
        if remainder or not 1 <= count <= MAX_CURVES:
            raise ValueError(
                f"expected 1..{MAX_CURVES} complete chart records"
            )

        with self.lock:
            if self.lib is None:
                raise RuntimeError("reference ECM owner is closed")
            identity = self._identity(n, count, sha256(records).hexdigest())
            version = 2 if 2 in records[::record_size] else 1
            identity["chart_record_version"] = version
            completed, saturated = (0, 0)
            if checkpoint is not None:
                completed, saturated = _restore(
                    checkpoint, identity, budget, self.checkpoint_version
                )
            return self._run(
                n,
                records,
                budget,
                identity,
                completed,
                saturated,
                None,
                record_size=record_size,
            )

    def run_edwards(self, n, records, budget, *, checkpoint=None):
        """Map ordered canonical (d, a, X, Y, Z) records in native setup."""
        self._check_modulus(n)
        if not self.edwards_source:
            raise ValueError(
                "select the Edwards source image for these records"
            )
        if type(records) is not bytes:
            raise TypeError("expected immutable Edwards record bytes")
        record_size = 5 * ((n.bit_length() + 7) // 8)
        count, remainder = divmod(len(records), record_size)
        if remainder or not 1 <= count <= MAX_CURVES:
            raise ValueError(
                f"expected 1..{MAX_CURVES} complete Edwards records"
            )

        with self.lock:
            if self.lib is None:
                raise RuntimeError("reference ECM owner is closed")
            identity = self._identity(n, count, sha256(records).hexdigest())
            identity["edwards_source_version"] = 1
            completed, saturated = 0, 0
            if checkpoint is not None:
                completed, saturated = _restore(
                    checkpoint, identity, budget, self.checkpoint_version
                )
            return self._run(
                n,
                records,
                budget,
                identity,
                completed,
                saturated,
                None,
                record_size=record_size,
                edwards=True,
            )

    def _identity(self, n, count, stream_identity):
        identity = dict(
            build=self.build,
            n=str(n),
            b1=self.b1,
            b2=self.b2,
            curves=count,
            workers=self.workers,
            stream=stream_identity,
        )
        if self.polynomial is not None:
            identity["polynomial"] = list(self.polynomial)
            if self.polynomial_codec != "gmp":
                identity["polynomial_codec"] = self.polynomial_codec
            if self.polynomial_options:
                identity["polynomial_options"] = dict(self.polynomial_options)
            if self.polynomial_extension != "linear":
                identity["polynomial_extension"] = self.polynomial_extension
        if self.curve_family != "suyama":
            identity["curve_family"] = self.curve_family
        if self.stage_one != "prime-powers":
            identity["stage_one"] = self.stage_one
        if self.paired_wheel != 210:
            identity["paired_wheel"] = self.paired_wheel
        return identity

    def _run(
        self,
        n,
        stream,
        budget,
        identity,
        completed,
        saturated,
        source_stream,
        *,
        record_size=None,
        edwards=False,
    ):
        ffi, library = self.ffi, self.lib
        batch = self.batch
        start, initial_saturated = completed, saturated
        count = identity["curves"]
        work = 0
        self.peak_workers = self.discarded_actions = 0
        self.polynomial_work = self.discarded_polynomial_work = 0
        self.source_progress = None
        source = ffi.NULL
        edwards_source = ffi.NULL
        chart_buffer = None
        pretest = isinstance(budget, PretestBudget)
        work_ceiling = budget.policy.pretest_work if pretest else None
        poll, callback_error, wide_start = None, None, None
        try:
            budget.consume(0)
            if self.polynomial is not None:

                def stop(_):
                    nonlocal callback_error
                    try:
                        budget.consume(0)
                    except BaseException as error:
                        callback_error = error
                        return 1
                    return 0

                poll = ffi.callback("int(void *)", stop, error=1)
                if self.attach_poll(batch, poll, ffi.NULL):
                    raise RuntimeError("could not attach polynomial ECM poll")
            encoded = n.to_bytes((n.bit_length() + 7) // 8, "big")
            if record_size is not None:
                # Hold the immutable buffer until the team abandons its
                # borrowed suffix, including on stops and failed admission.
                chart_buffer = ffi.from_buffer("const unsigned char[]", stream)
                offset = start * record_size
                if edwards:
                    begin_edwards = (
                        library.ref_edwards_batch_begin
                        if self.workers == 1
                        else library.ref_edwards_team_begin
                    )
                    with ffi.new("ref_edwards_source **") as pointer:
                        status = begin_edwards(
                            pointer,
                            batch,
                            self.plan,
                            encoded,
                            len(encoded),
                            chart_buffer + offset,
                            len(stream) - offset,
                            count - start,
                        )
                        edwards_source = pointer[0]
                    if status == -3:
                        raise MemoryError(
                            "native Edwards source allocation failed"
                        )
                else:
                    status = library.ref_team_begin_charts_bytes(
                        batch,
                        self.plan,
                        encoded,
                        len(encoded),
                        chart_buffer + offset,
                        len(stream) - offset,
                        count - start,
                    )
            elif self.source_family is None:
                with ffi.new("uint64_t[]", stream[start:]) as sigmas:
                    status = self.begin(
                        batch,
                        self.plan,
                        encoded,
                        len(encoded),
                        sigmas,
                        count - start,
                    )
            else:
                offset, stride = curve_family_permutation(
                    n, source_stream, self.source_family
                )
                with ffi.new("ref_curve_family_source **") as pointer:
                    begin_source = (
                        library.ref_curve_family_source_begin
                        if self.workers == 1
                        else library.ref_curve_family_team_begin
                    )
                    status = begin_source(
                        pointer,
                        batch,
                        self.plan,
                        encoded,
                        len(encoded),
                        self.source_family,
                        offset,
                        stride,
                        count,
                        start,
                    )
                    source = pointer[0]
                if status == -3:
                    raise MemoryError(
                        "native CURVE_FAMILY curve source allocation failed"
                    )
            if status:
                raise ArithmeticError("native reference ECM rejected batch")
            if poll is not None:
                wide_start = int(self.read_wide_work(batch))
            with ffi.new("ref_progress *") as progress:
                while True:
                    budget.consume(0)
                    quantum = 1024 * self.workers
                    if work_ceiling is not None:
                        quantum = min(quantum, work_ceiling - budget.used)
                        if quantum <= 0:
                            # The stage must hand off before another action.
                            budget.consume(1)
                    status = self.step(batch, quantum, 4, progress)
                    self.entries += 1
                    actions = int(progress.actions)
                    if actions < work:
                        raise ArithmeticError(
                            "reference ECM work moved backwards"
                        )
                    budget.record_incurred_work(actions - work)
                    work = actions
                    if callback_error is not None:
                        raise callback_error
                    if status < 0:
                        if status == -2:
                            raise BudgetExhaustedError("cancelled")
                        if status == -3:
                            raise MemoryError(
                                "native ECM step allocation failed"
                            )
                        raise ArithmeticError(
                            "reference ECM native step failed"
                        )
                    current = start + int(progress.completed)
                    saturated_count = initial_saturated + int(
                        progress.saturated
                    )
                    # An unfinished slice changes only private scratch. Use
                    # normal clock and resource polling until an outcome or
                    # a newly completed curve is about to be published.
                    if status or current != completed:
                        budget.publication()
                        if pretest:
                            budget.consume(0)
                    else:
                        budget.consume(0)

                    if not completed <= current <= count or not (
                        saturated <= saturated_count <= current
                    ):
                        raise ArithmeticError("invalid reference ECM progress")
                    completed, saturated = current, saturated_count
                    if status == 2:
                        return self._factor_result(
                            batch, n, current, saturated_count, progress, start
                        )
                    if status == 1 and current == count:
                        return SearchResult(
                            None,
                            n,
                            current,
                            saturated_count,
                            None,
                            "curves_exhausted",
                        )
                    if status != 0 or current == count:
                        raise ArithmeticError(
                            "invalid reference ECM completion"
                        )
        except BudgetExhaustedError as error:
            reason = str(error)
        finally:
            self._settled_prefix = completed, saturated
            if self.workers > 1 and work:
                self.peak_workers = int(library.ref_team_peak_workers(batch))
                self.discarded_actions = int(
                    library.ref_team_discarded_actions(batch)
                )
                if self.polynomial is not None:
                    self.discarded_polynomial_work = int(
                        library.ref_team_discarded_wide_work(batch)
                    )
            else:
                self.peak_workers = int(work > 0)
            self.abandon(batch)
            if edwards_source != ffi.NULL:
                library.ref_edwards_source_destroy(edwards_source)
            if chart_buffer is not None:
                ffi.release(chart_buffer)
            if source != ffi.NULL:
                try:
                    with ffi.new("ref_curve_family_source_progress *") as info:
                        library.ref_curve_family_source_read(source, info)
                        self.source_progress = dict(
                            work=int(info.work),
                            replay_actions=int(info.replay_actions),
                            duplicates=int(info.duplicates),
                        )
                finally:
                    library.ref_curve_family_source_destroy(source)
            if poll is not None:
                self.attach_poll(batch, ffi.NULL, ffi.NULL)
                if wide_start is not None:
                    self.polynomial_work = (
                        int(self.read_wide_work(batch)) - wide_start
                    )

        payload = dict(
            identity=identity,
            completed=completed,
            saturated=saturated,
            charges=budget.charges(),
        )
        checkpoint = dict(
            version=self.checkpoint_version,
            payload=payload,
            digest=digest(payload),
        )
        return SearchResult(
            None, n, completed, saturated, None, reason, checkpoint
        )

    def _factor_result(self, batch, n, completed, saturated, progress, start):
        with self.ffi.new("unsigned char[128]") as out:
            count = self.factor_bytes(batch, out)
            if not 1 <= count <= 128 or not out[0]:
                raise ArithmeticError("invalid reference ECM factor encoding")
            factor = int.from_bytes(self.ffi.buffer(out, count), "big")
        stage = int(progress.factor_stage)
        if (
            not valid_divisor(factor, n)
            or start + int(progress.outcome_curve) + 1 != completed
            or stage not in (0, 1, 2)
        ):
            raise ArithmeticError("invalid reference ECM factor")
        return SearchResult(
            factor, n // factor, completed, saturated, stage, "factor"
        )
