"""Build the experimental native ECM library locally against GMP."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory

from .abi import (
    BINDING_FILE,
    CDEF,
    CDEF_SHA256,
    EDWARDS_CDEF,
    EDWARDS_CDEF_SHA256,
)

SOURCE = Path(__file__).resolve().parent
BUILD = SOURCE / "build"
WIDE_BUILD = BUILD / "polynomial"
ARM64_PRAC_SOURCE = "prac_arm64.S"
ARM64_PRAC_FIRST_ROW_SOURCE = "prac_first_row5.S"
PADDED_PRAC_SOURCE = "prac_arm64_padded.S"
PADDED_RESIDUE_SOURCE = "residue_arm64_padded.c"
CANONICAL_RESIDUE_SOURCE = "residue_arm64_canonical.c"
VECTOR_POINT_SOURCE = "point_arm64_vector4.c"
VECTOR_PRAC_SOURCE = "prac_vector_row4.S"
VECTOR5_POINT_SOURCE = "point_arm64_vector5.c"
VECTOR5_PRAC_SOURCE = "prac_vector_row5.S"
VECTOR6_POINT_SOURCE = "point_arm64_vector6.c"
VECTOR6_PRAC_SOURCE = "prac_vector_row6.S"
PACKED_CURVE_SOURCE = "curve_arm64_packed4.c"
PAIRED_TERM_SOURCE = "paired_term4.S"
FUSED_WHEEL210_SOURCE = "curve_arm64_fused210.c"
REPACKED_CURVE_SOURCE = "curve_arm64_repacked630.c"
REPACKED_PLAN_SOURCE = "plan_repacked630.c"
REPACKED_HEADER = "repacked630.h"
REPACKED_GENERATOR = "repacked630.py"
REPACKED_TABLE = "repacked630_table.h"
STRICT600_PLAN_SOURCE = "plan_repacked630_strict600.c"
STRICT600_GENERATOR = "repacked630_strict600.py"
STRICT600_TABLE = "repacked630_strict600_table.h"
SHORT_RESIDUE_SOURCE = "residue_arm64_short4.c"
SHORT_CURVE_SOURCE = "curve_arm64_short4.c"
SHORT_RADIX_HEADER = "short4.h"
LIBRARY = "libfactor_ecm_reference.dylib"
WIDE_LIBRARY = "libfactor_ecm_reference_polynomial.dylib"
# The paired ECM image has its own C source set. A polynomial build explicitly
# adds the polynomial arithmetic and its stage-two bridge.
C_SOURCES = (
    "auxiliary.c",
    "batch.c",
    "chain.c",
    "curve.c",
    "plan.c",
    "point.c",
    "residue.c",
    "team.c",
    "transport.c",
)
HEADERS = (
    "chain.h",
    "curve.h",
    "ecm.h",
    "plan.h",
    "point.h",
    "prac_residue.h",
    "reduction.h",
    "residue.h",
    "team.h",
    "transport.h",
)
POLYNOMIAL_SOURCE = SOURCE.parent / "polynomial_native"
SHORT_32K_SOURCE = "rns_short_32k.c"
DIRECT_SHORT_33_SOURCE = "rns_direct_33.c"
CURSOR_32K_SOURCE = "cubic_cursor_32k.c"
POLYNOMIAL_NAMES = (
    "api.c",
    "arithmetic.c",
    "continuation.c",
    "cubic.c",
    "polynomial.h",
    "internal.h",
    "observation.c",
    "owner.c",
    "packing.c",
    "points.c",
    "rns.c",
    "rns_basis.h",
    "simd.c",
    "trees.c",
)
CURVE_FAMILY_SOURCE = SOURCE.parent / "native"
CURVE_FAMILY_UNITS = ("packet.c", "team.c", "openmp.c")
# packet.c includes the private curve-package implementation in the opt-in
# build.
CURVE_FAMILY_NAMES = (
    *CURVE_FAMILY_UNITS,
    "packet.h",
    "curve.c",
    "curve_family.h",
    "curve_family.c",
    "curve_family_auxiliary.c",
    "curve_family_checks.c",
    "curve_family_construction.c",
    "curve_family_continuation.c",
    "curve_family_differential.c",
    "curve_family_kummer.c",
    "curve_family_models.c",
    "curve_family_pairs.c",
    "curve_family_recovery.c",
    "curve_family_scheduled.c",
    "curve_family_sequence.c",
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_directory(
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
):
    directory = BUILD
    if vector_row4 and not canonical_four_limb:
        raise ValueError("vector rows require canonical four-limb ECM")
    if vector_row5 and (
        not polynomial
        or not arm64_prac
        or padded_point_radix
        or canonical_four_limb
    ):
        raise ValueError("five-limb vector rows require ARM64 polynomial PRAC")
    variant = Path("vector-row5") if vector_row5 else Path()
    if vector_row6:
        if (
            not polynomial
            or not arm64_prac
            or padded_point_radix
            or canonical_four_limb
        ):
            raise ValueError(
                "six-limb vector rows require ARM64 polynomial PRAC"
            )
        variant /= "vector-row6"
    if packed_paired4 and not vector_row4:
        raise ValueError("packed paired terms require the vector rows")
    if short_point_radix and not packed_paired4:
        raise ValueError("short point radix requires the packed paired image")
    if fused_wheel210 and (not packed_paired4 or short_point_radix):
        raise ValueError(
            "fused wheel 210 requires the ordinary packed paired image"
        )
    if strict_repacked600 and not repacked_wheel630:
        raise ValueError("strict 600K requires the repacked wheel-630 image")
    if repacked_wheel630 and (
        not packed_paired4 or short_point_radix or fused_wheel210
    ):
        raise ValueError(
            "repacked wheel 630 requires its own packed paired image"
        )
    if cubic_cursor_32k and not short_32k_products:
        raise ValueError("the cubic cursor requires 32K short products")
    if direct_short_33 and not cubic_cursor_32k:
        raise ValueError(
            "33-byte short products require the cubic cursor image"
        )
    if short_32k_products:
        if (
            not polynomial
            or not arm64_prac
            or curve_families
            or padded_point_radix
            or padded_zero_word
            or canonical_four_limb
        ):
            raise ValueError(
                "32K short products require ordinary ARM64 polynomial ECM"
            )
        image = (
            "polynomial-short-32k-cursor"
            if cubic_cursor_32k
            else "polynomial-short-32k"
        )
        if direct_short_33:
            image += "-direct-33"
        return directory / "prac-arm64" / image / variant
    if padded_zero_word and not padded_point_radix:
        raise ValueError(
            "zero-word arithmetic requires the padded point radix"
        )
    if canonical_four_limb:
        if (
            not arm64_prac
            or padded_point_radix
            or polynomial
            or curve_families
        ):
            raise ValueError(
                "canonical four-limb products require the paired ARM64 image"
            )
        if packed_paired4:
            if repacked_wheel630:
                image = "prac-arm64-canonical-vector4-packed-repacked630"
                return directory / (
                    image + "-strict600" if strict_repacked600 else image
                )
            if fused_wheel210:
                return directory / (
                    "prac-arm64-canonical-vector4-packed-wheel210"
                )
            return directory / (
                "prac-arm64-canonical-vector4-packed-short"
                if short_point_radix
                else "prac-arm64-canonical-vector4-packed"
            )
        return directory / (
            "prac-arm64-canonical-vector4"
            if vector_row4
            else "prac-arm64-canonical"
        )
    if padded_point_radix:
        if not arm64_prac:
            raise ValueError("the padded point radix requires ARM64 PRAC")
        directory /= (
            "prac-arm64-padded-zero-word"
            if padded_zero_word
            else "prac-arm64-padded"
        )
    elif arm64_prac:
        directory /= "prac-arm64"
    if curve_families:
        directory /= "curve-families"
    if polynomial:
        directory /= "polynomial"
    return directory / variant


def library_name(*, polynomial=False, curve_families=False):
    base = WIDE_LIBRARY if polynomial else LIBRARY
    return (
        base.replace(".dylib", "_curve_family.dylib")
        if curve_families
        else base
    )


def source_hashes(
    *,
    polynomial=False,
    arm64_prac=False,
    curve_families=False,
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
    hashes = {name: sha(SOURCE / name) for name in (*C_SOURCES, *HEADERS)}
    if edwards_source:
        for name in ("edwards_source.c", "edwards_source.h"):
            hashes[name] = sha(SOURCE / name)
    if polynomial:
        hashes["wide.c"] = sha(SOURCE / "wide.c")
        hashes.update(
            (f"polynomial_native/{name}", sha(POLYNOMIAL_SOURCE / name))
            for name in POLYNOMIAL_NAMES
        )
    if short_32k_products:
        name = DIRECT_SHORT_33_SOURCE if direct_short_33 else SHORT_32K_SOURCE
        hashes[f"polynomial_native/{name}"] = sha(POLYNOMIAL_SOURCE / name)
    if cubic_cursor_32k:
        hashes[f"polynomial_native/{CURSOR_32K_SOURCE}"] = sha(
            POLYNOMIAL_SOURCE / CURSOR_32K_SOURCE
        )
    if arm64_prac:
        for name in (ARM64_PRAC_SOURCE, ARM64_PRAC_FIRST_ROW_SOURCE):
            hashes[name] = sha(SOURCE / name)
    if padded_zero_word:
        # The two opt-in units include the ordinary sources. Both sets
        # participate in the checked image identity.
        for name in (PADDED_PRAC_SOURCE, PADDED_RESIDUE_SOURCE):
            hashes[name] = sha(SOURCE / name)
    if canonical_four_limb:
        hashes[CANONICAL_RESIDUE_SOURCE] = sha(
            SOURCE / CANONICAL_RESIDUE_SOURCE
        )
    if vector_row4:
        for name in (VECTOR_POINT_SOURCE, VECTOR_PRAC_SOURCE):
            hashes[name] = sha(SOURCE / name)
    if vector_row5:
        if not vector_row6:
            hashes[VECTOR5_POINT_SOURCE] = sha(SOURCE / VECTOR5_POINT_SOURCE)
        hashes[VECTOR5_PRAC_SOURCE] = sha(SOURCE / VECTOR5_PRAC_SOURCE)
    if vector_row6:
        for name in (VECTOR6_POINT_SOURCE, VECTOR6_PRAC_SOURCE):
            hashes[name] = sha(SOURCE / name)
    if packed_paired4:
        for name in (PACKED_CURVE_SOURCE, PAIRED_TERM_SOURCE):
            hashes[name] = sha(SOURCE / name)
    if fused_wheel210 or repacked_wheel630:
        hashes[FUSED_WHEEL210_SOURCE] = sha(SOURCE / FUSED_WHEEL210_SOURCE)
    if repacked_wheel630:
        plan_source = (
            STRICT600_PLAN_SOURCE
            if strict_repacked600
            else REPACKED_PLAN_SOURCE
        )
        for name in (
            REPACKED_CURVE_SOURCE,
            plan_source,
            REPACKED_HEADER,
            REPACKED_GENERATOR,
        ):
            hashes[name] = sha(SOURCE / name)
        hashes["common/prime_sieve.py"] = sha(
            SOURCE.parents[1] / "common/prime_sieve.py"
        )
        if strict_repacked600:
            hashes[STRICT600_GENERATOR] = sha(SOURCE / STRICT600_GENERATOR)
    if short_point_radix:
        for name in (
            SHORT_RADIX_HEADER,
            SHORT_RESIDUE_SOURCE,
            SHORT_CURVE_SOURCE,
        ):
            hashes[name] = sha(SOURCE / name)
    if curve_families:
        hashes.update(
            (name, sha(SOURCE / name))
            for name in ("curve_family_source.h", "curve_family_source.c")
        )
        hashes.update(
            (f"native/{name}", sha(CURVE_FAMILY_SOURCE / name))
            for name in CURVE_FAMILY_NAMES
        )
    return hashes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default="/usr/bin/clang")
    parser.add_argument("--gmp-prefix", required=True, type=Path)
    parser.add_argument("--polynomial", action="store_true")
    parser.add_argument("--curve-families", action="store_true")
    parser.add_argument("--edwards-source", action="store_true")
    parser.add_argument("--prepared-abi", action="store_true")
    parser.add_argument("--prac-arm64", dest="arm64_prac", action="store_true")
    parser.add_argument("--padded-point-radix", action="store_true")
    parser.add_argument("--padded-zero-word", action="store_true")
    parser.add_argument("--canonical-four-limb", action="store_true")
    parser.add_argument("--vector-row4", action="store_true")
    parser.add_argument("--vector-row5", action="store_true")
    parser.add_argument("--vector-row6", action="store_true")
    parser.add_argument("--packed-paired4", action="store_true")
    parser.add_argument("--short-point-radix", action="store_true")
    parser.add_argument("--fused-wheel210", action="store_true")
    parser.add_argument("--repacked-wheel630", action="store_true")
    parser.add_argument("--strict-repacked600", action="store_true")
    parser.add_argument("--short-32k-products", action="store_true")
    parser.add_argument("--cubic-cursor-32k", action="store_true")
    parser.add_argument("--direct-short-33", action="store_true")
    args = parser.parse_args()
    if args.padded_zero_word and not args.padded_point_radix:
        parser.error("--padded-zero-word requires --padded-point-radix")
    if args.padded_point_radix and not args.arm64_prac:
        parser.error("--padded-point-radix requires --prac-arm64")
    if args.arm64_prac and (
        sys.platform != "darwin" or os.uname().machine != "arm64"
    ):
        parser.error("the ARM64 PRAC image requires native macOS arm64")
    if sys.implementation.name != "pypy" or sys.version_info[:2] != (3, 11):
        parser.error("the native ECM build requires PyPy 3.11")
    header = (args.gmp_prefix / "include/gmp.h").resolve()
    gmp = (args.gmp_prefix / "lib/libgmp.10.dylib").resolve()
    if not header.is_file() or not gmp.is_file():
        parser.error("the specified GMP headers and dylib are required")

    options = dict(
        polynomial=args.polynomial,
        arm64_prac=args.arm64_prac,
        curve_families=args.curve_families,
        padded_zero_word=args.padded_zero_word,
        canonical_four_limb=args.canonical_four_limb,
        vector_row4=args.vector_row4,
        vector_row5=args.vector_row5,
        vector_row6=args.vector_row6,
        packed_paired4=args.packed_paired4,
        short_point_radix=args.short_point_radix,
        fused_wheel210=args.fused_wheel210,
        repacked_wheel630=args.repacked_wheel630,
        strict_repacked600=args.strict_repacked600,
        short_32k_products=args.short_32k_products,
        cubic_cursor_32k=args.cubic_cursor_32k,
        direct_short_33=args.direct_short_33,
    )
    try:
        build = build_directory(
            **options, padded_point_radix=args.padded_point_radix
        )
    except ValueError as error:
        parser.error(str(error))
    if args.edwards_source:
        build /= "edwards-source"
        options["edwards_source"] = True
    filename = library_name(
        polynomial=args.polynomial, curve_families=args.curve_families
    )
    build.mkdir(parents=True, exist_ok=True)
    sources = source_hashes(**options)
    units = C_SOURCES
    if args.padded_zero_word:
        units = tuple(
            PADDED_RESIDUE_SOURCE if name == "residue.c" else name
            for name in units
        )
    elif args.canonical_four_limb:
        residue_source = (
            SHORT_RESIDUE_SOURCE
            if args.short_point_radix
            else CANONICAL_RESIDUE_SOURCE
        )
        units = tuple(
            residue_source if name == "residue.c" else name for name in units
        )
    point_source = "point.c"
    if args.vector_row6:
        point_source = VECTOR6_POINT_SOURCE
    elif args.vector_row5:
        point_source = VECTOR5_POINT_SOURCE
    elif args.vector_row4:
        point_source = VECTOR_POINT_SOURCE
    if point_source != "point.c":
        units = tuple(
            point_source if name == "point.c" else name for name in units
        )
    if args.packed_paired4:
        curve_source = PACKED_CURVE_SOURCE
        if args.short_point_radix:
            curve_source = SHORT_CURVE_SOURCE
        if args.fused_wheel210:
            curve_source = FUSED_WHEEL210_SOURCE
        if args.repacked_wheel630:
            curve_source = REPACKED_CURVE_SOURCE
            plan_source = (
                STRICT600_PLAN_SOURCE
                if args.strict_repacked600
                else REPACKED_PLAN_SOURCE
            )
            units = tuple(
                plan_source if name == "plan.c" else name for name in units
            )
        units = tuple(
            curve_source if name == "curve.c" else name for name in units
        )
    compiled = [SOURCE / name for name in units]
    if args.edwards_source:
        compiled.append(SOURCE / "edwards_source.c")
    flags = []
    if args.vector_row5 and args.vector_row6:
        flags.append("-DREF_PRAC_VECTOR_ROW5")
    if args.fused_wheel210:
        flags.append("-Dref_curve_action=ref_fused210_curve_action")
    if args.repacked_wheel630:
        flags.append("-Dref_curve_action=ref_repacked630_curve_action")
    if args.short_point_radix:
        flags.extend(("-include", str(SOURCE / SHORT_RADIX_HEADER)))
    if args.arm64_prac:
        flags.append("-DREF_ARM64_PRAC")
        compiled.append(
            SOURCE
            / (
                PADDED_PRAC_SOURCE
                if args.padded_zero_word
                else ARM64_PRAC_SOURCE
            )
        )
    if args.padded_point_radix:
        flags.append("-DREF_PADDED_POINT_RADIX")
    if args.curve_families:
        flags.extend(["-DECM_CURVE_FAMILY", "-I" + str(CURVE_FAMILY_SOURCE)])
        compiled.append(SOURCE / "curve_family_source.c")
        compiled.extend(
            CURVE_FAMILY_SOURCE / name for name in CURVE_FAMILY_UNITS
        )
    if args.polynomial:
        identity = dict(sources)
        if args.padded_point_radix:
            identity["point_radix"] = "padded"
        identifier = hashlib.sha256(
            json.dumps(identity, sort_keys=True).encode()
        ).hexdigest()
        flags.extend(
            ["-DREF_WITH_POLYNOMIAL", f'-DPOLYNOMIAL_BUILD_ID="{identifier}"']
        )
        compiled.append(SOURCE / "wide.c")
        replacements = {}
        if args.short_32k_products:
            flags.append("-DREF_SHORT_32K_PRODUCTS")
            replacements["rns.c"] = (
                DIRECT_SHORT_33_SOURCE
                if args.direct_short_33
                else SHORT_32K_SOURCE
            )
        if args.cubic_cursor_32k:
            flags.append("-DREF_CUBIC_CURSOR_32K")
            replacements["cubic.c"] = CURSOR_32K_SOURCE
        compiled.extend(
            POLYNOMIAL_SOURCE / replacements.get(name, name)
            for name in POLYNOMIAL_NAMES
            if name.endswith(".c")
        )

    # Link the extra first row after the existing native code so that it
    # does not shift the other functions in the text section.
    if args.arm64_prac:
        compiled.append(SOURCE / ARM64_PRAC_FIRST_ROW_SOURCE)
    if args.vector_row4:
        compiled.append(SOURCE / VECTOR_PRAC_SOURCE)
    if args.vector_row5:
        compiled.append(SOURCE / VECTOR5_PRAC_SOURCE)
    if args.vector_row6:
        compiled.append(SOURCE / VECTOR6_PRAC_SOURCE)
    if args.packed_paired4:
        compiled.append(SOURCE / PAIRED_TERM_SOURCE)

    with TemporaryDirectory(dir=build) as directory:
        temporary = Path(directory)
        library = temporary / filename
        if args.repacked_wheel630:
            from .repacked630 import write_header

            table = temporary / REPACKED_TABLE
            with table.open("w") as output:
                write_header(output)
            flags.extend(("-I", str(temporary)))
        if args.strict_repacked600:
            from .repacked630_strict600 import write_header as write_strict600

            strict_table = temporary / STRICT600_TABLE
            with strict_table.open("w") as output:
                write_strict600(output)
        command = [
            args.cc,
            "-std=c11",
            "-O2",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-dynamiclib",
            "-pthread",
            "-Wl,-install_name,@rpath/" + filename,
            "-I" + str(header.parent),
            *flags,
            *map(str, compiled),
            str(gmp),
            "-o",
            str(library),
        ]
        subprocess.run(command, check=True)
        manifest = {
            "abi": 1,
            "polynomial": args.polynomial,
            "arm64_prac": args.arm64_prac,
            "command": command,
            "compiler": subprocess.check_output(
                [args.cc, "--version"], text=True
            ),
            "sources": sources,
            "library_sha256": sha(library),
            "gmp": str(gmp),
            "gmp_sha256": sha(gmp),
            "gmp_header_sha256": sha(header),
            "linkage": subprocess.check_output(
                ["/usr/bin/otool", "-L", library], text=True
            ),
        }
        if args.curve_families:
            manifest["curve_families"] = True
        if args.edwards_source:
            manifest["edwards_source"] = True
        if args.padded_point_radix:
            manifest["padded_point_radix"] = True
        if args.padded_zero_word:
            manifest["padded_zero_word"] = True
        if args.canonical_four_limb:
            manifest["canonical_four_limb"] = True
        if args.vector_row4:
            manifest["vector_row4"] = True
        if args.vector_row5:
            manifest["vector_row5"] = True
        if args.vector_row6:
            manifest["vector_row6"] = True
        if args.packed_paired4:
            manifest["packed_paired4"] = True
        if args.short_point_radix:
            manifest["short_point_radix"] = True
        if args.fused_wheel210:
            manifest["fused_wheel210"] = True
        if args.repacked_wheel630:
            manifest["repacked_wheel630"] = True
            manifest["repacked_table_sha256"] = sha(table)
        if args.strict_repacked600:
            manifest["strict_repacked600"] = True
            manifest["strict600_table_sha256"] = sha(strict_table)
        if args.short_32k_products:
            manifest["short_32k_products"] = True
        if args.cubic_cursor_32k:
            manifest["cubic_cursor_32k"] = True
        if args.direct_short_33:
            manifest["direct_short_33"] = True
        if args.prepared_abi:
            from cffi import FFI

            binding = temporary / BINDING_FILE
            builder = FFI()
            builder.cdef(EDWARDS_CDEF if args.edwards_source else CDEF)
            builder.set_source("_factor_reference_ecm_abi", None)
            # Keep the library path as the build command's only stdout line.
            with redirect_stdout(StringIO()):
                builder.emit_python_code(str(binding))
            manifest["abi_binding"] = {
                "file": BINDING_FILE,
                "sha256": sha(binding),
                "declarations_sha256": (
                    EDWARDS_CDEF_SHA256 if args.edwards_source else CDEF_SHA256
                ),
            }
        if source_hashes(**options) != sources:
            raise RuntimeError("native source changed during the build")
        receipt = temporary / "manifest.json"
        receipt.write_text(json.dumps(manifest, indent=2) + "\n")
        library.replace(build / filename)
        if args.prepared_abi:
            binding.replace(build / BINDING_FILE)
        receipt.replace(build / receipt.name)
    print(build / filename)


if __name__ == "__main__":
    main()
