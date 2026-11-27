"""Build the experimental native ECM library locally against GMP."""

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

SOURCE = Path(__file__).resolve().parent
BUILD = SOURCE / "build"
WIDE_BUILD = BUILD / "polynomial"
LIBRARY = "libfactor_ecm_reference.dylib"
WIDE_LIBRARY = "libfactor_ecm_reference_polynomial.dylib"
# The paired ECM image has its own C source set. A polynomial build
# explicitly adds the F3 arithmetic and its stage-two bridge.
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
F3_SOURCE = SOURCE.parent / "polynomial_native"
F3_NAMES = (
    "api.c",
    "arithmetic.c",
    "continuation.c",
    "cubic.c",
    "f3.h",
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


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_hashes(*, polynomial=False):
    hashes = {name: sha(SOURCE / name) for name in (*C_SOURCES, *HEADERS)}
    if polynomial:
        hashes["wide.c"] = sha(SOURCE / "wide.c")
        hashes.update(
            (f"polynomial_native/{name}", sha(F3_SOURCE / name))
            for name in F3_NAMES
        )
    return hashes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default="/usr/bin/clang")
    parser.add_argument("--gmp-prefix", required=True, type=Path)
    parser.add_argument("--polynomial", action="store_true")
    args = parser.parse_args()
    if sys.implementation.name != "pypy" or sys.version_info[:2] != (3, 11):
        parser.error("the native ECM build requires PyPy 3.11")
    header = (args.gmp_prefix / "include/gmp.h").resolve()
    gmp = (args.gmp_prefix / "lib/libgmp.10.dylib").resolve()
    if not header.is_file() or not gmp.is_file():
        parser.error("the specified GMP headers and dylib are required")

    build = WIDE_BUILD if args.polynomial else BUILD
    library_name = WIDE_LIBRARY if args.polynomial else LIBRARY
    build.mkdir(parents=True, exist_ok=True)
    sources = source_hashes(polynomial=args.polynomial)
    compiled = [SOURCE / name for name in C_SOURCES]
    flags = []
    if args.polynomial:
        identifier = hashlib.sha256(
            json.dumps(sources, sort_keys=True).encode()
        ).hexdigest()
        flags.extend(
            ["-DREF_WITH_POLYNOMIAL", f'-DF3_BUILD_ID="{identifier}"']
        )
        compiled.append(SOURCE / "wide.c")
        compiled.extend(
            F3_SOURCE / name for name in F3_NAMES if name.endswith(".c")
        )

    with TemporaryDirectory(dir=build) as directory:
        temporary = Path(directory)
        library = temporary / library_name
        command = [
            args.cc,
            "-std=c11",
            "-O2",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-dynamiclib",
            "-pthread",
            "-Wl,-install_name,@rpath/" + library_name,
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
        if source_hashes(polynomial=args.polynomial) != sources:
            raise RuntimeError("native source changed during the build")
        receipt = temporary / "manifest.json"
        receipt.write_text(json.dumps(manifest, indent=2) + "\n")
        library.replace(build / library_name)
        receipt.replace(build / receipt.name)
    print(build / library_name)


if __name__ == "__main__":
    main()
