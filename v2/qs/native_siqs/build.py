"""Build the packaged native SIQS recipes with explicit GMP dependencies."""

import argparse
import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path

from .recipes import (
    BUILD_ROOT,
    PACKED_ATOM_BUILD_ROOT,
    build_descriptor,
    build_options,
)

SOURCE = Path(__file__).resolve().parents[1] / "native"
_MACROS = {
    "cached_matrix": "MATRIX_CACHE",
    "carried_medium_roots": "CARRIED_MEDIUM",
    "exact_score_exit": "SCORE_EXIT",
    "hoisted_audit_flag": "HOIST_AUDIT",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_recipe(args, group, scalar):
    """Compile one complete recipe and stamp its sources and dependencies."""
    import cffi

    output = args.output.resolve() / group
    output.mkdir(parents=True, exist_ok=True)
    library = output / "libfactor_siqs.dylib"
    image = args.gmp_prefix / "lib/libgmp.dylib"
    header = args.gmp_prefix / "include/gmp.h"
    if not image.is_file() or not header.is_file():
        raise FileNotFoundError("explicit GMP headers/image are missing")
    options = build_options(
        group, scalar=scalar, packed_atoms=args.packed_atoms
    )
    neon = not scalar
    flags = [
        "-std=c11",
        "-O3",
        "-Wall",
        "-Wextra",
        "-Werror",
        "-pthread",
        "-gline-tables-only",
        "-fno-omit-frame-pointer",
        "-DNQS_NEON=" + str(int(neon)),
        "-DMATRIX_NEON=" + str(int(neon)),
    ]
    for name, value in options.items():
        macro = _MACROS.get(name, name.upper())
        flags.append("-DNQS_" + macro + "=" + str(int(value)))
    flags.append("-I" + str(header.parent))
    if args.sdk:
        flags += ["--no-default-config", "-isysroot", args.sdk]
    if scalar:
        flags += ["-fno-vectorize", "-fno-slp-vectorize"]
    paths = sorted((SOURCE / "siqs").glob("*.c"))
    lanczos = SOURCE / "siqs/lanczos"
    solver_identity = None
    if options["matrix_lanczos"]:
        paths += sorted(lanczos.glob("*.c"))
        solver_identity = hashlib.sha256(
            "".join(
                p.name + ":" + sha(p) + "\n"
                for p in sorted(lanczos.iterdir())
                if p.suffix in (".c", ".h")
            ).encode()
        ).hexdigest()
        flags += ['-DFACTOR_LANCZOS_SOURCE="' + solver_identity + '"']
    # The shared exact GF(2) implementation remains the dense fallback.
    paths.append(SOURCE / "matrix.c")
    command = [args.cc, *flags, "-dynamiclib", *map(str, paths), str(image)]
    command += ["-o", str(library)]
    result = subprocess.run(command, capture_output=True, text=True)
    (output / "build.stdout").write_text(result.stdout)
    (output / "build.stderr").write_text(result.stderr)
    result.check_returncode()
    tracked = paths + sorted((SOURCE / "siqs").glob("*.h"))
    tracked.append(SOURCE / "matrix.h")
    if options["matrix_lanczos"]:
        tracked += sorted(lanczos.glob("*.h"))

    declarations = "\n".join(
        line
        for line in (SOURCE / "siqs/siqs.h").read_text().splitlines()
        if not line.startswith("#")
    )
    builder = cffi.FFI()
    builder.cdef(declarations)
    builder.set_source("_factor_siqs_abi", None)
    binding_path = output / "_factor_siqs_abi.abi"
    builder.emit_python_code(str(binding_path))
    manifest = dict(
        abi=1,
        neon=neon,
        **options,
        lanczos_source=solver_identity,
        abi_binding=dict(
            file=binding_path.name,
            sha256=sha(binding_path),
            cffi=cffi.__version__,
        ),
        command=command,
        source={str(p.relative_to(SOURCE)): sha(p) for p in tracked},
        build_adapter_sha256=sha(SOURCE / "siqs_build.py"),
        build_driver_sha256=sha(Path(__file__)),
        recipes_sha256=sha(Path(__file__).with_name("recipes.py")),
        selected_recipe=build_descriptor(
            group, scalar=scalar, packed_atoms=args.packed_atoms
        ),
        dependency=dict(
            image=str(image.resolve()),
            image_sha256=sha(image),
            header_sha256=sha(header),
        ),
        library_sha256=sha(library),
        compiler=subprocess.check_output([args.cc, "--version"], text=True),
        linkage=subprocess.check_output(
            ["/usr/bin/otool", "-L", str(library)], text=True
        ),
    )
    temporary = output / "manifest.json.tmp"
    temporary.write_text(json.dumps(manifest, indent=2) + "\n")
    temporary.replace(output / "manifest.json")
    return dict(
        recipe=group,
        scalar=scalar,
        directory=str(output),
        library_sha256=manifest["library_sha256"],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmp-prefix", type=Path, required=True)
    parser.add_argument("--cc", default="/opt/homebrew/opt/llvm/bin/clang")
    parser.add_argument(
        "--sdk",
        default="/Library/Developer/CommandLineTools/SDKs/MacOSX15.5.sdk",
    )
    parser.add_argument("--output", type=Path)
    parser.add_argument(
        "--recipe",
        choices=("all", "short", "numeric", "larger"),
        default="all",
    )
    parser.add_argument("--scalar", action="store_true")
    parser.add_argument(
        "--packed-atoms",
        action="store_true",
        help="build the larger recipe with packed native relation storage",
    )
    args = parser.parse_args()
    if sys.implementation.name != "pypy" or sys.version_info[:2] != (3, 11):
        parser.error("native SIQS requires PyPy Python 3.11")
    if sys.platform != "darwin":
        parser.error("the packaged native SIQS build is admitted on macOS")
    if args.output is None:
        args.output = (
            PACKED_ATOM_BUILD_ROOT if args.packed_atoms else BUILD_ROOT
        )
    scalar = args.scalar or platform.machine() != "arm64"
    groups = (
        ("short", "numeric", "larger")
        if args.recipe == "all"
        else (args.recipe,)
    )
    for group in groups:
        try:
            result = build_recipe(args, group, scalar)
        except (OSError, subprocess.CalledProcessError) as error:
            parser.error("native SIQS recipe build failed: " + str(error))
        print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
