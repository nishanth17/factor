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
LIBRARY = "libfactor_ecm_reference.dylib"
C_SOURCES = (
    "batch.c",
    "curve.c",
    "plan.c",
    "point.c",
    "residue.c",
    "team.c",
    "transport.c",
)
HEADERS = (
    "curve.h",
    "ecm.h",
    "plan.h",
    "point.h",
    "residue.h",
    "team.h",
    "transport.h",
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_hashes():
    return {name: sha(SOURCE / name) for name in (*C_SOURCES, *HEADERS)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default="/usr/bin/clang")
    parser.add_argument("--gmp-prefix", required=True, type=Path)
    args = parser.parse_args()
    if sys.implementation.name != "pypy" or sys.version_info[:2] != (3, 11):
        parser.error("the native ECM build requires PyPy 3.11")
    header = (args.gmp_prefix / "include/gmp.h").resolve()
    gmp = (args.gmp_prefix / "lib/libgmp.10.dylib").resolve()
    if not header.is_file() or not gmp.is_file():
        parser.error("the specified GMP headers and dylib are required")

    BUILD.mkdir(exist_ok=True)
    sources = source_hashes()
    with TemporaryDirectory(dir=BUILD) as directory:
        temporary = Path(directory)
        library = temporary / LIBRARY
        command = [
            args.cc,
            "-std=c11",
            "-O2",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-dynamiclib",
            "-pthread",
            "-Wl,-install_name,@rpath/" + LIBRARY,
            "-I" + str(header.parent),
            *(str(SOURCE / name) for name in C_SOURCES),
            str(gmp),
            "-o",
            str(library),
        ]
        subprocess.run(command, check=True)
        manifest = {
            "abi": 1,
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
        if source_hashes() != sources:
            raise RuntimeError("native source changed during the build")
        receipt = temporary / "manifest.json"
        receipt.write_text(json.dumps(manifest, indent=2) + "\n")
        library.replace(BUILD / LIBRARY)
        receipt.replace(BUILD / receipt.name)
    print(BUILD / LIBRARY)


if __name__ == "__main__":
    main()
