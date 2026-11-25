"""Build the packaged native SIQS recipes with explicit GMP dependencies."""

import argparse
import json
import os
import platform
import subprocess
import sys
from pathlib import Path

from .recipes import BUILD_ROOT, build_descriptor, build_options


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmp-prefix", type=Path, required=True)
    parser.add_argument("--cc", default="/opt/homebrew/opt/llvm/bin/clang")
    parser.add_argument(
        "--sdk",
        default="/Library/Developer/CommandLineTools/SDKs/MacOSX15.5.sdk",
    )
    parser.add_argument("--output", type=Path, default=BUILD_ROOT)
    parser.add_argument(
        "--recipe",
        choices=("all", "short", "numeric", "larger"),
        default="all",
    )
    parser.add_argument("--scalar", action="store_true")
    args = parser.parse_args()
    if sys.implementation.name != "pypy" or sys.version_info[:2] != (3, 11):
        parser.error("native SIQS requires PyPy Python 3.11")
    if sys.platform != "darwin":
        parser.error("the packaged native SIQS build is admitted on macOS")
    scalar = args.scalar or platform.machine() != "arm64"
    groups = (
        ("short", "numeric", "larger")
        if args.recipe == "all"
        else (args.recipe,)
    )
    repo = Path(__file__).resolve().parents[2]
    for group in groups:
        directory = args.output.resolve() / group
        command = [
            sys.executable,
            "-B",
            "-m",
            "v2.qs.native.siqs_build",
            "--gmp-prefix",
            str(args.gmp_prefix.resolve()),
            "--cc",
            args.cc,
            "--sdk",
            args.sdk,
            "--output",
            str(directory),
            "--abi-binding",
        ]
        if scalar:
            command.append("--scalar")
        for name, value in build_options(group, scalar=scalar).items():
            if type(value) is bool:
                if value:
                    command.append("--" + name.replace("_", "-"))
            else:
                command.extend(("--" + name.replace("_", "-"), str(value)))
        result = subprocess.run(
            command,
            cwd=repo,
            env=dict(
                os.environ, PYTHONPATH=str(repo), PYTHONDONTWRITEBYTECODE="1"
            ),
            capture_output=True,
            text=True,
        )
        if result.returncode:
            print(result.stdout, end="", file=sys.stderr)
            print(result.stderr, end="", file=sys.stderr)
            parser.error("native SIQS recipe build failed: " + group)
        path = directory / "manifest.json"
        data = json.loads(path.read_text())
        data["selected_recipe"] = build_descriptor(group, scalar=scalar)
        temporary = directory / "manifest.json.tmp"
        temporary.write_text(json.dumps(data, indent=2) + "\n")
        temporary.replace(path)
        print(
            json.dumps(
                dict(
                    recipe=group,
                    scalar=scalar,
                    directory=str(directory),
                    library_sha256=data["library_sha256"],
                )
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
