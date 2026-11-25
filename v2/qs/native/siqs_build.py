"""Explicit build of the separate pthread/GMP SIQS backend."""

import argparse
import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default="/usr/bin/clang")
    parser.add_argument("--sdk")
    parser.add_argument("--gmp-prefix", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--scalar", action="store_true")
    parser.add_argument("--cached-matrix", action="store_true")
    parser.add_argument("--matrix-fuse2", action="store_true")
    parser.add_argument("--matrix-d1", action="store_true")
    parser.add_argument("--d1-table4", action="store_true")
    parser.add_argument("--d1-table8", action="store_true")
    parser.add_argument("--abi-binding", action="store_true")
    parser.add_argument("--wide-sparse-scan", action="store_true")
    parser.add_argument("--report-resieve", action="store_true")
    parser.add_argument("--report-inverse", action="store_true")
    parser.add_argument("--batched-resieve", action="store_true")
    parser.add_argument("--compact-query", action="store_true")
    parser.add_argument("--medium-gray-vector", action="store_true")
    parser.add_argument("--quad-report-queries", action="store_true")
    parser.add_argument("--large-recovery-queue", action="store_true")
    parser.add_argument("--short-cycle-factors", action="store_true")
    parser.add_argument("--compact-atom-storage", action="store_true")
    parser.add_argument("--dlp-base2-reject", action="store_true")
    parser.add_argument("--small-split-sink", action="store_true")
    parser.add_argument("--medium-split-sink", action="store_true")
    parser.add_argument("--small-credit", type=int, default=0)
    parser.add_argument("--small-inverse", action="store_true")
    parser.add_argument(
        "--presieve-period6", type=int, choices=(0, 48, 192), default=0
    )
    parser.add_argument(
        "--presieve-power16", type=int, choices=(0, 48, 192), default=0
    )
    parser.add_argument("--word-roots", action="store_true")
    parser.add_argument("--active-gray-rows", action="store_true")
    parser.add_argument("--wide-word-roots", action="store_true")
    parser.add_argument("--wide-direct", action="store_true")
    parser.add_argument("--branchfree-hits", action="store_true")
    parser.add_argument("--group-hit-filter", action="store_true")
    parser.add_argument("--carried-medium-roots", action="store_true")
    parser.add_argument("--exact-score-exit", action="store_true")
    parser.add_argument("--packed-hit-count", action="store_true")
    parser.add_argument("--hoisted-audit-flag", action="store_true")
    parser.add_argument("--a-pool-size", type=int, default=0)
    parser.add_argument("--euclid-inverse", action="store_true")
    parser.add_argument("--sparse-hit-compare", action="store_true")
    parser.add_argument("--bounded-wide-hits", action="store_true")
    parser.add_argument("--full-first-hits", action="store_true")
    parser.add_argument("--nb1-full-first", action="store_true")
    parser.add_argument("--unroll-root-quarters", action="store_true")
    parser.add_argument("--preparation-timings", action="store_true")
    parser.add_argument("--recovery-timings", action="store_true")
    parser.add_argument("--capture-cofactors", action="store_true")
    parser.add_argument("--word-ecm", action="store_true")
    parser.add_argument("--generated-word-ecm", action="store_true")
    parser.add_argument("--generated-full-word", action="store_true")
    parser.add_argument("--generated-word-ladder", action="store_true")
    parser.add_argument("--generated-shared-babies", action="store_true")
    parser.add_argument("--generated-cross-products", action="store_true")
    parser.add_argument("--generated-compact-plan", action="store_true")
    parser.add_argument("--generated-fixed-setup", action="store_true")
    parser.add_argument(
        "--generated-setup-certificates", type=int, choices=(8, 32), default=32
    )
    parser.add_argument("--generated-word-curves", type=int, default=8)
    args = parser.parse_args()
    if args.matrix_fuse2 and not args.cached_matrix:
        parser.error("--matrix-fuse2 requires --cached-matrix")
    if args.wide_sparse_scan and (
        args.scalar or platform.machine() != "arm64"
    ):
        parser.error("--wide-sparse-scan requires an ARM NEON build")
    if args.presieve_period6 and args.presieve_power16:
        parser.error("select one of --presieve-period6 or --presieve-power16")
    if args.compact_query and not (
        args.batched_resieve and args.report_resieve
    ):
        parser.error(
            "--compact-query requires --report-resieve --batched-resieve"
        )
    if (args.medium_gray_vector or args.quad_report_queries) and (
        args.scalar or platform.machine() != "arm64"
    ):
        parser.error("vector root/report options require an ARM NEON build")
    if args.quad_report_queries and not (
        args.report_resieve
        and args.report_inverse
        and args.batched_resieve
        and args.compact_query
    ):
        parser.error(
            "--quad-report-queries requires --report-resieve "
            "--report-inverse --batched-resieve --compact-query"
        )
    if args.word_ecm and args.generated_word_ecm:
        parser.error("select one word ECM implementation")
    if args.generated_word_ladder and not args.generated_word_ecm:
        parser.error("--generated-word-ladder requires --generated-word-ecm")
    if (
        args.generated_full_word
        or args.generated_shared_babies
        or args.generated_cross_products
        or args.generated_compact_plan
        or args.generated_fixed_setup
    ) and not args.generated_word_ecm:
        parser.error("generated cofactor options require --generated-word-ecm")
    if (
        args.generated_setup_certificates != 32
        and not args.generated_fixed_setup
    ):
        parser.error(
            "--generated-setup-certificates requires --generated-fixed-setup"
        )
    if not 1 <= args.generated_word_curves <= 32:
        parser.error("--generated-word-curves must be in 1..32")
    if args.generated_word_ecm and args.capture_cofactors:
        parser.error("--capture-cofactors records rho; select no word ECM")
    if args.word_ecm and args.capture_cofactors:
        parser.error(
            "--capture-cofactors records rho; use it without --word-ecm"
        )
    if not 0 <= args.small_credit <= 255:
        parser.error("--small-credit must be an integer in 0..255")
    if args.a_pool_size != 0 and not 128 <= args.a_pool_size <= 4096:
        parser.error("--a-pool-size must be zero or an integer in 128..4096")
    if args.wide_word_roots and not args.word_roots:
        parser.error("--wide-word-roots requires --word-roots")
    if args.sparse_hit_compare and not args.group_hit_filter:
        parser.error("--sparse-hit-compare requires --group-hit-filter")
    if args.bounded_wide_hits and not args.wide_direct:
        parser.error("--bounded-wide-hits requires --wide-direct")
    if args.full_first_hits and not args.bounded_wide_hits:
        parser.error("--full-first-hits requires --bounded-wide-hits")
    if args.nb1_full_first and (
        not args.wide_direct or args.scalar or platform.machine() != "arm64"
    ):
        parser.error(
            "--nb1-full-first requires --wide-direct and an ARM NEON build"
        )
    if args.d1_table4 and not args.matrix_d1:
        parser.error("--d1-table4 requires --matrix-d1")
    if args.d1_table8 and not args.matrix_d1:
        parser.error("--d1-table8 requires --matrix-d1")
    if args.d1_table4 and args.d1_table8:
        parser.error("--d1-table4 and --d1-table8 are mutually exclusive")
    if sys.implementation.name != "pypy" or sys.version_info[:2] != (3, 11):
        raise RuntimeError("native SIQS requires PyPy Python 3.11")
    source = Path(__file__).resolve().parent
    output = args.output or source / "build" / "siqs"
    output.mkdir(parents=True, exist_ok=True)
    library = output / "libfactor_siqs.dylib"
    image = args.gmp_prefix / "lib/libgmp.dylib"
    header = args.gmp_prefix / "include/gmp.h"
    if not image.is_file() or not header.is_file():
        raise FileNotFoundError("explicit GMP headers/image are missing")
    neon = platform.machine() == "arm64" and not args.scalar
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
        "-DB5M_NEON=" + str(int(neon)),
        "-DNQS_WIDE_SPARSE_SCAN=" + str(int(args.wide_sparse_scan)),
        "-DNQS_MATRIX_CACHE=" + str(int(args.cached_matrix)),
        "-DNQS_MATRIX_FUSE2=" + str(int(args.matrix_fuse2)),
        "-DNQS_MATRIX_D1=" + str(int(args.matrix_d1)),
        "-DNQS_D1_TABLE4=" + str(int(args.d1_table4)),
        "-DNQS_D1_TABLE8=" + str(int(args.d1_table8)),
        "-DNQS_REPORT_RESIEVE=" + str(int(args.report_resieve)),
        "-DNQS_REPORT_INVERSE=" + str(int(args.report_inverse)),
        "-DNQS_BATCHED_RESIEVE=" + str(int(args.batched_resieve)),
        "-DNQS_COMPACT_QUERY=" + str(int(args.compact_query)),
        "-DNQS_MEDIUM_GRAY_VECTOR=" + str(int(args.medium_gray_vector)),
        "-DNQS_QUAD_REPORT_QUERIES=" + str(int(args.quad_report_queries)),
        "-DNQS_LARGE_RECOVERY_QUEUE=" + str(int(args.large_recovery_queue)),
        "-DNQS_SHORT_CYCLE_FACTORS=" + str(int(args.short_cycle_factors)),
        "-DNQS_COMPACT_ATOM_STORAGE=" + str(int(args.compact_atom_storage)),
        "-DNQS_DLP_BASE2_REJECT=" + str(int(args.dlp_base2_reject)),
        "-DNQS_SMALL_SPLIT_SINK=" + str(int(args.small_split_sink)),
        "-DNQS_MEDIUM_SPLIT_SINK=" + str(int(args.medium_split_sink)),
        "-DNQS_SMALL_CREDIT=" + str(args.small_credit),
        "-DNQS_SMALL_INVERSE=" + str(int(args.small_inverse)),
        "-DNQS_PRESIEVE_PERIOD6=" + str(args.presieve_period6),
        "-DNQS_PRESIEVE_POWER16=" + str(args.presieve_power16),
        "-DNQS_WORD_ROOTS=" + str(int(args.word_roots)),
        "-DNQS_ACTIVE_GRAY_ROWS=" + str(int(args.active_gray_rows)),
        "-DNQS_WIDE_WORD_ROOTS=" + str(int(args.wide_word_roots)),
        "-DNQS_WIDE_DIRECT=" + str(int(args.wide_direct)),
        "-DNQS_BRANCHFREE_HITS=" + str(int(args.branchfree_hits)),
        "-DNQS_GROUP_HIT_FILTER=" + str(int(args.group_hit_filter)),
        "-DNQS_CARRIED_MEDIUM=" + str(int(args.carried_medium_roots)),
        "-DNQS_SCORE_EXIT=" + str(int(args.exact_score_exit)),
        "-DNQS_PACKED_HIT_COUNT=" + str(int(args.packed_hit_count)),
        "-DNQS_HOIST_AUDIT=" + str(int(args.hoisted_audit_flag)),
        "-DNQS_A_POOL_SIZE=" + str(args.a_pool_size),
        "-DNQS_EUCLID_INVERSE=" + str(int(args.euclid_inverse)),
        "-DNQS_SPARSE_HIT_COMPARE=" + str(int(args.sparse_hit_compare)),
        "-DNQS_BOUNDED_WIDE_HITS=" + str(int(args.bounded_wide_hits)),
        "-DNQS_FULL_FIRST_HITS=" + str(int(args.full_first_hits)),
        "-DNQS_NB1_FULL_FIRST=" + str(int(args.nb1_full_first)),
        "-DNQS_UNROLL_ROOT_QUARTERS=" + str(int(args.unroll_root_quarters)),
        "-DNQS_PREPARATION_TIMINGS=" + str(int(args.preparation_timings)),
        "-DNQS_RECOVERY_TIMINGS=" + str(int(args.recovery_timings)),
        "-DNQS_CAPTURE_COFACTORS=" + str(int(args.capture_cofactors)),
        "-DNQS_WORD_ECM=" + str(int(args.word_ecm)),
        "-DNQS_GENERATED_WORD_ECM=" + str(int(args.generated_word_ecm)),
        "-DNQS_GENERATED_FULL_WORD=" + str(int(args.generated_full_word)),
        "-DNQS_GENERATED_WORD_LADDER=" + str(int(args.generated_word_ladder)),
        "-DNQS_GENERATED_SHARED_BABIES="
        + str(int(args.generated_shared_babies)),
        "-DNQS_GENERATED_CROSS_PRODUCTS="
        + str(int(args.generated_cross_products)),
        "-DNQS_GENERATED_COMPACT_PLAN="
        + str(int(args.generated_compact_plan)),
        "-DNQS_GENERATED_FIXED_SETUP=" + str(int(args.generated_fixed_setup)),
        "-DNQS_GENERATED_SETUP_CERTIFICATES="
        + str(args.generated_setup_certificates),
        "-DNQS_GENERATED_WORD_CURVES=" + str(args.generated_word_curves),
        "-I" + str(header.parent),
    ]
    if args.sdk:
        flags += ["--no-default-config", "-isysroot", args.sdk]
    if args.scalar:
        flags += ["-fno-vectorize", "-fno-slp-vectorize"]
    paths = sorted((source / "siqs").glob("*.c"))
    lanczos = source / "siqs/lanczos"
    solver_sources = []
    if args.matrix_d1:
        solver_sources = sorted(lanczos.glob("*.c"))
        paths += solver_sources
        solver_identity = hashlib.sha256(
            "".join(
                p.name + ":" + sha(p) + "\n"
                for p in sorted(lanczos.iterdir())
                if p.suffix in (".c", ".h")
            ).encode()
        ).hexdigest()
        flags += ['-DFACTOR_D1_SOURCE="' + solver_identity + '"']
    # Retain the shared exact GF(2) kernel as the control and fallback. Both
    # native variants avoid Python relation objects and action scheduling.
    paths.append(source / "matrix.c")
    command = [args.cc, *flags, "-dynamiclib", *map(str, paths), str(image)]
    command += ["-o", str(library)]
    result = subprocess.run(command, capture_output=True, text=True)
    (output / "build.stdout").write_text(result.stdout)
    (output / "build.stderr").write_text(result.stderr)
    result.check_returncode()
    tracked = paths + sorted((source / "siqs").glob("*.h"))
    tracked.append(source / "matrix.h")
    if args.matrix_d1:
        tracked += sorted(lanczos.glob("*.h"))
    binding = None
    if args.abi_binding:
        import cffi

        declarations = "\n".join(
            line
            for line in (source / "siqs/siqs.h").read_text().splitlines()
            if not line.startswith("#")
        )
        builder = cffi.FFI()
        builder.cdef(declarations)
        builder.set_source("_factor_siqs_abi", None)
        binding_path = output / "_factor_siqs_abi.abi"
        builder.emit_python_code(str(binding_path))
        binding = dict(
            file=binding_path.name,
            sha256=sha(binding_path),
            cffi=cffi.__version__,
        )
    manifest = dict(
        abi=1,
        neon=neon,
        cached_matrix=args.cached_matrix,
        matrix_fuse2=args.matrix_fuse2,
        matrix_d1=args.matrix_d1,
        d1_table4=args.d1_table4,
        d1_table8=args.d1_table8,
        d1_source=solver_identity if solver_sources else None,
        abi_binding=binding,
        report_resieve=args.report_resieve,
        report_inverse=args.report_inverse,
        batched_resieve=args.batched_resieve,
        compact_query=args.compact_query,
        medium_gray_vector=args.medium_gray_vector,
        quad_report_queries=args.quad_report_queries,
        large_recovery_queue=args.large_recovery_queue,
        short_cycle_factors=args.short_cycle_factors,
        compact_atom_storage=args.compact_atom_storage,
        dlp_base2_reject=args.dlp_base2_reject,
        small_split_sink=args.small_split_sink,
        medium_split_sink=args.medium_split_sink,
        wide_sparse_scan=args.wide_sparse_scan,
        nb1_full_first=args.nb1_full_first,
        small_credit=args.small_credit,
        small_inverse=args.small_inverse,
        presieve_period6=args.presieve_period6,
        presieve_power16=args.presieve_power16,
        word_roots=args.word_roots,
        active_gray_rows=args.active_gray_rows,
        wide_word_roots=args.wide_word_roots,
        wide_direct=args.wide_direct,
        branchfree_hits=args.branchfree_hits,
        group_hit_filter=args.group_hit_filter,
        carried_medium_roots=args.carried_medium_roots,
        exact_score_exit=args.exact_score_exit,
        packed_hit_count=args.packed_hit_count,
        hoisted_audit_flag=args.hoisted_audit_flag,
        a_pool_size=args.a_pool_size,
        euclid_inverse=args.euclid_inverse,
        sparse_hit_compare=args.sparse_hit_compare,
        bounded_wide_hits=args.bounded_wide_hits,
        full_first_hits=args.full_first_hits,
        unroll_root_quarters=args.unroll_root_quarters,
        preparation_timings=args.preparation_timings,
        recovery_timings=args.recovery_timings,
        capture_cofactors=args.capture_cofactors,
        word_ecm=args.word_ecm,
        generated_word_ecm=args.generated_word_ecm,
        generated_full_word=args.generated_full_word,
        generated_word_ladder=args.generated_word_ladder,
        generated_shared_babies=args.generated_shared_babies,
        generated_cross_products=args.generated_cross_products,
        generated_compact_plan=args.generated_compact_plan,
        generated_fixed_setup=args.generated_fixed_setup,
        generated_setup_certificates=args.generated_setup_certificates,
        generated_word_curves=args.generated_word_curves,
        a_pool_fallback="legacy-two-prime",
        command=command,
        source={str(p.relative_to(source)): sha(p) for p in tracked},
        build_adapter_sha256=sha(Path(__file__)),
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
    (output / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n"
    )
    print(json.dumps(dict(abi=1, neon=neon, library=str(library))))


if __name__ == "__main__":
    main()
