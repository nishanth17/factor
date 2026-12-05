# Where things stand — paused 5 December 2026

Read-only inventory against mainline `d0a4296e`; no builds, tests or timings
were run for this note. Mainline was clean. **Native SIQS and opt-in B4c are
already merged.** Do not restart their shipping campaigns or blindly merge
their donor branches. The following are recorded results, not fresh validation.

## Usable engines and the latest comparisons

**Best shipped QS:** current `master`, selected B5a lineage
`f6b830177a765191a3890efcce23567bab134ef5` (SOURCE1667). Explicit integration
QA is `0f5f5f56` (1,953 tests, 30 optional skips); automatic-admission QA is
`361cf888` (1,975/30). Combined B4c integration at `be90838e`, published in
`ea4abb4f`, passed 2,297 tests/41 optional skips, 36 primary native builds,
UBSan arithmetic, lint and 329 benchmark imports. These are distinct checkpoints.
Select `pypy3.11 -m v2.factor N --method native-siqs --seconds 60`, or
`v2.factor.factorize_native_siqs`. Build instructions and exact recipes are in
the [current guide](/Users/nishanthmohan/code/factor/v2/qs/native_siqs/README.md)
and versioned `v2/qs/native_siqs/recipes.py` / `parameters.py`.
Selected recipes use ten pthreads; 60/70 use cached elimination, 80/90 native
block Lanczos. Packaged sizes are exactly 60/70/80/90 digits. Fresh eligible
automatic SIQS calls use checked native builds; unsupported/custom/checkpoint
routes retain Python. Native collection itself cannot resume.

**Latest retained matched YAFU panel:** study1668, source `f6b83017`
(24 November commit; reported in 25 November delivery; concise findings do
not give a separate run date). Factor used ten pthreads; pinned YAFU-derived
pure-SIQS binary `2df086d` was invoked with `-threads 10 -seed 104729`.
Three interleaved brackets per exposed input, cold complete processes, AC power:

| Input | Factor / YAFU seconds, geometric means | YAFU / Factor |
|---|---:|---:|
| 60 | 0.227301 / 0.544223 | 2.394 |
| 70 A | 1.079730 / 1.408560 | 1.305 |
| 70 B | 1.146398 / 1.507512 | 1.315 |
| 80 | 7.786428 / 8.559691 | 1.099 |

These are historical training-input results, with material startup/A/A variation,
not current-wrapper or held-out population claims. No current matched 90/100
result was established. The separate 25 November shipping checks were
0.574/1.160/7.086/55.598 seconds at 60/70/80/90, one input each, battery power,
without a reference arm: **do not splice those into the matched table**.
See [1668 findings](/Users/nishanthmohan/Documents/code/factor-b5a-native/v2/audit/b5a/native_rebuild_20261119/DLP_PUBLIC_COMPLETE_1668_FINDINGS.md)
and [shipping handoff](/Users/nishanthmohan/Documents/code/factor-b5a-integration/v2/audit/b5a/shipping_20261125/DELIVERY_HANDOFF.md).

**ECM:** B4a's whole-native classical scalar/pthread route and scoped automatic
activation are merged; Python fallback remains. B4c stopped at `1aae4c61`:
native Montgomery/ARM64 arithmetic, PRAC, paired/polynomial continuations,
curve sources, ordered teams, recovery and image-bound resume implemented.
The square-13 package at `19a79fd5` closes a retained same-start split gap;
selected complete-call witnesses were 0.576 s versus 0.668 s GMP-ECM and
7.046 s cubic+SIQS, not a general speedup. CPU and native/PyPy heap analyses
exist. The copied-manifest QA failure was repaired in `be90838e`; B4c was
merged/published in `ea4abb4f`, remains **explicit opt-in**, and its original
worktree is removed. Open: policy/descendant handoffs, broader confirmation,
and profile-supported headroom. Resume from [integration/recipe handoff](/Users/nishanthmohan/code/factor/v2/audit/b4c-review/INTEGRATION.md)
and [B4c-a](/Users/nishanthmohan/code/factor/v2/ROADMAP.md#b4c-a--policy-handoff-and-optimization),
not the old rebuild goal. Local audit links may be unavailable on a new machine.

## Worktree inventory

Every registered worktree was inspected. Paths below are relative to
**D = `/Users/nishanthmohan/Documents/code/`**, except mainline's full path.
Branches have prefix **`codex/`**, except `master`. `Y` means HEAD is an
ancestor of mainline; `N` means not (selective transfers can still be shipped).
Dirty paths are relative to that worktree; all unlisted trees are clean.

| Path under D | Branch | HEAD | In main? / contents / dirty state |
|---|---|---|---|
| `/Users/nishanthmohan/code/factor` | master | d0a4296e | Y; shipped engines/current docs; clean |
| factor-a7a-qs-workers | a7a-current-qs-workers | 97d782b0 | N; historical Python-worker flags |
| factor-a7a-regime-tuning | a7a-regime-tuning | 3de9817e | Y; selected worker integration |
| factor-a8-d1-lanczos | a8-d1-lanczos | 00ea8008 | N; native solver; dirty `v2/ROADMAP.md`, `v2/benchmarks/a8_d1/README.md` |
| factor-b15a-gap-audit | b15a-gap-audit | 696dba57 | N; research/owner-routing ledger |
| factor-b4b-headroom-roadmap-20261113 | b4b-headroom-roadmap-20261113 | 0bf2c3e0 | Y; B4a closeout; dirty `v2/ROADMAP.md` |
| factor-b5a-integration | integrate-b5a | 1d3c9cd9 | Y; selective QS delivery |
| factor-b5a-native | b5a-native-qs | f6b83017 | N; shipped-source donor; dirty set B below |
| factor-c10a01-roadmap-mainline | integrate-c10a01-roadmap | 0076e256 | Y; reconciliation docs |
| factor-ecm-layout | ecm-layout-policy | bf243dba | Y; ECM layout refactor |
| factor-ecm-readable-tables | ecm-readable-tables | 8bea66ae | N; narrow decode experiment |
| factor-ecm-ready-start | ecm-ready-start | 279a3f2a | N; native/process startup prototype; dirty set R |
| factor-f2-curve-packages | f2-curve-packages | be3dfc00 | N; native curve/adapter donor |
| factor-f3-polynomial-stage2 | f3-polynomial-stage2 | 827f30d5 | N; native polynomial/SIMD donor; dirty `v2/ROADMAP.md`, `v2/benchmarks/f3/PORT_SCOPE.md` |
| factor-h2-overhead-search-policy-20261106 | h2-overhead-search-policy-20261106 | 9e5d134a | Y; H2/search-policy plan |
| factor-h3-child-cpu-accounting | h3-child-cpu-accounting | 98bf836f | Y; CPU accounting repair |
| factor-h3-resource-limits | h3-resource-limits | e3c371e2 | Y; root resource-limit implementation |
| factor-h3-resource-limits-roadmap-20261108 | h3-resource-limits-roadmap-20261108 | 40d2367f | Y; historical plan; dirty set P |
| factor-native-boundary-audit-20261111 | native-boundary-audit-20261111 | c3a286c9 | N; boundary-closeout documentation |
| factor-native-opportunity-roadmap-20261109 | native-opportunity-roadmap-20261109 | 35fe04a4 | N; earlier native/thread scope docs |
| factor-native-profile-tuning-roadmap-20261110 | native-profile-tuning-roadmap-20261110 | 8fc233bc | N; profiling requirements |
| factor-neutral-adoption-docs | neutral-adoption-docs | 23b71fa7 | Y; documentation wording |
| factor-policy-delivery-gates-20261107 | policy-delivery-gates-20261107 | 9e5d134a | Y; policy plan; dirty set P |
| factor-qs-auto-native | qs-auto-native | 8fa28adc | Y; automatic native SIQS admission |
| factor-readme-cleanup | readme-cleanup | 8034bae4 | Y; guide cleanup |
| factor-regime-defaults | ecm-regime-defaults | 449af608 | N; December root-defaults study; defaults retained |
| factor-roadmap-cleanup | roadmap-cleanup | 24ff153d | Y; roadmap organization |
| factor-roadmap-cleanup-20261104 | roadmap-cleanup-20261104 | 963d9cd8 | Y; historical delivery reconciliation |
| factor-roadmap-in-progress-20261106 | roadmap-in-progress-20261106 | bf243dba | Y; state docs; dirty `v2/ROADMAP.md`, `v2/STATUS.md` |
| factor-roadmap-scope-cleanup-20261109 | roadmap-scope-cleanup-20261109 | 24dc07f4 | Y; historical scope update |
| factor-study-publication-cleanup | study-publication-cleanup | 41997da5 | Y; retention/publication docs |

**B:** modified `v2/ROADMAP.md`, `v2/STATUS.md`,
`v2/benchmarks/qs/b5a/{NATIVE_REMAINING_TUNING_PLAN,POST_INTEGRATION_TUNING_PLAN}.md`;
untracked sibling `SIMD_CLOSEOUT_PLAN.md`.
**R:** modified `v2/benchmarks/ecm/ready_first.py`; untracked sibling
`ready_first_analysis.py` and `v2/tests/test_ecm_ready_benchmark.py`.
**P:** modified `v2/{POLICY,ROADMAP,STATUS}.md`. Preserve all of these.
No worktree registrations were locked/prunable in the inspected listing.

All local branch HEADs were inspected, including branches without worktrees.
Merged branch-only anchors include B4a `82462173`, B4c `1aae4c61`/review
`98677be0`/publication `ea4abb4f`, and the descriptive-docs branches.
Unmerged branch-only history consists of the ten `codex/c10a07-*` branches
and two `ecm-ready-start-{before-h3-20261108,pre-rebase-20261106}` backups.
These are preserved history, not evidence of active execution; do not bulk-merge.
Latest commit/doc inspections found no separate fresh delivery there.

## Paused streams and resume entry points

- **F2:** native curves/checked state adapter delivered; selected sources consumed
  by B4c, broader donor comparisons remain partial. Start with
  [adapter handoff](/Users/nishanthmohan/Documents/code/factor-f2-curve-packages/v2/audit/f2/adapter_20261114/F2_F3_ADAPTER_HANDOFF.md)
  and mainline `v2/audit/b4c-review/F2_F3_PORT_INVENTORY.md`; resume only a named remaining mechanism.
- **F3:** native continuation/options/SIMD delivered and consumed by B4c;
  broader donor crossover/recipe acceptance is separate. Start with
  [native handoff](/Users/nishanthmohan/Documents/code/factor-f3-polynomial-stage2/v2/audit/f3/native-port-20261113/NATIVE_PORT_HANDOFF.md)
  and its `NEXT_TUNING_PLAN.md`, repriced against current B4c.
- **B12/F4:** ready-first/native process prototype unmerged, dirty benchmark work
  retained. Start at its `v2/audit/ecm_ready_start/{PORT_SCOPE.md,native_20261113/}`
  and current `v2/benchmarks/ecm/ready_first.py`; earlier HANDOFF is historical.
  Resume only if process-startup benefit remains useful beside native pthreads.
- **A8/D1:** full native implementation and bounded one-matrix feasibility done;
  no production adoption/crossover established. Start with
  [native delivery](/Users/nishanthmohan/Documents/code/factor-a8-d1-lanczos/v2/audit/a8_d1/native_implementation_20261113/NATIVE_PORT_IMPLEMENTATION_HANDOFF.md)
  and sibling `NEXT_TUNING_PLAN.md`; needs genuine current matrices/useful extraction comparisons.
- **B15a:** research complete, branch unmerged; conclusions routed to owners,
  not all ideas implemented. Start with
  [delivery](/Users/nishanthmohan/Documents/code/factor-b15a-gap-audit/v2/audit/b15a_cross_implementation/DELIVERY.md);
  reconcile individual ledger rows with delivered native code before resuming.

## Remaining decisions, ranked for resumption

1. **Integrated coverage/allocation (B4c-a + C3a/C11):** native descendant
   handoffs and ECM-before-QS effort. Reuse the completed
   [December defaults study](/Users/nishanthmohan/Documents/code/factor-regime-defaults/v2/audit/regime-defaults/CURRENT.md):
   mixed winners, only four intact root-ECM admissions in 256 random 60-digit
   draws, defaults retained. Expanded handoffs have affected-cohort completion
   gains; natural-population payoff is still uncertain.
2. **80–100-digit scaling and Group 4 held-out confirmation:** freeze the actual
   shipped recipes and compare fresh independent inputs with pinned YAFU,
   matching cold/thread scope. An 80–100-digit *gap* is not quantified by the
   latest table: 80 was near parity, 90 unconfirmed, intact 100 unsupported by
   packaged SIQS. The old Group 4 proposal is not a completed study; adapt
   `v2/benchmarks/qs/b5a/EXECUTION_RETUNING_PLAN.md` in the B5a donor rather than
   rerunning obsolete packet phases. Keep scaling diagnosis and confirmation distinct.
3. **H2 production CPU/heap overhead, then measured native-QS bottlenecks:**
   use current mainline cold/warm workloads; turn profiles and allocation
   retaining paths into fixes. B5a's remaining preparation/mark/recovery leads,
   private unbenchmarked SQUFOF, and dirty tuning plans are hypotheses, not wins.
4. **Conditional solver/NTL/curve work:** use A8/D1's matched current matrices
   and B4c's complete-cost profiles. Historical NTL product wins do not prove
   whole-continuation benefit. Broader F2 formulas, chains and donor options
   remain in their linked inventories. GNFS remains deferred.

**Already complete:** native SIQS merge/automatic admission and B4c opt-in
merge; no repeat merge needed. Automatic B4c adoption is a separate decision.
On resume, read this note, current STATUS/ROADMAP/POLICY and the named handoff,
inspect its dirty files, and establish current-source applicability. Old prompts
and handoffs may describe superseded paths, running jobs or limits; they do not
authorize execution. Retired raw captures/build exports must be reconstructed,
not assumed present. This pause note authorizes no resumption.
