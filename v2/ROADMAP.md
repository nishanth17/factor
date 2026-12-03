# Factor roadmap

Updated 2 December 2026.

This document ranks future work, records work in progress and lists completed scopes.
[STATUS.md](STATUS.md) owns current behavior and defaults; [POLICY.md](POLICY.md)
owns operating and acceptance rules; [RESULTS.md](benchmarks/RESULTS.md) owns measurements.
A completed component can have separate unfinished follow-ups.

Tables show primary model/effort assignments; linked contracts retain proof and
separately approved frozen-execution exceptions. No scope or acceptance gate is
removed by this navigation cleanup.

## Future work

### Ranked queue

Dependencies and measured cost determine eligibility; conditional items need
their stated trigger. Queue position is not permission to launch a competing run.

Correctness/accounting repairs and explicitly requested proof work take precedence.

| Order | Item and next deliverable | Dependency or decision | Model / effort |
| ---: | --- | --- | --- |
| 1 | [E6: Native prime batches and reusable contexts](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-e--current-engine-acceptance-control-freeze-and-p8-experiments) | Current context/cache contracts; D7 for integrated tuning. ECM-specific follow-ups feed B4c-a; keep this separate queue slot for remaining shared/non-ECM work. Include conversion and unused preparation. | Sol / high screen; xhigh implementation |
| 2 | <a id="b15--native-helpersimd-opportunity-selection"></a>[B15: Select one native helper opportunity](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-b--exploit-the-settled-controls) | Current receipts; C5 selection needs a useful B4a context. Reuse current cost evidence; choose at most one candidate or no-go. Implementation stays with its owner. | Sol / high; xhigh boundary design |
| 3 | <a id="h2--profile-driven-overhead-sweep-of-integrated-production"></a>[H2: Integrated production overhead sweep](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#h2--profile-driven-overhead-sweep-of-integrated-production) | Full sweep follows the B12/A7a/B4a integration checkpoint; independent CLI/preprocessing work can start earlier. | Sol / xhigh |
| 4 | [C3a + C11: Portfolio opportunity screen and one policy delta](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#new-source-derived-deltas--separate-follow-up-items) | C3 decisions and current cost evidence; no E1 gate for component work. Revalidate dispatch/allocation costs after H3/A7a and relevant worker/native changes; reuse compatible profiles. | Sol / xhigh; Astra for new proofs |
| 5 | <a id="a1d--prime-major-bucket-generation-across-polynomials"></a>[A1d: Prime-major polynomial buckets](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#new-source-derived-deltas--separate-follow-up-items) | Current C10a-01 family/queue identity. Stable family/queue contract; charge construction and unused preparation. | Sol / xhigh; Astra for new arithmetic |
| 6 | [B3a: Larger-bound checked ECM chains](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-b--exploit-the-settled-controls) | Current B3/C6 controls and evidence feed B4c-a without a separate prerequisite campaign. Retain distinct proof work for genuinely new chain mathematics. | Sol / xhigh; Astra for new chain mathematics |
| 7 | [C9b: Broader QS validation and remaining headroom](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#new-source-derived-deltas--separate-follow-up-items) | Integrated C9a; coordinate shared H2 evidence. Use the integrated collector and fresh inputs; routine pilot checks remain inside each task. | Sol / xhigh |
| 8 | [C2: Common-Z and classical continuation changes](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-c--measured-current-engine-challengers) | Reuse B2/C2 and F3 evidence within B4c-a; no competing new ECM backend. Keep coordinate/geometry effects attributable and preserve independent legacy controls. | Astra / xhigh |
| 9 | <a id="f7--siqs-directtree-screening-and-distinct-residual-batches"></a>[F7: SIQS direct/tree smooth-part screening](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-f--independent-p6-challengers) | Current collector and SIQS-domain contract; no E1 gate for isolated work. Proceed when residual recovery/division is material; retain exact domain coverage. | Astra / xhigh |
| 10 | [A1a; C4/B7/B6/D2: Setup/transition reuse, then matrix work](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#new-source-derived-deltas--separate-follow-up-items) | A1a/C10a-01 setup identity; A8 fixtures and B7 provenance contracts. Matrix work uses A8 contracts and genuine fixtures; capacity pressure can advance it independently. | Sol / xhigh metadata; Astra / xhigh arithmetic/proofs |
| 11 | [A5 → B8: Williams p+1, then starts and chains](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-a--independent-foundations-that-can-proceed-now) | P2 recovery; B8 additionally needs A4 and A6 contracts. Establish the binary correctness control before optimized starts/chains. | Sol / xhigh binary; Astra / xhigh starts/chains |
| 12 | [F8: Specialized P−1/P+1 continuation](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-f--independent-p6-challengers) | A6 control and polynomial contracts; E1 only for combined acceptance. Current PM1/PP1 costs must justify it; A5 is required only for PP1. | Astra / xhigh |


### B4c-a — policy, handoff and optimization

B4c delivers explicit backend selection. Retain the branch's recipe and
precursor evidence while evaluating separate policy and implementation choices.

- Reprice ECM curve family, bounds and quota against the incumbent and pinned
  GMP-ECM on fresh whole calls. Measure natural root and descendant engagement
  and retain the balanced 60/70-digit guardrails before considering defaults.
- Resolve SIQS handoff costs on supported child sizes. Preserve the paid ECM
  prefix, verified divisor, fallback seed and bounded cleanup on resume.
- Reopen continuation or arithmetic optimization when profiles identify a
  material bottleneck. Reuse the measured paired, cubic and square baselines
  and the retained exact-transform evidence.

Use the [B4c measurements](benchmarks/RESULTS.md) and the local integration
handoff at `v2/audit/b4c-review/INTEGRATION.md`.

### Other open and conditional items

These retain their existing dependencies and triggers; they are not an extra ranked campaign.
Links preserve the detailed task contracts without duplicating them here.

| Item | Status / next deliverable | Dependencies | Model / effort |
| --- | --- | --- | --- |
| [B3b](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-b--exploit-the-settled-controls) | Open: Use direct tuples for ECM instructions; compare preparation, execution, strict recovery and memory. | Current B3/C6 controls; coordinate the representation with B4a | Sol / xhigh |
| [B4b](#b4b--conditional-native-ecm-coordination-and-activation-overhead) | Conditional: Screen caller participation or demonstrated activation overhead in the incumbent backend. B4a remains Done; new-backend follow-ups belong to B4c-a. | Integrated B4a and a current measured opportunity. Requires a current measured opportunity; no duplicate runtime/count campaign. | Sol / xhigh design/implementation; high frozen execution |
| [B5](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-b--exploit-the-settled-controls) | Conditional: Screen one NumPy bulk-kernel alternative against B5a/A1c on the actual PyPy toolchain. | Current collector cost share and exact A1c oracle; select B5 or B5a from boundary/toolchain evidence, not both by default | Sol / xhigh |
| [B13](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-b--exploit-the-settled-controls) | Conditional: Revisit wide-block resieve capacity only after a new relevant refusal. | A1; a new calibrated wide-block capacity refusal | Astra / xhigh |
| [B14](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-b--exploit-the-settled-controls) | Open: Add bounded n−1/Pocklington certificates and an independent exact verifier. | A10; existing shared-budget/checkpoint controls | Astra / xhigh |
| [C5 / C5.M](#ecm-headroom-after-b4a) | Reuse delivered reference-ECM arithmetic and retained C5.M contracts in B4c-a; shared/non-ECM work remains separately applicable. | Current reference comparison and profiles; historical CPU shares do not predict a new speedup. | B4c-a: Sol / xhigh; Astra / xhigh optional for difficult arithmetic proofs |
| [C8](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-c--measured-current-engine-challengers) | Conditional: Assess family-wide CRT/hypercube scheduling after eligible-prime and occupancy checks. | A1/B1 and a concrete family/root or eligible-prime scanning hypothesis | Astra / xhigh |
| [C10a](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-c--measured-current-engine-challengers) | Open: Remaining collection population, representation and scheduling deltas; C10a-01 is Done. | Closed C10 tranche; current committed control and explicit shared policy/source identities | Sol / xhigh existing policy; Astra for new proofs |
| [A1c](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#new-source-derived-deltas--separate-follow-up-items) | Open: Select a bulk mark/scan or same-modulus two-root kernel; keep A1d scheduling separate. | Settled A1a/queue controls, exact kernel oracles and a current marking/scanning cost hypothesis | Sol / xhigh |
| [A2a](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#new-source-derived-deltas--separate-follow-up-items) | Conditional: Select one measured inverse, GCD or quotient helper at a useful batch boundary. | Completed A2/B4; C11 profile and a changed workload/cost hypothesis | Sol / xhigh |
| [A10a](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#new-source-derived-deltas--separate-follow-up-items) | Conditional: Evaluate measured classification or witness-batch improvements with exact factor recovery. | Completed A10; E3 frozen control or a justified isolated oracle spike; classification-cost evidence | Sol / xhigh |
| [A11a](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#new-source-derived-deltas--separate-follow-up-items) | Conditional: Separately select factor hints, batch input, browser progress or save/continue features. | Completed A11; explicit product selection, outside the optimization critical path | Sol / high |
| [C1a](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#new-source-derived-deltas--separate-follow-up-items) | Conditional: Compare cheaper SLP anchor reuse only under a changed cost hypothesis. | Completed C1; C9 decision; a new cost/retention hypothesis | Astra / xhigh |
| [D7](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-e--current-engine-acceptance-control-freeze-and-p8-experiments) | Open: Freeze the current portfolio and independent training/confirmation controls. | E1; existing SIQS/P2 controls | Sol / high |
| [E3](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-e--current-engine-acceptance-control-freeze-and-p8-experiments) | Conditional: Select a measured preprocessing or classification improvement. | Current committed preprocessing/classification oracle and observed cheap-path opportunity for isolated design/feasibility; D7 for integrated portfolio tuning | Sol / xhigh |
| [E4](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-e--current-engine-acceptance-control-freeze-and-p8-experiments) | Open: Screen rho batching, restart effort or a justified whole-batch native kernel. | Current committed rho/recovery control for isolated screening; D7 for integrated portfolio tuning | Sol / high |
| [E5](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-e--current-engine-acceptance-control-freeze-and-p8-experiments) | Conditional: Remove measured polling, recovery, checkpoint or durable-I/O overhead. | Current committed boundary/accounting contracts and a measured remaining cost for isolated feasibility; D7 for integrated portfolio tuning | Sol / xhigh |
| [E5a](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-e--current-engine-acceptance-control-freeze-and-p8-experiments) | Open: Select a measured serialization, encoding or copying improvement across engine boundaries. | E5/C11 measured serialization cost; coordinate B12/F4, A7a, B7/C9a and E6 ownership | Sol / xhigh |
| [F5](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-f--independent-p6-challengers) | Conditional: Evaluate cross-family A=A0*q reuse with exact external-factor handling. | E1; B1 calibrated QS control | Astra / xhigh |
| [F6](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-f--independent-p6-challengers) | Conditional: Design and compare higher-arity large-prime relations with exact provenance and recovery. | C1/current DLP control and an explicit higher-arity domain/capacity design; E1 is unnecessary for isolated feasibility | Astra / xhigh |
| [F9](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-f--independent-p6-challengers) | Conditional: Screen decomposable genus-two/Kummer factoring only if separately selected. | A separately selected larger-factor opportunity after cheaper B3a/F2/F3 controls; independent oracles and a plausible local cost model | Astra / xhigh |
| [G1](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-g--integrated-portfolio-allocation) | Open: Tune joint effort allocation, recursive credit and relation-engine handoff. | D7, E1; E3–E6 and selected F2–F7 decisions | Sol / xhigh |
| [H1](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-h--final-phase-8-reconciliation) | Open: Integrate selected winners and confirm the combined portfolio on untouched inputs. | G1, E3, E4, E5, E6 decisions; selected P6 implementations | Sol / xhigh |
| [I1](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#execution-phase-i--reproducible-publication) | Open: Publish reproducible comparative results after integration and confirmation. | H1; selected P6 decisions and committed-only validation; F1 only for later GNFS claims | Sol / xhigh |
| [C10a-02](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#collection-subtranches-and-retained-follow-ups) | Conditional: a distinct product/diversity or population hypothesis. | Current C10a-01 results and useful post-filter evidence. | Sol / xhigh |
| [C10a-03](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#collection-subtranches-and-retained-follow-ups) | Conditional: exact pre-norm screening or bounded threshold feedback. | Current collector, rejected-position coverage and exact refinement. | Sol / xhigh |
| [C10a-06](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#collection-subtranches-and-retained-follow-ups) | Open: reconcile the separate historical runner/accounting path. | C10/C10a-05; preserve frozen sources and failed receipts. | Sol / xhigh |
| [C10a-04/G1](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#collection-subtranches-and-retained-follow-ups) | Conditional: larger-size portfolio feasibility and eligibility. | A7a worker routing is adopted; new 75/80 Python-worker probes need a separately selected plan; native SIQS delivery does not validate process-worker scaling. | Sol / xhigh |
| [A1a](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#collection-subtranches-and-retained-follow-ups) | Conditional: a distinct direct comparison under a new hypothesis. | Delivered A1a/A7a remain closed; preserve scoped extension losses. | Sol / high |
| [F3a](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#f3a--polynomial-representation-accounting-and-native-backend-headroom) | Conditional: polynomial representation, accounting and backend improvements | F3 contracts and measured complete-boundary costs | F3 assignment |
| [P3.8-R1/R2/R3/R4](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#p38-carry-over-and-mathematical-boundaries) | Remaining base calibration, queue scheduling, provenance and classification reuse | C10a-02/G1; A1d/B13/C8; A8/B7/C4; C9b/E3 respectively. Delivered tranches stay closed. | Existing arithmetic and proof owners |

### ECM headroom after B4a

B4a is Done: whole-native classical ECM, CPU/heap-driven tuning, compiler and
pthread/OpenMP comparisons, extended thread-count screening, exact lifecycle
and checkpoint handling, fresh scoped confirmation and automatic activation
are integrated in `53bac6c`. Completion covers those delivered contracts;
it does not claim that ECM performance is exhausted. [B4c](#b4c--reference-derived-native-ecm-backend)
delivered the explicit backend. The following entries retain evidence,
contracts and consumers for [B4c-a](#b4c-a--policy-handoff-and-optimization).
Incumbent B4a behavior stays fixed.

| Remaining opportunity | Owner and next decision |
| --- | --- |
| Retained full-modulus arithmetic, reduction and squaring | **B4c-a**, using the delivered Montgomery/REDC and fixed-limb implementations. Select further work from current complete-call comparisons and profiles, including conversion, recovery and lifecycle costs. Historical C5.M reduction shares are diagnostic evidence, not a prediction of remaining removable wall time. |
| More useful checked chains or another instruction representation | **B3a / B3b**. Extend proven coverage only where current stage-one costs warrant it; preserve strict recovery and catalogue identities. B4a's accepted-program reuse is already implemented. |
| Common-Z, paired/wheel classical continuation and geometry | **C2 / B4c-a**. Paired and polynomial geometries are delivered in the explicit reference backend. A new coordinate or geometry challenger needs a changed hypothesis, exact coverage and a distinct identity. |
| New curve/formula packages; polynomial continuation | **B4c-a with F2/F3 contracts**. Curve sources and exact polynomial continuation are integrated in the explicit backend. Reuse their current complete-cost/yield evidence; new families, formulas or arithmetic backends need separate admission and confirmation. |
| New prime-generation algorithms, process startup and shared portfolio overhead | **E6; B12/F4; H2/E5/E5a**, respectively. Reuse B4a's delivered native bulk preparation and current profiles. Do not repeat the losing persisted-cache or import experiments without a changed mechanism. |
| Native engagement, deeper numerical effort, cost tables and broader population confirmation | **C3a / C11 / G1 and their acceptance owners**. Below 40 digits and borrowed/retained 80 stay Python after the prescribed inconclusive stop. Off-anchor recipes are extrapolations; population/p90 and broader balanced completion claims remain unestablished. New implementation costs require recalibration. |
| New full-width ECM SIMD or special-modulus reducers | **C5**, conditional on a changed kernel/workload hypothesis. Preserve the scoped two-curve NEON loss and prior SME capability results; instruction availability alone does not reopen them. |

#### B4b — conditional native ECM coordination and activation overhead

**Status:** open, conditional incumbent-backend work. New-backend coordination
follow-ups belong to B4c-a. The delivered B5a and B4c campaigns impose no
active performance-window reservation; each new run requires the shared lock.
Sol / xhigh for design, implementation and proof of lifecycle equivalence;
Sol / high can execute a frozen measurement plan. This item authorizes no runs
or automatic-default changes by itself.

- **Caller participation:** the pthread caller currently dispatches and waits;
  it does not execute a curve slice. A caller-plus-helpers design was reviewed
  but never implemented or directly benchmarked. First establish whether its
  removable dispatch/wakeup cost is material on the current cold and retained
  production shapes. If warranted, compare the same total compute count
  (caller plus helpers versus all helpers), identical curves and work, with
  unchanged resource/callback opportunities, publication, cancellation,
  partial-start failure, draining and resume. Parked/waiting samples alone
  are not a removable-cost estimate.
- **Activation bookkeeping:** the final below-40 Python guard measured roughly
  15–20 ms extra per call. Attribute the native-specific receipt/selection/
  bookkeeping residual on current source before changing it. The earlier
  import probe failed to establish a material import fix; preserve that
  result. Shared startup/preprocessing changes stay with H2. Keep actual
  backend/fallback reporting, trust checks and saved execution identities.
- **Tail/scheduling refinement:** admit one small grain/assignment or weighted
  scheduling challenger only if current per-worker work and final-wave data
  demonstrate a material imbalance. The completed 8/10/12/14/16 screen found
  no useful gain above eight; do not repeat it, reopen OpenMP or infer core
  placement from worker IDs without a changed cost/mechanism hypothesis.
- **Gate and exit:** use source-bound feasibility, validated diagnostics and
  matched A/A variability to rank removable complete-path ceilings. An
  opportunity within uncertainty can close as measured-retained. Otherwise
  implement/admit the warranted challenger, compare cold and warm separately
  on affected work and cheap/fallback guards, and confirm any selected winner
  on fresh inputs under POLICY. Report retained, rejected or inconclusive
  decisions and stop; closure does not require a gain. Numerical routing and
  new arithmetic/formula/continuation work retain the owners above.

Evidence entry points, preserved locally in mainline: B4a's
`v2/audit/b4a/auto_native_activation_20261112/AUTO_NATIVE_HANDOFF.md`,
`v2/audit/b4a/native_boundary_closeout_20261111/FINAL_HANDOFF_R1.md`,
`v2/audit/b4a/native_boundary_closeout_20261111/SELECTED_COSTS_AND_C5_R1.md`
and the [coordination dispositions](benchmarks/RESULTS.md#b4a-native-coordinationopenmp-10-november-2026).
B15a's original and follow-up ownership ledgers remain in its ignored audit;
their B4a current-engine obligations are reconciled by the final closeout.

### Queued reference and arithmetic comparisons

These comparisons retain their existing contracts. B5a and B4c delivery do
not authorize a new campaign or establish a remaining candidate's benefit.

| Existing owner | Current state and next decision | Required comparison |
| --- | --- | --- |
| F3 / F3a; B4c-a | [NTL exact-arithmetic reference measurements](benchmarks/RESULTS.md#ntl-exact-polynomial-arithmetic-reference) already exist. A production NTL backend remains optional future work, requiring a current complete-cost hypothesis before implementation. | Compare exact multiplication, truncated products and monic remainders, then whole continuation with conversion, setup, memory, recovery and cold/retained ownership. Preserve composite-ring/unit contracts and the GMP fallback. NTL remains an arithmetic library, never a factoring delegate. |
| A8 / D1 | A reference-only msieve/YAFU block-Lanczos comparison remains open. Native SIQS already uses cached elimination and block Lanczos; standalone A8/D1 branch acceptance remains separate. | Use identical genuine current post-filter matrices and original/lifting maps. Match the minimum verified independent-dependency objective; include preparation, restarts, correction, lifting, extraction and cleanup. Synthetic or dense GF(2) timings do not establish sparse-solver or extraction gains. |

A new optional arithmetic backend needs build/ABI/provenance checks, isolated
modulus contexts, failure/cleanup and nonunit admission. Reference adapters do
not imply adoption or authorize parameter tuning on unvalidated implementations.

### Deferred work

| Item | Restart condition |
| --- | --- |
| E1 / P3.8-R5 | Explicit authorization for combined SSS/worker/current-control acceptance. |
| A1b-F1 | A new credible fixed-score queue hypothesis; the completed existing-option loss stays closed. |
| P4.3 broader reducer work | A concrete changed workload/domain hypothesis; retain scoped earlier losses. |
| 75/80-digit Python-worker QS probes | A separately selected finite probe plan on the current collector. Delivered native 80-digit SIQS does not settle Python-worker feasibility or scaling. |
| [A9/B9/B10/B11/C7/D3/D4/D5/D6/E2/F1 — GNFS](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#later-tranche--gnfs-after-current-engine-optimization) | H1 and the coverage review must activate GNFS; original stage dependencies still apply. |

## In progress

B12/F4 ready-first and standalone A8/D1 retain their acceptance-open branch
contracts. Their recorded checkpoints below are historical inspection evidence,
not assertions about a running process or a reserved performance window. Recheck
the actual branch and current mainline before resuming them.

B4a, A7a, B5a and B4c are delivered. F2 curve sources and F3 polynomial
continuation are available through B4c's explicit backend; the older standalone
prototype records below do not reopen that delivery or prove every original
research/acceptance objective. New integrated work belongs to B4c-a.

**B12 → F4 has an unfinished ready-first startup follow-up.** Its earlier
process-ECM delivery and selected defaults remain recorded in the
[completed register](#completed-register), but do not validate this new
prototype. B4a native ECM is integrated; the selected current-collector
QS worker integration is recorded under completed A7a. Broader portfolio, balanced completion and population-p90
evidence remain separate acceptance follow-ups.

| ID / scope | Deliverable and boundary | Predecessors | Status, trigger and existing priority | Model / effort | Evidence and research |
| --- | --- | --- | --- | --- | --- |
| B12/F4 — ready-first worker startup follow-up | Dispatch/publication while peers start, with checked readiness, H3 observed root accounting, original startup deadlines and partial-pool cleanup. Barrier remains default. | Delivered B12/F4 ECM core; current flat ECM package and unchanged curve manifests | **In progress; H3-adapted prototype.** Seventeen mock-only checks and static checks pass. Real-spawn/arithmetic, lifecycle/reuse tests, committed-only full QA, matched startup costs and engagement-table recalibration remain. | Sol / **xhigh** validation/design; separately frozen execution can use Sol / **high** | [implemented and remaining work](#b12-f4-in-progress) |
| A8 — P3.8 matrix/operator/lifting control | Freeze genuine original-relation and post-filter fixtures, orientation, lifting maps and packed forward/transpose products, including dense-prefix/sparse-tail and selected locality layouts. Independently check dense-oracle products, repeated-coordinate cancellation, short tails, bilinear identities and original-relation extraction; include preparation ownership and possible dense fill. | Accepted R3 identities/lifting and P3.3 control; fixtures refresh after collector changes | **In progress with D1.** Exact operator/lifting adapters, independent oracles and fixtures are implemented. Current nonempty target-size fixtures, heavy QA and capacity measurements remain open; no matrix-memory improvement is established. | Astra / **xhigh** design, implementation and correctness; optional separate Sol / **high** frozen fixture measurements | [Gates and evidence](https://github.com/nishanth17/factor/blob/4a946b8d6294d51ac5d9c36f61880cc63d5b59fd/v2/ROADMAP.md#execution-phase-a--independent-foundations-that-can-proceed-now) ; [implementation and remaining work](#a8-d1-in-progress) |
| D1 — P3.8 packed block Lanczos | Implement one genuine selected-block recurrence with packed forward/transpose products, singular-block handling, original-operator kernel correction, lifting, bounded seeded restarts and checked resume. Consider Thome's reduced-vector variant at recurrence selection; independently verify every original M d = 0. | A8 operator/lifting contract; use B6/C4 as comparison controls, not required successes | **In progress after the A8 contract.** Genuine selected-block recurrence, original-kernel correction, bounded restarts/resume and default-off ablations are implemented. Complete QA, representative matrix measurements, confirmation and integration remain open. | Astra / **xhigh** design, implementation and proof; **max** only for a named unresolved invariant; optional separate Sol / **high** frozen execution | [Gates and evidence](https://github.com/nishanth17/factor/blob/4a946b8d6294d51ac5d9c36f61880cc63d5b59fd/v2/ROADMAP.md#execution-phase-d--sparse-solver-alternatives) ; [implementation and remaining work](#a8-d1-in-progress) |

<a id="b12-f4-in-progress"></a>

### B12 / F4 — ready-first startup follow-up

- **Implemented on the task branch:** dispatch/publication while peers start,
  checked readiness, original startup deadlines and partial-pool cleanup.
  The prototype now uses H3 root process tracking and startup/result CPU
  acknowledgments, without prepaid worker/work/CPU/memory grants. Barrier
  remains the default; curve manifests and arithmetic are unchanged.
  Seventeen mock-only checks and static checks pass; real workers are unvalidated.
- **Remaining:** reconcile with current mainline; real-spawn early-publication
  and cleanup checks; identical-manifest serial/P1/P2/P4 arithmetic; persistent
  reuse and worker failure/restart regressions; committed-files-only validation,
  full suite, lint and benchmark imports. The prepared focused launcher does
  not replace the full suite. Then compare matched barrier/ready-first cold
  startup, first dispatch/validated factor and total return/drain/close costs.
  Recalibrate startup, engagement and worker cost tables on the H3-combined
  source before adoption. No startup speedup is established.
- **Checkpoint:** `codex/ecm-ready-start` at `dd37423`, with local master
  `755c312` integrated. Worktree:
  `/Users/nishanthmohan/Documents/code/factor-ecm-ready-start`.
  Latest local entry: `v2/audit/ecm_ready_start/H3_MERGE.md`; older
  `REBASE.md` and `HANDOFF.md` retain their historical source identities.
  The delivered B12/F4 ECM core stays Done. The completed tuple-decoding
  microcheck and open B3b direct-tuple implementation are separate scopes.

<a id="f3-in-progress"></a>

### F3 — polynomial prototype and integrated continuation

The standalone Python-int/coarse-gmpy2 prototype at `66c07f3` is a historical
checkpoint. Its unexecuted prospective panels establish no crossover or win.
The [earlier branch record](https://github.com/nishanth17/factor/blob/d9c7f70c3a18447114cab11424cadb9fb4054000/v2/ROADMAP.md#f3-in-progress)
retains its scope, source identity and outstanding acceptance gates.

B4c now integrates native exact polynomial continuation, product/remainder
trees, recovery/resume, power/Dickson extensions and packed/RNS arithmetic.
See the [polynomial guide](ecm/polynomial_native/README.md),
[reference backend](ecm/reference_native/README.md#polynomial-continuation)
and [measured results](benchmarks/RESULTS.md). Further representation,
accounting or arithmetic work uses current evidence under F3a/B4c-a; ordinary
automatic ECM dispatch retains its documented incumbent backend.

<a id="a8-d1-in-progress"></a>

### A8 / D1 — matrix controls and packed block Lanczos

Capacity can justify sparse work before solve CPU dominates. Synthetic
operator gains or an unrelated control's failure do not settle adoption.

- **Implemented on the task branch:** constraint-by-relation operators,
  packed forward/transpose products, independent oracles, exact fixture and
  filtering/lifting adapters, and a genuine Thomé selected-block recurrence.
  Original-kernel correction, finite seeded restarts, transactional resource
  handling, checked resume and exact extraction adapters are implemented.
  Default-off kernel/layout, joint terminal recovery and further recurrence/
  recovery ablations have focused correctness checks. The solver returns some
  verified independent dependencies, not a complete basis or proved nullity.
- **Remaining:** current genuine nonempty target-size fixtures, particularly
  60–80-digit matrices; committed-only full QA and runner/resource checks;
  matched complete preparation/solve/correction/lift/extraction measurements,
  including restart costs, useful dependencies and peak memory. The existing
  dense-fill/provenance reservation is still a pipeline constraint: no
  capacity improvement is established. Integration and adoption are pending.
  Compact provenance, stronger filtering, Four Russians and a second sparse
  solver retain B7/C4/B6/D2 ownership; they are not delivered by this prototype.
- **Checkpoint:** `codex/a8-d1-lanczos` at `9dd1968`.
  Local entries: `v2/audit/a8_d1/HANDOFF.md` and
  `implementation-i5.json`; retained historical fixture replays and small
  exact tests do not replace target-size performance evidence.

<a id="f2-in-progress"></a>

### F2 — curve prototype and integrated curve sources

The standalone Suyama-11/Edwards prototype at `794e1d5` is a historical
inspection checkpoint. Its then-uncommitted edits and unexecuted panels are
not current-source validation or evidence of a family-yield win. The
[earlier branch record](https://github.com/nishanth17/factor/blob/d9c7f70c3a18447114cab11424cadb9fb4054000/v2/ROADMAP.md#f2-in-progress)
retains the original standalone scope and acceptance limits.

B4c delivers explicit ordered chart sources, Edwards and quotient/Cd tiers
with checked setup, continuation and backend-bound resume. The
[curve-source guide](ecm/reference_native/README.md#ordered-chart-records)
and [results](benchmarks/RESULTS.md) own current capabilities and comparisons.
New families/formulas remain conditional B4c-a research. Compare complete
setup, stage one, conversion and continuation on independent moduli; distinguish
chosen-point order from curve order and field-dependent torsion conditions.
No family or representation is declared universally fastest.

<a id="qs-optimization-priorities--coverage-reconciliation-2-november-2026"></a>
<a id="model-and-effort-for-the-new-qs-work"></a>

<a id="completed-register"></a>

## Completed

One entry per delivered scope. Detailed measurements, failures and adoption limits are in
[RESULTS.md](benchmarks/RESULTS.md); older records remain in the
[pinned register](https://github.com/nishanth17/factor/blob/cb37da3ea5fbbeb44923faa87fd45d4e5d926bc4/v2/ROADMAP.md#completed-register). Follow-ups retain separate IDs above.

| Scope | Delivered outcome |
| --- | --- |
| <a id="b4c--reference-derived-native-ecm-backend"></a>B4c | Reference-derived native ECM shipped as an explicit backend in `ea4abb4f` on 2 December 2026. Paired and polynomial continuations, ordered curve sources, checked recovery and resume, and ECM-to-SIQS cleanup passed [committed-source validation](benchmarks/RESULTS.md#b4c-opt-in-integration-validation-2-december-2026). Policy, handoff and optimization continue under [B4c-a](#b4c-a--policy-handoff-and-optimization). |
| <a id="b5a-completion"></a>B5a | Native SIQS at 60/70/80/90 digits; selected NEON/scalar recipes, independent generated cofactor ECM, exact resource/lifecycle admission and committed-only QA delivered. Later automatic admission selects eligible checked builds; Python fallback and explicit overrides remain. Native collection state cannot checkpoint/resume. [Scope and follow-ups](#b5a-in-progress). |
| <a id="a7a-completion"></a><a id="a7a-in-progress"></a>A7a | Current-collector process QS, Y0 and selected routing integrated; serial override retained. |
| <a id="b4a-completion"></a><a id="b4a-in-progress"></a>B4a / P4.2 | Whole-native C/GMP ECM integrated and pushed in `53bac6c`; eligible CLI/library calls automatically select scalar/pthread within the [documented scope](README.md#automatic-ecm-execution-scope). Python fallback, explicit overrides, optional OpenMP and checked resource/checkpoint contracts are retained. Below 40 and borrowed/retained 80 remain Python. Population/p90 and broader balanced completion are separate unmet gates. [Coordination decisions](benchmarks/RESULTS.md#b4a-native-coordinationopenmp-10-november-2026) retain rejected and unimplemented conditional ideas. |
| <a id="h3--simplify-resource-limits"></a>H3 | Observed root resources, allocator-grown internal state and checked saved-history resume. |
| B12 → F4 / P6.3 ECM | Reproducible process ECM and selected cost-gated routing; ready-first remains separate. |
| A1b existing fixed-score review | Retain defaults; scoped challenger lost. |
| P1.1–P1.9 | Core exact arithmetic, API, prime-sieve and recovery repairs. |
| P2 core / M13 / M14 / M17 | Bounded core and loop verification. |
| P3.1 | Polynomial and relation identities. |
| P3.2 | Single-large-prime collection. |
| P3.3 / M28 | Filtering, lifting and exact extraction. |
| P3.4 / M31 | SIQS and bounded polynomial evaluation. |
| A11 / P3.4 CLI | Explicit QS/MPQS/SIQS CLI access. |
| P3.5 | SSS/SSSf adapters; remain opt-in. |
| P3.6 | Historical bounded-worker study; retained serial decision. |
| P3.6.1 | SSS/worker diagnosis and repairs. |
| P3.8-R1 implementation | Streamed assignments and external-square implementation. |
| P3.8-R3 bounded tranche | Mixed identities/recovery; scoped cadence option remains opt-in. |
| A1 / P3.8-R2 | Exact sieve/resieve repair and scope decisions. |
| A2 / P4.3 | Scoped reducer comparison; retained baseline. |
| A3 / P5.2 programs | Reusable stage-two programs remain opt-in; streamed default retained. |
| A4 / P4.1 correctness | Checked scalar-chain correctness control. |
| A6 / P5.3 p−1 | Selected p−1 continuation and schedule control. |
| A7 / P3.8-R5 reconciliation | Historical worker/SSS scope reconciliation. |
| A10 / P8.2.1 | Classification and primality transfer. |
| B1 / P3.8-R1 calibration | Bounded SIQS base/polynomial calibration. |
| B2 / P5.2 pairing | Scoped pairing comparison and retained controls. |
| B3 / P4.1 production | Verified chain execution at selected bounds. |
| B4 / P4.2 | Scoped fused/native bridge comparison; readable control retained. |
| C6 / P4.5 | Reused PRAC/Lucas comparison; fresh native ladder retained in that study. |
| C1 / P3.8-R4 / P5.4 | Scoped DLP calibration; original SLP defaults retained for that decision. |
| C3 bounded allocation | Original bounded allocation control; C3a/G1 remain separate. |
| C9 / C9.2 | Growing-DLP comparison with its higher memory cost recorded. |
| C10 | Source-derived collection strategy tranche. |
| C10a-05 | Selected collection pacing. |
| C10a-05 size-scope extension | Recorded larger-size pacing extension. |
| C10a-04 delivered routing | Selected compact counted-base routing. |
| A1a delivered integration/extension | Selected marking integration; scoped extension losses retained. |
| C10a-07 | Combined face/queue integration. |
| C11 first-pass audit | Parameter/source reconciliation; ongoing atlas remains separate. |
| <a id="c10a-01-completion"></a>C10a-01 | Coupled polynomial, multiplier, population and root policies. |
| <a id="c9a-completion"></a>C9a | Combined useful-yield/storage implementation; opt-in policies retained. |

<a id="b5a-in-progress"></a>
<a id="bulk-kernels-pypy-numpy-and-optional-native-acceleration"></a>

### B5a — explicit native SIQS delivery

- **Status:** delivered, 25 November 2026. Explicit selection and the later
  automatic admission are available. The optimization campaign is closed;
  no additional tuning or private SQUFOF continuation is part of delivery.
- **Scope:** explicit public API/CLI recipes at 60/70/80/90 decimal digits,
  with whole native setup, family/root advancement, sieving, exact recovery,
  relation graph, cached elimination/block Lanczos and factor extraction.
  NEON and scalar builds use GMP and pthreads. Fresh automatic SIQS stages
  can select checked eligible builds; custom or unsupported calls retain
  Python. Explicit native calls reject missing/stale/ineligible builds. Native
  collection state cannot resume; CLI checkpoints use Python, and library
  stops retain charged history at the documented fresh Python boundary.
- **Lineage:** selected B5a `f6b83017`/SOURCE1667, reviewed selective integration
  `bf4fc765`, separate cleanup `a982e289`. Superseded packet/executor code is
  excluded. Unselected adapted cofactor, compact/full-word, presieve and
  alternate family-allocation controls are retired; required exact fallbacks
  and shared matrix infrastructure remain.
- **Acceptance:** final committed-only `0f5f5f56` passes 1,953 tests (30
  optional skips), lint and 321 ordinary imports. Six fresh selected/scalar
  builds have 470 actual native checks without skips; executable sections,
  source/options/ABI and owner code prove reuse on the final rebuild. The
  small whole-process 60/70/80/90 panel completes proper full factors.
  Historical QA1664 and matched1668 retain their source and uncertainty.
- **Follow-ups:** broader independent-input coverage and recalibration of
  automatic activation economics; preparation/medium marking/recovery architecture; genuine
  matched matrix comparisons shared with A8/D1. Current negative outcomes
  remain recorded. No absolute optimality or population speedup is claimed.
- **Use:** [native SIQS build/API/CLI](qs/native_siqs/README.md). Local delivery
  evidence: `v2/audit/b5a/shipping_20261125/`.

<!-- Compatibility fragments: detailed contracts and history are in the pinned source above. -->
<a id="a1a--selected-collector-kernel-delta-delivered-31-october-2026"></a>
<a id="a1a-follow-ups--checked-transitions-and-lifted-roots"></a>
<a id="a1b--existing-fixed-score-promotion-follow-up-after-completed-a1-and-c10"></a>
<a id="a1c--same-modulus-two-root-interleaving-conditional"></a>
<a id="a7a--current-collector-parallel-relation-collection"></a>
<a id="a7a--done-current-collector-parallel-qs"></a>
<a id="acceptance-evidence-and-stop-rules"></a>
<a id="b3-production-integration-acceptance-9-october-2026"></a>
<a id="b4a--coarse-native-arithmetic-and-whole-portfolio-costs"></a>
<a id="broader-portfolio-opportunities-and-relative-value"></a>
<a id="c10--source-derived-collection-strategies-closed-bounded-tranche"></a>
<a id="c10a--conditional-collection-policy-questions-open"></a>
<a id="c10a-01--coupled-polynomial-multiplier-a-population-and-root-setup"></a>
<a id="c10a-01-implementation-remaining-after-the-coverage-review"></a>
<a id="c11--cross-engine-constant-provenance-and-calibration-open"></a>
<a id="c1a--cheaper-slp-anchor-delta-after-c9"></a>
<a id="c3a--source-derived-policy-delta-after-c3"></a>
<a id="c5--low-level-native-limb-buffers-and-modular-contexts"></a>
<a id="c5--native-montgomeryredc-residue-contexts"></a>
<a id="c9--source-derived-large-prime-yield-and-dlp-economics-complete-and-integrated"></a>
<a id="c9a--combined-useful-yield-and-storage-workstream"></a>
<a id="c9a--remaining-large-prime-yield-and-storage-transfers-open"></a>
<a id="c9b--mainline-validation-and-remaining-headroom"></a>
<a id="calibrate-automatic-selection-and-handoff-c3-then-g1"></a>
<a id="collection-subtranches-and-retained-follow-ups"></a>
<a id="coverage-decisions-from-the-expanded-source-review"></a>
<a id="current-foundation-already-available"></a>
<a id="dependency-overview"></a>
<a id="documentation-history-and-local-evidence"></a>
<a id="e6--self-contained-native-prime-generation"></a>
<a id="ecm-opportunity-and-continuation-gates"></a>
<a id="execution-order-optimize-current-engines-then-revisit-gnfs"></a>
<a id="execution-phase-a--independent-foundations-that-can-proceed-now"></a>
<a id="execution-phase-b--exploit-the-settled-controls"></a>
<a id="execution-phase-c--measured-current-engine-challengers"></a>
<a id="execution-phase-d--sparse-solver-alternatives"></a>
<a id="execution-phase-e--current-engine-acceptance-control-freeze-and-p8-experiments"></a>
<a id="execution-phase-f--independent-p6-challengers"></a>
<a id="execution-phase-g--integrated-portfolio-allocation"></a>
<a id="execution-phase-h--final-phase-8-reconciliation"></a>
<a id="execution-phase-i--reproducible-publication"></a>
<a id="existing-evidence-to-reuse"></a>
<a id="f3a--polynomial-representation-accounting-and-native-backend-headroom"></a>
<a id="factor-live-backlog"></a>
<a id="factor-phased-todos-and-decision-gates"></a>
<a id="historical-heading-anchors"></a>
<a id="how-to-read-the-phases"></a>
<a id="how-to-use-the-gates"></a>
<a id="later-integrated-preprocessing-tuning-e3"></a>
<a id="later-tranche--gnfs-after-current-engine-optimization"></a>
<a id="master-execution-sequence-and-model-recommendations"></a>
<a id="model-and-effort-key"></a>
<a id="new-source-derived-deltas--separate-follow-up-items"></a>
<a id="numbered-phase-catalogue-and-acceptance-gates"></a>
<a id="open-and-conditional-execution-items"></a>
<a id="optional-product-follow-ups--separate-from-factoring-optimization"></a>
<a id="optional-product-work"></a>
<a id="original-h3-acceptance-checklist-retained-local-draft"></a>
<a id="p11--port-the-seven-modules-to-explicit-python-3-arithmetic"></a>
<a id="p12--repair-suyama-ecm-initialization"></a>
<a id="p13--repair-and-validate-every-sieve-endpoint"></a>
<a id="p14--preserve-unresolved-cofactors-and-define-input-behavior"></a>
<a id="p15--repair-p1-batching-and-saturation-handling"></a>
<a id="p16--repair-rho-retries-and-cap-recovery"></a>
<a id="p17--repair-ecm-curve-limits-and-failure-transitions"></a>
<a id="p18--clarify-primality-and-helper-contracts"></a>
<a id="p19--quarantine-unsafe-prac-and-make-diagnostics-reliable"></a>
<a id="p21--add-exact-preprocessing-and-classification-reuse"></a>
<a id="p22--build-a-budgeted-portfolio-dispatcher"></a>
<a id="p23--stream-and-cache-prime-schedules-within-a-memory-cap"></a>
<a id="p24--add-chunk-checkpoints-and-a-consistent-recovery-protocol"></a>
<a id="p25--freeze-a-benchmark-corpus-and-runner"></a>
<a id="p26--port-reusable-sieve-contexts-and-rolling-strikes-selectively"></a>
<a id="p27--compare-wheelpre-sieve-and-packed-output-ideas-from-c-v3v4"></a>
<a id="p28--establish-whether-parallel-candidate-search-is-worthwhile"></a>
<a id="p31--implement-polynomial-and-relation-identities"></a>
<a id="p32--build-a-bounded-single-large-prime-collector"></a>
<a id="p33--implement-filtering-gf2-dependencies-and-factor-extraction"></a>
<a id="p34--add-siqs-self-initialization-and-bounded-dispatch"></a>
<a id="p34-usability-follow-up--explicit-qsmpqssiqs-cli-access-a11"></a>
<a id="p35--evaluate-smooth-subsum-search-on-the-same-interface"></a>
<a id="p36--evaluate-coarse-parallel-relationcandidate-collection"></a>
<a id="p361--immediate-diagnosis-and-improvement-of-p35p36"></a>
<a id="p37--optional-numpy-spike-for-bounded-siqs-sieve-arrays"></a>
<a id="p38--evaluate-gf2-matrix-and-filtering-optimizations"></a>
<a id="p38-carry-over-and-mathematical-boundaries"></a>
<a id="p41--finish-prac-repair-and-precompute-valid-chains"></a>
<a id="p42--compare-fused-and-normalized-montgomery-kernels"></a>
<a id="p43--compare-pypy-python-integers-and-optional-gmpmpz"></a>
<a id="p44--keep-barrettmontgomery-reducers-experimental-until-measured"></a>
<a id="p45--experiment-with-reference-ecm-precomputed-lucas-chains-c6"></a>
<a id="p51--implement-williams-p1-with-binary-lucas-evaluation"></a>
<a id="p52--pair-ecm-stage-2-primes-and-tune-table-size"></a>
<a id="p53--improve-p1-powering-and-continuation-independently"></a>
<a id="p54--add-double-large-prime-siqs-and-stronger-filtering"></a>
<a id="p61--compare-edwardswindowed-and-torsion-aware-ecm"></a>
<a id="p62--investigate-polynomial-continuations-and-richer-relation-collectors"></a>
<a id="p63--add-reproducible-process-level-parallelism"></a>
<a id="p64--publish-reproducible-workload-specific-results"></a>
<a id="p71--establish-exact-polynomial-and-relation-contracts"></a>
<a id="p72--collect-bounded-rationalalgebraic-relations"></a>
<a id="p73--filter-and-solve-dependencies-with-gnfs-constraints"></a>
<a id="p74--compute-rational-and-algebraic-square-roots-and-split-n"></a>
<a id="p75--integrate-the-small-gnfs-engine-with-bounded-dispatch"></a>
<a id="p76--scale-polynomial-selection-sieving-and-matrix-work"></a>
<a id="p77--measure-coverage-and-the-siqsgnfs-crossover"></a>
<a id="p81--freeze-the-new-control-and-untouched-evaluation-data"></a>
<a id="p82--reduce-preprocessing-work-with-exact-rejection-proofs"></a>
<a id="p821--transfer-verified-v1-advantages-starting-with-primality-a10"></a>
<a id="p822--generate-and-independently-verify-prime-certificates-b14"></a>
<a id="p83--calibrate-bounded-rho-batches-walks-and-restarts"></a>
<a id="p84--tune-ecmp1-allocation-and-relation-engine-handoff"></a>
<a id="p85--measure-recovery-polling-and-checkpoint-costs-separately"></a>
<a id="p86--revisit-context-setup-and-schedules-only-for-changed-workloads"></a>
<a id="p87--integrate-accepted-winners-and-close-the-reconciliation"></a>
<a id="parallel-execution-and-ownership"></a>
<a id="phase-1--immediate-correctness-and-api-repairs"></a>
<a id="phase-2--bounded-scheduling-reusable-infrastructure-and-benchmarks"></a>
<a id="phase-3--add-the-missing-balanced-composite-engine"></a>
<a id="phase-4--optimize-ecm-chains-and-arithmetic-after-coverage-exists"></a>
<a id="phase-5--complementary-methods-and-stronger-continuations"></a>
<a id="phase-6--research-options-parallel-execution-and-claims"></a>
<a id="phase-7--implement-and-scale-gnfs"></a>
<a id="phase-8--revisit-phase-2-portfolio-optimization"></a>
<a id="phase-checkpoints"></a>
<a id="ranked-next-work--expected-benefit-and-cost"></a>
<a id="sources-and-verification-scope"></a>
<a id="why-acceleration-leads-and-where-the-argument-stops"></a>
