# Factor benchmarks

A7a is locally adopted with Y0, digit-selected process recipes and a serial
override. The [final adoption record](RESULTS.md#a7a-final-local-adoption-9-november-2026)
keeps G4 gains separate from the three-input worker calibration and incomplete
extension. C3a/B12 tables require revalidation; 75/80 remain deferred after siqs.
Committed-only premerge/master QA: `results/a7a/final-merge-20261109/` in main.

A7a integrates local master `755c312`'s H3 resource model on its isolated
branch. Current-worker resources use observed root wall/CPU/RSS, while the
numerical recipe and packet/cache capacities stay fixed. Committed-only QA
covers 1,628 tests (nine optional skips), lint and 295 benchmark imports; the
final formatting-only test change preserves its AST. Earlier timing tables
remain historical and need revalidation. This integration validation itself establishes no speedup. The subsequent
[slim G4](RESULTS.md#a7a-slim-g4-8-november-2026) reports scoped S0 comparisons. The subsequent
[worker race](RESULTS.md#a7a-reduced-worker-count-race-8-november-2026)
reports provisional per-size process counts, including drift ties and CPU/RSS. Local receipts: `v2/audit/a7a/master-integration-20261108/`.

The [directional extension](RESULTS.md#a7a-directional-worker-extension-reported-9-november-2026)
completes 19 input-0 factorizations, then stops at 12.20% A/A drift before
continuation. Its single-input ties do not replace three-input calibration.
Full wall/CPU/RSS and timeline tables, comparisons and failed controls remain
local in `results/a7a/directional-worker-extension-20261108-r1/` in main.


Runners and required numerical inputs for PyPy implementing Python 3.11.
[Results and historical decisions](RESULTS.md) hold measurements;
[STATUS](../STATUS.md) owns current routing and next work.

The [72–77-digit child holdout](RESULTS.md#held-out-late-siqs-handoff-at-7277-digits)
prices the explicit late native SIQS policy on 24 unused 80-digit parent
admissions. It completes 24 parents versus 14 under the short-descendant
control, with matching ECM searches.

The [fresh conditional-tail study](RESULTS.md#fresh-conditional-hessian-yield)
counts 12 Suyama and three additional Hessian splits among 101 ordinary
prefix misses. Its whole-parent sample measures both split and miss costs,
with uncertainty spanning zero for the census-weighted Hessian wall effect.
The [GMP-ECM replay](RESULTS.md#pinned-gmp-ecm-on-the-fresh-late-tail-cohort)
uses the same Suyama starts across all 101 survivors and measures complete
factoring through the same ordinary prefix and short SIQS fallback.

The [uniform 70-digit admission and handoff comparison](RESULTS.md#uniform-70-digit-admission-and-end-to-end-comparison)
counts first ECM decisions on 640 draws and times all eleven eligible
parents against matched native Suyama, mixed Hessian–Suyama, GMP-ECM
and a shallow-only policy. The paid totals retain memory stops.

The [64–69-digit child study](RESULTS.md#native-fallback-on-6469-digit-children-of-70-digit-parents)
compares the existing handoff, a matched ECM fallback control, immediate
native SIQS and a sized B4c pretest on disjoint census admissions.

The [shared-path transform comparison](RESULTS.md#shared-siqs-path-confirmation-at-6668-digits)
compares the short stage-two transform option with ordinary B4c and
pinned GMP-ECM on 24 first 28-byte admissions from 70-digit parents.

The [five-word ARM64 point-radix comparison](RESULTS.md#a-five-word-point-radix-for-253256-bit-cofactors)
measures the alternate modulus radix on exact 255-bit curve replays and
fresh 80-digit parents. Target ECM CPU falls from 5.185 to 3.555 seconds
in the fresh panel, with uncertain whole-factorization latency.

The [packed paired stage-two study](RESULTS.md#packed-gcd-batches-for-wider-paired-coverage)
compares a wider final ECM tier with the 554K vector control. At 600K
the prototype uses 5.1% less paired CPU on 56 shared misses. The
explicit package recovers the known rank-130 split through Factor
and bypasses 73-digit SIQS on that parent.

The [packed and cubic tail allocation study](RESULTS.md#packed-paired-work-after-the-compact-cubic-tail)
measures staged tail choices after the common packed prefix. It retains
all 768 fresh parent admissions, prices both added splits through Factor
and compares the matched mixed tail with pinned GMP-ECM on four parents.
The separate 1,536-parent confirmation prices each additional paired
wave. Both changes in the 24-start route avoid target SIQS.

The [prepared-prefix tail comparison](RESULTS.md#retuning-the-tail-after-the-prepared-600k-prefix)
measures four tail schedules on 115 archived misses. Complete Factor
prices all 16 changed split outcomes. The measured SIQS costs favor
retaining the 16-start cubic baseline in the prepared 600K route.

The [packaged 2K quotient follow-up](RESULTS.md#packaged-two-start-follow-up-after-a-2k-split)
finds three additional divisors among 28 eligible quotients in a
disjoint 186-target replay. Each added split avoids 62-digit SIQS.
The matched report includes shared misses, exact resume checks and
allocation measurements across the retained team's modulus resets.

## H3 correctness and recorder boundary

H3's fixed-work oracle is `infrastructure/h3_correctness.py`. Under the shared
lock, run it on committed base `40d2367` and the candidate: three fixed QS inputs
each at 50/65 digits plus two nonempty witnesses, nine fixed ECM cases and four
manifest assignments compare exact JSON signatures and scanned positions. This
is a correctness comparison; no durations establish a speedup. Source-bound
receipts, including failures, remain local in `v2/audit/h3_resource_limits/`.

`infrastructure/resource_control.py` keeps historical recorder work frontiers
and source-pinned grant metadata at an explicit adapter boundary. Production
constructors reject removed resource arguments. Frozen controls, source pins,
experimental accounts and immutable baselines are retained; successful imports
do not authorize replaying an old frozen campaign against changed code.
Revalidate C3a allocation/handoff, B12 selection/startup, A7a packet/cache and
B4a native engagement costs on the final combined source before new decisions.

## Before a measurement

Follow [policy](../POLICY.md#experiment-design-and-prompt-review): establish a
small uninstrumented feasibility baseline, measure observer overhead when
needed, and give every stage a question, stop decision and finite cumulative
resources. Freeze source/configuration, inputs, seeds and selection before
accepted timing. Use independent fresh confirmation and validate every output.

Use the policy's evidence tiers: start with three independent paired inputs,
extending to six and nine only under a funded, prespecified uncertainty rule.
Warm timings need at least three seconds of validated warmup; cold timings use
a fresh interpreter with no warmup. Full test suites share the measurement
lock; worktrees do not isolate CPU, RAM or thermals. Instrumented diagnostics
remain separate from clean performance evidence.

## Current-collector QS regime studies

The current [gated A7a plan](A7A_EXPERIMENT.md) supersedes the older broad
designs described below. G2 covers cold 40/50/55/60/65/70 and warm 40/50;
62 is excluded, and new 75/80 feasibility probes remain deferred until after
siqs. Fix measured architectural overhead, classify options, then tune only
real tunables at anchors and verify interpolation. Fresh G4 inputs live in
`inputs/a7a/confirmation_g4.json` and remain outside tuning.

The restricted G3 is now reported: only workers 4/6/8/10 and packets g/4,g
were varied at cold 40/55/70 and warm 40. Experimental process recipes are
C4/p4 at 40 cold/warm, retained C4/p16 at 55 cold, and C10/p64 at 70 cold.
The 55 ranking is inconclusive under control drift. All 100 current-source
calls complete; these calibration choices do not establish a fresh mainline
speedup or a routing table. Runtime/committed-only QA source is `60bfd95`;
full tests, lint and benchmark imports pass. Intermediate verification and G4
remain gated. Subsequent probe outcomes are reported below. G3 evidence is
local in main's ignored `results/a7a/g3-restricted-20261107-r2/` directory.

The independent-packet diagnostic accepts an explicit bounded `--seconds`
override of 35 or 75 seconds. It changes the observation allowance, not the
fixed packet work. Background QoS is not core pinning. Buffer payload,
accounted cache ownership and observed RSS are distinct memory measurements;
the byte/native screen does not establish a working-set scaling limit.

Probe cells may declare `rss_stop_bytes` below their admission allowance.
The RSS observer then cooperatively cancels work at that sampled live bound;
`preserve_checkpoint=True` includes the validated portfolio checkpoint in the
sample result. Recorder failure and a live-memory stop remain distinct.
The amended 75/80 probes use a 32 GiB admission grant, 1 GiB worker /
256 MiB runtime, 6 GiB parent, an 18 GiB live guard and 256 MiB checkpoint
caps; this does not change G3's historical grants.

The approved 75/80 single-input probes are reported in main's ignored
`results/a7a/probes-20261108/REPORT.md`. Both pass admission and stop before
filtering/solving with generic internal `memory_limit` outcomes; neither
live RSS nor wall/CPU allowance causes the stop. Exact sub-limit attribution
is unrecorded. Outer checkpoints retain unresolved inputs but the terminal
QS path clears the collected state. Feasibility is not established; no retry
or default change follows. Committed-only probe QA passes on `5526118`.

G2's corrected coverage is reported locally in
`v2/audit/a7a/g2-report-20261107/REPORT.md`. All serial/process cells complete;
literal mainline is incomplete at 60/65/70. This is exposed-input feasibility,
not a confirmed speedup or routing table. Bounded capture review uses explicit
parent/representative-worker targets; full capture review requires all owned
streams. Representative diagnostics and finalist profiles follow the current
plan, rather than attaching a profile to every search loser.

Experimental cells can set `worker_observe` independently of `observe`:
`observe` retains owned RSS monitoring, while `worker_observe` controls the
per-relation worker timing/backlog counters. Omitted `worker_observe` preserves
historical behavior. Measure this observation cost before using the lighter
setting in clean comparisons; do not relabel historical observations. Worker
timeline capture composes with requested CPU/heap and recovery observers.
Short process screens may declare `features.assignment_cpu` to fund every
in-flight packet without assigning tiny residual CPU leases to lookahead
work. Hold it fixed across compared recipes and keep the aggregate CPU grant
unchanged. A local CPU-lease stop is not aggregate CPU exhaustion.

The following runners remain available for historical protocol reproduction;
their design sizes and per-candidate capture rule are not the current campaign.

The opt-in [A7a search](qs/a7a/regime_search.py) defines bounded worker/packet
neighborhoods and compatible feature removals. Its 40/50/55/60/62/65/70/75/80
anchors have separate configuration and resource identities; a prefix winner
does not establish complete-factor ranking or justify interpolation. The
versioned regime corpus partitions three independent calibration and three
confirmation moduli per anchor before timing. Confirmation outcomes must stay
outside tuning.

The [joint starting design](qs/a7a/joint_search.py) supplies 32 configurations
for declared 16/32/64-polynomial families: four worker, packet, verification and
stop-policy levels plus nineteen binary options. All raw factor pairs have
balanced coverage; higher interactions remain confounded. Conditional
inactivity, such as snapshots without leases or packed events without a queue,
must be reported separately from raw coverage. A partial block does not inherit
the full design's coverage. This is an exploratory starting design, not a
completed per-regime search or a configuration adoption.

A conditional eight-row refinement covers pairs of seven local factors around
an explicit anchor: workers, packets, verification, packed events, fused scan,
CPU snapshot and periodic prime-power initialization. It retains fast lease/
reuse/semaphore settings without declaring them globally dominant. Fund broader
exploration separately and preserve the aliases and incomplete coverage.

Numerical experiments may supply explicit collector endpoint, product and
reporting bounds, including `small_prime_bound`. The collector validates the
resulting configuration. Changing a factor-base size does not automatically
retune these literals: a coupled alternative needs a separate policy identity,
new collection observations and recalibration of dependent worker selections.

[Paired cells](qs/a7a/profile_pairs.py) reserve each clean timing and its
diagnostic companion together. Diagnostics trace the factoring execution in
the parent and every owned worker at 10 ms, pause sampling for parent and one
worker heap, then resume into a separate immutable stream. Two-Hz owned RSS
samples complement GC-object and logical-buffer data. Short calls retain a
labeled teardown heap if a live request cannot arrive in time. These captures
explain costs; their timings do not rank candidates. Source, flags, input,
pair identity and file hashes accompany the capture index. Worker finalizers
flush profiles before cleanup, and failed or unissued diagnostics remain
explicit. Every new optimization candidate receives its companion, including
rejected candidates.

On macOS the RSS recorder reads resident bytes directly from libproc for the
parent, owned workers and spawn helper; other platforms retain the `ps`
backend. Results identify the backend and missing PIDs. Recorder errors, empty
samples and diagnostic RSS-limit stops fail observation validation rather
than passing as factorer cancellation. Recorder sample exhaustion remains
separate from exceeding the actor memory allowance.

Clean and diagnostic receipts retain bounded host VM and process-CPU snapshots
before and after each call, alongside thermal readings. Their differences can
expose host compression, swapping or other CPU workloads. These include other
applications and are not the factorer's owned memory or exclusive CPU cost.
Missing or truncated telemetry remains explicit. These
bookends are outside the measured cell interval and charged to the campaign.
Prospective macOS bookends also query Foundation's thermal state and low-power
hint through a bounded, unprivileged command. Raw output and parse failures
remain explicit. This state is not CPU frequency or temperature; nominal can
also indicate unavailable thermal awareness. It cannot establish no throttling.
PyPy warmup and thermal conditioning are distinct. Declare one-off versus
sustained workloads and any finite preconditioning before selection. Use
frequent matched controls; a failed repeatability gate stops configuration
selection under that protocol. Retain the entire series instead of correcting
away drift or choosing a favorable subset retrospectively.

Agreement between endpoint controls does not bound intermediate machine state.
A serial arm can cool the host before a closing parallel control. Retain the
per-call state and ordering, and distinguish initial and sustained conditions.
Fresh-process complete actor costs include startup and teardown; they are
separate from warmed library intervals and production-CLI selector overhead.

Multi-sample cells retain the same repetition count in their diagnostic
companion, so later warmed execution and GC behavior remain visible. The
whole clean/diagnostic reservation must fit before either is issued.
Capture accounting tolerates disappearing temporary metadata names during
atomic replacement; missing immutable capture files still fail validation.
If a launched call aborts before worker CPU can be fully observed, the
unknown portion of its CPU grant remains charged separately from measured
CPU. Failed receipts retain detailed errors and traceback provenance.

Targeted diagnostic cells can add `packet_counters=true` to combine the
existing bounded recovery/split counters with CPU/heap/RSS capture. Clean
companions retain the configuration label without installing these timers.
Sample intervals exclude warmup from the counter summary; unmatched packets
remain counted separately. Recovery contains splitting. The combined profile
leaves stop callbacks unchanged; standalone packet diagnostics can still time
sampled stop calls. These instrumented spans include GC and diagnostic
interruptions. Calibrate their overhead on identical work before a long use.
The parent also counts reported residual shapes after schema decoding.
These counts describe incoming records; checked parent admission still
validates their arithmetic and determines actual retention and useful rows.

Warm complete-factor cells warm the same bounded factoring entry point with
a short partial allowance. They do not prime a bare-prefix pool under a
different coexistence contract. Warmup charges remain cumulative; neither
the control nor a candidate must solve during warmup to enter a comparison.
The default warmup target remains three seconds. A separately identified
selection protocol may request ten or twenty seconds through
`warmup_seconds`; these bounded partial calls remain charged, and the grant
must leave measured execution and cleanup funded. Record the warmup target
with each cost table; process warming does not establish thermal stability.

## B12/F4 delivered defaults

The normal bounded factorer uses the [selected regime table](../STATUS.md#selected-ecm-regimes)
with ordinary QS fallback intact. Cold 30/50/70 cheap plans bypass policy I/O;
20-digit automatic calls stay serial. A caller-owned warm context is a separate
endpoint. Latest committed-only QA and admission-only repair checks are in
[results](RESULTS.md#b12f4-cold-serial-repair-and-component-closure-5-november-2026).
Detailed evidence stays in local ignored `v2/audit/b12_f4/`. Component closure
does not establish whole-portfolio or population-tail gains.

## ECM-only matched execution

`ecm/b12_f4/selection_fixed_child.py` supports first-factor measurements with
`MASTER-MATCHED` and `SELECTED` request arms. The former loads the declared
incumbent source and runs its unchanged serial ECM with supplied manifest curve
seeds. The latter applies the packaged cold/warm policy, including its serial
decline. Numerical schedules and curve identities must match; this control is
explicitly distinct from the incumbent's legacy random stream and stock CLI.
First-factor requests require `siqs=None` and `sss=None`. The runner never
calls portfolio factorization or fallback for this endpoint.

Execute only under an inherited shared performance lock. Cold requests require
one fresh interpreter; warm requests retain their selected context and record
validated warmup, nine measured calls and shutdown separately. Independent
factor/certificate validation stays outside the factoring request. Detailed
protocols, source inventories and all receipts remain local under `v2/audit/`.

## B4a task-branch preparation

B4a's [preparation manifest](inputs/controls/b4a_preparation.json) is prospective,
not an execution grant. `ecm.b4a.runner` preserves finite issued-cell reservations,
checks raw outputs and supervises owned process groups. `ecm.b4a.plan` requires
integrated-source Stage Q before preparing Stage A. Scalar C/GMP, OpenMP teams
and selected schedules, and B12 processes are distinct arms. No B4a speedup is
recorded.

The optional [NEON v3 preparation](inputs/controls/b4a_neon_preparation_v3.json)
replaces 12 queue-size cells with one 180 wall / 360 CPU screen; A totals 1,695/6,420.
Arithmetic-only mpn controls, same-layout scalar controls and complete hybrid
paths are separate. Raw interleaved batches/QoS/checksums are retained. This
prototype now has a negative measured complete-path verdict: the hybrid costs
2.27–3.14x the B4a scalar GMP baseline and is closed without integration. See
[the screen results](RESULTS.md#b4a-optional-ecm-neon-screen-4-november-2026).

## Commands

From the repository root:

```sh
make -C v2 benchmark WARMUP_SECONDS=3 REPETITIONS=9
make -C v2 benchmark-phase-two WARMUP_SECONDS=3 REPETITIONS=9
```

Focused Make targets include `benchmark-phase-three-siqs`,
`benchmark-phase-three-sss` and `benchmark-phase-three-parallel`.
Read the chosen runner before starting it; a command here does not authorize
a new campaign. Historical protocols retain their original source pins and
accounts. Replay from the pinned revision, or freeze a new current-source
comparison with its own identity.

## C10a-01 integrated handoff

The [coupled-default decision](RESULTS.md#c10a-01-coupled-polynomial-defaults)
records calibration, complete-call feasibility and limitations. Reusable runners
and protocols live in `qs/c10a01/`; required numerical inputs and literal
controls remain versioned. Historical measurements use candidate `4b9a616`
and control `0076e256871722d52d849ab344152e0a7535c2ce`; the 65-digit terminal
handoff is `d37b809104c9bfd727c0ba0994121c9060a322ec`. Replay a frozen
experiment from its pinned checkout. Its source guards intentionally reject
current automatic-default substitutions. The separate A7 compatibility
manifest preserves explicit E1 arms and grants; it launches no E1 execution.

Detailed research, source inventories, raw results, interrupted calls and
cleanup manifests are retained locally at
`v2/audit/archives/c10a01-20261103/`. This archive includes the verified evidence
chain, relocated upstream material and temporary-state captures. Historical
paths in sealed receipts are preserved; the relocation manifest maps them to
the archive. Worktree deletion does not discard that evidence.

## Find an experiment

| Folder | Contents |
| --- | --- |
| [suites/](suites/) | Phase-one/two suites, validation, regressions and shared corpus builders |
| [pm1/a6/](pm1/a6/) | Pollard p−1 tuning, reuse and production comparisons |
| [ecm/p41/](ecm/p41/) | Verified PRAC kernels and full ECM campaigns |
| [ecm/p52/](ecm/p52/) | Programs, pairing, wheels and realistic ECM portfolios |
| [ecm/b3/](ecm/b3/) | Production chain integration, coverage and recovery |
| [ecm/ecm/](ecm/ecm/) | Kernels, integration and candidate bakeoffs |
| [ecm/c3/](ecm/c3/) | ECM allocation research, protected handoff and frozen complete-call study |
| [ecm/c6/](ecm/c6/) | Chain catalogs, executors and cost studies |
| [qs/phase_three/](qs/phase_three/) | Relation engines and collector/pipeline studies |
| [qs/p38/](qs/p38/) | Capacity, collector and matrix experiments |
| [qs/b1/](qs/b1/) | QS/MPQS/SIQS calibration and width studies |
| [qs/c1/](qs/c1/) | Large-prime feasibility and implementation studies |
| [qs/c9/](qs/c9/) | Source-derived large-prime yield, adaptive storage and complete-factor economics |
| [qs/c9a/](qs/c9a/) | Independent useful-yield/admission/graph/record policies, immutable control, bounded captures/replays and staged complete-cost preparation |
| [qs/c10/](qs/c10/README.md) | Nine-source collection study, exact polynomial oracles, scoped 40/50-digit plan acceptance and C10a follow-ups |
| [qs/c10a05/](qs/c10a05/) | Fixed collection/solve pacing, six-source reconciliation, finite resume oracles and scoped 50-digit complete-cost acceptance |
| [qs/c10a05_plus/](qs/c10a05_plus/) | Frozen 51-digit default-scope extension, 55/60-digit feasibility limits and charged fresh completion evidence |
| [qs/a7/](qs/a7/) | Frozen comparison arms and reconciliation |
| [primality/a10/](primality/a10/) | Primality dispatch and validation |
| [infrastructure/](infrastructure/) | Arithmetic backends, parallelism, sieves and performance audits |
| [support/](support/) | Snapshot loaders and independent arithmetic oracles |

## Package guides and evidence

[ECM](ecm/README.md) and [relation-engine](qs/README.md) guides explain those
study families. [Inputs](inputs/README.md) describes versioned corpora,
controls and immutable baselines. Detailed research stays local under
`v2/audit/research/`; public [results](RESULTS.md) summarize decisions,
commands and adoption limitations. Detailed reports and generated result JSON
stay local. Reusable runners belong here; required inputs remain versioned.

Write new captures, stdout, profiles and verification dumps under ignored
`results/<subject>/<experiment>/<run>/`. Make targets create timestamped
outputs; direct runners may require an existing output folder. Do not
force-add generated results, local journals or external source checkouts.

## C9a preparation and staged execution

`qs.c9a.source_compare` supports matched committed-library comparisons through
the same external harness. `archive_library` records runtime file hashes and
`load_library` verifies bytes before private-package imports; `prefix_cost`
includes setup, collection, checked stores and helper work. `measure_rotating`
requires at least three CPU/wall seconds of warmup per mode and retains nine
rotated samples. Complete calls use `launch_pinned`; the worker entry point is
`pypy3 -B -m v2.benchmarks.qs.c9a.source_compare --worker REQUEST.json`.
The request contains the frozen cell and optional archived library; the driver
binds source identity and validates results against the fixture. Do not
substitute current code into a historical identity. Run performance work only
under the shared quiet lock and a declared finite cumulative ledger.

The final continuation uses the versioned C9a corpus, exposed_60_0/exposed_70_0,
seed 104729, list scores, `presieve+unroll4+parity_two` and the frozen C9a
configuration with recompute_prime_limit=0. Its new 2,048-block comparison
(`ebb35fa` / `c8168dc`) has nine favorable samples at both sizes; the full60
pair takes 159.519/132.247s with identical mathematical counters. Both timing
screens fail, so the raw difference is exploratory. The separate 9,000s-per-arm
full70 policy comparison on shared `891eda5` completes in 2742.095/1842.083s
(C0/C9a), with mixed timing validity. Neither is population confirmation.
Final checks: 1,113 tests (9 skipped), lint and 243 benchmark imports.
Prospective plans, exact invocation receipts, pinned settings and worktree
evidence locations are in local `v2/audit/c9a/optimization-83-89.md`;
final generated evidence is under `results/c9a/hit-words-89/`. Immutable
identities must not be reused. This continuation launches no further campaign.

New C9a analyses use `observational-v2`: the old `timing_valid` field retains
its historical 15% heuristic for provenance but is a diagnostic warning,
not a veto on otherwise validated timings. `resource_valid` separately records
real production resource/recorder compliance; instrumented data stays separate.
`summarize(..., legacy_timing=True)` explicitly reproduces the historical
analysis exclusion. New reports retain canary-warning counts, independent-modulus
uncertainty and all failures. Calibrate future timing decisions with unchanged
code and matched references; no universal percentage replaces that analysis.
Post-correction mainline publication checks pass 1,114 tests (9 skipped), lint
and all 243 benchmark imports from committed files only.

The final `180576c` matched pair uses flat queues in both arms and the literal
prior incumbent/`cost-report` configurations. On one exposed 60-digit input,
raw C0/C1 times are 268.807/230.364s. Both exact factorizations finish within the
same 900s/work/storage grants; unchanged terminal semantic counters and work
are verified against each arm's prior run. Both timing screens fail, so the
14.3% raw difference is qualified and is not adoption evidence. See
`results/c9a/final-pair-76/` and `v2/audit/c9a/verification-77.json`.
Historical invocation under the shared quiet lock:
`pypy3 v2/audit/c9a/run_optimization65.py execution final-pair-76 1900
pypy3 -B v2/audit/c9a/final-pair-76.py`.
The immutable identity cannot be reused. Final committed-only checks pass
1,084 tests (9 skips), lint and 242 imports. No additional campaign follows.

The waste-removal bundle on `f28fd61` has matched, validated component
measurements against its parent `57b40ad`. After at least three seconds of
warmup per mode, nine samples of 128-block prefixes at 50/60/70/80 digits
have 22–32% lower median whole-prefix time and identical serialized stores,
positions and divisors. The 80-digit prefix has no retained atoms; this does
not establish useful large-input yield or complete-factor improvement.
An actual-score scan has 55% lower median cost; the 26,862-atom historical
graph replay has 23% lower median time and about 1.2 MB less live GC memory.
These component gains are not additive. Local receipts:
`results/c9a/waste-components-67/`; reproduction:
`pypy3 v2/audit/c9a/run_optimization65.py measurement components-67 680
pypy3 -B v2/audit/c9a/measure-waste-67.py` under the shared quiet lock.
The receipt name is immutable and cannot be reused.

The subsequent whole 60-digit comparison on `359e935` finds correct factorizations
in 316.0/295.6/250.5s for the archived incumbent, optimized incumbent and C9a.
Both incumbent screens pass the revised timing policy; C9a's stable post-run
sentinel is 17.4% faster and fails the unchanged 15% drift gate. Its raw result
remains qualified. A targeted actual-event queue replay then rejects packed
64-bit fields: 77.4ms versus 42.2ms for tuples. Flat unsigned-word triples take
41.3ms with compact storage and replace that representation.
The distinct experimental `--profile scan-report` adds the existing exact
fused scanner to `cost-report` while preserving its other settings and all
pre-existing kernels. `cost-report` and automatic configurations retain their
policies. Nine warmed integration samples at each size preserve exact stores,
positions and divisors. At 60 digits flat queues improve 8/9 observations over
packed fields; adding fused scanning improves 7/9 over flat-only, while its 70-digit
median is worse. Its declared selection gate fails and is preserved. Keep
`scan-report` optional; the final current-source pair uses `cost-report` with
flat queues in both incumbent and candidate. This shared change requires a new
matched pair rather than comparing a flat candidate to an old packed control.
Local records: `results/c9a/whole-cost-70/`, `queue-replay-73/` and
`v2/audit/c9a/integration-74-plan.json`.

The worker also supports the separately selected `timing_policy` value
`retire-rewarm-v1`. It preserves the immediate legacy post-run sentinel,
then releases the completed job, collects garbage and performs at least
three seconds of validated warmup before a second nine-sample sentinel.
Both screens, all warm work and cleanup costs are recorded. The original
15% drift/spread rule remains unchanged. Historical freezes retain the
legacy policy; a revised policy requires a new prospective freeze and a
matched harness for every source. The optional launcher `execution_root`
permits a verified archived library with that same shared harness.

The new expanded arm is prepared by `freeze --extended` under
`c9a-expanded-yield-v4`, after executable correctness and committed-only checks.
The v2 and v3 protocols retain their identities. The expanded primary remains
one C0/C1 comparison with the same first-four-prefix stop and cumulative stage
ceilings; no run has been launched. Eight input sizes remain 50–80 digits, and
80 still has no complete-factor cell.

`qs/c9a/extended.py` provides six separately named reporting/SLP/endpoint/product
profiles, base/interval alternatives, a bounded observed-population Pareto
ranking function and a matched future-integration builder. Its initial
three-prime envelope admits the geometric B,2B,4B example within 8B³; this is a
populated starting hypothesis, not a calibrated optimum. Wider unobserved
reporting remains unknown in ranking. Changed bases and intervals require
their own resolved literals and eligible populations. Optional parameter work
uses a new decision/identity within the existing diagnostic allocation, not an
automatic Cartesian sweep or extra multi-hour campaign.
`freeze --extended --profile NAME` selects one of the six joint hypotheses;
its literal configuration, identity and fresh confirmation preserve that choice.
Observed credits are a screening aid; changed admission can change graph
closures, and a wider population must be measured before selecting it.
The separately identified `--profile bounded-report` challenger retains the
incumbent reporting allowance, proven three-prime admission and the expanded
mechanisms, while selecting bounded opaque staging and shape-based ownership.
It requires a new integration freeze; it does not revise the historical full
reporting receipts or increase their grants.
The subsequent ownership audit uses one unchanged reproduction and an end-state
census, followed by exact store replay. Its accounted-byte comparison holds
helper reservations constant; replay RSS and encoded snapshot size are not
factoring memory or speed measurements. Current in-memory bounded storage
charges shared slabs/contexts once and keeps packing/restore scratch explicit.
The separately identified `--profile cost-report` nominee keeps that envelope
and ownership policy, selects scalar XOR elimination and serial recovery, and
uses `rho-first-v3` with SQUFOF as a bounded fallback. It follows real-matrix,
observed-cofactor and shared/serial recovery
cost checks; it does not revise earlier `bounded-report` configurations or
establish a factoring win. Shared batching and panel solving remain selectable.

Built-in QS/SIQS now consumes private progress after each collection batch;
the public collector still provides full owned snapshots. The scoped return
replay compares these entry points under the same committed runtime and checks
identical stores, work and progress. Its mature-store cost reduction does not
establish a whole-factor gain; short almost-empty prefixes showed no benefit.
Keep JIT-off retention checks and explicit GC observations separate from
uninstrumented timings. See [scoped observations](RESULTS.md#c9a-preparation).

Subsequent diagnostics use PyPy's built-in statistical sampler with Python/JIT
frames and a pinned local reader. Calibrate overhead on identical work and
retain the resulting signatures; sampling shares are not removable-cost bounds.
Keep heap dumps, explicit GC and resource-observer interventions separate from
clean performance calls. A growing heap needs object/lifetime attribution;
RSS high-water alone does not establish a leak. The measured callback cost and
failed timing gates remain attached to the current scoped results.

The primary configuration uses serial recovery and in-memory storage. Threaded
hints and persistent spill are implemented selectable capabilities; exercising
them needs a separately frozen configuration and finite production-disk grant
in addition to diagnostic output caps. A DLP incumbent cannot replay a 3LP or
opaque stream as though it admitted that population. Future C10a integration
binds the same supplied committed base to both arms under a new identity; it
does not alter the active C10a worktree or adopt its current nominee.
`freeze --extended --integration PATH` accepts a preparation containing the
exact current `source_commit`, `corpus_sha256`, per-fixture serialized
`incumbents` and independently resolved `resolved` metadata. Both arms then
execute that same committed runtime with their literal configurations; C0 does
not load the historical control archive. `preparation.structural` accepts
per-size configurations for resolving that geometry, and fresh confirmation
uses the same per-size incumbent and a distinct input identity. These helpers
have not been executed for a C10a integration.

Preparation delivers code and certified inputs without running A/B/M/R/F/C.
The literal configurations and actual input multiplier/base bounds live in
`qs/c9a/extended.py` and `inputs/c9a/structural.json`. The former
`configuration.py` plan retains its historical identity. Detailed research,
the decision note and a concrete execution handoff are local in `audit/c9a/`.

```sh
pypy3 -m v2.benchmarks.qs.c9a --help
pypy3 -m v2.benchmarks.qs.c9a freeze --extended \
  --output v2/benchmarks/results/c9a/expanded-v4-freeze.json
```

Run the queued correctness and committed-only checks before freezing. This
expanded bundle's executable QA is deferred until C10a finishes. Freezing
requires committed, clean preparation and never starts a campaign.
A separately authorized execution uses `run --stage A --freeze PATH
--output DIRECTORY --decision DECISION.json`, then a recorded usefulness/cost
decision for each later stage. There is no run-all command or full 80-digit
cell. In the combined protocol, the first A invocation stops after four clean
60/65-digit anchor prefixes (410 seconds maximum worker lifecycle total).
`--continue-early` requires their recorded feasibility review and reuses them
inside the 32-call 50–80-digit primary screen. B1 can follow the four initial
calls directly; it does not wait for every larger prefix or a successful
control. The complete 60/62-digit B1 anchors, broader B2, regression R,
conditional 75-digit F and disjoint one-band confirmation remain separately
decided stages. No component-by-component wins are prerequisites.
`observer` performs nine matched one-block overhead pairs; optional
`replay` uses a maximum of two validated complete streams and eight slots.
Captured fixed populations cannot establish additional I/E yield.

The runner reserves warmup/end work, lifecycle time and output storage before
each worker, validates factors against parent-held certificates, preserves
censored/lost cells and separates recorder exhaustion from native limits.
`select-confirmation`, `prepare-confirmation` and `freeze-confirmation` select
one band before fresh sampling and preserve earlier charges. Fresh required
inputs are committed before their freeze. These commands do not grant
permission to execute the preparation-only task's future campaigns.

The combined envelope preserves the incumbent domain and proposes
`S=max(floor(sqrt(P0)),4B)`, `L=max(L0,16B)`, and `P=max(P0,32B²)`, clipped only
to the exact ordered endpoint product. SLP has a separate allowance and
reporting retains the incumbent ceiling. Each cell records resolved literals.
These settings make the boundaries explicit; no measured optimum is claimed.
The current mainline/control runtime equivalence is recorded in
`inputs/c9a/control_equivalence.json`. A later runtime integration needs a new
matched identity. This QS study is not global portfolio acceptance for uniform
60/80/100-digit integers; balanced 60/70-digit completion must not regress.

## Completed A1b review

The [final decision](RESULTS.md#a1b-existing-fixed-score-review) retains current defaults.
[Original protocol](qs/a1b_protocol.md) and [55-digit continuation](
qs/a1b_continuation_protocol.md) preserve literal inputs, source freezes and
charges, including prior failures. These are terminal historical runners;
restore their archived evidence for audit, and do not rerun measurements.
Source-only verification requires the frozen continuation checkout at
`cffe8c9`, including its original source paths and pinned interpreter:

```sh
pypy3 -B -m v2.benchmarks.qs.a1b_continuation verify
```

## Structural migrations

The former `v2/studies/` collection is preserved in
[pinned Git history](https://github.com/nishanth17/factor/blob/23458a52e409add326c9fd63cf1f322c6e605569/v2/history/README.md). Its retired C10a-04 orchestration
replays from the original revision with unchanged source freezes. Only the
tested schedule and preliminary decision helpers remain in
[c10a04](qs/c10a04/README.md); this cleanup changes no experimental verdict.

[layout_migration.json](inputs/controls/layout_migration.json) records moved
paths, source hashes and exact relocated bytes. Accepted structural migrations
are distinct from a changed experiment. Frozen loaders retain private module
names and recorded compatibility chains; newer production defaults do not
repin an old measurement. Current modules use the grouped package paths shown
above. For syntax without a measurement, use a runner's `--help`.

The [earlier guide](https://github.com/nishanth17/factor/blob/24ff153d26ada2ec4beeead07000d183e94fd355/v2/benchmarks/README.md)
preserves older command/layout notes and numerical summaries.

B12/F4 preparation provides `ecm/b12_f4/runner.py`, `inputs.py` and the prospective
`inputs/controls/b12_f4_preparation.json`. The driver
requires a later runtime-admitted freeze and separates fresh CLI complete cost
from retained-context calls. S0 uses the pinned committed incumbent; S1/P2/P4
expose the new executor and M0 is its separate serial manifest equivalent.
Detailed source review, protocol, budgets and queued QA handoff are local under
`v2/audit/b12_f4/`. Runtime source `8a2bff7` passed QA and exploratory startup
and larger-work screens; B12/F4 and E1 remain open. See the scoped observations
in [RESULTS](RESULTS.md#b12f4-larger-work-headroom-screen-4-november-2026).

`python -m v2.benchmarks.ecm.b12_f4.headroom FREEZE RECEIPT_DIRECTORY` analyses
fixed-work receipts without importing factoring code. It checks declared curve
coverage, proper divisors and equivalent search results, and keeps warm-call
latency separate from whole-cell CPU including warmup. Failed/missing cells
remain visible. It does not turn a one-observation screen into a performance
claim. Use PyPy 3.11 for the runtime driver.

B12/F4 option preparation now includes bounded packet size, action polling,
private metadata/decoded caches and checked stage queues. The runner accepts
explicit per-cell `settings`/`rule` overrides from a later pinned freeze;
`P<count>` forced diagnostics must match that cell's declared count. Wider
counts still require explicit settings and a separately funded protocol.
`inputs/controls/b12_f4_options_preparation.json` is prospective and cannot be
executed by the runner. Runtime Q precedes any option comparison.

`python -m v2.benchmarks.ecm.b12_f4.worker_sweep RECEIPT_DIRECTORY --output FILE`
keeps cold CLI lifetime and warm per-call results separate when selecting
exploratory count nominees. It retains failed/censored rows and excludes
instrumented arms from selection. Repeated timings on one modulus do not create
independent inputs or establish a portfolio optimum. `profile_runner.py` requires
an inherited held performance-lock descriptor; observers and clean timings have
separate identities. Detailed local CPU/heap findings: `audit/b12_f4/profiles-v1/`.

`ecm/b12_f4/kernel_replay.py` compares selected GCD/segment/kernel settings on
common explicit curve seeds while binding replay IDs to both configurations.
It is a separate diagnostic contract, preserving the production RNG stream.
`parent_profile.py` records bounded coarse inclusive/exclusive times for parent
planning and repeated metadata work; compare its observer cost on identical
work before interpreting it. Instrumented times are not performance evidence.
Both tools require a held inherited performance lock and frozen finite requests.

B12/F4 reuse evidence separates genuinely fresh component CLI lifetime from
retained-pool calls. Its local entry point is
`v2/audit/b12_f4/headroom_opt_v1/HANDOFF.md`; concise measurements and limitations
are in [results](RESULTS.md#b12f4-bounded-metadata-and-import-reuse-4-november-2026).
`kernel_replay` preserves explicit common curve seeds across parameter changes
without rewriting production manifest identity. `parent_profile` bounds coarse
observation and must be paired with a clean arm. Censored diagnostic calls keep
elapsed durations and failure charges; they never rank as fast complete calls.

For capture coverage audits, `dump_analysis.heap_summary(..., limit=None)` and
`cpu_summary(..., limit=None)` retain every histogram entry within the existing
input-size bound. Default summaries still display 25 entries and now expose
`omitted_gc_bytes` / `omitted_leaf_samples`; a truncated display cannot silently
stand in for a full histogram. These counts do not resolve inlined JIT operations,
allocation lifetimes or heap-root ownership. The current local coverage record is
`v2/audit/b12_f4/capture_coverage_v1/REPORT.md`.


The current F4 fast-path evidence uses resource/checkpoint v6 and the existing
explicit per-cell settings interface: `budget_mode`, `stage_two_cache_bytes`,
`bind_context`, `packet_curves` and `packet_policy`. All default off/reference.
Current source `b62ac7a` passes full committed QA. The local current entry is
`v2/audit/b12_f4/headroom_impl_v2/HANDOFF.md`; [results](RESULTS.md#b12f4-checked-fast-paths-and-complete-cost-screen-4-november-2026)
separate warm component gains from inconclusive cold CLI and the small factoring
pilot. Before increasing curve quotas, preflight `settings.checkpoint_bound(count)`
and simultaneous owned buffers; a large time/work grant cannot fund a missing
checkpoint reservation. Historical freezes and refused cells are immutable.


The larger-quota follow-up is recorded at `v2/audit/b12_f4/long_quota_v2/HANDOFF.md`.
It uses the same committed runtime with a checked 5 MiB checkpoint grant and
blocking-wait cold timing. [Scoped results](RESULTS.md#b12f4-512-curve-cache-amortization-4-november-2026)
keep the prior F4 control, current options-off and packet/cache arms separate.
A recorder permission error remains fully charged, with explicit late exit proof;
no unfavorable timing is selectively rerun. Warm reuse benefits do not establish
first-factor or complete-factor latency gains. Root-lineage-aware complete-call
feasibility precedes engagement calibration and fresh confirmation.


Current selection-integration work uses source-pinned training input
`inputs/controls/b12_f4_selection_v2.json`; its cost/settings anchors are unchanged
from v1, with bounded same-path size interpolation and incumbent serial portfolio
declines. Frozen v1 sources/inputs/results remain separate. The subsequent targeted
comparison below measures the revised policy; old end-to-end timings remain
under their original source identities.
The local `v2/audit/b12_f4/selection_integration_v2/HANDOFF.md` records focused
validation and passing full committed-checkout QA (`4a2f051`: 1,308 tests,
9 optional skips, lint, 262 imports and source-pin admission). The computation
lock was released at that QA checkpoint; subsequent targeted validation is
recorded below.

Current complete-cost comparison entry point:
`v2/audit/b12_f4/master_comparison_v1/REPORT.md`, `ALL_REGIMES.md` and `HANDOFF.md`.
All 33 recommended regimes were compared with committed master `0efaba1` using
candidate runtime/benchmark `538462a`. Stock numerical fallback and QS checkpoint
settings remain literal. Separate cold CLI and retained-context endpoints cover
4,384 process cells / 6,568 timed calls, preserving refusals and uncertainty.
See [results](RESULTS.md#b12f4-actual-master-complete-cost-comparison-5-november-2026).

Reusable `ecm/b12_f4/selection_calibration.py` fits cold/started/warm costs;
`selection_analysis.py` resamples pool/modulus clusters and preserves censored
quantiles. `selection_inputs.py` generates bounded certified enriched inputs
separately from unconditioned uniform panels. `selection_child.py` runs the
source-pinned process request and preserves work/CPU charges even when result
construction raises. Optional benchmark refusal recording reconstructs the whole
input as unresolved rather than inventing partial progress. Runtime remains PyPy
3.11; controllers and text analysis are separate from factoring measurements.

Committed loader inputs include `inputs/controls/b12_f4_selection_v1.json`,
`b12_f4_selection_resolved_v1.json`, `b12_f4_master_comparison_v1.json`,
`b12_f4_master_uniform140_v1.json`, `b12_f4_master_uniform140_resource_r2.json`,
and `inputs/corpora/b12_f4_master_comparison_v1.json`. The resource revision
preserves prior charges and changes no per-call treatment. Preserve earlier
confirmation/R64 inputs and evidence under their original identities.

Final committed-only checkout `20e6681` passes 1,287 PyPy tests (9 optional
skips), full lint and 262 benchmark imports. Its receipt and exact commands are
in the local handoff. The computation lock is released. No additional performance
campaign or default promotion is queued by this report. B12/F4 remain open and
E1 stays deferred. That source leaves exact-cofactor coverage and the balanced
guardrail unresolved; the targeted comparison below addresses cofactor coverage
without establishing the balanced guardrail.

The targeted cofactor-policy comparison uses committed benchmark/helper source
`9b7eaeb` against actual master `0efaba1`, with the native implementation
unchanged from `10f64d5` / `4a2f051`. All 1,248 cells / 1,838 timed factor calls
validate. Nine fresh cold samples and three warm pool lifetimes × three samples
per primary modulus preserve separate endpoints and full failed-call charges.
See [fresh results](RESULTS.md#b12f4-fresh-cofactor-policy-comparison-5-november-2026)
and the local `v2/audit/b12_f4/targeted_policy_v2/REPORT.md`, `TABLES.md`,
`resources-r2.json` and `HANDOFF.md`. The lock is released; no further run or
default promotion is queued automatically.

Reusable `ecm/b12_f4/targeted_inputs.py` adds bounded certified calibration
primes, direct/recursive enriched inputs, unconditioned uniform integers and
cheap-exit controls. It requires PyPy 3.11, a frozen policy, a new output path
and an inherited held shared-lock descriptor. Its CLI is:

```text
pypy3 -m v2.benchmarks.ecm.b12_f4.targeted_inputs \
  --phase confirmation --seed SEED \
  --policy-freeze NEW_FROZEN_POLICY --output NEW_CORPUS
```

Generation/certification is runtime work: reserve it before execution and never
replace an exposed corpus. The committed loader inputs are
`inputs/controls/b12_f4_targeted_policy_v1.json`,
`b12_f4_targeted_policy_v2.json`, `b12_f4_targeted_selected_v1.json`,
`b12_f4_targeted_confirmation_v1.json`, and
`inputs/corpora/b12_f4_targeted_calibration_v1.json` /
`b12_f4_targeted_confirmation_v1.json`. The selected profile was committed
before fresh confirmation generation; only its 81-digit anchor was fitted.
Committed-only `9b7eaeb` passes 1,311 tests (9 optional skips), lint and 263
benchmark imports. Later report changes are documentation only. Historical
freezes, refused stock checkpoints, all charges and analysis corrections remain
local and immutable. B12/F4 stay open, including the balanced guardrail.

Automatic default integration now uses packaged production policy
`v2/execution/ecm_worker_policy.json`, copied from the frozen selected profile
without changing costs or nominees. Current direct library contexts can use
`v2.execution.ecm_auto.selected_context`; old source-pinned benchmark profiles
still belong to their historical commits. Use explicit `ecm_executor=None` for
serial numerical oracles and controls. The normal CLI's `--ecm-workers serial`
disables process selection while keeping declared default tiers/grants.

No new timing claim accompanies this wiring. The [adoption record](RESULTS.md#b12f4-automatic-default-integration-5-november-2026)
retains pending guardrails and cold/CPU losses. Local validation/charges:
`v2/audit/b12_f4/default_adoption_v1/`. Historical freezes stay immutable.

`ecm/b12_f4/adoption_profile.py` is a static maintenance helper. It transfers
unchanged measured rows with new integration source pins, keeps the reference
immutable and labels transferred costs as training estimates. Source repinning
is not new performance confirmation. After a deliberate code change, use a
reviewed measured reference and expected SHA, package into the production JSON
and update exactly the adapter policy constant, then perform locked correctness
QA. Existing automatic checkpoints require their original committed source.

Final committed-only default-integration checkout `094ab1d` passes 1,337 tests
(9 optional skips), full lint and 264 benchmark imports. Its runtime files are
implementation `0c4cd18`; later changes fix legacy test-fixture intent only.
All source/default/API/checkpoint changes are validated. No new-source
performance measurement or balanced-completion claim is made. The shared
computation lock is released.

B4a's H3 integration preserves historical preparation protocols and evidence.
Historical work frontiers in its runners use the recorder adapter, while native
production ownership follows root wall/CPU/RSS resources. Existing native cost
and engagement tables need revalidation on the combined source; a new protocol
identity and native build/correctness admission must precede further timing.

B4a Step 1 corrects the live owned-group CPU observer to convert Mach ticks
using the host timebase; process totals include native threads once. The new
fixed-curve and injected-stop checks are correctness admission, with no timing,
profiling or tuning. Team admission requires a project-local OpenMP runtime;
the previously observed Homebrew runtime is excluded from this Step 1 scope.

### A7a gated preparation

The isolated A7a branch provides `coverage_plan.prepare(identity, reference_source,
folder)` to construct the proposed G2 manifest without factoring. The reference
source is a full committed mainline hash, not a working-copy path.
`stage_driver.validate(plan, approval)` checks exact source/corpus bindings,
complete endpoints, coverage, configuration caps and whole-stage reservations.
The approval object names `stage`, `plan_sha256=stage_driver.digest(plan)` and
`approved=True`; it must reflect explicit approval of that exact stage.
`stage_driver.execute(plan, approval, output)` records issued attempts before
running and refuses automatic retries of unfinished work. It starts no successor.
The separately certified `inputs/a7a/confirmation_g4.json` corpus is reserved
for three/six/nine-input confirmation; generation is exclusive and bounded.
Benchmark observers record parent stages, worker service/queue spans and
minute-level progress. After the G1 calibration and explicit addendum, worker
active/queue-wait/publication spans are required on both arms of G2H/G3
process experiments and disabled for G4 confirmation. The stage driver,
combined runner and direct cell entry point reject conflicting settings.
Historical cells retain their actual observation settings.

G2H includes independent packet references through ten workers, matched
family-affinity comparisons, exact grouped marking charges and an explicit
byte-stamp collector selector. The requested byte/native remeasurement uses
complete cold factorizations at 50 and 65 digits, three independent paired
inputs per band and matched factoring/interpreter hash seeds. Clean timings
exclude CPU/heap captures; timeline tables and full evidence remain local.
See [the execution specification](A7A_EXPERIMENT.md) for the protocol and
gates. No automatic factoring defaults are changed.

G2H closes with a separate intermediate/final fixed-work bridge: three inputs
at each of 50/65 digits, three interleaved repetitions per source/input, exact
relation signatures and scanned positions. Its requested Tier 1 criterion
checks aggregate collector-time ratios within roughly 3%; cold actor times
and default-path diff touches are also reported. This is not a statistical
equivalence or full-factor speedup claim. G3 remains separately gated.

### B4a native admission continuation (9 November 2026)

Committed A7a/H3 source `0f2fee3` passes scalar/pthread builds, 1,712 tests
(20 optional skips), lint and 308 ordinary imports. The new owner creates/joins
pthreads per slice and preserves process CPU accounting without a thread
surcharge. Warm fixed-work calibration at actual 4/5/6-limb moduli is exploratory
and supports no adopted speedup. Its CPU profiler attempts failed PyPy timer
handling and recorder output; invalid profiles and every charge remain local.
No repeated diagnostic campaign follows. Detailed matrix, build provenance,
research and next decision are in local
`v2/audit/b4a/native_admission_research_20261109/`. Historical OpenMP freezes do
not authorize a current pthread performance campaign.

### B4a Phase 1 whole-native screen (9 November 2026)

Whole-classical `c-gmp-full` execution is admitted by committed-only QA on
`fa2a4cc`: 1,741 tests (20 explicit optional skips), lint, 308 ordinary imports
and scalar/pthread builds. All 20 new native methods execute, including strict
recovery and canonical/history resume. The fixed-work screen compares current
Python, exact step-1 Python/native controls and full-native scalar/T1/T2/T4,
with three independent inputs per 60/80/100-digit band, four bounds, separate
cold/warm lifetimes, start/end A/A and separate phase diagnostics. All measured
calls agree. Scalar regressions and large warm drift are retained; scoped cold
parallel gains do not establish default adoption or complete-factorization gains.
Local handoff, all raw rows, source freezes, binaries and exact accounting:
`v2/audit/b4a/phase1_20261109/`. The previous checkpoint-design stop is resolved;
its stopped report is archived unchanged. No automatic numerical/dispatch
policy changes, repeated diagnostic campaign or mainline integration follow.

### B4a Phase 2 component selection (9 November 2026)

The corrected actual-child query and checked build-prepared CFFI ABI remove
measured driver/first-use overhead on explicitly selected native paths. Exact
numerical work, semantic GCD/recovery, poll locations and defaults are unchanged.
Owned-limb division remains disabled after an inconclusive complete-path
comparison; generic O2 remains the build choice after O3, exact-M4, LTO and
independently trained PGO comparisons. The complete exact-M4 SME
pipeline loses to both scalar controls and is not integrated. Reusable kernel
probes are in `ecm/b4a/`; explicit native build commands and identity checks are
documented in [the native guide](../ecm/native/README.md).

Final source `b620d6f` passes committed-only ordinary and optional-limb full
suite/lint and 308 benchmark imports. One final cold matrix covers three
independent inputs per 60/80/100-digit band, four bounds and Python/C1/selected
scalar/T1/T2/T4 paths. Separate 80-digit warm anchors retain explicit history
uncertainty. Batch times include eight curves; derived cold per-curve times
amortize interpreter startup, first loading/preparation and shutdown. These
are component screens, not fresh full-factor adoption evidence. Phase 3 owns
worker/dispatch tuning and recalibration. Literal freezes, complete cost tables,
observer preflights, stopped stages and all charges remain local at
`v2/audit/b4a/phase2_20261109/PHASE2_HANDOFF.md`.

### Remaining B4a native ECM request (9 November 2026)

`ecm/b4a/complete_batch.py` compares Python, scalar GMP, real B12 processes
and persistent pthreads. Fixed-work tuning uses 37 curves with uneven tails;
fresh calls stop at split or quota. Cold includes startup/preparation/shutdown;
warm retains declared owners and records close wall separately. CPU includes
threads once and live/reaped children. Censored work receives no affected ratio.

The scoped explicit choice is generic O2/ordinary GMP with coalesced unit yields,
scalar 256/pthread 128, and four threads/dynamic/chunk 1/capacity 32. Versioned
inputs are `inputs/corpora/b4a_remaining_native_confirmation_v1.json` and the
disjoint `b4a_remaining_native_pilot_v1.json`. Certificates validate outputs
outside the engine. Conditional 3/6/9-input comparisons, cheap-path costs,
full QA, precise H3/B12 dependency and all failures/charges remain local at
`v2/audit/b4a/remaining_native_ecm_20261109/DELIVERY.md`. No default, population
or balanced-completion adoption is implied.

### Native coordination/OpenMP phase (10 November 2026)

The native coordination/backend phase is complete. A real benchmark-only
OpenMP executor uses the provided LLVM/libomp 22.1.8, `-fopenmp -lomp` and
parallel/for worksharing over the same whole-curve `ecm_slice` kernel. Requested
counts include the caller; constrained teams refuse before arithmetic. Private
contexts drain before publication/close, while libomp's parked threads and DSO
have process lifetime. The build uses an explicit installed SDK override.

The two-anchor, three-input 1/2/4-thread static/dynamic comparison preserves
37 fixed curves, scalar 256/team 128 and compiler controls. Runtime/compiler
contrasts are inconclusive under the frozen intervals and A/A gates. One
small refinement supports a limited 4.5% deep-cold passive-OpenMP advantage;
warm/broader results remain inconclusive. Short-active waiting increases CPU
without an established wall gain, so passive waiting remains experimental.
Separate pthread signaling is removed after an inconclusive matched screen.

Keep the existing explicit generic-O2/ordinary-GMP/coalesced recipe:
scalar 256, pthread 128, four/dynamic/chunk 1/capacity 32. No default, merge or push.
H3/B12 child-CPU accounting and combined-source engagement recalibration remain
integration dependencies. Broad fresh confirmation is outside this phase.

The benchmark-only `ecm/b4a/omp_owner.py` supplies the whole-curve challenger.
Cold includes fresh interpreter/import/preparation/output/shutdown. Common
warm API time is separate from owner CPU/cleanup and telemetry-inclusive owner
wall. The refinement also measures request/output/IPC roundtrip. CPU counts
native helpers/idle/close once. Three inputs and A/A are exploratory evidence;
no population/p90 or broad factorization-adoption claim follows. Current costs,
all receipts and exact separate expenditure:
`v2/audit/b4a/native_backends_20261110/DELIVERY.md`.

### B4a 3P production integration and tuning (10 November 2026)

The explicit whole-curve OpenMP owner now lives in `v2.execution.ecm_openmp`;
the benchmark import is a compatibility re-export. `ecm/b4a/production_batch.py`
exercises real bounded portfolio calls with retained Python/B12/scalar/native
owners. H3 observations already supply seconds; benchmark cleanup explicitly
reaps its owned spawn runtime helper after the unchanged B12 owner closes.

Integrated fixed-schedule cold/warm costs, per-family CPU/heap diagnostics and
a finite eight-recipe team screen retain generic O2/GMP/coalesced scalar 256,
team 128 and four/dynamic/chunk 1/capacity 32. Pthread remains the simpler eligible
runtime under input uncertainty and measured drift; OpenMP is still optional.
Demand-sized contexts remove unused allocations without an established timing
win. No additional metadata/arithmetic rewrite is supported by these profiles.

Current complete costs, CPU/RSS/startup/close, failed searches, recovery,
cheap guards, cancellation, failures and exact separate charges are local in
`v2/audit/b4a/production_3p_20261110/3P_HANDOFF.md`. These are exploratory
integration/tuning results. Fresh 3F and broad balanced completion remain
unexecuted; no routing/default, population/p90 or fresh adoption claim follows.

### B4a post-integration native tuning (11 November 2026)

The explicit backend retains signed stage-two submul, a private wide numerator,
GMP's supported division API and checked root-query transport. Thirteen measured
mechanism decisions retain generic O2/coalesced scalar 256/team 128 and pthread
4/dynamic/chunk1/capacity32. No numerical/routing/default change occurs.

A 648-call exposed panel compares current Python/B12/native scalar/pthread with
entry native controls on three independent inputs per 60/80/100 band, both
9/37-curve shapes and cold/warm lifetimes. There are no resource censors.
Deep warm pthread/entry on six ECM inputs is 0.945 [0.901, 0.991]; most other
before/after cells are inconclusive. These are individual 98⅓% input-clustered
model intervals, with no joint, fresh, population or p90 claim. Successful
searches, paid peers and failed quotas remain distinct. Full CPU/RSS/close costs,
90 recovery cells, 96 cheap cells and raw uncertainty are preserved locally.

Actual-production CPU stacks, phase/census counters, cold/retained JIT summaries,
typed GC graphs and full malloc histories resolve the named costs. Warm native
heap activity is zero in the recorded reuse calls; every recorded native
allocation is freed at close. The private numerator adds 160 bytes/context in
the 80-digit capture. Waiting slots are not CPU fractions, and Python object
suballocation churn/JIT frames remain partly unresolved.

Implementation `0c7c327` passes 1,778 committed-only tests (14 optional skips).
Formatting-only `fb52b8c` preserves all test ASTs and passes full lint/format,
311 ordinary imports and root build readiness. Current tables, exact resources,
all losses/failures, ownership limits and the new unexecuted 3F proposal:
`v2/audit/b4a/post_integration_tuning_20261110/HANDOFF.md`.
Broader balanced completion has evidence-priced, separately unfunded grants;
it does not prevent valid affected-ECM confirmation. C3a/C11 must recalibrate
engagement/allocation before any automatic route changes.

### B4a renewed CPU/heap tuning (11 November 2026)

Implementation `08d4689` removes repeated cursor indexes and unnecessary
pthread notifications. `8263fbe` fixes backend-specific dylib install names;
normal, archived-QA and timing images now have identical instruction placement.
The matched six-input source-only deep pthread-four ratios are 0.959
[0.938, 0.981] cold and 0.939 [0.913, 0.966] warm. Scalar remains inconclusive.

A separate 252-call panel includes Python/B12/scalar/delivered-native controls
and current pthread-four/eight on six exposed ECM/failure inputs, with no
resource censors. Current-eight/delivered-four is 0.904 [0.888, 0.921] cold on
ECM cases and 0.915 [0.897, 0.932] cold on failed searches. Failed warm is
0.851 [0.747, 0.970]; ECM warm is 0.857 [0.644, 1.139], inconclusive. These are
individual 98⅓% input-clustered model intervals, without joint/fresh/population
or p90 coverage. Component and worker gains are not multiplied.

Use explicit pthread-eight/dynamic/chunk1/capacity32 as the sustained deep-work
candidate; retain four for shorter/CPU-constrained use. Eight costs about 30%
more CPU in the deep warm panel. Ten adds no useful gain. Matched OpenMP-eight
has an exploratory pooled warm ratio of 1.102 [1.023, 1.188] to pthread-eight;
cold remains uncertain, retaining the simpler pthread choice. No automatic
threshold, routing or numerical-effort change is installed.

New production stacks, sixteen validated raw GC heaps, actual sampled worker
CPU/action counters and JIT/GC summaries support the decisions. The duplicate
index peaks at 17,216 entries in a 32-context team and is removed; scalar owner
exclusive GC falls about 120 KB. Neither quantity is native memory or RSS.
Instrumented census durations are excluded from adoption timing. A recorder
failure and every other failure/charge remain local. All 108 successful
recovery calls and 120 cheap cells pass. Committed-only QA on `8263fbe` passes
1,781 tests (14 optional skips), lint/format, 311 ordinary imports and all three
native builds. Detailed current cost tables, exact resources, limitations and
the separate unexecuted 3F proposal:
`v2/audit/b4a/profile_reinvestigation_20261111/3P_HANDOFF.md`.


### B4a native thread oversubscription screen (11 November 2026)

Whole-owner pthread and supplied OpenMP teams now admit 1–16 workers with
checked capabilities, actual-rank work and unchanged resources/replay. The
pthread-only 8/10/12/14/16 screen completes 216 matched cold/warm failed-search
calls on three exposed 60/80/100-digit inputs, at 37 and 64 fixed curves.
No count above eight clears the prospective A/A and input-uncertainty gates;
retain the explicit eight-thread sustained recipe. Higher counts add CPU.
This is an internal count screen, not fresh factoring or population evidence.
No finalist stage, 3F run, routing or automatic-default change is performed.

Committed-only `cbdae41` passes 1,786 tests (14 optional skips), full lint,
311 ordinary benchmark imports and all three native builds. Exact per-input
costs, individual intervals, final-tail/allocation evidence, thermal limits,
all failures and separate new charges remain local:
`v2/audit/b4a/oversubscription_20261111/OVERSUBSCRIPTION_HANDOFF.md`.


### B4a final 3F execution (delivered, 12 November 2026)

The new finite confirmation driver and separate integration observer are under
`v2/benchmarks/ecm/b4a/`. They preserve mathematical parameters, serialize known
fixture labels outside runtime calls, settle complete owner CPU through `wait4`
and compare canonical published QS prefixes. Sparse Mach thread CPU/state reads
are confined to the observed integration lane. Current request, priced protocol
and source/build/recipe freezes remain local in
`v2/audit/b4a/confirmation_3f_20261111/`. Current results and readiness are
recorded in `3F_HANDOFF.md` there and summarized below.


### B4a native boundary closeout (12 November 2026)

Executable `6a34003` retains coarse observed C segments, native metadata/index
refill, accepted catalogue/plan reuse and lazy optional imports. Clean exposed
60/80/100-digit comparisons keep cold one-shot and retained ownership separate.
Later peer-refill and combined Python-math import challengers pass exactness
admission but establish no useful complete-cost gain. Current conditional
ceilings include combined small costs; required exports, resource checks and
negative cache results are retained explicitly. Operation CPU shares are not
critical-path wall or promises of removable GMP time.

On the exposed 80-digit deep quota, actual pthread returns fall from 2,414 to
92, including metadata returns from 1,076 to one, with identical manifests and
completed curves. Counter overhead is separately admitted; these are mechanism
counts, not a fresh speedup or population result. Committed-only `3bb5a69` passes
1,805 tests (14 optional skips), lint, 317 ordinary benchmark imports and all
three native builds with identical instruction placement. The failed discovery
launcher, all raw evidence and charges remain local. Current cost/disposition
entry: `v2/audit/b4a/native_boundary_closeout_20261111/IMPLEMENTATION_CLOSEOUT_R1.md`.
Fresh 3F followed this implementation checkpoint; its scoped delivery is
recorded below. Automatic defaults and routing remain unchanged.


### B4a final fresh confirmation and integration (12 November 2026)

Fresh source `52aae12` completes 1,512 affected-ECM calls on 6/9/6 independent
60/80/100-digit inputs, both fixed anchors and separate cold/retained owners.
All six arms use that source; mainline cheap/integration controls separately
use pinned `98bf836`. No censors or A/A drift stops occur. Repetitions are
clustered by modulus; the pooled comparison uses six inputs per band with
equal band/stratum weights, excluding the extra 80-digit cohort.

| Pthread/B12 anchor | Cold ratio | Retained ratio |
| --- | --- | --- |
| Shallow, four threads | 0.399 [0.382, 0.417] | 0.387 [0.359, 0.417] |
| Deep, eight threads | 0.392 [0.310, 0.497] | 0.422 [0.236, 0.753] |

These are simultaneous-primary 99.5833% model intervals under the frozen
three-look/four-contrast rule; independent normal log input effects remain a
small-sample assumption. They support conditional affected-workload gains,
not population/p90 or a cold/warm blend. Deep retained 60-digit performance
remains inconclusive; three successful retained input comparisons are slower
with native. All observations and paid peer work remain in the current tables.

All 144 recovery and 144 cheap cells pass. Three balanced 60-digit pairs and
one conditional 70-digit pair complete with matching canonical QS prefixes,
unchanged numerical/execution identities, sustained parked native workers
with zero observed CPU advance and full join/context/metadata release.
The native 70-digit child takes 557.6 s versus B12's 515.9 s; these observed
QS-dominated totals are descriptive. No unresolved size-specific integration
question justifies further pairs. Live children retain full-tree observation
fallback, so clean childless ECM costs do not describe every integrated call.

Keep explicit generic-O2/ordinary-GMP/coalesced, scalar 256/team 128,
pthread four shallow/eight deep, dynamic/chunk 1/capacity 32. Applicable
committed-only QA passes 1,805 tests (14 optional skips), lint, 317 ordinary
imports and all three builds. All failures/charges and verified cache archives
remain local. Broader population/p90 and fully powered balanced promotion
remain unmet; no routing/default changes, merge or push. Current conditional
wall/CPU/RSS, startup, publication/waste and engagement inputs:
`v2/audit/b4a/confirmation_3f_20261111/3F_HANDOFF.md`.

### B4a automatic whole-native activation (13 November 2026)

Use `ecm/b4a/automatic_call.py` for one source-pinned cold normal default call,
`automatic_retained.py` for validated warmup/samples/final close, and
`automatic_integration.py` with the integration observer/comparator for real
ECM-to-QS handoff. They record actual backend, recipe, source/build identity,
workers/topology, reason, whole-native entries and per-job/tier decisions.
`production_batch.py` and `confirmation_runtime.py` also retain these receipts.

An intended-native request sets `require_native` and the expected worker/runtime
recipe. It asserts ordinary selection after the paid observation is saved;
it never forces, imports or warms native execution to satisfy a cold claim.
Fallback/not-engaged/mixed/wrong-runtime/zero-entry/history-overflow rows fail
clearly and stay in the data. Deliberate unavailable or unadopted ownership
cases declare expected Python/not-engaged and are guards, not native samples.
Below 40 and borrowed 80 are such guards in the adopted policy. Older immutable
controls use an explicitly labelled Python-event adapter, preserving source.

Fresh actual-plan comparison uses three/six/nine independent inputs, clustered
repetitions, cold A/A and at least three useful warmup seconds. Complete costs
include owner close and paid peer work. Inputs/certificates are versioned in
`inputs/corpora/b4a_automatic_20261113.json`; known factors never route work.
Local handoff, raw data, exact charges, cache retention and siqs consumer actions
are under `v2/audit/b4a/auto_native_activation_20261112/`. No native runtime
build or persisted cache is silently created by a normal factoring call.

## B4c native ECM polynomial continuation

The [short RNS transform results](RESULTS.md#short-exact-rns-transforms-at-wide-moduli)
report coefficient-level exactness, fixed-work scalar and pthread costs, and
separate whole Factor outcomes with actual native SIQS handoffs.
The [compact coefficient storage comparison](RESULTS.md#compact-coefficient-views-reconstructed-at-use)
records live ECM allocations, process peak RSS and five paired Factor calls.
The [70-digit mixed allocation comparison](RESULTS.md#mixed-hessian-and-ordinary-suyama-at-70-digits)
holds the SIQS handoff fixed while pricing pure native policies, mixed starts
and GMP-ECM. It includes exact replays through the native Suyama packet.

The [matched 140-start comparison](RESULTS.md#full-140-start-ecm-comparison-against-gmp-ecm)
holds native SIQS fixed and compares complete factoring with B4c, GMP-ECM,
and B4a on 80-digit inputs that reach the 72–77-digit child route.
The [packaged replay](RESULTS.md#packaged-140-start-b4c-route) retests
the same parents through both explicit Factor allocation modes.

## Explicit native SIQS shipping route

Build and select [the frozen native recipes](../qs/native_siqs/README.md).
Fresh eligible SIQS calls prefer an available checked build; `--qs-kernel python`
retains Python. Checkpoint calls and custom policies keep their documented route.
`pypy3.11 -m v2.benchmarks.qs.native_siqs N --seconds 60` uses that public
interface, records actual backend/build/recipe, and fails when unavailable.
Its `call_wall`/`call_cpu` exclude interpreter imports; use a parent whole-process
measurement for end-to-end costs. Shipped 60/70/80/90 recipes and their finite
whole-call integration panel are described in [RESULTS.md](RESULTS.md).
The [packed atom comparison](RESULTS.md#packed-atomic-relation-payloads-in-native-siqs)
measures peak RSS and complete parent latency with the larger recipe.
Historical matched source1668 timings are scoped to the exposed inputs and
three brackets, with startup/A/A qualifications; no population claim follows.
