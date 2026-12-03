# Factor policy

Start with [status](STATUS.md), then the [live backlog](ROADMAP.md).

## Operating rules

- Optimize complete-factorization wall time on the M4; report CPU and memory.
- Use the [declared workload](#scope-and-standing-directions): equal-weight random 60/80/100 digits and the balanced 60/70 completion guardrail.
- Preserve exact outputs, finite resources and checked resume; keep the PyPy fallback.
- Exploratory results guide what to measure next; only matched, fresh-input confirmation supports a performance claim.
- Use [evidence tiers](#evidence-tiers-and-sample-sizing) for internal decisions, default/dispatch changes and published claims.
- Give every run or measurement batch a question, deliverable, estimate, finite
  resources and declared exit gate. Preserve sustained-work stopping contracts.
- At each gate, record progress, commit tracked changes and follow the requested stopping contract. In [sustained optimization](#sustained-optimization), reports and phase checkpoints do not end the campaign.
- Follow [safe stop procedures](#experiment-design-and-prompt-review) for bounded tasks. In sustained work, estimate overruns and contradicted assumptions require reporting and reassessment, not automatic campaign termination.
- Use overhead-validated CPU profiles and heap/allocation analysis to guide implementation; refresh affected evidence when material changes or unresolved costs warrant it.
- Deliver an adopt/retain/reject/inconclusive decision when the stage's question is answered or its allowance ends.
- Follow the [shared performance-window rules](../AGENTS.md#task-isolation-and-the-shared-performance-window).
- Merge, push and automatic-default changes require the user's instruction.

The sections below define these rules and supply task-specific reference details.
Task plans select the applicable checks; they need not execute every reference
procedure. Explicit user instructions take precedence.

## Scope and standing directions

Work in `v2/`; preserve `v1/` and recorded historical decisions. Use PyPy implementing
Python 3.11, exact integers, integer roots and checked inversion. Keep canonical
results, backend-bound checkpoints and an exact Python fallback for optional
native backends. Python integers, gmpy2 and fused native kernels are separate
measured configurations; fail an unavailable explicit backend request clearly.

The objective is minimum complete-factorization wall time on the Apple M4 /
24 GiB / 10-core machine. Measure useful concurrency. Report aggregate CPU,
peak memory and startup/cancellation waste as secondary costs under finite
allowances; increased CPU can accompany an accepted latency gain.

The primary workload is uniformly sampled integers at exactly 60, 80 and
100 decimal digits, equally weighted across bands. Include primes and early
preprocessing exits with the same certainty contract in every arm. Sample
without conditioning on parity, compositeness, trial survival or known factor
size. Freeze corpora/seeds; report per-band median, p90 and completion, then
equal-weight summaries. Size independent-input coverage for p90 uncertainty.
Report trial-sifted survivors, smaller-factor strata and recursive composites
separately without changing the primary population weights.

Balanced-semiprime completion at 60/70 digits must not regress under matched
grants. Prespecify its paired completion/uncertainty decision and report latency.
Pending or inconclusive guardrails retain the baseline or a scoped opt-in path.
Near-term useful progress through 60–80 digits remains central; establish
100-digit feasibility before proposing large runs.

Count timeouts and unresolved cofactors as incomplete, retain their charges
and include them in completion denominators. Prespecify censoring-aware quantile
analysis. Report unidentified quantiles as bounds or unestablished, rather than
using successful calls alone.

For source-derived work, classify implemented controls, active worktree coverage,
retained losses and uncovered deltas. Trace upstream callers/build settings and
record source pins and access/read-depth limits locally. Establish local exact
invariants rather than inheriting upstream overflow or success assumptions.

B4a/B5/B5a may select one justified NumPy, fused arithmetic or C/CFFI backend
with a Python fallback. Disclose dependencies, conversion and complete costs.
Keep native prime generation self-contained: bundle C sources/build adapter,
validate the adaptation and retain its source pin locally. Compiler/CFFI and
optional OpenMP requirements must be explicit; avoid sibling-checkout or
installed external sieve-library runtime dependencies.

E1 combined confirmation remains Deferred. GNFS remains Deferred until H1 and
a coverage review activate A9. Individual tranches may ship through their own
gates. Runs need an authorized finite plan; default promotion needs the gates
below or a recorded explicit exception.

<a id="recorded-automatic-ecm-adoption-exception--5-november-2026"></a>

Current exceptions are in
[STATUS.md](STATUS.md#recorded-automatic-ecm-adoption-exception--5-november-2026).

## How to use the gates

- **Acceptance gate (A):** observable behavior required to close a TODO. Every returned split satisfies `1 < g < n` and `n % g == 0`.
- **Experiment gate (E):** comparison or adversarial checks required before integration/default changes. Correctness repairs require regressions and fault injection; their value does not depend on a speedup.
- **Phase exit:** the dependent production capability required by the next phase. Independent research can start when its own prerequisites exist.
- **Evidence:** retain source, command, corpus, seeds, environment, raw outcomes and decision per task under the [evidence layout](#evidence-layout).

### Performance promotion

Require zero correctness failures and matched finite work, wall/CPU, memory
and storage ceilings. For latency, freeze one machine-wide aggregate CPU grant
for both arms, appropriate to permitted concurrency. Report equal-CPU efficiency
separately if claimed. Include preparation, imports/conversions, failed attempts,
recovery, validation, shutdown and retained storage in complete-cost endpoints;
report owned-memory bounds separately from observed RSS.

A repeatable complete-run median/p90 reduction or completion increase can
qualify at any percentage. Use [evidence tiers](#evidence-tiers-and-sample-sizing),
fresh held-out inputs and a prespecified uncertainty analysis, normally a 95%
confidence interval supporting improvement. Report absolute/relative effects,
per-class outcomes, measurement-order/drift uncertainty and resource costs.
Apply the balanced guardrail in [scope](#scope-and-standing-directions); other
declared classes permit at most a 5-percentage-point completion regression.
Explain regressions and narrow adoption where needed; weigh benefit against
maintenance and arithmetic/resume risk.

Freeze sources, inputs, seeds, bounds, grants, metrics, stability/analysis rules
and regression limits before timing. Justify any change-specific minimum useful
effect prospectively; use no universal percentage-gain or canary veto. Calibrate
noise and rejection rules from A/A and matched controls. Treat correctness,
resource and recorder failures separately from timing warnings.

Inconclusive evidence retains the baseline. Preserve historical freezes,
failures and verdicts; reassess them under a new declared identity without
retuning on held-out inputs or automatically promoting production. Evaluate
component and complete-portfolio claims at their respective endpoints.

### Evidence tiers and sample sizing

Scale evidence to the cost of the decision and the size of the effect.

- **Tier 1 — internal and exploratory decisions** (screens, (a)/(b) choices,
  dropping candidates, opt-in paths): identical validated outputs, matched
  inputs/seeds and three independent inputs, compared against measured A/A
  noise. Decide when the difference is clearly beyond noise; otherwise take
  the simpler option. Revert if later evidence contradicts it.
- **Tier 2 — default or dispatch changes:** matched cold complete runs on fresh
  inputs in each affected band, sized by the rule below, with the protected
  60/70 balanced completion guardrail.
- **Tier 3 — published claims** (README/RESULTS numbers, p90): Tier 2 plus
  censoring-aware quantiles and enough fresh inputs for the stated precision.

**Sizing.** Match inputs, seeds and grants. Estimate sigma, the across-input
standard deviation of log(candidate time / control time), from initial paired
inputs. Use A/A measurements to estimate timing noise; A/A alone does not
estimate input-dependent differences between implementations. Start with
**three independent inputs**; extend to **six, then nine**, only while the
interval straddles the predeclared decision. Stop at nine and report
Inconclusive if needed. Freeze the analysis and extension rule before results.
Use approximately 98% intervals at each look: 98 1/3% gives at least 95%
overall coverage across the three looks for one comparison, by the union
bound, provided each individual interval is valid. Account separately for
multiple comparisons when making a joint claim. Declare distribution/model
assumptions; a small sample does not validate them automatically.

As a rough single-look 95% paired-t guide, three inputs resolve effects above
about 2.5 sigma, six about 1 sigma and nine about 0.8 sigma. Sequential intervals
are more conservative; these guides are not guarantees or a reason to assume
a particular sigma without measurement. Repeat an input only to estimate
within-input noise for calls under about ten seconds (three to five
repetitions); otherwise run each input once. Repetitions are not independent
inputs and must be analyzed as clusters.

Warm measurements need at least three seconds of validated warmup. Cold calls
use a fresh interpreter with no warmup and include spawn, import, JIT,
preparation, validation and shutdown. Keep instrumented runs out of clean
timings. Preserve censoring, completion denominators and guardrails; do not
turn timeouts into exact completed times or discard them to form favorable
ratios. Apply the revised sizing prospectively, preserving historical freezes.

## Dependencies and priority

Phases A–I are dependency layers, distinct from numbered capability phases.
Each task may start once its named predecessors settle. A **required** edge
supplies a capability/contract; an **evidence/order** edge evaluates a cheaper
control first. A predecessor settles through acceptance or a documented
retain/defer/reject decision; a missing mathematical capability still blocks
its dependent implementation.

E1 deferral permits justified isolated ECM, QS workers, native boundaries,
preprocessing/classification, rho, continuation and context work against current
committed controls. Integrated allocation tuning retains D7; combined acceptance
retains E1. Use the roadmap's expected-return ranking: High gets the next slot,
medium is independent work and conditional/low items need their stated trigger.

Owners identify contracts and shared edits. One workstream may combine exact,
feasible, independently flagged mechanisms without separate chats or standalone
wins. Freeze a small targeted ablation plan. Use prefixes/replays for mechanism
questions and complete-run ablations for important interactions; avoid exhaustive
flag grids. Validate changed admission coverage under the declared contract.
Use [promotion gates](#performance-promotion) for adoption.

For a suffix follow-up, read the parent's final report and frozen scope; classify
candidates as covered, missing, rejected or conditional and implement uncovered
deltas. Keep the parent's closure intact. Use a new source identity for changed
integrations, reuse applicable evidence and refresh representative matrices after
collector changes before solver promotion. Select DLP/solver work from measured
yield or capacity needs.

## Phase checkpoints

See [the roadmap's phase checkpoints](ROADMAP.md#phase-checkpoints).

## Model and effort key

See [current model/effort guidance](STATUS.md#model-and-effort-key).

## Parallel execution and ownership

| Lane | Scope and collision rule |
| --- | --- |
| QS collector | B1/C9/C10/A1a/C10a-07 and current control; A7a adapts workers. C10a/C9b/A1a/A1c keep remaining scopes; preserve C9a/C10a-01 freezes. A1b is Done; A1b-F1 Deferred; B13/C8 retain capacity/eligibility triggers. Coordinate collector, relation and checkpoint edits. |
| Matrix/provenance | A8/B6/B7/C4/D1/D2 share row/operator/lifting contracts. A selected partial-store path may settle its B7 contract within one workstream against delivered C9a records. |
| ECM arithmetic | P4.3/P4.1/P4.2/P4.4; separate oracles/records from `ecm/core.py` and `execution/stage_jobs.py` integration. |
| Schedules/continuations | P5.2/P5.3/p+1 coordinate `execution/schedules.py`, stage jobs, backend boundaries and checkpoint versions. |
| CLI/dispatch | A11 explicit QS/MPQS/SIQS access is Done; C3a/G1 own allocation/handoff deltas. Coordinate `factor.py`, configuration identity and guides. |
| Classification/proofs | A10a/B14 coordinate `common/utils.py`, certainty, CLI and checkpoints; other v1 transfers keep their arithmetic/schedule/sieve owner. |
| Evidence/integration | One writer reconciles shared configuration, portfolio, benchmark guide and decisions. |

Worktrees isolate edits; the machine-wide CPU/RAM/thermal window follows
[AGENTS.md](../AGENTS.md#task-isolation-and-the-shared-performance-window).
Integrate sequentially and compare the exact combined source. Current work
allocation belongs in STATUS.md.

## Acceptance, evidence and stop rules

1. Select affected workload strata from [scope](#scope-and-standing-directions); use smooth/close/power controls and total-size bands where relevant.
2. Preserve proper divisors, complete reconstruction with unresolved cofactors, certainty, nonunit recovery, finite cumulative work/time/storage and checked resume. Implement checkpoint identity/budget handling alongside the change.
3. Follow [complete-cost promotion](#performance-promotion) and [evidence tiers](#evidence-tiers-and-sample-sizing).
4. Follow [stage gates and stop procedures](#experiment-design-and-prompt-review).
5. Run relevant tests/lint and committed-files-only checks, including benchmark imports, under [AGENTS.md](../AGENTS.md#merge-and-cleanup); documentation-only edits need no factoring run. Update API/behavior/results docs after the applicable gates pass.
6. Store artifacts using the [evidence layout](#evidence-layout).
7. Re-rank from measured collection, storage, schedule or arithmetic costs. Retain/reject/inconclusive decisions settle their stated questions; they do not by themselves complete a broader optimization objective.

## Sustained optimization

Preserve the user's requested stopping contract. When sustained or open-ended
optimization is requested, do not introduce cumulative campaign deadlines,
global candidate/iteration limits, mandatory handoff exits or a one-pass search
boundary. Finite run and measurement-batch limits still protect resources and
make experiments reviewable; ending a run does not end the campaign.

Use reports and recoverable commits as checkpoints. Continue through useful
research, implementation, CPU-profile and heap/allocation analysis, clean
measurement and reranking. Refresh affected diagnostics after material changes.
Collecting captures or top-function lists alone is not analysis. A rejected or
inconclusive candidate closes only its stated question; investigate other
supported mechanisms instead of declaring the bottleneck exhausted.

Roadmap ownership supports coordination, not automatic deferral of necessary
work. Check existing implementations and preserve other worktrees, shared
contracts, exactness and adoption requirements. Do not claim that checklist
completion achieves an unchanged performance objective.

Before issuing a sustained-work prompt, check it for accidental stop clauses,
conflicting profiling limits and scope fences. Report the first informative
results and, once per day of active work, a concise steering summary with current
complete-call costs, the top three supported opportunities and progress since
the previous summary. Continue until the requested objective is achieved, the
user stops the work, or a concrete blocker/decision prevents useful progress.
If progress cannot continue, explain the evidence and choices; do not manufacture
endless experiments or promise an unattainable performance target.

## Experiment design and prompt review

Use [AGENTS.md's behavioral checklist](../AGENTS.md#experiment-design-and-prompt-review).
Establish a small uninstrumented feasibility baseline on affected representative
inputs using current committed mainline before a diagnostic or matched campaign.
Keep valid candidates admissible when a reference times out or attribution is
incomplete; establish exactness, output validation, resume and finite resources.

**Stage contract:** declare the question, deliverable/decision, expected total
wall time, finite cumulative wall/CPU/memory/capture grants, a progress table and
exit gate. Mark any pre-approved successor explicitly. Include controls, warmup,
diagnostics, cleanup and confirmation in estimates and charges. Choose a stage
small enough to deliver an informative result; report its first such result.

**Stop and report for bounded tasks:** at every exit gate, update the progress table, commit
any tracked work/concise progress changes, report to the user and stop unless
the plan explicitly pre-approves the next stage. Keep detailed ignored plans/receipts
local under the evidence rules; do not force-add them. Stop earlier if active
stage wall time reaches 1.5× its frozen estimate, a finite grant ends, or the
first informative result contradicts the plan's assumptions. Stop new work,
cancel/drain owned children safely, preserve checkpoints/charges and release
the owned lock after cleanup. Report the trigger and evidence; await revised
instructions rather than changing the protocol or estimate to continue. For
[sustained optimization](#sustained-optimization), these are run/batch checkpoints:
preserve frozen limits and evidence, report and reassess, then pursue useful
pre-approved work. An estimate overrun is not an automatic campaign stop.

**Diagnostic scope:** choose representative captures by backend/execution path
and a named decision question, rather than profiling every parameter setting.
Generate and analyze fresh CPU profiles and heap/allocation captures when current
evidence is insufficient or material changes invalidate it; there is no fixed
one-capture limit. Measure observer overhead on identical work and use targeted
methods when full observation is costly. Re-measure accepted changes with clean
timings using the sampling rule.

Distinguish recorder storage/event exhaustion from production exhaustion.
Validate the capture window before scaling. Preserve receipts, failures and
charges; a revised protocol needs a new identity and retains earlier expenditure.
Selective unfavorable reruns, tuning on confirmation and correctness relaxation
are prohibited. If both arms time out uninformatively, end that experiment,
report the unanswered question and redesign prospectively; do not auto-enlarge
allowances or treat that failure as completion of sustained work.

On macOS, capture bounded `pmset -g therm` before/after each timed cell outside
the measured interval; charge it and retain failures/missing readings. Use the
telemetry as partial thermal evidence and preserve historical measurement rules.

## Joint parameter searches

Use this workflow for combinations of worker counts, packet sizes, numerical
parameters, caches, scheduling and flags. Apply the stage contracts, measurement
rules and diagnostic limits in [experiment design](#experiment-design-and-prompt-review).

- Declare the regimes, target workload and complete-run objective. Include
  current committed production and the strongest valid serial control during
  calibration; do not duplicate an explanatory control in confirmation unless
  it answers a separate predeclared claim. Apply the
  [evidence tiers](#evidence-tiers-and-sample-sizing) by regime and lifetime.
- **Fix measured architectural overhead before tuning parameters around it.**
  Use phase/timeline counters and bounded profiles to locate dominant serial,
  coordination, allocation or repeated-computation costs. A joint search does
  not substitute for removing that cost. Verify the change on complete runs
  before freezing the implementation for tuning; a prominent stack alone is
  not a removable fraction or a promised speedup.
- **Classify every option before searching**, with a one-line reason and its
  correctness/measurement basis:
  - **(a) Overhead removal:** identical work done more cheaply. Screen once at
    two representative regimes and enable unless it clearly loses. If the
    screen is inconclusive, retain the simpler valid option; new machinery
    is not enabled solely because no loss was established.
  - **(b) Alternative implementations of one mechanism:** screen once at the
    same two representative regimes and retain the supported winner. An
    inconclusive screen defaults to the simpler valid implementation.
  - **(c) Real tunables:** values plausibly vary with size or interact with
    other options, such as workers, packet sizes and cache capacities.
  Only (c) enters the joint search. Reclassify (a)/(b) only on measured
  evidence of an interaction, under a new bounded design; disagreement or
  uncertainty alone does not justify putting every flag back into the grid.
- For (c), declare ranges, conditional dependencies, invalid combinations,
  aggregate resources and a maximum configuration count per stage. Include
  total collection/cofactor process allocation, controls, exploration and
  confirmation in the grants. Give every exclusion a correctness or evidence
  basis and record inactive dimensions separately from exercised coverage.
- Freeze source, inputs, seeds, metrics, censoring and grants. Vary numerical
  effort only as an explicit dimension; distinguish cheaper identical work
  from changed effort/yield. Known factors validate results, never select
  runtime settings.
- Tune (c) at a few declared anchor regimes spanning the range, using a small
  valid space-filling or covering design, matched-input racing and bounded
  local refinement. Reserve exploration beyond predicted winners. Do not
  build a general optimization framework or exhaust every flag product.
- Interpolate between anchor recipes using a frozen rule that respects discrete
  and conditional settings. Verify at least one intermediate regime and the
  relevant routing boundaries before adoption. Label interpolated rows,
  including verified ones; do not call them independently tuned optima. If an
  intermediate check fails, report and propose a bounded new anchor rather
  than silently starting another full search.
- Report actual coverage and confounded/untested interactions. Use shorter
  measurements for elimination only after establishing their complete-run
  predictive validity; exact-work screens may diagnose overhead without
  establishing complete-factor rankings.
- Match input/seed/grant/lifetime, counterbalance order, interleave controls
  and retain host/thermal observations. Keep timeouts censored with charges.
  Freeze finalists before disjoint fresh confirmation; do not retune on it.
- At each declared stage gate, report recipes, coverage, validation, uncertainty,
  resources and the next decision. Follow the requested stopping contract;
  sustained-work checkpoints do not end the campaign. Say "best found and
  confirmed within the declared search" unless exhaustive evidence or a
  justified bound supports global
  optimality. Distinguish untested, inconclusive and losing combinations.

## Evidence layout

Version required immutable corpora, baselines and loader snapshots in
`v2/benchmarks/inputs/`. Put generated captures, stdout, profiles, verification
dumps and scratch in folder-ignored `results/` trees. Keep `v2/audit/` and
`v2/local/LOG.md` local. Store reusable runners in `v2/benchmarks/` and concise
decisions/commands/limitations in [RESULTS.md](benchmarks/RESULTS.md).

Keep external sources in folder-ignored `v2/benchmarks/inputs/upstream/` with
local licenses, pins, inventories and adaptation provenance. Apply the
[completed-experiment retention policy](#completed-experiment-retention) to
local archives and generated evidence. Avoid selective public
report collections, force-added output and individual-file study ignore rules.
History and recorded exceptions live in [STATUS.md](STATUS.md#policy-history-and-recorded-decisions);
use independent current checks when reusing historical diagnostic scripts.

### Completed experiment retention

The durable record is concise: decisions and findings, source/build and
configuration identities, input identities/seeds, reproduction commands,
uncertainty and limitations, and summaries of failures, censoring and resource
charges. Commit that record in the existing project documentation. Keep required
test/benchmark inputs and regression fixtures versioned in `benchmarks/inputs/`.

After a task closes, delete obsolete CPU/heap captures, tracing output, stdout,
verification dumps, scratch, regenerable caches, source exports and duplicate
builds. Do not replace them with a bulk archive. Retain compact numerical tables
needed to interpret a result, and evidence with a named active consumer; a raw
capture needs an explicit retention reason. Never prune an ongoing experiment
selectively or clean another in-progress worktree.

Before deleting, check tracked inputs and active path dependencies. Record the
retired artifact categories and sizes plus any retained locations. Preserve
reported negative outcomes and charges in the summary. Mark historical raw
paths as retired rather than claiming they remain replayable. Removal of a
closed task's raw diagnostics does not require rerunning its campaign.
