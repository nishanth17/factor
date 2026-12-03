# Factor status

Updated 2 December 2026. Current capabilities are summarized first; dated
measurements and branch checkpoints below retain their original scope.

**B4c native ECM — delivered as an opt-in backend.**
The [integration validation](benchmarks/RESULTS.md#b4c-opt-in-integration-validation-2-december-2026)
at `be90838e` passes the committed-only full suite with 2,297 tests and 41
optional skips, all 36 primary native builds, UBSan arithmetic, lint, and
329 benchmark imports. The real ECM-to-SIQS handoff, packed SIQS recovery,
and Python/B4a compatibility checks also pass. Use the named opt-in builds
and configuration. The local handoff is `v2/audit/b4c-review/INTEGRATION.md`.
The [B4c-a follow-up](ROADMAP.md#b4c-a--policy-handoff-and-optimization)
covers policy, SIQS handoff and optimization.

The [explicit scalar/pthread backend](ecm/reference_native/README.md) runs
both ECM stages in C with retained Montgomery residues, checked normalized
continuation, ordered native work and backend-bound resume. Isolated base
`749d8c77`, with measured pairing checkpoint `4cb42809` and pthread checkpoint
`eca9b847`. Committed-only `657a7601` passes native builds, C arithmetic
under UBSan, lint, 328 benchmark imports, and the 2,159-test suite
with 41 optional skips. Packaged checks verify capped ECM resume
and native SIQS handoff through both ECM backends, including the ranged-child mode.
The explicit root and smaller-child mode at `258d359d` passes
its packaged native cases and allocation tests. Committed-only
suite coverage includes a separate run of both DLP fixture tests
with a checkout-local SIQS build.
Committed-only `508511e8` passes 2,160 tests with 41 optional skips,
along with native builds, C arithmetic under UBSan, lint and 328
benchmark imports.
The opt-in polynomial image reuses the Factor F3 continuation with
coalesced polling and a separate build identity. The
[benchmark results](benchmarks/RESULTS.md) include the
matched stage-one reference gap, exploratory stage-two costs, concurrency
and native-SIQS handoff feasibility. The explicit native-SIQS pretest
mode can take a fixed curve prefix with the reference executor. Larger
paired wheels and checked PRAC programs are available for
explicit tiers. A dedicated macOS ARM64 image uses register-resident
Montgomery multiplication for eligible four-, five-, and six-limb PRAC products.
The [six-limb first-row specialization](benchmarks/RESULTS.md#six-limb-zero-accumulator-first-row)
removes carries from the zero-initialized accumulator.
Polled PRAC polynomial teams use finite stage-one action
grants. The four-worker polynomial portfolio has completed a fresh
100-digit input with a 30-digit factor. Explicit child-routing trials
complete two fresh 100-digit inputs that exhaust under their root policies.
The explicit RNS codec uses exact binary and mixed-radix transforms
for eligible symmetric and asymmetric products, including narrowly
padded binary periods at the established RNS boundaries. Compact trees
[reconstruct lower-level GMP views on demand](benchmarks/RESULTS.md#compact-coefficient-views-reconstructed-at-use).
The change reduces peak RSS by 0.85–5.34 MB in five whole Factor
replays with similar total wall time and matching outcomes.
Committed-only `ae3c901c` passes the native arithmetic and tree
lifetime checks, lint, runner imports and 2,176 tests with 41 skips.
The explicit `rns-montgomery-crt` codec packages the fixed-limb
CRT accumulator at `9d0fc474`. The committed-only package passes the
2,160-test suite with 41 optional skips, native UBSan arithmetic,
lint, 328 benchmark imports and codec-bound cancellation and resume.
An explicit Dickson cubic continuation uses native affine
finite differences and
[shares point doubles within each seed](benchmarks/RESULTS.md#shared-affine-doubles-in-dickson-seed-setup).
An [isolated degree-five extension](benchmarks/RESULTS.md#isolated-dickson-degree-five-continuation)
passes affine and remainder checks and shows distinct synthetic coverage.
A fresh 48-call ECM screen finds the same seven splits at higher aggregate
CPU for degree five.
The explicit ARM64 image also uses integrated products for eligible
[affine Dickson root arithmetic](benchmarks/RESULTS.md#integrated-arm64-products-for-affine-dickson-roots).
Explicit short-image routing covers fresh 46–49-digit
and 61-digit children. The explicit 53/78-digit route completed the
original 80-digit input whose existing route left a 78-digit cofactor.
The expanded child route completed natural 100-digit inputs that left
54- and 79-digit cofactors under the previous reference policy.
The sized-child mode skips ECM on an admitted 53-digit child and
applies the caller's allowance at 78 digits.
[Allowance comparisons](benchmarks/RESULTS.md#ten-b4c-curves-before-the-54-digit-handoff)
price the original curve prefix at 54 and the short and full search at 79.
The [uniform 79-digit trial and descendant replay](benchmarks/RESULTS.md#ecm-allowance-and-descendant-siqs-on-admitted-79-digit-children)
identify three downstream gaps and validate a narrow prototype on the observed cases.
The [49–69-digit handoff band](benchmarks/RESULTS.md#interpolated-native-siqs-band-for-smaller-descendants)
completes five additional independently admitted parents in its frozen trial.
It is exposed through the explicit ranged-child allocation mode.
A [fresh allowance comparison](benchmarks/RESULTS.md#ecm-allowances-before-the-ranged-native-siqs-handoff)
observes a size-dependent ECM-to-SIQS crossover and separates natural
100-digit roots from the enriched handoff cohort.
The [fresh short-descendant holdout](benchmarks/RESULTS.md#natural-short-descendant-census-and-installed-handoff)
checks the installed immediate mode at 46–48 digits on 18 unused
natural 60-digit admissions. It improves B4a completion from 15/18
to 18/18. Both B4c arms complete 18/18, with lower total wall in the
short mode. The independent 100-digit draw has no first ECM
admissions at those widths.
A [paid 100-digit pilot](benchmarks/RESULTS.md#paid-ecm-and-complete-siqs-handoffs-on-natural-100-digit-parents)
finds matching ECM splits on 14 of 16 admissions under both
backends. Seven parents finish through 51–77-digit native SIQS. The calibrated
80-digit fallback reaches the shared new residual and both
backends exhaust the 104 CPU-second grant.
The [matched worker and tail replay](benchmarks/RESULTS.md#ten-worker-siqs-and-wider-ecm-on-natural-100-digit-descendants)
reduces wall from 34.992 to 21.946 s on three reused SIQS
handoffs with ten workers. On six retained targets, eight
250K/130M starts avoid one 76-digit SIQS job and complete one
previously unresolved 92-digit cofactor. Native and GMP-ECM
find the same two divisors.
A [prospective descendant trial](benchmarks/RESULTS.md#prospective-wide-ecm-after-exhaustion-on-natural-100-digit-descendants)
finds three additional splits in 30 fresh eligible paths. The
paired handoff replay avoids one 79-digit SIQS job. Two additional
witnesses finish previously unresolved parents. Reducing B1 to
80K with B2 at 130M preserves those splits on the reused sample
and cuts shared miss CPU from 51.491 to 30.807 s.
The [opt-in wide descendant policy](benchmarks/RESULTS.md#installed-wide-100-digit-descendant-policy)
delivers the eight starts at 80K/130M and preserves the paid
prefix and pretest grant on resume. Five installed replays
reproduce the tested splits and misses.
A [disjoint uniform draw](benchmarks/RESULTS.md#installed-wide-descendant-policy-on-a-disjoint-uniform-draw)
finds one added completion in 40 eligible paths. All four
measured native SIQS pairs take longer with the extra work.
Matched 80K/130M stage-two searches find the same fresh
rank-seven divisor as GMP-ECM. Radix-four RNS is slightly
cheaper in the common-miss component panel.
An [extra-wave trial on natural descendants](benchmarks/RESULTS.md#extra-suyama-breadth-and-depth-on-exhausted-natural-descendants)
finds the same split with both added Suyama policies on
16 parents that exhausted the installed waves. Eight
shallower starts use less ECM CPU than four deeper starts.
The split exposes a 77-digit native SIQS job. Both calls
reach the 50 CPU-second limit. A separate larger-budget
replay finishes that parent with the shallower wave and
the same SIQS job in 8.216 wall and 54.153 CPU seconds.
A [two-block continuation trial](benchmarks/RESULTS.md#two-giant-blocks-for-the-wide-descendant-continuation)
preserves the retained rank-seven split and lowers CPU
from 11.201 to 10.390 s across ten withheld misses.
Whole-call replays lower CPU on six paths without SIQS.
Aggregate wall rises on four SIQS handoffs, with the same
factorizations. A partial native batch resumes after four
curves and recovers the seventh-curve factor. The two-block
geometry remains a preview. A giant-only flat tree trial
preserves outcomes and charged work, with mixed timing.
A [product-shape trace and short-transform comparison](benchmarks/RESULTS.md#short-products-in-the-two-block-continuation)
finds two cheaper polynomial kernels. The isolated selector
reduces charged work and gives no whole-call improvement
on seven withheld paths or the retained hit and SIQS guards.
A [binary wrap-correction prototype](benchmarks/RESULTS.md#binary-convolution-with-exact-correction-for-the-wide-products)
preserves the same factor and cuts CPU on all five replayed
misses. Whole-call CPU across eight withheld paths is
variable, with a 0.983 median ratio and two slower SIQS
handoffs. Cancellation and a fresh-process checkpoint
resume preserve exact outcomes and paid work. The prototype
remains experimental.
A [whole-call quota comparison](benchmarks/RESULTS.md#zero-four-and-eight-starts-before-wide-native-siqs)
on three new wide SIQS handoffs finds no extra ECM splits.
All complete, with higher wall after four or eight starts.
The earlier fifth-start 79-digit split still establishes a
real benefit on an observed path.
A [shorter B2 screen](benchmarks/RESULTS.md#shorter-stage-two-bounds-for-the-wide-descendant-search)
preserves five of six retained stage-two splits at 32.5M.
Keeping 130M on the first four starts retains all six.
Both challengers find the same split as the installed
schedule on 20 fresh wide admissions and use less CPU on
the shared misses. At 94 digits the whole-call comparison
confirms a lost split under all-short and a completion
with two waves. Skipping the suffix is fastest at both
observed SIQS handoffs. Both single bounds lead GMP-ECM
component CPU on three matched misses with distinct
continuations. Independent arithmetic locates the
94-digit witness's first covered giant row at B2=111,576,465.
A single 112M plan preserves all six known hits and lowers
CPU on six shared misses. The
[fresh comparison](benchmarks/RESULTS.md#fresh-whole-call-evidence-at-112m)
finds the same stage-two split and SIQS handoff at both
bounds on 28 new admissions. Whole CPU improves at 112M
on the six unsupported misses. Full-coverage two-block
geometry matches clipped component cost. A separate
whole-call panel leaves the alternate layouts experimental.
The clipped checkpoint retains its paid prefix across
processes and rejects a changed B2.
A [3M geometry screen](benchmarks/RESULTS.md#shallow-stage-two-on-wide-descendants)
keeps two early collision witnesses with the original wheel.
Fresh enriched ECM calls find three of five splits from
the installed depth and use 31% less CPU on common
misses. The lost coverage leaves the shallow depth
experimental. A [SIQS-aware whole-call preview](benchmarks/RESULTS.md#shorter-wide-ecm-after-checked-siqs-admission)
takes 32.5M only after checking native admission and keeps
130M otherwise. All 19 calls complete. It preserves two
admitted hit guards and two initially unsupported splits.
SIQS collection variation dominates the whole-call
comparison on the three shared misses. The preview
remains experimental.
Four supplemental Suyama starts recover two splits
on 30 previously exhausted unsupported descendants,
matching GMP-ECM at lower common-miss CPU. Hessian
and mapped EECM miss in this panel. A [73M one-block
follow-up](benchmarks/RESULTS.md#four-more-suyama-starts-on-unsupported-descendants)
preserves all four splits from 130M on 39 disjoint
admissions with 21% lower ECM miss CPU. Both previews
complete the four selected original parents. The explicit
`native-siqs-72-77-child-fallback-10-workers-wide-100-followup`
mode shares the checked image across the plans and binds
the paid phases to a distinct checkpoint.
The [packaged replay](benchmarks/RESULTS.md#packaged-four-start-wide-follow-up)
finishes all six retained witnesses, preserves the existing
native SIQS handoff and resumes both wide-search phases
across separate processes. Committed-only `bc49211f`
passes the 2,269-test suite with 41 optional skips, lint
and 329 benchmark imports.
A [fresh 96-parent draw](benchmarks/RESULTS.md#fresh-uniform-sample-of-the-packaged-wide-follow-up)
runs the extra four starts on 35 targets and completes
one additional parent through ECM. Both policies finish
57 parents after a separate native SIQS partition
divergence. The existing short recipe closes its
43-digit residual. The explicit `-wide-100-followup-short`
variant extends checked short SIQS admission to odd proper
descendants of 100-digit inputs from 120 bits through
45 digits. The [packaged route](benchmarks/RESULTS.md#packaged-short-siqs-route-for-100-digit-descendants)
completes all four observed branches and all nine live
conditional cases. The original wide checkpoint resumes
under its saved allocation. Committed-only `4dadf7b6`
passes 2,272 tests with 41 optional skips, lint and 329
benchmark imports. On 18 new conditional parents the
new option finishes all 18 versus 12 with the original
allocation. Four differences use the new short range
directly. Two follow different partitions from matching
68-digit SIQS jobs. Moving the 73M switch
after curve four preserves the measured ranks and
lowers CPU on 27 component misses and six whole misses.
The earlier switch remains experimental. A [73M CPU and
allocation capture](benchmarks/RESULTS.md#profile-of-the-single-block-73m-wave)
locates most sampled lane work in continuation and
identifies the retained tree and CRT scratch. The
radix-four and fixed-limb CRT variants preserve the
fresh factor with lower aggregate component miss CPU.
The [whole-call codec comparison](benchmarks/RESULTS.md#whole-call-codec-comparison-at-fixed-73m-geometry)
preserves two split guards and the same SIQS admission.
On eight held-out misses, radix-four and fixed-limb CRT
save 1.1% and 1.7% aggregate whole CPU. The codecs
remain experimental in this geometry.
Source review, native profiling and allocation
calibration continue. Isolated F2 exports from JKL Edwards, GKL and
Suyama-11 pass exact F3 handoff checks. A separate translated-cubic
prototype admits the checked F2 Hessian states. An isolated native
Hessian x-only stage one now also passes exact affine and F3 controls
with source-catalogue curves. The polynomial image now accepts
[translated cubic C sources](ecm/reference_native/README.md#translated-cubic-source)
with checked setup, PRAC and Dickson continuation. The
[fixed-start Hessian replay](benchmarks/RESULTS.md#checked-translated-cubic-source)
preserves factor rank and paid search work in complete 80-digit calls.
Eligible translated PRAC chains use integrated products in the
ARM64 polynomial image. A
[fresh p25 portfolio comparison](benchmarks/RESULTS.md#fresh-80-digit-p25-portfolios-with-translated-arm64-arithmetic)
prices the resulting allowance against ordinary Suyama, GMP-ECM,
automatic B4a, and immediate SIQS. Polynomial pthread teams
accept the same translated C source and preserve ordered setup.
The [matched four-worker family panel](benchmarks/RESULTS.md#four-worker-hessian-and-suyama-on-fresh-80-digit-p25-inputs)
measures complete p25 calls against GMP-ECM and immediate SIQS.
The [matched Hessian allowance trial](benchmarks/RESULTS.md#three-and-five-hessian-waves-before-native-siqs-at-80-digits)
finds three complete splits in the final two native waves on six fresh roots.
The [fresh mixed-wave comparison](benchmarks/RESULTS.md#mixed-hessian-and-suyama-waves-on-fresh-80-digit-p25-inputs)
finds three shared early Hessian splits against GMP-ECM, automatic B4a
and immediate native SIQS. Both tested late-wave policies miss the other roots.
Fresh CPU and heap captures locate most active lane work in
the polynomial continuation and verify release after drain.
The in-tree [explicit F2 feature](ecm/native/README.md#explicit-f2-curve-packages)
includes the v4 Kummer and Edwards owners, v5 chain and differential
owners, and checked stage-one exports. The [native C entry point](ecm/reference_native/ecm.h)
accepts mapped Montgomery starting points for the regular ladder or PRAC plan.
The [optional Edwards source](ecm/reference_native/README.md#native-edwards-curve-source)
at `1dd49f77` maps supplied twisted Edwards points in
scalar or pthread setup. Twelve paired 70-digit calls keep
the exact factors, ranks and SIQS handoffs while removing
Python mapping work. Whole-call performance remains
uncertain. The checked source resumes across processes and
rebinds at 60, 80 and 100 digits. The committed-only suite
runs 2,278 tests with 41 optional skips. The focused
checks include lint, 329 benchmark imports and both C
source entry points under UBSan.
The explicit `--f2-curves` image supplies Suyama-11 quotient,
GKL4 quotient and Cd charts within a B4c tier and replays only setup
for the saved prefix to reconstruct duplicate history on resume.
The pthread option shares one ordered source across all lanes.
The ordinary stage-one export also reaches the
[standalone native F3 owner](ecm/polynomial_native/README.md#standalone-continuation).
The [family coverage matrix](benchmarks/RESULTS.md#family-and-representation-coverage)
tracks 18 size strata by modulus and smaller-factor width. Broad screens
cover all cells. Several still need matched representations or fresh
complete-call confirmation.
The [p15 extension](benchmarks/RESULTS.md#short-family-recipes-on-60-to-80-digit-p15-inputs)
prices eleven shallow recipes at 60, 70 and 80 digits. Fresh 70- and
80-digit calls each avoid one GMP-ECM fallback with a mapped Edwards
recipe. GMP-ECM leads aggregate wall on the 60-digit panel.
The [cold declaration replay](benchmarks/RESULTS.md#cold-declarations-on-shallow-p15-searches)
finds a median 42.5 ms saving for Suyama on three retained 80-digit
p15 inputs. The explicit `--prepared-abi` build option packages
the generated declarations and checks them before native admission.
Committed-only `3ad3be70` builds all six packaged variants with prepared
bindings and passes exact parity, independent handle and modified-binding
checks, native UBSan, lint, 328 imports and 2,161 tests with 41 optional skips.
Fresh p15 calls at 60 and 80 digits preserve settled work and save
35.5 and 36.2 ms median paired ECM wall, respectively.
[Fresh 80-digit p35 calls](benchmarks/RESULTS.md#fresh-80-digit-p35-portfolios)
favor immediate native SIQS on four roots after all four ECM policies miss.
The [rational Montgomery 2-by-8 census](benchmarks/RESULTS.md#rational-montgomery-2-by-8-catalogue)
identifies 16 curves outside the released Edwards catalogues and
checks their native admission along with overlapping models at all three
anchor widths. A [practical curve-pool screen](benchmarks/RESULTS.md#practical-four-worker-curve-pool-screen)
finds three shared p20 splits from the new pool. Independent Hessian
has three p25 splits, while Hessian and EECM split different p30 inputs.
A [fresh 80-digit p25 portfolio trial](benchmarks/RESULTS.md#eight-and-sixteen-independent-hessian-curves-before-native-siqs)
finds two shared Hessian hits and one additional split in the longer
prefix. The 16-curve policy leads aggregate wall and CPU on those six roots.
A [fresh 8+8 mixed portfolio](benchmarks/RESULTS.md#mixed-hessian-and-edwards-waves-before-native-siqs)
adds one late Edwards split to the shared Hessian prefix, completing
the six roots in 24.244 s versus 26.097 s for the GMP-ECM policy and
31.977 s for pure Hessian. The split sets differ.
An [isolated coefficient representation](benchmarks/RESULTS.md#one-limb-products-for-both-hessian-coefficients)
preserves the rank-13 factor and lowers complete ECM CPU in both
tested balanced 100-digit batches. The 80-digit results are mixed.
In [bounded 100-digit p30 portfolios](benchmarks/RESULTS.md#short-hessian-coefficients-in-bounded-100-digit-portfolios),
the two short-product variants use about 5% less CPU on four
fresh misses and preserve a retained rank-16 factor.
At 100-digit p30, [matched shorter bounds](benchmarks/RESULTS.md#matched-shorter-bounds-at-100-digits-with-p30-factors)
keep retained Hessian and EECM hits. The [fresh expanded-short screen](benchmarks/RESULTS.md#fresh-p30-comparison-of-shorter-bounds-and-more-starts)
gets the same split per native family using less CPU at 500K/400M,
while GMP-ECM splits a different input.
The [fresh bounded 16/24-start comparison](benchmarks/RESULTS.md#short-p30-allowances-through-bounded-factor-calls)
preserves the same Hessian rank-14 split at 16 starts, with all
extra waves exhausting in the three tested families.
The [mixed native chart prototype](benchmarks/RESULTS.md#mixed-native-chart-sources)
preserves factor ranks, charged work and resume across both chart
types. Placing both charts in each wave raises elapsed time in the
80- and 100-digit fixed-start replays.
The [direct chart API](ecm/reference_native/README.md#ordered-chart-records)
accepts both charts in one native team and binds the full ordered packet
to its checkpoint. Committed-only `fd43bf70` passes the packaged native
checks and the full 2,164-test suite with 41 optional skips.
The [p25 Hessian continuation comparison](benchmarks/RESULTS.md#complete-p25-calls-with-the-shorter-hessian-continuation)
keeps a shared rank-15 split at 65M and lowers ECM wall on three shared misses.
The [nested Hessian quotas](benchmarks/RESULTS.md#eight-versus-sixteen-wide-hessian-curves-at-65m)
settle the same three stage-two splits within eight starts on
12 new roots. Four more roots all reach SIQS, with the lowest
total cost on immediate handoff.
The [65M Hessian profile](benchmarks/RESULTS.md#cpu-and-allocation-capture-on-the-shorter-hessian-continuation)
places the five-limb product on 58% of active worker stacks.
A [first-row shortcut](benchmarks/RESULTS.md#five-limb-zero-accumulator-first-row)
reduces CPU by 2.6–2.9% across three exact native replays
with matched prepared bindings.
An outlined first row preserves existing text addresses, passes
the four-limb guard and saves 1.9–2.4% CPU in four five-limb
replays. It is selected by the explicit ARM64 build.
Committed-only `786202f8` passes the full suite. A fixed
80-digit Hessian hit finishes 4.0% faster in paired complete
calls. Mixed and native SIQS fallback timings vary.
A [fresh four-lane profile](benchmarks/RESULTS.md#cpu-and-allocation-capture-on-a-deep-100-digit-hessian-miss)
puts deep stage-one PRAC ahead of polynomial continuation in
active samples and verifies that retained native storage releases.
A [streamed six-limb product](benchmarks/RESULTS.md#six-limb-prac-with-one-streamed-input)
preserves exact native outcomes and work in ten 100-digit
replay pairs. It saves 13.2% CPU and 11.5% wall on the six
miss pairs. It preserves complete and bounded results in
eight Factor pairs. The four fresh p30 pairs have smaller
aggregate gains and one slower pair. Eight counterbalanced
repeats on those roots favor the candidate, with median
whole-call savings of 12.1% wall and 12.4% CPU.
The [explicit six-limb image](ecm/reference_native/README.md#six-limb-prac-carry-chains)
at `02c75a5e` can be built on its own or combined with
the five-limb option. Committed-only verification covers
checked image selection, exact factor recovery and paid
resume. The full suite runs 2,289 tests with 41 optional
skips and verifies 48 native assets.
An [exact continuation replay](benchmarks/RESULTS.md#exact-cubic-boundaries-for-the-retained-p30-splits)
places all five retained 500K/400M p30 collisions below 24M.
Native boundary checks preserve each recovered divisor.
The [ordered comparison](benchmarks/RESULTS.md#ordered-24m-and-400m-continuations-at-100-digits)
preserves all five factors and ranks. On twelve fresh
shared misses per family, 24M saves 15.4% Hessian CPU
and 17.8% EECM CPU. Four bounded Factor pairs preserve
both retained completions and both unresolved remainders.
A [same-start reference replay](benchmarks/RESULTS.md#replaying-the-additional-gmp-ecm-p30-split)
recovers the previously exclusive GMP-ECM factor in Factor
at 500K/24M on the same Suyama curve.
A [fresh mixed allowance](benchmarks/RESULTS.md#short-p30-continuation-with-four-added-suyama-starts)
recovers one new Suyama split and loses one Hessian
split against 400M. Exact boundary checks place the
two hits at B2=15,105,090 and 55,885,830, respectively.
The mixed recipe costs 11.0% more CPU on ten shared
misses.
The [56M one-block geometry](benchmarks/RESULTS.md#a-smaller-single-block-geometry-at-56m)
with wheel 30,030 preserves all eight observed splits
on their winning starts. A [compact Factor replay](benchmarks/RESULTS.md#compact-56m-mixed-work-through-factor)
retains the original Hessian completion and closes two
retained Suyama cases. In a [32-parent prospective comparison](benchmarks/RESULTS.md#prospective-56m-mixed-p30-confirmation),
the compact recipe completes three parents against zero for
the 400M control and saves 15.5% whole CPU. The three
added Suyama splits reproduce at their exact continuation
boundaries. An [equal 20-start trial](benchmarks/RESULTS.md#equal-20-start-p30-policies-against-pinned-gmp-ecm)
on 24 further parents finds two Hessian and one
Edwards completion, all at different roots. Native
and GMP-ECM Suyama exhaust all 24 under the tested
allowance. Native Suyama saves 59.7% CPU across
the 21 shared misses. Exact replays place the two
Hessian B1 thresholds above 250K, while the new
Edwards and retained Suyama witnesses survive at 250K.
Three earlier guards miss at 250K. [Family-specific bounds](benchmarks/RESULTS.md#family-specific-stage-one-bounds-at-56m)
of 410K for Hessian and 375K for Edwards preserve three
replayed Factor completions and reduce shared miss CPU by
18.5% and 19.9%. On [32 further parents](benchmarks/RESULTS.md#spending-the-lower-stage-one-cost-on-four-extra-starts),
the lower 20-start recipe saves 16.0% whole CPU and
all four policies exhaust. Four extra family or
Suyama starts consume the savings on that sample.
A [prime-field screen with Factor validation](benchmarks/RESULTS.md#prime-field-screen-and-complete-lower-bound-p30-schedules)
finds two Hessian splits and one separate Suyama split
on a new 32-input draw. The shorter Hessian prefix
with an Edwards wave keeps one Hessian split and
costs more on four shared complete-path misses.
All three new starts split at 250K with B2 below
10.4M. Earlier witnesses retain deeper requirements.
The [short Hessian opening](benchmarks/RESULTS.md#short-hessian-opening-at-250k-and-13m)
keeps the four retained splits and a fresh stage-one
split at their original ranks. The first eight charts
use 250K/13M and the other eight retain 410K/56M.
The 15 fresh shared misses use 14.3% less CPU.
The [ordered chart-tier API](ecm/reference_native/README.md#ordered-chart-records)
at `8bbed96f` runs both explicit schedules through the
normal Factor executor. It binds the cofactor, tier and
ordered packet across pretest clipping and resume.
Committed-only validation passes 2,294 tests with 41
optional skips, lint and 329 ordinary benchmark imports.
Both schedules reproduce a 100-digit split and a
bounded miss through the installed API.
A [smaller-wheel pilot](benchmarks/RESULTS.md#smaller-cubic-wheels-in-the-short-opening)
speeds the retained rank-two split and raises costs
on four shared misses. Keep wheel 30,030 as the control.
A [matched CPU and heap diagnostic](benchmarks/RESULTS.md#cpu-and-retained-allocations-in-the-13m-opening)
locates the smaller wheel's retained-storage savings
in compact tree coefficients and shows fewer sampled
tree-evaluation and transform stacks. Observation
reverses the clean CPU ranking on the single miss.
[Reversing the resultant](benchmarks/RESULTS.md#evaluating-the-13m-opening-at-the-giant-roots)
preserves the original root pairs and retained
stage-two hit. Live continuation storage falls from
20.4 to 11.8 MB on the observed miss. The four
whole Factor misses have similar CPU and higher
aggregate wall with the reversal. Profiles show
less tree descent and more packed GMP FFT work
in the chunked remainder. One wider reduction
cuts charged polynomial work and has mixed
timings. Both variants remain experimental.
A [short root projection](benchmarks/RESULTS.md#short-root-projection-for-a-single-giant-block)
cuts the reciprocal and convolution widths when a
single giant block fits below the baby degree.
It preserves the two whole-call factors and reduces
accepted polynomial work on four misses. Exact
80- and 100-digit component checks show less
preparation capacity and shorter clean phases.
A [fresh paired confirmation](benchmarks/RESULTS.md#fresh-paired-factor-confirmation)
preserves all outcomes and uses 1.3% less CPU on
16 bounded 100-digit calls. The four 80-digit
pairs retain matching native SIQS jobs and show
mixed complete timing.
The [explicit RNS projection codec](ecm/reference_native/README.md#polynomial-continuation)
at `d87ce84c` binds the choice to checked plans and resume.
Committed-only validation covers 30 reference builds,
native arithmetic under UBSan, lint, 329 benchmark imports
and 2,291 tests with 41 optional skips. Two native SIQS
fixture tests run separately with a checkout-local build
after the full run reports a stale compiler path in the
reused SIQS manifest.
The [same-image replay](benchmarks/RESULTS.md#committed-codec-replay)
keeps two stage-two splits and four bounded misses, with
0.88% less accepted polynomial work.
A [dedicated six-limb square](benchmarks/RESULTS.md#register-resident-six-limb-square-with-row-reduction)
lowers CPU on fixed native replays. Gains are smaller and mixed on
four fresh bounded portfolios, so the kernel remains isolated.
An [isolated three-product Hessian addition](benchmarks/RESULTS.md#three-coordinate-products-in-hessian-differential-addition)
preserves ordered work and lowers CPU on the deep fixed
replays. Four fresh bounded 100-digit Factor calls show a
smaller CPU gain and mixed wall, so the rewrite stays isolated.
The [independent Hessian chart check](benchmarks/RESULTS.md#independently-generated-jkl-hessian-charts)
verifies 27 rational starts through both native stages on all three anchor widths.
Fresh 80-digit complete calls favor the independent catalogue for p20
and GMP-ECM at its tested p25 allowance. A
[matched 80-digit p20 allowance comparison](benchmarks/RESULTS.md#short-and-diverse-independent-hessian-allowances-at-80-digits)
finds an additional factor in the fourth Hessian wave.
The [current matched p20 panel](benchmarks/RESULTS.md#matched-p20-bounds-and-gmp-ecm-portfolios-on-the-current-build)
finds all six splits with Hessian at 13M versus five for
GMP-ECM and four for cubic native Suyama. A fixed
[quadratic two-stride replay](benchmarks/RESULTS.md#quadratic-stage-two-coverage-on-the-extra-gmp-ecm-split)
recovers the reference-only split and finishes from the
native Factor API in 0.250 s. Cubic finds a complementary
split on the separate fresh wide-tier screen. An isolated
[shared stage-one trial](benchmarks/RESULTS.md#reusing-stage-one-for-both-continuations)
recovers both fixed splits, with more CPU and the same
coverage as cubic on 24 fresh inputs. A shorter quadratic
pass and a scoped NTT trial lower its miss cost.
An [exact rank-gap replay](benchmarks/RESULTS.md#earlier-gmp-ecm-splits-and-a-second-cubic-geometry)
attributes two earlier reference splits to stage-two coverage.
An isolated two-stride cubic geometry recovers both fixed
splits at 13M and shows the same yield at higher miss cost
than standard cubic on six fresh inputs.
The [80-digit late-wave comparison](benchmarks/RESULTS.md#deeper-hessian-and-edwards-suffixes-at-80-digits)
adds a deeper mapped Edwards suffix to a fixed Hessian
prefix. It finds complementary p20 splits through full
Factor calls and loses the p25 four-input confirmation.
A fixed suffix replay preserves all ten p20 splits at
80K/65M. A fresh four-root comparison preserves all four
whole results with one later suffix hit. A
[fresh bounds and order trial](benchmarks/RESULTS.md#edwards-bounds-and-mixed-wave-order-on-fresh-80-digit-inputs)
preserves five p20 splits at 80K and needs B1 of 99,349
and 239,489 for two p25 splits. Both mixed wave orders
split the same three full-call p20 roots. GMP-ECM splits
one additional input, and native linear and cubic continuation
both reproduce it with the same ordinary Suyama start.
The [mixed packet screen](benchmarks/RESULTS.md#ordinary-suyama-starts-inside-the-first-mixed-wave)
reproduces that witness. Four ordinary replacements lose
two p20 splits across 20 fresh roots. Four added starts
keep the existing yield and increase paid CPU. The
[50M Edwards continuation](benchmarks/RESULTS.md#edwards-continuation-at-b250-million)
keeps 21 retained and five fresh stage-two splits.
It lowers aggregate ECM CPU by 2.8% over 19 fresh
shared misses. Three paired complete replays keep
the factor and native SIQS outcomes.
The [matched CPU and live heap capture](benchmarks/RESULTS.md#cpu-and-retained-storage-in-the-edwards-wave)
finds that the 50M wave spends most active lane samples
in stage-one PRAC and retains about 1.47 MB less native
continuation storage than at 65M. An [isolated five-limb carry
schedule](benchmarks/RESULTS.md#five-limb-prac-with-separate-carry-chains)
passes the GMP oracle and lowers complete Edwards-wave miss
CPU by 12.7% against an unchanged rebuild. Complete Factor
replays keep the checked factors, ranks and SIQS handoffs.
The [explicit five-limb image](ecm/reference_native/README.md#five-limb-prac-carry-chains)
is available at `e415de1f`. It applies to the owner's
polynomial plan or the executor's explicit polynomial tiers.
Committed-only checks cover both ordinary and native Edwards
setup, exact recovery and paid-prefix resume. The full suite
runs 2,284 tests with 41 optional skips and verifies 42 native
assets. The packaged Edwards image uses 7.4% less CPU on
12 matched miss replays. Whole-call replays preserve the
same ECM hits and seeded SIQS jobs. SIQS timing varies on
the two shared misses.
The [Edwards allowance comparisons](benchmarks/RESULTS.md#edwards-depth-and-breadth-after-the-hessian-prefix)
find no extra split from either 12-start schedule on the
fresh panel. Four cheaper late starts lose three retained
splits. A 125K first wave loses one fresh rank-two split and
adds a native SIQS job in the complete replay. An exact
boundary replay requires B1=198,179. A 200K first wave
preserves all 27 retained hits. The
[independent comparison](benchmarks/RESULTS.md#independent-200k-first-wave-comparison)
preserves ten more splits at the same ranks and stages.
It saves 4.2% aggregate Edwards CPU across 24 shared misses
with similar wall time. Six complete Factor replays match
both splits and all four seeded SIQS handoffs, with similar
total wall and CPU. The 250K allowance remains the control.
A [four-recipe suffix screen](benchmarks/RESULTS.md#curve-family-choice-after-a-twelve-start-hessian-prefix)
holds the 250K/50M continuation fixed after the common
Hessian prefix. On 30 p25 admissions, ordinary Suyama
finds four splits, mixed Edwards/Suyama three, Edwards
two and Hessian one. Suyama and Edwards use effectively
equal CPU on the 24 shared misses. Both pure families
find exclusive splits. All ten targeted whole Factor
calls finish. On two p25 inputs the split avoids the
native SIQS job and reduces whole wall from 7.10 to
0.28 s for Suyama and from 6.45 to 0.30 s for Edwards.
A [disjoint six-policy replay](benchmarks/RESULTS.md#disjoint-complete-calls-with-a-hessian-prefix-control)
completes all 48 calls. All three suffixes split the two
p20 inputs and miss the six p25 inputs. Pinned GMP-ECM
splits two p25 inputs in its first wide tier, reducing
aggregate cold wall to 30.05 s versus 40.41 s for immediate
native SIQS and 42.14–42.56 s for the native tiered policies.
The [matched Suyama replay](benchmarks/RESULTS.md#replaying-the-references-suyama-assignments-through-factor)
recovers both p25 factors at the same ranks and stages
as GMP-ECM. Native Suyama uses 29.26 s cold wall and
1.38 s measured ECM wall versus 30.05 and 2.80 s for
the reference. One p20 split still comes earlier in
GMP-ECM on the matched starts.
The short panel leaves the population policy open.
The [native positive quadratic trial](benchmarks/RESULTS.md#native-positive-quadratic-at-143m)
recovers all six retained stage-two factors at 14.3M.
It recovers an exclusive p20 split through Factor in
0.815 s versus 7.767 s through cubic and SIQS, and
moves the earlier GMP-ECM split from native curve six
to three. On 20 fresh roots it finds the same four
splits as cubic and uses 15.5% more CPU on common
misses. CPU and heap captures locate packed polynomial
products as the main arithmetic difference.
The [scoped transform](benchmarks/RESULTS.md#exact-transforms-for-the-medium-quadratic-products)
reduces quadratic miss CPU by 5.5% on a disjoint
24-input screen and preserves the six split ranks and
stages. It still uses 8.9% more CPU than cubic on the
18 shared misses. The wider continuation remains
experimental.
A [sixteen-start comparison](benchmarks/RESULTS.md#four-curve-quadratic-waves-within-a-cubic-schedule)
uses quadratic for the first and last four starts.
It reproduces both retained wins and all 19 split ranks
from 48 fresh inputs. The two quadratic quartets reduce
retained miss overhead from 8.3% to 4.0% versus cubic.
Three separate native tiers erase that advantage on the
two complete shared misses. The mixed policy remains
experimental.
The [fresh opening comparison](benchmarks/RESULTS.md#fresh-hessian-and-suyama-openings-at-80k13m)
finds 13 of 24 p20 splits on twelve matched Suyama starts
with both native and GMP-ECM. Twelve Hessian finds ten
and sixteen native Suyama finds sixteen. All openings
exhaust on the 40 p25 roots. Targeted complete calls
confirm complementary Hessian and Suyama hits. The
rank-15 Suyama split avoids SIQS and takes 0.48 s versus
6.87 s with twelve starts.
The positive quadratic plan reproduces the reference's
rank-four split at B2=5.25M on the same curve. The mixed
Factor schedule at 14.3M settles at that rank in 0.347 s.
The [80-digit Suyama depth and breadth trials](benchmarks/RESULTS.md#depth-and-breadth-for-the-ordinary-suyama-opening)
measure two distinct p25 panels. Seventeen starts at
80K/50M add three splits over 24 starts at 80K/13M in
the first panel. The shallow schedule finds five splits
and leads the deep schedule's four in the second.
Clipping the deeper bound to 32.5M preserves the second
panel's split ranks and saves 6.1% p25 miss CPU. Spending
those savings on an eighteenth start adds no split.
Complete replays retain the deeper rank-six split
at 32.5M and confirm the complementary breadth-only
split. Both avoid about 6–7 s of SIQS on their
respective inputs.
The prospective portfolio allocation remains open.
The [mixed shallow and deep Suyama trial](benchmarks/RESULTS.md#mixing-shallow-and-deep-suyama-starts)
finds the same four p25 splits for both mixed and both
pure native openings on 48 disjoint inputs. GMP-ECM
adds a rank-15 quadratic collision on the same start.
The [quadratic replay](benchmarks/RESULTS.md#recovering-the-rank-15-quadratic-split)
recovers that factor at 14.3M in 0.473 s through
Factor, versus 0.630 s for GMP-ECM and 6.845 s for
the 32.5M native cubic opening followed by SIQS.
On a [disjoint quadratic geometry comparison](benchmarks/RESULTS.md#wider-quadratic-geometry-on-fresh-starts),
the optimized 32.5M quadratic layout keeps all ten
split ranks from native cubic and GMP-ECM. It uses
15.6% less ECM CPU than cubic over 19 shared p25
misses. The smaller 14.3M layout misses one p25 split.
The optimized wider layout also keeps the two targeted
whole-call splits and the seeded native SIQS fallback.
The explicit [square-13 option](ecm/reference_native/README.md#polynomial-continuation)
packages that continuation at `19a79fd5` with its own
C entry point and versioned search identity. Committed
source passes the native arithmetic checks under UBSan,
lint, 329 benchmark imports and 2,295 suite tests with
41 skips. Two SIQS fixture tests pass separately with
a build from the same checkout.
At 60 digits,
[eight fresh p20 calls](benchmarks/RESULTS.md#the-mixed-recipe-at-60-digits-with-p20-factors)
favor immediate native SIQS on total wall, with five
mixed and five GMP-ECM splits. The
[single-wave p20 comparison](benchmarks/RESULTS.md#one-ecm-wave-at-60-and-70-digits)
keeps immediate SIQS ahead on 60-digit wall, while all
tested pretests improve the 70-digit totals. On a disjoint
low-bound [four-curve comparison](benchmarks/RESULTS.md#lower-cost-first-waves-at-60-and-70-digits),
25K native Suyama leads matched GMP-ECM at 60 digits.
Immediate SIQS leads the fresh complete calls at that width.
At 70 digits, 25K mapped JKL Edwards splits two of 12 fresh
p20 inputs and leads the aggregate with uncertain paired wall
direction. The 60-digit native-only factor has the same
stage-one point and a cubic collision in Factor's rectangle.
A [fresh 60-digit bound comparison](benchmarks/RESULTS.md#preserving-the-60-digit-split-coverage-at-lower-stage-two-cost)
finds two 25K/3M native splits and four at 13M on
24 p20 inputs. Native 3M leads same-bound GMP-ECM,
and immediate SIQS has the lowest aggregate wall.
Both lost 3M hits reproduce at exact wider thresholds.
A 10M cap preserves the four fresh ranks and reduces
native CPU on eight replayed shared misses.
A [fresh complete Factor comparison](benchmarks/RESULTS.md#complete-10m-pretest-and-siqs-on-fresh-60-digit-inputs)
finds the same four p20 splits at 10M and 13M and
with same-bound GMP-ECM. Native 10M leads both
ECM controls on whole wall. Immediate SIQS is
slightly faster in the p20 aggregate, with uncertain
paired direction. Immediate SIQS leads on the six
balanced guards, where both native pretests miss.
[Separate evaluation of the two giant blocks](benchmarks/RESULTS.md#evaluating-the-two-giant-blocks-separately)
preserves the observed factors and recovery and
raises measured native miss CPU. Keep the existing
polynomial product between blocks.
A [fixed-root grouping comparison](benchmarks/RESULTS.md#grouping-the-same-13m-giant-rows-into-fewer-blocks)
runs the same 13M rectangle in one, two and three
giant blocks. The wider groups preserve the exact
polynomial remainder, canceled block restart and
four known splits. They cost more native CPU on
70-digit misses and give similar costs at 80 digits.
The matched one-block profile retains about 1.58 MB
more native continuation storage and shows more
relative time in reciprocal construction.
[Reusing the 48-lane cubic recurrence](benchmarks/RESULTS.md#reusing-the-cubic-recurrence-across-the-13m-blocks)
keeps the 720-row layout and preserves the exact
states and retries in both later blocks. Native
miss CPU falls by 3.4% at 70 digits and 1.0% at 80.
All ten whole Factor pairs complete. Variation in
the shared SIQS jobs dominates the whole-wall
differences. The observed recurrence retains
98,304 B for the saved and pending snapshots.
Reuse remains experimental.
The [eight-curve Hessian policy](benchmarks/RESULTS.md#a-second-ecm-wave-at-70-digits)
finds six splits and leads paid wall on another 70-digit panel. A
[24-input holdout](benchmarks/RESULTS.md#fresh-second-wave-confirmation-at-70-digits)
finds six additional Hessian splits in the second wave
and confirms lower wall than four Hessian curves. The
lead over eight GMP-ECM curves is uncertain. A
[60-digit miss profile](benchmarks/RESULTS.md#cpu-and-ownership-cost-of-a-four-curve-hessian-miss)
attributes 5.6 ms per wave to measured owner reuse and
locates the remaining cost in translated PRAC and polynomial
continuation. [Prebuilt PRAC programs](benchmarks/RESULTS.md#prebuilt-prac-programs-for-the-80k-one-wave-plan)
save 1.4 ms in setup, with small whole-call differences.
The prototype stays isolated. An
[exact Hessian PRAC comparison](benchmarks/RESULTS.md#four-limb-hessian-prac-dispatch-and-coefficient-reuse)
finds 2.2% lower fixed-miss CPU from reusing a coefficient
product, with mixed complete-call wall. Both arithmetic
prototypes stay isolated. The uniform applicability probe
finds only four
eligible 80-digit roots among 192 draws.
A [whole-call replay on all four uniform root admissions](benchmarks/RESULTS.md#complete-replay-of-the-four-uniform-root-admissions)
finds three decisive descendant SIQS gaps. The existing
ranged route closes the 59- and 64-digit gaps. The explicit
extended-range mode admits odd 42- and 71-digit descendants.
Committed-only `40693a5c` passes 2,165 tests with 41 optional
skips and the five real-route checks. On five previously
untimed 71-digit admissions, immediate native SIQS completes
all five and ordinary ECM completes four. A subsequent
B4c allowance comparison retains the five completions with
less paid time on those inputs. On a
[disjoint panel of 12 such admissions](benchmarks/RESULTS.md#disjoint-71-digit-pretest-confirmation),
B4c and GMP-ECM complete every input and find the same nine
ECM splits at identical ranks. Complete Factor wall is
8.589 s for B4c, 9.121 s for GMP-ECM and 23.911 s for
immediate native SIQS. The prior range completes seven.
A longer allowance and a lower B1 find the same five ECM
splits on eight reserved inputs at slightly higher cost.
An [exact curve cutoff replay](benchmarks/RESULTS.md#exact-twelve-wide-curve-cutoff-on-retained-inputs)
removes 19,474 paid actions on each of the six retained
misses and preserves both retained late hits.
[Fresh confirmation on 22 admissions](benchmarks/RESULTS.md#fresh-comparison-of-the-twelve-wide-curve-cutoff)
preserves all 14 ECM splits and removes the same work on
all eight misses. The explicit reference executor exposes the cutoff with
[`native_child_pretest_curve_limits={71: 18}`](ecm/reference_native/README.md).
Committed-only `c512a248` passes the real Factor hit and handoff,
native cancel/resume, native builds, UBSan, lint, 328 runner imports
and the 2,167-test suite with 41 optional skips.
A parallel SIQS split exposes a 48-digit
descendant outside the extended range. An isolated short
image replay completes the same descendant in 0.078 s.
The [46–48-digit short-image comparison](benchmarks/RESULTS.md#immediate-short-siqs-on-4648-digit-children)
completes 11 of 12 observed parents versus 10 on the
extended route. A direct short replay also splits the
shared unresolved 41-digit descendant.
The [explicit short-descendant policy](benchmarks/RESULTS.md#the-48-to-41-short-siqs-chain)
adds immediate 41- and 46–48-digit handoffs. Its native
replay completes the original 48-to-41 chain and
retains the inherited 71-digit curve cutoff.
Committed-only `223c7f1b` passes native builds, UBSan,
lint, 328 runner imports and the 2,169-test suite with
41 optional skips. A
[72–77-digit child feasibility study](benchmarks/RESULTS.md#native-siqs-after-ecm-exhaustion-on-7277-digit-children)
finds that native SIQS after ordinary ECM exhaustion
completes all twelve observed parents, versus seven on the
current route. The
[24-parent holdout](benchmarks/RESULTS.md#held-out-late-siqs-handoff-at-7277-digits)
confirms ten additional completions with the same settled
ECM search. The late route is available through the explicit
`native-siqs-72-77-child-fallback` mode. Committed-only
`dd37979f` verifies a preserved early ECM hit, real handoffs
at all six widths and ECM owner release before native SIQS.
It passes native builds, UBSan, lint, 328 benchmark imports
and 2,171 tests with 41 optional skips. A
[matched worker screen](benchmarks/RESULTS.md#siqs-worker-count-after-the-exhausted-7277-digit-schedule)
finds lower wall and higher CPU with eight or ten SIQS
workers on six retained handoffs. The
[fresh worker comparison](benchmarks/RESULTS.md#fresh-siqs-worker-comparison-at-7277-digits)
confirms lower wall on all six newly observed handoffs
with ten workers. This recipe is available explicitly as
`native-siqs-72-77-child-fallback-10-workers`. Committed-only
`53b2b783` verifies real handoffs at all six widths under both modes
and passes 2,172 tests with 41 optional skips, native builds, UBSan,
lint and 328 benchmark imports. A
[matched 140-start comparison](benchmarks/RESULTS.md#full-140-start-ecm-comparison-against-gmp-ecm)
finds eleven common ECM splits on 24 unused parents and
lower B4c complete wall versus the incumbent. B4c and
GMP-ECM match the eleven split ordinals and have an
uncertain complete-call ranking. The retained ordinal-110
split also completes under full B4c. The separate explicit
`native-siqs-72-77-child-reference-ecm` mode uses this
schedule and the ten-worker SIQS handoff on supported
descendants of 80-digit inputs. The
[packaged replay](benchmarks/RESULTS.md#packaged-140-start-b4c-route)
reuses all 24 parents. B4c has lower wall than B4a and
GMP-ECM on every pair in that replay, with the same
eleven target splits. The native resume check recovers
the same late factor as the uninterrupted call. A
[fresh 80-digit comparison](benchmarks/RESULTS.md#extra-ecm-after-the-140-start-schedule)
completes 18 further parents in 17.966 s for packaged
B4c and 18.821 s for GMP-ECM, with 12 target splits
in each arm. An isolated 16-curve extension at 40K/3M
finds an extra 23-digit factor and completes the same
panel in 16.813 s. In [independent confirmation](benchmarks/RESULTS.md#fresh-confirmation-on-ordinary-140-start-misses),
the same extension finds three factors on 23 ordinary
misses and reduces their aggregate whole wall from 65.145
to 58.144 s. Both policies complete all 23 calls and six
bypass controls. The paired cold-wall interval still spans
zero, so the extension stays experimental. A
[matched extension replay](benchmarks/RESULTS.md#stage-two-layout-and-matched-gmp-ecm-tail)
retains all three splits in 1.329 s of ECM wall with the
larger wheel, versus 1.444 s for the earlier geometry
and 1.977 s for GMP-ECM with the same ordered starts.
The larger geometry retains about 5 MB more native
storage until owner close. A [short-transform trial](benchmarks/RESULTS.md#short-exact-transforms-at-40k3m)
reduces the extra ECM pass from 1.801 to 1.645 CPU seconds
on six fresh ordinary misses, versus 3.025 s for the same
assigned starts in GMP-ECM. All parents complete through the
same native SIQS paths. The fixed profile retains 2.42 MB
less native continuation storage, with whole wall uncertain.
The opt-in `rns-late-short-montgomery-crt` codec is packaged
at `fc322d04`. Committed-only checks cover all ten native
builds, live transform exactness under UBSan, cancellation,
resume, lint, 328 runner imports and 2,188 tests with 41 skips.
On [three fresh near-radix misses](benchmarks/RESULTS.md#joint-point-radix-and-short-transform-trial),
the combined codec and padded ARM64 arithmetic cut the extra
pass from 1.696 to 1.113 CPU seconds. GMP-ECM uses 1.646 s
there with the same ordered starts. Whole cold wall is
effectively level with ordinary B4c on this panel. The
[opt-in tail policy](benchmarks/RESULTS.md#packaged-conditional-ecm-tail)
ships these arithmetic choices after ordinary exhaustion. Committed-only
`c9c400e2` verifies the stage-two factor, padded miss, bypass and resume.
Lint, 328 benchmark imports and 2,191 tests pass with 41 skips.
The first nine fresh qualifying misses fully factor with
either policy. The extra pass finds zero factors and adds
0.580 s to their summed cold wall. The result is within the
measured fixed-input noise. A
[retrospective family and bounds screen](benchmarks/RESULTS.md#wider-bounds-and-alternative-curves-on-late-misses)
finds two stage-two factors with translated Hessian on
ordinary misses at 40K/3M. Widening Suyama to 8M adds
no splits and uses more CPU. Exact whole-parent replays
recover the Hessian factors after the unchanged Suyama
tail and save 1.35 and 3.12 s by bypassing native SIQS.
The added owner costs about 85 ms wall on two miss
controls. [Fresh conditional yield](benchmarks/RESULTS.md#fresh-conditional-hessian-yield)
on 1,280 parents finds 12 Suyama splits on 101 prefix
survivors and three more from ten Hessian starts.
Whole-parent replays save 2.22–3.72 s on the three Hessian
hits. The census-weighted cold-wall estimate for the
Hessian followup is a 42 ms saving per prefix survivor,
with an interval spanning zero. The prefix control leaves
one 44-digit descendant; both extended recipes finish it.
A [recorded-partition replay](benchmarks/RESULTS.md#short-siqs-after-an-observed-77-digit-split)
closes that descendant with the existing four-worker
short SIQS image. A live replay exposes a different
descendant under the same target SIQS recipe.
The opt-in `native-siqs-72-77-child-reference-ecm-with-short-fallback`
mode packages that short admission for proper descendants
of 80-digit parents. Committed-only `f94c6346` reproduces
the 44-digit closure with a nonzero caller allowance and
resumes the native prefix to the same winning rank.
Lint, 328 imports and 2,192 tests pass with 41 skips.
[Matched GMP-ECM tails](benchmarks/RESULTS.md#pinned-gmp-ecm-on-the-fresh-late-tail-cohort)
recover the same 12 splits as native Suyama at 40K/3M
on 101 prefix survivors. Native cubic costs 281 ms median
CPU on common misses versus 508 ms for GMP-ECM.
On complete replays, both Suyama arms naturally reach and
finish the 44-digit descendant via the packaged short mode.
The three Hessian hits still bypass target SIQS.
[Final-tier reallocation](benchmarks/RESULTS.md#reallocating-the-last-ordinary-curve-tier)
preserves all 74 splits with wheel 630 and lowers aggregate
ECM CPU by 9.8% on 175 admissions. Replacing shallow
starts after curves 96 or 120 with additional 40K/3M
starts yields 78 splits with different losses. On selected
whole parents, appending the deeper pass retains both
sources of coverage. A disjoint 69-input ECM replay
shortens only the final four shallow starts and keeps
34 splits, with 4.08 ms mean wall savings on shared
misses. Its whole-call effect remains open.
[Native team reuse](benchmarks/RESULTS.md#native-team-reuse-across-the-late-tails)
reduces exact tail costs slightly and keeps 8.46 MB
of continuation storage alive across the boundary.
Whole-factor latency gives no supported gain.
A [cubic stage-one bound comparison](benchmarks/RESULTS.md#lower-stage-one-bounds-for-the-16-curve-cubic-tail)
finds the same 12 splits at 28K as at 32K across 108 ordinary
prefix misses, with about 2% less tail CPU and no whole-call
gain in the measured panel. At 24K two lost splits add
3.1 seconds of whole wall time on their two parents.
The packaged mode keeps 32K.
The [five-shape short-transform image](benchmarks/RESULTS.md#five-more-short-transforms-at-32k3m)
is selectable through `rns-late-short-32k` and the explicit
late-child short-32K allocation. It cuts tail CPU by 7.2% on
six additional complete calls with matching factors and first
SIQS jobs. Whole-call wall rankings differ between panels.
A matched prototype capture locates 1.18 MB less retained
native continuation storage.
Committed-only `8c71aae8` passes the full 2,200-test suite
with 41 skips, native UBSan, lint, 328 benchmark imports,
and a real checkpoint replay from the previous build.
A [stage-two depth trial](benchmarks/RESULTS.md#shorter-stage-two-bounds-for-the-packaged-cubic-tail)
finds that cutting B2 from 3M to 2.245M or 1.4M saves
8.7% or 12.4% median CPU on common tail misses. The
shorter bounds lose one or two of 12 splits in the fresh
85-admission panel. Native SIQS replay favors keeping 3M.
A [retained giant recurrence](benchmarks/RESULTS.md#reused-giant-recurrence-across-the-32k-cubic-blocks)
preserves 11 splits in 84 disjoint admissions and saves
2.8% median CPU on their common tail misses. Across six
complete Factor parents, prototype tail CPU falls by 4.5%
with similar whole wall. The explicit `rns-late-short-32k-cursor`
image at `19d3a7cf` reduces cursor payload to 10,448 bytes
per worker and saves 2.0% tail CPU on six other whole
replays. Whole-call differences remain uncertain. Native
UBSan, lint, 328 runner imports and both new and previous
checkpoint replays pass. The committed-only full suite runs
2,201 tests with 41 optional skips.
An [isolated nine-window NTT selector](benchmarks/RESULTS.md#nine-more-exact-transform-windows-in-the-compact-cubic-tail)
preserves all eight splits across 61 held-out cubic tails
and reduces paired miss CPU by 2.7% on average. Six matched
parents complete in both arms, with a 4.2% tail CPU saving
and no supported whole-call wall gain.
The [compact-tail scheduler comparison](benchmarks/RESULTS.md#grant-boundaries-and-rolling-assignment-on-the-compact-tail)
favors fixed waves. A larger action grant saves 2.5% tail
elapsed on 29 held-out misses and incurs more replayable
work on interruption. The installed 1,024-action grant stays
selected after the six matched Factor replays.
A [new full GMP-ECM comparison](benchmarks/RESULTS.md#installed-compact-cursor-schedule-against-gmp-ecm)
prices the compact-cursor portfolio on 96 independent late
admissions. B4c and GMP-ECM find 72 and 73 splits at
22.127 and 46.012 s of target ECM CPU. Both complete
all 12 selected parents. On the reference-only split,
GMP-ECM bypasses 73-digit SIQS. Exact replay locates two
reference hits beyond the nominal stage-two bounds.
An [independent 600K bound replay](benchmarks/RESULTS.md#the-600k-bound-outside-the-original-witness-sample)
finds the same 66 divisors on 131 reached 10K tiers, with
two earlier splits and 15.7 ms of median added prefix CPU on
65 shared misses. The installed 554K bound stays selected.
A [fused ARM64 stage-two term](benchmarks/RESULTS.md#fused-paired-term-accumulation-in-the-canonical-prefix)
saves 3.7% mean paired CPU on 45 exact 10K/554K misses
and preserves all 16 stage-two hits. Six whole Factor
replays confirm a 3.3% 10K-tier CPU saving with matching
factorizations and SIQS jobs. Whole elapsed time is similar.
The candidate stays isolated.
The [wheel-630 interaction trial](benchmarks/RESULTS.md#wheel-630-with-fused-paired-term-accumulation)
preserves all 47 splits across 106 held-out 10K/554K
admissions. Fused wheel 630 saves 11.6% mean miss CPU
against stock wheel 210. Twelve public replays confirm
the tier saving, with inconclusive whole-call elapsed time.
The wider wheel retains 640 KiB more baby-point storage.
A [four-limb PRAC carry schedule](benchmarks/RESULTS.md#separate-carry-chains-in-four-limb-prac)
saves 7.4% mean 10K-tier miss CPU at wheel 210. With
fused wheel 630 the combined saving is 18.2% and all 47
splits in 106 admissions match. Twelve matched Factor parents
show a 19.9% tier CPU saving and inconclusive whole elapsed
time. The 32K compact-tail gains remain uncertain.
The explicit
[`vector-32k` allocation](ecm/reference_native/README.md#four-limb-prac-carry-chains)
packages the looped PRAC rows and wheel 630 on the final
ordinary paired tier. Committed-only `a55de1a1` passes native
UBSan arithmetic, old and new checkpoint replays, lint,
328 benchmark imports and 2,204 tests with 41 optional skips.
All 17 prior native reference image manifests match their
original directories and sources. The
[600K coverage replay](benchmarks/RESULTS.md#fast-paired-prefix-and-wider-coverage-against-gmp-ecm)
matches GMP-ECM's 73 splits on the 96 revisited late targets
with 20.350 versus 45.779 s of ECM CPU. Across 112 separate
ordinary 10K admissions, 600K and 554K find the same 59
divisors. The explicit vector route keeps 554K.
An [isolated packed GCD trial](benchmarks/RESULTS.md#packed-gcd-batches-for-wider-paired-coverage)
uses 512 four-limb terms in the same recovery buffer.
The 600K prototype saves 5.1% CPU on 56 misses against
packaged 554K. The explicit
[`packed-600k-32k` allocation](ecm/reference_native/README.md#packed-paired-stage-two)
keeps the original curve assignments and recovers the
known extra split in a full Factor call and after resume.
Committed-only verification at `eb8b2d3a` runs 2,206
tests with 41 optional skips, the native UBSan oracle,
lint, 328 benchmark imports and the prior cursor checkpoint.
Packed 618K also saves tier CPU on a separate 51-miss
panel, with matching splits. The 618K bound stays isolated.
A [packed suffix after the cubic tail](benchmarks/RESULTS.md#packed-paired-work-after-the-compact-cubic-tail)
adds two splits among 62 earlier admissions and two
among 52 tail admissions from a fresh 768-parent draw.
The fresh gains both avoid target SIQS and save 5.23 s
combined across the two complete calls. A third cubic
wave and eight paired starts find one of the two.
Two paired waves retain both fresh gains and lose
one older split in a same-input quota replay.
A separate 1,536-parent draw adds one split with two
paired waves and two with three. The explicit
[`packed-600k-32k-paired24` allocation](ecm/reference_native/README.md#paired-suffix-after-the-compact-tail)
uses three waves after cubic exhaustion. The verified
checkpoint resumes at the next unsettled paired wave.
Committed-only `849d5be5` runs 2,208 tests with 41
optional skips, lint and 328 benchmark imports.
The [shorter paired suffix trial](benchmarks/RESULTS.md#shorter-packed-suffix-bounds-and-checked-image-reuse)
keeps the same four splits across 101 independent
admissions. At 9.2K/470K, shared misses save 3.36 ms
elapsed and 12.18 ms CPU. Whole elapsed is inconclusive
for both the shorter bounds and scoped image reuse.
At either tested bound, four workers save suffix
CPU and take longer than the packaged eight.
A [matched packed paired24 reference comparison](benchmarks/RESULTS.md#full-packed-paired24-schedule-against-gmp-ecm)
finds that both engines split 70 of 96 sampled ordinary
targets. At the same requested bounds, packed paired24
uses 23.788 versus 58.223 s of ECM CPU. Both complete
all seven selected whole calls. On the one different
divisor, GMP-ECM returns two primes in one result.
Exact replay finds that Factor's bounds cover both.
A [held-out quotient replay](benchmarks/RESULTS.md#held-out-retained-replay-on-composite-quotients)
finds two additional splits with the winning curve
and two with an independent curve on 103 composite
quotients. All four avoid quotient SIQS in complete
replays. Retaining the winning team brings the
measured added cost near 0.7 ms on four full misses.
Both follow-up choices remain experimental.
An explicit [paired24 follow-up allocation](ecm/reference_native/README.md#optional-follow-up-on-a-composite-quotient)
tests the winning curve and then one independent
start after a 2K/81K split. It recovers three extra
divisors on 28 eligible quotients in a disjoint
186-target replay. All three complete calls avoid
quotient SIQS. A cancellation during paid follow-up
preserves the first split and resumes on its cofactors.
Committed-only `941db519` passes 2,214 tests with 41
optional skips, lint and 328 benchmark imports.
[Packaged comparison and profile](benchmarks/RESULTS.md#packaged-two-start-follow-up-after-a-2k-split)
The [paired setup comparison](benchmarks/RESULTS.md#verified-image-reuse-and-fixed-paired-prefix-plans)
saves 3.24 ms mean target ECM elapsed by sharing
one checked image across the route. Whole elapsed
remains uncertain on ten separate parents. Prebuilt
plans and image reuse stay experimental.
The [earlier GMP-ECM stage-two comparison](benchmarks/RESULTS.md#stage-two-orders-behind-eight-earlier-gmp-ecm-splits)
proves eight residual prime orders above the
requested bounds. The packed kernel recovers
all eight divisors on the original starts once
their bounds reach the proved orders.
A [matched-budget 2K comparison](benchmarks/RESULTS.md#matched-cpu-budgets-for-the-packed-2k-tier)
finds one extra split with 25 starts at 116K B2 on
226 affected targets. That parent finishes in 0.239
seconds instead of 1.518 by shrinking the SIQS job.
A smaller first divisor on a second parent increases
SIQS work. On 266 separate affected targets, both recipes
split 184 and 116K uses slightly more CPU. Keep the
existing 2K schedule.
A [10K quotient replay](benchmarks/RESULTS.md#replaying-the-10k-tier-and-handing-off-both-divisors)
reproduces the known GMP-ECM combined divisor with the
winning curve. A fresh start finds three additional splits
on 37 previously unprobed composite 55–59-digit quotients.
Queuing both validated divisors independently avoids
refactoring their product and lowers time in all ten
matched replays on five selected hits. The separate
handoff and scoped 10K probe have their own opt-in mode.
Committed-only `63998f30` passes 2,219 tests with 41
optional skips, lint and 328 benchmark imports.
A fresh 1,536-parent draw confirms separate handoff on all
four 2K follow-up hits. Their total Factor wall falls from
1.160 to 0.671 s. The new 10K attempt finds no second
divisor on 22 eligible fresh quotients. An [isolated
radix trial](benchmarks/RESULTS.md#four-word-arm64-arithmetic-for-shorter-ecm-quotients)
cuts scalar ECM CPU on all 19 held-out three-word
quotients with identical work. Four-word controls
incur a small added dispatch cost.
The [checked short-point image](benchmarks/RESULTS.md#retained-three-word-point-radix-in-the-checked-image)
uses 36% less retained probe CPU by paired mean ratio
on 19 three-word misses. Twelve complete four-word
batches use about 1.3% more CPU. All 29 paired Factor
calls reconstruct the same factors with identical
paid ECM work. Fresh-process wall shows no clear gain.
The optional owner and allocation traces show the same
retained capacity and release boundaries. Committed-only
`7e32bd4c` passes 2,222 tests with 41 optional skips,
the UBSan oracle, lint and 328 runner imports.
A [three-word cofactor allocation trial](benchmarks/RESULTS.md#paired-ecm-before-native-siqs-on-three-word-cofactors)
finds the four-start 10K wave does not repay its cost on
the separate 46-parent holdout without conditioning.
A [fresh after-2K comparison](benchmarks/RESULTS.md#conditional-short-cofactor-pretest-after-a-2k-split)
finds two additional splits on 19 eligible parents from
a 3,072-parent draw. All 19 complete under both policies
and the whole-call effect remains uncertain. On 12 matched
parents B4c, B4a and GMP-ECM recover the same two divisors
with 0.226, 1.604 and 0.598 s of extra-wave CPU. Four
workers have the lowest repeated miss wall at equal work.
A [fused short-cofactor trial](benchmarks/RESULTS.md#fused-arithmetic-in-the-four-curve-short-pretest)
uses about 11% less open/search/close CPU for the
same 17 misses. All 19 parent pairs retain exact
outcomes. The whole-call interval spans equal cost.
A [fixed-plan and checked-image comparison](benchmarks/RESULTS.md#fixed-stage-plan-for-the-short-four-curve-pretest)
reduces repeated short-stage setup. Checked image reuse
saves about 2.3 ms per admitted short wave across two
whole-call cohorts, with similar complete Factor wall.
The explicit paired executor option scopes reuse to one
search and releases the handle before it returns.
Committed-only `70d27f7d` passes 2,230 tests with 41
optional skips, lint, 328 runner imports and 21 checked
native reference manifests.
A [saved-point continuation trial](benchmarks/RESULTS.md#recovering-a-second-divisor-from-the-winning-stage-two-point)
recovers both historical GMP-ECM second divisors.
On the 10K witness it avoids 61-digit SIQS and cuts
one complete call from 355 to 68 ms. Six disjoint
eligible 10K calls find no additional divisor and
retain their original SIQS jobs. The scan remains
an isolated benchmark prototype.
A [packed 2K continuation trial](benchmarks/RESULTS.md#matching-the-2k-reference-coverage-with-a-packed-wheel)
matches all four earlier GMP-ECM divisors and ranks
in the complete replay. The 384 settled independent
pairs find the same 253 total splits. A changed
divisor increases later SIQS work. The wider recipe
remains experimental.
A [paired stage-two repacking prototype](benchmarks/RESULTS.md#pairing-across-wheel-intervals-to-recover-reference-stage-two-coverage)
covers the 4,350 extra prime orders of the pinned linear
10K reference grid and uses about 5% less tier CPU on eight
shared misses. One complete witness replay recovers the
GMP-ECM divisor at its original rank and avoids 73-digit
SIQS. Seven disjoint archived controls keep their original
splits and handoffs. The prototype remains experimental.
An [independent 307-target comparison](benchmarks/RESULTS.md#independent-10k-coverage-and-compact-point-storage)
confirms that strict 600K and the wider reference grid
each add one split and move two earlier. Pinned GMP-ECM
reproduces all three. The added split bypasses 74-digit
SIQS. Compact point storage keeps exact work, lowers
retained baby allocation from about 1.97 MB to 0.52 MB
and uses about 5% less tier CPU than strict 600K on
held-out misses. Constant wheel indexing extends that
saving to about 7% on a second cohort with exact work.
The 554K search remains cheaper on shared misses and
the compact complete-call gain is uncertain.
The prepared same-coverage 554K plan lowers paired
miss wall about 5% on a further 96-target holdout.
Its CPU interval spans equal cost. The paired tiers
preserve every observed outcome in that panel.
The [opt-in prepared wheel-630 image](ecm/reference_native/README.md#prepared-wheel-630-continuation)
at `d0936e08` packages both geometries and preserves the
21 earlier checked reference manifests. Committed tests,
lint, 328 benchmark imports and the native oracle pass.
[Complete tests of the package](benchmarks/RESULTS.md#packaged-prepared-wheel-630-image)
keep exact results and SIQS jobs. The wider plan
repeats the added divisor and the 74-digit SIQS avoidance
in the packaged image. Whole advantage over strict 600K
remains unestablished.
A [second coverage test](benchmarks/RESULTS.md#allocating-late-stage-two-coverage-before-siqs)
finds two more reference-matched splits on 201 disjoint
targets. They bypass 72- and 76-digit SIQS. Gating the
wider search at 74 digits loses the first split. Widening
only the first 64 starts has no confirmed cost advantage
over the wider search on 175 separate targets. Strict
600K covers the three added splits verified through
complete Factor.
The [isolated prepared 600K plan](benchmarks/RESULTS.md#prepared-strict-600k-continuation)
matches the wider plan on 174 separate late targets.
It uses about 1% less CPU on shared misses, with an
uncertain wall difference. Relative to prepared 554K,
it uses about 3.5% more CPU on those misses. It
preserves all three avoided SIQS jobs through
complete Factor.
A [curve-quota replay](benchmarks/RESULTS.md#the-final-four-starts-at-prepared-600k)
keeps those three new splits at 96 starts but loses
three existing late splits. The polynomial tail
recovers two. The third adds 4.5 seconds by sending
a 73-digit child into SIQS. The four-start cut
saves 4.6 ms per common miss in the tier.
[Worker width at 600K](benchmarks/RESULTS.md#worker-width-with-all-100-prepared-starts)
preserves all 100 starts. Four workers save about
18% of shared-miss CPU and add about 31% to tier
wall time relative to eight on 24 cases.
A [complete Factor replay of worker width](benchmarks/RESULTS.md#worker-width-through-the-siqs-handoff)
reproduces the deep-tier CPU saving at four workers.
Whole elapsed is higher and the whole CPU difference
is uncertain. Eight remains the measured latency
anchor for the isolated plan.
[Preparation at matched 600K coverage](benchmarks/RESULTS.md#prepared-versus-ordinary-strict-600k)
reduces deep-tier wall by about 11% on 24 shared
misses. A separate complete-Factor replay confirms
the smaller tier cost. Whole elapsed remains
uncertain.
The [opt-in strict 600K build](ecm/reference_native/README.md#prepared-strict-600k)
packages this geometry with its own checkpoint
identity. Committed-only checks cover both arithmetic
paths, ordered recovery, cancellation and the 22
retained reference images. The 2,240-test suite,
with 41 skips, includes a separately rerun macOS
process-inspection check. [Fresh-process replays](benchmarks/RESULTS.md#packaged-strict-600k-image)
save 11.09 ms per paid prefix on 16 misses and
preserve the three confirmed SIQS avoidances.
Fresh-process runtime differences remain uncertain.
A [tail comparison after the prepared prefix](benchmarks/RESULTS.md#retuning-the-tail-after-the-prepared-600k-prefix)
keeps the 16-start cubic continuation across 115
archived prefix misses. Alternative tails save
search time on misses, gain four distinct splits
and drop 12 distinct cubic splits across the
comparisons. Complete Factor prices both
outcomes of all 16 contrasts.
The [explicit prepared-prefix Factor route](ecm/reference_native/README.md#prepared-strict-600k)
keeps the cubic tail and shares one checked
image across the paired tiers. It passes the
2,241-test committed-only suite with 41 skips.
Seven complete replays preserve the ordered
factors, resume semantics and SIQS handoffs.
An [appended 24-start experiment](benchmarks/RESULTS.md#appended-paired-waves-after-the-prepared-route)
recovers four additional divisors after 101
archived cubic exhaustions. Full Factor confirms
those four wins. A [fresh draw](benchmarks/RESULTS.md#independent-draw-for-the-appended-paired-pass)
finds zero additions in 109 eligible calls at
25.9 ms mean wall per call. The explicit prepared
route retains its 16-start cubic tail.
A [fresh native and GMP-ECM comparison](benchmarks/RESULTS.md#current-prepared-route-against-pinned-gmp-ecm)
splits 76 of 96 targets in both engines. The prepared
route takes 5.887 s of target ECM wall against 16.453 s
for GMP-ECM. Two nested 2K splits change downstream
SIQS. GMP-ECM's broader stage-one GCD saves 1.637 s
on one parent while the other has lower wall with
the prepared route. Both results replay through Factor.
One [retained winning-curve replay](benchmarks/RESULTS.md#retained-winning-curve-replay-in-the-prepared-route)
finds four second divisors in 66 eligible 2K hits.
On those four parents it avoids the original
quotient SIQS jobs and lowers complete wall from
3.470 to 0.837 s. The prepared winning-follow-up
mode is explicit and has its own resume identity.
Committed-only `233b4b30` passes 2,243 tests with
41 skips, lint, 328 benchmark imports and checks
of all 29 retained native images.
The [independent winning-curve holdout](benchmarks/RESULTS.md#independent-winning-curve-replay-before-siqs)
finds one additional factor on 24 first eligible
parents from a uniform draw of 512. It replaces a
60-digit SIQS job with a 50-digit job and saves
0.307 s on that parent. All 24 pairs complete. The
overall timing effect is uncertain. Repeating two
shared SIQS jobs under a fixed allocation confirms
different downstream partitions at the same seed.
A [same-start reference replay](benchmarks/RESULTS.md#first-paired-gcd-batch-on-the-independent-second-factor-witness)
finds both factors in one GMP-ECM result. Factor's
two collisions occupy different paired GCD batches.
A wider first batch reproduces the combined split
and preserves 98 disjoint stage-two outcomes, with
mixed whole-call evidence. It remains experimental.
A [matched direct-handoff comparison](benchmarks/RESULTS.md#complete-ecm-to-siqs-comparison-at-78-and-79-digits)
at 78–79 digits finds much lower whole cost with
the tested ECM prefixes. All 96 calls complete.
The 140-start recipe adds one split per width
over 40 starts in the measured panel. The
[remaining targets](benchmarks/RESULTS.md#split-rank-on-the-remaining-78--and-79-digit-targets)
confirm 15 further exact splits after start 40.
Three occur after start 80. The [late-split replay](benchmarks/RESULTS.md#complete-cost-of-curves-81-through-140)
reproduces all three. The two paired 79-digit
completions fall from 29.328 to 1.500 s total.
The 78-digit case completes under the same
memory budget with the longer allocation.
An [opt-in 72–79 digit policy](README.md) now
packages the 140 starts for eligible 78–79 digit
SIQS handoffs. It binds the saved paired checkpoint
to the manifest and build. Committed-only
`315d6c46` passes 2,249 tests with 41 skips,
lint, 328 benchmark imports and checks of
all 29 retained native images. The
[public-policy replay](benchmarks/RESULTS.md#installed-140-curve-direct-siqs-policy)
confirms the three late splits and the seeded
SIQS route on common misses. A separate
[reference comparison](benchmarks/RESULTS.md#ordered-ecm-at-78-and-79-digits-against-gmp-ecm)
finds the same 18 divisors in 24 targets.
The [wider shallow bounds](benchmarks/RESULTS.md#shallower-stage-two-coverage-at-the-direct-siqs-handoff)
add no splits in 135 targets or in 138 independent
targets. One changed first divisor saves 2.020 s in
complete Factor. The installed bounds are retained.
An [extra cubic wave](benchmarks/RESULTS.md#supplemental-cubic-ecm-at-direct-siqs-handoffs)
adds two splits in each of two separate prefix-miss
samples, four of 88 in total. All four avoid the
original SIQS job and reduce selected whole wall
from 43.401 to 1.766 s. The extra wave costs 76 ms
mean wall on the two checked shared misses and is
still experimental.
The pinned reference splits one of those 88 with
the original starts. The extra native wave covers
that divisor. Exact replay also recovers it on the
original curve once the 554K continuation reaches
the proven order 575,053.
The [600K comparison](benchmarks/RESULTS.md#wider-10k-coverage-on-the-installed-direct-prefix)
adds that one split in 128 reached 10K tiers with
7.1 ms mean target wall and 27.3 ms mean CPU.
Three [explicit coverage modes](README.md) now expose
the wider bound, cubic wave and their combination.
The cubic checkpoint keeps the paid prefix and the
relation reserves. Committed-only `a4d8771a` passes
2,252 tests with 41 skips, lint, 328 benchmark imports
and byte checks of all 29 retained native images.
On a [fresh draw](benchmarks/RESULTS.md#fresh-comparison-of-the-four-direct-coverage-policies),
both cubic variants find one additional divisor
in 143 handoffs. The wider bound alone adds no
splits. The success drops from 10.315 to 0.981 s
with cubic. All 20 whole replays complete and
the cubic wave adds about 90 ms of target wall
on 41 shared misses.
[Current cubic profiles](benchmarks/RESULTS.md#cubic-miss-costs-at-the-direct-handoff)
put nearly half of active worker samples in
five-word PRAC. A five-word giant cursor keeps
the five known splits and has essentially equal
elapsed cost on four misses. Lowering B1 to 28K
saves 6.8% mean paired CPU on 37 disjoint misses
with 2.8% higher mean elapsed. Both remain experiments.
The [worker and whole-call replays](benchmarks/RESULTS.md#cubic-worker-width-and-lower-bounds-through-complete-factor)
retain eight workers. The 28K component uses
less CPU under reserve checks on 29 misses, with
mixed complete elapsed in the selected controls.
The [33-byte short-transform image](ecm/reference_native/README.md#short-transforms-for-33-byte-cubic-cofactors)
has an explicit direct cubic policy and its own
checkpoint. It preserves the curve sequence and
uses the original cursor at 256 bits. The isolated
selector [confirmation](benchmarks/RESULTS.md#exact-short-transforms-at-33-byte-direct-handoffs)
saves 10.0% wall and 12.6% CPU on 27 fixed misses.
Committed-only `180b4107` passes 2,254 tests with
41 skips, lint, 328 benchmark imports, exact
coefficient and native recovery checks under UBSan,
and verification of all 30 native images.
The 11-target replay with GMP-ECM returns the
same five splits at the same ranks and stages.
New Factor target wall/CPU is 0.566/3.293 s
versus 0.978/6.167 s for GMP-ECM. The new
option also completes the eight selected whole
replays with the same first SIQS jobs. Its
profile reduces retained native continuation
storage by approximately 2.95 MB.
The [direct cubic family screen](benchmarks/RESULTS.md#curve-family-coverage-after-the-direct-cubic-wave)
matches all five Suyama splits with GMP-ECM on
130 handoffs. The seven native alternatives
split 20 other targets. Translated Hessian and
rational Montgomery 2-by-8 each split eight
additional targets. Their mean miss wall is
114 and 93 ms on the same 105 inputs.
Complete Factor replays verify all 36 added
family outcomes across those 20 parents.
Each avoids the original SIQS job and saves
9.340–14.250 s in its observed pair.
At the same additional 16-start quota,
rational Montgomery splits eight of 125
exposed misses and a fresh ordinary wave
splits five, at similar cost. The four mixed
schedules recover four to six.
Across 59 fresh misses, the second ordinary
wave returns three splits and the rational
pool two. All three ordinary additions avoid
the original SIQS job in complete calls.
The [explicit 32-curve cubic mode](README.md)
submits both ordered waves through one native
owner and resumes within the paid stream.
Committed-only `1bd3ebda` runs 2,255 tests
with 41 skips. Factor and GMP-ECM find the
same eight divisors at the same ranks and
stages in a matched 64-target wave replay.
The public 32-curve option and the 32-curve
GMP-ECM wave inside Factor replay the three
added splits in 1.432 and 1.884 s whole wall.
The 16-curve control takes 33.409 s across
those same three parents.
The [marginal family screen](benchmarks/RESULTS.md#curve-diversity-after-32-settled-suyama-misses)
then adds 16 starts to the 56 remaining
targets. JKL Edwards, JKL Hessian and the
Suyama-11 quotient each split three. All
14 added outcomes avoid the original SIQS
jobs through complete Factor.
On 44 further natural misses, independent
Hessian and a mixed allocation each add the
same two splits. All seven observed family
outcomes replay through complete Factor.
The [explicit Hessian follow-up](README.md)
reuses the current cubic owner and resumes
either native wave or partly prepared charts.
Committed-only `ca62ad1a` runs 2,259 tests
with 41 skips and imports 329 modules.
The [public replay](benchmarks/RESULTS.md#packaged-hessian-follow-up-after-the-32-start-wave)
recovers all five known Hessian splits.
Four matched complete calls take 1.874 s
total with the follow-up and 22.462 s
with 32 Suyama starts.
A [matched-quota comparison with GMP-ECM](benchmarks/RESULTS.md#packaged-hessian-route-against-matched-quota-gmp-ecm)
finds two Hessian splits on 44 previously
admitted Suyama misses. GMP-ECM finds zero
there. Both added splits avoid 79-digit SIQS
through complete Factor calls.
[Short Hessian coefficients](benchmarks/RESULTS.md#short-hessian-coefficients-at-the-direct-handoff)
reduce the appended wave's CPU on 24 disjoint
misses. The complete two-wave cost remains
uncertain, and the path stays experimental.
The [worker and opening-batch comparison](benchmarks/RESULTS.md#worker-count-and-opening-batches-for-the-hessian-follow-up)
keeps eight workers for direct-handoff latency.
A four-chart opening saves 41 ms of ECM CPU
and adds 7.5 ms of elapsed time on 24 separate
settled misses.
[In-grant stopping after a tentative factor](benchmarks/RESULTS.md#taking-a-tentative-factor-into-account-within-a-grant)
preserves ordered recovery and resume. Most
discarded work remains on the observed hits,
and whole-call cost is similar.
The [nested Hessian comparison](benchmarks/RESULTS.md#eight-sixteen-and-twenty-four-hessian-charts-before-siqs)
finds one, six and ten splits at eight, sixteen
and twenty-four charts on 120 disjoint misses.
The explicit 24-chart allowance in `f6d29605`
passes 2,260 committed-only tests with 41 skips,
lint and 329 benchmark imports.
The public replay reproduces all five extra
splits and resumes the rank-18 case after three
paid chart records in a fresh process.
[At 56 total cubic starts](benchmarks/RESULTS.md#packaged-24-chart-hessian-allowance-against-56-gmp-ecm-starts),
Factor and GMP-ECM each find ten splits on
120 disjoint handoffs, with three exclusive
to each policy. Factor has lower elapsed
and CPU cost on their 107 shared misses.
An [experimental native Suyama suffix](benchmarks/RESULTS.md#complementary-suyama-starts-after-the-24-chart-wave)
recovers the four reference-only witnesses
after the installed Hessian wave and avoids
their original SIQS jobs.
The [independent suffix trial](benchmarks/RESULTS.md#fresh-suyama-suffix-after-the-24-chart-wave)
finds two, three and six additional splits at 8, 16
and 24 starts on 84 natural admissions. Each of the six
new splits bypasses its original SIQS job in a complete
Factor replay. The 24-start schedule has an estimated
mean conditional saving of 297 ms wall per admission.
The [installed opt-in suffix](benchmarks/RESULTS.md#installed-suyama-suffix-and-native-siqs-resume)
reproduces the six splits and both shared misses.
A fresh process resumes after eight paid Suyama curves
and retains the downstream native SIQS recipe and seed.
The final committed-only run passes 2,261 tests with
41 skips, lint, 329 benchmark imports and the digest
checks for 30 retained native libraries.
The [paired whole-call comparison](benchmarks/RESULTS.md#fresh-complete-factor-comparison-of-the-installed-suyama-suffix)
adds two exact splits on 60 new 78–79-digit handoffs.
Both options complete every parent. The recorded Factor
wall totals of 370.382 and 359.632 s compare distinct
parent configurations because the suffix helper fixed
the automatic settings before dispatch. The
[matched automatic replay](benchmarks/RESULTS.md#matched-automatic-factor-replay-of-the-suyama-suffix)
reproduces both extra splits and completes every parent.
Whole Factor wall is 376.092 versus 364.690 s, and the
paired wall and CPU intervals span zero.
The [80-start reference comparison](benchmarks/RESULTS.md#equal-80-start-allowances-against-gmp-ecm)
uses the same automatic parent settings in both arms.
Factor and GMP-ECM split 66 of 80 screened handoffs
and each finish 79 parents. On 14 shared misses,
mean ECM wall is 0.456 versus 0.723 s. Whole-call
wall totals are 135.783 versus 139.508 s.
An [extra Edwards wave](benchmarks/RESULTS.md#edwards-after-the-completed-80-start-handoff-search)
finds zero splits on 24 ordinary targets after live exhaustion
of the existing recipe. It adds 0.379 s wall and 1.418 s
CPU per target. The explicit handoff recipe remains the control.
A [routing prototype](benchmarks/RESULTS.md#70-digit-native-siqs-after-the-direct-ecm-split)
completes the shared unresolved parent with the
existing 70-digit native SIQS recipe. On seven other
parents, the fallback after descendant ECM finishes
7/7 instead of 6/7 and sends only the missed cofactor
to SIQS. Immediate SIQS uses more aggregate CPU.
The [installed 70-digit fallback](benchmarks/RESULTS.md#installed-70-digit-descendant-fallback)
reproduces both prototype recoveries. On 18 disjoint
parents it completes all 18 versus nine with the
prior allocation. It opens only after descendant
ECM exhausts. The committed code passes 2,263 tests
with 41 skips, lint, and 329 benchmark imports.
The [explicit wheel-210 image](ecm/reference_native/README.md#fused-terms-at-wheel-210)
keeps the original bounds and 128-term GCD cadence.
The independent [fusion trial](benchmarks/RESULTS.md#fused-stage-two-terms-at-wheel-210)
reduces fixed 2K search CPU by 4.9% in the checked build.
The complete Factor replay prices the same accepted
work and shows higher whole elapsed in its selected
panel. This image is selected explicitly.
The [five-word point-radix trial](benchmarks/RESULTS.md#a-five-word-point-radix-for-253256-bit-cofactors)
restores ARM64 PRAC at 253–256 bits. On eight fresh
80-digit parents it preserves all complete outcomes and
reduces target ECM CPU from 5.185 to 3.555 s. Whole
wall remains uncertain. The opt-in `prac-arm64-padded`
build has a separate saved executor identity. Committed-only
`d3e8127a` passes all ten native builds, the arithmetic
oracle under UBSan, lint, 328 runner imports, and 2,186
tests with 41 skips. On [nine fresh affected parents](benchmarks/RESULTS.md#packaged-radix-on-fresh-80-digit-parents),
the packaged radix uses 23.3% less target ECM CPU at
identical paid work. Ordinary, padded and GMP-ECM each
complete nine parents and find the same five target splits.
Whole cold wall remains inconclusive. An image-copy replay
locates first-path overhead inside dynamic loading for both
builds. The [padded canonical prototype](benchmarks/RESULTS.md#padded-canonical-products-in-late-paired-ecm)
reuses the five-limb ARM64 product through stage two.
On six complete 80-digit parent replays, the prototype
with wheel 630 preserves the target outcomes. It reduces
target ECM CPU on the four misses from 3.819 to 2.346 s
against ordinary wheel 210. A [disjoint complete replay](benchmarks/RESULTS.md#near-radix-depth-and-a-full-gmp-ecm-comparison)
finds the same five splits at the same ranks using
canonical B4c, ordinary B4c and GMP-ECM. Across 11
parents, complete wall is 25.726, 26.288 and 26.760 s,
respectively. Eight extra Hessian starts miss all six
survivors and recover a separate known factor.
Thermal readings are unavailable. A separate
[padded PRAC trial](benchmarks/RESULTS.md#skipping-the-zero-modulus-word-in-relaxed-prac)
passes the independent raw GMP arithmetic checks
and uses 1.707 rather than 1.802 CPU seconds for
stage one on six fixed misses. On eight additional
parents, it uses 1.922 target ECM CPU seconds
versus 3.654 for GMP-ECM. Whole latency remains
inconclusive. A targeted same-image comparison
reproduces first-path SIQS loading delays of
144–194 ms. On [12 fresh parents with a common SIQS path](benchmarks/RESULTS.md#fresh-whole-calls-with-one-siqs-library-path),
ordinary B4c, earlier canonical B4c, the combined
kernel and GMP-ECM complete in 22.678, 22.423,
22.311 and 22.915 s, respectively. All find the
same eight target splits. The combined kernel saves
46.6% of target ECM CPU against GMP-ECM. Its added
whole-wall gain over earlier canonical B4c is
uncertain. The [checked opt-in](benchmarks/RESULTS.md#checked-zero-word-arm64-allocation)
is available as `native-siqs-72-77-child-reference-ecm-padded`
and selects the new image at 253–256 bits. Committed-only
checks reproduce twelve complete benchmark outcomes,
verify live and recorded short SIQS handoffs and check
paired and polynomial ECM resume. Lint, 328 imports
and 2,195 tests pass with 41 skips. The
[one- and two-wave cubic tail comparison](benchmarks/RESULTS.md#cubic-tail-depth-by-cofactor-width)
replays the checked prefix on two independent 80-digit draws.
Eight ordinary Suyama starts find five splits across 42 prefix
misses and another eight add one. Eight padded Hessian starts
find two splits in the first draw and zero in the second.
All 45 selected whole calls factor completely. The width-specific
allocation remains experimental. The
[matched late-tail profile](benchmarks/RESULTS.md#cost-of-translated-hessian-point-arithmetic-at-the-late-tail)
locates the Hessian cost difference in native stage-one point
arithmetic on one padded miss. A smaller differential-addition
formula passes exact checks and has mixed complete-wave costs.
The current formula stays selected. An
[isolated padded PRAC shortcut](benchmarks/RESULTS.md#skipping-the-zero-fifth-multiplier-word-in-padded-prac)
reduces target ECM CPU by 5.5% on seven complete pairs with
identical SIQS paths. Overall wall remains inconclusive. The
[32K cubic-tail refinement](benchmarks/RESULTS.md#reducing-the-stage-one-bound-of-the-cubic-tail)
retains all twelve ordinary sixteen-curve splits on a disjoint draw,
with 7.7% lower median miss CPU. One split moves out of the first
wave. Both bounds with sixteen ordinary starts complete the six
selected changed-hit parents in about 2.08 seconds in aggregate.
The ordinary-width pass is packaged as the explicit
`native-siqs-72-77-child-reference-ecm-suyama-32k` allocation.
Committed-only validation at `4149ce7f` reproduces twelve whole
factoring results and checks the separate tail resume identity.
All 2,198 tests run with 41 optional skips, and lint and all 328 benchmark
imports pass. On a [fresh matched ECM tail comparison](benchmarks/RESULTS.md#fresh-32k-tail-comparison-with-gmp-ecm),
the packaged option and pinned GMP-ECM find the same seven splits in
57 ordinary prefix misses. Total tail CPU is 13.737 against 24.146 s.
A [complete-factorization replay](benchmarks/RESULTS.md#complete-factoring-with-matched-b4c-and-gmp-ecm-tails)
covers all seven fresh hits and six sampled misses. The prefix-only,
packaged 32K and GMP-ECM tail arms finish all selected parents in
27.518, 14.556 and 15.029 s with common SIQS on shared misses.
The [full late ECM schedule comparison](benchmarks/RESULTS.md#full-late-ecm-schedule-against-gmp-ecm)
replaces the 140-start prefix as well as the tail. Both engines split
the same 174 of 231 admissions, with 61.212 versus 114.372 ECM CPU
seconds and two different divisors. All 26 whole calls on 13 selected
parents complete in 20.235 versus 19.687 s aggregate wall. Exact
root collisions explain both changed divisors at the 2K/81K tier.
A [fresh 2K tier comparison](benchmarks/RESULTS.md#wider-or-longer-2k-ecm-schedules)
finds the same 133 divisors in 194 admissions with a wider bound or
five extra starts. Both candidates add ECM CPU. The extra starts move
one split earlier and save 34 ms in its complete-call replay. The current
2K tier stays selected.
[Current 10K tier profiles and paired trials](benchmarks/RESULTS.md#fixed-addends-and-retained-paired-baby-tables)
trace recurring giant-step arithmetic, native lane storage and
PyPy ownership. Prepared addends have similar target costs in
seven whole pairs. A single-buffer prototype saves 288 KiB of
padded ownership and raises retained tier CPU in the measured
panel. Both variants remain isolated.
The [explicit canonical four-limb paired prefix](ecm/reference_native/README.md#canonical-four-limb-paired-prefix)
uses the 32K tail and SIQS policy with an independent native build
and resume identity. The [current-geometry comparison](benchmarks/RESULTS.md#canonical-four-limb-products-in-the-current-paired-prefix)
reduces 10K tier CPU by 15% in ten ordinary whole pairs. Full-factor
wall remains inconclusive. The committed-only preflight passes
the GMP oracle, 30 focused tests, ten exact public replays, lint and
328 imports. The full suite runs 2,199 tests with 41 optional skips
and one previously observed QS worker-retirement timeout. Isolated
repeats pass on both checked commits.
[Complete wheel comparisons](benchmarks/RESULTS.md#canonical-wheels-through-complete-factoring-against-gmp-ecm)
measure 16.516 and 16.511 s for the native wheels on ten selected
parents, versus 17.656 s for GMP-ECM. The 630 wheel lowers tier CPU
with 640 KiB more retained native lane storage.
[An alternative tail trial](benchmarks/RESULTS.md#cubic-paired-and-mixed-tails-after-the-canonical-wheel-630-prefix)
finds a distinct paired split and higher common-miss costs. The
16-curve cubic tail remains selected after complete replays of
all changed outcomes.
A [native SIQS profile and score loop trial](benchmarks/RESULTS.md#native-siqs-score-updates-after-late-ecm)
identifies large-prime score updates, medium marking and
polynomial buffer ownership. The isolated score candidate
preserves ordered relations and lowers collection CPU by
1.7% across six additional late handoffs. Complete wall is
inconclusive. The
[packed atom layout](benchmarks/RESULTS.md#packed-atomic-relation-payloads-in-native-siqs)
reduces peak RSS by 13.9–29.8 MB on four additional
whole-parent late handoffs, with similar total wall time.
The larger native recipe exposes it through a separate
`--packed-atoms` build. A
[stage-two trace](benchmarks/RESULTS.md#stage-two-coverage-of-the-earlier-gmp-ecm-split)
recovers the GMP-ECM ordinal-67 split at wider B2 with
wheel 630, preserves eleven other split ranks, and finds
mixed whole-parent timing on the retained panel. The
[canonical ARM64 product trial](benchmarks/RESULTS.md#canonical-four-limb-arm64-products-in-the-wider-plan)
reduces fixed-work CPU for eligible four-limb inputs.
The complete-parent ranking remains uncertain.
A [native catalogue prototype](benchmarks/RESULTS.md#native-source-for-the-independent-hessian-catalogue)
preserves its curve order, denominator cases and accepted work.
The paired forward transform prototype improves scalar CPU slightly and has mixed whole-call results.
The [90-digit scalar screen](benchmarks/RESULTS.md#broad-scalar-family-screen-at-90-digits)
prices ten recipes on p20, p25 and p30. The
[deeper p25 and p30 screen](benchmarks/RESULTS.md#deeper-ecm-only-family-screen-at-90-digits)
finds complementary splits from GKL4 and independent Hessian at p25
and mapped JKL Edwards and Cd at p30. The
[fresh p25 and p30 full calls](benchmarks/RESULTS.md#fresh-90-digit-p25-and-p30-portfolios-through-native-siqs)
find a mapped Edwards p30 split and price GKL4 misses against
GMP-ECM and immediate native SIQS. A
[fresh complete 90-digit p20 panel](benchmarks/RESULTS.md#fresh-90-digit-p20-portfolios-through-native-siqs)
finds one batch-square factor and validates the native SIQS fallback.
The [shared family portfolio screen](benchmarks/RESULTS.md#b4c-family-feasibility-against-gmp-ecm)
covers all current family representatives on 60/80-digit failed ECM
searches followed by native SIQS. The [family bounds trials](benchmarks/RESULTS.md#per-family-stage-one-and-stage-two-bounds)
compare all current families on fresh p20 inputs at 60/80 digits and
on a smaller 80-digit p25 panel. The [deep family screen](benchmarks/RESULTS.md#deep-family-screen-at-100-digits)
compares ten recipes at two stage-one depths on fresh 100-digit p30 inputs.
The [CPU-priced 80-digit p25 screen](benchmarks/RESULTS.md#cpu-priced-80-digit-p25-family-screen)
compares eleven recipes on six disjoint p25 inputs.
The [priced 80-digit portfolios](benchmarks/RESULTS.md#complete-80-digit-p25-portfolios-at-priced-ecm-cost)
carry selected families into end-to-end calls against GMP-ECM,
automatic B4a and immediate native SIQS.
The [gap portfolio screen](benchmarks/RESULTS.md#80-digit-p30-and-100-digit-p25-portfolio-screen)
prices all ten recipes at 80-digit p30 and 100-digit p25.
The [longer 80-digit p30 screen](benchmarks/RESULTS.md#longer-80-digit-p30-curve-family-screen)
finds different stage-two splits from Suyama-11 quotient and the author
Hessian catalogue. The [fresh complete calls](benchmarks/RESULTS.md#complete-80-digit-p30-calls-with-the-longer-allowance)
favor immediate SIQS for wall time at that allowance. The author Hessian
recipe finds one of four splits and leads aggregate CPU.
The [fixed-stream worker replay](benchmarks/RESULTS.md#fixed-stream-hessian-worker-replay-at-80-digit-p30)
brings four-worker Hessian wall close to immediate SIQS on those inputs.
The [fresh four-worker comparison](benchmarks/RESULTS.md#fresh-four-worker-portfolios-at-80-digit-p30)
favors immediate SIQS for wall time and author Hessian for total CPU
at the tested allowance on six disjoint inputs.
The [fixed-start bounds replay](benchmarks/RESULTS.md#shorter-bounds-on-the-observed-80-digit-hessian-hits)
preserves all three observed Hessian hits at 500K/130M and finds a cheaper miss.
The [fresh matched bounds comparison](benchmarks/RESULTS.md#fresh-matched-hessian-continuation-bounds-at-80-digit-p30)
confirms lower ECM cost and a shared hit. Immediate SIQS still leads wall
across those six inputs.
A [fresh p25 comparison](benchmarks/RESULTS.md#fresh-100-digit-p25-recipes-at-comparable-cpu-cost)
uses independently priced family quotas. A [scaled Hessian chart](benchmarks/RESULTS.md#short-coefficients-for-translated-hessian-curves)
passes full native curve checks in a benchmark image.
The [60 p25 and 100 p20 screen](benchmarks/RESULTS.md#broad-60-digit-p25-and-100-digit-p20-portfolio-screen)
includes immediate native SIQS and automatic B4a controls.
The [balanced 60-digit panel](benchmarks/RESULTS.md#shallow-family-portfolios-on-balanced-60-digit-p30-inputs)
prices 11 shallow ECM policies and favors immediate native SIQS.
The [70-digit family screen](benchmarks/RESULTS.md#broad-70-digit-p20-and-p25-portfolio-screen)
extends those controls to both p20 and p25, with Cd splitting both
p20 cases and immediate native SIQS leading both p25 cases. The
[same-width CPU-priced comparison](benchmarks/RESULTS.md#fresh-70-digit-recipes-at-comparable-ecm-cpu-cost)
on disjoint p20 inputs selects ordinary Suyama for further tuning.
The [matched 70-digit prefix trial](benchmarks/RESULTS.md#matched-suyama-prefixes-before-native-siqs-at-70-digits)
finds useful late splits after the eighth wide curve and an off-size
native-SIQS handoff opportunity, confirmed on independent inputs.
The [stage-two depth comparison](benchmarks/RESULTS.md#shorter-stage-two-at-70-digits)
prices reduced continuation bounds on fixed starts and fresh portfolios.
At 70 digits, a [third Hessian wave](benchmarks/RESULTS.md#fresh-complete-calls-with-a-third-hessian-wave)
adds three p20 splits on the fresh panel. Whole-call ranking versus
the eight-start Hessian and GMP-ECM policies remains uncertain.
A disjoint [mixed Hessian and Suyama comparison](benchmarks/RESULTS.md#mixed-hessian-and-ordinary-suyama-at-70-digits)
uses 11.668 s with 15/24 p20 splits, versus 15.960 s and 11/24
with GMP-ECM. Pure Suyama leads the six p25 guards.
The [Edwards replacement screen](benchmarks/RESULTS.md#edwards-as-a-replacement-first-wave)
loses three original Hessian splits and adds one on 24
fixed p20 parents. A [fresh additional-wave comparison](benchmarks/RESULTS.md#extra-edwards-or-suyama-after-the-mixed-prefix)
recovers one extra split with Suyama and none with Edwards.
The longer Suyama policy leads the tested GMP-ECM schedule
on 16 p20 parents. Neither Suyama bound adds a split on
the next 12 fresh p20 parents. Keep the shared prefix
as the measured control.
The [uniform 70-digit comparison](benchmarks/RESULTS.md#uniform-70-digit-admission-and-end-to-end-comparison)
admits 11/640 first decisions. Native Suyama, the mix and GMP-ECM
all find the same five extra splits beyond the shallow prefix.
The two native families have comparable complete-pair costs.
The census also finds 170 first cofactors at 64–69 digits outside
the root-plus-smaller-child handoff. Two admitted parents incur
downstream memory stops after native SIQS splits.
The [64–69-digit child comparison](benchmarks/RESULTS.md#native-fallback-on-6469-digit-children-of-70-digit-parents)
raises completion from 10/18 to 17/18 by adding native SIQS
after identical ECM work. A sized B4c pretest keeps 17/18
and uses 4.855 s paid wall versus 8.694 s for fallback alone.
The [opt-in root-and-sized-child policy](benchmarks/RESULTS.md#opt-in-sized-child-policy)
preserves the target curve sequence and work on all 18 replays
and resumes the interrupted wide tier to the same factor.
The [short SIQS composition](benchmarks/RESULTS.md#short-siqs-after-sized-child-routing)
completes all ten first admissions on the initial census and
17/18 on the independent census, versus 4/10 and 12/18 under
the sized route. Committed replay and resume checks validate the
explicit mode. The full suite passes with 2,181 tests and 41 skips.
A [lower-cap comparison](benchmarks/RESULTS.md#lower-ecm-allowances-at-64-digits)
finds four additional ECM splits under the current 64-digit
allowance, with uncertain paired whole-call wall direction.
A [matched B1 trial](benchmarks/RESULTS.md#stage-one-depth-under-the-same-64-digit-grant)
finds the same splits on 20 reserved parents at 40K and 80K.
The 40K option settles more starts and spends more ECM
CPU on common misses. A [short B2 screen](benchmarks/RESULTS.md#shorter-stage-two-on-the-paid-64-digit-prefixes)
preserves all 14 retained split ranks at 6.5M and lowers
common-miss component CPU by 14.7%. On a separate set of
23 first 64-digit admissions, 6.5M changes two target
outcomes and uses more whole-call time. The same-start
search needs B2=11,431,035 to retain the later witnessed
prime. Keep 13M for the current sized policy.
The [four-limb first row](benchmarks/RESULTS.md#four-limb-montgomery-work-on-the-capped-wide-tier)
uses the same exact Montgomery reduction as the five- and
six-limb startup paths. It saves 2.5% on two fixed 64-digit
wide misses and about 3 ms per complete admitted parent after
initial library loading. First-use binding variation is measured.
Committed `60773491` reproduces the measured machine code and
passes the full suite, scoped replay and resume.
The same profile scope identifies three GMP-packed product
shapes that account for about half of recorded large-packing CPU.
An isolated short-transform selector passes coefficient checks
and saves 1.4–1.9% CPU on the same capped wide searches.
Whole-call comparisons at 64 and 65 digits confirm matched ECM
work and a mean 0.8 ms target CPU saving, with uncertain total
wall effect. The selector remains experimental.
The [small residual handoff feasibility](benchmarks/RESULTS.md#existing-short-engines-on-unresolved-70-digit-descendants)
replays eight 70-digit parents selected from incomplete
outcomes. Immediate short SIQS completes three additional
parents. The bounded ECM recipe below the SIQS floor
has standalone hits and no integrated gain in the replay.
Independent first admissions finish 21/21 under immediate
short SIQS versus 12/21 on the previous route. Joint
completions cost a mean 11.4 ms additional wall. The
[optional extended short fallback](README.md#algorithms-available)
exposes the added SIQS scope for 70-digit parents. Committed
`444cf4b7` reproduces all 24 results and the interrupted
69-digit resume. Lint, 328 imports and the 2,182-test suite
pass with 41 skips.
A [binding replay](benchmarks/RESULTS.md#first-load-cost-for-paired-and-polynomial-ecm-images)
locates the first-use delay inside dynamic loading. An
isolated single-library trial preserves both native tiers
and lowers fresh-path wall on its two fixed witnesses.
A disjoint 64–69-digit comparison confirms the first-use
gain on 18 calls that reach both tiers. The
[explicit paired image option](ecm/reference_native/README.md#portfolio-use)
binds the selected image to the saved executor. Committed
`151385d0` reproduces the 26 measured outcomes and the
interrupted wide child resume. Lint, imports and the
2,183-test suite pass with 41 skips.
A [matched GMP-ECM comparison](benchmarks/RESULTS.md#sized-b4c-pretesting-against-pinned-gmp-ecm)
completes all 18 first admissions at 64–69 digits.
B4c and GMP-ECM settle the same twelve splits at the
same ranks, with 9.181 s and 11.357 s paid Factor wall.
An exact-prefix B4c prototype removes partial-curve work
from the six misses on that panel. A fresh
[partial-curve screen](benchmarks/RESULTS.md#coverage-of-the-partial-sixth-and-fifteenth-curves)
finds a stage-one factor on wide curve 15 just before
the cap. The hit avoids native SIQS and saves 0.725 s
in the original parent replay. Keep the sized work caps.
The [late-factor profile](benchmarks/RESULTS.md#cpu-and-retained-storage-on-the-late-factor-search)
attributes the main costs to four-limb Montgomery
arithmetic and polynomial products. Straight-line
row trials show mixed timings.
The [28-byte transform comparison](benchmarks/RESULTS.md#shorter-transforms-on-28-byte-ecm-moduli)
finds five profitable product shapes. Combining the short
routes with fixed-limb CRT reduces target ECM CPU by 4.7%
on 18 fresh original-parent calls with identical splits and
handoffs. A [shared-path confirmation](benchmarks/RESULTS.md#shared-siqs-path-confirmation-at-6668-digits)
completes 24 more parents in 8.978 s, versus 9.139 s for
current B4c and 11.877 s for pinned GMP-ECM. All three
find the same 20 target splits at the same ranks. The
candidate's fixed-witness profile retains 178 KB less
native continuation storage. The [opt-in sized-child setting](ecm/reference_native/README.md#portfolio-use)
is available at `04a2fe65`. Committed QA matches all 48
portfolio replays, both adjacent byte-width guards, the
late curve-15 factor and an interrupted curve-six search.
Six reference builds, native arithmetic under UBSan,
lint, 328 runner imports and 2,184 tests pass with 41 skips.
A [conditional curve-family screen](benchmarks/RESULTS.md#curve-families-after-the-first-eight-wide-suyama-starts)
keeps the first eight wide Suyama starts and compares
eight suffix recipes. Hessian finds two factors missed by
native Suyama and misses one Suyama split on ten survivors.
The [mixed-suffix holdout](benchmarks/RESULTS.md#mixed-suyama-and-hessian-suffix-on-original-parents)
favors ordinary Suyama on 18 survivors. GMP-ECM finds a
third split on wide curve eight. An [exact quadratic replay](benchmarks/RESULTS.md#quadratic-stage-two-on-the-held-out-gmp-only-factor)
matches stage one and recovers the factor in an isolated
native quadratic pass at nominal B2=8M.
The [fresh schedule comparison](benchmarks/RESULTS.md#fresh-quadratic-and-cubic-schedules-at-6668-digits)
keeps 13M cubic. The mixture preserves all splits on 18
whole parents and 53 separate first cofactors, with no
measured gain in coverage or cost on either fresh set.
The explicit chart API accepts raw Suyama parameters in
`fe58ffb9`; 60 end-to-end replays preserve exact outcomes
and handoffs. The full suite records one separately reproduced
SIQS thread-order assertion.
The [70-digit p30 handoff screen](benchmarks/RESULTS.md#cpu-priced-70-digit-p30-handoff-screen)
finds immediate native SIQS ahead of all ten priced ECM recipes
and automatic B4a on four fresh semiprimes.
The [matched JKL representation comparison](benchmarks/RESULTS.md#matched-jkl-edwards-representations-through-stage-one)
checks equivalent stage-one output from the same author starts at all three widths.
The [matched Hessian representation comparison](benchmarks/RESULTS.md#same-curve-hessian-representations)
checks both stages at 60/70/80/90/100 digits. Translated x-only PRAC
has the lowest complete ECM CPU on those fixed starts.
Complete-curve measurements also price the rational doubling prototype
and attribute the 100-digit short-plan cost to polynomial continuation.
The [F3 options and radix-four screen](benchmarks/RESULTS.md#b4c-f3-option-and-radix-four-screens)
establishes exactness and identifies two improvement candidates for
independent confirmation. The
[truncated RNS transform screen](benchmarks/RESULTS.md#exact-truncated-transforms-for-zero-tail-products)
verifies the new inverse against the full transform and NTL. Deep
full-call replays leave transform selection open. The
[fixed-limb CRT screen](benchmarks/RESULTS.md#fixed-limb-crt-accumulation)
finds repeatable CPU gains on scalar curves and a 100-digit full-call
gain, with an unresolved cold 80-digit hit. CPU and allocation
captures isolate the CRT reduction change and verify cleanup.
Local evidence is in
`v2/audit/b4c/CURRENT.md`.

**Native SIQS automatic admission — 25 November 2026.**
The complete wrapper/recipe/builder package now lives under `v2/qs/native_siqs`.
Fresh eligible SIQS stages prefer a checked optional native build; unavailable
builds select Python before setup. Custom numerical/worker/budget policies,
explicit Python and checkpoint resumes retain Python. Native failures after
admission propagate. A stopped one-shot native collection records its charges
and discarded state in a schema-15 receipt, resuming at a fresh Python boundary.
See [scope and build instructions](qs/native_siqs/README.md).
Committed-only `361cf888` passes 1,975 tests (30 expected optional skips),
including actual native admission, interruption and balanced 60/70/80 execution.
All six selected images rebuild; scalar automatic execution also passes.
Local validation and preserved charges: `v2/audit/qs_auto_20261125/`.

**B5a explicit native SIQS — delivered, 25 November 2026.**
The standalone C/GMP/pthread engine is packaged for explicit 60/70/80/90-digit
selection, with NEON and scalar builds, independent generated cofactor ECM,
cached elimination and larger-regime block Lanczos. Source lineage is
`f6b83017`; selective integration `bf4fc765`, cleanup `a982e289`. The original
delivery required explicit selection; the later automatic admission above adds
optional native selection. See [build and use](qs/native_siqs/README.md).
Committed-only `0f5f5f56` passes 1,953 tests (30 optional skips), lint and
321 ordinary benchmark imports. All six NEON/scalar images have 470 actual
native checks without skips, with exact executable-section applicability for
the final rebuild. The four-input whole-process shipping panel completes at
0.574/1.160/7.086/55.598 seconds for 60/70/80/90 digits on battery power; these
are applicability observations, not a new comparison. This delivery closes
the optimization campaign. Later automatic admission is documented above;
broader population confirmation, activation-cost recalibration and remaining
architectural opportunities are separate follow-ups.
Local delivery: `v2/audit/b5a/shipping_20261125/`.

Native phase navigation: `v2/audit/b4a/PHASED_PLAN.md` retains completed
requests, freezes and charges. B4a boundary closeout and final 3F are delivered
within their declared scopes; the campaigns retain separate accounts.
C5 retains generic reducers and A2a retains GCD/inverse/divisibility helpers.

The following B4a record describes its task-branch validation before the
mainline integration recorded in the roadmap completed register.

**B4a automatic whole-native activation — historical task-branch record.**
Executable/test source `dd5a60f`; integration subsequently shipped in
`53bac6c`. Normal no-native-flag CLI
and bounded-library calls now lazily engage admitted C/GMP scalar/pthread ECM
within the [precise default scope](README.md#automatic-ecm-execution-scope).
Default 140-curve work uses eight pthreads; 50/70-digit parent-RNG plans use
scalar C. Below 40 digits and borrowed/retained 80-digit work keep Python after
inconclusive nine-input comparisons. Numerical effort, streams and algorithms
remain unchanged; optional dependencies remain optional, with no runtime build.

Fresh confirmation has 684 measured calls, zero censors/exactness/identity
failures, three/six/nine independent-input stop rules and explicit uncertainty.
Cold 60/80/100-digit ratios are approximately 0.51–0.52 of the pre-activation
default. These are finite ECM split/quota endpoints, not full factorization or
population/p90 claims. Final committed-only QA passes 1,834 tests (30 optional
skips), lint, 321 ordinary imports and scalar/pthread builds; OpenMP is optional.
Fresh bounded 60/70 ECM-to-QS pairs match 12,248/1,664 canonical rows, with
native quiescence and complete release. Short Python ECM adds approximately
15–20 ms in the measured fallback guard; do not claim unchanged serial cost.

Current local entry:
`v2/audit/b4a/auto_native_activation_20261112/AUTO_NATIVE_HANDOFF.md`.
It includes source/build identity, current cost tables, B5a trust/consumer
requirements, all failures/charges and retained/removed cache paths with hashes.
All 41 reservations are settled: 2316.6459871241823 wall / 10658.204101 CPU
seconds. Historical grants, drift-r1 and losses remain intact. C5.M is the next
separate ECM arithmetic lever; combined integration must recalibrate its source.

**B4a native boundary closeout and final 3F — delivered, opt-in.**
Entry `410eba0`; executable production `6a34003`, test-only QA `3bb5a69`,
fresh confirmation source `52aae12`. Coarse observed C segments, native
metadata/index/refill, accepted catalogue/plan reuse and lazy imports are
retained. Later alternatives establish no useful improvement. All original
and B15a obligations, combined ceilings and C5.M limits are reconciled locally:
`v2/audit/b4a/native_boundary_closeout_20261111/FINAL_HANDOFF_R1.md`.
Committed-only QA passes 1,805 tests (14 optional skips), lint, 317 ordinary
benchmark imports and all three reproducible native builds; final documentation
changes preserve executable applicability. Failures and charges remain intact.

Fresh affected ECM completes 1,512 calls on 6/9/6 independent 60/80/100-digit
inputs, both anchors and separate cold/retained owners, without censors.
The pooled pthread/B12 contrasts support conditional gains; 60-digit deep
retained performance remains inconclusive. Three adverse successful retained
cases remain in the tables. All 144 recovery and 144 cheap cells pass.
Three 60-digit integration pairs and one conditional 70-digit pair complete
with identical common canonical QS work, waiting native workers with zero
observed CPU advance, and full final join/context/metadata release. The native
70-digit total is slower; QS-dominated totals are descriptive. No further
70-digit integration question remains. Delivery and current cost tables:
`v2/audit/b4a/confirmation_3f_20261111/3F_HANDOFF.md`.

Keep explicit scalar 256/team 128, pthread four shallow/eight deep,
dynamic/chunk 1/capacity 32, ordinary GMP/generic O2. Live children retain the
exact full-tree observation fallback; childless costs are conditional. The two
project-local cache archives are retained with sizes/hashes and all removed
versions inventoried. All owned executions are drained and both grants remain
within their ceilings. Broader population/p90 and fully powered balanced
promotion gates remain unresolved; C3a/C11 own engagement recalibration.
No merge, push, routing or automatic-default change.

**B4a native oversubscription screen — delivered.**
Entry `ed139a1`; final changed-source checkpoint `cbdae41`. Whole-owner pthread
and supplied OpenMP support 1–16 with checked build capabilities, exact replay,
actual-rank work and lifecycle admission. All 216 clean count-screen calls pass
on three exposed 60/80/100-digit inputs and 37/64-curve shapes. No count above
eight demonstrates a useful complete-latency gain; retain the explicit eight-thread
sustained recipe. Higher counts cost more CPU. No finalist advances.
Committed-only QA passes 1,786 tests (14 optional skips), lint/format, 311
ordinary benchmark imports and all three native builds. Historical failures
and charges remain separate; fresh 3F and automatic defaults are unchanged.
Delivery, per-input costs, tail/allocation evidence and exact new resources:
`v2/audit/b4a/oversubscription_20261111/OVERSUBSCRIPTION_HANDOFF.md`.

**B4a renewed CPU/heap tuning — delivered.**
Entry `e8abaa7`; implementation `08d4689`, stable build identity `8263fbe`.
Shared immutable cursor indexing removes per-curve copies; pthread notifications
retain explicit observer progress with fewer wakeups. Matched six-input deep
pthread-four costs are 0.959 cold and 0.939 warm versus delivered source;
individual 98⅓% intervals exclude one. Scalar timing remains inconclusive.
Current complete costs support explicit pthread-eight for sustained 37-curve
work, with four retained for short/CPU-constrained use. Ten adds no useful gain;
matched OpenMP-eight does not beat pthread. Generic O2, scalar 256/team 128,
dynamic/chunk 1/capacity 32 and automatic routing/defaults remain unchanged.
New actual CPU/GC/JIT/worker evidence, all failures/charges, 252 cost calls,
108 successful recovery calls and 120 cheap cells are retained locally.
Committed-only `8263fbe` passes 1,781 tests (14 optional skips), lint/format,
311 ordinary benchmark imports and all three native builds with reproducible
instruction placement. Fresh 3F and balanced completion remain unexecuted.
Delivery and successor proposal:
`v2/audit/b4a/profile_reinvestigation_20261111/3P_HANDOFF.md`.

**B4a post-integration native tuning — delivered.**
Entry `2b46e3f`; retained submul, private wide numerator, supported GMP division
entry and checked root-query transport preserve formulas, resources and replay.
Thirteen mechanism decisions retain generic O2 and explicit pthread
4/dynamic/chunk1/capacity32. The final 648-call panel has no resource censors;
90 recovery and 96 cheap cells pass. Deep warm pthread/entry is 0.945
[0.901, 0.991] on six exposed ECM inputs, an individual model interval;
most other before/after cells remain inconclusive. No fresh/population claim.
Implementation `0c7c327` passes 1,778 committed-only tests (14 optional skips).
Formatting-only `fb52b8c` has identical test ASTs and passes full lint/format
and 311 ordinary benchmark imports. All three native builds are ready.
CPU/heap/JIT evidence, exact charges and limitations:
`v2/audit/b4a/post_integration_tuning_20261110/HANDOFF.md`.
The new 3F plan is frozen and unexecuted; broad balanced completion is separately
unfunded and does not gate valid affected-ECM confirmation. Automatic routing,
numerical effort and defaults are unchanged.

**B4a 3P — delivered production integration and tuning.**
Entry `4f30d87` includes repaired H3 accounting. Explicit scalar/pthread/OpenMP
owners use the real portfolio, publication and checked replay paths. Private
contexts grow with live jobs; numerical work and resource checks are preserved.
Integrated cold/warm controls, per-family CPU/heap diagnostics and the bounded
team screen retain four/dynamic/chunk 1/capacity 32. Pthread remains the simpler
eligible runtime because no OpenMP contrast clears the frozen gates. Timing
and drift limits remain explicit; no fresh-confirmation or population claim.
Committed-only source `908023b` passes 1,775 tests (14 optional skips),
full lint and 311 Git-listed ordinary benchmark imports with all three native
builds.
Delivery, exact separate charges, limitations and the frozen 3F plan:
`v2/audit/b4a/production_3p_20261110/3P_HANDOFF.md`.
Automatic routing, effort and defaults are unchanged. This request stops at 3P.

**B4a native backend phase — delivered 10 November 2026.**
Real whole-curve OpenMP is admitted and compared with matched LLVM pthreads;
existing pthread signaling and explicit four/dynamic/chunk 1/capacity 32 remain
selected. Generic O2/ordinary GMP, coalesced yields and scalar 256/pthread 128 remain.
The broad common comparison is inconclusive; a limited deep-cold OpenMP gain
in refinement does not establish general adoption. Short-active wait is rejected
for added CPU without a supported wall gain. Committed source `5194951` passes
1,761 tests (14 optional skips), lint and 310 ordinary benchmark imports
with required native builds.
Request, current costs, limitations and exact separate charges:
`v2/audit/b4a/native_backends_20261110/DELIVERY.md`.
No broad confirmation, routing/default promotion, merge or push.

**H3 — Done, integrated locally on master on 8 November 2026** from
`codex/h3-resource-limits` at `e3c371e`, based on `40d2367`. Only root wall,
aggregate CPU, sampled current owned-process-tree RSS and an optional checkpoint
save cap may refuse resources. Wall/CPU default to unlimited; RSS defaults to
floor(80% of physical memory). Internal refusal ceilings and prepaid worker
leases are removed. Numerical recipes and retained capacities are unchanged.

Premerge committed-only source `e3c371e` passes 1,404 tests (9 optional skips),
full lint and all 267 benchmark imports. Fresh fixed-work QS/ECM equivalence
against `40d2367` also passes. Post-merge QA receipts, the retained incident
qualifications and branch adapters live in `v2/audit/h3_resource_limits/`.
No performance adoption or remote push is included.

| Dependent tables | Revalidation required after H3 |
| --- | --- |
| C3a | Portfolio allocation, pretest/fallback handoff and completion costs |
| B12 | Cold/pool/warm, startup/engagement and worker-selection cost tables |
| A7a | Packet/cache, worker economics and engagement/dispatch tables |
| B4a | Native startup/preparation, engagement and worker-economics tables |

Retain existing selected values until their owners validate the combined
committed source; historical measurements do not establish current costs.


**A7a — Done, local integration on 9 November 2026.** The selected
current-collector implementation uses H3 observed root resources, Y0 numerical
policy and automatic process-QS routing by original input digits. Select the
nearest worker row, ties toward the smaller size; below 40 use serial S0.
Above 70 inherits C8/p64 and is explicitly extrapolated. Pools start only at
an eligible SIQS handoff. `qs_workers=None` or CLI `--qs-workers serial`
forces serial S0. Explicit configurations and saved execution recipes win.
Existing ECM policy, pretests and portfolio SIQS eligibility are unchanged.

| Digits | Selected worker / packet | Evidence |
| --- | --- | --- |
| <40 | Serial S0 | Retained serial path |
| 40 | C4/p4 | Restricted G3 cold/warm calibration |
| 50 | C4/p8 | Three-input worker calibration |
| 55 | C4/p16 | G4 and three-input worker calibration |
| 60 | C8/p16 | Three-input worker calibration |
| 65 | C14/p64 | Three-input worker calibration; G4 used C10/p64 |
| 70 | C8/p64 | Three-input calibration tie; G4 used C10/p64 |
| >70 | C8/p64 | Extrapolated; new 75/80 Python-worker probes require a separate finite plan |

G4 confirms 1.97x at 55 and 3.10x at 65 against matched Y0 serial S0.
At 70, C10 completes 3/3 versus S0's 2/3; completed pairs are about 3x
and the censored pair is >2.60x. No aggregate censored-row interval is
assigned. Selected 65/70 recipes differ from G4's C10: worker calibration
supports faster/tied outcomes within measured drift, not fresh confirmation
of those exact recipes. C6@60 and C12@65 are possible cheaper ties from
single-input extension screens, not adopted replacements. The extension
stops at 12.20% drift before continuation; odd-count validation is incomplete.
The requested local adoption closes A7a without claiming global optimality,
mainline population/p90 gains or a fresh 60-digit guardrail.

Committed-only premerge QA on `a265f87` passes 1,636 tests (nine optional
skips), lint and all 295 benchmark imports. Exact master QA receipts
remain local under `v2/benchmarks/results/a7a/final-merge-20261109/`.
Earlier G4, reduced worker race and stopped-extension evidence retain their
source identities in adjacent `results/a7a/` directories. The existing H3
integration already includes local master `755c312`; numerical anchors and
worker fields match their frozen receipts. C3a/B12 dispatch, engagement,
allocation and worker cost tables require revalidation on this integration.
No remote push or new 75/80 probe is included.


B12/F4's delivered process-ECM scope is integrated on mainline. Its separate
[ready-first startup follow-up](ROADMAP.md#b12-f4-in-progress) remains In progress:
real-spawn/arithmetic, failure/restart and full committed-checkout QA, then a
small startup comparison are pending. The normal bounded portfolio retains QS fallback.
Cold cheap defaults bypass the selector; the selected larger/warm worker
configurations remain cost-gated. ECM-specific execution now lives in the flat
`ecm/` package, with compatibility aliases for old imports, bundled Python
program/policy constants and explicit compatibility versions instead of runtime
source-file scanning. Numerical schedules and worker choices are unchanged.
Committed-only refactor source `08a9011` passes 1,360 tests (9 optional skips),
full lint and 265 benchmark imports. Local QA receipts: `v2/audit/ecm_layout/`.
That QA run released its owned performance lock; this is not a live
availability check.

Earlier admission-only verification on `c40298e` removes about 44 ms at cold
30/50/70 defaults, without importing the selector; 20-digit behavior is unchanged.
This refactor adds no new performance claim.

Matched ECM-only 60/80/100 fixtures with 18-digit smaller factors show
2.73/2.46/2.66x cold and 5.63/5.96/5.37x warm time-to-factor gains. These
exposed fixtures do not establish whole-portfolio, balanced or population-p90
gains. The [results](benchmarks/RESULTS.md#b12f4-ecm-only-selected-default-comparison-5-november-2026)
retain failures and cheap-path regressions; the [recorded exception](#recorded-automatic-ecm-adoption-exception--5-november-2026)
records component closure separately from those pending broader claims.
Original delivered-component evidence: `v2/audit/b12_f4/`; that task worktree
and its temporary checkouts are removed. The ready-first prototype remains
isolated on `codex/ecm-ready-start` with local `v2/audit/ecm_ready_start/` notes.

B4a continuation synchronizes committed A7a master `cb37da3` through `21003b6`.
Scalar ordinary-GMP and C-only pthread correctness pass on `0f2fee3`: committed
archive builds, 1,712 tests (20 optional skips), lint and 308 ordinary benchmark
imports. Native tests execute, including fixed boundaries, scheduling/faults,
signal cancellation and repeated saved-history resume. Contexts/programs reuse;
threads create/join per dispatch. Defaults remain unchanged. Warm fixed-work
calibration supports no adoption; CPU profiling failed its recorder/timer lane,
so further measurements stop pending a revised diagnostic plan. Startup,
engagement and worker economics still require recalibration. Local entry:
`v2/audit/b4a/native_admission_research_20261109/DELIVERY.md`.

B4a Phase 1 steps 0–3 are complete on the task branch. `0df3dc3` adds
explicit `c-gmp-full` Suyama setup, both classical ECM stages, normal GCD and
strict/ordered recovery in retained C/GMP contexts. Scalar canonical checkpoint
export is transactional; threaded assignment/history resume remains intact.
Full committed-only QA on `fa2a4cc` runs 1,741 tests (20 explicit optional
skips), full lint and 308 ordinary benchmark imports with both builds present.
All 20 new whole-native tests execute. The earlier checkpoint-design stop is
resolved; its original delivery and charges are preserved locally.

Polling amortization (`7124730`) and persistent pthreads (`621da17`) have
deterministic clock/generation/drain/close coverage. The same-cell step-1 warm
re-baseline and matched lifetime comparison established no consistent complete
speedup or noise reduction. The full-native Tier 1 screen now completes all
720 clean cold/warm calls, 120 A/A and 120 separate phase calls, across three
inputs per 60/80/100-digit anchor and four bounds. Full-native scalar loses;
cold parallel gains are scoped, and large warm drift makes most warm gains
ties. No default or universal worker selection is adopted. Startup, engagement,
process/thread economics and combined-source dispatch still need recalibration.
Local handoff: `v2/audit/b4a/phase1_20261109/PHASE1_HANDOFF.md`; raw continuation
receipts, freezes and retained builds: `continuation_01/` below that directory.

B4a planning update: the expanded rolling candidate ranking and first coherent
execution bundle are in
`v2/audit/b4a/optimization_selection_20261109/OPTIMIZATION_PLAN.md`. It replaces
the earlier candidate-count restriction. Subsequent work is selected from
measured complete costs, uncertainty and remaining resources. This planning
update launches no implementation, profiling or performance campaign.

B4a Phase 2 is complete on the task branch. The actual-child query and checked,
build-prepared CFFI descriptors support complete-cost improvements over C1.
Numerical work, semantic checks, root resource polls and defaults are unchanged.
The controller now uses the repository's Mach time conversion with libproc
exited-child CPU fields; nested reaping and CPU/RSS/wall cleanup are validated.
Historical stopped stages, observer failures and conservative charges remain.

The optional owned-limb packet passes signed/alias/width/recovery tests but
does not establish a complete-cost win; it stays disabled. O3, exact M4, LTO
and independently trained PGO screens retain generic O2 under uncertainty.
A complete exact-M4
SME multiply/carry/division/square pipeline passes real-width/tail exactness
but loses to both scalar controls; no vector path is integrated. The scoped
NEON loss is unchanged. Final committed-only ordinary and optional-limb builds
each pass 1,751 tests (20 optional skips), lint and 308 benchmark imports on
`b620d6f`. The final 972-call cold size screen and separate 288-request warm
anchor screen retain Python, C1 and scalar/T1/T2/T4 comparisons, uncertainty
and all charges. Improvements over C1 do not establish universal superiority
over Python. Phase 3 owns fresh adoption, worker/dispatch tuning and combined
recalibration. No defaults, merge or push change. Current local handoff:
`v2/audit/b4a/phase2_20261109/PHASE2_HANDOFF.md`.

**Remaining B4a native ECM REQUEST delivered — 9 November 2026:** explicit
coalesced unit yields, scalar 256/pthread 128, exact registration observation
and four threads/dynamic/chunk 1/capacity 32 are selected. Bounded expression,
profile/heap, team and fresh confirmation work is delivered with failed-search,
80-digit warm and H3/B12 integration qualifications. Ordinary/optional-limb
committed-only checks pass 1,756 tests (14 optional skips), lint and 309 benchmark imports;
the failed limb cleanup receipt/charge has a validated completion supplement.
Defaults are unchanged. Separate backend research/phases remain pending.
Local delivery: `v2/audit/b4a/remaining_native_ecm_20261109/DELIVERY.md`.

Read this first, then the [live backlog](ROADMAP.md) and [stable policy](POLICY.md).
[Results](benchmarks/RESULTS.md) hold numerical evidence; the
[completed register](ROADMAP.md#completed-register) holds delivered milestones.

## Target metric and workload

Minimum complete-factorization wall time on the Apple M4 / 24 GiB / 10-core
machine. All cores are available; report total CPU, peak memory and startup/
cancellation cost. Use equally weighted uniformly sampled 60/80/100-digit
integers, with median/p90 time and completion per band. Balanced-semiprime
completion at 60/70 is a must-not-regress constraint. Feasibility at 100 is
unestablished. Optional native backends retain a working pure-Python/PyPy
fallback. These declared objectives and censoring rules are in
[policy](POLICY.md#scope-and-standing-directions).

## Model and effort key

For new tasks, **Sol** means **GPT-6.1 Sol** (`gpt-6.1-sol`); **Astra** means
**GPT-6 Astra** (`gpt-6-astra`). Use Sol for bounded implementation, measurement
and integration; use Astra for difficult algebraic/provenance invariants and
new solver designs. `high` fits controlled execution/reconciliation; `xhigh`
fits coupled correctness/selection decisions. Reserve `max` for a named
unresolved proof, failed invariant or derivation.

Roadmap task rows own scope-specific recommendations. Use a fixed model/effort
for the requested chat phase; this guidance authorizes neither autonomous
switching nor delegation. A separately requested frozen-execution phase may
use Sol / high where its row permits it. These are engineering recommendations,
not Factor model-benchmark results. Earlier assignments are retained in
[policy history](#policy-history-and-recorded-decisions).

## Current automatic defaults

These are current committed behavior, not claims that every routed band passed
an experimental gate. Sources: [SIQS selector](qs/defaults.py),
[portfolio routing](portfolio.py), [ECM defaults](ecm/defaults.py) and
[chain eligibility](ecm/chain_options.py). Explicit settings and saved policies
win. Native means Python integers on PyPy implementing Python 3.11.

The bounded portfolio retains exact preprocessing, rho, p−1 and its
existing ECM selection. Automatic SIQS eligibility remains exactly 40 and
50–60 native digits; explicit `--siqs`/`--method siqs` selects it elsewhere.
Whenever eligible native SIQS is reached, omitted `qs_workers` uses the table
above. Explicit `qs_workers=None` forces serial. Unsupported explicit engines
and non-native backends retain their serial implementation; SSS stays opt-in.

`default_siqs_config()` uses Y0 at native 50+ digits, with the nearest numerical
anchor (ties toward smaller) and explicit extrapolation above 70. Below 50,
other backends, explicit constructors and `recipe="reference"` retain their
previous numerical fields. Saved configurations are restored without rerouting.

| Y0 numerical anchor | Counted factor-base entries | A factors | Collector |
| --- | ---: | ---: | --- |
| 50 | 1,800 | 6 | Bounded yield, presieve+unroll4+parity_two |
| 55 | 2,500 | 7 | Same Y0 collector |
| 60 | 5,000 | 8 | Same Y0 collector |
| 62 (retained numerical policy) | 6,000 | 9 | Same Y0 collector |
| 65 | 8,500 | 9 | Same Y0 collector |
| 70 | 10,500 | 10 | Y0 larger large-prime/product geometry |
| 75 (unconfirmed) | Prime bound 400,000 | 11 | Retained Y0 larger geometry |
| 80 (unconfirmed) | Prime bound 600,000 | 12 | Retained Y0 larger geometry |

All listed 50+ geometries retain 65,536 half-width, a 64-polynomial family quota,
pool 64, 2 MiB
power plan, 32 MiB sparse queue and collection pacing. The actual Gray
limit at 50 is 32. The 40-digit numerical
recipe retains its existing 5,000 prime bound, five A factors and window pacing.

Every fresh automatic SIQS configuration at every supported size/backend
selects `sign_policy="swap_high"`, `polynomial_policy="parity2"`,
`multiplier_policy="parity2_wide"`, `multiplier=0`,
`assignment_policy="windowed_pair"`, `root_update_policy="batch"` and composed
`parity_two` marking. The C10a-01 all-size promotion is an explicit policy
decision before fresh confirmation; the [results and limits](benchmarks/RESULTS.md#c10a-01-coupled-polynomial-defaults)
retain the 65-digit failed canary and censored 70-digit control. Other sizes
keep generic reference parameters with these selected policies;
there are no new calibrated 61+ presets or portfolio bands.
Native calibrated collectors above select a 32 MiB sparse-queue ceiling within
the existing owned allowance, with charged rebuild and exact fallback for
unsupported paths or capacity refusal. The combined C10a-07 policy is adopted.
Its 50/55/60 panel is exploratory; drift acceptance was unmet and the additional
18-call confirmation was not run. Other sizes,
backends and explicit recipes are unmeasured policy extrapolations. See the
[adoption and limitations](benchmarks/RESULTS.md#c10a-07-face-and-queue).

All calibrated bundles retain half-width 65,536, windowed paired assignments
and a 64-polynomial family prefix. Root wall and CPU are unlimited when omitted;
there is no work grant. Root RSS does not choose a different numerical recipe.
The [configuration guide](qs/CONFIGURATION.md#explicit-and-automatic-selection)
explains endpoint/product controls, explicit reference recipes and charged
base-count resolution. Historical experiment ledgers retain their own limits.

| ECM / shared portfolio scope | Numerical/cache eligibility | Current automatic choice | Adoption evidence and limits |
| --- | --- | --- | --- |
| Exactly 30 digits | Root observed resources; retained numerical eligibility | compact64: `(2000, 50000, 64)` | [C3 decision](benchmarks/RESULTS.md#c3-bounded-ecm-allocation-and-handoff-10-october-2026): **Adopted before fresh confirmation**; oversized comparison Inconclusive, source screen unstable. |
| Exactly 40 digits | Same root resources | escalating140: `(200, 7700, 10)`, `(2000, 81000, 30)`, `(10000, 554000, 100)` | Same [C3 adoption](benchmarks/RESULTS.md#c3-bounded-ecm-allocation-and-handoff-10-october-2026) and limitations. |
| Other sizes, or explicitly selected paired executors | Retained size/backend policy | Retained fixed32 numerical schedule | [C3 scope](https://github.com/nishanth17/factor/blob/4a946b8d6294d51ac5d9c36f61880cc63d5b59fd/v2/ROADMAP.md#calibrate-automatic-selection-and-handoff-c3-then-g1); not a measured optimum for every size/backend. |
| Supported native schedule with B1=2,000, at least 8 curves, chunk 16 and B2 below 2^64 | Compatible numerical schedule and retained program/chain caches | Reused PRAC/batch16; unsupported jobs use B4 ladder | [B3 adoption](https://github.com/nishanth17/factor/blob/4a946b8d6294d51ac5d9c36f61880cc63d5b59fd/v2/ROADMAP.md#b3-production-integration-acceptance-9-october-2026). Wider allocation/population confirmation remains open. |
| Bounded p−1 / portfolio p−1 | Root resources; finite numerical bounds | Direct gap recurrence, p−1 chunk 64 | [A6 adoption](https://github.com/nishanth17/factor/blob/4a946b8d6294d51ac5d9c36f61880cc63d5b59fd/v2/ROADMAP.md#p53--improve-p1-powering-and-continuation-independently): stage evidence favorable; extended integer portfolio remains Inconclusive. |

## A7a 75/80 probes reported — 8 November 2026

Both approved, single-input cold probes are finished on `5526118`. Frozen
C10/p64 passes the amended 32 GiB ownership grant with 1 GiB worker / 256 MiB
runtime, 6 GiB parent and 256 MiB checkpoints. Both return internal QS
`memory_limit` events before filtering or a matrix solve; neither the 18 GiB
live-RSS guard nor wall/CPU grants stopped the calls. Feasibility remains
unestablished. The precise sub-limit is unrecorded; physical memory exhaustion
is not demonstrated.

Progress, thermals and outer checkpoints are saved. The existing terminal
internal-memory path clears the live QS job, so these checkpoints do not
retain collected rows. Precise refusal attribution and retaining that state
are proposed next work before another expensive call. The separate cooperative
RSS cancellation/checkpoint path passes focused tests. Committed-only QA:
1,579 tests (nine optional skips), lint and 292 imports. The same-source 80
probe reuses that passing QA. Both controllers exited after draining actors
and releasing their locks. No retry, extra candidate or adoption.

Canonical local reports in main's ignored archive:
`v2/benchmarks/results/a7a/probes-20261108/REPORT.md`.

## A7a restricted G3 reported — 8 November 2026

The approved worker-count/packet-width search completes all 100 calls on
committed runtime `60bfd95`: cold 40/55/70 and warm 40. Frozen experimental
process recipes are C4/p4 at 40 cold/warm, retained C4/p16 at 55 cold, and
C10/p64 at 70 cold. The 55-digit worker ranking is inconclusive under control
drift; unadvanced 70-digit recipes have only one input. These are calibration
choices, not a confirmed all-regime optimum or a mainline speedup claim.

Default block/root loops now use construction-time specialized kernels,
including transitive prime-power lifting. Explicit alternative mechanisms
remain available. Matched 50/65 prefixes preserve signatures and scanned
positions. Committed-only QA passes 1,575 tests (nine optional skips), lint
and 292 benchmark imports. Native stamps remain selected; the footprint and
background-QoS diagnostics do not establish a cache limit or a pure E/P ratio.

Owned actors drained and the controller exited, releasing its performance
lock. Detailed report and exact recipes:
`v2/benchmarks/results/a7a/g3-restricted-20261107-r2/REPORT.md` in the main
repository's ignored evidence archive. No G4, intermediate verification,
75/80 factoring, default adoption, merge or push was run within G3. Its static
75/80 derivations exceeded the original 22 GiB allowance. Subsequent amended
probe grants and outcomes are reported above; frozen G3 evidence is unchanged.

## A7a G2H complete — 7 November 2026

The approved overhead stage is complete on `codex/a7a-regime-tuning`.
Independent packet measurements include 1/4/8/10 workers and local execution.
Family affinity, grouped exact lease charging and byte-sized hit stamps are
implemented as explicit experimental choices. Matched full-factor checks and
the requested byte/native remeasurement do not establish a new wall-time gain;
their failures, uncertainty and original source identities remain preserved.
Current-source cold coverage completes at 40/50/55/60/65/70 digits.

The requested final source-gap check closes the remaining validation gap:
36 interleaved fixed-work calls, three inputs per representative size and
three repetitions per source/input, all match relation signatures and scanned
positions. Aggregate collector-time ratios meet the requested Tier 1 3%
criterion at both 50 and 65 digits. The diff audit lists default-path guards
and construction changes; it does not claim those paths are untouched.

Worker active, queue-wait and publication timelines are required in G2H/G3
process calls and disabled in G4 confirmation. The runner enforces this before
starting actors. Committed-only QA on `1b5ab81`: 1,572 tests, nine optional
skips, lint and benchmark imports pass. The measurement window is released.
Final closure, fixed options and diff audit:
`v2/audit/a7a/g2h-closure-20261107/REPORT.md`.
Earlier full evidence, timeline tables and repricing remain in
`v2/audit/a7a/g2h-report-20261107-r2/REPORT.md`.
Anchor tuning, fresh confirmation, probes and adoption remain pending;
G3 requires explicit approval.

## A7a G2 coverage report — 7 November 2026

The approved corrected continuation has finished all 24 coverage cells over
cold 40/50/55/60/65/70 and warm 40/50. All strong-serial/process calls complete;
literal mainline reaches its wall limit at 60 and exhausts its generic preset
at 65/70. One balanced input per size establishes feasibility and costs, not
selected recipes or fresh confirmation. Historical reference failures remain.

The representative CPU/heap capture was recovered through a scoped review
without repeating factoring. Fix `88430a5` distinguishes an intentionally
unsampled worker from a missing required stream; full captures still require
every owned process. Committed-only QA covers 1,548 tests (9 optional skips),
lint and 291 imports; two host-inspection permission errors passed when rerun
with host access on identical source. CPU accounting, sparse preparation and
budget checks supplied the overhead candidates reported above. Configuration
tuning, confirmation, probes and adoption remain pending. Local cost/resource
report: `v2/audit/a7a/g2-report-20261107/REPORT.md`. The owned lock is released.

## A7a preparation gate — 7 November 2026

G1 passes on isolated source `62854f9`: 1,546 committed-only tests (9 optional
skips), lint and 291 benchmark imports; fixed-work signatures survive observer
on/off checks, and literal-mainline cold/warm calls reconstruct correctly.
The driver binds approval to the exact stage/source/corpus and rejects missing
coverage, invalid grants and automatic retries of unfinished attempts. Fresh
certified confirmation inputs are reserved for the three/six/nine-input rule.
Observer overhead on short prefixes remains inconclusive; optional counters
stayed off in the separately approved G2 coverage. No per-regime winner,
large-probe completion or automatic-default change is established.
Local report: `v2/audit/a7a/g1-20261107/REPORT.md`.

## Work in flight

The [roadmap](ROADMAP.md#in-progress) owns acceptance-open branch contracts.
The older B12/F4 ready-first and standalone A8/D1 checkpoints require inspection
against current mainline before further work; this inventory reserves no
performance window and does not assert that a process is running.

| Scope | Remaining decision | Recorded checkpoint |
| --- | --- | --- |
| [B12/F4 ready-first](ROADMAP.md#b12-f4-in-progress) | Real-spawn/arithmetic, lifecycle/reuse and committed-only QA; matched startup costs and engagement recalibration before adoption. Barrier remains default. | `codex/ecm-ready-start` / `dd37423` |
| [Standalone A8/D1](ROADMAP.md#a8-d1-in-progress) | Current genuine matrices, full branch QA and matched preparation/solve/lift/extraction evidence. Native SIQS's delivered block Lanczos does not settle this separate branch contract. | `codex/a8-d1-lanczos` / `9dd1968` |

F2 curve sources and F3 polynomial continuation are integrated in the explicit
B4c backend. Their [older standalone records](ROADMAP.md#f3-in-progress)
remain historical checkpoints with separate acceptance limits. A7a, B4a and
B5a are delivered. New reference-ECM policy, handoff and optimization decisions
belong to [B4c-a](ROADMAP.md#b4c-a--policy-handoff-and-optimization).

B12/F4's earlier ECM core delivery remains complete. The tuple-decoding
microcheck is complete; direct runtime tuple storage is the open B3b scope.
C9a and C10a-01 remain delivered mainline scopes.

## Recent completed review

- **H3 — Done, 8 November:** locally integrated resource-limit simplification
  and 27 restored assertion-review cases. Saved-history option 2 and stage-share
  handoff are documented in the [resource API](docs/API.md). C3a, B12, A7a and
  B4a tables require revalidation on the combined committed source.
- **C9a — Done, 4 November:** delivered and integrated; policies remain opt-in.
  Complete60/70 evidence is exploratory; one exposed input per size and no
  disjoint fresh confirmation establish no population speedup.
  [Completion and evidence](ROADMAP.md#c9a-completion).
- **C10a-01 — Done, 3 November:** integrated coupled policies are adopted for
  fresh automatic SIQS before fresh confirmation. The failed 65 canary,
  censored 70 control and unmeasured all-size gains remain explicit.
  [Completion and evidence](ROADMAP.md#c10a-01-completion).
- **A1b — Done, 2 November integration:** retain defaults after the fixed/list
  screen lost at 50/55/60; no complete-factor claim.
  [Final decision](benchmarks/RESULTS.md#a1b-existing-fixed-score-review).

<a id="c10a-01-delivered-integration"></a>

## Next eligible items

Use the [roadmap ranked queue](ROADMAP.md#ranked-queue) for current ordering,
dependencies and model/effort guidance. Correctness/accounting repairs and
explicitly requested proof work take precedence. B4a, A7a, B5a and B4c are
delivered; their closure does not establish a universal performance optimum.

Reference-ECM policy/handoff work is [B4c-a](ROADMAP.md#b4c-a--policy-handoff-and-optimization).
B12/F4 ready-first and standalone A8/D1 retain the acceptance work listed above.
E6/B15/H2 and C3a/C11 remain screens or follow-ups under their stated triggers,
using current source and compatible CPU/heap evidence. Recalibrate affected
cost tables after numerical, backend, ownership or scheduling changes.

No old B5a measurement-window reservation carries forward. New heavy QA and
timing require the nonblocking shared lock. E1 and GNFS remain deferred under
their existing prerequisites; queue placement alone authorizes no campaign.

<a id="selected-ecm-regimes"></a>

## Historical process-ECM regimes

These are the selected B12/F4 process-worker recipes, retained for that
backend and its historical comparisons. The later whole-native B4a admission
supersedes eligible automatic calls within the [current default scope](README.md#automatic-ecm-execution-scope);
reference ECM remains explicit. These rows do not override native dispatch.
Explicit arithmetic/resource settings and checked resumes take precedence.
Worker counts are selected configurations, not a guarantee of optimality for
every input; the observable-cost guards and root resources still apply. Dependent C3a,
B12, A7a and B4a cost/dispatch tables require revalidation after H3.

| Total decimal digits | Numerical plan | Cold default | Retained warm preference |
| --- | --- | --- | --- |
| 20 | Existing serial plan | Serial; no selector | Serial; unmeasured worker scope |
| 30 | compact64 | Serial; no selector | Up to 12 workers, cost-gated |
| 40 | escalating140 | Up to 8 workers | Up to 14 workers |
| 50 | fixed32 | Serial; no selector | Up to 14 workers |
| 60 | escalating140 | Up to 10 workers | Up to 10 workers |
| 70 | fixed32 | Serial; no selector | Up to 10 workers |
| 80 | escalating140 | Up to 10 workers | Up to 10 workers |
| 100 | escalating140 | Up to 10 workers | Up to 10 workers |

compact64 is `(2000, 50000, 64)`; fixed32 is `(2000, 147396, 32)`.
escalating140 is `(200, 7700, 10)`, `(2000, 81000, 30)`,
`(10000, 554000, 100)`, as `(B1, B2, curves)`. Other sizes/cofactors use
the bounded existing cost model or serial fallback. Warm 30-digit easy calls
and some cold 40-digit calls regressed in the retained fixtures; hidden factor
sizes never select the runtime path. This table preserves QS numerical eligibility; H3 changes resource admission
and stage handoff independently.

## Known gaps and unresolved conflicts

- **Deferred:** E1 combined confirmation; GNFS until H1 and its coverage review.
- **Unmeasured/Inconclusive:** no general all-size speedup or broad crossover
  is established. Coupled SIQS policies apply at every size, while tuned
  Python presets retain their documented calibration limits. Checked native
  SIQS builds can engage automatically at 60/70/80/90 digits under the
  [admission contract](qs/native_siqs/README.md). This does not establish
  all-size population gains or validate Python-worker extrapolations.
- **Open:** C9b timing variability and fresh confirmation; C10a-06 runner work;
  general R3/provenance and B14 proof scopes; current-worker/SSS comparison and
  upstream-license clarification. B12/F4's delivered ECM component remains
  recorded separately from its unfinished ready-first startup follow-up;
  A7a and B4a retain their own scopes.
- **Resolved:** C9a's historical preparation/campaign instructions are superseded
  by scoped closure. Its uncalibrated 15% canary flags remain historical warnings;
  future judgments require measured variability and uncertainty.
- **Unresolved conflicts:** none found in the checked current behavior/closure
  records. No conflicting experimental verdict was upgraded.
- **Local references:** earlier C9a preparation files are preserved under
  `v2/audit/c9a/archive-20261104/base/c9a/`, with former worktree roots recorded
  in `v2/audit/c9a/archive-20261104/relocations.json`. Detailed chronology and prior
  quantitative records remain in [pinned history](ROADMAP.md#documentation-history-and-local-evidence).
  No missing audit reference was discarded.

## Policy history and recorded decisions

Current operating rules are in [POLICY.md](POLICY.md#operating-rules).
The [earlier policy](https://github.com/nishanth17/factor/blob/9e5d134a330e7729a97cbb6575477ffc3e84978f/v2/POLICY.md)
preserves the 9 October promotion revision, 2 November objective/guardrail
clarification and 4 November timing correction. C9a's historical 15% canary
was an engineering heuristic; retain the original observations and flags for
replay. Current decisions use measured A/A variability and uncertainty.

The completed R2 tranche retains its historical model configuration. C10a-01
used Astra / xhigh throughout, including execution. Delivered C9a admission,
graph/storage research, implementation and correctness used Astra / xhigh;
a separately scoped existing-policy cadence task can use Sol / xhigh.
The earlier policy also retains the former OpenAI reference links and
[original phase-exit source](https://github.com/nishanth17/factor/blob/4a946b8d6294d51ac5d9c36f61880cc63d5b59fd/v2/ROADMAP.md#phase-checkpoints).

The [documentation history index](https://github.com/nishanth17/factor/blob/23458a52e409add326c9fd63cf1f322c6e605569/v2/history/README.md)
and [cleanup record](https://github.com/nishanth17/factor/blob/23458a52e409add326c9fd63cf1f322c6e605569/v2/history/ROADMAP_CLEANUP.md)
retain removed-link labels, revisions, hashes and original contexts. Source
audit `1272e033f889a105792cbb924bf8a12a46ac88ae` and C-sieve review
`5b4afb8f344ad5f6fbd20a186cd57b36182ea710` remain historical references.
Their Python 2/`lib2to3` diagnostic scripts may require original absolute paths;
use independent current checks for native acceptance. Detailed inventories and
evidence remain local.

### Recorded automatic ECM adoption exception — 5 November 2026

Automatic cost-gated B12/F4 selection is explicitly authorized on the isolated
worker branch after the fresh bounded comparison, with an explicit serial
fallback/override and finite owned resources. Balanced 60/70 completion remains
pending, primary p90 is censored, some cold medians regress and CPU increases.
This is a recorded adoption exception, not a passed guardrail, task closure or
claim about every input/grant/hardware regime. Earlier sources/controls and
receipts remain immutable. The standing balanced constraint and confirmation
rules continue to govern other changes. No E1, merge or push is implied.

Subsequent explicit direction on 5 November authorizes the cheap cold serial
admission repair, mainline integration of the selected normal portfolio
implementation, and closure of the delivered B12/F4 component. QS fallback
remains available; the ECM-only benchmark configuration is not the production
configuration. Closure retains the unmet broad portfolio/balanced/p90 gates
as limitations, rather than recording them as passed. No new balanced/QS
performance campaign, E1 execution or remote push is authorized by this closure.
