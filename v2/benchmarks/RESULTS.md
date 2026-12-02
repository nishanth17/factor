# Benchmark results and decisions

## B4c scoped pretest and final ladder bit

On the existing 60-digit balanced native-SIQS fixture, whole-call wall
times for full B4a and B4c were 2.613 s and 1.222 s. The zero ECM ceilings
took 0.294 s and 0.276 s, and the 100 ms ceilings took 0.393 s and 0.369 s.
The corresponding 80-digit full calls took 10.173 s and 9.279 s. Zero
ceilings took 8.051 s and 7.801 s, and 450 ms ceilings took 8.376 s and
7.742 s. Each balanced arm completed through the actual native NEON SIQS
recipe. The previously affected 60-digit uniform survivor kept full ECM
under the new scope and completed on both backends in 0.174–0.187 s.
Preflight plus zero-ceiling ECM-stage overhead was roughly 8–9 ms.
These exposed fixtures establish feasibility. Variability in the 80-digit
SIQS calls and the small panel leave ceiling selection open.

A matched batch comparison at B1=10000 removes the unused final ladder
operation. Retained stage-one-only wall times at 60/80/100 digits change
from 4.58/5.73/6.86 ms to 4.39/5.57/6.46 ms. Complete scalar wall times at
B2=554000 are 10.09/11.50/12.97 ms, within 0.5% of the previous build.
The action counts match across builds and the native test verifies exact
projective residues over a composite with nonunit coordinates.

The direct C F3 bridge prices both legs, including point conversion.
At 80 digits and B1=50000/B2=5000000, retained complete calls took
roughly 50 ms for the paired plan and 61 ms for the polynomial bridge.
The geometry and continuation coverage differ. Keep the paired plan at
this depth. Polynomial continuation beyond the paired plan's capacity
remains a separate experiment.

## B4c shared ladder coordinates and wider continuation

Sharing the sum and difference of the doubled point within each ladder
step reduced B1=10000 stage-one time by 3.8–5.4% on the original cases
and three fresh 60/80/100-digit moduli. Retained full curves at B2=554000
took 9.46/11.17/12.51 ms on the original cases and 9.74/11.09/12.68 ms
on the fresh cases. Fresh full-curve differences range from 0.2% to 3.4%.
All issued curves completed with identical outcomes and action counts.
The separate fixed-width interleaved Montgomery multiplication candidate
was slower at all three widths and was removed.

At B1=250000/B2=130000000, outside the paired plan's range, the direct
F3 bridge completed degree-one curves at roughly 0.34/0.41 s on the
80/100-digit fixtures. The pinned GMP-ECM reference took 0.18/0.22 s on
the same requested bounds. Paired and polynomial geometry have different
coverage. The owned scalar polynomial image subsequently ran the same
wide curves in roughly 0.31/0.39 s in its retained call. Tests verify
stage-two factor validation, in-continuation cancellation and rebinding
to a new modulus. The simultaneous paired-image comparison showed no
increase in retained median at any of the three exposed widths.

The six-arm 80-digit uniform survivor screen retained each cofactor's
SIQS events. Full B4a/B4c completed in 1.74/0.88 s. Zero ceilings sent
that cofactor to native SIQS and completed in 10.70/9.99 s. The 450 ms
B4c cap preserved the ECM result in this call, while B4a performed a
native SIQS split and completed in 12.23 s. All seven 60-digit survivor
arms censored at 12 seconds after different splits or fallback routes.
The 100-digit control retained a 90-digit cofactor under its original
configuration without SIQS. These are single-input screens. Retain
explicit ceilings while measuring broader survivor and factor-size strata.

## B4c fresh first-factor and polynomial codec screens

On six fresh moduli per smaller-factor band, the 24-curve searches find
four 20-digit factors at B1=25000/B2=5000000 and one 25-digit factor at
B1=250000/B2=130000000. Both the B4c and pinned GMP-ECM arms find the same
proper divisors at the same assigned curves. They complete 108 and 134
curves per arm across those panels. The reference commands ran separately
after a probe option mismatch, so timing is a separate-session observation.
The screened hits price two specific recipes and give limited evidence
about yield across the full factor-size distribution.

At the wide bound, exact complete four-curve batches from the native
owner with fresh 80/100-digit moduli have retained median wall times
of 320/388 ms per curve with GMP packing, 289/352 ms with the C limb
codec and 286/355 ms with the NEON limb codec. The codecs preserve
outcomes and incurred work. Both remain explicit selections.

One-curve pthread lane backing lowers each M4 allocation class from
98,304 to 65,536 bytes. Eight lanes require 256 KiB less backing, with
unchanged issued and completed actions. The short wall measurements leave
thread timing effects unresolved.

## B4c sampling at curve publication

Routine resource checks still run between native slices. Forced process-tree
sampling now occurs when publishing a completed prefix or terminal outcome.
On fresh 60/80/100-digit moduli at B1=10000/B2=554000, retained wall time
changes from 9.52/11.58/12.92 ms to 6.86/8.45/9.83 ms per curve. All work
and outcomes match. Stage-one-only controls are within 1.2%, and the first
deep polynomial panel is within 2%. An injected publication refusal keeps
the proper divisor private and retains the incurred work.

## B4c repeated tier setup and fresh eligibility

Reusing parsed CFFI declarations across three newly constructed tier owners
reduces cold complete time from about 70–72 ms to 46–51 ms on the exposed
three-width controls, including one exact curve per tier. Each owner checks
and opens its native image independently. Tests verify that closing one
of two simultaneously live handles leaves the other owner usable.

On 72 fresh uniform inputs per width, preprocessing completes 21/16/8 at
60/80/100 digits. Three 60-digit and two 80-digit inputs leave a cofactor
whose native SIQS configuration matches. Three 100-digit originals leave
a cofactor at a supported native size, with zero configured native SIQS
routes under the original 100-digit plans. These counts describe the
observed prefix and configuration. Native admission and complete cost
are separate checks.

## B4c fresh allocation and batch-square admission

The four fresh configured-native uniform survivors complete in 22 of 24
whole calls. Both numerical-short arms on one 80-digit input censor at
18 seconds. Full B4a/B4c complete that input in 0.62/0.43 s. The scoped
450 ms B4a arm takes 8.74 s through native SIQS, and the B4c arm completes
in 0.38 s. All other arms complete. The shorter numerical plan binds a
different curve stream. These cases give mixed allocation outcomes and
retain the existing automatic policy.

The explicit batch-square family uses a single-limb Montgomery correction
in doubling. Its stage-one affine point equals GMP-ECM param 1 on 18
matched assignments at B1=10000. Retained stage-one-only costs are
3.95/4.87/5.73 ms at 60/80/100 digits, compared with 4.17/5.18/6.13 ms
for the current Suyama control. Complete paired reductions are smaller,
and the different family requires separate evidence about first factors.

The fixed-base batch ladder computes the same stage-one exponent as the
prime-power loop for the batch-square family. All 18 checked affine
points agree with GMP-ECM param 1. It reduces retained stage-one cost
from 3.97/4.88/5.74 ms to 3.60/4.37/5.06 ms, and complete 554K paired
curves from 6.59/8.05/9.44 to 6.25/7.51/8.79 ms. At B2=130 million,
the 80/100-digit C-codec calls take 266/323 ms, down from 277/337 ms
with the same batch-square parameters and prime-power loop. An
independent saturated-exponent test verifies exact replay and a proper
split. The new program is explicit.

## B4c current scalar, worker and paired geometry costs

On fixed failed Suyama curves at B1=10000 and B2=554000, complete
median wall per curve at 60/80/100 digits is 6.79/8.39/9.87 ms for
B4c, 20.30/24.59/28.45 ms for B4a, and 5.99/7.28/8.43 ms for
pinned GMP-ECM. The measured stage-one-only B4c/reference gap is
5–9%. Continuation work differs across implementations.

At the same bounds, B4c settles identical 37-curve batches in
234/293/361 ms at one worker, 78/94/113 ms at four and 57/71/87 ms at
eight. Four workers add 3–7% aggregate CPU. Eight add about 30%.
The comparison measures complete failed batches and does not select
a worker count for short, successful searches.

On fresh exact misses, explicitly selecting wheel 630 instead of 210
takes median 6.38/7.78/9.21 ms at B2=554000 versus 6.80/8.37/9.84 ms.
Wheel 2310 takes 35.57/43.51/51.52 ms at B2=5000000 versus
42.09/52.02/61.43 ms. The 81000 results offer little separation.
Prime-interval coverage, independent recovery and serial/threaded
accounting pass targeted checks.

An explicit additional 250000/130000000 tier on three 100-digit
semiprimes yields two exact completions under 12 seconds without a
configured SIQS stage. The 25-digit factor arrives on the sixth wide
curve (3.20 s total). The 20-digit factor arrives in the unchanged
earlier numerical tier (0.50 s total) on a changed manifest stream.
The 30-digit input remains unresolved after 20 wide curves (8.10 s).
Both standard portfolios exhaust all three cases.

## B4c direct polynomial coefficient transport

On fresh 80/100-digit fixed misses, the explicit direct-limb codec
preserves outcomes and exact continuation work. Against the C byte
codec, median wall per curve is 39.94/48.55 ms versus 45.00/54.30 at
B2=5 million, 246/304 ms versus 288/350 at 130 million, and
826/994 ms versus 928/1120 at 800 million. The panel uses three
parameters per modulus and two launches per cell. The new codec
changes representation transport only and leaves numerical defaults
unchanged.

Reducing ordinary packed slots through one reusable integer lowers
native live allocations attributed to the polynomial image from
29.13 MB to 25.97 MB after two 80-digit misses at B2=800 million.
The capture includes product trees and arithmetic scratch. Both
owners release the native allocations on close. Fixed-work timings
are within 1% across the three measured widths at 130 and 800 million.

## B4c deep 30-digit factors and fixed-point parameter 2

At B1=1 million and B2=800 million, the direct polynomial codec and
pinned degree-one GMP-ECM find the same two factors on curves 14 and 4
of the same fresh 60- and 80-digit inputs. The other four inputs,
including both 100-digit inputs, exhaust the 40-curve quota in each
arm. Both arms issue 178 curves. B4c needs 21–30% longer on the four
complete misses. The B4c successes occur in stages two and one.
Degree-one polynomial coverage and stage-two geometry can differ.

The explicit parameter-2 family matches GMP-ECM's stage-one affine
points on 18 assignments and an independent affine coefficient
calculation. At B1=250000 its fixed-point ladder takes 92/116/135 ms
at 60/80/100 digits versus 102/129/152 ms for the Suyama control.
The distinct families require a separate first-factor comparison.

## B4c retained PRAC and uniform portfolio retuning

The explicit PRAC program preserves Suyama's coefficient and stage-one
affine coordinate on 36 assignments across the admission and held-out
panels. On the held-out misses at B2=554000, complete wall per curve is
6.37/7.84/9.21 ms at 60/80/100 digits versus 6.77/8.37/9.83 ms for
the same image's binary ladder. At B2=130 million with direct
continuation, it takes 184/238/284 ms versus 193/249/299 ms.
Cold plan construction adds about 6–7 ms at B1=250000.

An expanded random screen starts with 160 raw exact-digit inputs per
width, including primes and cheap exits. Preprocessing completes
42/44/25 and leaves 2/5/0 configuration-compatible native SIQS
survivors at 60/80/100 digits. The two 60-digit cases both complete
through native SIQS in 0.42–0.44 s with a 120 ms ECM ceiling across
the two ECM backends. The uncapped costs range from 0.99 to 2.80 s.
At 80 digits, the 450 ms ceiling can skip a useful ECM split before
native SIQS. All five arms censor on the same off-size descendant.
Overall, 30 of 35 complete, with exact reconstruction in every call.

A separate original 100-digit input leaves a supported 80-digit
cofactor after the standard prefix. An explicit two-call policy
with native SIQS selected for that cofactor completes in
6.56/6.97 s at zero ECM ceiling with B4c/B4a, or 7.98/9.80 s with
full child ECM. Both original configurations exhaust without
a configured SIQS route. This result concerns one observable child.

## B4c polynomial pthread continuation

On identical eight-curve misses at B2=800 million, four polynomial
workers reduce 80/100-digit batch wall from 6.65/7.93 s to
2.11/3.14 s, using 7.89/9.75 s aggregate CPU instead of 6.65/7.92.
At B2=130 million, wall goes from 1.99/2.40 s to 0.54/0.75 s.
Exact completion, outer actions and polynomial work agree.

On the existing 100-digit portfolio input that finds a 25-digit
factor on wide curve six, four workers reduce complete wall from
2.92 to 1.77 s and raise CPU from 2.92 to 3.64 s. Two later curves
consume 44,100 outer actions and 15,045,528,156 polynomial units.
A 100-digit miss exhausts identical work in 2.98 s with four
workers versus 7.10 s with one. An earlier-tier factor case never
starts the polynomial team and finishes in about 0.49 s in both arms.

## B4c threaded reference and fresh deep portfolios

Eight identical seeded Suyama assignments at B1=1 million and
B2=800 million exhaust in 2.32/2.65 s on four B4c PRAC/direct
workers at 80/100 digits. Four independent pinned GMP-ECM 7.0.7
processes take 1.50/1.94 s, using 5.97/7.71 aggregate CPU seconds
versus 7.33/9.30 s in B4c. The single-worker B4c/reference walls
are 6.28/5.26 s at 80 digits and 7.49/6.14 s at 100. Both
continuations are degree one at the requested bounds, with
different polynomial geometry. A single reference process
configured for OpenMP four uses about one core at these sizes.
The thermal query returns an environment error.

On three fresh 100-digit inputs with 30-digit smallest factors,
the explicit PRAC portfolio follows its 140 paired assignments
with up to 64 wide curves at the deep bounds above. The second
input completes on wide curve 36 in 13.86 s wall and 43.28 s
CPU, with zero work on discarded curves. The others exhaust
in 21.88/23.80 s wall and 73.27/78.26 s CPU. All results
reconstruct and no SIQS route engages.

## B4c partial reciprocal lifts through direct slots

On independent 60/80/100-digit misses, direct packed windows and
high-half reciprocal lifts reduce complete retained CPU per curve
from 185/236/286 ms to 174/220/267 ms at B2=130 million, and
from 615/778/933 ms to 588/742/892 ms at B2=800 million. Each
cell repeats four fixed assignments across two launches. All
144 measured curves reconstruct and match on outer actions
and outcomes. Polynomial operation counts change. The 5-million
cells improve by 1–2%. Window-only comparisons at both deeper
bounds account for part of the gain. An independent product
check verifies the reciprocal over composite moduli, including
non-power-of-two target precisions.

## B4c transposed final polynomial evaluation

After partial reciprocal lifts, the transposed evaluator reduces
complete retained CPU per curve at 60/80/100 digits from
174/218/266 ms to 154/192/232 ms at B2=130 million, and from
588/740/888 ms to 533/673/802 ms at B2=800 million. The held-out
panel repeats four assignments in two launches per arm and cell.
All outcomes, reconstruction and outer actions agree. The
polynomial operation counter changes with the evaluator. The
independent Horner check covers repeated and nonunit roots of a
composite modulus and unequal sibling degrees.

On the same eight-curve controls as the earlier threaded reference
comparison, the updated backend takes 1.56/1.86 s at B2=130 million
and 5.44/6.46 s at B2=800 million with one worker at 80/100 digits.
The pinned reference takes 1.48/1.75 s and 5.23/6.20 s. Four B4c
workers take 0.47/0.61 s and 1.79/2.10 s. Four independent reference
processes take 0.43/0.53 s and 1.54/1.94 s. All runs exhaust the same
curve assignments. Continuation geometry differs between engines.
The deep four-worker B4c calls use 6.54/8.26 aggregate CPU seconds
and the reference uses 6.14/7.70.

## Fresh native SIQS child routing

A fresh preprocessing screen of 360 raw inputs per size reveals
one 70-digit, four 80-digit and fifteen 90-digit children from
100-digit originals with no root SIQS recipe. On the first 70-digit
child, the two original portfolios exhaust. The explicit child
recipe completes in about 1.0 s with ECM capped at zero and
1.06–1.15 s with the full ECM schedule. A fresh 80-digit child from
another 100-digit original completes in 0.76/1.88 s with full child
ECM on B4c/B4a, and in 8.78/9.12 s through native SIQS at zero ECM.
The composed calls use a fresh child recipe and curve stream. On
two 80-digit originals with 60- and 70-digit children, the fastest
route differs by case. All 24 runs reconstruct and 20 complete.

On two fresh configured 60-digit inputs, full ECM completes
in 0.19–0.26 s versus 0.28–0.38 s with zero ECM through native SIQS.
A 200 ms ceiling sends two 80-digit B4a calls to native SIQS,
taking 6.92 and 7.92 s. The uncapped B4a calls complete in
1.17 and 0.30 s. B4c completes both through ECM within the
ceiling. No common ceiling is selected from these samples.

A fresh original 100-digit input exposes a 90-digit child. Both
explicit child arms enter native SIQS and censor in collection in
about 75 wall seconds. The zero ECM arm reaches its 700 CPU-second
limit. The full ECM arm reaches its wall limit. Each retains the
unresolved child and reconstructs the original input.

## B4c exact cyclic middle products

On the held-out direct versus RNS panel at 60/80/100 digits,
median retained CPU per curve moves 157/196/233 ms to 152/190/225 ms
at B2=130 million, and 537/679/803 ms to 524/664/779 ms at B2=800
million. The three-arm panel repeats three sigma assignments in
two launches per cell and includes the previous direct build.
All 108 curves agree on outer actions, outcomes and reconstruction.
An independent window check agrees coefficient by coefficient.
A known 30-digit stage-two factor is recovered, and cancellation
between transform primes leaves the coefficient output unpublished.

Deriving inverse twiddles from the forward table removes 2.95 MB
of live native capacity in the four-lane deep profile. Complete
curve costs stay within 0.5% in five fixed-work cells and drop
1.6% in the sixth. No native allocations survive close.

## B4c current reference, whole portfolios and deep bounds

Eight fixed curve misses at each of 80 and 100 digits and two bound
pairs compare the current PRAC/RNS engine with pinned GMP-ECM 7.0.7.
Single-worker B4c wall times at B2=130 million are 1.510/1.794 s
versus 1.473/1.748 s for the reference. At B2=800 million the
corresponding times are 5.296/6.284 s versus 5.244/6.153 s.
Four B4c lanes take 0.449/0.588 s and 1.759/2.042 s, respectively.
Four independent reference processes take 0.437/0.532 s and
1.599/1.971 s. The two degree-one continuations cover different
rectangles at the same nominal bounds.

In three matched 100-digit portfolios with 30-digit factors, the
GMP-direct and RNS codecs agree on all settled curve prefixes and
factorization outcomes. The complete split occurs on wide curve 36
in 11.57 s with direct and 11.07 s with RNS. The two 64-curve
misses show opposite timing differences. No native SIQS or
discarded curves occur in this panel.

An independent exploratory panel compares 500,000/400 million and
1 million/800 million on four fresh 80- and 100-digit composites
with 30-digit factors. Common curve prefixes and equal per-call
resource ceilings are used. The same 100-digit input splits on
curve 27 in both arms. The smaller bounds take 4.33 wall and
16.52 CPU seconds versus 8.29 and 28.49 seconds. Both arms reach
their CPU ceiling on the other three inputs, so this panel leaves
the broader yield ordering unresolved.

## B4c explicit cubic Dickson continuation

The cubic roots preserve the degree-one collisions for finite points and
also admit extra ones. An independent small fixture recovers a cubic-only
factor through the final resultant. The native implementation agrees with
62,954 independently generated coefficients in root order, recovers a
known 30-digit stage-two factor and passes cancellation and denominator
recovery checks. Generating lane seeds by finite differences of the lane
parameter reduces 192 independent scalar products per full giant block
to ten and a short batched walk.

At B1=1 million and B2=800 million, median CPU on five fresh paired
full-miss groups across 60, 80 and 100 digits is 0.6–1.4% lower for cubic.
Each group uses three curves after validated warmup. Both paths also
recover the same 30-digit factor during warmup on a sixth input. In an
independent four-lane screen at smaller bounds, both paths find the same
four 25-digit factors on the same curves and exhaust both 30-digit
inputs after 64 curves. The yield advantage remains unresolved.

### Isolated Dickson degree-five continuation

The degree-five candidate uses the same native affine point engine and
ordered baby/giant lattice. It seeds a finite-difference progression for
`D5(x,1) = x^5 - 5x^3 + 5x`, with exact GMP integers for the seeds
that exceed 128 bits. The degree-three arm retains its ordinary seeds
in the same image. The reference-native C arithmetic suite passes
under UBSan. Independent affine multiplication agrees on 984 ordered
roots at 60, 80 and 100 digits, including giant indices near the upper
bound. Both degrees agree with their independently computed polynomial
remainders on all three shallow continuations.

At 80K/13M, degree five uses 20–23%, 21–24% and 25% more
stage-two CPU in two interleaved scalar pairs per width. The 12
timed continuations use fixed balanced inputs and settle as misses.
On two constructed 60-digit moduli with small factors, a separate
affine oracle identifies collisions unique to each extension. The
native resultant recovers 40,177 with degree five and 40,283 with
degree three. The alternate degree misses each of those cases. These
fixtures demonstrate different coverage.

A fresh complete ECM screen replays the same Suyama and author
Hessian starts with four native lanes per arm. Each stratum uses
four independent moduli with both nonzero smaller-factor residues
modulo three. The 80-digit p20 and p25 panels allow 20 curves at
80K/13M and 250K/130M respectively. The 100-digit p30 panel allows
12 at 1M/800M. Both degrees find the same seven splits at the same
ranks and stages. The table sums elapsed and process CPU within
the ECM call across both families.

| Stratum | Splits per degree | D3 / D5 wall, s | D3 / D5 CPU, s |
| --- | ---: | ---: | ---: |
| 80-digit p20 | 5/8 | 1.485 / 1.841 | 4.619 / 5.076 |
| 80-digit p25 | 1/8 | 5.400 / 5.596 | 19.585 / 20.054 |
| 100-digit p30 | 1/8 | 15.022 / 15.263 | 57.242 / 58.401 |
| Total | 7/24 | 21.907 / 22.700 | 81.446 / 83.531 |

The isolated image passes UBSan and extension-bound cancellation
and resume. The 48 settled calls give no yield reason to promote
degree five at these allowances. All 96 thermal queries report no
warning. Controller cost is 55.906 wall and 174.731 child CPU
seconds, with peak child RSS 153,747,456 B. See
`f3-dickson-fifth-curves-r1`.

The first two oracle attempts stop on the shallow block exceeding the
baby-tree degree and on a missing state export before reading the
remainder. The final attempt uses the same binary and corrects both
fixture boundaries. Combined controller cost is 11.065 wall and
9.675 child CPU seconds, peak RSS 152,551,424 B. See
`f3-dickson-fifth-r1` through `-r3` and `f3-dickson-fifth-distinct-r2`.

## B4c redundant Montgomery residues in PRAC

At B1=250,000 and 1 million, the isolated redundant-range PRAC
variant reduces stage-one CPU by 3.5–10.0% across 60, 80 and 100
digits. An inlined canonical control saves up to 2.2%. Both
variants agree with the fixed-work control and 5,202 independent
native program comparisons. The integrated version restores
canonical coordinates at the chain boundary and retains the
canonical PRAC arithmetic for moduli with fewer than four spare radix bits.

On the independent deep RNS and Dickson-3 panel, integrated
per-curve CPU drops from 513 to 476 ms at 60 digits, from 652 to
634 ms at 80, and from 768 to 743 ms at 100. Each group uses
seven warmup curves and three measured curves. All 60 outcomes
and outer and polynomial work counts agree. Four fixed-work
canonical controls are within 1.3% of their prior medians.

In eight whole portfolio calls using the isolated variant,
ordered curve prefixes and outcomes agree. The 80-digit split
takes 1.23/1.13 s in current/redundant order. One completed
100-digit case uses 9.54/9.47 wall seconds and 32.16/33.48 CPU
seconds. The 64-curve miss takes 18.04/17.18 wall and
64.36/60.10 CPU seconds. The 60-digit split takes 0.37 s in both.

## B4c short native SIQS for smaller children

In two 60-digit portfolios, the current configuration reaches its
10-second wall ceiling after exposing a 47- or 48-digit child.
Using the short native SIQS image for the same children completes
the root in 0.76 and 0.71 seconds. The image uses its public
bit-length interpolation with four workers. The measured B4c
path closes ECM before native SIQS admission.

In the seven-root short-image comparison, all calls complete.
A zero relative child ECM ceiling saves 0.48 and 0.53 wall seconds
on two 60-digit roots and 0.20 seconds on a third. Retaining
ECM saves about 0.05 seconds on one 60- and one 80-digit root.
The held-out six-root check through the explicit allocation
finishes all 18 calls at the current, zero and 80 ms settings.
For the new 48-digit child, times are 0.36, 0.18 and 0.25 s,
respectively. Other inputs show mixed effects and a single
ceiling does not follow from these samples.

An observed 61-digit child factors in 0.22 seconds on four threads
through the checked short native image. With that route, the
80-digit parent completes in 1.17 seconds with B4c and 3.13 with
B4a. Both uncapped current portfolios reach the 18-second limit.
Two independent constructed inputs that reach the same stage
complete in 1.02 and 0.99 seconds with the explicit option.
Their current portfolios reach the same 18-second limit. The
seven independent natural 80-digit inputs in the follow-up reach
completion during ECM, before any native SIQS admission.

All 30 calls in a five-parent 61-digit allocation comparison
complete. The zero ceiling shortens the three expensive B4c
calls from 1.02–1.21 s to 0.40–0.62 s. On one natural input,
full B4c ECM takes 0.69 s versus 0.49 for zero. On another,
full ECM takes 0.21 s versus 0.41 for zero. A 100 ms ceiling
preserves the fast ECM split on the latter.

## B4c current complete calls against pinned GMP-ECM

The integrated PRAC/RNS engine on 1054d9ea and pinned GMP-ECM 7.0.7
exhaust eight shared Suyama curve assignments at each width. At B1=1
million and B2=800 million, single-worker wall times in 60/80/100-digit
order are 3.91/5.64/6.13 s for B4c and 4.58/5.34/6.22 s for GMP-ECM.
Four B4c lanes take 1.26/2.07/2.05 s using 4.38/6.38/7.48 CPU s.
Four independent GMP-ECM processes take 1.20/1.66/1.97 s using
4.76/6.55/7.81 CPU s. The degree-one stage-two rectangles differ.
These single matched launches do not isolate the source of the
elapsed-time spread.

The reference-only whole-portfolio comparison uses 1fd66f1b for both
arms, with common preprocessing, Suyama sigma streams, nominal ECM
bounds, and native SIQS fallback. Both finish the 60- and 80-digit
roots through native SIQS after 140 ECM misses. Both find the same
30-digit factor of one 100-digit input on wide curve 36. The other
100-digit input retains its unresolved cofactor after the full
64-curve wide quota. Four ECM workers are used only in the wide tier.
Every input reconstructs.

| Root | Outcome | B4c wall / CPU s | GMP-ECM wall / CPU s |
| --- | --- | ---: | ---: |
| 60 digits | Complete through native SIQS | 1.09 / 1.72 | 1.22 / 1.61 |
| 80 digits | Complete through native SIQS | 8.40 / 67.56 | 8.15 / 64.86 |
| 100 digits | Complete on wide curve 36 | 10.12 / 35.28 | 9.95 / 36.91 |
| 100 digits | Exhausted at 64 wide curves | 17.89 / 62.77 | 17.20 / 65.71 |

The reference-only adapter drains its processes before SIQS and
bills final child CPU. These four pairs give scoped costs and
outcomes. The 60-digit Factor control was carried forward when the
first reference adapter failed before entering ECM.

A fresh eight-curve panel lets the reference choose its continuation
degree, with Suyama inputs and nominal bounds held fixed. With the
cubic continuation at 1M/800M, one-worker B4c and reference walls
are 5.76/5.42 s at 80 digits and 6.01/6.36 s at 100. Four-worker
wall/CPU pairs are 1.72/5.67 versus 1.55/6.03 s at 80 digits and
1.84/6.79 versus 1.85/7.34 s at 100. All curves exhaust.

The whole-call follow-up on 42f9d406 uses the reference's automatic
degree and B4c's cubic deep tier. An 80-digit parent completes
in 1.15 s with B4c and 1.50 with GMP-ECM. Both find the parent split
on the same curve, exhaust the same 140 child curves, and complete
through the explicit 61-digit native SIQS route. At 100 digits
both find the same factor on wide curve 36 and finish in 9.42 and
8.94 wall seconds, using 32.49 and 32.89 CPU seconds, respectively.
The reference processes drain before native SIQS admission.

A separate 80-digit B4c trace attributes about 10% of four-lane
capacity to dispatch startup and idle lanes around slice barriers.
Letting polled lanes spend their full action quantum lowers the
fixed deep 80-digit batch from 1.61–1.86 to 1.36–1.42 s across
two pairs. In paired full calls, the 100-digit success moves
9.85 to 9.12 wall s with more CPU, while the 64-curve miss takes
16.02 s in both arms with more CPU in the candidate. The current
scheduler is retained.

## B4c compact retained RNS tree

In a separate four-lane capture at 80 digits and 1M/800M, compact
retained storage reduces attributed native live bytes from 90.77
to 86.30 MB. The reduction is in the baby-tree owner. Native
allocations are released on close in both arms.

The integrated implementation counts the same polynomial stores.
Matched tests cover allocation failure, uneven tree sizes and exact
evaluation. Four-worker fixed batches preserve search outcomes and
paid work. Complete elapsed results vary. A fresh 100-digit shallow
panel shows serial wall times within 0.7% and three of four
four-worker pairs within 1%, with one slower compact launch. This
change targets retained memory in the explicit RNS codec.

### Building and evaluating the baby leaves from the original roots

An isolated compact-tree variant builds degree-two nodes directly
from adjacent baby roots and uses those roots again in the final
scaled evaluation. It omits the level of stored linear polynomials.
Both images pass UBSan checks against direct multiplication and
Horner evaluation. Standalone trees still own their leaf data.

The 2,160-root probes retain 13.3%, 10.3% and 10.0% less
owned tree capacity at 14, 264 and 331 bits. The sixteen
four-lane Hessian batches at 80-digit p25 and 100-digit p30
preserve both settled stage-two hits, both misses and accepted
outer actions. CPU pair ratios range 0.982–1.026 and peak RSS
rises on seven of eight pairs. The variant remains experimental.
The timed controller uses 22.105 wall and 60.275 child CPU s,
with no censoring and 32 clear thermal readings. See
`f3-baby-leaf-pilot-r3`.

### Compact coefficient views reconstructed at use

Compact lower levels retain one limb-count byte per coefficient.
Multiplication and evaluation reconstruct read-only GMP descriptors
in two reusable buffers, while the root keeps a persistent view.
Independent product and Horner checks cover cancellation, both
remainder descents, changing tree sizes and standalone ownership.
On four chart cases all eight measured pairs retain their exact
settled work and outcomes. Peak process RSS falls 1.9–6.6 MB per
pair. Median CPU ratios range from 0.998 to 1.012 by case.

Five disjoint whole Factor calls use the same ECM starts, bounds
and SIQS image, recipe and seed where reached. All four complete
calls and the one bounded unresolved 100-digit call reproduce the
same outcomes. Peak RSS falls by 0.85–5.34 MB across the five pairs.
Total wall is 18.02/18.05 s and CPU 136.30/137.25 s for the
ordinary and compact-descriptor builds. This panel prices memory
at effectively tied whole-call time.

An exact 16-curve deep miss reaches all four lanes. Allocation
snapshots attribute 4.93 MB less native retention to the lane
continuations, with stable GMP and transform bytes and full native
release at owner close. Sampled CPU adds 1.7–3.7%, heap observation
adds 19–20%, and unobserved CPU is 5.280/5.273 s. See
`f3-compact-descriptor-pilot-r1/r2`, `f3-compact-descriptor-parent-r1`
and `f3-compact-descriptor-profile-r1`.

Committed `ae3c901c` passes the packaged lifetime oracle, native
UBSan arithmetic, prepared binding and CRT cancellation/resume,
lint, 328 benchmark imports and the full 2,176-test suite with
41 optional skips. See `qa-compact-f3-descriptors-ae3c901c-full-r1/r2`.

## B4c smaller transforms for monic products

The explicit RNS codec uses a shorter transform when the lower parts of
two monic operands fit below a power-of-two boundary. Full coefficients
match direct GMP multiplication, including after cancellation and replay.

On the independent retained panel, the 60- and 80-digit curve cells
use about 1.0–1.6% less median CPU. The deep 100-digit cell moves
from 739 to 736 ms. The 64-curve full miss takes 17.23 versus
16.92 wall seconds. The 100-digit success takes 9.80 versus 9.94.
An early 80-digit split initially takes 1.11 versus 1.45 s.
Two matched follow-ups put both arms between 1.11 and 1.12 s,
with similar setup, active tier and cleanup costs. The elapsed
effect across the complete calls is mixed.

## B4c polled PRAC team scheduling

On `b87dda51`, a finite PRAC action grant reduces the two deep 80-digit
fixed batches from 1.50/1.70 to 1.41/1.47 wall seconds, with similar
CPU and identical paid actions and polynomial work. An instrumented
pair shows 238 versus 160 dispatches and 428 versus 19 ms spent
parked after returning, summed over four lanes. The uninstrumented
pair on that same case is effectively tied.

The independently matched complete portfolios settle identical
prefixes. The balanced 80-digit case spends 2.22 versus 2.11 s in
ECM before native SIQS. The 100-digit factor and the 64-curve miss
spend 9.66 versus 9.28 and 16.37 versus 15.84 s in ECM. An early
80-digit elapsed spread of 1.12 versus 1.44 s does not recur in
two follow-up pairs, which all finish within 1.11–1.14 s. The adopted
scope is the explicitly polled PRAC polynomial team, with timed
admission of continuation and coordinator cancellation throughout.

## B4c prime-aware PRAC plan construction

Each stage-one entry stores a prime and its maximal power. The plan uses
that prime to test candidate split coprimality. The retained three split
choices yield identical program fingerprints, offsets and byte counts.
Across 24 actual owner constructions per cell, median plan CPU falls
from 6.680 to 3.966 ms at B1=250,000 and from 26.637 to 15.667 ms at
B1=1 million. This measures plan creation. Broader split searches
reduce the modeled point counts, with complete-call evidence still open.

## B4c packed PRAC program storage

Every immutable program decodes to the same instructions and offsets.
Allocated instruction bytes fall from 540,672 to 278,528 at B1=250,000
and from 1,884,160 to 950,272 at B1=1 million. Median complete plan
creation CPU rises from 4.80 to 5.13 ms and from 16.91 to 17.78 ms.

Fresh retained 60/80/100-digit comparisons preserve every settled
outcome, action and polynomial work count. Median runtime differences
are under 1% in this panel. The retained 60-digit ordinary 100-curve
batches take 503.88 versus 504.72 CPU ms. The memory change concerns
one shared plan per native owner. The benchmark polynomial image grows
from 122,216 to 163,276 bytes of executable code.

## B4c exact mixed-radix polynomial transforms

The RNS codec admits exact transforms of length three times a power of
two. It retains the shorter binary transform when removing the two monic
leading terms is cheaper. Every checked full product matches direct GMP.
A cancelled transform retains incurred work and publishes no coefficients.

Six measured misses per cell follow retained warmup on disjoint moduli
with exact assignments. Baseline versus mixed median CPU is 139.1
versus 133.8 and 178.8 versus 175.1 ms at 60/80 digits with B1=250,000.
At B1=1 million it is 470.5 versus 462.0, 625.6 versus 613.1 and 734.1
versus 720.1 ms at 60/80/100 digits. The arithmetic counter uses the
operations of the selected codec. Curve quotas and root action counts
are unchanged in the fixed-work comparison.

Four matched portfolios use polled PRAC in both arms. The same 100-digit
factor takes 9.78 versus 9.71 wall seconds and 35.29 versus 34.53 CPU
seconds. The 64-curve miss takes 16.83 versus 16.17 wall seconds.
The balanced 80-digit case spends 2.37 versus 2.12 s in ECM and reaches
native SIQS in both arms. The SIQS time also varies independently.
Adoption in the explicit RNS codec rests on the retained curve gains,
exact products and matched complete-call checks.

## B4c direct projection into RNS residue space

Precomputed limb weights project GMP coefficients directly into each
NTT's Montgomery domain. Exact product coefficients, ordered curve
outcomes, outer actions and polynomial work match `e98c988b`.

After retained warmup on disjoint moduli, median CPU per curve at
B1=250,000 is 134.045→129.649 ms at 60 digits and 175.858→171.896 ms
at 80 digits. At B1=1 million, the 60/80/100-digit medians are
466.270→452.260, 612.754→609.879 and 718.821→709.227 ms.
Each cell uses six settled misses and identical plans.

Four complete portfolios preserve ordered ECM outcomes and native SIQS
routing. The 100-digit success takes 9.255→9.156 s elapsed and the
64-curve miss 15.999→15.761 s. The early 80-digit split takes
1.117→1.116 s. The balanced 80-digit run takes 10.028→9.524 s, with
ECM 2.286→2.048 s and native SIQS 7.586→7.334 s. SIQS variation is
separate from the projection change.

## B4c whole portfolios against GMP-ECM on `59fcad1a`

GMP-ECM 7.0.7 (`1c038e22`) uses its automatically selected stage-two
degree. Both arms use shared Suyama assignments, nominal numerical
bounds and quotas, the same preprocessing and native SIQS choices, and
the same nominal worker counts. Continuation rectangles differ. Times
include the complete bounded portfolio and settlement of reference
processes. CPU combines process and reaped child CPU.

| Case | B4c wall / CPU, s | GMP-ECM wall / CPU, s | Outcome in both arms |
| --- | ---: | ---: | --- |
| 60 digits, balanced | 0.80 / 1.51 | 1.11 / 1.60 | 140 ECM misses, native SIQS split |
| 80 digits, 61-digit child | 1.15 / 1.76 | 1.25 / 1.86 | Same parent split and native child SIQS |
| 80 digits, 25-digit factor | 1.06 / 1.61 | 1.10 / 1.71 | Factor on wide curve 2 |
| 80 digits, balanced | 10.08 / 73.80 | 9.75 / 71.39 | Eight wide misses, native SIQS split |
| 100 digits, 30-digit factor | 9.55 / 34.68 | 10.41 / 38.66 | Factor on wide curve 36 |
| 100 digits, exhausted search | 16.40 / 61.58 | 17.47 / 67.26 | Same 64 wide misses, same unresolved cofactor |

On the balanced 80-digit input, ECM accounts for 2.34 versus 2.26 s
and native SIQS accounts for 7.66 versus 7.41 s. The 60-digit reference
has a long first-tier wall interval with little CPU. These are individual
matched calls. They show the measured complete outcomes and retain the
earlier opposite 100-digit ordering as a historical comparison.

## B4c whole portfolios against GMP-ECM on `4a74fff7`

Three refreshed pairs again use one worker for the original tiers
and four lanes in the polynomial tier. They preserve all factors,
settled curve prefixes and SIQS routes. B4c/GMP-ECM seconds follow.

| Case | Wall | Total CPU | ECM wall | Native SIQS wall |
| --- | ---: | ---: | ---: | ---: |
| 80 digits, 61-digit child | 1.142 / 1.564 | 1.741 / 1.857 | 0.808 / 1.218 | 0.227 / 0.227 |
| 80 digits, balanced | 9.805 / 9.574 | 72.355 / 70.255 | 2.199 / 2.217 | 7.525 / 7.275 |
| 100 digits, 30-digit factor | 9.209 / 10.035 | 33.465 / 37.335 | 9.155 / 9.982 | — |

These are matched portfolio outcomes at the same nominal bounds.
The continuation rectangles differ. The balanced 80 elapsed gap is
accounted for by the native SIQS stage.

## B4c ordinary ECM worker counts in complete portfolios

With numerical schedules and polynomial workers fixed, selecting four
ordinary ECM workers preserves all ordered outcomes and SIQS admissions
in four matched calls at 60 and 80 digits. Elapsed time moves from 0.814
to 0.411 s on the balanced 60-digit input and from 1.133 to 0.645 s on
the 80-digit input with the 61-digit native SIQS child. At 80 digits the
early wide factor takes 1.073 versus 0.618 s. The balanced wide miss and
native SIQS call takes 10.009 versus 8.982 s. ECM explains 0.551 s of that
last difference, and the downstream SIQS stage also varies.

With four workers in every reached tier on both sides, B4c/GMP-ECM
wall seconds are 0.505/0.497 on balanced 60, 0.739/0.717 on the
61-digit child, 0.586/0.650 on the early 80-digit factor, and
9.815/11.228 on balanced 80 after the wide tier. Ordered decisions and
actual SIQS routes match. The balanced 80 ECM portion is 1.834/2.146 s,
with an independently variable 7.899/8.999 s downstream SIQS stage.

## B4c polynomial worker limits on `4a74fff7`

With the same 16 fixed deep misses, four versus eight workers take
2.879→2.226 s at 80 digits and 3.671→2.764 s at 100 digits. CPU rises
from 11.072 to 13.587 s and 14.391 to 18.020 s. Observed peak RSS rises
from 149.30 to 224.88 MiB and from 160.12 to 247.45 MiB.

Four pairs of complete portfolios preserve settled prefixes and SIQS
routes. Eight workers shorten the 100-digit split from 9.095 to 7.526 s
and the 64-curve miss from 15.700 to 11.556 s. Complete CPU increases
from 33.034 to 46.047 s and from 59.191 to 74.063 s. The early 80-digit
split takes 1.108 versus 1.216 s and charges 44,100 versus 132,300
discarded actions. Balanced 80 reaches native SIQS in both arms and
uses 2.163 versus 1.748 s in ECM.

An isolated first-wave limit of four retains eight workers in later
waves when the quota exceeds eight. It restores the early 80-digit
split to 1.107 s and recovers the 100-digit factor in 7.037 s with no
discarded actions. Its matched eight-worker controls take 1.206 and
7.587 s. The matched 64-curve miss takes 11.600 versus 12.047 s with
the opening change. This is a scheduling experiment.

## B4c family feasibility against GMP-ECM

The opt-in F2/B4c experiment runs complete Factor calls on the same 60-digit
p25 and 80-digit p20 inputs with pinned GMP-ECM 7.0.7, B4c `07da73cb`,
and F2 `26125eff`. Each arm gets 10, 30, and 12 curves at nominal bounds
200/7,700, 2,000/81,000, and 10,000/554,000. B4c uses its Suyama paired
prefix, then the selected family with a polynomial wheel of 630 and block
of 72. The reference uses Suyama throughout and automatic continuation
geometry. These are complete-portfolio comparisons with different curve
streams and stage-two coverage.

Each completed arm exhausted all 52 ECM attempts and the same native SIQS
recipe factored the input. Times are one measured full call per column,
in seconds. The batch-square row uses contemporaneous controls from the
repair run, shown separately.

| ECM recipe | 60-digit wall | 60-digit ECM | 80-digit wall | 80-digit ECM |
| --- | ---: | ---: | ---: | ---: |
| GMP-ECM | 0.366 | 0.157 | 7.406 | 0.192 |
| B4c Suyama | 0.449 | 0.243 | 7.481 | 0.299 |
| JKL Edwards mapped to Montgomery PRAC | 0.452 | 0.248 | 8.213 | 0.310 |
| JKL Hessian using translated cubic PRAC | 0.485 | 0.282 | 8.230 | 0.627 |
| JKL Edwards using native F2 full points | 0.922 | 0.712 | 8.008 | 0.854 |
| Suyama-11 using native F2 Edwards | 0.927 | 0.718 | 8.372 | 0.794 |
| Suyama-11 using native F2 quotient Kummer | 0.954 | 0.750 | 8.171 | 0.814 |
| GKL4 using native F2 Edwards | 0.934 | 0.731 | 7.920 | 0.765 |
| GKL4 using native F2 quotient Kummer | 0.970 | 0.763 | 8.029 | 0.829 |
| Cd Kummer using native F2 | 0.950 | 0.748 | 9.667 | 0.844 |
| Batch parameter 2 and ladder | 0.378 | 0.174 | 8.100 | 0.208 |
| Batch-square repair and ladder | 0.367 | 0.169 | 6.993 | 0.196 |
| GMP-ECM repair control | 0.357 | 0.152 | 7.366 | 0.172 |
| B4c Suyama repair control | 0.446 | 0.243 | 7.558 | 0.296 |

Batch-square needs a 32-bit parameter. The initial experiment passed the
64-bit assignment directly and retained both failures. The repair preserves
assignment order and maps parameters into the admitted domain. The fixed-base
batch recipes use linear continuation. The other B4c recipes use degree
three. Native F2 coverage uses the checked stage-one boundary followed by
the B4c polynomial owner. The full-point JKL arm has two in-tree catalogue
curves. Its attempt quota also includes explicit catalogue exhaustion.
At 80 digits, SIQS alone accounts for 6.723–8.744
seconds, so the first screen estimates miss costs and handoff feasibility.
Fresh useful-factor comparisons are needed to rank family effectiveness.

Evidence identities are `whole-families-gmp-r2` and `whole-batch-square-r1`
in the local B4c receipts. They charged 104.927 wall/712.943 CPU seconds
and 24.283 wall/187.708 CPU seconds respectively.

### Fresh family splits at wider ECM bounds

In `whole-tuned-yield-r1`, the in-tree F2/F3 transfer at `51d1277e`
compares actual complete calls on two independently generated p20
semiprimes. All arms receive six prefix attempts at 200/7,700 and 24
tail attempts at 80,000/13 million. The B4c tail uses cubic continuation
with wheel 6,930 and block 720. GMP-ECM uses its automatic continuation.
The F2 flags were frozen from the earlier local search and extrapolated
to these deeper bounds.

Times are elapsed seconds. ECM split positions are one-based within the
tail tier. Each other result completes through native SIQS.

| Recipe | 60-digit wall | 60-digit split | 80-digit wall | 80-digit split |
| --- | ---: | --- | ---: | --- |
| GMP-ECM | 0.345 | curve 5 | 1.285 | curve 20 |
| B4c Suyama | 0.330 | curve 5 | 1.215 | curve 20 |
| Mapped JKL Edwards | 0.175 | curve 1, stage 2 | 9.486 | SIQS |
| Translated JKL Hessian | 0.720 | curve 5, stage 2 | 0.344 | curve 3, stage 1 |
| F2 native full-point JKL Edwards | 4.714 | SIQS | 12.090 | SIQS |
| F2 Suyama-11 Edwards | 1.347 | curve 6, stage 2 | 3.546 | curve 19, stage 1 |
| F2 GKL4 Edwards | 0.472 | curve 1, stage 2 | 1.691 | curve 8, stage 1 |
| F2 GKL4 quotient | 0.421 | curve 1, stage 2 | 1.733 | curve 8, stage 1 |
| F2 Cd Kummer | 2.194 | curve 10, stage 2 | 13.247 | SIQS |

The full-point route attempts two actual JKL catalogue points and records
22 exhausted assignments per input. Mapped Edwards and Hessian use the
larger author catalogues. Comparing their coordinate formulas requires
feeding both routes the same ordered curves. The 60-digit smaller factor
is 1 modulo 3 and the 80-digit smaller factor is 2 modulo 3. Size and
residue class vary together, so these two calls cannot establish a residue
or family speedup. The controller charged 63.298 wall/232.750 CPU seconds
with all 18 factorizations checked.


### Family and representation coverage

Here p15, p20, p25 and p30 describe the decimal width of the smaller
factor. The modulus width governs arithmetic cost. Each broad
enriched panel includes both nonzero smaller-factor residues modulo
three. Eighteen size strata have measured candidates. Evidence depth varies by
cell. A complete portfolio measures through native SIQS where eligible,
including ECM misses and charged unresolved cofactors where applicable.
Family-specific bounds races and fresh complete-call confirmation
remain open for many recipes. Balanced inputs beyond the 60-digit p30
panel and off-size descendants have separate evidence. Factors above
p30 and below p15 lack broad family comparisons.

| Modulus | p20 | p25 | p30 |
| --- | --- | --- | --- |
| 60 digits | Bounds screen and held-out complete Factor calls | Broad end-to-end screen against immediate native SIQS | Balanced full portfolio screen against immediate native SIQS |
| 70 digits | Broad complete Factor screen and fresh comparable-CPU comparison | Broad screen and matched Suyama allowance checks | CPU-priced complete handoff screen against GMP-ECM, B4a and immediate native SIQS |
| 80 digits | Bounds screen and held-out complete Factor calls, plus independent Hessian catalogue and allowance comparisons | CPU-priced family screen, fresh complete calls, and mixed Hessian/EECM versus pure Hessian and GMP-ECM | Broad complete Factor screen and fresh longer comparisons against GMP-ECM and immediate SIQS |
| 90 digits | Broad scalar ECM screen and fresh complete Factor calls through native SIQS | Broad depth screen and fresh GKL4/GMP-ECM/initial SIQS portfolios | Broad depth screen and fresh mapped Edwards/GMP-ECM/initial SIQS portfolios |
| 100 digits | Broad bounded Factor screen with the incumbent control | Broad bounded Factor screen and fresh comparable-CPU comparison | Broad depth screen and fresh bounded Hessian, EECM and GMP-ECM allowance comparisons |

The [p15 extension](#short-family-recipes-on-60-to-80-digit-p15-inputs)
covers 60, 70 and 80 digits at two short bounds, followed by fresh
complete calls with selected families. At 90 and 100 digits p15
remains outside the family matrix.

The broad panels cover ordinary Suyama, Suyama-11 and GKL4
quotients, Cd Kummer, batch parameter 2, batch-square, mapped
JKL Edwards, translated JKL Hessian, and GMP-ECM 7.0.7. Mapped
EECM 2-by-8 joins the deeper and gap panels. Independent Hessian
and the generated Montgomery 2-by-8 pool have separate screens.
Each cell records
the strongest evidence available for a family recipe in its
named representation. At 100 digits the bounded root calls
can end with an unresolved cofactor. Selected smaller
descendants have separate native SIQS evidence.

A representation comparison replays the same curve, point and
covered primes. The [matched stage-one comparison](#matched-jkl-edwards-representations-through-stage-one)
does this for full-point twisted Edwards and mapped Montgomery
PRAC at 60, 80 and 100 digits. The scaled Hessian chart has
fixed-work evidence at those widths. An earlier matched JKL
trial covers both stages on three starts at 60 and 80 digits.
The native F2 Edwards and quotient alternatives have complete
fallback screening at 60 and 80 digits. The [matched Hessian
replay](#same-curve-hessian-representations) covers both stages
at all five widths. Broader portfolio coverage of the F2
alternatives remains open at 70, 90 and 100 digits.

Use exact replays across 60/80/100 digits for alternative coordinates
on a shared curve and point. Check a boundary width when the arithmetic
or continuation dispatch changes. Test distinct starting-point policies
on independent inputs, preserving curve and point identities so that
overlapping JKL and EECM entries do not count as independent starts.

Within a regime, numerical tuning varies B1, B2 and the curve
allowance. Stage-two geometry, worker count and ownership
lifetime affect which settings earn their cost. Exact-work
replays can eliminate a slower representation before the
family and bounds search. A finalist needs result and cost
evidence on independent complete calls, with explicit miss
charges or unresolved outcomes. Factor width and residue class
stratify the benchmark. The production choice uses observable
input and runtime state. Cheap exits, balanced guardrails and
off-size descendant handoffs retain their own comparisons.

### Short family recipes on 60- to 80-digit p15 inputs

On executable checkpoint `9d0fc474`, eleven recipes use up to
twelve starts and four native lanes or four GMP-ECM 7.0.7
processes. At each of 60, 70 and 80 digits, four p15 semiprimes
cover both nonzero smaller-factor residues modulo three. Each
family keeps the same starts across B1/B2 pairs 2K/81K and
10K/554K. The variable-base native arms use PRAC and cubic RNS,
the two fixed-base arms use the batch ladder and linear RNS,
and GMP-ECM selects its continuation automatically. The rational
Montgomery pool excludes the released models, and the mapped
JKL Edwards pool excludes models shared with EECM 2-by-8.

| Recipe | 60 digits, short / longer | 70 digits, short / longer | 80 digits, short / longer |
| --- | ---: | ---: | ---: |
| Ordinary Suyama | 1 / 2 | 0 / 1 | 2 / 3 |
| Suyama-11 quotient | 1 / 2 | 1 / 3 | 2 / 4 |
| GKL4 quotient | 3 / 4 | 1 / 1 | 2 / 4 |
| Cd Kummer | 1 / 1 | 0 / 1 | 1 / 2 |
| Batch parameter 2 | 0 / 3 | 0 / 2 | 0 / 3 |
| Batch-square | 0 / 1 | 0 / 2 | 1 / 2 |
| Independent JKL Hessian | 0 / 3 | 1 / 3 | 2 / 3 |
| EECM 2-by-8 mapped | 1 / 2 | 3 / 3 | 2 / 4 |
| JKL Edwards mapped | 1 / 4 | 0 / 3 | 1 / 4 |
| Generated Montgomery 2-by-8 | 2 / 3 | 0 / 1 | 2 / 2 |
| GMP-ECM | 1 / 2 | 0 / 1 | 2 / 3 |

Cells count ECM splits out of four. The longer bounds retain all
34 short splits and add 48. Median internal miss wall/CPU is
0.064/0.109 s at the shorter pair and 0.074/0.147 s at the longer
pair, pooled across arms and widths. A 22-cell feasibility run
costs 5.105 wall and 5.681 child CPU seconds. The 264-cell screen
includes those two feasibility inputs, uses 57.647 wall and
67.064 child CPU seconds, and peaks at 87,146,496 B. All cells
settle without a failure, censor or thermal warning. See
`family-regime-p15-r1` and its feasibility receipt.

#### Fresh p15 calls through native SIQS

Twelve disjoint p15 semiprimes use the same residue balance.
The screen ranks candidate recipes by their measured wall plus
a representative same-width SIQS cost for each miss. It advances
mapped JKL Edwards at 60 and 70 digits and mapped EECM at 80.
All three explicit ECM policies use six 200/7,700 prefix starts
and up to twelve wide starts at 10K/554K. The native wide arms
use four lanes, cubic RNS, wheel 630 and block 72. GMP-ECM uses
four processes and automatic continuation for the wide tier.
The incumbent B4a policy uses its automatic schedule. All
policies agree on one 70-digit preprocessing exit before ECM.

| Width | Policy | ECM splits | Complete wall | Complete CPU |
| --- | --- | ---: | ---: | ---: |
| 60 | JKL Edwards mapped | 3/4 | 0.685 s | 1.826 s |
| 60 | Suyama | 3/4 | 0.624 s | 1.556 s |
| 60 | GMP-ECM | 3/4 | 0.534 s | 1.477 s |
| 60 | Automatic B4a | 4/4 | 1.392 s | 1.387 s |
| 60 | Immediate SIQS | 0/4 | 0.827 s | 4.297 s |
| 70 | JKL Edwards mapped | 3/3 | 0.497 s | 0.676 s |
| 70 | Suyama | 2/3 | 1.432 s | 9.048 s |
| 70 | GMP-ECM | 2/3 | 1.366 s | 8.987 s |
| 70 | Automatic B4a | 3/3 | 0.673 s | 0.672 s |
| 70 | Immediate SIQS | 0/3 | 3.024 s | 23.527 s |
| 80 | EECM 2-by-8 mapped | 4/4 | 0.559 s | 0.670 s |
| 80 | Suyama | 3/4 | 7.629 s | 64.462 s |
| 80 | GMP-ECM | 3/4 | 7.427 s | 62.883 s |
| 80 | Automatic B4a | 4/4 | 1.400 s | 1.399 s |
| 80 | Immediate SIQS | 0/4 | 29.868 s | 263.665 s |

Wall and CPU include all four inputs at each width. Split counts
exclude the shared preprocessing exit. Native Suyama and GMP-ECM
agree on factors and ranks in all three widths. Each selected
Edwards policy avoids one fallback that both matched controls
incur at 70 and 80 digits. GMP-ECM is faster on the other two
70-digit ECM successes and all three shared 80-digit successes.
The 60-digit result favors GMP-ECM on aggregate wall. These
samples price the value of a shallow search on p15 inputs and
leave family and allowance selection open.

All 60 calls reconstruct and complete. For matched policies,
misses preserve the per-input native SIQS binary, recipe, seed
and worker count. The controller uses 72.003 wall and 460.005
child CPU seconds, peak RSS 323,862,528 B. All 120 thermal
queries clear. See `family-regime-p15-whole-r1`.

#### Cold declarations on shallow p15 searches

Three retained 80-digit roots split at the same wide ranks in
ordinary Suyama and GMP-ECM. In a 45-call replay, cold native
Suyama takes 136.5 ms median whole-call wall, including 57.2 ms
in ECM. GMP-ECM takes 109.6 ms total and 30.9 ms in ECM. Bounded
phase timing measures 31.5 ms in the first native CFFI construction
and 13.2 ms in the wide native run. The first CFFI construction
includes the parser import and declaration parsing. Replays with
phase timing preserve factors and ranks, and timing variation
prevents resolving small observation effects.

An isolated binding uses build-time declarations and keeps the
same checked native libraries. The EECM benchmark also prepares
the chart-source bridge declarations. Nine fresh processes per
arm and configuration replay the same three roots. The table
gives median whole-call wall and CPU milliseconds.

| Recipe | Runtime declarations wall / CPU | Generated declarations wall / CPU |
| --- | ---: | ---: |
| Ordinary native Suyama | 146.9 / 166.5 | 103.5 / 133.6 |
| EECM 2-by-8 mapped | 144.8 / 175.0 | 110.7 / 134.2 |
| GMP-ECM reference | 111.2 / 139.7 | — |

All 45 replays preserve the complete results and ordered
assignments. All nine paired Suyama comparisons save elapsed
time, with a median saving of 42.5 ms. The EECM comparisons
save 40.6 ms at the median and include one candidate wall
outlier at 209 ms. Both panels reuse the same three inputs.
The controllers use 17.277 and 17.591 wall seconds, and
17.873 and 18.089 child CPU seconds. All 180 thermal queries
clear. See `p15-shallow-timeline-r1` and `p15-prebuilt-abi-r1`.

An isolated declaration diagnostic validates the CFFI layouts
for the progress and option structures. Python profiling finds
parser import under `FFI.__init__` and token lookahead, lexing
and declaration construction under `cdef`. The native sampler
captures 194 samples outside stdin waits on a 144-load replay and adds
5.5% CPU. Its PyPy frames lack symbols. The Python profiler
roughly doubles the isolated single-load CPU, and malloc logging
raises it from 31.9 to 42.1 ms. The clean generated load takes
0.35 ms. Its heap reaches 28 KB over the pre-load baseline,
versus 1.20 MB for runtime declarations. Most of the runtime
increase remains after releasing the binding, including parsed
module functions and code objects. The diagnostic opens no
ECM library handle. The native malloc totals also include PyPy
arenas, with no isolated native-byte saving established. Seven
diagnostics use 8.078 wall and 6.271 child CPU seconds. See
`p15-abi-profile-r1`.

The explicit `--prepared-abi` option at `3ad3be70` packages
the base binding with the native library. Committed-only QA
checks exact paid work on all six image variants, independent
handles and refusal of a changed binding after caching. The
2,161-test suite has 41 optional skips. Native UBSan, lint,
328 benchmark imports and portfolio checks also pass.

A disjoint panel uses six 60-digit and six 80-digit p15
semiprimes, three per nonzero factor residue at each width.
Both native arms use the same compiled images. The comparison
removes only the binding metadata from the runtime arm's
local manifests. Each policy uses six 200/7,700 prefix starts
and up to twelve starts at 10K/554K. All three policies split
five of six inputs at each width at the same wide ranks. Misses
finish through the same per-input native SIQS configuration.

| Input width | Prepared | Runtime declarations | GMP-ECM |
| --- | ---: | ---: | ---: |
| 60 digits, median hit wall | 79.6 ms | 122.1 ms | 90.6 ms |
| 80 digits, median hit wall | 90.2 ms | 126.8 ms | 97.5 ms |
| 60 digits, total wall | 0.652 s | 0.876 s | 0.719 s |
| 80 digits, total wall | 6.432 s | 6.488 s | 6.442 s |

The prepared binding saves median paired ECM wall of 35.5 ms
at 60 digits and 36.2 ms at 80 digits across hits and misses.
The lone miss at 80 digits drives most of the complete wall
and CPU. Its SIQS variation exceeds the ECM setup savings.
All 36 whole calls complete and reconstruct. Settled native
work matches, with discarded in-flight work charged separately.
An earlier 12-call controller had incorrectly required identical
discarded work and stopped after a successful wave reached
different cancellation boundaries. The revised panel uses
disjoint inputs and preserves that earlier charge. The revised
controller uses 30.212 wall and 172.245 child CPU seconds, peak
293,273,600 B, with 72 clear thermal readings. See
`prepared-abi-fresh-r1` and `prepared-abi-fresh-r2`.

### Near-balanced native SIQS and deep ECM feasibility

Six roots cover balanced 70-digit p35, 80-digit p35, and
balanced 80-digit p40, with both nonzero smaller-factor
residues modulo three per stratum. On committed `3ad3be70`,
immediate ten-thread native SIQS completes in 0.876–1.006 s,
5.902–7.827 s and 6.345–7.614 s respectively. Each Factor
call reconstructs with the expected native recipe.

On one 70-digit and one balanced 80-digit root from this
panel, eight ECM starts at 1M/400M all miss. Ordinary Suyama
and independent Hessian use four lanes in the `9d0fc474`
image. GMP-ECM 7.0.7 uses four processes. The respective
70-digit searches cost 0.589, 0.751 and 1.072 wall seconds
against 1.006 s for immediate SIQS. At 80 digits the ECM
costs are 0.734, 0.920 and 1.311 s against 6.345 s for
immediate SIQS. This prices one deep miss per recipe and
width. The next test can concentrate on 80-digit p35, where
there is more time available for a short pretest to repay
its cost. Six ECM and six SIQS calls settle, using 6.302 and
30.939 controller wall seconds. See `family-regime-p35-feasibility-r1-pilot`
and `p35-native-siqs-price-r1`.

#### Fresh 80-digit p35 portfolios

Four disjoint p35 roots at 80 digits cover both nonzero
smaller-factor residues modulo three. On committed `3ad3be70`,
Suyama, independent Hessian, and GMP-ECM share a six-start
200/7,700 prefix and up to twelve wide starts at 500K/130M.
Suyama and GMP-ECM also share their wide sigmas. The native
wide arms use four lanes, cubic RNS, wheel 30,030 and block
2,160. The prepared Hessian binding adds the isolated chart
adapter. GMP-ECM uses four processes and automatic continuation.

| Policy | Complete wall | Complete CPU | ECM phase wall |
| --- | ---: | ---: | ---: |
| Immediate native SIQS | 24.994 s | 223.789 s | 0.036 s |
| Prepared B4c Suyama | 27.407 s | 233.003 s | 2.397 s |
| Prepared independent Hessian | 28.398 s | 234.923 s | 3.346 s |
| GMP-ECM 7.0.7 | 29.620 s | 241.924 s | 4.661 s |
| Automatic B4a | 35.131 s | 232.089 s | 10.428 s |

Every ECM policy misses, and all 20 calls finish through native
SIQS. The matched misses share the per-input recipe, library,
ten threads and seed. B4a uses its incumbent portfolio and seed.
Immediate SIQS leads wall on every root. These results price the
modest allowance at the measured fallback cost. They leave the
factor-finding rate of deeper or different policies open.
Controller charge is 150.335 wall and 1,170.310 child CPU seconds,
peak 341,950,464 B, with 40 clear thermal readings. See
`p35-before-siqs-r1`.

### Per-family stage-one and stage-two bounds

On committed `87ea7d5d`, the first bounds screen searches four fresh
semiprimes with 20-digit smaller factors. Each modulus width, 60
and 80 digits, has one input in each nonzero residue class modulo
three. Each recipe can settle up to 12 attempts. Every family keeps
its assigned curve prefix across the three recipes. Variable-base
families use PRAC and cubic RNS continuation. The fixed-base
families use their batch ladder and linear RNS continuation.
The GMP-ECM reference uses automatic continuation at the requested
bounds. The independent Hessian affine oracle and F3 coefficient
checks pass at 60, 80 and 100 digits on the rebased chart image.

The table gives successful ECM splits and aggregate internal CPU
seconds over four inputs. It includes factor misses and native
owner setup and cleanup.

| Family | B1 25K, B2 13M | B1 80K, B2 13M | B1 80K, B2 130M |
| --- | ---: | ---: | ---: |
| B4c Suyama | 0/4 at 1.20 | 2/4 at 1.56 | 3/4 at 2.84 |
| Suyama-11 quotient | 1/4 at 1.14 | 1/4 at 1.60 | 2/4 at 2.95 |
| GKL4 quotient | 1/4 at 1.16 | 2/4 at 1.38 | 2/4 at 2.61 |
| Cd | 1/4 at 1.02 | 2/4 at 1.31 | 2/4 at 2.54 |
| Batch parameter 2 | 2/4 at 0.97 | 3/4 at 1.37 | 3/4 at 2.32 |
| Batch-square | 2/4 at 1.25 | 2/4 at 2.17 | 3/4 at 3.09 |
| JKL Edwards mapped | 1/4 at 1.00 | 2/4 at 1.07 | 2/4 at 2.11 |
| JKL Hessian translated | 0/4 at 1.66 | 1/4 at 2.66 | 2/4 at 2.83 |
| GMP-ECM 7.0.7 | 0/4 at 1.41 | 1/4 at 2.59 | 3/4 at 3.34 |

The Suyama, Suyama-11 quotient, batch-square and Hessian screens
favor carrying the longer B2 into complete calls. GKL4 quotient,
Cd, batch-2 and mapped Edwards keep B2=13M when ranked first
by splits and then by CPU. These are small exploratory samples.
The 84 packaged/reference and 24 JKL calls have no failed or
censored cells. Their controllers use 53.292/16.323 wall seconds
and 52.300/15.711 aggregate child CPU seconds. The two controllers
preserve stage, rank and full charge for each scheduled outcome.

Four fresh p20 inputs then test the chosen recipe for every family
in complete Factor calls. The selection rule maximizes training splits
first and minimizes training CPU second. The portfolio uses six
ordinary 200/7,700 curves followed by the selected schedule with a
12-attempt quota. Normal schedules bind their own manifest and curve
assignments, so the table compares the complete recipes. All 36 calls
return the independently checked prime factors.

Cells give wall seconds. Column headers include the smaller
factor's residue modulo three. SIQS marks completion by that fallback.

| Family | Chosen B1 / B2 | 60, residue 1 | 60, residue 2 | 80, residue 1 | 80, residue 2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| B4c Suyama | 80K / 130M | 0.987 SIQS | 0.197 | 7.555 SIQS | 9.146 SIQS |
| Suyama-11 quotient | 80K / 130M | 0.582 | 0.207 | 0.853 | 0.228 |
| GKL4 quotient | 80K / 13M | 0.595 SIQS | 0.623 SIQS | 7.057 SIQS | 0.517 |
| Cd | 80K / 13M | 0.617 SIQS | 0.449 | 7.261 SIQS | 0.442 |
| Batch parameter 2 | 80K / 13M | 0.472 | 0.791 SIQS | 7.262 SIQS | 8.323 SIQS |
| Batch-square | 80K / 130M | 1.266 SIQS | 1.182 SIQS | 7.628 SIQS | 8.718 SIQS |
| JKL Edwards mapped | 80K / 13M | 0.346 | 0.438 | 0.427 | 8.396 SIQS |
| JKL Hessian translated | 80K / 130M | 1.300 SIQS | 1.429 SIQS | 1.227 | 9.184 SIQS |
| GMP-ECM 7.0.7 | 80K / 130M | 1.323 SIQS | 0.195 | 8.059 SIQS | 9.661 SIQS |

Suyama-11 quotient reaches an ECM split on all four cases. Mapped
JKL Edwards leads on two cases with successful wide curves. The four
inputs give a held-out feasibility check and leave population ranking,
higher factor strata and per-family quota calibration open. The
controller charges 123.165 wall and 771.621 aggregate child CPU seconds.
The panel has zero failed or censored cells and no recorded thermal warning.

On two independent 80-digit p25 inputs, with one smaller factor in
each nonzero residue class modulo three, the next screen keeps the
same 12 assignments per family across recipes. Each cell gives splits
and the aggregate ECM CPU seconds.

| Family | 80K / 130M | 250K / 130M | 250K / 800M |
| --- | ---: | ---: | ---: |
| B4c Suyama | 0/2 at 1.92 | 0/2 at 2.80 | 0/2 at 4.85 |
| Suyama-11 quotient | 0/2 at 1.91 | 0/2 at 2.81 | 1/2 at 3.45 |
| GKL4 quotient | 0/2 at 1.91 | 0/2 at 2.83 | 0/2 at 4.87 |
| Cd | 0/2 at 1.90 | 0/2 at 2.82 | 0/2 at 4.89 |
| Batch parameter 2 | 0/2 at 2.36 | 1/2 at 3.71 | 1/2 at 4.30 |
| Batch-square | 0/2 at 2.28 | 0/2 at 4.01 | 0/2 at 6.18 |
| JKL Edwards mapped | 1/2 at 1.10 | 1/2 at 1.62 | 1/2 at 2.84 |
| JKL Hessian translated | 1/2 at 2.17 | 1/2 at 4.17 | 1/2 at 5.93 |
| GMP-ECM 7.0.7 | 0/2 at 2.65 | 0/2 at 4.71 | 0/2 at 7.42 |

The extra stage-one work finds one additional split for batch-2.
Longer stage two adds a split for Suyama-11 quotient and advances
the batch-2 split from curve nine to curve four. Both changes affect
the residue-one case. The JKL families split the residue-two case
at the cheapest tested recipe and keep the same split and rank at
all three depths. These two cases support recipe refinement.
All 54 calls settle with exact divisors or checked misses.
The controller uses 100.450 wall and 99.874 aggregate child CPU
seconds.

The released JKL Edwards catalogue has 700 distinct normalized
curves and (j)-invariants. The EECM-MPFQ release's 25 published
2-by-8 entries overlap 22 of those normalized curves and two
exact mapped starts. Three EECM models extend the released
catalogue and 20 EECM points provide different starts on shared
models. This file-level census covers the releases. The paper
describes which models the full parameterized family generates.
[JKL-ECM paper](https://doi.org/10.1112/S1461157016000231)

### Rational Montgomery 2-by-8 catalogue

The local census independently generates rational Montgomery
models using signed primitive Pythagorean triples and multiples on
Montgomery's auxiliary curve. It checks the order-eight generator
and independent involution by rational group arithmetic, and
certifies each starting point as nontorsion by good reduction.
[Montgomery dissertation, section 6.2](https://cr.yp.to/bib/1992/montgomery.pdf)

The 27 distinct j-invariants contain 32 checked x-coordinates.
Eleven models have a numerator and denominator for a24 that fit
in 64 bits. Eleven models overlap the union of the released JKL
Edwards and EECM catalogues. Sixteen models are absent from those
releases, including one with a 59-bit a24 ratio. The CADO fixed
Montgomery16 model appears in both releases. The matching models
share a j-invariant. Starting-point identity remains separate.

The retained `9d0fc474` polynomial image runs each model's smallest
checked x-coordinate on one balanced composite per 60-, 80-, and
100-digit width at B1=210 and B2=4,500. Affine arithmetic over each
prime factor agrees with all 81 stage-one projections and
shallow continuation misses. A separate synthetic modulus gives
the predicted stage-two split of 1,000,003 with the 59-bit-ratio
model. See `montgomery16-census-r3`.

### Practical four-worker curve pool screen

On the same committed engine, 12 fresh roots cross 80-digit p20,
80-digit p25 and 100-digit p30 with two smaller factors in each
nonzero residue class modulo three per stratum. Each arm can
settle 16 wide curves, with four native lanes or four pinned
GMP-ECM 7.0.7 processes. The bounds are 80K/13M, 250K/130M and
1M/800M, respectively. Native arms use PRAC and cubic RNS.
GMP-ECM selects its continuation automatically. Ordinary
Suyama and GMP-ECM share ordered sigmas. The novel pool excludes
all released JKL Edwards and EECM j-invariants, and the EECM
control excludes all models in the rational census.

Cells give ECM splits and aggregate ECM wall and CPU seconds.

| Pool | 80-digit p20 | 80-digit p25 | 100-digit p30 |
| --- | ---: | ---: | ---: |
| New Montgomery 2-by-8 | 3/4, 0.541 / 1.489 | 0/4, 2.126 / 7.670 | 0/4, 8.505 / 32.499 |
| Released EECM 2-by-8 | 2/4, 0.756 / 2.340 | 0/4, 2.198 / 7.929 | 1/4, 8.593 / 32.544 |
| Independent JKL Hessian | 3/4, 1.118 / 2.268 | 3/4, 1.318 / 4.527 | 1/4, 10.795 / 41.567 |
| Ordinary native Suyama | 4/4, 0.529 / 1.491 | 1/4, 1.818 / 6.550 | 0/4, 8.556 / 32.486 |
| GMP-ECM | 4/4, 0.628 / 2.364 | 1/4, 3.066 / 12.143 | 0/4, 15.073 / 60.491 |

All splits are in stage two. Suyama and GMP-ECM agree on split
identities and ranks. The new pool finds its three splits at
ranks five, six and three where Suyama splits at eight, four
and six. It adds no exclusive split in this screen. The p25
Hessian hits at ranks three, two and seven justify pricing a
shorter prefix through SIQS. At 100 digits the Hessian and EECM
hits occur on different inputs. All 60 outcomes validate with
no censoring. Controller cost is 75.030 wall and 257.150 child
CPU seconds, peak RSS 147,947,520 B. All 120 thermal queries
report no warning. See `montgomery16-practical-screen-r1`.

### CPU-priced 80-digit p25 family screen

On committed `258d359d`, two independent balanced inputs
price each six-curve full miss. The median cost sets the
quota for a target of 1.65 scalar CPU seconds. The resulting
recipes run on six disjoint p25 roots, three in each
nonzero residue class modulo three. The table reports
the ECM batch alone, including actual setup and misses.

| Recipe | B1 / B2 | Wide quota | Splits | Median miss CPU | Total CPU |
| --- | ---: | ---: | ---: | ---: | ---: |
| GKL4 quotient | 80K / 130M | 19 | 2/6 | 1.449 s | 7.428 s |
| Cd Kummer | 80K / 130M | 20 | 0/6 | 1.522 s | 9.173 s |
| Suyama-11 quotient | 80K / 130M | 20 | 1/6 | 1.525 s | 7.965 s |
| JKL Hessian translated | 80K / 130M | 15 | 3/6 | 1.592 s | 7.111 s |
| JKL Edwards mapped | 80K / 130M | 21 | 1/6 | 1.567 s | 7.930 s |
| EECM 2-by-8 mapped | 80K / 130M | 21 | 0/6 | 1.564 s | 9.489 s |
| Batch-square | 80K / 130M | 17 | 0/6 | 1.584 s | 9.517 s |
| Suyama | 250K / 130M | 14 | 2/6 | 1.610 s | 8.594 s |
| Batch parameter 2 | 250K / 130M | 9 | 0/6 | 1.582 s | 9.528 s |
| GMP-ECM 7.0.7 | 250K / 130M | 8 | 1/6 | 1.585 s | 9.530 s |
| Suyama-11 quotient, deeper | 250K / 800M | 8 | 1/6 | 1.576 s | 8.752 s |

Hessian leads the split count in this panel. Ordinary Suyama
and GMP-ECM both split one input at curve eight. The longer
Suyama quota finds a second split at curve ten. The GKL4 and
Suyama-11 results support testing those recipes alongside
Hessian on disjoint complete calls. All 88 batches settle,
including the 22 balanced pricing misses. The controller uses
131.135 wall and 129.675 child CPU seconds with no thermal
warnings. The external reference selects its own continuation.

### Complete 80-digit p25 portfolios at priced ECM cost

Hessian, GKL4 and the shallower Suyama-11 advance from the
split-count screen, with ordinary Suyama and GMP-ECM as
reference schedules. All five use six cheap prefix attempts
and their previously priced wide quotas. The same four fresh
p25 inputs also run on automatic B4a and immediate native SIQS.

| Recipe | ECM splits | Aggregate Factor wall | Aggregate Factor CPU |
| --- | ---: | ---: | ---: |
| JKL Hessian translated | 2/4 | 18.631 s | 125.555 s |
| Suyama | 2/4 | 19.725 s | 128.140 s |
| Automatic B4a | 1/4 | 23.333 s | 188.476 s |
| Suyama-11 quotient | 1/4 | 25.965 s | 179.565 s |
| Immediate native SIQS | 0/4 | 27.892 s | 242.740 s |
| GKL4 quotient | 0/4 | 33.513 s | 247.597 s |
| GMP-ECM 7.0.7 | 0/4 | 33.600 s | 246.223 s |

Hessian splits on wide curves six and five. Ordinary Suyama
splits on wide curves thirteen and six, with one common
success. B4a's eight-worker ECM hits on one input in 0.737 s.
The priced B4c/reference wide tiers use one ECM worker.
Every arm misses the first input, where immediate SIQS leads
at 6.492 s. For each input, every priced recipe reaching SIQS
uses the immediate arm's fallback seed, image and worker count.
All 28 calls finish with checked factors and no resource stops.
The controller uses 190.120 wall and 1,365.448 child CPU seconds
with no thermal warnings. These are complete recipe comparisons,
including different curve streams and actual fallback costs.

On a fixed-stream replay of one Suyama hit and one miss, one,
two and four native polynomial workers preserve the ordered
curve starts and stop at the same ranks. The complete wall
times on the hit are 1.560, 0.911 and 0.589 s. CPU rises
from 1.560 to 1.694 and 1.737 s. The two threaded arms
charge 22,050 discarded outer actions apiece. On the
miss, complete wall falls from 7.999 to 7.510 and 7.366 s,
while ECM alone falls from 1.595 to 0.876 and 0.593 s.
Both threaded misses use the same SIQS fallback as scalar.
These are replays of two inputs and price topology only.
All six calls reconstruct. Controller cost is 27.585 wall
and 183.562 child CPU seconds.

### Eight and sixteen independent Hessian curves before native SIQS

Six fresh 80-digit p25 inputs test whether the pilot's early
independent-Hessian splits repay the allowance. The two
Hessian recipes replay the same six short starts at 200/7,700
and share the first eight wide starts. The 16-curve recipe
adds the next eight starts from the same catalogue order.
The wide bounds are 250K/130M. Suyama and GMP-ECM share their
own ordered wide sigmas and the same 16-curve allowance.
Native wide arms use four workers and cubic RNS, and
GMP-ECM uses four processes with its automatic continuation.
All misses reach the same native SIQS image, recipe, seed
and ten-worker setting per input.

| Policy | ECM splits | Complete wall | Complete CPU |
| --- | ---: | ---: | ---: |
| Independent Hessian, 16 wide curves | 3/6 | 25.704 s | 203.503 s |
| Independent Hessian, 8 wide curves | 2/6 | 30.835 s | 253.922 s |
| Immediate native SIQS | 0/6 | 42.046 s | 367.362 s |
| Ordinary Suyama, 16 wide curves | 0/6 | 45.558 s | 377.859 s |
| GMP-ECM, 16 wide curves | 0/6 | 48.353 s | 392.750 s |

The shared Hessian hits settle on wide rank six. The extended
allowance adds a stage-two factor at rank 13 and finishes
that input in 0.744 s, against 6.847 s for eight curves and
6.294 s for immediate SIQS. On the three universal ECM misses,
the extended allowance adds 0.540–0.999 s to complete wall
against immediate SIQS. The ranking follows the splits on
this six-input panel. All 30 calls reconstruct and complete,
with no censoring or thermal warnings in 60 readings.
Controller cost is 199.727 wall and 1,602.298 child CPU
seconds, peak RSS 338,870,272 B. See
`independent-hessian-p25-portfolio-r1`.

### Mixed Hessian and Edwards waves before native SIQS

On six disjoint 80-digit p25 roots, a pure Hessian recipe
and a mixed recipe share their first eight independent
Hessian starts. The mixed recipe substitutes eight released
EECM 2-by-8 curves mapped into Montgomery coordinates for
the last eight Hessian starts. Both use the isolated native
chart-source image from `9d0fc474`, with four same-chart
waves of four curves and cubic RNS. GMP-ECM 7.0.7 uses four
processes and its automatic continuation. All ECM arms use
a shared six-start 200/7,700 prefix and up to 16 wide starts
at 250K/130M. Native wide continuation uses wheel 30,030 and
block 2,160. The smaller factors cover both nonzero residues
modulo three, three inputs per residue.

| Policy | ECM splits | Complete wall | Complete CPU |
| --- | ---: | ---: | ---: |
| Hessian 8 then EECM 8 | 3/6 | 24.244 s | 191.179 s |
| GMP-ECM 16 | 3/6 | 26.097 s | 197.634 s |
| Hessian 16 | 2/6 | 31.977 s | 255.492 s |
| Immediate native SIQS | 0/6 | 41.768 s | 360.947 s |

The native arms share stage-two hits at wide ranks seven and
two. EECM catalogue row 13 adds a stage-two split at wide rank
11, finishing in 0.611 s versus 8.034 s for pure Hessian plus
SIQS. GMP-ECM finds that factor and two other factors that both
native arms miss. The equal split counts for the mixed arm and
GMP-ECM represent only one shared hit. On the universal miss,
ECM alone costs 0.609 s mixed, 0.651 s pure Hessian and
1.003 s GMP-ECM. The six-input wall ranking needs confirmation
with new starts and inputs. The mixed C source remains isolated.

All 24 calls complete and reconstruct. Per-input SIQS identity
and complete drain match across misses. The controller uses
130.477 wall and 1,011.399 child CPU seconds with 331,759,616 B
peak child RSS. All 48 thermal readings clear. See
`mixed-p25-before-siqs-r1`.

#### Direct chart portfolios on a disjoint p25 panel

Committed `fd43bf70` runs the same nominal wide schedule
through `NativeECM.run_charts`. The short Hessian, long Hessian,
and mixed policies share the first eight wide starts. The
longer policies add eight Hessian or eight EECM starts.
All matched misses retain the per-input SIQS image, recipe,
seed, and ten-worker setting. The panel has six disjoint
80-digit p25 roots, three per nonzero residue modulo three.

The controller settles 28 of 30 calls. Immediate SIQS and
GMP-ECM on the sixth input do not enter because the remaining
controller grant cannot cover another full cell. The table
uses the five inputs on which all policies settle.

| Policy | ECM splits | Complete wall | Complete CPU |
| --- | ---: | ---: | ---: |
| Immediate native SIQS | 0/5 | 43.152 s | 348.596 s |
| Hessian 8 | 0/5 | 55.370 s | 402.686 s |
| Hessian 16 | 1/5 | 50.313 s | 351.749 s |
| Hessian 8 then EECM 8 | 0/5 | 56.545 s | 386.620 s |
| GMP-ECM 16 | 0/5 | 54.443 s | 373.645 s |

The longer Hessian schedule splits at wide rank 13 in stage
two and finishes in 0.745 s against 6.454 s for immediate
SIQS. All three native policies miss on the sixth input.
At 250K/130M their median ECM miss wall times across all
available calls are 0.372 s for Hessian 8, 0.858 s for Hessian
16, and 0.614 s for the mix. GMP-ECM 16 takes 1.002 s.

On the fourth input, SIQS wall ranges from 7.481 to 18.386 s
across policies while successfully completing 451,582–451,722
polynomials. Aggregate SIQS collection CPU grows from about
65 to 113 s. The whole-call totals record actual
costs. The variability leaves their differences unattributed
to ECM. Controller charge is 322.710 wall and 2,225.650 child
CPU seconds, peak 349,552,640 B, with 56 clear thermal readings.
See `p25-direct-chart-portfolios-r1`.

#### Shorter bounds on the direct p25 chart schedules

On `fd43bf70`, 16 wide records run with four native lanes,
cubic RNS, wheel 30,030 and block 2,160. All depth comparisons
retain the same chart order and geometry. The elapsed and
CPU endpoints cover the wide ECM calls through worker drain.

On three retained stage-two hits, halving B1 from 250K to
125K at B2=130M preserves the exact factors at ranks 13,
11, and 2. Halving B2 from 130M to 65M at B1=250K keeps
the two Hessian hits and loses the late EECM split. On one
retained miss, CPU for Hessian is
2.257 s at the original bounds, 1.541 s at shorter B1, and
2.016 s at shorter B2. Mixed CPU is 2.029 s, 1.537 s, and
1.812 s respectively.

The depth screen repeats those three choices on six new
80-digit p25 roots. The shorter B1 loses a fresh rank-one
split shared by the Hessian and mixed policies, while the
shorter B2 retains the baseline's exact splits and ranks.

| Chart order | Bounds | Splits | Median miss wall / CPU |
| --- | --- | ---: | ---: |
| Hessian 16 | 250K/130M | 2/6 | 0.574 / 2.227 s |
| Hessian 16 | 125K/130M | 1/6 | 0.392 / 1.517 s |
| Hessian 16 | 250K/65M | 2/6 | 0.512 / 1.988 s |
| Hessian 8 then EECM 8 | 250K/130M | 1/6 | 0.537 / 2.077 s |
| Hessian 8 then EECM 8 | 125K/130M | 0/6 | 0.378 / 1.458 s |
| Hessian 8 then EECM 8 | 250K/65M | 1/6 | 0.477 / 1.832 s |

The 65M continuation retains all four Hessian hits across
the retained and fresh checks and uses less CPU on the four
paired fresh Hessian misses. It advances to complete calls
with Hessian only. The controller settles all 15 replay and
36 fresh cells. The two stages use 8.915 and 22.416 wall
seconds, 25.464 and 66.180 child CPU seconds, respectively.
All 102 thermal readings clear. See `p25-chart-depth-r1-replay`
and `p25-chart-depth-r1`.

#### Complete p25 calls with the shorter Hessian continuation

Four disjoint 80-digit p25 roots run on the full QA image of
committed `fd43bf70`. The two explicit Hessian portfolios share
six shallow starts, all sixteen wide records, four workers and
the 250K stage-one bound. B2 is either 65M or 130M. Both use
the direct chart API and the same continuation geometry as the
earlier depth screen. Immediate native SIQS supplies a third
complete-call policy.

| Policy | ECM splits | Complete wall | Complete CPU |
| --- | ---: | ---: | ---: |
| Hessian 16, B2=65M | 1/4 | 24.404 s | 198.513 s |
| Hessian 16, B2=130M | 1/4 | 25.124 s | 200.074 s |
| Immediate native SIQS | 0/4 | 32.220 s | 258.838 s |

Both Hessian bounds split the same input at wide rank 15
in stage two. The complete call takes 0.610 s at 65M,
0.680 s at 130M, and 9.013 s with immediate SIQS. Across the
three shared misses, the 65M ECM phase is quicker on every
input. Median ECM miss wall is 0.598 s at 65M and 0.692 s
at 130M. Total Factor wall favors 65M on one of the three
misses, with SIQS wall varying by more than the ECM saving
on two roots. The result supports the shorter continuation
as a cheap Hessian control and leaves population yield open.
All 12 calls reconstruct and complete. The controller uses
84.773 wall and 660.298 child CPU seconds, with 24 clear
thermal readings. See `p25-hessian-stage-two-portfolio-r1`.

#### Eight versus sixteen wide Hessian curves at 65M

A fresh wide-tier-only screen uses 12 independent 80-digit
semiprimes with a 25-digit factor, six in each nonzero residue
class modulo three. On committed `fd43bf70`, nested Hessian
prefixes use 8, 12 and 16 starts at B1=250K, B2=65M with four
workers and cubic RNS. GMP-ECM 7.0.7 uses 16 Suyama starts
and four processes at the same nominal bounds, with its own
automatic continuation and a separate ordered stream.

| Wide tier | Stage-two splits | Median miss wall | Median miss CPU |
| --- | ---: | ---: | ---: |
| Hessian 8 | 3/12 | 0.353 s | 1.090 s |
| Hessian 12 | 3/12 | 0.608 s | 1.651 s |
| Hessian 16 | 3/12 | 0.736 s | 2.165 s |
| GMP-ECM 16 | 2/12 | 0.854 s | 3.299 s |

All Hessian prefixes split the same three roots at ranks 2, 2
and 7. The reference splits two other roots at ranks 11 and 3.
The eight-start prefix buys the same observed yield for less
CPU. Earlier rank-13 and rank-15 Hessian hits show that this
screen leaves the value of the later waves open. All 48 calls
settle and reconstruct. The controller uses 35.643 wall and
96.233 child CPU seconds with 96 clear thermal readings. See
`p25-wide-quota-r1`.

Four further disjoint roots run through complete Factor with
immediate native SIQS or six common shallow starts followed by
8 or 16 wide Hessian starts. All 12 calls finish through the
same native SIQS backend, recipe, worker count and per-root seed.

| Policy | ECM splits | Complete wall | Complete CPU | Median ECM wall |
| --- | ---: | ---: | ---: | ---: |
| Immediate native SIQS | 0/4 | 27.548 s | 236.569 s | 0.009 s |
| Hessian 8 | 0/4 | 28.355 s | 238.584 s | 0.315 s |
| Hessian 16 | 0/4 | 30.513 s | 249.109 s | 0.613 s |

Eight starts lower the ECM phase and whole-call wall on all
four misses versus sixteen. Immediate SIQS has the lowest
aggregate cost on these misses. The earlier rank-15 split
saved over eight seconds, so expected crossover depends on the
frequency of those hits. The controller uses 89.450 wall and
727.149 child CPU seconds with 24 clear thermal readings. See
`p25-hessian-quota-portfolio-r1`.

#### CPU and allocation capture on the shorter Hessian continuation

Five repeats of an exact 16-start Hessian miss at 250K/65M
produce identical outcomes, 1,763,840 outer actions and
9,831,505,610 polynomial units in clean, sampled and malloc-logged
runs. The clean run uses 2.629 wall and 9.748 CPU seconds.
Sampling uses 9.729 CPU seconds and malloc logging uses 11.541,
18.4% above the clean run. The four workers have 3,263 active
samples. Translated PRAC appears on 2,223, the five-limb
Montgomery product on 1,908, continuation on 1,018,
tree build or evaluation on 797, and NTT on 397. These are
inclusive stack counts. The coordinator waits in 815 of its
829 samples.

Continuation allocations retain 24.81 MB below the workers,
including 17.97 MB through subproduct-tree construction and 10.40 MB
through compact root storage. Inclusive transform and GMP
reallocation paths account for 4.62 MB and 8.99 MB, respectively.
Shared powers use 296,328 logical bytes and 442,368 allocated
bytes, counted once. The tracked native allocations release at
owner close, and reachable PyPy bytes stay within 45 KB of the
ready snapshot. The controller uses 12.368 wall and 34.539
child CPU seconds. See `p25-direct-profile-r1`.

#### Compact rolling storage for giant products

On `786202f8`, an isolated variant uses compact coefficient
storage for the two rolling giant-product levels. It keeps
the retained baby tree and polynomial schedule. An independent
schoolbook oracle under UBSan checks 9,912 coefficients per
modulus across all three layouts, including odd degrees,
2,160 roots and transitions between retained and rolling use.

At the 264-bit modulus, the standalone sequence reduces
the compact tree path's F3 allocation calls from 6,136 to
176 and raises retained rolling capacity at degree 257 from
25,128 to 39,552 bytes. F3 allocation calls count the engine's
allocator requests. GMP's underlying limb allocations are
outside that counter.

Forty native calls across two fixed Hessian misses at both
65M and 130M, and one stage-two hit at 65M, match factors,
curve ranks and all paid and discarded work. Median paired
CPU ratios are .995–1.000 on the misses and .978 on the hit.
Wall ratios range from .999 to 1.065. The incumbent remains
the control given the limited full-batch savings and higher
rolling capacity. The controller takes 34.424 wall and
88.725 child CPU seconds, with 80 clear thermal readings.
See `f3-compact-giant-pilot-r1`.

### Checked translated cubic source

On committed `e14d5c99`, the polynomial image accepts canonical
`(X, Z, alpha, beta)` curves for both ECM stages. Six assigned Hessian
curves at 60, 80 and 100 digits match independent affine stage-one
points and canonical F3 remainders. The C arithmetic suite also checks
plan admission, pending setup, cancellation, malformed coefficients,
nonunit recovery and reuse with an ordinary Montgomery curve.

One 80-digit p25 hit and one miss each run twice per access mode.
Both use the new checked source and the same ordered starts, bounds
and native image. The batched call packs one tier up front.
Every hit settles the same stage-two factor on curve six.
Every miss pays fifteen curves and reaches the same native SIQS
recipe, seed, image and worker count.

| Case | Per-curve entries | Batched entries | Per-curve Factor wall | Batched Factor wall |
| --- | ---: | ---: | ---: | ---: |
| Stage-two hit | 6 | 1 | 0.757–0.767 s | 0.757–0.758 s |
| Miss and SIQS | 15 | 1 | 7.880–8.022 s | 7.786–8.046 s |

The miss spends 1.608–1.612 s in ECM across both modes.
Outer ECM actions and polynomial work agree exactly. The batch
prepares all fifteen charts up front, so the successful run charges
nine additional preparations. The measured time ranges overlap.
The controller uses 38.132 wall and 233.356 child CPU seconds.
All eight timed calls reconstruct and report no thermal warnings.
See `hessian-translated-source-complete-r1` in the local receipts.

On the same fifteen-curve miss, a clean native call takes 1.514 s
CPU. A one-second CPU sample and a separate allocation capture
take 1.556 s and 1.644 s CPU on identical work. Of 768 sampled
stacks, 333 are under translated PRAC and 426 under polynomial
continuation. Within PRAC, GMP's limb multiply-add is the leaf
in 171 samples. Within continuation, RNS products occur in 152
stacks and cubic root generation in 75.

Native allocator snapshots attribute about 6.87 MiB of retained
memory to the continuation, including 3.83 MiB under polynomial
tree construction. These are inclusive owner sizes. Both the
polynomial storage and the native batch release on close. The
PyPy heap grows by about 15 KiB between the ready and retained
snapshots, with its CFFI result buffers owned by the caller frame.
These observations prioritize the stage-one modular products.
Controller cost is 8.968 wall and 8.336 child CPU seconds.
See `hessian-translated-source-profile-r1` in the local receipts.

An isolated ARM64 trial uses the existing integrated Montgomery
products for translated PRAC at four to six limbs when the modulus
is below one sixty-fourth of the Montgomery radix. The doubling formula's
largest product uses residues below 8N and 6N, so reduction still
produces a residue below 2N. Canonical coordinates cross the stage
boundary. Six affine and polynomial oracles agree at 60, 80 and
100 digits.

In two counterbalanced repeats per arm on the same 80-digit
hit and miss, the hit finishes in 0.615–0.616 s, versus
0.747–0.754 s with canonical products. The miss spends
1.264–1.283 s in ECM, versus 1.611–1.612 s. Its complete
wall ranges overlap at 7.418–7.845 s and 7.771–7.866 s
because native SIQS dominates. Both arms preserve factor rank,
paid outer and polynomial work, and the actual fallback.
The controller uses 38.285 wall and 228.275 child CPU seconds,
with no thermal warnings. This is a two-input replay of an
isolated image. See `hessian-relaxed-arm64-r1` in the local receipts.

On six disjoint balanced semiprimes, freeze six curves per modulus
and measure complete native calls, including chart preparation,
plan creation and cleanup. Each paired miss preserves the affine
stage-one result, paid curve actions and F3 work. Times are the CPU
ranges over the two inputs at each width.

| Width | Canonical products | ARM64 products |
| ---: | ---: | ---: |
| 60 digits | 0.292–0.295 s | 0.184–0.186 s |
| 80 digits | 0.596–0.601 s | 0.464–0.466 s |
| 100 digits | 1.438–1.443 s | 1.005–1.008 s |

The confirmed arithmetic is available in the opt-in ARM64 polynomial
image. UBSan checks compare packed PRAC with a canonical ladder on
both sides of the exact radix cutoff for each supported limb width.
Controller cost for the twelve fresh calls is 10.314 wall and 10.193
child CPU seconds. See `hessian-arm64-fresh-r1` in the local receipts.

### Fresh 80-digit p25 portfolios with translated ARM64 arithmetic

Committed `c77369aa` prices the Hessian allowance at 21 curves
from two fresh six-curve misses and a target of roughly 1.65 serial
CPU seconds. Four disjoint p25 inputs compare this recipe with the
previous Suyama and GMP quotas, automatic B4a, and immediate SIQS.
The Suyama pair keeps its exact starts and numerical work at one
and four workers. Each candidate reaching SIQS uses the same
fallback recipe, seed, image and worker count as immediate SIQS.
B4a uses its incumbent policy and seed.

| Recipe | Wide curves | ECM splits | Total Factor wall | Total Factor CPU |
| --- | ---: | ---: | ---: | ---: |
| GMP-ECM 7.0.7 | 8 | 1/4 | 27.591 s | 190.237 s |
| JKL Hessian, one worker | 21 | 1/4 | 28.051 s | 192.023 s |
| Immediate SIQS | 0 | 0/4 | 28.726 s | 250.905 s |
| Suyama, four workers | 14 | 0/4 | 31.121 s | 257.382 s |
| Automatic B4a | incumbent | 0/4 | 31.926 s | 264.844 s |
| Suyama, one worker | 14 | 0/4 | 34.776 s | 255.098 s |

Hessian and GMP-ECM split different inputs on wide curves 12
and five. Immediate SIQS leads on the two inputs every ECM
arm misses. This four-input panel compares complete policies.
Hessian's observed miss cost is 1.739–1.988 s in the ECM phase
with the full prefix. All 24 calls reconstruct and 48 thermal
readings report no warning. Controller cost is 193.092 wall
and 1,420.149 child CPU seconds. See
`hessian-arm64-portfolio-fresh-r1` in the local receipts.

On the earlier fixed fifteen-curve miss, refreshed observation
after the ARM64 change records 1.183 s clean CPU, 1.205 s with
sampling, and 1.296 s with heap capture. The same work previously
took 1.514 s clean CPU. Of 771 sampled stacks, 243 are within
translated PRAC and 209 reach the five-limb ARM64 product.
Polynomial continuation accounts for 526 inclusive stacks,
with RNS work in 185 and tree construction in 183. Retained
native continuation allocations total about 6.87 MiB, including
the compact trees and transform capacity. They release when the
batch closes. PyPy grows by about 15 KiB between ready and
retained snapshots with the CFFI buffers held by the caller.
Controller cost is 7.752 wall and 7.282 child CPU seconds.
See `hessian-arm64-profile-r1` in the local receipts.

With the translated pthread source at `1cca8925`, one and four
workers replay one hit and one miss from this panel, twice each.
These calls cover native ECM and cleanup. The two owners use the
same starts and preserve factor, stage, rank, outer actions and
F3 work. The hit resolves at the end of its four-curve wave,
so neither input exposes discarded search work.

| Fixed search | One worker wall | Four workers wall | One worker CPU | Four workers CPU |
| --- | ---: | ---: | ---: | ---: |
| Hit at curve 12 | 0.946–0.968 s | 0.258–0.259 s | 0.946–0.967 s | 1.000–1.001 s |
| Full 21-curve miss | 1.640–1.641 s | 0.501–0.502 s | 1.640–1.641 s | 1.730–1.732 s |

The four-worker owner retains one 296,328-byte shared table set.
Controller cost is 11.647 wall and 14.467 child CPU seconds,
with 114,147,328 bytes peak child RSS and no thermal warnings.
See `hessian-translated-team-r1` in the local receipts.

One complete Factor replay per owner uses the same inputs and
curve starts through the paced ECM budget loop. The hit takes
1.494 s scalar and 0.410 s with four workers, with 1.141 and
1.159 s of CPU. The miss takes 7.999 and 6.788 s wall, with the
ECM phase at 1.733 and 0.575 s. Both misses enter native SIQS
with matching seed, recipe, image and worker count. All four calls
preserve the factor outcomes and paid work. Controller cost is
17.985 wall and 116.417 child CPU seconds. See
`hessian-translated-team-whole-r1` in the local receipts.

### Four-worker Hessian and Suyama on fresh 80-digit p25 inputs

Six disjoint p25 inputs, three per nonzero residue class modulo
three, use the committed `1cca8925` executable. Both native arms
use four workers and their earlier measured curve allowances.
The arithmetic, bounds, quotas and continuation differ across
families. GMP-ECM 7.0.7 uses its automatic continuation.

| Recipe | Wide curves | ECM splits | Total Factor wall | Total Factor CPU |
| --- | ---: | ---: | ---: | ---: |
| GMP-ECM | 8 | 2/6 | 36.955 s | 251.709 s |
| JKL Hessian, four workers | 21 | 1/6 | 39.048 s | 318.255 s |
| Immediate native SIQS | 0 | 0/6 | 43.003 s | 368.120 s |
| Suyama, four workers | 14 | 0/6 | 46.796 s | 382.471 s |

Hessian completes its unique hit in 0.407 s at wide curve 10
and charges 15,686 discarded outer actions and 304,851,076
discarded polynomial units from the same wave. The two GMP-ECM
hits occur on different inputs at wide curves six and seven.
Immediate SIQS leads on the three universal ECM misses. For
each cofactor the native SIQS recipe, image, seed and worker
count agree across arms reaching it. All 24 calls reconstruct
and 48 thermal readings report no warning. Controller cost
is 173.240 wall and 1,327.721 child CPU seconds. These six
inputs compare the named complete policies. See
`hessian-suyama-team-fresh-r1` in the local receipts.

A diagnostic replays the first Hessian miss three times through
the same retained four-worker owner. The clean replay uses
1.679 s wall and 5.679 s CPU. The sampled and heap runs use
5.632 and 7.731 s CPU and preserve all paid work. The four
worker stacks contain 2,751 active step samples and 258
condition-wait samples out of 3,012. The coordinator is waiting
in 723 of 753 samples. F3 continuation accounts for 1,939
active worker samples, including 722 under RNS multiplication,
681 under tree construction and 339 under cubic roots.

Allocator retention is about 26.2 MiB below the lane continuations,
including about 15.8 MiB attributed to polynomial tree construction.
These inclusive sizes overlap GMP and transform allocations.
The compact tree level buffers account for about 9.9 MiB.
Native owners and storage release after close. PyPy retains an
additional 54 KiB across the three batches, with argument buffers
owned by the caller closure. The allocation capture costs about
36% extra CPU on this fixed work. Controller cost is 9.544 wall
and 22.611 child CPU seconds. See `hessian-team-profile-r1`.

### Three and five Hessian waves before native SIQS at 80 digits

The committed `2ef5d5c2` image runs three or five full waves
of four Hessian curves at 80K/130M, wheel 30,030 and block
2,160. The three-wave arm takes the first twelve starts from
the same ordered twenty-curve stream. Six fresh inputs include
four p25 cases, two per nonzero residue modulo three, and one
p20 and one p30 guard. Native SIQS identity agrees wherever
multiple policies reach it for the same input.

| Policy | ECM splits, six inputs | Factor wall, six inputs | Factor CPU, six inputs | Factor wall, p25 inputs |
| --- | ---: | ---: | ---: | ---: |
| Immediate native SIQS | 0/6 | 42.721 s | 375.863 s | 28.619 s |
| Twelve Hessian curves | 0/6 | 44.742 s | 385.330 s | 30.093 s |
| Twenty Hessian curves | 3/6 | 25.470 s | 200.884 s | 16.442 s |

Both p25 splits are in stage two at ranks 14 and 18, one in
each residue class. The p20 guard splits in stage two at rank
14. The five-wave miss costs 0.572–0.888 s in ECM versus
0.331–0.365 s for the three-wave prefix on those same inputs.
Each successful wave charges 15,686 discarded outer actions
and 304,809,166–310,743,758 discarded polynomial units. This
panel supports keeping the longer allowance in a disjoint
comparison with GMP-ECM and the strongest alternative native
recipes. The first receipt stops on a validator shape error
after three valid calls. A revised validator reconstructs those
outputs, carries their charges and measures the other fifteen
cells once. Combined controller cost is 118.617 wall and
967.613 child CPU seconds, with 335,806,464 B peak child RSS.
See `hessian-p25-wave-budget-r1` and `hessian-p25-wave-budget-r2`.

### Mixed Hessian and Suyama waves on fresh 80-digit p25 inputs

Six disjoint p25 inputs, three per nonzero residue modulo three,
use the committed `2ef5d5c2` executable. Both native policies
run four workers and share the first twelve ordered Hessian
curves. The last two waves use either Hessian or ordinary
Suyama. The wide plan stays at 80K/130M, wheel 30,030 and
block 2,160. The mixed policy opens a fresh native owner for
Suyama after closing the Hessian team. GMP-ECM uses eight
serial wide curves at 250K/130M with automatic continuation.

| Policy | ECM splits | Total Factor wall | Total Factor CPU |
| --- | ---: | ---: | ---: |
| Twelve Hessian plus eight Suyama | 3/6 | 21.462 s | 172.451 s |
| Twenty Hessian | 3/6 | 22.453 s | 174.897 s |
| Immediate native SIQS | 0/6 | 40.708 s | 356.638 s |
| Automatic B4a | 0/6 | 45.181 s | 378.233 s |
| GMP-ECM 7.0.7 | 0/6 | 49.163 s | 361.241 s |

Both native policies hit the same stage-two factors at ranks
three, four and five with identical charges. The late family
change adds no splits. On each of the three misses the mixed
ECM phase uses 0.523–0.570 s wall versus 0.548–0.579 s for
twenty Hessian curves. Most of the aggregate wall difference
between native policies is SIQS time on one input. Matching
fallbacks share the same seed, image, recipe and worker count.
Automatic B4a uses its incumbent seed. All 30 calls reconstruct.
Controller cost is 188.260 wall and 1,452.422 child CPU seconds,
peak child RSS 350,912,512 B. All 60 thermal checks report no
recorded warning. See `hessian-suyama-mixed-fresh-r1`.

### Shared affine doubles in Dickson seed setup

Each Dickson seed needs ten scalar products of the same point.
A lazy table extends the positive powers only when the current
scalar reaches them. This preserves the order of factor checks
and reuses successful doubles across signed scalar products.

The isolated candidate runs twice per arm on each of two moduli
per width, with matching six-curve streams. CPU falls about
3–4% at 60 digits, 2% at 80 and 1% at 100. Affine points,
settled attempts and outer actions agree. Across six curves
the continuation saves 110,016, 122,904 and 123,552 F3 work
units, respectively. Each delta corresponds to the charge for
omitted affine doubles.

Existing C UBSan checks and six independent affine and polynomial
oracles pass. A seed that doubles into two-torsion modulo 101
still reports a factor of 101 at the same label. Controller cost
is 25.712 wall and 24.659 child CPU seconds. See
`f3-cubic-seed-powers-r1` in the local receipts.

### Inverse butterfly signs and direct residue decoding

Two isolated candidates use the `2ef5d5c2` control behind the
same checked Hessian source. Each uses two balanced moduli at
60, 80 and 100 digits, with two six-curve batches per arm and
modulus. Factor outcomes, terminal stage-one points, action
charges and polynomial work agree across all 24 batches per
comparison. Six affine and F3 oracle starts pass in each build.

Folding the mirrored twiddle's negative sign into the butterfly
sums passes 13,608 independent short inverse-transform checks
under UBSan, including radix two and fused radix four. Per-modulus
mean complete-batch CPU ranges from 1.13% lower to 0.57% higher.
Applying Montgomery reduction directly to the low input words
avoids forming a product with one. It passes the native UBSan
suite and gives mean CPU differences from 0.28% lower to 0.22%
higher. Both comparisons leave the original arithmetic as the
control. Controller costs are 23.952 wall and 22.918 child CPU
seconds, then 23.673 wall and 22.590 child CPU seconds. See the
local `f3-inverse-twiddle-sign-r1` and `cubic-direct-residue-decode-r1`
receipts.

### Integrated ARM64 products for affine Dickson roots

The four-worker Hessian profile places 339 of 2,751 active
lane samples under cubic root generation. Affine point products
and squares can reuse the existing integrated four-, five- and
six-limb kernels when the modulus has four bits of headroom.
The affine formulas canonicalize each product before ordinary
additions, subtractions and zero tests.

An isolated prototype on `2ef5d5c2` compares two balanced
moduli per width, two interleaved six-curve batches per arm.
Mean complete-batch CPU is 2.0–2.1% lower at 60 digits,
2.8–2.9% lower at 80, and 1.3–1.6% lower at 100. All 24
outcomes, terminal stage-one points and paid work counts
agree. Six independent affine and F3 oracle starts and the
native UBSan arithmetic checks pass. A five-limb version of
the seed recovery fixture exercises factor 101 before the
ready boundary. Controller cost is 23.471 wall and 22.404
child CPU seconds. See `cubic-canonical-arm64-r1`.

Two clean four-worker replays on each committed build repeat
a fixed 20-curve miss three times. Both builds settle 60
curves, 470,580 outer actions and 9,144,263,658 polynomial
units per replay. Baseline wall is 1.256–1.278 s and CPU is
4.899–5.008 s. Current wall is 1.234–1.240 s and CPU is
4.818–4.825 s. The separate sample and heap runs charge
4.951 and 7.064 CPU seconds on the same work. The profile
includes 1,711 active samples across all four lanes, with
1,200 in F3, 473 in RNS, 433 in tree construction and 129 in
cubic roots. The affine kernel is present in 62 samples.
The coordinator also waits for observer input after the job.

Lane continuations retain about 26.2 MiB, including about
9.9 MiB of compact tree buffers. Allocation attribution is
inclusive. Native owners release on close. PyPy's retained
heap increases by about 54 KiB during the replay. The CFFI
input buffers remain reachable from the diagnostic caller.
Controller cost is 13.395 wall and 35.673 child CPU seconds.
See `cubic-arm64-team-profile-r1`.

### Retaining the Dickson doubling ladder across blocks

The candidate keeps one initialized affine curve and its binary
doubling ladder per F3 owner. The same stage-one point seeds
the baby and giant blocks. Beginning a new curve invalidates
the stored chart and retrying a cancelled root block restores the
previously completed ladder prefix. The first test fixture
cancelled before the first seeding operation, so its claimed
check of incurred work could not pass. A revised injection
after the first scalar product checks exact retry output and
work, alongside new-curve invalidation and allocation failure.

The native arithmetic suite passes under UBSan. Six independent
shallow starts match affine stage one and the checked F3
remainder. On 24 complete six-curve scalar Hessian batches
at 60, 80 and 100 digits, outcomes, terminal affine coordinates
and outer actions agree. The candidate avoids 10,656 F3 work
units per batch at 60 digits and 11,952 at 80 and 100 digits.
CPU falls by 0.24–0.33% at 80 and 100 digits. One 60-digit
control launch is slow and the other modulus is within 0.15%.
The retained doubling table adds at least 32 KiB per owner.
The measured gain keeps the change experimental. Combined
controller cost is 26.916 wall and 25.323 child CPU seconds.
See `f3-cubic-cache-screen-r1` and `-r2`.

### Paired forward transforms in the RNS convolution

An isolated `508511e8` variant interleaves the two radix-two
forward transforms so their butterflies share twiddle loads.
The inverse and the radix-four alternative use the original
arithmetic. A sanitizer check compares 1,965,840 raw spectral
coefficients with the independent transforms over all twelve
basis primes and binary lengths through 8,192.

All 24 complete batches agree on paid work and terminal affine
state. Mean CPU drops by 1.5–2.3% on the two 80-digit moduli
and 0.4–0.8% on the two 100-digit moduli. At 60 digits the
ordinary batch timings overlap and one control run is slower.
The six independent affine and F3 oracle starts pass. This
screen supports confirmation on complete calls with a stage-two
hit and a miss. Controller cost is 23.706 wall and 22.454 child
CPU seconds. See `f3-paired-forwards-r1`.

On six disjoint moduli with ordinary Suyama curves, both
images settle the same six curves and charge identical work
in every batch. Per-modulus median CPU changes are about
0.25% lower at 60 digits, 1.4–1.5% lower at 80 digits, and
1.8% lower at 100 digits. The 80-digit four-worker Hessian
replays preserve the stage-two hit, miss, paid work, and
fallback identity. Across three cold pairs each, the hit's
median paired wall ratio is 1.058 and the miss's is 1.007,
with ECM phase ratios 1.072 and 1.000. One cold hit has an
extended wall interval. The miss period includes full native
SIQS. Together, the replays leave complete-call performance
unresolved. The first runner compared the fallback fingerprint
against a historical SIQS build. The repaired runner carries
all seven incurred calls forward, verifies the common current
binary, and completes the remaining 29. Combined controller
cost is 65.222 wall and 262.037 child CPU seconds. See
`f3-paired-forwards-complete-r1` and `-r2`.

Retained four-worker replays compare the accepted prefix separately
from work on later curves that was charged and discarded. The
first diagnostic stopped when total speculative work differed.
The revised diagnostic verifies the same hit, rank and accepted
39,215 outer actions and 764,962,036 polynomial units, while
recording all paid and discarded work. After at least 3.1 seconds
of validated warmup per owner, the candidate/control retained
CPU and wall ratios are 1.014/1.005 for the hit and 0.981/0.980
for the miss. The gain in scalar work has no consistent
complete-call counterpart. The paired kernel remains in the
benchmark image. The two retained diagnostics charge 30.690
wall and 108.463 child CPU seconds. See
`f3-paired-forwards-retained-r1` and `-r2`.

### Exact truncated transforms for zero-tail products

An experimental binary truncated transform evaluates only the
needed bit-reversed spectral prefix. The inverse starts with
that prefix and the known zero spatial tail. It recursively
reconstructs the leading spatial coefficients without leaving
the Montgomery domain. Non-wrapping products qualify for the
new path and selected shorter products use it in place of the
mixed-radix period. Wrapped windows and the fused radix-four
codec use the existing inverse. The derivation follows the
truncated-transform technique. [Van der Hoeven's TFT paper](https://www.texmacs.org/joris/issac04/issac04.pdf)

Under UBSan, 811,668 forward and 811,668 inverse coefficients
match the full transform in all 12 RNS fields. The inverse
test includes arbitrary known tails. The complete coefficient
digests match NTL 11.6.0 on 14 shape-and-modulus combinations.
Values below are median CPU milliseconds for 96 products,
including one import and export.

| Shape | 80-digit current / TFT / NTL | 100-digit current / TFT / NTL |
| --- | ---: | ---: |
| Full 513 × 209 | 16.08 / 15.50 / 11.08 | 19.68 / 19.27 / 13.38 |
| Full 1,025 × 1,025 | 62.57 / 50.59 / 35.59 | 75.91 / 61.55 / 42.57 |
| Full 1,025 × 800 | 44.70 / 42.08 / 29.30 | 54.57 / 51.42 / 35.33 |
| 2,881 × 721, coefficients [1,024, 3,584) | 85.00 / 78.14 / 62.99 | 104.76 / 95.91 / 76.42 |
| 2,881 × 721, coefficients [800, 3,072) | 68.16 / 68.15 / 60.71 | 84.02 / 84.26 / 73.33 |

Six independent shallow checks pass. All 16 complete
six-curve scalar Hessian batches preserve curve settlement,
outer actions and affine state. At B2=130M, three per-modulus
batches use 0.45–0.57% less CPU by the mean of each two
launches. The fourth modulus has one slower control launch.
The experimental selector charges more logical F3 work on
some shapes because it schedules the enclosing binary period.
The product gain supports pricing a deeper continuation.
Controller cost is 30.246 wall and 27.317 child CPU seconds
with peak child RSS 153,698,304 B. See `f3-rns-tft-screen-r1`.

The exact prototype is also replayed through two deeper scalar
batches and three four-worker Factor fixtures with two pairs per
case. The scalar 80- and 100-digit schedules use B2=400M and
B2=800M. Accepted curves, factors, affine exports where available
and outer work agree. Whole-call pairs preserve both stage-two hits,
the miss and the actual native SIQS fallback. The 100-digit stage-two
split at rank 36 uses candidate/control CPU ratios 0.997 and 0.984,
with wall ratios 1.000 and 0.983. The 80-digit stage-two hit's wall
ratios are 1.715 and 0.998, with CPU ratios 1.033 and 1.004. Its first
candidate launch has extra elapsed time during the ECM phase. The
scalar 80-digit CPU ratios are 1.039 and 0.988. The scalar 100-digit
ratios are 1.000 and 0.993. Overall complete evidence supports keeping
the current transform selection. Controller charges are 66.835 wall
and 263.806 child CPU seconds. See `f3-rns-tft-complete-r1`.

### Fixed-limb CRT accumulation

Both prototypes accumulate the per-prime CRT terms in fixed-size
limb buffers. They reduce once per output and add the quotient
correction as a nonnegative residue. One variant uses GMP's limb
division. The other stores the CRT coefficients in Montgomery form.
The sum for each output is below N times the Montgomery radix,
allowing one reduction and at most one final subtraction.

Each native UBSan variant passes 8,192 GMP checks covering limb
boundaries and carry cases. Twelve independent affine and remainder
replays pass. The complete coefficient digests match pinned NTL
across all 14 product shapes and modulus pairs. The Montgomery
variant cuts CPU on the 1,025-by-1,025 product from 62.37 to 57.05 ms
at 80 digits and from 75.48 to 70.96 ms at 100 digits per 96 products.
It cuts CPU on the 80-digit 2,881-by-721 cyclic window from 68.10 to
62.62 ms. The GMP division variant takes 59.41, 72.52 and 65.68 ms
on those three batches.

All 24 six-curve scalar Hessian batches agree on terminal values
and paid work. Median CPU improvements with the Montgomery
variant are 3.48–5.20% on the two 80-digit inputs and 1.26–1.57% on
the two 100-digit inputs. The GMP division variant gains 1.59–4.24%
and 0.91–0.99% on those inputs. Controller cost is 42.108 wall and
38.412 child CPU seconds, with peak child RSS 153,321,472 B. See
`f3-rns-limb-crt-screen-r1`.

The Montgomery variant goes through the same cold boundaries
as the TFT and two fresh deep scalar fixtures. All 20 results
agree in accepted polynomial and outer work, published
prefixes, and native SIQS fallback where used. On the 100-digit
four-worker stage-two hit, wall ratios are 0.950 and 0.976,
with CPU ratios 0.975 and 0.988. On the 80-digit four-worker
miss, whole wall ratios are 0.965 and 0.984, and the ECM phase
uses 0.874 and 0.979 of the control's time. The 80-digit hit
again has one slow first candidate launch, followed by a
faster repeat. Both replays on that hit charge the same
speculative polynomial work across arms. Controller cost
is 66.284 wall and 259.465 child CPU seconds. See
`f3-rns-limb-crt-complete-r1`.

A cold-launch control relinks the adapter against the unchanged control
library. Its first complete call on the same 80-digit hit takes 0.628 s
with 0.551 s in ECM. Later calls with that adapter take 0.314–0.323 s.
The existing control and candidate start at 0.310 and 0.310 s. The
slow-first-call pattern reproduces on unchanged arithmetic. The exact
source of the first-launch delay remains unmeasured. See
`f3-rns-cold-hit-timeline-r1`.

Commit `9d0fc474` packages the fixed-limb Montgomery variant as the
explicit `rns-montgomery-crt` codec. The committed-only package passes
the full 2,160-test suite with 41 optional skips, native UBSan
arithmetic, lint, 328 benchmark imports and the packaged prefix and
native-SIQS handoff checks. A separate packaged test cancels the new
codec mid-continuation. Its saved checkpoint rejects ordinary RNS and
resumes to the same outcome as a fresh run. See `qa-9d0fc474-full-r2`.

An interleaved comparison selects the two codecs in the same
committed image. Each fresh balanced 60/80/100-digit input uses
eight scalar starts at 80K/13M, 250K/130M and 500K/400M,
respectively. The explicit fixed-limb mode uses 0.26–0.35%,
1.15–1.64% and 2.25–2.45% less CPU in the two pairs at each
width. On the repeated four-worker 100-digit p30 call at
1M/800M, the same factor settles at curve 36. Whole wall is
5.535 to 5.235 s and 5.591 to 5.574 s across the two pairs.
The scalar runs match exact actions and polynomial work. The
deep replays match the accepted polynomial count, hit rank and
complete factorization. All 16 calls validate. Controller cost
is 38.816 wall and 93.816 child CPU seconds, peak RSS
162,185,216 B, with no warning in 32 thermal queries. See
`rns-montgomery-crt-packaged-r1`.

The matching 80-digit four-worker miss profile charges
the same 60 completed curves, 470,580 outer actions and
9,144,263,658 F3 units in each arm. Clean CPU is 4.845 s
with the original CRT and 4.568 s with the candidate.
Among the captured active stacks, 89 control samples
place GMP integer modulus under RNS. None of the candidate
RNS samples shows that path. The capture contains different
amounts of post-run waiting, so raw stacks are not a CPU
ratio. Native stage-two retaining paths show 27.44 MB for
the control and 28.48 MB for the candidate. The new limb
buffer appears as four allocations of about 1.38 MiB in
total. Smaller GMP limb allocations offset some of the
new scratch. Both images release their native stage-two
state on close, with nearly identical PyPy retained deltas
of about 45 KB. Allocation logging adds 45–50% CPU and is
kept separate from clean measurements. Controller cost
is 16.935 wall and 39.728 child CPU seconds. See
`f3-rns-limb-crt-profile-r1`.

### Two-fold projection into the RNS prime fields

The fixed basis uses primes \(p=2^{62}-\delta\) with
\(0<\delta<2^{27}\). The six unsigned radix weights for each
prime sum to less than \(2^{64}\), so the exact projection
dot product fits in 128 bits. Two folds replace each high
part above bit 62 by its product with \(\delta\), leaving a
lazy residue below \(2p\). This replaces the per-limb modular
reductions without changing the NTT or CRT.

The isolated build passes 40,488 integer projection checks
and the reference-native C arithmetic suite under UBSan. All
16 scalar batches agree in outcome and accepted work. Ordinary
RNS gains 0.14–0.24% CPU at 80 digits and 0.34–0.56% at 100.
The 80-digit Montgomery CRT pairs range from a 0.34% gain to a
0.87% loss. At 60 digits the first freshly linked candidate
takes 0.511 s wall versus 0.256 s for control. The reversed
pair costs 0.255 s in both arms. The candidate remains in the
isolated build. Controller cost is 25.741 wall and 24.542 CPU
seconds, peak RSS 152,518,656 B, with no warnings in 32 thermal
queries. See `rns-near-prime-projection-r1`.

### Read-only packed-slot decode

An isolated decoder reduces aligned packed slots using a
read-only GMP view of the input limbs. Partial or unaligned
slots use bounded stack storage, and larger slots keep the
current decoder. The view expires at the end of the reduction.
[GMP integer special functions](https://gmplib.org/manual/Integer-Special-Functions)

The native C arithmetic suite passes under UBSan. All
16 eight-curve batches agree in settled outcomes, accepted
actions and polynomial work. At 80 and 100 digits, the four
RNS CPU ratios are 0.9981, 1.0024, 0.9973 and 0.9989. The
100-digit direct ratios are 0.9990 and 1.0021. At 60 digits,
the first fresh candidate call takes about twice the control
wall. The reversed pair agrees within 0.4% CPU. The result
keeps this variant isolated. The first controller compared
wall-limited dispatch entries as exact work and stopped on
336 versus 337 entries. The repair validates both saved runs
and finishes only the four unstarted direct cells. Combined
charge is 33.212 wall and 31.899 child CPU seconds, peak RSS
152,895,488 B. See `f3-borrowed-slot-decode-r1` and `-r2`.

### Independently generated JKL Hessian charts

A bounded rational search generates 27 curves with distinct
j-invariants. Seven are absent from the author table used in
the earlier benchmarks. Exact verification covers the Hessian
point, its rational translated chart and two independent
good-reduction checks for infinite order. The point enumerator
also agrees with direct enumeration in 84 small cases.

All 27 starts go through the committed native image at each of
60, 80 and 100 digits with the same shallow bounds. All 81
affine stage-one endpoints and F3 remainders agree with the
independent oracle. Controller cost is 1.998 wall and 1.656
child CPU seconds. See `jkl-hessian-independent-oracles-r1`.

For fresh 80-digit moduli, a four-worker ECM screen issues
twenty starts from either catalogue. The 27-curve independent
pool finds five of six p20 factors at 80K/13M and two of six
p25 factors at 80K/130M. The 4,840-curve author pool finds
four and zero respectively. Every one of the 24 cells validates.
Median load and fingerprint wall time is about 27 ms for the
author pool and 0.22 ms for the independent pool. Controller
cost is 15.855 wall and 33.849 child CPU seconds. See
`jkl-hessian-independent-yield-r1`.

On six disjoint p25 inputs using complete Factor calls, both
Hessian pools exhaust their allowances. Their total wall is
48.215 s for the author pool and 48.451 s for the independent
pool. Immediate SIQS takes 45.031 s. GMP-ECM takes 38.026 s
and splits two inputs at wide ranks seven and six. The 24
calls validate the result and the common native-SIQS fallback
where reached. Controller cost is 189.670 wall and 1,458.797
child CPU seconds. The initial p25 yield advantage fails to
repeat at these allowances. See `jkl-hessian-independent-portfolio-r1`.

Six more disjoint 80-digit roots with p20 factors compare both
Hessian catalogues, GMP-ECM and immediate SIQS. Each ECM arm
uses six 200/7,700 prefix starts and up to 20 wide starts at
80K/13M. The Hessian arms use four native workers and cubic
RNS. GMP-ECM uses one worker and its automatic continuation.
There are three roots in each nonzero factor residue class
modulo three.

| Policy | ECM splits | Total Factor wall | Total Factor CPU |
| --- | ---: | ---: | ---: |
| Independent Hessian pool | 5/6 | 9.536 s | 74.657 s |
| GMP-ECM 7.0.7 | 3/6 | 29.693 s | 220.521 s |
| Author Hessian pool | 2/6 | 32.644 s | 273.576 s |
| Immediate native SIQS | 0/6 | 47.334 s | 416.874 s |

The independent pool splits in stage two on wide ranks four,
eight, eight, five and ten. The author pool splits in stages
two and one on ranks 17 and 14. Four policies reconstruct on
every input using the same native SIQS configuration per input
where it is reached. The independent pool's advantage carries
through the complete path on this p20 sample. The comparison
varies catalogue and starting assignments and prices complete
policies with different worker topologies for the two backends.
Across both p20 panels the independent pool splits 10 of 12 and
the author pool six of 12. The fresh p25 panel favors GMP-ECM
at its tested allowance. The p20 controller uses 129.263 wall
and 995.380 child CPU seconds with peak child RSS 333,971,456 B.
See `jkl-hessian-independent-p20-portfolio-r1`.

### Native source for the independent Hessian catalogue

A benchmark C source embeds the 27 exact rational charts
with stable row identities. It resolves all denominator
guards inside the existing translated-source callback.
A shared inverse normalizes three chart coordinates and the
team borrows the immutable ordered source until drain.

The native representation agrees with the Python converter
on 459 chart/modulus pairs, including 218 canonical charts,
182 proper factors and 59 saturations. The bridge also rejects
duplicate and out-of-range assignments. Sixteen four-worker
80-digit replays of the independent catalogue agree on
accepted actions, polynomial work and factor rank. On the
eight paired launches, median pre-dispatch CPU falls from
3.04 ms to 0.15 ms. That step moves denominator conversion
into the native lanes. Total batch CPU is 4.115 s for the
Python packet and 4.104 s for the C source, with nearly
identical aggregate wall time. Controller cost is 8.998
wall and 14.001 child CPU seconds. See
`hessian-native-catalogue-screen-r1`.

### Short and diverse independent Hessian allowances at 80 digits

Four fresh 80-digit p20 inputs compare 12 and 20 independent
Hessian starts, plus a mixed arm that keeps the first 12 and
adds up to eight Suyama-11 quotient starts. All three use
the same six cheap prefix curves and the same wide bounds,
80K/13M, with four wide workers. The two shorter Hessian
prefixes use the same ordered first 12 catalogue entries as
the 20-curve arm. Accepted work agrees for shared prefixes
that produce the same result. The receipts account separately
for paid work from later lanes.

| Policy | ECM splits | Total Factor wall | Total Factor CPU |
| --- | ---: | ---: | ---: |
| Twenty independent Hessian | 3/4 | 8.727 s | 71.731 s |
| Twelve independent Hessian | 2/4 | 15.564 s | 133.263 s |
| Twelve Hessian and eight Suyama-11 | 2/4 | 15.761 s | 132.561 s |
| Immediate native SIQS | 0/4 | 28.389 s | 250.399 s |

All three ECM policies split two inputs on wide curve one.
The 20-curve Hessian policy also finds a stage-two split on
wide curve 14 in 0.338 s total. The mixed suffix exhausts
on that input and the remaining miss. All 16 calls validate
and reach the same per-input native SIQS when needed. This
trial prices the last two independent Hessian waves and
supports carrying the 20-curve allowance forward at these
bounds. Controller cost is 75.031 wall and 594.369 child
CPU seconds with peak RSS 326,139,904 B. See
`jkl-hessian-p20-allowance-r1`.

### Matched p20 bounds and GMP-ECM portfolios on the current build

The explicit `786202f8` ARM64 image replays all 20 ordered
independent Hessian starts from ten earlier 80-digit p20
inputs. The 80K/13M control reproduces all eight splits
and both misses. Halving B1 keeps four splits. Halving
B2 keeps seven, including the rank-14 stage-two split.
Halving both bounds keeps four. Both misses stay misses
under all four bounds. The 40-call replay takes 12.904 wall
and 24.557 child CPU seconds. See `p20-hessian-depth-r1`.

Six disjoint 80-digit p20 inputs then use complete Factor
calls. All ECM arms have six shallow starts at 200/7,700
and up to 20 wide starts at B1=80K. Both Hessian arms use
the same ordered charts. Native Suyama and GMP-ECM 7.0.7
use the same ordered sigmas at the same nominal bounds.
Native arms use four lanes with cubic RNS. GMP-ECM uses
four processes for the wide tier and its automatic
continuation. Misses enter the same native SIQS binary,
recipe, worker count and per-input seed.

| Policy | Wide B2 | ECM splits | Complete wall | Complete CPU |
| --- | ---: | ---: | ---: | ---: |
| Independent Hessian | 13M | 6/6 | 1.040 s | 2.336 s |
| Independent Hessian | 6.5M | 6/6 | 1.099 s | 2.483 s |
| GMP-ECM Suyama | 13M | 5/6 | 8.389 s | 57.437 s |
| Native Suyama | 13M | 4/6 | 16.463 s | 121.400 s |
| Immediate native SIQS | — | 0/6 | 39.820 s | 320.374 s |

Both Hessian bounds recover the same six factors. The first
five splits settle at the same ranks. The last moves from
rank 10 to 20 when B2 halves. The baseline remains the
stronger Hessian control on these outcomes. Native Suyama
and GMP-ECM settle four common splits at ranks 10, 1, 5
and 9. Native ECM wall ranges .050–.182 s on those four
inputs, compared with .083–.258 s for GMP-ECM. The reference's
additional rank-15 split avoids an 8.8 s native Suyama
plus SIQS call. All 30 calls reconstruct and complete.
The controller takes 74.993 wall and 511.816 child CPU
seconds with 60 clear thermal readings. Summed child wall
including interpreter startup is 2.567 s for 13M Hessian,
2.647 s for 6.5M Hessian, 9.918 s for GMP-ECM, 18.009 s
for native Suyama and 41.331 s for immediate native SIQS.
See `p20-hessian-depth-factor-r1`.

#### CPU and retained allocation on an 80K/13M Hessian miss

Clean and observed runs replay the same current 20-curve
miss ten times with four lanes. All runs agree in accepted
actions and F3 work. The clean, sampled and malloc-logged
runs use 8.093, 8.505 and 11.388 CPU seconds, respectively.
Of 3,065 active lane samples, 1,893 include translated
PRAC, 1,652 include the five-limb ARM64 product and first
row, and 1,157 include wide continuation. Tree construction
or evaluation appears in 685 samples and NTT in 313. The
stack counts overlap.

The continuation retains 7.75 MB below the workers.
The subproduct tree accounts for 4.50 MB inclusive, with
2.26 MB through compact levels. Shared tables retain
92,160 allocated bytes. The tracked native allocations
release at owner close. Reachable PyPy heap grows by about
53 KB through the retained snapshot. The controller takes
11.608 wall and 31.561 child CPU seconds. See
`p20-direct-profile-r1`.

#### Quadratic stage-two coverage on the extra GMP-ECM split

The independently checked stage-one affine point agrees with
the GMP-ECM trace for the rank-15 Suyama split. At the same
effective reference geometry, automatic and forced quadratic
continuation split the input. Forced linear and cubic
continuations exhaust. Native linear and cubic also exhaust
at 13M and 16M. The point modulo the recovered factor has
prime order 141,826,793. The squared indices 2,966,040
and 23,413 sum to a multiple of that order, so the two
multiples have equal x-coordinates. This explains a split
whose residual prime is above the nominal B2.

An independent quadratic prototype uses primary wheel 4,620,
one signed baby representative per coprime residue, and
an auxiliary stride 13. A wider giant interval covers the
signed baby offsets. Giant lanes omit multiples of 13.
This geometry includes the two verified indices. Exact
affine remainders at 60, 80 and 100 digits check 1,767 root
terms, including one-root blocks with omitted giant slots.
The standalone two-stride quadratic arm finds the expected
factor. A single-stride quadratic control exhausts on the
same point. On the fixed 80-digit miss, median continuation
CPU through owner close is 21.47 ms for the quadratic
two-stride arm, 21.81 ms for square with one stride, and
19.16 ms for the established cubic. The controller takes
10.825 wall and 9.351 child CPU seconds. See
`p20-suyama-reference-gap-r2` and
`f3-quadratic-two-stride-r2`.

The isolated native plan then runs stage one and stage two
through the ordinary Suyama Factor path. On the fixed
GMP-ECM witness, the two-stride quadratic plan splits at
wide rank 15 in 0.250 s complete wall. Cubic and single-stride
quadratic reach the same SIQS fallback and take 7.584 and
8.396 s. The original GMP-ECM policy takes 0.368 s on that
input.

A separate eight-input ECM-only panel repeats the same
20 ordered sigma assignments with four workers per arm,
B1=80K and nominal B2=13M.

| Continuation | ECM splits | Median miss wall | Median miss CPU |
| --- | ---: | ---: | ---: |
| Current native cubic | 5/8 | 0.196 s | 0.721 s |
| Quadratic trial, cubic control | 5/8 | 0.190 s | 0.718 s |
| Native quadratic, one stride | 4/8 | 0.211 s | 0.794 s |
| Native quadratic, two strides | 4/8 | 0.204 s | 0.775 s |
| GMP-ECM automatic | 4/8 | 0.340 s | 1.319 s |

The four common splits settle at ranks 13, 3, 3 and 12.
Native cubic also finds a rank-17 stage-two split. Both
cubic images agree in outcome and accepted work. All 40
wide-tier calls and all three complete calls settle. The
proof supports complementary coverage on individual starts.
Cubic remains the control for the fresh policy comparison.
The controller takes 34.409 wall and 163.538 child CPU
seconds with 86 clear thermal readings. See
`f3-quadratic-curves-r1`.

#### Reusing stage one for both continuations

An isolated native plan runs cubic stage two at 80K/13M,
then starts the two-stride quadratic pass after a cubic
miss. It reuses the stage-one point and the lane's
polynomial owner. On the retained quadratic hit, the
stage-one-only run pays 7,840 outer actions. Cubic pays
7,843 and quadratic 7,846. The combined run pays 7,849,
with exactly the sum of both polynomial work counters.
Cancellation inside the second pass publishes the unretired
curve and its paid actions. Resuming replays that curve,
recovers the same factor and charges the prior work. The
cubic-only plan rejects the combined checkpoint.

| Fixed Suyama input | Single pass and SIQS | Combined, complete Factor |
| --- | ---: | ---: |
| Quadratic-only stage-two hit at rank 15 | 7.538 s with cubic | 0.301 s |
| Cubic-only stage-two hit at rank 17 | 7.707 s with quadratic | 0.358 s |

Twelve fresh p20 roots, six each at 70 and 80 digits, use
20 ordered Suyama starts per policy with four workers
and the same nominal bounds. All four arms split all six
70-digit roots and the same three 80-digit roots.

| Continuation | 70-digit total ECM wall | 80-digit total ECM wall | 80-digit median miss CPU |
| --- | ---: | ---: | ---: |
| Current native cubic | 0.445 s | 0.763 s | 0.688 s |
| Native quadratic, two strides | 0.555 s | 0.820 s | 0.747 s |
| Combined native | 0.635 s | 1.141 s | 1.059 s |
| GMP-ECM automatic | 0.759 s | 1.384 s | 1.260 s |

GMP-ECM reaches one shared factor a curve earlier. Native
policies agree on all fresh factor ranks. The combined
candidate buys additional known coverage at higher miss
cost and remains isolated. The first controller compared
resumed cumulative actions with a fresh call's actions.
A later verifier used cubic geometry for one quadratic
cell. The recorded cell validates with its actual geometry
and the continuation runs only the unstarted cells. All 48
wide calls and four complete calls settle. The three
controllers take 37.434 wall and 168.981 child CPU seconds.
See `f3-cubic-quadratic-r1/r2/r3`.

On one fresh shared 80-digit miss repeated ten times per
capture, clean cubic and combined CPU are 6.793 and 11.105 s.
Sampling raises CPU by 0.9% and 2.5%. Malloc logging
raises it by 41.8% and 61.0%. Continuation appears on 47%
and 67% of active lane samples. Packed products and tree
work grow as a share. Retained native continuation bytes
rise from 7.75 MB to 9.23 MB, with packed-slot capacity
rising from 0.81 MB to 1.57 MB. These heap attributions are
inclusive. Both owners release tracked allocations on close.
The paired diagnostic uses 23.607 wall and 69.894 child CPU
seconds. See `p20-cubic-quadratic-profile-r1`.

#### Bounding the quadratic followup

A second isolated plan keeps cubic at 13M and halves the
quadratic bound twice to 3.25M. It retains both fixed
stage-two splits. Their ranks stay 15 and 17. CPU falls
from 0.933 to 0.871 s and from 1.066 to 0.889 s in the
two complete-call pairs. The first shortened call has a
long first-launch wall outlier of 0.696 s against 0.306 s
at the full bound. The other pair favors the short pass
at 0.296 s against 0.341 s.

On 12 further independent 80-digit p20 roots, all native
policies and GMP-ECM split the same ten roots. GMP-ECM
settles one of them at rank 8 versus rank 13 in the native
arms. Median paid CPU on the two shared misses is 0.693 s
for cubic, 0.857 s with the short followup, 1.145 s with
the full followup and 1.243 s for GMP-ECM. The two-pass
schedule buys no extra split across either fresh panel.
The current cubic policy remains the control. All 48
wide calls and four fixed whole calls settle. The
controller uses 21.593 wall and 37.811 child CPU seconds.
See `f3-cubic-short-quadratic-r1`.

#### Exact NTT trial for the quadratic product sizes

On the shared full miss, a bounded recorder counts 60
instances each of three quadratic packed-product shapes.
The full 480-by-444 product, low 443 terms of 443-by-443,
and low 480 terms of 443-by-481 all fit an exact 1,024-term
transform with the existing padding limit. The recorder
keeps the same outcomes and work and adds about 9% CPU
relative to the two clean runs. See
`p20-quadratic-shape-r1`.

A broad rule for wide coefficients and two operands of at
least 384 terms lowers combined median miss CPU from
1.067 to 1.026 s, while cubic rises from 0.685 to 0.711 s.
The narrower rule applies only to quadratic windows with
440–481 terms per operand and keeps the existing exact
wrap and padding checks. Each rule passes an independent
3,294-coefficient convolution oracle and sixteen clean
batch calls with identical outcomes and outer actions.
F3 work counters reflect the chosen kernel.

With the narrow rule median combined CPU falls from 1.086
to 1.060 s. Cubic remains at about 0.685 s in both builds.
This supports the narrow rule as a candidate for quadratic
pricing. Both versions stay isolated. The two native
controllers use 9.818 and 9.564 wall seconds and 18.848
and 18.968 child CPU seconds. See
`p20-quadratic-ntt-r1/r2`.

#### Earlier GMP-ECM splits and a second cubic geometry

Two 80-digit p20 inputs with matched Suyama starts settle
at wide ranks 1 and 8 in GMP-ECM, versus 2 and 13 in the
established native cubic. An independent stage-one ladder
agrees with the reference affine state on both earlier
starts. The first factor occurs with reference quadratic
and cubic continuation. Its quadratic collision uses
giant index 13,102,320 and baby index 22,087. The second
factor occurs even with forced linear continuation using
14,146,440 and 46,813. Their sum is the residual prime
point order 14,193,253. GMP-ECM rounds the continuation to
six full blocks, reaching giant index 15,393,840 at nominal
B2=13M. The reference linear control misses the first
factor. The native cubic and square geometries tried before
this replay miss both earlier starts. The first verifier
passed a signed scalar to a nonnegative x-only ladder.
The corrected verifier uses its absolute value and reuses
the settled native and reference observations. The two
controllers charge 3.954 wall and 3.856 child CPU seconds.
See `p20-suyama-rank-gap-r1/r2`.

At the same nominal 80K/13M bounds, a separate native cubic
image uses wheel 4,620 and auxiliary stride 13. The centered
baby representatives give collisions at giant/baby
859,320/16,991 and 2,966,040/5,239. Both fixed starts recover
the validated factor in stage two. Independent affine
remainders cover 2,937 root terms across 60-, 80- and
100-digit controls.

Six fresh 80-digit p20 roots use four workers and the same
20 ordered starts per arm. All three arms split the same
three roots at identical ranks. The established cubic,
two-stride cubic and GMP-ECM take 1.018, 1.140 and 1.941 s
total ECM wall. Median CPU on the three shared misses is
0.699, 0.792 and 1.278 s. This geometry changes both the
wheel and the auxiliary stride. It recovers both known
earlier starts, while the fresh panel shows unchanged
yield and a higher miss cost than the current cubic.
The alternate image remains isolated. The pilot charges
14.923 wall and 23.934 child CPU seconds. All 52 thermal
queries are clear. See `f3-cubic-two-stride-r1`.

### Deeper Hessian and Edwards suffixes at 80 digits

Sixteen independently drawn 80-digit roots cover eight p20
and eight p25 factors, balanced across the two nonzero
residues modulo three. The low tier is 80K/13M with wheel
6,930 and block 720. The deep tier is 250K/65M with wheel
30,030 and block 2,160. Native policies use four lanes, raw
ordered chart records and cubic RNS. GMP-ECM 7.0.7 uses
four processes at the stated nominal bounds, with its
automatic continuation and a separate curve stream.

Both two-tier native recipes share 12 low-tier Hessian
starts. The first adds the last eight Hessian rows of the
20-row control at the deep bounds. The other adds eight
mapped EECM 2-by-8 starts at those same deep bounds.
The pure deep policy uses the first 16 Hessian rows.
These calls time the wide ECM stages through drain.

| Wide ECM recipe | p20 splits | p20 median miss wall | p25 splits | p25 median miss wall |
| --- | ---: | ---: | ---: | ---: |
| 20 low Hessian | 4/8 | 0.224 s | 2/8 | 0.217 s |
| 12 low Hessian and 8 deep Hessian | 5/8 | 0.395 s | 2/8 | 0.392 s |
| 12 low Hessian and 8 deep mapped Edwards | 7/8 | 0.353 s | 3/8 | 0.345 s |
| 16 deep Hessian | 6/8 | 0.491 s | 2/8 | 0.511 s |
| GMP-ECM, 20 low for p20 and 16 deep for p25 | 6/8 | 0.314 s | 2/8 | 0.748 s |

The deeper Hessian suffix picks up one p20 factor that the
20 low starts miss. The Edwards suffix picks up three such
p20 splits and a p25 split. The deeper pure Hessian control
finds a distinct p20 factor. GMP-ECM and the mixed policy
intersect on five p20 roots and one p25 root. All shared
shallow prefixes settle with the same outcomes. All 80 calls
reconstruct and finish within the allocated search. The
controller takes 39.416 wall and 105.221 child CPU seconds.
See `80-hessian-late-depth-r1`.

#### Full Factor calls on disjoint 80-digit roots

Four new p20 and four new p25 semiprimes compare the
same mixed schedule with pure Hessian, GMP-ECM and
immediate native SIQS. All ECM arms share six starts
at 200/7,700. The mixed arm then uses 12 Hessian starts
at 80K/13M and eight mapped Edwards starts at 250K/65M.
The pure Hessian and GMP-ECM comparison schedules use
20 starts at 80K/13M in p20 and 16 at 250K/65M in p25.
The comparison settings are frozen within each stratum.
Four wide workers and the same per-input SIQS fallback
are used throughout.

| Factor size | Policy | ECM splits | Total Factor wall | Total Factor CPU |
| --- | --- | ---: | ---: | ---: |
| p20 | Hessian then mapped Edwards | 4/4 | 1.451 s | 4.366 s |
| p20 | Pure Hessian | 1/4 | 22.447 s | 186.543 s |
| p20 | GMP-ECM 7.0.7 | 1/4 | 23.681 s | 197.117 s |
| p20 | Immediate SIQS | 0/4 | 29.433 s | 256.866 s |
| p25 | Hessian then mapped Edwards | 0/4 | 31.065 s | 258.512 s |
| p25 | Pure Hessian | 1/4 | 24.484 s | 201.443 s |
| p25 | GMP-ECM 7.0.7 | 1/4 | 25.130 s | 201.187 s |
| p25 | Immediate SIQS | 0/4 | 28.387 s | 246.778 s |

The mixed p20 hits come from Edwards rows 24, 19, 9
and 11 at suffix ranks 1, 1, 1 and 4. The first is a
stage-one split and the other three occur in stage two.
Pure Hessian and GMP-ECM hit different p20 inputs.
Their two p25 hits are also distinct. The mixed p25
ECM phases take 0.396–0.465 s and all four calls reach
SIQS. All 32 Factor calls reconstruct and complete with
matching handoff identities on common misses. These
small enriched strata measure policy consequences on
the declared inputs. The controller uses 194.174 wall
and 1,560.519 child CPU seconds. See
`80-hessian-late-depth-factor-r1`.

#### Stage-one and stage-two bounds for the Edwards suffix

All twelve p20 roots from the two preceding panels replay the
same eight mapped Edwards assignments in isolation. The two
one-bound changes hold the deep wheel and block fixed. The
compact policy also reduces the wheel and block to 6,930/720.
Both observed and unvisited suffixes enter this retained replay.

| Edwards suffix | Splits | Total ECM CPU | Median miss CPU |
| --- | ---: | ---: | ---: |
| 250K/65M, deep geometry | 10/12 | 7.679 s | 0.860 s |
| 80K/65M, deep geometry | 10/12 | 5.111 s | 0.544 s |
| 250K/13M, deep geometry | 8/12 | 7.948 s | 0.813 s |
| 80K/13M, compact geometry | 8/12 | 3.570 s | 0.342 s |

All retained hits settle at the original rank. Three of four
full-Factor hits use stage two, and truncating stage two loses
two of those four complete-call hits on replay. The 80K/65M
recipe preserves the ten splits and reduces aggregate CPU
by 33.4% on these retained inputs. All 48 calls settle.
The controller uses 15.267 wall and 30.310 child CPU seconds.
See `80-eecm-suffix-bounds-r1`.

Four further p20 roots compare complete Factor calls at
250K and 80K suffix B1. Both arms keep the same first six
starts, the same low Hessian tier, the same eight Edwards
rows and the same 65M geometry. All four roots complete
with ECM under both bounds. Three splits settle in the
common Hessian prefix. The remaining split moves from
Edwards row 19 at suffix rank 1 to row 23 at rank 4 when
B1 falls. Both splits occur in stage two. Its full call
takes 0.326 s at 250K and 0.290 s at 80K. Aggregate
Factor wall is 0.777 and 0.741 s, respectively. The single
suffix exposure establishes feasibility at the lower
bound with a changed hit rank. The eight settled calls use
3.470 controller wall and 5.515 child CPU seconds. See
`80-eecm-lower-b1-factor-r1`.

#### Edwards bounds and mixed-wave order on fresh 80-digit inputs

Sixteen new 80-digit semiprimes cover eight p20 and eight p25
factors, balanced by their nonzero residues modulo three. Each
runs three independent four-lane native ECM waves on the current
checked executable `1dd49f77`. Twelve independent Hessian starts
use 80K/13M. The same eight mapped EECM 2-by-8 starts run at
80K/65M and 250K/65M with the same cubic wheel and block.
Times include wave setup and cleanup.

| Smaller factor | Hessian splits and CPU | Edwards 80K splits and CPU | Edwards 250K splits and CPU | Splits from either family at each Edwards bound |
| --- | ---: | ---: | ---: | ---: |
| p20 | 5/8, 4.643 s | 5/8, 4.115 s | 5/8, 6.465 s | 7/8 at both bounds |
| p25 | 0/8, 6.613 s | 0/8, 6.159 s | 2/8, 9.421 s | 0/8 at 80K, 2/8 at 250K |

At p20, the lower Edwards bound preserves all five splits at
36.4% lower aggregate CPU. Two splits complement Hessian at both
bounds. At p25, both splits at 250K occur in stage two and disappear
at 80K. The trial uses the deeper bound for all roots to retain
the stage-one coverage required by both witnessed splits.
A component estimate of first-wave order is uncertain in both
small strata. The 48 component calls settle with no resource
stops. Controller cost is 22.976 wall and 47.557 child CPU seconds,
114,229,248 B peak child RSS, and 96 thermal readings with no
warning. The first launcher had an import-path error before
admission. Use `PYTHONPATH=. pypy3 -B` with the local
`80-edwards-wave-order-r1.py probe` runner.

Eight disjoint roots then compare both orders of the same twelve
Hessian starts at 80K/13M and eight mapped Edwards starts at
250K/65M. Both policies share the six-start Suyama prefix. The
GMP-ECM 7.0.7 arm uses the same prefix and twenty ordinary starts
at 80K/13M. The three arms use a single worker in the shallow
prefix, up to four in the later ECM search and the same seeded
ten-worker native SIQS job when ECM exhausts.

| Smaller factor | Policy | ECM splits | Whole Factor wall / CPU |
| --- | --- | ---: | ---: |
| p20 | Hessian first | 3/4 | 11.242 / 80.371 s |
| p20 | Edwards first | 3/4 | 15.649 / 105.017 s |
| p20 | GMP-ECM | 4/4 | 1.114 / 3.160 s |
| p25 | Hessian first | 0/4 | 57.731 / 398.993 s |
| p25 | Edwards first | 0/4 | 58.302 / 398.452 s |
| p25 | GMP-ECM | 0/4 | 58.156 / 400.557 s |

Both native orders split the same three p20 roots. Starting with
the only family that splits helps on one root for each order.
The shared p20 miss accounts for 4.311 s of the 4.408 s aggregate
wall difference despite using the same SIQS recipe, seed and
library. GMP-ECM avoids that handoff with a first-curve stage-two
split. The 95% within-panel interval for the mean savings from
Edwards first spans −3.236 to 0.093 s per p20 root. The p25 misses spend
about two seconds per arm in ECM over all four calls. All 24 calls
complete and reconstruct. The controller charges 210.372 wall and
1,394.383 child CPU seconds, with 333,758,464 B peak child RSS and
48 thermal readings with no warning. See `80-edwards-wave-order-r1.py
whole`.

Two retained p25 witnesses reproduce in an independent prime-field
ladder and the native polynomial image. At the first target,
the stage-one prime 239,489 enables the cubic collision at giant
35,825,790 and baby 8,599. The other target has four collisions,
including giant 14,144,130 and baby 9,487 once B1 reaches 99,349.
Native single-start replays immediately below and at each
threshold go from exhaustion to the exact stage-two factor.
Both retain the 65M ceiling and the original geometry. See
`80-edwards-p25-depth-witness-r1`, which charges 3.782 wall and
3.742 child CPU seconds.

For the extra GMP-ECM p20 split, the independent ladder agrees
with the exported stage-one x-coordinate modulo the proper
factor. Replaying that same Suyama start at 80K/13M finds the
same factor in both native linear and native cubic continuation.
The cubic collision uses giant 12,813,570 and baby 1,279.
The two mixed arms assigned different starts in that tier.
This witness supports testing a small ordinary Suyama prefix
alongside the specialized families at a matched numerical cost.
See `80-edwards-order-reference-witness-r1`.

#### Ordinary Suyama starts inside the first mixed wave

Twenty independent 80-digit semiprimes, ten each at p20 and
p25, price the committed `1dd49f77` four-lane chart owner.
The baseline has twelve Hessian starts at 80K/13M, then eight
mapped Edwards starts at 250K/65M. The equal-count arms replace
the last four Hessian starts with four ordinary Suyama starts.
They place those starts before or after the retained eight Hessian
starts. The extra-start arm places the same Suyama starts before all
twelve Hessian starts. Each first wave uses one ordered C packet.
The pure Edwards wave runs independently for each root, including
first-wave hits. The projected CPU totals include it only if the
respective first wave exhausts.

| First wave | p20 combined splits / projected ECM CPU | p25 combined splits / projected ECM CPU |
| --- | ---: | ---: |
| 12 Hessian | 9/10 / 13.663 s | 1/10 / 20.968 s |
| 4 Suyama, 8 Hessian | 7/10 / 15.508 s | 1/10 / 20.164 s |
| 8 Hessian, 4 Suyama | 7/10 / 15.332 s | 1/10 / 20.121 s |
| 4 Suyama, 12 Hessian | 9/10 / 15.025 s | 1/10 / 22.796 s |

Replacing Hessian loses two p20 stage-two splits on Hessian
ranks 10 and 11. Adding Suyama preserves those splits and adds
no new ones. One Suyama start recovers a factor also found
by Hessian at rank one. The retained GMP-ECM witness
splits on ordinary start one through the mixed packet; its
Hessian control exhausts. The fresh outcomes leave the
original mix as the tested control. The new candidates did not
qualify for a whole-call race under the frozen selection rule.
All 102 waves settle with exact validation. The controller takes
50.730 wall and 108.270 child CPU seconds with 109,871,104 B
peak child RSS and 204 thermal readings with no warning. See
`80-suyama-mixed-prefix-r1.py probe`.

#### Edwards continuation at B2=50 million

An independent Montgomery ladder and cubic projection enumerate
the actual stage-two collisions for 21 ordered Edwards witnesses
from four retained cohorts at 80 digits. All use B1=250K,
B2=65M, wheel 30,030 and block 2,160. Eighteen splits have a
20-digit smaller factor and three have a 25-digit factor. The
largest first-collision ceiling is 49,804,755, on a p20 input.
Keeping the exact starts and rounding up to B2=50M preserves
every native factor, rank and stage.

On eight paired retained misses, 50M reduces charged polynomial
work from 7.898 to 7.005 billion units. Complete ECM CPU changes
from 10.196 to 9.950 s, with wall from 3.030 to 2.956 s. The
controllers include independent arithmetic and worker drain.
The evidence charges 38.215 wall and 64.869 child CPU seconds,
108,773,376 B peak child RSS, and 116 thermal readings with no
warning. See `80-edwards-continuation-depth-r1`.

On 32 disjoint roots, the same twelve Hessian starts split
seven of 16 p20 roots and one of 16 p25 roots. Each of the
24 Hessian misses runs both Edwards ceilings at the same B1,
geometry, workers and ordered charts. Both ceilings settle
three of nine p20 and two of fifteen p25 Edwards searches with
the same factors, ranks and stages. Across 19 shared misses,
CPU is 23.613 s at 65M and 22.950 s at 50M, with wall of
6.996 and 6.805 s. Mean paired CPU saving is 34.9 ms per
miss (descriptive 95% input bootstrap interval 5.1–60.6 ms).
The controller charges 42.950 wall and 94.374 child CPU
seconds with 110,526,464 B peak child RSS and 160 thermal
readings with no warning. See
`80-edwards-continuation-depth-fresh-r1`.

Three roots replay through complete Factor with six common shallow
starts, twelve 80K/13M Hessian starts and the two measured
Edwards ceilings. A fixed seed chooses one shared Edwards hit
overall and one shared miss per factor stratum. All six calls finish and
reconstruct. Both hit arms stop on Edwards curve two in stage two.
Both misses enter the same ten-worker native SIQS recipe, image,
and seed as their counterparts. Aggregate whole wall/CPU is
33.125/224.614 s at 65M and 32.418/222.901 s at 50M. The
respective ECM portions are 1.321 and 1.109 wall seconds. These
three conditional pairs check the complete path, with scope for
further yield and whole-cost confirmation. The controller uses
67.498 wall and 449.365 child CPU seconds, 313,999,360 B peak
child RSS, and 12 thermal readings with no warning. See
`80-edwards-continuation-depth-whole-r1`.

##### CPU and retained storage in the Edwards wave

Six repeated eight-curve p25 misses at each ceiling preserve the
exact action and polynomial charges across clean, sampled and
heap-observed calls. At 50M, 1,799 of 2,844 lane samples include
stage-one PRAC. The five-limb product appears in 1,246 of those
PRAC samples and in a further 29 continuation samples.
Continuation appears on 968 samples, including 464 tree
evaluation and 381 exact transform samples, with overlapping
paths. The main thread waits on a condition in 692 of 711
samples. At 65M the corresponding stage-one, continuation
and full lane counts are 1,642, 1,157 and 2,864.

| Ceiling | Clean CPU | Sampled CPU | Heap-observed CPU | Retained native continuation |
| --- | ---: | ---: | ---: | ---: |
| 65M | 5.061 s | 8.230 s | 10.149 s | 22.508 MB |
| 50M | 8.470 s | 9.540 s | 9.156 s | 21.040 MB |

Work is fixed within each ceiling. CPU also drifts across the
six waves in some sessions. The observations localize work and
storage. Use the earlier interleaved clean comparison to price
the ceiling. At 50M the live tree path accounts for 14.43 MB
and the RNS window and binding paths for 4.52 MB, inclusively.
GMP reallocations retain 8.16 MB across several of those paths.
The plan retains 557 KB throughout the run. All tracked plan,
team and continuation memory releases on close. The reachable
PyPy heap grows by 36.5 KB after work and the CFFI CData count
falls from 42 to 22 at close. The full malloc-event export
hits its 64 MiB file cap after the worker's computation.
Live snapshots and CPU profiles complete independently.
Controller cost is 24.744 wall and 62.247 child CPU seconds,
with 417,759,232 B peak child RSS and 14 clear thermal
readings. See `80-edwards-continuation-profile-r1`.

##### Five-limb PRAC with separate carry chains

Two generated ARM64 variants add each Montgomery row as its
low and shifted-high word vectors. The nonnegative partial
sums fit six accumulator words under the incumbent N < R/16
and operand-range contract. The five-limb routine reloads
the inverse once per correction row to leave enough registers
for the products. The unrolled variant avoids the loop's
address and branch dependencies. The independent GMP oracle
under UBSan checks 69,120 raw, canonical and aliasing cases,
including 23,040 at the changed width. At 263, 264 and 265
bits, median candidate/control dependent-chain ratios are
0.865–0.873 for the unrolled version and 0.870–0.873 for the
loop. All 108 timing cells settle with matching residues.
See `prac-vector-row5-kernel-r1`, which uses 2.754 wall and
1.608 child CPU seconds with 216 clear thermal readings.

The unrolled candidate then runs the complete 250K/50M
Edwards wave on six retained misses and two retained
stage-two splits. Each sample runs twice in counterbalanced
order against the installed image and an unchanged rebuild.
The unchanged rebuild has the installed image's exact hash.
The candidate changes only the ARM64 product reached by the
polynomial PRAC point code. All 48 waves preserve the factor,
stage, rank and both accepted work counts.

| Image | Wall on 12 miss replays | CPU on 12 miss replays |
| --- | ---: | ---: |
| Installed | 6.461 s | 20.056 s |
| Unchanged rebuild | 6.621 s | 20.227 s |
| Unrolled candidate | 5.832 s | 17.652 s |

CPU improves on all twelve paired miss replays versus the
rebuild, with a median ratio of 0.860 and a range of
0.789–0.941. These are fixed-wave comparisons. The controller
uses 42.995 wall and 86.212 child CPU seconds with 96 clear
thermal readings. See `prac-vector-row5-edwards-r1`.

An end-to-end replay selects two stage-two hits and two misses
outside that eight-input arithmetic panel. All eight calls
complete with matching accepted ECM work and matching factors,
ranks and seeded SIQS handoffs. The installed and candidate
totals are 35.137/236.222 and 34.603/233.190 wall/CPU seconds.
Their ECM portions take 1.786 and 1.738 wall seconds. The
candidate reduces the CPU charge on all four pairs. The p25
hit initially takes 0.618 versus 0.323 wall seconds despite
using 0.917 versus 0.978 CPU seconds.

Four more counterbalanced pairs on each original hit preserve
all outcomes and paid search work. Candidate/installed median
whole-wall ratios are 0.935 for p25 and 0.907 for p20.
The longest p25 candidate/control ratio in these replays is
0.961. The corresponding median CPU ratios are 0.891 and
0.885. The initial elapsed delay does not repeat in this
small fixed-hit panel. The two whole-call controllers charge
73.106/472.673 and 13.041/26.976 wall/child CPU seconds, with
48 clear thermal readings. The arithmetic remains in an
isolated image. See `prac-vector-row5-edwards-whole-r1` and
`prac-vector-row5-edwards-hit-followup-r1`.

##### Checked five-limb polynomial image

Commit `e415de1f` packages the measured unrolled instructions with
`--prac-arm64 --polynomial --vector-row5`. The owner binds the new
library hash on resume. The executor selects that image only for
explicit polynomial tiers when `vector_row5=True`. The exact
factor, rank and paid prefix survive scalar execution, team
cancellation and resume. Native Edwards setup also composes with
the alternate kernel under a separate checked image.

The committed-only check retains 36 previous asset hashes
and adds six library, manifest and binding files. Generated
instructions, the 69,120-case GMP oracle and the native
arithmetic fixture pass under the focused checks. All 30
focused tests, lint and 329 ordinary benchmark imports pass.
The full suite runs 2,284 tests with 41 optional skips and
verifies all 42 assets. Focused and full checks charge
23.659/21.157 and 438.357/754.288 controller wall/child CPU
seconds. See `qa-five-limb-vector-e415de1f-r1-focused` and
`qa-five-limb-vector-e415de1f-r1-full`.

The two hits and two misses from the isolated whole-call
trial also replay through the packaged executor and native
Edwards setup. All eight calls preserve the exact factors,
ranks, accepted ECM work and selected SIQS jobs. Elapsed
times for the two hits are 0.317/0.311 s with the standard
image and 0.287/0.290 s with the five-limb image. Across all
four calls, whole wall/CPU is 31.449/220.470 versus
34.376/233.213 s. ECM wall is 1.325 versus 1.318 s.
On the p25 miss, seeded SIQS takes 15.138 versus 17.730 s
and collects 570,072 versus 570,209 polynomials. The mixed
whole-cost result leaves portfolio selection open. The
controller uses 68.124 wall and 455.887 child CPU seconds,
with 16 clear thermal readings. See
`packaged-five-limb-edwards-whole-r1`.

With the same native Edwards source on both sides, two
interleaved pairs per input replay the six earlier misses
and two split guards as complete ECM waves. Both images
preserve the factors, ranks and accepted charges. Across
the 12 miss pairs, CPU is 13.711 versus 12.698 s, a 7.4%
saving with the five-limb image. It uses less CPU on 11
pairs and the median ratio is 0.895. Wall is 3.616 versus
3.405 s. The controller uses 13.869 wall and 36.423 child
CPU seconds, with 64 clear thermal readings. See
`packaged-five-limb-edwards-wave-r1`.

#### Edwards depth and breadth after the Hessian prefix

The checked five-limb image with native Edwards setup prices
four allowances at B2=50M. Each of 32 disjoint inputs has
six shallow starts followed by the same twelve 80K/13M
Hessian starts. Six p20 inputs settle in that common work.
Ten p20 and sixteen p25 admissions then compare the four
ordered suffixes. The deep waves use B1=250K and the cheap
waves use B1=80K. The extra-front option keeps all eight
deep assignments and draws four different cheap starts.

| Ordered suffix | p20 hits of 10 | p25 hits of 16 | CPU on 19 common misses |
| --- | ---: | ---: | ---: |
| Eight deep | 6 | 1 | 20.870 s |
| Four deep, four cheap | 6 | 1 | 17.049 s |
| Four deep, eight cheap | 6 | 1 | 23.739 s |
| Four cheap, eight deep | 6 | 1 | 28.136 s |

The four options split the same seven inputs. Changing
the final four starts to 80K saves 18.3% CPU on the fresh
shared misses. Its separate retained guard loses three of ten
known late splits, one p20 at rank six and two p25 at ranks
seven and eight. The unchanged numerical control had
previously reproduced all ten at B2=50M. The two 12-start
policies spend more CPU on the common misses and add no
fresh splits. The cells validate exact factors, selected
owners and ordered work limits. See
`80-edwards-allocation-race-r1`. The controller spends 75.807
wall and 172.261 child CPU seconds, with 292 clear thermal readings.

##### Moderate depth on the first four starts

The reverse comparison uses B1=125K for the first four
Edwards starts, then 250K for the same last four at B2=50M.
It preserves all 26 retained splits. On 32 disjoint roots,
eight p20 and fifteen p25 cases reach the suffix. Eight
250K starts split five of the p20 cases and one p25.
The moderate-first schedule preserves four p20 splits and
the p25 split. It also moves one shared p20 split from
rank one to two. On 17 common misses, CPU is 17.716 versus
15.772 s and wall is 4.691 versus 4.370 s. The controller
uses 47.541 wall and 98.553 child CPU seconds, with 208
clear thermal readings. See `80-edwards-early-depth-r1`.

Four outcome-scoped replays use the same explicit Factor
executor and native SIQS jobs. All eight calls finish and
reconstruct. The fresh rank-two split takes 0.382 s with
uniform 250K and 17.389 s with the cheaper first wave,
which spends 16.900 s in SIQS. The two shared misses
take 26.110 versus 28.367 s with substantial SIQS
variation. The shared hit takes 0.530 versus 0.496 s.
This comparison retains the full-depth control. The
first launch exits before ECM in an older checkout
whose executor lacks the five-limb flag. It charges
0.304 wall and 0.281 child CPU seconds. The corrected
runner binds the verified checkout and uses the same
frozen panel. See `80-edwards-early-depth-factor-r1`
and `-r2`. The completed run charges 76.344 wall and
491.396 child CPU seconds, with 16 clear thermal readings.

On the lost chart, the prime 198,179 extends stage one
enough to reach the independent cubic collision at giant
540,540 and baby 5,219. The packaged owner exhausts on
the same chart at B1=198,178 and returns the exact
stage-two divisor at B1=198,179, with B2=50M in both
calls. See `80-edwards-early-depth-witness-r1`, which
charges 6.200 wall and 6.182 child CPU seconds.

##### Witness-guided 200K first wave

Rounding the required prime up to B1=200K for the first
four starts and retaining B1=250K for the last four preserves
the known 27 factors, ranks and stages. The wider bound
restores the fresh rank-two split. Both schedules use the
same five-limb image, B2=50M and four workers. On six
retained misses with two counterbalanced pairs each, the
split-depth allowance takes 12.644 versus 13.006 CPU
seconds for the uniform 250K control. Eleven of twelve
pairs use less CPU. Aggregate wall is 3.519 versus
3.457 s. The 200K branch remains a candidate for
independent split-yield measurement. Controller cost is
22.147 wall and 49.605 child CPU seconds, with 102 clear
thermal checks. See `80-edwards-200k-feasibility-r1`.

##### Independent 200K first-wave comparison

On the checked `e415de1f` image, 48 fresh 80-digit
semiprimes share six shallow Suyama starts and twelve
80K/13M Hessian starts. Half have 20-digit smaller factors
and half have 25-digit smaller factors. The 34 that reach
Edwards replay the same eight EECM charts in both
allocations with four workers and B2=50M. Both allocations
return the same eight p20 and two p25 splits at identical
curve ranks and stages.

Across 24 shared misses, reducing B1 from 250K to 200K
on the first four starts lowers total Edwards CPU from
24.990 to 23.946 s. Twenty-two pairs use less CPU.
The mean paired saving is 43.5 ms (95% bootstrap
interval 27.0 to 62.0 ms). Aggregate wall is 6.626
versus 6.613 s, with a mean paired difference of
0.5 ms (−4.0 to 5.6 ms). This prices the Edwards suffix
including native setup and release.
The controller charges 55.363 wall and 116.817 child CPU
seconds, with 110,428,160 B peak child RSS and 232
clear thermal readings. See `80-edwards-200k-fresh-r1`.

A whole Factor replay selects one split and two misses
per size stratum from the component panel. The p25 hit
uses the first Edwards wave and the p20 hit uses the
second. Both recipes finish all six with the same exact
factors. The four misses reach the same seeded ten-worker
native SIQS jobs. Whole wall is 66.475 s at uniform B1
and 66.393 s with the cheaper first wave. Whole CPU is
453.867 and 453.848 s. The largest paired changes are
−0.632 and +0.712 s for the candidate, on SIQS handoffs.
The two policies have similar cost in this panel. Keep
the uniform 250K control. The controller charges
137.408 wall and 912.094 child CPU seconds, with
345,227,264 B peak child RSS and 24 clear thermal
readings. See `80-edwards-200k-factor-r1`.

#### The mixed recipe at 60 digits with p20 factors

Eight fresh 60-digit semiprimes with 20-digit smaller
factors test the 80K/65M Edwards suffix through the
complete Factor call. The smaller primes cover both
nonzero residues modulo three. ECM policies share six
shallow Suyama starts. The native arms share twelve
80K/13M Hessian starts. The pure arm continues with
eight more Hessian starts at those bounds. The mixed arm
uses eight mapped Edwards starts at 80K/65M. GMP-ECM
7.0.7 uses twenty ordinary Suyama starts at 80K/13M and
its automatic continuation. Each wide policy uses four
workers. Shared misses use the same ten-worker native
SIQS image, recipe and per-input seed.

| Policy | ECM splits | Paid Factor wall | Paid Factor CPU |
| --- | ---: | ---: | ---: |
| Immediate native SIQS | 0/8 | 1.654 s | 8.863 s |
| Pure Hessian | 4/8 | 2.224 s | 8.569 s |
| Hessian then mapped Edwards | 5/8 | 2.405 s | 8.646 s |
| GMP-ECM 7.0.7 | 5/8 | 2.522 s | 9.596 s |

All four policies complete every input. Pure Hessian and
the mixed arm share two hits in the twelve-start prefix.
The mixed arm splits three more in its suffix. It shares
three of five total ECM hits with GMP-ECM. The mixed arm
has one more split in total than pure Hessian and spends
0.181 s more in total wall time. Immediate SIQS has the lowest
aggregate wall, including fresh-process totals of 3.534 s
versus 4.162, 4.291 and 4.438 s respectively. The
comparison leaves shorter pretests open at this width.
All 32 calls validate, with no resource stops. The
controller uses 16.911 wall and 43.486 child CPU seconds.
See `60-p20-mixed-family-factor-r1`.

#### One ECM wave at 60 and 70 digits

Eight fresh p20 semiprimes per width cover both nonzero
smaller-prime residues modulo three. Each pretest uses
one wave of four starts at 80K/13M, without a shallow tier.
Hessian and mapped Edwards use four native lanes, cubic
RNS, wheel 6,930 and block 720. GMP-ECM 7.0.7 uses four
processes, ordinary Suyama starts and automatic stage two.
Every call completes. Shared misses use identical native
SIQS recipes, worker counts and seeds per input.

| Policy | 60-digit ECM splits | 60-digit wall / CPU | 70-digit ECM splits | 70-digit wall / CPU |
| --- | ---: | ---: | ---: | ---: |
| Immediate native SIQS | 0/8 | 1.678 / 9.028 s | 0/8 | 7.897 / 63.844 s |
| Hessian | 2/8 | 1.745 / 8.056 s | 2/8 | 6.544 / 49.966 s |
| Mapped Edwards | 1/8 | 1.849 / 8.884 s | 2/8 | 6.475 / 49.388 s |
| GMP-ECM | 2/8 | 1.905 / 8.691 s | 3/8 | 5.599 / 41.159 s |

At 60 digits the Hessian wave has a median 42 ms missed-call
premium and saves 88–101 ms on its two hits. Immediate
SIQS has the lowest aggregate wall and Hessian the lowest
CPU. At 70 digits each ECM policy lowers aggregate wall
and CPU. The native families share one 70-digit hit and
find one distinct hit each. GMP-ECM finds one split both
native families miss and one shared with each family.
All 64 calls reconstruct with no resource stops. The
controller takes 49.138 wall and 253.891 child CPU seconds.
See `p20-single-wave-factor-r1`.

#### Lower-cost first waves at 60 and 70 digits

All arms use the committed `4dadf7b6` execution image.
The pilot takes eight 60-digit and four 70-digit
semiprimes with 20-digit smaller factors, balanced by
nonzero residue modulo three. ECM policies have one
four-curve wave. The low-bound recipes use 25K/13M.
The Hessian control uses 80K/13M. All native waves
use wheel 6,930, block 720, cubic RNS and four lanes.
GMP-ECM 7.0.7 uses four processes and its automatic
continuation at 25K/13M. Both ordinary Suyama arms
receive the same sigmas in the same order.

| Pilot recipe | 60-digit splits | 60-digit Factor wall / CPU | 70-digit splits | 70-digit Factor wall / CPU |
| --- | ---: | ---: | ---: | ---: |
| Immediate SIQS | 0/8 | 2.015 / 10.276 s | 0/4 | 7.158 / 53.285 s |
| Native Suyama | 2/8 | 1.928 / 8.584 s | 1/4 | 5.859 / 41.941 s |
| GMP-ECM Suyama | 2/8 | 2.195 / 9.572 s | 1/4 | 5.986 / 41.977 s |
| Suyama-11 quotient | 0/8 | 2.884 / 12.024 s | 0/4 | 7.585 / 55.287 s |
| Mapped JKL Edwards | 0/8 | 2.438 / 12.000 s | 2/4 | 3.815 / 26.274 s |
| Translated Hessian | 2/8 | 2.229 / 9.856 s | 2/4 | 4.297 / 29.350 s |

Both ordinary Suyama arms agree on each pilot rank.
The mapped Edwards and translated Hessian waves share
one 70-digit hit and split one distinct input each.
The pilot advances ordinary Suyama at 60 digits and
mapped JKL Edwards at 70 digits.

Each confirmation takes 12 disjoint semiprimes with
new curves at its declared width. The 60-digit control
matches native and reference assignments. The 70-digit
controls compare the mapped Edwards wave with Hessian,
reference Suyama and immediate SIQS.

| Width | Recipe | Splits | Factor wall / CPU | Process wall |
| ---: | --- | ---: | ---: | ---: |
| 60 | Immediate SIQS | 0/12 | 3.433 / 17.639 s | 7.563 s |
| 60 | Native Suyama | 1/12 | 3.569 / 17.484 s | 7.627 s |
| 60 | GMP-ECM Suyama | 0/12 | 4.042 / 19.975 s | 8.077 s |
| 70 | Mapped JKL Edwards | 2/12 | 19.038 / 135.543 s | 23.713 s |
| 70 | GMP-ECM Suyama | 1/12 | 20.825 / 150.604 s | 25.541 s |
| 70 | Translated Hessian | 1/12 | 21.007 / 151.636 s | 25.621 s |
| 70 | Immediate SIQS | 0/12 | 21.873 / 162.020 s | 26.617 s |

At 60 digits, ordinary native Suyama saves a mean
39.5 ms per parent versus GMP-ECM (paired 95%
interval 20.5–71.4 ms). Its whole-call lead over
immediate SIQS is unconfirmed. At 70 digits the
Edwards policy shares one hit with both ECM controls
and avoids SIQS on one additional input. Mean savings
versus GMP-ECM and immediate SIQS are 149 ms and
236 ms per parent, with paired intervals of −22 to
467 ms and −66 to 552 ms. The mapped Edwards wave
remains an experimental 70-digit candidate.

All 156 whole calls complete and reconstruct. Each
input retains the same SIQS image, recipe, seed and
ten-worker setting across misses. The pilot and two
confirmations cost 75.045/335.406, 24.324/67.619 and
103.538/619.026 controller wall/child CPU seconds.
All 312 thermal readings report no warning. See
`p20-cheap-family-wave-r1` and the two width-specific
`p20-cheap-family-confirm-r1` receipts.

##### The same-start 60-digit native split

The disjoint 60-digit panel includes one native
stage-two split at rank four. The same reference
start reaches the identical stage-one point and
misses. At 25K/13M the pinned reference chooses
degree two with wheel 4,620, secondary stride 13,
512 roots per block, six blocks and first index −7.
It also misses with forced degrees one and three on
that rectangle. The linear native replay misses and
the cubic native replay repeats the exact divisor.

Independent prime-field arithmetic finds the cubic
collision at Factor's giant index 1,600,830 and baby
index 43. Switching the cubic sign still yields a
different valid collision in Factor's rectangle.
Neither sign collides in the reference rectangle.
The root indices explain this native-only split with
unchanged stage-one work. The first diagnostics
parser fails on the negative index after preserving
the reference miss. Its result and charge carry
forward into the corrected replay. Controller charges
are 0.058/0.037 and 1.311/1.229 wall/child CPU
seconds. See `p20-cheap-family-native-witness-r1` and
`-r2`.

#### A second ECM wave at 70 digits

Eight disjoint 70-digit p20 inputs test four and eight
starts under the same 80K/13M bounds and native geometry.
The three native policies share their first four Hessian
charts. The second wave uses either four more Hessian
charts or four mapped Edwards charts. GMP-ECM shares its
first four sigmas across its two quotas.

| Policy | ECM splits | Paid Factor wall | Paid Factor CPU |
| --- | ---: | ---: | ---: |
| Eight Hessian | 6/8 | 2.541 s | 15.370 s |
| Four Hessian then four mapped Edwards | 6/8 | 2.845 s | 18.443 s |
| Four Hessian | 5/8 | 3.453 s | 24.270 s |
| GMP-ECM eight | 3/8 | 5.767 s | 40.804 s |
| Immediate native SIQS | 0/8 | 7.510 s | 59.845 s |
| GMP-ECM four | 0/8 | 8.042 s | 61.601 s |

Both native extensions preserve all five prefix splits at
the same ranks. The pure Hessian and mapped Edwards
suffixes add different splits at ranks six and eight,
respectively. The four-curve GMP-ECM prefix misses every
input on this draw. Three reference splits occur in its
second wave. Two overlap the native hits and one is
unique to GMP-ECM.
All 48 calls complete and validate with matched fallback
identities and zero resource stops. The controller takes
43.115 wall and 232.854 child CPU seconds. See
`70-p20-two-wave-factor-r1`.

#### Fresh second-wave confirmation at 70 digits

Twenty-four new 70-digit semiprimes with 20-digit smaller
factors compare the four- and eight-curve Hessian prefixes,
eight GMP-ECM curves, and immediate native SIQS. The
disjoint draw balances the nonzero residues modulo three.
B1/B2 remain 80K/13M, without a shallow tier. The Hessian
prefix and every paired SIQS fallback are held fixed. Native
Hessian uses four lanes and GMP-ECM 7.0.7 uses four processes.

| Policy | ECM splits | Factor wall / CPU | Median / p90 wall | Cold process wall |
| --- | ---: | ---: | ---: | ---: |
| Eight Hessian | 10/24 | 16.754 / 115.279 s | 0.918 / 1.255 s | 23.260 s |
| GMP-ECM eight | 9/24 | 18.903 / 130.500 s | 1.054 / 1.332 s | 25.345 s |
| Four Hessian | 4/24 | 22.057 / 161.157 s | 1.051 / 1.262 s | 28.489 s |
| Immediate native SIQS | 0/24 | 24.725 / 189.379 s | 1.017 / 1.240 s | 31.212 s |

The second Hessian wave preserves four prefix splits and
adds six, including two in stage one. Four Hessian splits
overlap the nine reference splits. On nine shared misses,
eight-curve Hessian uses 0.727 s aggregate ECM wall and
GMP-ECM uses 1.077 s. The eight-curve policy saves a mean
0.221 s per input versus four curves (paired 95% interval
0.065 to 0.396 s) and 0.332 s versus immediate SIQS (0.142
to 0.530 s). The mean saving versus GMP-ECM is 0.090 s
with a wider interval of -0.187 to 0.367 s. The intervals
resample matched records within each residue class. The
second Hessian wave repays its cost on this p20 panel;
the reference ranking remains uncertain. All 96 calls
complete and reconstruct. The controller uses 110.144
wall and 622.658 child CPU seconds with zero censoring.
See `70-p20-two-wave-holdout-r1`.

#### Hessian continuation depth and a third wave at 70 digits

The `ae3c901c` build replays the 24 confirmed 70-digit p20
inputs with their original first eight Hessian charts. The two
larger allowances add the same four distinct starts. The four
policies use B1=80K, four lanes and the 6,930/720 cubic RNS
geometry. Times exclude native SIQS and include native owner
setup and teardown.

| Starts | B2 | ECM splits | ECM wall | ECM CPU |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 13M | 10/24 | 1.646 s | 5.839 s |
| 8 | 6.5M | 7/24 | 1.475 s | 5.225 s |
| 12 | 13M | 12/24 | 2.090 s | 7.525 s |
| 12 | 6.5M | 10/24 | 1.965 s | 7.054 s |

At 13M the wider quota preserves all ten prefix splits and
adds two at ranks ten and twelve. The shallower continuation
loses three splits at eight starts and still loses two at
twelve. The four policies run 96 validated batches and retain
all misses. Controller cost is 22.100 wall and 39.768 child
CPU seconds, peak 91,275,264 B. See
`70-p20-hessian-depth-quota-r1`.

##### Fresh complete calls with a third Hessian wave

Twenty-four disjoint p20 semiprimes use four workers and
80K/13M. Both Hessian policies take the same first eight
charts. The GMP-ECM 7.0.7 policy takes eight ordinary Suyama
starts with its automatic continuation. Shared misses use
identical SIQS binaries, recipes, thread counts and seeds.

| Policy | ECM splits | Factor wall | Factor CPU | Cold process wall |
| --- | ---: | ---: | ---: | ---: |
| Eight Hessian | 6/24 | 18.896 s | 141.021 s | 25.091 s |
| Twelve Hessian | 9/24 | 16.740 s | 118.722 s | 22.941 s |
| Eight GMP-ECM | 10/24 | 16.484 s | 117.886 s | 22.664 s |

The third Hessian wave adds stage-two splits at ranks 9,
10 and 12. The 12-start policy spends 2.484 s in ECM,
versus 1.842 s with eight Hessian starts and 2.409 s with
GMP-ECM. It saves a mean 0.090 s per input relative to eight
Hessian starts (paired 95% interval -0.026 to 0.223 s).
Its mean saving versus GMP-ECM is -0.011 s (-0.283 to
0.258 s). Three splits overlap between twelve Hessian
starts and GMP-ECM. Both timings remain uncertain.

On six p25 guard inputs, both Hessian allowances split the
same one at rank seven. Eight and twelve starts use
5.503 and 5.711 s total Factor wall, respectively. The
additional wave earns further p20 testing and remains an
experimental policy. All 84 calls complete and reconstruct
without resource stops. The controller charges 86.512 wall
and 484.632 child CPU seconds, peak 172,081,152 B. All 168
thermal readings report no warnings. See
`70-p20-hessian-third-wave-r1`.

#### Mixed Hessian and ordinary Suyama at 70 digits

On the third-wave panel, the first four GMP-ECM starts split
five inputs missed by eight Hessian starts. The matched native pure Suyama search recovers nine of
the ten GMP-ECM splits on the same curves and at the same
ranks. The one reference-only split has an identical stage-one
point. A linear collision uses giant 13,744,500 and baby 4,069
in the reference's wider effective rectangle. Native linear
and cubic miss at 13M. Native cubic recovers it at 26M.

Replacing the last four of twelve Hessian starts with ordinary
Suyama yields 10/24 splits. Four Hessian followed by eight
Suyama also yields 10/24, compared with 9/24 for twelve
Hessian and 9/24 for eight Suyama. Both mixed arms use the same
number of starts and identical nominal 80K/13M bounds. The
four-Hessian mix uses less measured CPU than the eight-Hessian
mix and advances. All 120 ECM batches settle, with matching
accepted work and outcomes for the native and externally
mapped ordinary Suyama starts. Chart-only setup includes
the first benchmark packet imports in this component screen.

A fresh comparison on 24 p20 and six p25 semiprimes runs the
selected mix through the complete Factor call. All ECM arms use
four workers. GMP-ECM chooses its own continuation rectangle.
The pure and mixed Suyama arms use the same eight sigmas as
GMP-ECM. Shared SIQS handoffs match image, recipe, workers and
seed. Every call fully factors.

| ECM policy, 70-digit p20 | ECM splits | Factor wall | Factor CPU | Cold process wall |
| --- | ---: | ---: | ---: | ---: |
| Four Hessian and eight Suyama | 15/24 | 11.668 s | 79.522 s | 18.115 s |
| Twelve Hessian | 12/24 | 14.267 s | 100.991 s | 20.670 s |
| Eight native Suyama | 11/24 | 14.791 s | 108.684 s | 21.181 s |
| Eight GMP-ECM 7.0.7 | 11/24 | 15.960 s | 113.234 s | 22.415 s |

Mean per-input wall savings for the mix are 0.179 s versus
GMP-ECM (paired 95% interval 0.050 to 0.341), 0.130 s versus
native Suyama (0.003 to 0.291) and 0.108 s versus pure Hessian
(-0.080 to 0.297). On the six p25 inputs the three native
policies each split one. Pure Suyama uses 5.570 s and the mix
5.864 s. This is evidence for the tested p20 policy, with the
broader admission trade-off still open. All 114 calls
reconstruct without resource stops. The screen and complete
comparison charge 26.735/106.439 wall and 49.609/562.760
child CPU seconds. See `70-p20-mixed-suyama-screen-r1`,
`70-p20-mixed-suyama-rank-gap-r1` and `70-p20-mixed-suyama-factor-r1`.

##### Edwards as a replacement first wave

The committed `4dadf7b6` image replays all 24 p20
inputs and their original eight Suyama suffix curves.
The original four Hessian charts remain the control.
Both challengers use the same four new mapped JKL
Edwards charts per input. At 25K/13M the Edwards
wave has a separate plan and borrows the same checked
image as the later 80K/13M Suyama owner. At 80K/13M
both families share a single native team. The internal
wall and CPU include plan creation, checked chart mapping
and both owner boundaries when reached.

| First wave, then eight Suyama starts | Target splits | ECM wall / CPU |
| --- | ---: | ---: |
| Four Hessian at 80K | 15/24 | 3.690 / 9.592 s |
| Four Edwards at 25K | 13/24 | 3.498 / 8.733 s |
| Four Edwards at 80K | 13/24 | 3.729 / 9.727 s |

The Hessian control replays all factors and ranks.
Both Edwards policies preserve the same 12 splits,
lose three Hessian splits, and recover one distinct
divisor on the first Edwards chart. The two Edwards
bounds agree on every rank. All 72 native searches
settle exactly. This screen retains the Hessian first
wave and advances the cheaper Edwards range as an
extra wave after a miss. Controller cost is 24.602 wall
and 40.539 child CPU seconds. See
`70-p20-edwards-suyama-mix-r1`.

##### Extra Edwards or Suyama after the mixed prefix

Sixteen fresh 70-digit p20 inputs and four p25 guards
compare stopping after the four-Hessian/eight-Suyama
prefix with four extra starts. The extra Edwards
wave uses 25K/13M in a separate owner. The extra
Suyama starts extend the existing 80K/13M owner.
Native arms retain a checked image through any owner
change. All use four lanes and the same cubic RNS
geometry. GMP-ECM 7.0.7 runs 16 Suyama starts with
four processes at 80K/13M and its automatic stage
two. It shares the twelve ordinary sigmas used by
the longest native policy.

| p20 policy | Target splits | Whole Factor wall / CPU | Process wall |
| --- | ---: | ---: | ---: |
| Hessian/Suyama prefix | 8/16 | 16.958 / 112.441 s | 22.664 s |
| Prefix, then four Edwards | 8/16 | 17.442 / 113.512 s | 23.049 s |
| Prefix, then four Suyama | 9/16 | 15.914 / 102.233 s | 21.329 s |
| GMP-ECM, sixteen Suyama | 8/16 | 19.244 / 121.060 s | 24.980 s |

Both native extensions preserve all eight prefix hits.
The eight p20 Edwards invocations on prefix misses
settle without a split. Extra Suyama recovers a divisor
at overall rank 15, matching the reference's ordinary
rank 11. The longer native arm recovers all eight
reference hits and one earlier Hessian-only hit.
The paired mean wall saving
with extra Suyama is 65 ms versus the prefix and 208 ms
versus GMP-ECM, with 95% intervals of −47 to 261 ms
and 87 to 396 ms, respectively.

On the seven common misses, ECM wall is 1.078 s for
the prefix, 1.283 s with extra Edwards, 1.391 s with
extra Suyama and 2.461 s for GMP-ECM. All four p25
guards reach native SIQS in every arm. Their aggregate
wall is 8.381, 8.820, 8.665 and 9.537 s in that order.
Extra Suyama advances as a candidate on p20 outcomes.
All 80 calls complete and reconstruct, with matched
checked SIQS jobs on shared misses. The controller
uses 136.631 wall and 723.660 child CPU seconds. See
`70-p20-edwards-suffix-whole-r1`.

###### Lower stage-one bounds on the four added Suyama starts

All twelve observed prefix misses replay the same four
ordinary assignments at 80K, 60K and 40K, with cubic
B2=13M and four workers. All bounds preserve the single
rank-three suffix factor and all eleven misses. Common
miss CPU is 1.618, 1.421 and 1.216 seconds, respectively.
The median paired cost ratio at 40K is 0.762.

The fresh whole-call test uses twelve p20 parents and
four p25 guards. The 80K suffix extends the initial
team's packet. The 40K suffix opens a second plan
using the same checked image after a prefix miss.
Both use the exact same ordered four extra starts.

| p20 policy | Target splits | Whole Factor wall / CPU |
| --- | ---: | ---: |
| Hessian/Suyama prefix | 4/12 | 16.727 / 114.089 s |
| Prefix, then four Suyama at 80K | 4/12 | 17.016 / 114.862 s |
| Prefix, then four Suyama at 40K | 4/12 | 17.184 / 115.853 s |

All four prefix splits keep their exact rank. Both
suffixes miss each of the eight p20 targets and four
p25 guards they reach. Across the twelve shared misses
at both widths, ECM wall is 1.867 s for stopping,
2.378 s at 80K, and 2.279 s at 40K. Whole-call wall
costs are 24.000, 24.602 and 24.798 s. The cheaper
fixed suffix preserves the observed earlier hit and
earns no whole-call gain here. The two controllers
charge 7.807/10.384 and 95.429/532.944 wall/child CPU
seconds for 36 native batches and 48 exact Factor calls.
See `70-p20-suyama-suffix-bounds-r1` and
`70-p20-short-suyama-suffix-whole-r1`.

###### CPU and storage at the second owner boundary

On a fixed shared p20 miss, each measurement repeats
the 16-start search eight times with freshly created
owners. Clean, sampled and allocation-logged runs
preserve every outer action, polynomial charge and
complete miss within each arm. The 80K arm uses
5.800 CPU seconds across its clean burst and the
40K arm uses 6.097. CPU rises across successive
repeats in both arms. Sampling adds 24–48% and
allocation logging adds 64–86%, so these captures
locate costs separately from clean comparisons.

The active stacks overlap. At 80K, 1,201 of 2,624
lane samples include PRAC and 1,236 include
continuation. At 40K, the corresponding counts are
1,042 and 1,314 of 2,588. The main thread waits
in 632 of 699 and 623 of 713 snapshots. The
second plan adds 14.7 ms of measured owner-open CPU
across eight launches. Both final owners hold about
6.76 MB attributed to continuation, including about
3.63 MB under the baby tree and 1.73 MB under RNS
retaining paths. These capacities overlap. The largest
compact-level slab path retains 960 KiB across 40
allocations. Both native images release all tracked
blocks on close. PyPy reachable storage grows by
roughly 145–149 KB while retained. In the 40K arm
the CFFI data-object count returns from 42 to 22
after close, while one loaded binding remains reachable
through a dictionary.

A separate interleaved replay takes the eight shared
p20 misses from the complete-call panel. Each arm
has a fresh interpreter and times the entire native
search through owner and image close. All sixteen
batches settle the same sixteen starts per input.
The 40K arm uses 6.009 CPU and 2.268 wall seconds,
versus 6.306 and 2.338 at 80K, with a median paired
CPU ratio of 0.957. Including the common prefix and
owner boundary reduces the relative saving measured
on the isolated suffix. The paired whole-factorization
evidence keeps the 12-start prefix as the control. The profiling and
clean replay controllers use 23.878/58.680 and
7.233/14.650 wall/child CPU seconds. See
`70-p20-suffix-owner-profile-r1` and
`70-p20-suffix-owner-clean-r1`.

##### Native Suyama inputs in the mixed packet

Commit `fe58ffb9` accepts ordinary Suyama parameters alongside
mapped and translated charts. The team's existing native setup
handles the parameters and their nonunit checks. The saved
packet identity binds the original stream and settled prefix.

The 60 complete calls on the same 30 parents preserve every
factor, ECM rank, accepted polynomial charge and shared SIQS
handoff. In the committed image, mapped and raw Suyama input
use 16.875/16.801 total Factor wall seconds and 2.321/2.284 s
inside ECM. The paired factor-wall interval spans zero.

Twelve retained repeats of a fixed miss preserve all 144
settled starts and 11,029,726,416 polynomial work units. The
native path removes 96 paid external mapping operations.
Packet assembly uses 10.54/4.36 CPU ms in total, against
4.189/4.221 unobserved CPU seconds including ECM. Native lane
retention is 6.76 MB under either packet format and releases
at close. Sampling records stage two in about 48% of active
lane stacks in both arms. Sampled CPU adds 1.2–2.6% and
allocation logging adds about 49–50%.

The native builds, UBSan, binding, cancellation and resume,
lint and imports pass. The 2,178-test suite has 41 skips
and one SIQS assertion failure. The failing assertion depends
on worker completion order, with a controlled reproduction
on both revisions and ten ordinary isolated passes on each.
See `qa-native-suyama-chart-fe58ffb9-full-r1`,
`qa-native-suyama-qs-thread-r1`,
`qa-native-suyama-qs-thread-schedule-r1` and
`70-p20-native-suyama-packet-r1` with its profile companion.

##### Widening the third continuation block

At 13M, 14M and 15M the same 6,930/720 geometry uses
1,865, 2,009 and 2,154 giant rows over three blocks. Both
wider bounds recover the separate reference-only witness.
On the 24 retained p20 inputs, all bounds split 15 and
exhaust on the same nine. One split moves from rank nine
to rank one. On common misses the ECM CPU totals are
3.546/3.595/3.640 s, respectively. See
`70-p20-mixed-giant-budget-r2`.

Twenty-four fresh p20 and six p25 parents compare 13M with
14M through the full Factor call. Both bounds keep every
factor and rank and complete all 30 inputs. On p20 they
split 13/24, at 12.983/13.195 s total wall. The extra
bound costs a mean 0.0089 s per p20 parent (paired 95%
interval 0.0023 to 0.0166). On p25 both exhaust all six
and complete in 6.375/6.491 s. Keep 13M for this policy.
All 60 calls reconstruct without resource stops. The
controller charges 55.911 wall and 279.353 child CPU s.
See `70-p20-mixed-giant-factor-r1`.

##### Uniform 70-digit admission and end-to-end comparison

On the committed `fe58ffb9` image, the first ECM allocation
decision admits 11 of 640 independent uniform 70-digit
integers to the measured 70-digit route (1.72%, Wilson 95%
interval 0.96–3.05%). Nine admissions are the original
integer and two remain 70 digits after a small factor is
stripped. The same draw gives three primes, 181 other
preprocessing completions, 249 immediate native SIQS
decisions at 49–63 digits and 196 first cofactors outside
the policy. Of the 196, 170 are 64–69-digit children.

Retain all eleven admissions for complete original-input
calls. The ECM policies share six Suyama assignments at
200/7,700. Three arms then allow up to twelve starts at
80K/13M with four workers. The native arms use cubic RNS
at wheel 6,930 and block 720. The mixed arm uses four
translated Hessian starts followed by the first eight
shared wide Suyama starts. GMP-ECM 7.0.7 uses its automatic
continuation and runs its own shallow kernel on the common
prefix. All four arms preserve the existing immediate
49–63-digit descendant route.

| ECM policy | 70-digit ECM splits | Complete | Paid wall | Paid CPU |
| --- | ---: | ---: | ---: | ---: |
| Six shallow starts only | 1/11 | 10/11 | 11.974 s | 81.789 s |
| Twelve wide native Suyama | 6/11 | 10/11 | 7.890 s | 43.481 s |
| Four Hessian and eight Suyama | 6/11 | 10/11 | 7.833 s | 43.872 s |
| Twelve wide GMP-ECM | 6/11 | 9/11 | 8.945 s | 46.751 s |

The wall and CPU sums include work paid before memory
stops, so use both the disclosed stops and completion counts
when reading them. All three wide arms find the same five
additional factors. On the nine complete pairs for each
comparison with the mix, mean native Suyama minus mixed
wall is 0.002 s (paired 95% bootstrap interval −0.018 to
0.019). GMP-ECM minus mixed is 0.059 s (0.030 to 0.083).
Shallow only minus mixed is 0.468 s (0.131 to 0.806).
These intervals apply only to their respective jointly
completed pairs. The native family policies are tied on
these natural admissions within the measured uncertainty.

All 56 calls, including three guard inputs in all four arms,
reconstruct. Five RSS stops at the 384 MiB limit affect two
parents, after a successful shared native SIQS handoff.
Matched SIQS inputs use the same recipe, seed and workers;
downstream splits expose different descendants. On one
parent two arms stop after reaching a 43-digit cofactor,
while the other two complete via a 49-digit child. On the
other parent three arms stop after reaching a 46-digit
cofactor, while the mix completes via a 31-digit child.
Completion differences reflect the descendant paths and
subsequent memory stops.

The first census observer stopped in the ECM executor and
therefore paid for immediate smaller SIQS before observing
its decision. It stopped after 416 observations, with 37 CPU
stops and 35.875 wall/91.687 CPU seconds charged. The revised
observer stops at the actual allocation boundary before
either engine executes, on the same frozen draw. It
settles all 640 for 18.743 wall/18.544 CPU seconds.
The complete comparison uses 50.679 wall/230.189 CPU
seconds. See `70-uniform-mixed-census-r1`, `-r2` and
`70-uniform-mixed-factor-r1`. This census describes first
decisions. The policy timing applies to those admissions.

##### Native fallback on 64–69-digit children of 70-digit parents

Use the same uniform census and select the first two previously
untimed children per width from 64 through 69. The expanded
policy preserves the ordinary root and immediate 49–63-digit
decisions. At the newly admitted children, compare immediate
four-worker numeric SIQS with bounded B4c using 48,000 work
units at 64–65 digits and 118,000 at 66–69. The capped route
uses a scalar B4c owner with six shallow Suyama starts at
200/7,700 and up to 24 wide starts at 80K/13M, wheel 6,930,
block 720 and cubic RNS. The current root-plus-smaller-child
route uses its existing reference ECM schedule. It completes
7/12 parents, immediate SIQS completes 10/12 and the sized
policy completes 11/12. Aggregate paid wall is 3.900, 11.739
and 5.079 seconds, respectively. The existing route leaves
all five unresolved calls at the target. The candidate
incompletions occur after native SIQS splits.

A disjoint panel uses the next three admissions at each width.
It adds a fallback-only control that keeps the existing ECM
tiers and ledger and enables native SIQS after exhaustion.
The existing and fallback-only arms pay identical target ECM
work and find identical target factors on all 18 inputs.

| Policy at the 64–69-digit child | Target ECM splits | Target native SIQS calls | Complete | Paid wall | Paid CPU |
| --- | ---: | ---: | ---: | ---: | ---: |
| Existing route | 10/18 | 0 | 10/18 | 5.445 s | 8.691 s |
| Existing ECM, then native SIQS | 10/18 | 8 | 17/18 | 8.694 s | 25.614 s |
| Immediate native SIQS | 0/18 | 18 | 17/18 | 15.262 s | 51.930 s |
| Sized B4c, then native SIQS | 16/18 | 2 | 17/18 | 4.855 s | 7.881 s |

The fallback alone recovers seven completions. Sized ECM
avoids six of its eight target SIQS calls, keeping all 17
completions. On the 17 completed pairs, the sized policy
saves a mean 0.179 s versus the fallback-only route (paired
95% bootstrap interval 0.014–0.372 s), and 0.567 s versus
immediate SIQS (0.397–0.722 s). The ten jointly completed
pairs against the existing route show an uncertain wall
difference. Paid totals include unfinished work. The one
shared candidate miss leaves a 48-digit descendant after
a split at the target.

All 129 calls reconstruct, including 21 off-route controls.
The second panel's 55-digit guard has one incomplete arm
after native SIQS reaches a 46-digit residual with the same
seed and recipe as the completing arms. The 64–69-digit
policy is never reached on that guard. There are five
RSS-limit stops in each panel, at 384 MiB. The controllers
use 35.103/57.378 wall and 93.590/140.538 child CPU seconds.
See `70-ranged-child-composed-r1` and `-r2`. Both panels test
original parents conditional on first admission. The sized
route is a benchmark prototype.

###### Opt-in sized child policy

Commit `bbf88602` exposes `native-siqs-root-and-sized-child-pretest`
with an explicit reference executor. The packaged replay preserves
the target curve sequence, paid ECM work and divisors on all 18
eligible inputs, with three off-route controls. Nineteen of 21
parents complete. The unresolved 46- and 48-digit descendants
reconstruct with their original parents.

On the retained `uniform-113` witness, interrupt the 69-digit
child in the second tier before its sixth wide curve settles.
Its serialized checkpoint retains 91,745 of the 118,000 work
units. Resuming with the same executor settings finds the same
factor on wide curve six and yields the exact complete result.
The root pays the outer snapshot verification. The remaining
child grant pays native search restoration and execution.

Lint and 328 runner imports pass on committed files. The 2,178-test
run has 41 skips and one fixture setup error. The fixture's copied
native manifest embeds the earlier build's absolute compile paths.
Both tests in the fixture pass after relinking those command paths
to the committed checkout with identical library bytes. See
`qa-sized-root-child-bbf88602-full-r1` and `-dlp-r2`.

###### Short SIQS after sized child routing

A benchmark-only composition enables the existing four-worker
short SIQS recipe on 41-, 46-, 47- and 48-digit descendants.
All ten original 70-digit parents in the earlier census whose
first ECM decisions reach those widths enter the paired
comparison. Their totals are 4/10 complete in 2.075 s paid wall
and 2.849 CPU s under the packaged sized route, and 10/10
in 1.144 s paid wall and 1.583 CPU s with short SIQS. Two
control calls stop at 384 MiB. On the four jointly completed
inputs wall goes from 0.426 to 0.475 s. The gain is in
coverage of previously unfinished calls.

A separate check of the two retained descendants completes
both parents with the composition. One explicitly uses short
SIQS at 48 digits. The other completes after a different split
from the same 55-digit SIQS recipe and never enters the new
scope. Three off-route pairs complete under both policies.
All 30 calls reconstruct and the controller uses 14.408 wall
and 27.490 child CPU s. See `70-sized-plus-short-r1`.
These results apply to the admitted scope in the original draw.

The same composition is tested on 1,024 disjoint uniform
70-digit draws under the committed sized policy. The first
ECM decision reaches a short cofactor on 18 parents
(1.76%, Wilson 95% interval 1.11–2.76%). The four eligible
widths 41, 46, 47 and 48 occur 3, 4, 6 and 5 times.
The remaining draw includes three primes, 252 other
preprocessing completions, 390 ready immediate smaller
cofactors, 302 other native admissions, 27 ready 70-digit
cofactors and 32 other unavailable cofactors.

| Policy at the new short handoff | Fully factored | Paid wall | Paid CPU |
| --- | ---: | ---: | ---: |
| Existing sized route | 12/18 | 2.487 s | 2.800 s |
| Sized route with short SIQS | 17/18 | 2.177 s | 3.164 s |

Five pairs complete only with the short composition.
The exact two-sided paired completion test gives 0.0625.
On the twelve joint completions, short SIQS adds a mean
11.9 ms (paired 95% bootstrap interval 2.8–20.3 ms).
The common incomplete parent retains a 35-digit
descendant under both policies. Control incurs one 384 MiB
stop. One of the five off-route guards takes a different
split after its shared 57-digit SIQS recipe and completes
without visiting short SIQS. All 46 calls reconstruct.
The census and comparison use 33.256/18.771 wall and
32.949/34.238 child CPU seconds, respectively. See
`70-short-fresh-census-r1` and `70-sized-plus-short-fresh-r1`.

Commit `56f10cb1` exposes the short composition as an
explicit mode. On the committed replay, all 18 short
arrivals use the same cofactor, recipe, seed, library and
four workers as in confirmation. They all complete on
replay, while one off-route control leaves a smaller
residual after its ordinary SIQS handoff. The sized
69-digit resume keeps its saved 91,745 work-unit remainder
and again finds the factor on wide curve six. Lint, 328
runner imports and the 2,181-test suite pass with 41 skips.
See `qa-sized-short-child-56f10cb1-full-r1`.

###### Lower ECM allowances at 64 digits

The confirmation census exposes 43 first 64-digit cofactors.
Take the first 15 for an exploratory comparison and reserve
the remaining 28. All arms use the committed short composition
and the same 64-digit Suyama schedule and SIQS seed. Compare
the 48,000 work-unit cap with 16,000 and with immediate SIQS.

| Allowance at 64 digits | ECM splits | Fully factored | Paid wall | Paid CPU |
| --- | ---: | ---: | ---: | ---: |
| 48,000 work units | 9/15 | 14/15 | 5.787 s | 13.148 s |
| 16,000 work units | 5/15 | 15/15 | 6.024 s | 17.312 s |
| Immediate native SIQS | 0/15 | 15/15 | 7.350 s | 23.931 s |

The longer allowance finds two of its four additional
factors on wide curve two and two on curve five. Its one
memory stop occurs on a descendant after a target split,
while both other policies complete that parent through
native SIQS. The paired wall intervals on the 14 joint
completions span zero for both comparisons. Keep the
packaged allowance while the lower-cap trade-off remains
uncertain. All 54 calls reconstruct, including three
guard inputs per policy. Controller cost is 33.449 wall
and 68.154 child CPU seconds. See
`70-child64-allowance-r1`.

###### Stage-one depth under the same 64-digit grant

The explicit sized-and-extended-short portfolio at
`4dadf7b6` runs the 28 reserved 64-digit admissions
from the 1,024-parent census. The affected child keeps
48,000 work units, six shallow Suyama starts, scalar wide
Suyama, and the 13M cubic RNS geometry. Wide B1 varies.
The benchmark binds all arms to the existing ordered
sigmas because changing the manifest bounds would also
change its ordinary curve stream. The confirmation holds
out whole inputs from bound selection. Some of the parents
previously exercised fixed-work arithmetic changes.

| Stage | Wide B1 | Target splits | Wide starts settled | Whole Factor wall / CPU |
| --- | ---: | ---: | ---: | ---: |
| Eight-parent pilot | 80K | 5/8 | 20 | 3.543 / 9.285 s |
| Eight-parent pilot | 60K | 5/8 | 26 | 3.999 / 10.590 s |
| Eight-parent pilot | 40K | 6/8 | 35 | 3.145 / 6.842 s |
| Twenty reserved parents | 80K | 13/20 | 49 | 10.173 / 25.883 s |
| Twenty reserved parents | 40K | 13/20 | 87 | 10.011 / 24.526 s |

All 70 complete calls, including two 65-digit guards in
each pilot arm, reconstruct without resource stops.
The 40K pilot split at wide rank ten also succeeds at 80K
in a direct stage-two replay. The current grant settles five
wide starts on that parent. The reserved panel splits the same
13 inputs, with a different divisor on one. At its first
wide start, 80K alone finds the divisor in stage two.
The fourth start gives the other divisor under both bounds,
in stage one at 80K and stage two at 40K.

The seven confirmed common misses each reach the same
SIQS handoff. Their target ECM CPU grows from 1.530 to
1.882 s at 40K. Mean whole Factor wall saving at 40K
is 8.1 ms per reserved parent (paired 95% bootstrap
interval from −36.4 to 62.2 ms). Both policies remain at
20/20 completions. The additional
starts and changed per-curve coverage leave 80K as the
sized policy's control.

The pilot, confirmation and direct witness runs charge
23.157/46.622, 32.147/61.528 and 0.942/0.873 controller
wall/child CPU seconds. All 152 thermal queries return
unavailable readings. See `70-child64-b1-race-r1`,
`70-child64-b1-confirm-r1` and `70-child64-b1-witness-r1`.

###### Shorter stage two on the paid 64-digit prefixes

Replay the 24 80K calls that reached the wide tier,
using exactly their settled Suyama prefix and the
same wheel 6,930, block 720 and Dickson cubic RNS
configuration. Four shallow hits stay outside the
affected tier. All bounds recover the same 14
proper divisors at the same rank and stage.

| B2 | CPU across 24 batches | CPU across ten shared misses | Median paired miss ratio |
| ---: | ---: | ---: | ---: |
| 13M | 2.006 s | 1.558 s | 1.000 |
| 9.75M | 1.870 s | 1.444 s | 0.926 |
| 6.5M | 1.728 s | 1.330 s | 0.848 |

The shorter window advances to whole-call confirmation
on a separate census. The fixed-prefix screen prices
stage-two work on the observed ECM paths. It charges
16.406 controller wall and 15.599 child CPU seconds
for 72 batches. All 144 attempted thermal observations
return unavailable. See `70-child64-b2-window-r1`.

###### Shorter stage two on new complete 64-digit paths

All 23 first 64-digit admissions from a separate 640-root
census run through the original 70-digit parents. Both
arms retain B1=80K, the checked 48,000-unit grant and
the existing assignment stream. The shorter window is
scoped to the admitted wide owner. The existing SIQS
configuration is shared.

| Wide B2 | Target splits | Complete parents | Whole Factor wall / CPU | Target ECM CPU |
| ---: | ---: | ---: | ---: | ---: |
| 13M | 16/23 | 23/23 | 9.652 / 22.920 s | 2.095 s |
| 6.5M | 16/23 | 23/23 | 11.011 / 26.406 s | 2.198 s |

One of the 16 shared splits moves from wide rank one
to rank three. Another stays at rank one and returns
a smaller proper divisor. The latter changes the next
SIQS job from 43 to 53 digits. Both original parents
finish with identical prime factorizations under both
bounds.

The seven common misses consume a combined 1.164 s
more whole wall at 6.5M, including 0.093 s more target
ECM CPU. They all settle five wide curves and use the
same 64-digit native SIQS jobs. Variation in measured
downstream time accounts for most of the increase,
with timing attribution unresolved. Mean paired whole
wall increases by 59.1 ms at 6.5M (95% bootstrap
interval 8.8–115.6 ms). The shorter window does not
advance. All 46 calls reconstruct and settle without
a resource stop. Controller cost is 34.893 wall and
62.620 child CPU seconds. All 92 requested thermal
readings return unavailable. See `70-child64-b2-whole-r1`.

Independent integer ladders enumerate both missing
prime-field collisions. The first-row thresholds are
B2=7,550,235 for the rank-one split and B2=11,431,035
for the prime missing from the partial divisor. Native
replays a unit below and at each boundary reproduce
both thresholds. B2=9.75M restores the first rank and
still omits the second prime. This explains the measured
coverage differences and identifies a lower bound for
preserving both starts at this geometry. The eight
field and native checks charge 1.591 controller wall
and 1.499 child CPU seconds. All 16 thermal queries
return unavailable. See `70-child64-b2-boundary-r1`.

###### Four-limb Montgomery work on the capped wide tier

Two independent 64-digit cofactors exhaust the measured
wide allowance after five curves each. Fresh scalar owners
replay the same wide prefix 14 times per condition. Clean,
sampled and allocator-logged runs agree on 610,260 charged
actions and 70 settled starts per fixture, with identical
polynomial work within each fixture. The CPU sampler changes
CPU by −0.4% to +0.8%. Allocator logging adds 10.9–13.9%.

Across 1,420 active native-step samples, 748 include PRAC
and 662 include stage two. The four-limb product alone
accounts for 544 stage-one self samples (38% of all active
native steps). Of the stage-two samples, 422 include
polynomial packing or a transform dispatched by it.
The RNS window accounts for 142 of those. Most sampled
GMP add-multiply work below packing is in Toom basecases.
Each retained wide owner holds 1.72–1.73 MB in the
allocator call tree, including 0.87–0.88 MB through baby
tree construction and 0.49 MB under the RNS workspace.
These retaining paths overlap. The native wide storage
releases on close. PyPy reachable storage rises by about
198 KB through repeated owners, including about 40 KB
in arrays of object references; the counted CFFI data
objects fall from 37 to 22 on close. Controller cost
is 19.665 wall and 18.767 child CPU seconds.
See `70-child64-wide-profile-r1`.

The candidate computes the first four-limb Montgomery row
without adding the zero accumulator. The outlined helper
leaves all 232 existing text symbols at the same addresses
in the polynomial image. The UBSan/GMP probe verifies
69,120 raw and canonical input pairs, including 23,040 at
the changed width with redundant ranges and both aliases.
Four matched pairs per fixed miss preserve all accepted
and charged work. Median whole-scalar wall ratios are
0.975 and 0.974, with essentially the same CPU ratios.
See `prac-first-row-four-r1`.

A first paired panel of twelve disjoint inputs keeps all
target work and outcomes. Its wall sums are 3.110 s for
the control and 3.569 s for the change, with similar CPU.
Two slow launches, including the 65-digit guard, have
identical target work. A byte-identical copy of the
candidate at a new path reproduces added elapsed time
during the first library binding. Paired and polynomial
binding total 317 ms on the first launch and 4–12 ms on
repeats; the first binding uses 13 ms CPU. The measurement
localizes the delay to binding. The underlying host
mechanism remains undetermined.

With both original images previously loaded, twelve
further untouched 64-digit parents run in fresh interpreters
and fully factor on both builds. The target factor, rank
and paid work match in all pairs. Two 65- and 69-digit
guards also match. Whole wall is 4.537/4.501 s
(control/candidate). The mean paired saving is 3.02 ms
(95% bootstrap interval 0.53–6.16 ms). Target ECM saves
2.07 ms (1.16–3.07 ms). Cold process wall, including
interpreter startup, is 8.219/8.150 s on the prior-loaded
images. These results support the outlined row for the
explicit ARM64 backend. Initial library binding remains
a separate cost. See `prac-first-row-four-factor-r1`, `-r2`
and `prac-first-row-four-startup-r1`.

Committed `60773491` reproduces the generated assembly
and emitted text of both measured ARM64 images. All 14
package replays preserve target work and complete, and
the scoped child resume retains the winning wide curve.
The affected ARM64 builds, lint, 328 runner imports and
the 2,181-test suite pass with 41 skips. The controller
uses 349.027 wall and 505.280 child CPU seconds. See
`qa-prac-first-row-four-60773491-full-r1`.

A shape recorder on the rebuilt image attributes the large
packed products on the same two 64-digit misses. Clean and
recorded work agree. The 129×129 and 257×257 full products
and the 129×256 middle window at [128, 256) account for
87.4/88.4 ms across fourteen repetitions, about 53% of
recorded large packed-product CPU and 4.5% of clean native
replay CPU. The already selected RNS route remains active
on the 209×513 and 720×720 products. Recorder CPU is
0.04–1.34% above clean and the log drops zero shapes.
This isolates three small transform crossover candidates at
64 digits. Controller cost is 10.815 wall and 10.037 child
CPU seconds. See `70-child64-packed-shapes-r1`.

On those two moduli, an independent GMP schoolbook product
verifies all three shapes with maximal canonical coefficients
and four seeded dense pairs. Four counterbalanced timings
per mode find the current radix-2 transform uses 82–85% of
packed CPU on the 129×129 node, 73–75% on the 257×257 node
and 42–43% on the middle window. The alternate fixed-limb
CRT mode uses 68–69%, 61–62% and 38–39%, respectively.

An isolated selector enables only those short products for
27-byte moduli and keeps the ordinary radix-2 codec. Four
matched pairs per fixture preserve all 610,260 outer actions,
70 settled starts and both misses. Median candidate/control
CPU ratios are 0.986 and 0.981. F3 accounting falls from
4.517/4.509 billion to 3.139/3.130 billion units with the
different product algorithms. The complete-call effect and
neighboring admissions at the same byte width remain open.
The two controllers use 5.730/36.645 wall and 4.525/35.782
child CPU seconds. All 224 thermal reads report no warning.
See `70-child64-short-rns-products-r1` and
`70-child64-short-rns-replay-r1`.

A complete-call panel replays twelve untouched 64-digit and
twelve untouched 65-digit admissions from two existing uniform
draws, with two guards each at 63, 66 and 69 digits. The two
images are loaded before measurement. Each call starts in a
fresh interpreter. All 60 calls reconstruct and preserve the
first target's divisor, settled curve count, outer work and
SIQS handoff. F3 charges differ on 15 of the 24 sized targets.
The six guards complete under both builds and preserve F3 work.

The selector saves 0.800 ms mean target CPU per sized call
(paired 95% interval 0.316–1.304 ms). Target wall saves
0.544 ms (−0.321 to 1.248). The 21 joint completions show
−3.155 ms mean whole-call wall saving (−10.381 to 2.578).
Totals are 8.562/8.628 paid wall seconds and 21/22 of 24
completions, control/selector. One 65-digit admission takes
different downstream splits from the same 56-digit SIQS
configuration and leaves a 43-digit residual in the control.
Two matched pairs reach the same later RSS stop. The whole-call
advantage is unresolved and the selector stays experimental.
The controller uses 42.601 wall and 71.622 child CPU seconds,
with 120 clear thermal reads. See
`70-child64-short-rns-factor-r1`.

###### Existing short engines on unresolved 70-digit descendants

Eight unique composites of 34–44 digits were left in
validated earlier parent results. Each divides its original.
The checked short SIQS image finishes all six at or above
its 120-bit admission floor. Paid wall totals are 0.247 s
with one worker and 0.122 s with four. Four workers take
17–25 ms per residual with 0.277 s aggregate CPU, versus
0.248 CPU s for one worker. All searches use the existing
interpolated parameters and identical seeds by residual.

Paired B4c at 10K/554K with up to 24 starts finishes seven
of eight, including the 110- and 116-bit residuals below
the SIQS admission floor. Those two take 38 and 14 ms.
The 44-digit B4c miss exhausts all 24 starts in 119 ms.
Both engines validate every factor pair and retain the
miss. This prices standalone residuals selected from prior
incomplete calls. The controller uses 6.249 wall and 6.215
child CPU seconds, with 40 clear thermal reads. See
`70-small-residual-feasibility-r1`.

A paired replay uses the eight original 70-digit parents
with the new scope enabled only in the experimental arm.
It admits odd 120-bit to 44-digit descendants to the
four-worker short SIQS image, with the existing 41-digit
route already covered. Below the SIQS floor it tries
24 paired B4c starts at 10K/554K for 110–119-bit children
through the normal portfolio curve stream.

| Policy | Complete | Paid wall | Paid CPU |
| --- | ---: | ---: | ---: |
| Current sized and short route | 4/8 | 2.868 s | 4.701 s |
| Additional short descendants | 7/8 | 2.013 s | 3.215 s |

The new SIQS route finishes the retained 37-, 38-, 39-
and 44-digit residuals, with three additional complete
parents. On the 39-digit recovery the control takes a
different upstream split and leaves a 36-digit residual.
The two other recovered parents stop on RSS in the
control. The 34-digit cofactor exhausts the bounded
portfolio ECM stream and the same parent hits the
384 MiB limit in both arms. The 35-digit cofactor does
not recur. The lower-width ECM change therefore has
standalone feasibility and no integrated gain in this
replay. All twenty calls reconstruct, including two
unchanged preprocessing guards. This is a mechanism
trial on selected parents, with independent confirmation
still open. Controller cost is 11.063 wall and 13.796
child CPU seconds, with 40 clear thermal reads. See
`70-small-residual-parent-r1`.

An independent comparison isolates the short SIQS change
using the original first-decision records. From two uniform
draws of 1,024 and 640 inputs, all 21 previously untimed
120-bit through 44-digit admissions enter the panel. The
existing 41-digit case is a guard alongside a prime and a
preprocessing exit. The allocation prefix, reference ECM
executor, and budget are shared. Each call starts in a fresh
interpreter and retains exact reconstruction and charges.

| Policy | Complete | Paid wall | Paid CPU | Process wall |
| --- | ---: | ---: | ---: | ---: |
| Current sized and short route | 12/21 | 4.178 s | 5.809 s | 10.394 s |
| Immediate short SIQS at the new widths | 21/21 | 2.321 s | 2.917 s | 8.500 s |

All 21 candidate targets enter four-worker short SIQS
without target ECM. The nine additional completions occur
in both draws, with no reverse outcome (exact paired
two-sided p=0.0039). The control stops at 384 MiB on four
and returns unresolved cofactors on the other five. On
the 12 joint completions, the candidate adds 11.446 ms
mean Factor wall (paired 95% interval 4.832–17.060 ms)
and 39.534 ms CPU. This supports an explicit option for
completion. The controller uses 21.709 wall and 23.289
child CPU s with 96 clear thermal reads. See
`70-small-siqs-first-compare-r1`.

Commit `444cf4b7` exposes the extended short fallback.
Committed-only replays preserve all 24 completed results,
target recipes, seeds and workers. The interrupted
69-digit ECM child retains 91,745 work units and resumes
to the same factor at wide curve six. The compiled
sources and recipes are unchanged from the checked
`60773491` native build. Lint, 328 benchmark imports and
the full 2,182-test suite pass with 41 skips. Controller
cost is 339.095 wall and 478.439 child CPU seconds. See
`qa-extended-short-child-444cf4b7-full-r1`.

###### First-load cost for paired and polynomial ECM images

A fixed 64-digit wide hit and miss replay complete
Factor calls on copies of the checked `60773491`
libraries. The separate-image control binds one paired
and one polynomial library. The candidate uses the
polynomial library in both tiers with independent
handles and fresh search owners. Each pair uses fresh
library paths followed by a repeated launch at those
same paths. Clean timing and binding traces use
separate launches.

All 32 calls preserve the target curve work, F3 charges,
divisors, SIQS choices at the target where reached, and exact
completed factors. On first load, trace medians for the
two library open calls total 266 ms with separate images
and 157 ms with one image. The corresponding source hash
checks take 4.1 and 4.7 ms. Clean first-load Factor wall
falls by 111–262 ms across four pairs. On repeated
paths open time is about 1 ms in both arms, and the
clean wall differences range from 8.4 ms slower to
5.4 ms faster. This isolates a first-use opportunity
in dynamic loading. The comparison uses two fixed
parents and fresh library copies, so the whole-call
benefit remains to be priced on independent inputs.
Controller cost is 25.406 wall and 41.131 child CPU
seconds with 64 clear thermal reads. See
`child64-shared-native-binding-r1`.

A disjoint panel uses 24 natural first decisions, four
per cofactor width at 64–69 digits, plus two preprocessing
guards. The committed `444cf4b7` portfolio runs four
fresh-interpreter calls per input. Each arm starts once
at a distinct copied library path and then repeats at
that same path. The paired and polynomial images match
the validated native binaries. All 104 calls preserve
the settled target curve work, continuation charges,
handoff choices and exact complete factors.

| Reached tier | Inputs | Mean first-use wall saving | Mean repeat-launch wall saving |
| --- | ---: | ---: | ---: |
| All sized admissions | 24 | 100.9 ms (71.5 to 128.6) | 3.0 ms (−0.7 to 7.1) |
| Wide continuation | 18 | 137.2 ms (121.7 to 153.0) | 3.9 ms (−0.4 to 8.8) |
| Paired only | 6 | −8.1 ms (−31.5 to 23.1) | 0.5 ms (−7.2 to 7.5) |

Intervals are paired 95% bootstrap intervals. Paid wall
on the sized admissions is 16.756/14.334 s at first use
and 9.980/9.907 s on repeat, separate/single image.
Fresh-process totals, including runner startup, are
24.253/21.872 s on first use and 17.479/17.419 s on
repeat. The supported gain is scoped to first use of
the library paths when both tiers are reached. The
controller uses 85.998 wall and 134.180 child CPU
seconds with 208 clear thermal reads. See
`child64-shared-native-binding-fresh-r1`.

Commit `151385d0` exposes the selection on the explicit
ARM64 executor. Committed-only validation reproduces
all 26 complete outcomes and target receipts with the
new option. The direct owner rejects changing images
during resume, and the packaged 69-digit child resumes
with 91,745 remaining work units to the same wide curve
six. Lint, 328 benchmark imports and the 2,183-test suite
pass with 41 skips. The controller uses 350.345 wall
and 504.048 child CPU seconds. See
`qa-paired-polynomial-image-151385d0-full-r1`.

###### Sized B4c pretesting against pinned GMP-ECM

Eighteen further previously untimed 70-digit parents
supply three first admissions per width from 64 through
69. The current `151385d0` executor uses its explicit
single-image policy at previously loaded paths. All
three arms keep the original ordered Suyama manifest,
six shallow assignments at 200/7,700 and nominal wide
bounds at 80K/13M. The exact B4c and GMP-ECM arms allow
five wide curves at 64–65 digits and fourteen at 66–69.
The capped B4c arm keeps the 48,000/118,000 work limits.
Serial GMP-ECM 7.0.7 uses one persistent process per
reached tier and its own continuation.

| Target ECM policy | Target splits | Complete | Paid Factor wall | Factor CPU | Target ECM wall |
| --- | ---: | ---: | ---: | ---: | ---: |
| B4c with work cap | 12/18 | 18/18 | 9.181 s | 22.561 s | 2.553 s |
| B4c with exact curve prefix | 12/18 | 18/18 | 9.118 s | 22.444 s | 2.510 s |
| GMP-ECM with matched curve prefix | 12/18 | 18/18 | 11.357 s | 24.809 s | 4.637 s |

All arms settle the same target factors at the same
ranks. Their six misses reach the same accepted curve
counts and target SIQS recipes, seeds, images and workers.
Root wall saving for the exact-prefix B4c arm against
GMP-ECM averages 124.4 ms (paired 95% interval 68.9–184.8).
The matched bound and ordinal comparisons price complete
algorithms with their respective continuation coverage
and setup.

The exact B4c prefix avoids 4,375 outer actions on the
one 64-digit miss and 3,788 on each of the five larger
misses. Polynomial work matches. Target ECM saves a mean
6.462 ms per miss (paired 95% interval 5.540–7.525).
The whole-call paired mean saving versus the packaged
cap is 3.491 ms (0.908–6.547). The exact prefix is a
benchmark option. Further fresh confirmation must price
the value of the partial last curve. All 54 calls
reconstruct without resource stops. Controller cost
is 47.361 wall and 86.889 child CPU seconds with 108
clear thermal readings. See `70-sized-child-gmp-prefix-r1`.

###### Coverage of the partial sixth and fifteenth curves

The capped search first reproduces all 18 target receipts
from the matched reference trial. It then runs on the 328
remaining untimed first decisions across the two existing
uniform draws. The panel includes 64 inputs at 64–65 digits
and 264 at 66–69. The checked `151385d0` executor keeps
the actual two-tier manifest and work cap. It finds 242
proper divisors and reaches the work limit on 86 searches.

One 68-digit input finds a 23-digit divisor on wide
curve 15, in stage one at total work 117,925. The first
14 wide curves have completed. The final curve needs
3,713 actions, leaving 75 before the cap. The independent
binary ladder reproduces the divisor at the 116th GCD
check after 3,712 prime powers ending at prime 34,757.
It uses the original stage-one powers for B1=80K.

The original 70-digit parent completes in 0.464 s under
the cap and 1.189 s under the exact-prefix policy. The
prefix reaches the same target without the divisor and
hands off to native SIQS. On the prespecified 18-parent
completion panel apart from this witness, the two policies
find the same 12 splits at the same ranks. Sixteen joint
completions show a 4.047 ms mean whole-call saving under
the prefix (paired 95% interval 0.829–7.085). One pair
retains a 33-digit residual under both policies. A later
SIQS branch in the prefix arm of another pair reaches the
RSS cap after the same target ECM result. The demonstrated
coverage difference supports keeping the sized work caps.

The coverage and whole-call controllers use 57.582/30.353
wall and 57.272/56.402 child CPU seconds. All 136 thermal
reads report no warning. See
`70-sized-partial-curve-coverage-r1` and
`70-sized-partial-curve-parents-r1`.

###### CPU and retained storage on the late-factor search

Six fresh native wide owners reproduce the same stage-one
split at curve 15. Clean, sampled and allocator-logged
runs each charge 681,090 actions and 6,018,245,772
polynomial units. The sampler adds 0.6% CPU and allocation
logging adds 12.4%. Of 732 samples in active native steps,
371 include PRAC and 359 include polynomial continuation.
The four-limb multiply accounts for 229 samples. Hot
instruction offsets are in the last modulus product, its
carry and the row loop check. Polynomial products occur
in 236 continuation stacks, of which 75 include an RNS
transform. Tree build or evaluation appears in 218 stacks.

The retained native continuation owns about 1.74 MB.
Baby-tree construction accounts for 0.89 MB inclusive
and RNS workspace for 0.49 MB, with overlapping ownership
paths. Native wide allocations release at close. Reachable
PyPy storage grows about 142 KB across the replay, including
26 KB in arrays of GC references. The CFFI data count falls
from 37 to 22 after close while module dictionaries retain
the invariant FFI objects. Controller cost is 10.694 wall
and 10.121 child CPU seconds. See
`70-child68-late-factor-profile-r1`.

Return addresses in the sampled packed PRAC interpreter
distinguish 182 multiply and 84 square samples across the
four-limb kernel and its outlined first row. Eleven
samples lack a resolved call site. Two isolated schedules
unroll the three remaining rows after the existing
zero-accumulator row. One also reduces callee-saved
register spills. Both pass the independent GMP oracle
on 69,120 operand pairs including alias checks.

Dependent multiplication and squaring chains on 64-,
68- and 69-digit moduli match each final residue. The
unrolled CPU ratios range from 0.990 to 1.033 and the
fewer-spills ratios from 0.988 to 1.035. The direction
varies across widths and operations. Retain the current
kernel. Controller cost is 2.943 wall and 1.632 child
CPU seconds with 216 clear thermal reads. See
`prac-four-row-loop-r1`.

###### Shorter transforms on 28-byte ECM moduli

A 68-digit miss and the stage-one curve-15 hit replay the
same 14 polynomial continuations on checked `151385d0`.
Five packed shapes account for 6.9–7.0% of clean target
CPU when priced by inclusive recorder time. Two are full
monic products. Their leading terms can be restored after
multiplying the lower coefficients at a shorter period.
Three coefficient windows admit exact cyclic convolution
because wrapped terms lie outside the returned range or
the period covers the full product. On both 223-bit moduli,
ordinary RNS product CPU ratios range from 0.337 to 0.816
against packing. Fixed-limb CRT gives 0.307 to 0.654. All
five shapes match the independent schoolbook oracle,
including the maximal-coefficient case.

Four interleaved fixed-work rounds per input preserve the
split, rank, caps and settled curves. Median CPU ratios
are 0.964/0.971 for the five short routes, 0.988/0.988
for fixed-limb CRT alone, and 0.944/0.955 for their
combination, in miss/hit order. Polynomial work changes
from 1,003,040,962 to 476,952,168 units when the selector
changes. Outer actions match.

The combined trial then uses 18 further 70-digit parents,
six with each of 66-, 67- and 68-digit first cofactors
and all 28 bytes wide. Both arms run the same original
ordered Suyama assignments and charged outer actions.
Both complete all 18 parents and find the same 11 ECM
splits. The paired target ECM CPU saving averages 9.53 ms
(95% interval 4.23–15.00). Fourteen calls reach F3 and
save 5.2% target CPU in aggregate. Over all 18, control
and trial take 3.655/3.483 target CPU seconds and
11.288/11.784 whole Factor wall seconds. The mean whole
wall saving is −27.57 ms (−110.27 to 18.38). The first
trial call stops in stage one with zero F3 work and adds
0.708 s whole wall, of which 0.688 s is outside target
ECM. It remains included in the reported pairs. Shared
SIQS recipe, binary, seed and worker counts match.

The selector remains experimental. The census, product,
fixed-search and complete-call controllers use 110.875
wall and 141.572 child CPU seconds in total, including
the first recorder check that rejected a valid per-owner
flush count. All 324 thermal reads report no warning.
See `70-child68-packed-shapes-r1/r2` and
`70-child68-short-rns-products-r1/replay-r1/factor-r1`.

###### Shared SIQS path confirmation at 66–68 digits

The same early-factor witness runs on the checked B4c
image with identical SIQS binaries at either previously
used or newly copied paths. Two clean whole calls on
new paths take 0.680 and 0.921 s. The old path takes
0.332 and 0.338 s. One traced path pair sees 151.9 ms
versus 0.6 ms in the first native SIQS `dlopen`, and
156.2 ms versus 157.5 ms in the common 59-digit search.
The load is a pre-ECM fallback availability check. The
owner closes before any search on that input. Later
parallel SIQS splits can change descendant visits and
their seed draws. The first measurements locate a
path-sensitive cost without reproducing every source
of the original whole-call variation.

The new three-arm comparison uses the same selected
SIQS paths and binaries in each fresh process. The 24
different 70-digit parents have eight 28-byte first
cofactors of each decimal width, 66 through 68. GMP-ECM
uses one persistent process per reached tier, six shallow
starts and up to 14 wide starts with the matched nominal
bounds, ordered sigmas and its automatic continuation.
Both native variants keep the 118,000-action cap. All
72 calls fully factor. Each arm finds the same 20 target
splits at the same tier and curve rank.

| Target ECM policy | Factor wall | Factor CPU | Target ECM CPU | Fresh process wall |
| --- | ---: | ---: | ---: | ---: |
| Checked B4c | 9.139 s | 19.879 s | 3.096 s | 23.689 s |
| Short transforms and fixed-limb CRT | 8.978 s | 19.813 s | 2.969 s | 23.561 s |
| GMP-ECM 7.0.7 | 11.877 s | 22.700 s | 5.754 s | 26.533 s |

Mean paired Factor wall saving for the trial is 6.71 ms
against B4c (95% interval 2.28–10.83) and 120.79 ms
against GMP-ECM (72.81–172.78). Mean target CPU saving
against B4c is 5.29 ms (2.56–8.11). Whole Factor CPU
direction remains uncertain. Controller cost is 75.023
wall and 106.504 child CPU seconds with 144 clear thermal
reads. See `70-child68-short-rns-shared-factor-r1`.

The new CPU and heap capture repeats the fixed late
factor six times with 681,090 outer actions in each
mode. Candidate clean/profiled/allocator CPU is
2.078/2.093/2.363 s. Native active stacks that include
RNS rise from 75/732 to 104/742 compared with the earlier
control capture. Retained continuation storage falls
from 1,743,033 to 1,564,775 B. Packed storage falls by
98,384 B and GMP allocations by 164,081 B on overlapping
retaining paths. The tracked native storage releases at
close. The diagnostic worker's extra imports increase
its PyPy baseline, limiting comparison to within-worker
retained growth. Controller cost is 12.415 wall and
11.807 child CPU seconds. See `70-child68-short-rns-profile-r1`.

Commit `04a2fe65` exposes `sized_child_short_transforms=True`
for the measured byte width. The committed-only build
reproduces all 48 checked native portfolio outcomes,
target actions and polynomial work receipts. Enabled
27- and 29-byte guards retain their ordinary RNS codec.
The 68-digit partial curve-15 factor still settles at
the original cap. Cancellation on a separate 28-byte
input saves 91,745 remaining units and resumes to the
same wide curve-six factor. The old setting rejects
that checkpoint.

The packaged selector matches independent schoolbook
products on all five shapes at 216, 217, 224 and 225
bits. It uses the measured short routes only inside the
byte-width range. Six source-bound reference rebuilds,
native arithmetic under UBSan, lint, 328 runner imports
and all 2,184 tests pass with 41 skips. The controllers
charge 383.351 wall and 565.143 child CPU seconds,
including two corrected local verifier failures. See
`qa-short-sized-transforms-04a2fe65-full-r1/r2/r3`.

###### Curve families after the first eight wide Suyama starts

Ten 28-byte cofactors from the natural
70-digit draws survive six shallow and eight wide Suyama
starts. Every scalar arm repeats that common prefix with
committed `04a2fe65`. Each suffix uses 80K/13M and the
28-byte polynomial codec under the same original
118,000-action ceiling. Costs cover the remaining search,
chart preparation and owner release. The split ordinary
control exactly matches the original unsplit search's
factors, outer actions and winning curve ranks.

| Suffix recipe | Splits out of ten | Aggregate suffix CPU |
| --- | ---: | ---: |
| Ordinary Suyama | 3 | 1.385 s |
| Independent translated Hessian | 4 | 1.470 s |
| Mapped EECM 2-by-8 | 2 | 1.367 s |
| Mapped JKL Edwards | 3 | 1.457 s |
| Rational Montgomery 2-by-8 | 1 | 1.541 s |
| Suyama-11 quotient | 2 | 1.682 s |
| GKL4 quotient | 2 | 1.553 s |
| Cd | 2 | 1.523 s |

Hessian shares two Suyama hits and adds two 21-digit
stage-two splits, both on the third suffix curve. It
misses a 24-digit factor found by Suyama on suffix
curve five. JKL Edwards and GKL4 also recover the
two added splits on different starts. On the ten
inputs, keep ordinary Suyama as the control and test
an explicitly mixed suffix at the same outer cap.
These are conditional ECM costs. The next comparison
must include the original parent and actual SIQS
handoff to establish the complete cost. All 80 cells
settle. Controller costs for the screen and its first
handoff-observation failure total 45.641 wall and
44.516 child CPU seconds, with 162 clear thermal reads.
See `child28-suffix-family-r1/r2`.

###### Mixed Suyama and Hessian suffix on original parents

Two schedules insert three independent translated Hessian
starts after eight or ten wide Suyama attempts and then
return to the next ordinary Suyama assignment. The original
118,000-action ceiling covers all work, including chart
setup. Every arm uses the packaged shorter-transform codec.
On the ten exploratory suffix inputs and two prefix guards,
all 36 original-parent calls fully factor. Ordinary Suyama,
Hessian after eight, and Hessian after ten split 5/6/6 target
cofactors in 11.012/9.931/9.964 s whole wall. Both mixed
policies gain the two Hessian factors and lose the late
24-digit Suyama hit. Take the ten-start schedule forward
because it preserves more early Suyama assignments. Mean
wall saving versus Suyama is 87 ms with a paired 95% interval
of −153 to 352 ms. See `child28-mixed-suffix-factor-r1`.

The disjoint confirmation includes 18 natural 28-byte
cofactors whose common prefix survives ten wide starts. It
also runs six earlier-hit guards, tabulated separately.
GMP-ECM 7.0.7 uses the same ordered Suyama prefix, up to
14 wide starts at 80K/13M, and its automatic continuation.
All arms open the same selected SIQS paths.

| Wide policy | ECM splits on 18 survivors | Complete | Factor wall | Factor CPU | Target ECM CPU |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ordinary B4c Suyama | 2 | 18 | 19.806 s | 54.624 s | 6.526 s |
| Three Hessian starts after ten | 0 | 18 | 21.523 s | 60.495 s | 6.805 s |
| GMP-ECM 7.0.7 | 3 | 18 | 24.506 s | 57.050 s | 12.067 s |

The mixed suffix misses both ordinary Suyama hits. It adds
95 ms mean whole wall relative to Suyama, with a paired 95%
interval of 15 to 214 ms. All three arms share the target
split on every early guard. One guard then stops at the
384 MiB memory limit in each arm, with the same unresolved
descendants. Retain ordinary Suyama at this cap. The trial
and confirmation use 43.933/97.488 wall and 90.741/206.799
child CPU seconds, with 216 clear thermal reads. See
`child28-mixed-suffix-holdout-r1`.

###### Quadratic stage two on the held-out GMP-only factor

The additional GMP-ECM split occurs at wide curve eight
on a natural 67-digit cofactor. The independent x-only
ladder agrees with its stage-one affine point. Automatic
and forced quadratic GMP-ECM recover the same 17-digit
factor in stage two. Forced linear and cubic miss with
the same effective rectangle. The point has prime order
20,873,441 modulo the factor. Squared giant and baby
indices 7,479,780 and 47,437 sum to a multiple of that
order. Native cubic at 13M, 14M and 16M misses. Cubic at
26M recovers the divisor.

An isolated quadratic pass selects the positive member
of each coprime residue pair that is 1 modulo six for
primary wheel 4,620 and auxiliary stride 13. Seeding each
residue class separately preserves the finite differences.
The centered quadratic geometry lacks this collision.
The new selector verifies 480 baby and 508 giant roots
and their polynomial remainder against exact affine
arithmetic. It recovers the original factor at nominal
B2=8M and 13M, charging 7,844 and 7,846 outer actions.
One replay at each depth costs 29.49 and 32.18 ms CPU.
The packaged cubic at 26M costs 38.15 ms on the same
start. These fixed-witness results establish coverage
for the proposed geometry. The effect on fresh search
yield and complete calls remains open. See
`child28-suffix-reference-gap-r1` and
`child28-positive-square-r1/r2/r3/r4`.

###### Fresh quadratic and cubic schedules at 66–68 digits

On 15 shared misses from five 28-byte cofactors, median
retained CPU per curve is 23.709 ms for positive quadratic
at 8M, 24.738 ms for cubic at 13M, 27.818 ms for quadratic
at 13M and 32.867 ms for cubic at 26M. The schedules share
80K stage one and the ordered Suyama starts. The separate
coverage witness recovers the same factor with either the
8M quadratic pass, 26M cubic or the mixed schedule.

A new uniform draw of 640 70-digit parents yields 71
first 28-byte ECM admissions (29, 22 and 20 at decimal
widths 66, 67 and 68). The measured admission share is
11.1% (95% Wilson interval 8.9%–13.8%). The first six
admissions per width enter complete comparisons. Every
arm keeps the selected SIQS paths, six shallow starts,
ordered wide Suyama sigmas and the 118,000-action cap.
The mixed arm uses 8M quadratic on wide ranks seven to
ten and 13M cubic on the other ranks. The witness is
measured separately from the following totals.

| Wide schedule | Target splits | Complete | Factor wall | Factor CPU | Target ECM CPU |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cubic 13M | 13 | 18/18 | 8.080 s | 19.026 s | 2.869 s |
| Positive quadratic 8M | 12 | 18/18 | 8.909 s | 21.745 s | 3.037 s |
| Cubic 26M | 13 | 18/18 | 8.836 s | 19.878 s | 3.618 s |
| Mixed cubic and quadratic | 13 | 18/18 | 8.109 s | 19.116 s | 2.889 s |

Full quadratic misses the 21-digit factor that cubic
finds at wide rank three. Mixed preserves all 13 target
factors. The paired mean wall saving for mixed versus
cubic 13M is −1.59 ms (95% interval −3.88 to +0.57).
A disjoint ECM-only comparison on the remaining 53
admissions finds the same 36 factors and 17 misses in
each arm. Cubic and mixed use 7.946 and 7.953 s CPU.
Mean paired CPU saving for mixed is −0.13 ms (95%
interval −1.51 to +1.02). Keep 13M cubic in the packaged
route. The mixed schedule's coverage advantage is
confined to the original witness in these measurements.

The controllers use 118.206 wall and 164.315 child CPU
seconds with 270 clear thermal reads, including the
first miss-cost worker's import failure before search.
See `child28-positive-square-cost-r1/r2`,
`70-stage-two-census-r1`, `child28-stage-two-portfolios-r1`
and `child28-stage-two-coverage-r1`.

#### CPU and ownership cost of a four-curve Hessian miss

The first settled 60-digit four-curve Hessian miss is
replayed 36 times per mode. Every replay keeps 31,372
charged actions and 230,164,210 polynomial work. Native
work excludes the four actions used by the checked
chart preparation. Fresh owners use 1.331 wall and
4.659 CPU seconds. One retained owner uses 1.129 wall
and 4.402 CPU seconds. Reusing it saves 5.6 ms per wave
in the retained interpreter, including saved setup and
drain costs.

The sample and allocation modes add 1.8% and 68.7% CPU
respectively to the fresh-owner replay. Of 2,121 active
lane samples, 1,242 include translated PRAC and 863
include the polynomial continuation. The latter
includes 515 tree samples. On the coordinator, 19 of
25 plan creation samples include PRAC program compilation.
Retained native allocations include 7.01 MB below wide
continuation, with 4.01 MB inclusive below the baby
tree and 71,680 B in shared transform tables. The
tracked native allocations release on owner close.
Reachable PyPy storage rises about 50 KB, mainly in
arrays of object references, while the counted FFI
object population is unchanged across the snapshots.
The controller uses 10.198 wall and 25.190 child CPU
seconds. See `60-p20-wave-owner-profile-r1`.

#### Prebuilt PRAC programs for the 80K one-wave plan

An isolated build generates the 80K stage-one table
using Factor's current compiler. Both timing arms run
in the same experimental library and differ only in
whether plan construction compiles or copies the
stage-one arrays. The verifier compares 7,837 prime
powers and 145,710 opcodes byte for byte, plus
continuation fields at two geometries and two codecs.
It also checks alternate bounds, the ladder path and
invalid geometries. A four-lane miss interrupted with
a prebuilt plan resumes and exactly completes under
the compiled-plan arm.

Two interleaved blocks per arm each replay the same
60-digit miss 36 times. Mean setup per wave falls
from 4.55 to 3.16 ms. Mean complete wave wall falls
from 36.95 to 35.95 ms with identical paid work.
The paired Factor replay uses all 16 prior 60- and
70-digit Hessian inputs. Both arms fully factor every
input, preserving all four hit ranks, accepted
continuation work and matched SIQS identities.

| Width | Compiled Factor wall | Prebuilt Factor wall | Recorded ECM wall, compiled / prebuilt |
| --- | ---: | ---: | ---: |
| 60 digits | 1.767 s | 1.761 s | 0.350 / 0.338 s |
| 70 digits | 6.603 s | 6.590 s | 0.381 / 0.371 s |

The ECM stage is cheaper on all 16 paired replays.
Whole-call savings are small and mixed per input.
The isolated library grows from 197,480 to 362,792
bytes relative to the committed build. The prototype
stays isolated at this measured tradeoff. All 32
Factor calls settle with no resource stops. The
controller uses 33.488 wall and 142.550 child CPU
seconds. See `prebuilt-prac-plan-r1`.

#### Four-limb Hessian PRAC dispatch and coefficient reuse

Two isolated images from `223c7f1b` each select the
control and candidate in the same binary. The first
selects the existing ARM64 four-limb product once per
PRAC program. The second retains the general product
dispatch and reuses the translated coefficient times
the projective Z coordinate across ordinary differential
additions that share an input. Its first addition computes
the cached product, and other PRAC rules invalidate it.
Both candidates use the existing relaxed residue range
for moduli below 2^250 and retain the ordinary path elsewhere.

Each candidate passes 2,048 exact packed, in-place PRAC
comparisons under UBSan, including inputs on both sides
of the headroom guard. A stopped four-curve run resumes
under the ordinary arithmetic. Two blocks per arm each
replay the same four-curve 60-digit miss 36 times with
fresh owners in a retained interpreter. All waves use
31,372 native actions and 230,164,210 polynomial work.

| Candidate | Fixed replay wall, control / candidate | Fixed replay CPU, control / candidate |
| --- | ---: | ---: |
| Four-limb dispatch | 1.318 / 1.306 s | 4.637 / 4.608 s |
| Coefficient reuse | 1.340 / 1.340 s | 4.676 / 4.575 s |

Each image then replays the eight 60-digit four-curve,
eight 70-digit four-curve, and eight disjoint 70-digit
eight-curve inputs from the earlier p20 comparisons.
All runs preserve factors, accepted ranks and polynomial
search work. Shared misses retain the same SIQS routing,
recipe, seed and worker count.

| Candidate | 60 digits, four curves | 70 digits, four curves | 70 digits, eight curves |
| --- | ---: | ---: | ---: |
| Four-limb dispatch | 1.787 / 1.769 s | 6.629 / 6.635 s | 2.606 / 2.591 s |
| Coefficient reuse | 1.782 / 1.803 s | 6.740 / 6.780 s | 2.646 / 2.656 s |

Times are aggregate Factor wall, control then candidate.
Coefficient reuse lowers fixed-work CPU by 2.2% and
lowers ECM wall by a paired median of 1.06 ms on the
eight-curve inputs. Whole-call differences are mixed per
input. Both candidates stay isolated. The two controllers
settle 96 full calls with no censoring and use 94.699
wall and 361.875 child CPU seconds. See
`translated-prac4-dispatch-r1` and
`translated-prac-beta-anchor-r1`.

#### Applicability on uniform 80-digit inputs

A separate draw of 192 exact-width integers uses the current
committed executable to observe its first ECM boundary.
Four inputs reach native-SIQS-eligible 80-digit roots and
three reach eligible children. Another 137 first reach
children outside that native pretest admission and 48
finish in preprocessing. The probe stops at the first ECM
request, so it estimates applicability of an exact-root
proposal. It provides no estimate of complete-factorization
latency across the uniform workload. The controller uses
7.239 wall and 7.142 child CPU seconds. See
`uniform-80-root-admission-r1`.

#### Complete replay of the four uniform root admissions

All four observed root admissions from the uniform draw run
on the same committed image under five bounded Factor
policies. The mixed and pure Hessian arms use the same
low tier, and the mixed arm substitutes eight mapped Edwards
starts at 80K/65M after the first twelve Hessian starts.
GMP-ECM uses twenty 80K/13M starts and its automatic
continuation. The automatic control keeps the installed
whole portfolio. The four experimental root routes require
actual native-SIQS admission and keep automatic descendants.

| Root policy | Complete | Paid Factor wall | Paid Factor CPU |
| --- | ---: | ---: | ---: |
| Automatic | 1/4 | 7.270 s | 22.602 s |
| Pure Hessian | 1/4 | 7.179 s | 22.318 s |
| Mixed Hessian and Edwards | 1/4 | 13.915 s | 81.104 s |
| GMP-ECM 7.0.7 | 1/4 | 7.495 s | 22.609 s |
| Immediate native SIQS | 2/4 | 32.168 s | 259.497 s |

The paid totals include incomplete outcomes. Three roots
expose composite descendants at 59, 64 and 71 digits under
the automatic policy. Pure Hessian and GMP-ECM recover the
same 21-digit root factor at ranks 18 and 20. The mixed
policy misses it and reaches native SIQS on the full root.
The mixed policy reaches its Edwards suffix only on that
miss. The four resource stops are RSS refusals after the
default descendant path attempts Python SIQS. One
immediate-SIQS call finishes a root whose ECM routes leave
the 64-digit descendant. The first controller stops on an
incorrect unpack of the admission receipt before any valid
result. The corrected controller settles all 20 outcomes.
Combined charge is 72.448 wall and 412.002 child CPU seconds.
See `uniform-80-admitted-factor-r1/r2`.

#### Native SIQS on the observed composite descendants

Replaying the two parents that leave 59- and 64-digit
composites uses the existing numeric image with immediate
native SIQS admission at the child. All ten calls complete
instead of one of ten at the original child settings. On the
59-digit-child parent, automatic, Hessian and GMP-ECM finish
in 0.564, 0.593 and 0.692 s. The mixed policy spends 7.379 s
after missing root ECM and using the 80-digit native SIQS
recipe first. On the 64-digit-child parent, the four ECM
policies finish in 0.654–0.676 s. The immediate-root arm
takes 7.777 s. Native descent can expose different valid
intermediate factors under the same per-input budget.
One controller rebuilt default configuration from resolved
fields and lost automatic root admission. The corrected
controller preserves that intent. Combined charge is
29.003 wall and 201.177 child CPU seconds. See
`uniform-80-ranged-child-replay-r1/r2`.

On the third parent, the first ECM split leaves a 71-digit
composite. Its nested 42-digit residual is also composite.
Direct four-worker native SIQS replays split both at
unchanged bit-length interpolation. At 71 digits, numeric
and larger images take 1.869 and 1.709 s. At 42 digits, the
short and numeric images take 0.0177 and 0.0168 s. These
four measurements establish feasibility on the actual
residuals. See `uniform-80-offrange-child-feasibility-r1`.

An isolated routing extension adds 71 digits with the larger
image and 42 digits with the short image, both at four
workers. All five root policies now complete the third
parent. Automatic, mixed, GMP-ECM and Hessian take 1.963,
1.916, 1.949 and 1.910 s. The immediate-root path takes
7.088 s. The automatic and mixed variants traverse both
new child widths. GMP-ECM and Hessian traverse 71 and 50
digits after obtaining a different intermediate split.
Four fresh balanced children also complete, two at each new
width, reaching the intended image. Every complete result
reconstructs and all tracked native workers drain. The
initial validator expected a fixed split order. A revised
validator checks the published factors and actual widths,
preserves the three executed calls and runs the six remaining
calls. The two controllers use 19.851 wall and 99.894 child
CPU seconds. See `uniform-80-offrange-child-factor-r1/r2`.

#### Committed extended-range route and first 71-digit admissions

The separately selected `native-siqs-extended-range-child-pretest`
mode packages the two added widths in `40693a5c`. The
committed-only image passes native builds, UBSan, prepared
bindings and resume checks, lint, 328 benchmark imports,
and the 2,165-test suite with 41 optional skips. Five exact
parent replays reach the intended 42- or 71-digit native
image and verify saved configuration and cleanup. The first
QA verifier pointed at the wrong fixture directory. The
continuation preserves the completed builds and runs the
corrected real-route check and untouched suite. See
`qa-extended-range-child-40693a5c-full-r1/r2`.

All five previously untimed parents whose first ECM
cofactor is an odd 71-digit child from the same uniform
draw compare the prior and extended range modes with the
same zero pretest allowance. The prior mode runs ordinary
ECM on the 71-digit child. The extended mode admits
immediate native SIQS there. The actual first cofactor
agrees with the frozen boundary in all ten calls.

| Child policy | Complete | Paid Factor wall | Paid Factor CPU |
| --- | ---: | ---: | ---: |
| Prior range, automatic ECM on 71 | 4/5 | 1.961 s | 5.761 s |
| Extended range, immediate SIQS on 71 | 5/5 | 9.558 s | 35.073 s |

The prior range settles the four common completions in
0.163–0.500 s through early ECM work and a 62-digit
handoff on one input. Immediate SIQS completes those four
in 1.587–2.515 s. The remaining 71-digit cofactor needs
2.141 s with native SIQS and a subsequent 49-digit
handoff. The prior range spends 0.754 s and reproduces
the unresolved 71-digit cofactor. All outputs reconstruct
and the admitted native loops drain. Controller cost is
13.403 wall and 42.614 child CPU seconds. See
`uniform-80-first-71-child-r1`.

The same five admissions then price two automatic pretest
caps and one explicit B4c cap. The B4c child schedule uses
six 200/7,700 curves followed by up to 24 at 80K/13M
with four native lanes. The 118,000-work allowance is shared
with setup and continuation. Every noncandidate descendant
stays under the automatic executor and configured child
allocation.

| Pretest with extended native range | Complete | Paid Factor wall | Paid Factor CPU |
| --- | ---: | ---: | ---: |
| Automatic ECM, 48,000 work | 4/5 | 10.187 s | 37.071 s |
| Automatic ECM, 118,000 work | 4/5 | 10.241 s | 37.124 s |
| B4c, 118,000 work | 5/5 | 3.292 s | 10.600 s |

B4c finds the first four child factors on wide ranks 1, 12,
6 and 1. One needs the later 62-digit SIQS handoff. The
remaining child exhausts exactly 118,000 work and completes
through native SIQS at 71 and 49 digits. Both capped
automatic policies send the first child to SIQS on every
input and leave a 46-digit descendant on the fifth.
All 15 calls reconstruct without a resource stop.
Controller cost is 26.743 wall and 87.671 child CPU seconds.
This is calibration on the retained five admissions. The
118,000-work option is a B4c policy candidate for disjoint
confirmation. See `uniform-80-first-71-allowance-r1`.

#### Disjoint 71-digit pretest confirmation

A new draw of 384 uniform 80-digit integers yields 20 odd
71-digit first ECM children. The first 12 admissions in draw
order form the held-out panel on committed executable
`40693a5c`. All arms share the parent search. B4c uses its
118,000-work cap, six shallow starts at 200/7,700 and up to
24 wide starts at 80K/13M with four native lanes. GMP-ECM
7.0.7 uses the same ordered first six shallow and twelve
wide sigmas at the same nominal bounds, with four wide
processes and automatic stage two. Native continuation uses
cubic RNS, wheel 6,930 and block 720.

| Child policy | Complete | Paid Factor wall | Paid Factor CPU | Cold child wall |
| --- | ---: | ---: | ---: | ---: |
| B4c pretest plus native SIQS | 12/12 | 8.589 s | 25.795 s | 11.091 s |
| GMP-ECM pretest plus native SIQS | 12/12 | 9.121 s | 27.916 s | 11.612 s |
| Immediate native SIQS | 12/12 | 23.911 s | 86.128 s | 26.398 s |
| Prior range with automatic ECM | 7/12 | 11.181 s | 34.961 s | 13.648 s |

Both explicit pretests split the same nine children at the
same ranks. On each of the three misses both settle twelve
wide starts. Every pair then follows identical native SIQS
visits by modulus, image, seed and worker count. B4c uses
5.8% less aggregate Factor wall and 7.6% less CPU than the
GMP-ECM policy. Paired Factor wall savings range from
5.4 to 91.9 ms, with a median of 35.1 ms. The figures apply
to these admitted children and measured continuation policies.
All 48 calls reconstruct. The controller uses 63.570 wall
and 185.027 child CPU seconds. See
`uniform-80-71-holdout-census-r1` and
`uniform-80-71-holdout-factor-r1`.

#### Neighboring allowances on the reserved admissions

The eight remaining admissions compare 118,000 work at
80K/13M with 158,000 work at the same bounds, and with
118,000 work at 25K/13M. Curve identities are held fixed.
All three arms complete eight of eight and find the same
five ECM splits. Paid Factor wall and CPU seconds are
7.598 and 23.294 for the control, 7.639 and 23.697 for
the longer allowance, and 7.691 and 23.551 for lower
B1. The lower B1 reduces the charged work but traverses
all 24 wide curves on misses. The control stays at
80K/13M and 118,000 work. All 24 calls validate. The
controller uses 28.518 wall and 75.857 child CPU seconds.
See `uniform-80-71-neighbor-factor-r1`.

An exact replay of a shared miss isolates the twelve
settled wide curves. It uses 94,116 stage-one and other
outer actions versus 113,590 under the cap, with identical
stage-two work. Six shallow starts account separately for
4,410 actions. CPU sampling adds 1.1% overhead and malloc
logging 54.5% on identical work. Active lane stacks include
both stage-one PRAC and stage-two trees. About 7.24 MB
is retained below the wide phase, including 4.11 MB below
the baby tree. Shared tables retain 81,920 bytes. The tracked
native allocations release at owner close. See
`uniform-80-71-wide-profile-r1`.

#### Exact twelve-wide-curve cutoff on retained inputs

An isolated explicit curve cap replays all six observed
misses and both rank-10 hits from the two panels. The
cap permits six shallow and twelve wide starts, with the
same sigmas and 118,000-work guard. It preserves both
hits, all complete factorizations, stage-two work including
discarded work, and every SIQS handoff. On each miss it
uses 98,526 actions instead of 118,000, a 16.5% saving.
Paid Factor wall and CPU across all eight replays fall from
11.816 and 41.310 s to 11.561 and 40.530 s. All eight
paired wall changes favor the cutoff by 2.0–121.9 ms.
The controller settles all 16 calls in 27.306 wall and
85.547 child CPU seconds. Results apply to the selected
replays. Fresh coverage and saved-policy integration
remain open. See `uniform-80-71-exact-prefix-factor-r1`.

#### Fresh comparison of the twelve-wide-curve cutoff

An independent draw of 576 uniform 80-digit integers yields
22 odd 71-digit first ECM children. All 22 enter the paired
Factor comparison in draw order on committed executable
`40693a5c`. Both arms keep the same ordered starts, bounds
and 118,000-work guard. The cutoff stops after at most six
shallow and twelve wide starts.

| 71-digit ECM pretest | ECM splits | Complete | Paid Factor wall | Paid Factor CPU |
| --- | ---: | ---: | ---: | ---: |
| 118,000 work | 14/22 | 21/22 | 21.554 s | 71.571 s |
| Exact curve cutoff and 118,000-work guard | 14/22 | 22/22 | 19.895 s | 66.025 s |

The 14 splits agree in divisor and rank. One hit has the
same accepted continuation work with different discarded
work. Each of the eight misses saves 19,474 charged actions
and preserves the same twelve settled wide starts and
continuation work. Among the 21 common completions, paid
Factor wall falls from 18.841 to 17.597 s. Recorded ECM wall
falls from 2.403 to 2.294 s and SIQS wall falls from 14.603
to 13.485 s. The downstream variance limits attribution of
the whole-call difference to ECM.

On the additional completion, both ECM arms miss and hand
the same cofactor and seed to native SIQS. The parallel
SIQS runs expose different proper divisors. The cutoff
run reaches the supported 42-digit child, and the work-cap
run exhausts the unresolved 48-digit child outside this
mode's range. This case establishes a downstream routing gap.
All 44 calls reconstruct with zero resource stops. The
census and comparison use 21.612 and 52.324 controller
wall seconds, respectively. See
`uniform-80-71-prefix-confirm-r1`.

Committed `c512a248` exposes the prefix through the explicit
reference executor. A native Factor replay preserves the
rank-10 hit and hands a shared miss to the four-worker SIQS
image after six shallow and twelve wide starts. An interrupted
native batch resumes to the same prefix. The committed
builds, UBSan, lint, 328 imports and 2,167-test suite pass with
41 optional skips. The original QA controller loses access to
a transient process during the suite. A separate bounded
continuation preserves the completed checks and runs the
untouched suite from the same archive. See
`qa-extended-child-prefix-c512a248-full-r1` and `-full-r2`.

#### Short SIQS on the observed 48-digit descendant

The exact unresolved 48-digit descendant is embedded in
an 80-digit parent with a known power of two, so actual
Factor calls reach the same cofactor boundary. The
extended route uses automatic ECM and completes in
0.574 wall and 2.193 CPU seconds. An isolated extension
of its admission predicate hands off immediately to the
existing four-worker short SIQS image and completes in
0.078 wall and 0.136 CPU seconds. The native SIQS stage
uses 0.028 wall seconds and fully drains. Both calls
verify the same factors. The embedding changes the
ancestor history and permits a controlled replay of the
48-digit child. See `48-after-71-handoff-r1`.

#### Native SIQS after ECM exhaustion on 72–77-digit children

Two retained uniform draws of 192 and 384 80-digit integers
observe 176 first ECM children at 72–77 digits. Counts by
width are 21, 37, 29, 35, 27 and 27. The first case at each
width from each draw enters a paired feasibility test. The
control uses the existing short-descendant mode on `223c7f1b`.
A prototype admits the four-thread larger native SIQS image
at those six child widths with a zero ECM pretest.

Immediate native SIQS completes 12/12 in 46.476 s total.
The control completes 7/12 in 11.804 s including the
unfinished calls. On the seven shared completions, the
control uses 3.501 s versus 24.070 s with immediate SIQS.
Two control calls hit the RSS limit in Python SIQS.

A second paired trial preserves ordinary ECM on the first
child and invokes native SIQS at that width after schedule
exhaustion. The curve manifests, completed counts and
outcomes agree across all twelve pairs. All five misses
exhaust the same 140 curves with identical native operation
counts. Parallel work on hit paths can vary before drain.

| Policy | Complete | Paid Factor wall | Paid Factor CPU |
| --- | ---: | ---: | ---: |
| Repeat control | 7/12 | 11.578 s | 36.585 s |
| Native SIQS after ECM exhaustion | 12/12 | 29.687 s | 109.405 s |

The seven shared completions cost 3.415 s on the repeat
control and 3.378 s with the late fallback. The five rescued
parents complete in 3.617–6.487 s. Two control RSS stops
recur. All returned factors and unresolved cofactors
reconstruct, and every native SIQS visit drains. The
controllers use 109.528 wall and 364.739 child CPU seconds.
These are retained uniform admissions selected by child width.
The benchmark-only fallback advances to confirmation on
unused admissions. See `uniform-80-middle-child-feasibility-r1`
and `uniform-80-middle-child-fallback-r1`.

#### Held-out late SIQS handoff at 72–77 digits

The next two unused admissions at each width from each
uniform draw yield 24 independent parents, with four per
width. Both arms replay the same ordinary ECM search.
The candidate invokes four-thread native SIQS only after
the admitted child's ordinary schedule exhausts.

| Policy | Complete | Paid Factor wall | Paid Factor CPU | Cold process wall |
| --- | ---: | ---: | ---: | ---: |
| Current short-descendant policy | 14/24 | 23.007 s | 73.415 s | 27.642 s |
| Native SIQS after ECM exhaustion | 24/24 | 58.409 s | 213.597 s | 62.959 s |

The candidate adds ten completions and loses none
(two-sided exact paired p=0.00195). All 24 pairs match
the reached ECM search identity. The 14 shared
completions cost 7.395 s under the current route and
7.470 s with late SIQS. The ten rescued parents cost
3.028–7.171 s, with cases at all six widths. Three
control calls hit the RSS limit in Python SIQS.
All results reconstruct. This confirms higher
bounded completion in the held-out admission panel.
The controller uses 91.441 wall and 296.448 child
CPU seconds. See `uniform-80-middle-child-holdout-r1`.

#### SIQS worker count after the exhausted 72–77-digit schedule

Six retained native handoffs cover the measured child
widths. Each parent uses committed executable `dd37979f`
and the complete 140-curve incumbent ECM schedule. The
three arms hold the larger SIQS image, input seed and
interpolated numerical recipe fixed while varying workers.

| SIQS workers | Complete | Paid Factor wall | Paid Factor CPU | SIQS wall |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 6/6 | 28.137 s | 107.671 s | 23.152 s |
| 8 | 6/6 | 21.383 s | 139.229 s | 16.532 s |
| 10 | 6/6 | 20.566 s | 148.775 s | 15.479 s |

Both wider teams improve wall on every paired call.
Ten workers lead on five cases, with eight ahead by
0.527 s on the 75-digit child. Their aggregate Factor
wall is 27% and 24% lower than with four workers,
respectively, with 38% and 29% more CPU. Sieve positions
differ by less than 0.1% per pair. All 18 calls reconstruct
and match the reached ECM search identities. The
controller uses 73.988 wall and 399.407 child CPU seconds
with zero censoring. See
`uniform-80-middle-child-worker-screen-r1`.

#### Fresh SIQS worker comparison at 72–77 digits

Twenty-four unused parents contribute four first ECM
admissions per width. All 72 calls complete. The reached
ECM search and per-target SIQS interpolation agree across
arms. Six parents hand off at the measured width and
18 split there during ECM in every arm.

| SIQS workers | All-parent wall | All-parent CPU | Six handoff calls | Eighteen non-handoff calls |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 37.236 s | 132.127 s | 27.653 s | 9.583 s |
| 8 | 30.909 s | 163.502 s | 21.308 s | 9.602 s |
| 10 | 29.465 s | 171.037 s | 19.769 s | 9.695 s |

Ten workers lead every paired handoff. Mean wall savings
are 1.314 s against four (paired 95% interval 0.990 to
1.643 s) and 0.256 s against eight (0.175 to 0.340 s).
Actual held-out handoffs occur at 72, 74, 75 and 76
digits. The retained screen covers all six widths. The
ten-worker recipe uses a distinct explicit allocation mode.
The controller uses 113.034 wall and 481.251 child CPU
seconds with no resource stops. See
`uniform-80-middle-child-worker-holdout-r1`.

#### Shorter ECM prefixes before the ten-worker handoff

Twelve retained parents include all six misses from the
worker holdout and one hit per width, choosing the largest
previously recorded completed ECM count at each width.
All three arms use the same ten-worker SIQS policy. The
shorter allowance retains 10 curves at 200/7,700, 30 at
2K/81K, and the first 56 of the 100 at 10K/554K. The
matching B4c arm uses the same ordered Suyama starts
and bounds. Eight native lanes run ARM64 PRAC and
paired-210 continuation in B4c. The incumbent uses its
classical continuation.

| ECM policy | Target ECM splits | Target ECM wall | Complete Factor wall | Factor CPU |
| --- | ---: | ---: | ---: | ---: |
| Incumbent 140 | 6/12 | 4.892 s | 23.052 s | 155.189 s |
| Incumbent 96 | 5/12 | 3.093 s | 22.489 s | 158.863 s |
| B4c reference 96 | 5/12 | 0.705 s | 19.496 s | 147.460 s |

Both 96-curve arms hand off one extra input after
missing the full incumbent split at ordinal 110. B4c
keeps the other five splits and settles three earlier
than the incumbent at the same allowance. On the six
common misses, B4c spends 0.475 s in ECM versus 2.275 s
for the incumbent prefix. The two whole-call totals are
16.565 and 18.568 s on those misses. This calibration
supports an equal 140-start comparison for B4c. All
36 runs reconstruct and complete. The controller uses
74.239 wall and 470.304 child CPU seconds. See
`uniform-80-middle-child-ecm-depth-r1`.

#### Full 140-start ECM comparison against GMP-ECM

Twenty-four unused 80-digit parents contribute four
first admissions per width at 72–77 digits. B4a, B4c and
GMP-ECM 7.0.7 share the same ordered Suyama starts and
three numerical tiers with 10, 30 and 100 starts. B4a
uses eight lanes with classical continuation. B4c uses
eight lanes with ARM64 PRAC and paired-210 continuation.
GMP-ECM uses eight persistent processes within each tier
and its automatic continuation. All shared handoffs use
the packaged ten-worker native SIQS mode and match the
numerical parameters and seed for that cofactor.

| ECM policy | Target splits | Recorded target ECM wall | Complete Factor wall | Factor CPU | Cold process wall |
| --- | ---: | ---: | ---: | ---: | ---: |
| B4c reference | 11/24 | 2.430 s | 42.101 s | 310.209 s | 47.910 s |
| GMP-ECM | 11/24 | 3.656 s | 43.254 s | 313.432 s | 49.107 s |
| B4a incumbent | 11/24 | 10.330 s | 50.966 s | 348.498 s | 56.741 s |

All three policies split the same eleven targets.
B4c and GMP-ECM find those splits at identical ordinals.
On the 13 shared misses, the recorded ECM phases take
1.936, 2.673 and 8.572 s, respectively. B4c saves a mean
0.369 s per parent versus B4a (paired 95% interval 0.243
to 0.500 s), and 0.048 s versus GMP-ECM (−0.037 to 0.121 s).
The latter complete-call ranking remains uncertain.
The B4a phase timer begins at native whole-curve entry.
B4c and GMP-ECM phase timers include their tier setup.
The whole-call comparison includes every implementation’s
preparation, handoff and cleanup.

On the separate retained witness, B4a and B4c recover
the split at ordinal 110. GMP-ECM finds it in stage two
at ordinal 67. The complete calls take 0.734, 0.327 and
0.342 s, respectively. All 75 calls fully factor and
reconstruct, with no censoring. The controller uses
157.449 wall and 994.958 child CPU seconds. See
`uniform-80-middle-child-full-ecm-match-r1`.

#### Packaged 140-start B4c route

Commit `e237261a` exposes the scoped B4c route as
`native-siqs-72-77-child-reference-ecm`. It uses the
same manifest assignments as the matched B4a comparison.
The committed-only checks reproduce the rank-110 hit,
then exhaust all 140 starts on one held-out input at each
of the six widths. The eight ECM workers release their
state before each ten-worker native SIQS handoff. All
seven parents fully factor. A separate rank-132 case
resumes from an interrupted native tier and fully factors
with the same winning prefix and restored ledger.

Validation covers native builds, UBSan, lint, 328 runner
imports and 2,175 tests with 41 skips. The whole suite
could not invoke `ps` in the host observer test. That
individual test passes with process inspection on the same
checkout. See `qa-reference-late-child-e237261a-full-r1/r2/r3`.

The packaged replay reuses the 24 matched parents. Both
Factor engines run through their explicit allocation modes.
The GMP-ECM arm uses the pinned reference receiver only at
the target child. All arms preserve the original complete
factor multisets, the same eleven target hits and the same
thirteen ten-worker native SIQS handoffs.

| ECM policy | Complete | Target splits | Factor wall | Factor CPU | Cold process wall |
| --- | ---: | ---: | ---: | ---: | ---: |
| B4c reference | 24/24 | 11/24 | 36.725 s | 272.577 s | 40.322 s |
| GMP-ECM 7.0.7 | 24/24 | 11/24 | 38.798 s | 282.066 s | 42.362 s |
| B4a incumbent | 24/24 | 11/24 | 45.846 s | 312.016 s | 49.469 s |

B4c has lower wall on every pair in the replay. Its
mean saving is 0.086 s per parent versus GMP-ECM
(paired 95% interval 0.059–0.120) and 0.380 s versus
B4a (0.286–0.470). The original comparison on these
inputs had an interval spanning zero versus GMP-ECM.
The separate late witness retains the B4c rank-110 and
GMP-ECM rank-67 splits. Its complete walls are 0.326 s
for B4c, 0.342 for GMP-ECM and 0.734 for B4a. All 75
calls complete. The controller uses 135.313 wall and
882.562 child CPU seconds. See
`packaged-late-child-ecm-compare-r1`.

#### Extra ECM after the 140-start schedule

On committed executable `04a2fe65`, all 13 retained
misses replay their original 140-start assignment stream.
Three candidate tails each have up to 16 new Suyama starts
in eight native lanes. The candidates share the new sigmas.
The shallow plan uses paired wheel 630. The two deeper
plans use cubic RNS with wheel and block 2,310/240 or
6,930/720. The unchanged target native SIQS previously
used a combined 34.748 wall seconds on these misses.

| Extra bounds | Target splits | Added ECM wall | Added ECM CPU |
| --- | ---: | ---: | ---: |
| 10K/611K | 0/13 | 0.276 s | 1.242 s |
| 40K/3M | 1/13 | 0.776 s | 4.812 s |
| 80K/13M | 1/13 | 1.446 s | 8.402 s |

Both deeper plans find the same 21-digit factor on
extra curve 15. In a separate full-parent replay, the
40K/3M tail bypasses target SIQS and completes in
0.322 s versus 1.588 s for packaged B4c and 1.639 s
for pinned GMP-ECM 7.0.7.

Eighteen unused parents from the two earlier uniform
80-digit draws supply three first 72–77-digit admissions
per width. The three arms use the same 140-start Suyama
prefix, native SIQS paths and matched handoff numerics.
GMP-ECM uses automatic continuation. Only the candidate
runs another 16 starts at 40K/3M upon full exhaustion.
The retained witness is separate from the following totals.

| Target policy | ECM splits | Complete | Factor wall | Factor CPU | Cold process wall |
| --- | ---: | ---: | ---: | ---: | ---: |
| Packaged B4c | 12/18 | 18/18 | 17.966 s | 125.954 s | 20.752 s |
| B4c plus 40K/3M tail | 13/18 | 18/18 | 16.813 s | 115.261 s | 19.608 s |
| GMP-ECM 7.0.7 | 12/18 | 18/18 | 18.821 s | 129.237 s | 21.614 s |

The five tail misses and one hit use 0.361 added wall
and 2.244 CPU seconds. The hit finds a 23-digit factor
in stage two of the first extra curve on a 73-digit
cofactor. Full parent wall falls from 1.688 to 0.215 s
on that input. The two baseline arms find the same 12
factors, at matching ordinals on ten of those inputs.
Mean paired wall savings per parent are 0.047 s for
packaged B4c versus GMP-ECM (95% interval 0.038–0.057 s)
and 0.064 s for the tail versus packaged B4c (−0.030 to
0.235 s). The tail gains a fresh split. Its aggregate
lead over packaged B4c warrants independent confirmation.
Keep the packaged 140-start schedule for now.

All 57 full calls reconstruct and settle with no resource
stops. The screen and full comparison use 85.933 wall and
457.249 child CPU seconds with 198 clear thermal reads,
including the first screen's rejected polynomial geometry.
See `middle-child-tail-screen-r1/r2` and
`middle-child-tail-factor-r1`.

##### Fresh confirmation on ordinary 140-start misses

A separate uniform draw of 320 80-digit parents observes
83 first eligible 72–77-digit cofactors. The current
packaged prefix splits 60 and exhausts on 23. The other
parents include 128 direct SIQS routes, 29 other ECM
routes, 79 preprocessing completions and one prime.
The census executes only the packaged prefix at the
eligible targets and does no SIQS search. It retains all
23 misses, one fewer than the planned 24, and the first
ordinary hit at each width as six bypass controls.

In fresh processes, both native policies replay the same
prefix factors and manifests. On shared target SIQS
visits they use the same seed, numerical recipe, image and
ten-worker team. The unchanged 40K/3M extension engages
only after all 140 ordinary starts exhaust.

| Policy on the 23 misses | Complete | Tail splits | Factor wall | Factor CPU | Cold process wall |
| --- | ---: | ---: | ---: | ---: | ---: |
| Packaged B4c | 23/23 | 0 | 65.145 s | 541.458 s | 68.740 s |
| B4c plus 40K/3M tail | 23/23 | 3 | 58.144 s | 478.297 s | 61.728 s |

The extension finds two 22-digit factors and one 26-digit
factor on 74-, 75- and 76-digit cofactors. All three
come from stage two, at extra ranks 12, 10 and 5 in
cofactor-width order. Each avoids target SIQS and saves
2.17–3.34 s of whole wall. Paid extension time across all
23 misses is 1.439 wall and 8.895 CPU seconds. Mean paired
cold wall saving is 0.305 s per ordinary miss (95%
interval −0.043 to 0.720 s). The aggregate gain depends on
three successes and the interval still spans zero.

All six guards factor in both arms without reaching the
extension. Whole wall is 1.940 s ordinary and 1.937 s
with the extension enabled. The census also retains two
ordinary factors at curve 111 and 119, beyond the earlier
96-curve alternative. Keep the packaged policy while
quantifying the additional stage-two search cost.
All 58 whole calls reconstruct with no resource stops.
The two controllers use 155.479 wall and 1,073.892 child
CPU seconds with 156 clear thermal readings. See
`middle-child-tail-confirm-census-r1` and
`middle-child-tail-confirm-factor-r1`.

The bounds replay keeps B2=3M, wheel 2,310, block 240,
the eight-lane team and every recorded tail sigma. It
uses all five verified 40K hits and one retained miss
per width from the independent confirmation. The 40K
control reproduces every factor and rank and the exact
paid work on all six misses.

| B1 | Retained splits out of five | Median wall on six shared misses | Median CPU on six shared misses |
| --- | ---: | ---: | ---: |
| 10K | 1 | 38.5 ms | 234.4 ms |
| 25K | 3 | 48.3 ms | 277.6 ms |
| 40K | 5 | 56.1 ms | 334.0 ms |

The p26 at rank 10 survives both lower bounds. At
25K the p22 at rank five survives and the other p22
moves from rank 12 to 13. Neither lower bound adds a
factor on the shared misses. Keep 40K as the extension
control. The replay uses 6.043 wall and 13.454 child CPU
seconds with 66 clear thermal readings. See
`middle-child-tail-b1-replay-r1`.

##### Stage-two layout and matched GMP-ECM tail

At 40K/3M, all four tested wheel/block layouts preserve
five retained factors and their curve ranks. Each of six
retained misses remains a miss under all four geometries.
The group uses the same 16 ordered starts and eight native
lanes. Median paid miss costs include setup and release.

| Wheel / block | Median miss wall | Median miss CPU |
| --- | ---: | ---: |
| 2,310 / 240 | 57.1 ms | 340.1 ms |
| 2,310 / 120 | 62.7 ms | 366.2 ms |
| 4,620 / 240 | 53.7 ms | 304.9 ms |
| 4,620 / 480 | 52.6 ms | 301.0 ms |

A matched replay uses all 23 ordinary misses from the
fresh confirmation and the same tail assignments. Native
cubic and pinned GMP-ECM 7.0.7 use the same nominal bounds.
GMP-ECM selects its continuation automatically and runs
eight persistent reference processes per reached batch.
Each arm recovers the same three stage-two factors at
ranks 5, 10 and 12. The two separate older witnesses also
agree by factor and rank. No SIQS runs in this comparison.

| Tail implementation | Splits on 23 | Tail wall | Tail CPU | Wall on 20 common misses |
| --- | ---: | ---: | ---: | ---: |
| B4c 2,310 / 240 | 3 | 1.444 s | 8.632 s | 1.296 s |
| B4c 4,620 / 480 | 3 | 1.329 s | 7.893 s | 1.195 s |
| GMP-ECM 7.0.7 | 3 | 1.977 s | 11.979 s | 1.747 s |

A fixed 76-digit miss repeats 22 batches per mode. Clean
retained CPU falls from 7.316 to 6.453 s. With the larger
wheel, the baby degree doubles and giant blocks fall from
six to two. The sampled active share under cubic roots
falls from 410/1,922 to 332/3,235 lane samples. The packed
product share rises from 598/1,922 to 1,124/3,235. The
sample coverage and wait mix differ, so the stack shares
guide attribution without pricing isolated functions.
Sampling adds 1.0%/2.2% CPU. Allocation logging on the
same exact work adds 198%/82% CPU.

The larger layout retains about 10.84 MB below stage
two versus 5.84 MB for the control. Inclusive bytes
under product trees rise from 2.39 to 4.94 MB and packed
storage rises from 1.82 to 3.44 MB. These ownership paths
can overlap. Both profiles release tracked native plan,
continuation and team storage at close. The retained
PyPy heap grows by 44.2/33.2 KB from the ready snapshots.
Use 4,620/480 as the faster experimental layout, with
its larger working set. The matched replay establishes
ECM cost and same-panel coverage. The extra pass itself
remains experimental at the portfolio level.

The three controllers use 42.266 wall and 128.336 child
CPU seconds, with 250 clear thermal reads. See
`middle-child-tail-geometry-r1`,
`middle-child-tail-geometry-profile-r1` and
`middle-child-tail-gmp-r1`.

##### Read-only parent slices and product sizes at 40K/3M

An isolated evaluator reads the already padded parent
coefficients in place until the active tree level swaps.
The control and candidate each pass 1,296 independent
Horner checks on composite moduli, all tree layouts,
both descents, and three product strategies. Each set
includes 27 cancellations inside descent followed by
exact retry. The candidate passes all 13 native polynomial
ECM tests. Two address/undefined-behavior sanitizer runs
reach their time limits without a result. The full oracle
and the native tests supply the independent arithmetic
and lifecycle checks for exploratory timing.

Two interleaved runs per case cover three retained
late-80 misses, the p26 stage-two hit, and three 28-byte
sized-child misses. On misses every run matches exact
outer actions and F3 work. The p26 retains its factor,
stage and rank. On the 80-digit miss group, summed CPU
is 6.782 s with the copied slice and 6.809 s with the
borrowed slice. The 28-byte group uses 3.592 and 3.586 s.
Paired median CPU ratios are 0.9985 and 0.9983. This
corroborates the earlier flat tree-view result at other
bounds. Keep the current evaluator. The controllers
use 104.575 wall and 114.458 child CPU seconds, including
the two timed-out diagnostics. See
`f3-borrow-level-parent-r1/r2/r3`.

A separate recorder measures fixed 16-curve scalar misses
on three 30-, 31- and 32-byte cofactors under the measured
4,620/480 layout. All 14 product shapes recur at all
three widths. A 480×480 product truncated to its first
480 coefficients and a full 225×257 product lead the
observed packed costs. High windows of 256×480 and
257×480 products also recur. The same seven expensive
shapes account for about 69% of recorded packed CPU.
The recorder changes whole-batch CPU by +12.6%, −0.2%
and +0.5% on the three inputs while preserving the
outer and F3 work totals. The shape timings guide a transform
screen. The uninstrumented cells price the full batch.
Controller 4.809 wall and 4.000 child CPU seconds. See
`middle-child-tail-packed-shapes-r1`.

##### Short exact transforms at 40K/3M

Nine packed product shapes from the 4,620/480 layout
replay at 30, 31 and 32 bytes. The longer high windows
admit period 512 because wrapped terms fall below the
first requested coefficient. The 129-by-256 high window
uses the same property at period 256. Low windows receive
an unwrapped transform.
The full 129-by-129 monic product restores its leading
terms after period 256. The two 641-term products use
period 768. All 27 shape/modulus cells agree with an
independent schoolbook oracle on the maximal coefficients
and four dense pairs. After validated warmup, measured CPU
ratios against the packed fallback are 0.306–0.754 for
the transform with GMP CRT and 0.272–0.616 with limb CRT.

An isolated selector enables these shapes within the
same cubic geometry at the measured widths. Its live
dispatch passes the 27 independent oracle cells under
UBSan. Two interleaved passes over three retained
16-curve misses and one stage-two split preserve the
outer actions on misses and the factor, stage and rank
on the hit. Combined short transforms and limb CRT reduce
aggregate scalar miss CPU from 1.818 to 1.714 s and
eight-lane CPU from 2.294 to 2.145 s. Eight-lane wall
falls from 0.427 to 0.398 s. Short transforms with GMP
CRT reach 2.132 s of eight-lane CPU and 0.421 s wall.
Limb CRT alone has little effect on the packed workload.

A separate 247-bit retention replay runs 30 identical
miss batches per observation mode. Clean CPU falls
from 8.722 to 7.877 s. Among samples with wide work,
packed-only stacks account for 1,624 of 2,338 samples
in the baseline and 443 of 1,109 in the candidate.
The candidate has 215 transform samples, including
forward and backward passes. Sampling adds about 2%/2%
CPU. Allocation logging adds about 83%/101% on the
same work, so timing uses the clean cells. Live native
storage under the wide continuation falls from 10.61
to 8.19 MB. Packed slot stacks lose 2.47 MB and RNS
stacks retain 1.72 MB. The categories overlap. All
tracked native ownership releases at close.

Of 78 previously untimed admitted parents from the uniform
draw, 17 exhaust the unchanged 140-start schedule. The first
six of those misses and two bypass controls form the whole
call panel. All arms share the ordered Suyama prefix and
the same 16 extra starts at 40K/3M on misses. GMP-ECM 7.0.7
replaces only the extra pass and selects its continuation
geometry. The six tails in every arm exhaust their starts
and reach the same seeded, ten-thread native SIQS handoff.

| Tail policy | Fully factored | Tail wall | Tail CPU | Whole Factor wall | Fresh-process wall |
| --- | ---: | ---: | ---: | ---: | ---: |
| Packed B4c | 6/6 | 0.317 s | 1.801 s | 16.239 s | 17.438 s |
| Short B4c with limb CRT | 6/6 | 0.292 s | 1.645 s | 16.178 s | 17.376 s |
| GMP-ECM 7.0.7 | 6/6 | 0.501 s | 3.025 s | 16.432 s | 17.622 s |

The shorter tail reduces CPU on every parent and keeps
the same 67,328 outer actions per miss. The paired mean
fresh-process saving versus packed B4c is 10.3 ms (95%
interval −8.6 to +26.1). Both bypass guards fully factor
in all arms. The conditional late allowance is experimental.
Total charges are 117.597 wall
and 541.180 child CPU seconds, with 200 clear thermal
observations. See `f3-late-short-products-r1`,
`f3-late-short-select-r1`, `f3-late-short-profile-r1`,
`f3-late-short-factor-census-r1` and `f3-late-short-factor-r1`.

The packaged `rns-late-short-montgomery-crt` codec gives
this choice its own saved identity. Committed `fc322d04`
passes all ten native builds, 27 shape-and-modulus cells
in the independent selector oracle under UBSan, and the
native arithmetic suites with both point radices. Tests
check 29- and 33-byte neighbors, alternate geometry and
extension, interruption inside a short transform, exact
output on retry, stage-two factor recovery and checkpoint
resume through the owner and executor. Full validation passes
lint, 328 runner imports and 2,188 tests with 41 skips.
Controller 359.706 wall and 496.669 child CPU seconds.
See `qa-late-short-rns-fc322d04-full-r1`.

##### A five-word point radix for 253–256-bit cofactors

Four-word point arithmetic loses the integrated ARM64
PRAC path when the modulus is at least 2^252. A private
build uses one extra zero modulus word for 253–256-bit
values, changing the point radix from 2^256 to 2^320.
The initializer recomputes the residue constants, and
scalar setup, team setup and cubic root generation use
that point radix. Polynomial CRT uses its existing
normalized-width initializer.

An independent GMP oracle checks 3,072 products at
251–258 bits, including redundant operands near 4N,
aliased multiplication, squares and canonical encoding.
It and the native C arithmetic suite pass under UBSan.
On four retained 255-bit misses, both images settle the
same 16 ordered starts and identical work in all modes.
Two 247- and 252-bit controls take the ordinary radix
and preserve their results. Their first padded-image
launch has a wall outlier in stage-one setup.

| Four 255-bit replays | Control wall | Padded wall | Control CPU | Padded CPU |
| --- | ---: | ---: | ---: | ---: |
| Scalar stage one at 40K | 1.207 s | 0.599 s | 1.173 s | 0.599 s |
| Scalar 40K/3M | 1.707 s | 1.108 s | 1.707 s | 1.108 s |
| Eight-lane 40K/3M | 0.371 s | 0.257 s | 2.135 s | 1.425 s |

A clean retained profile on one 255-bit miss repeats
16 eight-lane batches. CPU falls from 8.655 to 5.635 s
with the same 1,077,248 outer actions and 22,765,616,384
F3 units. Samples under GMP addmul fall from 827 of
2,731 active lane samples to 273 of 2,866. The padded
image has 1,336 active samples under ARM64 products.
Sampling adds 1.3%/2.4% CPU. Allocation logging adds
40%/60%. Native bytes below the wide owner stay near
10.84 MB in both variants and release on close.

Eight previously untimed 80-digit parents reach exact
254–256-bit first children. Both arms keep the same
ordinary ECM prefix and, on exhaustion, the same
conditional 40K/3M pass with wheel 4,620 and block 480.
Five parents split during ECM under both arms. All 16
calls fully factor and share the selected SIQS images,
recipes, seeds and ten-worker geometry on target misses.

| Eight fresh parents | Control | Padded radix |
| --- | ---: | ---: |
| Target ECM wall | 0.990 s | 0.754 s |
| Target ECM CPU | 5.185 s | 3.555 s |
| Whole Factor wall | 17.234 s | 17.757 s |
| Whole Factor CPU | 120.662 s | 119.134 s |

One parent adds 0.812 s outside its measured target
ECM phases. Its full result and numerical prefix match.
The sum includes this observation, and the paired mean
whole-wall saving is −0.065 s (95% interval −0.270 to
0.051). A narrower diagnostic on that parent replays
three pairs with the SIQS collection counters enabled.
The original 0.812 s residual spread does not recur.
Target SIQS wall ranges from 3.523 to 3.681 s across
both variants with less than 0.06% difference in marked
positions. All three diagnostic pairs have lower ECM
and whole wall with the padded arithmetic. Keep these
replays separate from the fresh cohort.

The separate 253- and 256-bit hit guards preserve their
factor and curve rank. The first invocation with the
new paired image on the 253-bit guard pays 0.300 s extra
wall inside the prefix, with 0.012 s additional CPU.
This measurement bounds the location of the delay. Its
source within that phase remains unverified. The
evidence supports the explicit arithmetic candidate for
this width, with whole-factor latency still uncertain.
The four controllers use 101.237 wall and 529.163 child
CPU seconds with 136 clear thermal readings. See
`prac-padded-five-r1`, `prac-padded-five-profile-r1`,
`prac-padded-five-factor-r1` and
`prac-padded-five-handoff-r1`.

The packaged selector `stage_one="prac-arm64-padded"`
uses a separate build and saved executor identity. The
committed-only `d3e8127a` checks reproduce a 255-bit
stage-two factor, restore its interrupted search, and
reject resuming that checkpoint in the ordinary image.
The six ordinary builds have identical `__TEXT,__text`
bytes to their checked `04a2fe65` builds. All ten native
builds, the 3,072-product oracle and two native suites
under UBSan, lint, 328 runner imports, and 2,186 tests
with 41 skips pass. The verification uses 362.504 wall
and 500.206 child CPU seconds. The first full-check
attempt stops at lint after 18.474 s because of fixture
formatting. The repair preserves the test AST.
See `qa-padded-point-radix-d3e8127a-full-r2`.

###### Packaged radix on fresh 80-digit parents

A draw of 288 uniform 80-digit parents reaches 87 first
late-child ECM admissions, 17 with 253–256-bit cofactors.
The first nine affected admissions in draw order are
selected at the pre-ECM boundary. The arms use the
current reference route or pinned GMP-ECM 7.0.7 at
the target, with the same 140 ordered Suyama starts,
nominal bounds and eight workers. GMP-ECM chooses its
own stage-two geometry. Shared target SIQS visits match
the seed, recipe, ten-thread topology and image.

| ECM policy | Complete | ECM splits | Factor wall | Factor CPU | Fresh-process wall |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ordinary B4c | 9/9 | 5/9 | 19.338 s | 145.398 s | 20.835 s |
| Padded B4c | 9/9 | 5/9 | 20.523 s | 145.987 s | 22.005 s |
| GMP-ECM 7.0.7 | 9/9 | 5/9 | 20.068 s | 147.097 s | 21.564 s |

The three arms find the same target factors. Ordinary
and padded B4c settle the same ranks and charge 16,768,028
target actions each. Their target ECM CPU is 4.189 and
3.214 s, with lower padded CPU on eight parents. GMP-ECM
uses 4.264 CPU seconds in its child processes alone and
finds one shared split earlier. The padded/ordinary paired
cold-wall ratio is 1.094 (98⅓% interval 0.888–1.347).
Three ordinary replays of a fixed handoff span 2.6% in
cold wall. The padded result includes an extra 0.299 s
inside the first target ECM call and 0.973 s outside
target ECM on a different parent. Whole-call speed remains
uncertain, so the selection stays experimental.

On a separate fixed replay, byte-identical copies of
both libraries incur first-path loading delays. Clean
target ECM time is 314/10 ms for ordinary and 166/10 ms
for padded on first/repeat launches. In the traced first
launches the first `dlopen` takes 278 and 154 ms, with
about 1.5 ms of CPU each. This reproduces the mechanism
and magnitude of a first-path delay under controlled
copying. The original benchmark was uninstrumented.

The census, whole-call panel and load diagnostic use
93.927 wall and 568.334 child CPU seconds together. Two
observer assertions stop on variable timed-call counts
and unreached tiers, respectively. Revised validators
retain all completed timings and charge both attempts.
See `prac-padded-packaged-census-r1`,
`prac-padded-packaged-factor-r1/r2` and
`prac-padded-paired-binding-r1/r2`.

###### Joint point radix and short transform trial

Three unused parents from the 288-parent draw exhaust
the ordinary 140-start prefix during the prior census.
Two first cofactors are 254 bits and one is 256 bits.
Every arm uses that same native prefix and the same 16
Suyama starts at 40K/3M. The four native arms use the
committed `fc322d04` builds, a 4,620 wheel, a block of 480,
fixed-limb CRT and eight lanes. GMP-ECM 7.0.7 supplies the
extra pass only and chooses its stage-two geometry.

| Tail policy | Tail CPU | Tail wall | Factor wall | Fresh-process wall |
| --- | ---: | ---: | ---: | ---: |
| Ordinary PRAC, packed | 1.696 s | 0.267 s | 12.634 s | 13.208 s |
| Ordinary PRAC, short transforms | 1.597 s | 0.254 s | 12.320 s | 12.893 s |
| Padded PRAC, packed | 1.207 s | 0.201 s | 12.679 s | 13.265 s |
| Padded PRAC, short transforms | 1.113 s | 0.188 s | 12.624 s | 13.204 s |
| GMP-ECM 7.0.7 | 1.646 s | 0.268 s | 12.856 s | 13.466 s |

All 15 calls fully factor. Each tail exhausts its 16
starts and visits the same target SIQS image, numerical
recipe, seed and ten-worker team. The four native arms
each charge 67,328 outer actions per miss. Short transforms
save a mean 33.0 ms CPU with ordinary PRAC and 31.5 ms
with padded PRAC. Padding saves 162.9 ms with packing
and 161.4 ms with short transforms. The per-input effect
of padding on the short-transform savings ranges from
−10.6 to +6.3 ms. The savings combine on this ECM work.
Whole-call wall ranking remains uncertain. A separate
255-bit witness recovers the same proper factor in stage
two of curve two with every native combination. The
controller uses 67.043 wall and 501.228 child CPU seconds
with 38 clear thermal observations. See
`f3-padded-late-joint-r1`.

##### Packaged conditional ECM tail

The explicit `native-siqs-72-77-child-reference-ecm-tail`
allocation uses the original ordered 140-start prefix.
On exhaustion, it runs the measured 16 starts at 40K/3M
in the cubic 4,620/480 layout with the short-transform
codec. The tail uses padded ARM64 PRAC at 253–256 bits.
The root budget pays both passes. A stopped tail keeps
completed prefix state and the native checkpoint, if a
curve has started. The tail owner closes before fallback.

Committed-only `c9c400e2` reproduces the p26 stage-two
factor at extra rank ten, a 256-bit padded miss with its
recorded work and ten-worker SIQS visit, and an early
prefix hit that bypasses the tail. An actual interruption
and resume recover the stage-two factor without rerunning
the 140-start prefix. Verification reuses the 16 checked
native images by digest. Lint, 328 benchmark imports and
2,191 tests pass with 41 skips. Controller 343.399 wall
and 515.966 child CPU seconds. The first attempt used a
mis-copied 81-digit fixture and stops at the focused test
after 6.810 wall and 10.572 CPU seconds. The corrected
fixture reconstructs the archived parent. See
`qa-late-child-ecm-tail-{16291368,c9c400e2}-full-r1`.

A new 192-parent uniform draw yields 43 prefix hits and
16 misses. The first nine misses and two prefix hits in
draw order are selected before running the extra pass.
Both policies fully factor all eleven parents. Every
tail exhausts its 16 starts, and the fallback image,
recipe, seed and ten-worker topology agree on each miss.

| Policy on the nine misses | Fully factored | Extra splits | Factor wall | Factor CPU | Cold process wall |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original 140-start prefix | 9/9 | 0 | 23.779 s | 193.147 s | 25.084 s |
| Packaged 16-start tail | 9/9 | 0 | 24.360 s | 195.532 s | 25.664 s |

The paired cold-wall ratio is 1.022 (98⅓% interval
1.004–1.040). The 2.2% difference is within the 4.4%
range of three original-policy runs on the same fixed
input. The preregistered decision remains inconclusive.
Three of the nine first cofactors have smaller factors
of 19–25 digits and the rest have 29–35, identified
after the calls. Both bypass guards skip the tail. The
controller uses 74.484 wall and 489.024 child CPU
seconds, with 74 clear thermal observations. See
`late-child-tail-live-factor-r1`.

###### Wider bounds and alternative curves on late misses

The committed `c9c400e2` owner replays 17 archived
72–77-digit cofactors after the 140-start prefix. The
panel includes all nine previously unsplit cases with
known 19–26-digit factors in two retained draws, five
known Suyama tail hits and three larger-factor controls.
All arms use eight workers and 16 starts at B1=40K.
The native arms use the packaged wheel, block and short
transform selector, with padded PRAC at 253–256 bits.
The two native Suyama arms and GMP-ECM 7.0.7 share their
ordered sigmas. The mapped EECM 2-by-8 and independent
translated Hessian arms draw distinct charts within each
of their catalogues. Each reference process uses automatic
stage two. Costs cover the ECM tail through owner release.

| Tail | B2 | Known hits recovered | New splits | Median wall / CPU on ten common misses |
| --- | ---: | ---: | ---: | ---: |
| Native Suyama | 3M | 5/5 | 0 | 119 / 355 ms |
| Native Suyama | 8M | 5/5 | 0 | 143 / 497 ms |
| Translated Hessian | 3M | 0/5 | 2 | 130 / 411 ms |
| Mapped EECM 2-by-8 | 3M | 1/5 | 0 | 119 / 360 ms |
| GMP-ECM Suyama | 8M | 5/5 | 0 | 169 / 777 ms |

Every Suyama arm recovers the five factors in stage two
at the same ranks. Hessian finds a 19-digit factor on
chart ten and a 23-digit factor on chart seven, both in
stage two. Both cofactors exhausted in all four other
arms and previously reached native SIQS. EECM recovers
one of the five known factors in stage one at rank five.
All 85 calls settle and validate. The controller uses
19.100 wall and 46.211 child CPU seconds, with a peak
child RSS of 94,388,224 B and 170 clear thermal readings.
These are retrospective coverage and cost measurements.
See `late-tail-bounds-family-r1`.

On the original parents of both Hessian hits and two
common misses, a benchmark-only policy adds the same
16-chart Hessian assignment after the packaged Suyama
tail exhausts. All three policies replay the same ordered
140-start prefix. The two tail policies also pay the same
16 Suyama starts. The two common misses keep the same
native SIQS image, numerical recipe, seed and ten workers.

| Factor policy | Both Hessian-hit parents, wall / CPU | Both miss controls, wall / CPU |
| --- | ---: | ---: |
| 140-start prefix | 5.200 / 41.670 s | 8.410 / 71.677 s |
| Prefix and Suyama tail | 5.321 / 42.609 s | 8.513 / 71.938 s |
| Prefix, Suyama tail and conditional Hessian | 0.855 / 3.254 s | 8.588 / 72.333 s |

Both Hessian factors recur at the recorded ranks, bypass
target SIQS and save 1.349 s and 3.118 s versus the packaged
tail. The additional Hessian owner costs 84.9 ms wall and
458.5 ms CPU per common miss, including setup and drain.
All twelve calls fully factor with the same prime
multisets. The first controller stops at a tuple-versus-list
assertion after six valid observed calls. A separate replay
corrects the assertion and settles all twelve. Together they
use 57.867 wall and 453.271 child CPU seconds with 36 clear
thermal readings. See `late-tail-hessian-whole-r1/r2`.
These selected replays measure the value and cost of the
observed factors.

###### Shorter Hessian quota after the packaged tail

Nested replays keep the exact 40K/3M charts, geometry
and eight lanes. They include both known Hessian factors
and four common misses, two on each point radix.

| Hessian starts | Hits preserved | Median miss wall | Median miss CPU | Outer work per miss |
| --- | ---: | ---: | ---: | ---: |
| 8 | 1/2 | 102.6 ms | 257.0 ms | 33,672 |
| 10 | 2/2 | 117.8 ms | 298.7 ms | 42,090 |
| 16 | 2/2 | 129.8 ms | 444.1 ms | 67,344 |

Ten starts preserve both stage-two ranks and reduce
total miss CPU by 32.8% relative to sixteen across the
four inputs. The 18 clean calls use 3.788 wall and
7.540 child CPU seconds, peak 91,766,784 B, with 36 clear
thermal readings. See `late-tail-hessian-quota-r1`.

###### Fresh conditional Hessian yield

A disjoint draw of 1,280 uniform 80-digit integers
uses the committed `c9c400e2` executable. The first
boundary census records four primes, 297 preprocessing
completions, 503 earlier SIQS entries and 105 other ECM
routes. The 140-start prefix splits 270 more inputs
and exhausts on 101 first 72–77-digit cofactors. Both
additional 40K/3M passes use eight lanes. The ten
Hessian starts are sampled without replacement from
the independent catalogue using the cofactor, portfolio
seed and lineage.

| Conditional pass | Splits / entries | Median miss wall / CPU |
| --- | ---: | ---: |
| Packaged Suyama, 16 starts | 12/101 | 49.8 / 278.6 ms |
| Translated Hessian, 10 starts | 3/89 | 48.1 / 197.3 ms |

Hessian recovers 18-, 19- and 24-digit factors at ranks
one, two and five, respectively. The 19-digit split
occurs in stage one. The additional split rate is 3.37%
among Suyama-tail misses (Wilson 95% interval 1.15–9.45%).
Direct tail batches reuse the interpreter and close the
native owner for each pass. Total Suyama wall/CPU is
5.437/28.403 s and Hessian wall/CPU is 4.646/19.573 s.
The census and both tail passes use 72.677 wall and
177.682 child CPU seconds with 106 clear thermal
readings and peak 116,490,240 B.
See `late-tail-hessian-fresh-census-r1`.

The frozen whole-parent sample includes all three Hessian
hits and randomly selects six of the twelve Suyama hits
and eight of the 86 common misses. All shared target
SIQS visits retain their recipe, seed, image and ten
workers. The two extended policies use the same 16 Suyama
starts. Only the conditional policy runs Hessian.

| Tail census stratum | Parents | Factor wall, prefix | Factor wall, Suyama | Factor wall, Suyama + Hessian |
| --- | ---: | ---: | ---: | ---: |
| Suyama hit | 6 | 16.419 s | 1.777 s | 1.760 s |
| Hessian hit | 3 | 10.276 s | 9.968 s | 1.159 s |
| Common miss | 8 | 24.649 s | 25.118 s | 25.600 s |

Totals include all paid work. Both extended policies
fully factor 17/17. The prefix fully factors 16/17 and
returns an unresolved 44-digit descendant after one
target native SIQS split. All 51 results reconstruct.
Hessian bypasses target SIQS on all three of its hits,
saving 2.22–3.72 Factor seconds per hit versus Suyama.
On eight shared misses it adds 60.2 ms mean Factor wall.
Weighting the paired fresh-process wall differences by
the census frequencies estimates 42 ms savings per
140-start miss versus Suyama alone. A two-stage paired
bootstrap gives a descriptive 95% interval of −47 to
158 ms. The interval spans zero and reflects only three
additional hits.

The first controller stops on an assertion treating an
uncensored partial result as invalid. The revised checker
validates and retains all 15 earlier calls and runs the
36 unmeasured cells in the frozen order. Combined
controller charge is 126.517 wall and 937.240 child CPU
seconds, peak 253,100,032 B, with 102 clear thermal
readings. See `late-tail-hessian-fresh-factor-r1/r2`.

###### Native team reuse across the late tails

Three execution modes replay the 16 Suyama starts followed
by ten Hessian starts on the committed `c9c400e2` image.
Separate owners represent the preceding trial. A retained
owner keeps the plan and threads, and prepares Hessian
after Suyama exhaustion. One combined chart packet
prepares both families before entering native work.
Its first 16 records fill two eight-lane waves, so either
Suyama wave can settle a hit before native Hessian work.
All modes reproduce six known factors at the same ranks
and stages, and settle the same six misses. The misses
agree in outer actions and F3 transform work.

| Direct tail mode | Median miss wall / CPU | Mean miss-wall saving vs separate | Mean wall on three early Suyama hits |
| --- | ---: | ---: | ---: |
| Separate owners | 157 / 635 ms | — | 43.4 ms |
| Retained owner | 144 / 609 ms | 9.9 ms | 41.9 ms |
| Combined packet | 146 / 621 ms | 10.3 ms | 74.0 ms |

The combined packet pays for eager chart preparation on
early hits. The retained owner preserves the conditional
setup and advances to complete-factor replays. Six newly
timed common-miss parents span both point radices. A
Suyama hit and a retained Hessian hit check both factor
paths. All 16 calls fully factor. Shared SIQS uses the
same recipe, seed, image and ten workers.

| Six common-miss parents | Tail wall | Tail CPU | Factor wall | Process wall |
| --- | ---: | ---: | ---: | ---: |
| Separate owners | 0.717 s | 3.404 s | 18.098 s | 19.164 s |
| Retained owner | 0.684 s | 3.368 s | 18.144 s | 19.244 s |

The small tail saving does not establish a complete-wall
gain. The direct and whole controllers use 50.254 wall
and 317.978 child CPU seconds, with 104 clear thermal
observations. See `late-tail-team-reuse-r1` and
`late-tail-team-reuse-factor-r1`.

Clean profiles repeat 14 exact 256-bit misses. Separate
and retained ownership use 8.142 and 8.014 CPU seconds.
Sampling adds about 2% CPU in each mode. Allocation
logging adds 128% and 88%. Lane samples still concentrate
in PRAC and stage-two polynomial work. Allocation
snapshots show 8.46 MB beneath the continuation after
Suyama in the retained team, with 4.04 MB under the baby
tree. Separate ownership releases this storage at the
boundary and creates it again for Hessian. The final
continuation size is about 8.47 MB in either arm, and
tagged native storage releases on close. The inclusive
allocation groups overlap. The two PyPy heap graphs grow
by about 45 KB at the boundary and retain under 32 KB of
growth after close. The diagnostic uses 22.393 wall and
77.309 child CPU seconds. See
`late-tail-team-reuse-profile-r1`.

###### Short SIQS after an observed 77-digit split

A live replay revisits the original parent whose ordinary
prefix and 77-digit SIQS left a 44-digit composite.
Both arms keep the same target SIQS seed, recipe, image
and ten workers. On this replay the original route again
leaves that composite. The comparison with the additional
short route instead exposes a 58-digit descendant, which
the existing 58-digit SIQS recipe completes. The checker
stops on the changed intermediate split. Those two calls
cost 8.707 wall and 67.705 child CPU seconds. Their
different descendants leave the live comparison
unattributed to the short route.

A separate replay reaches the original 77-digit SIQS
boundary and supplies the recorded proper split in both
arms. Its measured endpoint covers actual descendant
processing after that split. The original policy remains
unresolved after 0.696 wall and 2.786 CPU seconds. The
experimental path uses the existing four-worker short
image on the 44-digit composite and completes after
0.061 wall and 0.101 CPU seconds. Both exact outcomes
reconstruct their original parent. This establishes
closure on the recorded descendant, with independent
late-route frequency and whole-factor improvement open.
The partition replay costs 1.594 wall and 5.250 child
CPU seconds. Eight thermal readings across both
experiments are clear. See
`late-child-small-descendant-factor-r1` and
`late-child-small-descendant-replay-r1`.

Commit `f94c6346` exposes this short fallback as its own
allocation mode. The checked replay exercises the real
mode with nonzero pretest work and verifies an immediate
44-digit short handoff after the recorded partition. A
separate live interruption resumes the original reference
prefix to its recorded rank-12 factor. The committed
checkout reuses 16 verified native images by digest.
Lint, 328 benchmark imports and 2,192 tests pass with
41 skips. The controller uses 344.338 wall and 486.735
child CPU seconds. See
`qa-late-short-fallback-f94c6346-full-r1`.

###### Pinned GMP-ECM on the fresh late-tail cohort

At verified `f94c6346`, all 101 survivors of the
1,280-input census replay the 16 ordered Suyama starts
at 40K/3M. Native cubic, native linear and GMP-ECM 7.0.7
each use eight workers. The native modes keep the
4,620/480 layout and fixed-limb CRT. The cubic mode
enables the packaged short transforms. GMP-ECM chooses
its continuation and geometry. Native and reference
costs include team or process creation and release.

| 16 Suyama starts | Splits | Median wall / CPU on 89 common misses | Total wall / CPU on 101 |
| --- | ---: | ---: | ---: |
| B4c cubic | 12/101 | 50.5 / 280.8 ms | 5.077 / 28.032 s |
| B4c linear | 12/101 | 53.8 / 312.6 ms | 5.342 / 30.740 s |
| GMP-ECM 7.0.7 | 12/101 | 82.0 / 508.0 ms | 8.118 / 50.040 s |

All three Suyama arms recover the same factors, ranks and
stages. The native cubic median CPU leads at both point
radices. Its paired mean wall saving against GMP-ECM on
common misses is 30.5 ms (descriptive interval 29.5–31.5 ms).
The ten-start Hessian followup repeats the three extra
splits on the common Suyama misses for 4.750 wall and
19.854 CPU seconds across those 89 calls. The direct
controller uses 26.748 wall and 131.971 child CPU seconds,
with 34 clear thermal readings. See `late-tail-fresh-gmp-r1`.

The whole-parent comparison retains the 140-curve B4c
prefix and new short fallback in all arms. The reference
arm uses GMP-ECM for the 16-start tail. The mixed arm adds
ten Hessian starts after cubic Suyama exhaustion. The sample
includes the three Hessian hits, one newly timed Suyama hit
and four newly timed common misses spanning both radices.

| Original parents | B4c Suyama Factor wall | GMP-ECM Suyama Factor wall | B4c Suyama + Hessian Factor wall |
| --- | ---: | ---: | ---: |
| Four common misses | 12.964 s | 12.864 s | 13.094 s |
| Three Hessian hits | 10.103 s | 10.441 s | 1.243 s |
| One common Suyama hit | 0.313 s | 0.331 s | 0.312 s |

All 24 calls fully factor and reconstruct. The pure
native and reference tails spend 0.263 and 0.367 wall
seconds on the four common misses. Whole wall stays
close despite the native tail's lower cost. Both pure
Suyama arms naturally reproduce the 44-digit descendant
on one Hessian-hit parent and finish it through the
packaged four-worker short SIQS route. The mixed arm
bypasses target SIQS on all three Hessian hits. This
selected sample measures complete costs within each
outcome stratum. The controller uses 65.862 wall and
472.389 child CPU seconds, with 48 clear thermal readings.
See `late-tail-fresh-gmp-factor-r1`.

###### Reallocating the last ordinary curve tier

In the 1,280-parent census, 175 children exhaust the
first 40 ordinary starts and enter the final 10K/554K
tier. The ordinary 140-start schedule splits 74 in this
group, including 15 after curve 96. A six-miss price
screen compares the 100 final-tier Suyama assignments
across paired wheels 210 and 630 and polynomial linear
and cubic at 2,310/240. Median miss CPU is 732, 660,
738 and 775 ms, respectively. The two polynomial
options preserve both checked hits but do not advance
on CPU cost. With ordinary work through curve 96,
eight or sixteen independent 40K/3M starts price at
575 and 723 ms including the remaining shallow work.
The price screen uses 6.222 wall and 30.062 child
CPU seconds. See `late-child-depth-budget-r1`.

The five-arm ECM replay keeps the actual original
manifest and compares every final-tier admission.
The swaps use the original shallow assignments up to
their cutoff and the same independent stream for the
deeper starts. The first 40 starts are already settled.

| Allocation after curve 40 | Splits / 175 | Ordinary splits lost | New splits | Total ECM CPU |
| --- | ---: | ---: | ---: | ---: |
| Finish 140, paired wheel 210 | 74 | 0 | 0 | 75.914 s |
| Finish 140, paired wheel 630 | 74 | 0 | 0 | 68.460 s |
| Finish 96, then eight deep | 73 | 8 | 7 | 64.278 s |
| Finish 96, then sixteen deep | 78 | 8 | 12 | 79.352 s |
| Finish 120, then eight deep | 78 | 3 | 7 | 79.578 s |

Wheel 630 preserves every divisor, rank and stage. Both
78-split arms gain and lose distinct inputs and recover
71/151 on ordinary-width children and 7/24 near the
point radix. The corresponding control counts are
66/151 and 8/24. Exact matched observations include
89 all-arm ECM misses. The cohort uses 80.312 wall and
377.634 child CPU seconds with 70 clear thermal
readings. See `late-child-depth-cohort-r1`.

Twelve original parents undergo complete replays on the
two 78-split recipes, the wheel-630 full prefix, and
that same full prefix with the sixteen-start extension.
They use the packaged short fallback and match the
native SIQS choice when they miss on the same target.

| Selected outcome stratum | Parents | 140 | 96 + 16 | 120 + 8 | 140 + 16 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Both swaps gain a hit | 2 | 3.787 s | 0.421 s | 0.465 s | 0.524 s |
| Only the later swap retains the ordinary hit | 2 | 0.446 s | 5.392 s | 0.461 s | 0.448 s |
| Only the deeper swap gains a hit | 2 | 4.038 s | 0.588 s | 4.103 s | 0.669 s |
| Both swaps lose the ordinary hit | 2 | 0.427 s | 5.938 s | 5.885 s | 0.432 s |
| All four miss | 4 | 10.479 s | 10.472 s | 10.699 s | 10.660 s |

All 48 whole calls fully factor and reconstruct.
Superset coverage in the full prefix plus extension
avoids the large SIQS penalties from dropping an
ordinary hit. Its ECM work on the four common misses
costs 0.732 wall and 3.635 CPU seconds, versus 0.528 and
2.402 seconds for the ordinary prefix alone. The
selected strata price the consequences of the search
changes. The controller uses 85.966 wall and 600.847
child CPU seconds, with 96 clear thermal readings.
See `late-child-depth-factor-r1`.

The two measured streams also permit an exact coverage
replay at intervening full-wave cutoffs. On the retained
175 admissions, curve 136 plus sixteen deep starts
would keep all 86 splits of curve 140 plus sixteen.
The rank-137 ordinary factor already has a validated
split on the first deep curve.

A separate direct comparison uses all 69 last-tier
admissions from two disjoint, previously drawn cohorts
of 320 and 192 parents. Both arms use wheel 630 and
the same sixteen deeper starts. Both recover the same
34 factors. The one ordinary rank-139 factor moves
to deep rank 13 when the four shallow starts are omitted.
The separate rank-137 calibration guard moves to deep
rank one. On 35 shared misses, the shortened prefix
saves 4.08 ms mean ECM wall and 15.74 ms mean CPU.
Median savings on the two point radices are 4.43 / 11.54
and 6.14 / 28.01 ms wall / CPU. The result prices only
the ECM boundary. Whole-factor latency and coverage on
further draws remain open. The controller uses 17.350
wall and 76.580 child CPU seconds, with 24 clear thermal
readings. See `late-child-depth-wave-boundary-r1`.

###### Padded canonical products in late paired ECM

The verified `f94c6346` images keep the same ordered
10K/554K tier, testing paired wheels 210 and 630 on
the ordinary and padded point radices. All 60 calls
settle. The four full-tier arms preserve both hit guards
and all eight misses, including two 252-bit controls.
Padding preserves paid work at a fixed wheel.

| Six 253–256-bit misses | Full tier wall | Full tier CPU |
| --- | ---: | ---: |
| Ordinary, wheel 210 | 0.956 s | 5.473 s |
| Ordinary, wheel 630 | 0.871 s | 5.059 s |
| Padded, wheel 210 | 0.747 s | 4.121 s |
| Padded, wheel 630 | 0.685 s | 3.662 s |

Stage-one-only CPU on the same six inputs falls from
3.289 to 1.812 s. The remaining full-minus-stage-one
cost at wheel 630 rises from 1.770 to 1.850 CPU s,
including the change in plan setup. The result directs
the next prototype at generic operations after stage
one. See `late-paired-radix-r1`.

An isolated build calls the integrated five-limb
ARM64 product for canonical inputs in the padded
four-word modulus domain. It reduces the result before
returning it to the existing caller. The fifth modulus
word is zero, so the product and reduction bound
keeps the result below twice the modulus and within
the five output words. A 4,608-tuple independent GMP
oracle covers the two radix boundaries, exact canonical
products and squares, and both aliased inputs. The
oracle and native C arithmetic tests pass under UBSan.

The six near-radix misses retain every charged action.
The canonical prototype lowers padded wheel-630 CPU
from 3.565 to 3.170 s and wall from 0.745 to 0.663 s
in the new paired replays. Stage-one-only CPU is 1.764
versus 1.809 s. Both hit guards preserve exact divisors,
stages and ranks. The two 252-bit controls use the
generic route and show no supported win.

On a retained 256-bit miss, 13 clean repeated batches
take 7.895 s CPU in the control and 6.940 s with
the prototype. The sampler records 702 lane samples
under the tracked generic GMP products in the control
and zero in the candidate capture. Wait proportions
differ between samples. The CPU and allocation recorders
stay within 0.7% of their respective clean CPU totals
and preserve every paid action. Both owners keep 640 KiB
of paired baby points and have matching tracked plan,
team and GMP allocations through close. Reachable PyPy
heap grows by about 0.31 MB in each. Tagged native
allocations release when the owner closes. See
`late-padded-canonical-r1` and
`late-padded-canonical-profile-r1`.

The complete-factor replay runs six 80-digit parents
with 253–256-bit target children through the shared
short-fallback policy. These parents had no earlier
whole-call timing in this comparison. All 24 calls
fully factor, with identical target divisors, stages,
curve ranks and target SIQS routing. Each entry sums
wall or CPU seconds within the indicated outcome group.

| Target ECM variant | Four misses, Factor wall | Four misses, target ECM CPU | Two hits, Factor wall | Two hits, target ECM CPU |
| --- | ---: | ---: | ---: | ---: |
| Ordinary, wheel 210 | 14.295 | 3.819 | 0.584 | 1.137 |
| Ordinary, wheel 630 | 14.167 | 3.555 | 0.568 | 1.066 |
| Padded, wheel 630 | 14.094 | 2.663 | 0.532 | 0.816 |
| Padded canonical, wheel 630 | 14.319 | 2.346 | 0.775 | 0.724 |

The prototype saves 38.6% of target ECM CPU on the
four misses against ordinary wheel 210. The paired
mean fresh-process saving is −5 ms per miss, with a
descriptive interval from −263 to 253 ms. Two longer
prototype calls, one in each group, spend their extra
time outside target ECM. This replay prices the
prototype against B4c. The GMP-ECM comparison above
uses the earlier checked image. The controller uses
64.149 wall and 488.653 child CPU seconds, with 48
clear thermal queries. See `late-padded-canonical-factor-r1`.

###### Near-radix depth and a full GMP-ECM comparison

The canonical padded image is also built with the
cubic continuation. A depth screen covers all 16
253–256-bit misses in the previous 101-survivor cohort
and six from two disjoint draws. All 22 exhaust the
16 Suyama starts. Eight and ten Hessian starts both
find the previously observed rank-two split. On
misses their median CPU costs are 207 and 245 ms,
compared with 332 ms for the Suyama tail. All arms use
eight lanes at 40K/3M. The ten-Hessian and sixteen-Suyama
replays preserve the recorded exact outcomes and
polynomial work. The eight-start Hessian arm advances
to complete measurement.

The complete replay includes all 11 near-radix
final-tier admissions from the two disjoint earlier
80-digit draws. The fourth arm uses GMP-ECM 7.0.7
through all three reached tiers with the same ordered
sigmas, nominal bounds and eight workers. GMP-ECM
selects its own continuation. All shared target SIQS
calls use the same seed, image, recipe and ten workers.

| Target ECM policy | Target splits | Whole Factor wall | Fresh-process wall | Target ECM wall / CPU |
| --- | ---: | ---: | ---: | ---: |
| Ordinary B4c, 140 | 5/11 | 26.288 s | 28.605 s | 1.546 / 7.629 s |
| Canonical B4c, 140 | 5/11 | 25.726 s | 28.027 s | 1.041 / 4.547 s |
| Canonical B4c, 140 then eight Hessian | 5/11 | 26.116 s | 28.449 s | 1.334 / 5.925 s |
| GMP-ECM, 140 | 5/11 | 26.760 s | 29.103 s | 1.771 / 8.221 s |

The prefix arms find the same five divisors at the same
ranks. Canonical B4c has lower whole wall on all 11
parents against ordinary B4c and GMP-ECM. Its mean
paired saving against GMP-ECM is 94 ms with a
descriptive bootstrap interval of 75–114 ms. The
Hessian tail adds 293 ms target ECM wall across all
six admissions in this panel and gives no new split.
On a separate replay of the earlier rank-two Hessian
hit, it reduces whole wall from 3.955 to 0.410 s by
avoiding target SIQS. That case is excluded from the
11-input totals and interval. All 48 calls fully
factor. These results advance the 140-curve candidate
for near-radix confirmation. The additional Hessian
wave remains an experiment.

The price and full controllers use 6.425 and 128.279
wall seconds, 19.873 and 970.703 child CPU seconds,
and peak RSS 105,447,424 and 242,958,336 bytes.
Thermal queries returned unavailable readings.
See `late-radix-depth-frontier-pilot-r1` and
`late-radix-depth-frontier-factor-r1`.

###### Omitting zero limbs in the padded canonical product

A second isolated ARM64 kernel keeps the five-word
Montgomery radix. It skips the zero fifth operand
and modulus words, cancels the fifth digit and
conditionally subtracts the modulus before storing
four result words and zero padding. Five accumulator
words and one transient carry bit cover the row bound.
The independent GMP oracle checks 4,608 tuples with
products, squares and aliased outputs. Two extra checks
construct unreduced quotients of exactly `N` and
`N + 1 = 2^256` to cover equality and the fifth-word
carry. The native C arithmetic test and both oracles
pass under UBSan.

On the same six near-radix misses, the complete paired
ECM tier takes 3.035 CPU seconds versus 3.157 for the
previous canonical kernel. Wall is 0.647 versus 0.668 s.
Four of the six misses use less CPU. Stage-one-only
CPU is 1.798 versus 1.787 s. The two
252-bit guards and two original hits preserve their
outcomes. Every tested miss retains the same action
count and both hit ranks agree. This prices the new
kernel on fixed ECM work. The complete-factor replay
above uses the earlier canonical kernel.

The first attempt stops on an oracle compilation error
before timing. The revised trial compiles the general
oracle and the carry checks as separate executables.
The two controllers together use 13.665 wall and
23.333 child CPU seconds. The revised run records 40
clear thermal queries. See `late-padded-zero-word-r1/r2`.

On a fixed 256-bit miss, 13 clean exact batches take
7.035 versus 6.882 CPU seconds. CPU sampling and heap
capture stay within 2.7% of their respective clean runs
and preserve all actions. In the candidate, packed
stage-one PRAC appears in 1,469 lane samples and the
new canonical product in 443. Wait proportions differ
between builds. The allocation review finds matching
retained owners and release of all tagged native bytes.
The largest retained allocation is 640 KiB for paired
baby points. Reachable PyPy heap grows by about 0.31 MB
in each run. The profile uses 14.991 wall and 47.207
child CPU seconds with 12 clear thermal queries. See
`late-padded-zero-word-profile-r1`.

###### Skipping the zero modulus word in relaxed PRAC

The new five-word ARM64 routine handles a zero fifth
modulus word. Its operands still use all five words.
Each of the five product rows and cancellations keeps
both incoming carries. The arithmetic has the same
redundant output as the previous routine. A GMP oracle
reconstructs the unreduced Montgomery result, including
translated-point inputs below eight and six times the
modulus. It passes all 6,144 product and square tuples,
including both alias directions, 251–252-bit controls
and true five-word 257–258-bit controls. The 4,608
canonical tuples, raw carry guards and native arithmetic
suite also pass under UBSan.

On six retained 253–256-bit misses, stage-one-only CPU
is 1.707 versus 1.802 s, with savings on five of six.
The complete paired tier takes 3.043 versus 3.085
CPU seconds and 0.632 versus 0.639 wall seconds.
The two hits and four width guards preserve their exact
outcomes. The width controls give no supported gain.
The controller spends 14.067 wall and 26.765 child CPU
seconds with 48 clear thermal queries.

On 13 exact repeated batches of a 256-bit miss, clean
CPU falls from 6.725 to 6.612 s. The CPU and heap
recorders stay within 1.2% of the clean timings and
preserve all paid work. The new routine appears in
1,082 sampled lane stacks. Wait proportions differ.
Each image retains 640 KiB of baby points, 560 KiB
of worker allocation and 175 KiB of plan data. Tagged
allocations release on close. Reachable PyPy storage
grows by about 0.31 MB in both. The profile spends
15.017 wall and 46.356 child CPU seconds with 12 clear
thermal queries. See `late-prac-zero-modulus-r1` and
`late-prac-zero-modulus-profile-r1`.

The complete comparison selects all eight unused
near-radix admissions from an earlier 288-parent
boundary census. All arms use the same 140 ordered
Suyama assignments and nominal bounds. GMP-ECM 7.0.7
uses automatic continuation and eight processes per tier.
The combined image includes both zero-word experiments.
All 32 calls fully factor. Native arms agree on every
target factor and rank. GMP-ECM finds the same factors
and wins one curve earlier on a shallow hit. The three
shared misses use the same target SIQS recipe, image,
seed and worker count.

| ECM policy | Target splits | Whole Factor wall | Fresh-process wall | Target ECM wall / CPU |
| --- | ---: | ---: | ---: | ---: |
| Ordinary B4c | 5/8 | 13.825 s | 15.516 s | 0.690 / 3.277 s |
| Earlier canonical B4c | 5/8 | 13.970 s | 15.675 s | 0.504 / 1.998 s |
| Combined zero-word B4c | 5/8 | 14.466 s | 16.168 s | 0.529 / 1.922 s |
| GMP-ECM | 5/8 | 13.960 s | 15.651 s | 0.854 / 3.654 s |

The combined image uses 47% less target ECM CPU than
GMP-ECM. Whole wall is inconclusive. Relative to earlier
canonical B4c, 0.471 s of the 0.495 s whole-wall gap
occurs outside target ECM. The first attempt rejected the
observed libraries before any valid four-arm pair. The
revision fixes the timed subprocess archive, verifies its
loaded image and reruns every arm under the remaining
grant. The controllers together spend 71.846 wall and
438.600 child CPU seconds. The revised run has 64 clear
thermal queries. See `late-prac-zero-modulus-factor-r1/r2`.

A targeted diagnostic checks two of the higher outside-ECM
timings with byte-identical SIQS libraries. The same
combined ECM image uses a checked shared SIQS path, its
already used local path and new copied paths. On the
two new paths the first native SIQS dynamic loads cost
194 and 144 ms wall, against about 1 ms or less on
existing paths. Both delayed loads use under 2 ms CPU.
On the smaller SIQS job the traced combined shared
call is 1.204 s and the untraced call is 1.192 s.
On the larger job the traced shared call is 4.338 s
and the untraced call is 4.224 s, with variable time
inside the search. Both witnesses preserve complete
factors and the shared SIQS call. The diagnostic
distinguishes a cold-library cost from variability in
the search. It leaves the eight-parent whole comparison
as reported and motivates a common SIQS path for the
next independent comparison. It uses 30.668 wall
and 204.049 child CPU seconds with 20 clear thermal
queries. See `late-prac-siqs-path-r1`.

###### Fresh whole calls with one SIQS library path

A disjoint draw of 384 uniform 80-digit integers stops
at the first numerical boundary. Of the 116 late-child
ECM admissions, 24 have 253–256-bit cofactors. The first
12, at 253–255 bits, are frozen in draw order before
any curve work. Every Factor arm uses the same checked
SIQS library paths, identical fallback recipes on shared
targets and the same ordered ECM assignments and nominal
bounds. Each call uses a fresh PyPy process. The reference
uses eight GMP-ECM 7.0.7 processes per tier.

| ECM policy | Target splits | Whole Factor wall | Fresh-process wall | Target ECM wall / CPU |
| --- | ---: | ---: | ---: | ---: |
| Ordinary B4c | 8/12 | 22.678 s | 25.780 s | 1.013 / 4.833 s |
| Earlier canonical B4c | 8/12 | 22.423 s | 25.554 s | 0.704 / 3.019 s |
| Combined zero-word B4c | 8/12 | 22.311 s | 25.415 s | 0.679 / 2.872 s |
| GMP-ECM | 8/12 | 22.915 s | 26.023 s | 1.241 / 5.376 s |

All 48 calls complete and reconstruct. The native
arms preserve the same divisors and ranks. GMP-ECM
finds the same divisors and splits one input at curve
three where the native arms split at curve eleven.
All four shared misses use the same target SIQS
recipe, seed and worker count. The combined image
lowers complete wall on all twelve comparisons with
GMP-ECM. The paired mean saving is 50 ms per parent
with a descriptive bootstrap interval of 24–82 ms.
Against earlier canonical B4c the mean saving is 9 ms,
with an interval from −4 to 27 ms. The comparison
supports the scoped arithmetic gain against GMP-ECM
and leaves the additional whole-wall gain over the
earlier canonical image uncertain.

The census spends 12.704 wall and 12.559 child CPU
seconds with 32 clear thermal queries. The separate
whole comparison spends 103.596 wall and 652.993
child CPU seconds with 96 clear thermal queries.
See `late-prac-shared-path-census-r1` and
`late-prac-shared-path-factor-r1`.

###### Checked zero-word ARM64 allocation

Commit `65a9973d` exposes the two zero-word products
through a separate `--padded-zero-word` build and
`prac-arm64-padded-zero-word` executor program. The
opt-in late-child policy applies it at 253–256 bits
with the same 140 curve assignments, wheel 630 in
the final tier and the short-fallback SIQS recipes.

Committed-only validation loads all ten prior
reference images and four new builds, with the
other six B4a and SIQS image hashes preserved.
The GMP oracle verifies 6,144 redundant and
canonical tuples, aliasing, translated-point ranges
and the fifth-word carry. It and the native C
arithmetic fixture pass UBSan. The public route
reproduces the twelve complete factorizations
and target curve ranks of the shared-path trial.

A recorded partition checks the four-worker
44-digit short handoff. A live run reaches a
37-digit short handoff through a different proper
SIQS partition. The wheel-630 hit resumes to its
original rank and complete factorization. A
resumed wheel-630 miss settles all 140 curves
and reaches the existing Python SIQS checkpoint
boundary. An interrupted polynomial run rejects
the older image and resumes on the new one.

Lint, 328 benchmark imports and the full suite
pass. The suite runs 2,195 tests with 41 skips.
The earlier checks and their two stopped
assertions remain in the receipts. Total controller
cost is 413.581 wall and 757.553 child CPU seconds.
See `qa-padded-zero-word-65a9973d-r1/r2/r3` and
`qa-padded-zero-word-65a9973d-r3-full`.

Four fixed complete-call pairs compare the new
allocation with the earlier combined prototype.
They cover two misses including a 256-bit cofactor,
a late ECM hit and a shallow hit with a descendant
SIQS route. The images share the same SIQS path.
All eight calls reconstruct with the same target
ranks and target ECM work. The prototype and package
use 11.082 and 11.111 s whole wall, 12.267 and 12.221 s
fresh-process wall, and 1.709 and 1.671 target ECM CPU
seconds, respectively. This replay verifies comparable
costs on the fixed inputs. The controller spends
24.648 wall and 166.081 child CPU seconds with 16
clear thermal queries. See
`packaged-padded-zero-word-factor-r1`.

###### Cubic tail depth by cofactor width

The checked `65a9973d` image replays the 140-start late-child prefix
on every admission from two disjoint uniform 80-digit parent draws.
Ordinary cofactors use the ordinary ARM64 image and the 253–256-bit
cofactors use the padded zero-word image. Each prefix miss receives
eight Suyama, sixteen Suyama with the same first eight starts, and
eight translated Hessian curves from the independent chart catalogue.
All use eight workers, 40K/3M bounds and the 4,620/480 short-transform
cubic continuation with fixed-limb CRT.

| Draw | Width | Admitted | Prefix misses | Suyama 8 splits | Suyama 16 splits | Hessian 8 splits |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 384 parents | Ordinary | 92 | 28 | 4 | 5 | 0 |
| 384 parents | Padded | 24 | 11 | 0 | 1 | 2 |
| 288 parents | Ordinary | 70 | 14 | 1 | 1 | 0 |
| 288 parents | Padded | 17 | 7 | 0 | 0 | 0 |

On the initial draw, median miss wall/CPU is 30.5/156.9 ms for eight
ordinary Suyama starts and 53.4/300.2 ms for sixteen. On padded misses,
eight Hessian starts use 41.6/224.6 ms and sixteen Suyama use
62.0/358.6 ms. The second draw has similar miss costs. One of the two
initial padded Hessian splits is also found by sixteen Suyama starts.

Whole calls replay all seven initial tail-hit parents and four seeded
shared misses at each width. Every arm settles its prefix with the
same native image and uses the same ten-worker SIQS configuration on
the common misses. All 45 calls reconstruct completely.

| Target width and initial outcome | Parents | Prefix only wall | Suyama 16 wall | Width-specific 8 wall |
| --- | ---: | ---: | ---: | ---: |
| Ordinary, any tail hit | 5 | 14.030 s | 1.885 s | 4.651 s |
| Ordinary, common miss | 4 | 10.625 s | 10.960 s | 10.797 s |
| Padded, any tail hit | 2 | 9.075 s | 4.986 s | 0.747 s |
| Padded, common miss | 4 | 17.859 s | 18.175 s | 18.132 s |

The width-specific policy pays eight Suyama starts on ordinary
cofactors and eight Hessian on padded. The ordinary split at Suyama
rank nine accounts for most of the additional whole-call saving
from the second wave in this replay. The padded totals show the
value of the two observed hits. The second draw supplies one
ordinary first-wave Suyama hit and zero padded tail hits across
seven misses. The whole-call panel is stratified on tail outcomes.
Its reweighted estimates condition on observed hit yield and leave
the prospective family and depth ranking open. The allocation stays
experimental.

Controllers charge 15.272/58.122, 130.609/926.238 and 9.576/33.871
wall/child CPU seconds, respectively, with 136 clear thermal queries.
See `late-tail-width-frontier-r1`, `late-tail-width-factor-r1`
and `late-tail-width-independent-r1`.

###### Cost of translated Hessian point arithmetic at the late tail

On a retained 255-bit common miss, eight Suyama and eight Hessian
starts settle with the same inner action count and the same F3
geometry. Across 100 clean waves per arm, ordinary and translated
searches use 17.674 and 20.864 CPU seconds, respectively, and
2.870 and 3.377 wall seconds. Each wave preserves its exact
paid work and miss. Preparing the translated chart packet
takes about 0.53 ms once before the run.

After a short initial attachment missed the translated search,
a longer capture observes all eight participating workers. PRAC
accounts for 2,633 of 4,504 non-condition-wait worker samples for
Suyama and 2,934 of 4,446 for Hessian. The five-word ARM64 product
accounts for 2,153 and 2,525 of those PRAC samples. Among main-thread
samples, most FFI calls are parked in `ref_team_step` waiting on lanes.
Sampling adds 2.2% and 3.3% CPU in the repaired runs. These are
stack observations on one input.

The sampled native continuation owns about 8.45 MB live in either
arm, including 4.02 MB under baby-tree construction and 1.72 MB
under RNS window paths. These paths overlap. The eight worker
states and shared plan also have matching allocations. All tracked
native storage releases at close. Live PyPy heap differences stay
below 10 KB, with module and interpreter objects retaining the
remaining CFFI declarations. Allocation logging raises native
search CPU by 80% and 72% in the two arms.

An isolated differential addition computes the antisymmetric cross
term from three products and uses the existing residue discipline.
It saves one Montgomery product per translated addition and adds
modular sums and differences. The two UBSan oracles check 28,800
exact coordinate and alias cases across ordinary and padded builds.
The native arithmetic suite also passes. Complete eight-worker
waves including setup and cleanup match paid work on all six
Hessian misses, the two accepted Hessian hits and a Suyama guard.
Candidate/control median miss CPU ratios are 1.018 ordinary and
0.995 padded. Wall ratios are 1.057 and 1.016. This formula stays
experimental.

Controllers use 15.714/42.170, 13.932/79.694 and 18.375/30.588
wall/child CPU seconds, with 56 clear thermal queries. See
`late-tail-width-profile-r1`, `late-tail-width-profile-r2` and
`translated-cross-product-r1`.

###### Skipping the zero fifth multiplier word in padded PRAC

An isolated `65a9973d` image omits the final multiplication
row when the multiplier's fifth word is zero. The final
Montgomery correction still executes and the radix and
unreduced representative stay the same. The independent
GMP oracle passes 6,144 product and square tuples with alias
checks, including 2,209 padded tuples with a zero high
multiplier word and 863 with a nonzero one. The neighboring
ordinary and true five-word cases and the native arithmetic
fixture pass under UBSan.

Matched 40K/3M cubic waves cover a Suyama miss and a Hessian
miss at each width from 253 through 256 bits, plus both
previous Hessian hits. Five waves per cell include owner
setup, chart preparation and cleanup. All runs preserve the
accepted search, including factors and hit ranks. Miss CPU
falls from 8.169 to 7.834 s in aggregate, with each of the
eight paired CPU ratios between 0.938 and 0.979. Median wall
ratio is 0.942. Aggregate wall rises from 1.756 to 1.868 s
with an extended candidate launch on one Hessian miss.

Eight other parents run through the explicit padded
allocation and a common native SIQS build. Two are first
whole-call measurements. All 16 calls fully factor, with
the same four target ECM splits, curve ranks and accepted
target work. On seven pairs with identical SIQS paths,
target ECM CPU falls from 3.080 to 2.911 s and its wall falls
from 0.749 to 0.738 s. Whole wall is 16.938 and 17.087 s,
respectively. Across all eight pairs whole wall is 17.949
and 18.461 s. The first pair has different valid descendants
after a common SIQS job and a 354 ms longer target ECM
interval in the candidate. The revised runner carries
both first-pair calls forward. The exact shortcut lowers
target CPU and stays experimental pending whole-call evidence.

The stage controller uses 15.126 wall and 29.626 child CPU
seconds. The complete comparison uses 40.206 wall and
269.563 child CPU seconds across the original and revised
controllers. All 72 thermal observations are clear. See
`padded-prac-zero-multiplier-r1` and
`padded-prac-zero-multiplier-factor-r1/r2`.

###### Reducing the stage-one bound of the cubic tail

On the checked `65a9973d` code, the first comparison lowers B1 from
40K to 32K with B2=3M, the 4,620/480 cubic geometry, eight workers and
identical ordered starts. It replays all 60 misses of the current
140-start prefix in the earlier two 80-digit draws. All eight distinct
factor-bearing inputs preserve the factors, stages and ranks found
by each family and depth. Median miss CPU falls 6.6% for eight
ordinary Suyama starts, 8.1% for sixteen and 13.0% for eight padded
Hessian starts.

A disjoint retained draw of 1,280 uniform 80-digit parents supplies
371 observed late admissions. All 371 replay the current prefix before
either tail. The table counts only prefix misses and shows median paired
32K/40K CPU ratios among misses common to both bounds.

| Target and tail | Prefix misses | Splits at 40K | Splits at 32K | Miss CPU ratio |
| --- | ---: | ---: | ---: | ---: |
| Ordinary, eight Suyama | 85 | 7 | 6 | 0.930 |
| Ordinary, sixteen Suyama | 85 | 12 | 12 | 0.923 |
| Padded, eight Hessian | 16 | 1 | 1 | 0.906 |
| Padded, sixteen Suyama | 16 | 0 | 0 | 0.913 |

The eight-curve difference is a 21-digit stage-two factor. It
settles at Suyama rank five at 40K and reappears at rank sixteen
at 32K. An independent finite-field replay checks the full cubic
root sets for both starts. At rank five the 40K collision uses
giant 702,240 and baby 541. The one additional stage-one prime
needed for that relation is 34,253, which exceeds 32K. The
32K rank-sixteen curve hits through a different collision.

Complete Factor calls replay all six ordinary parents with a changed
hit or rank among the finalists, one shared hit per width and two
shared misses per width. All 45 calls reconstruct exact complete
factorizations and preserve the checked search. Common target misses
use the same seeded ten-worker native SIQS job.

| Selected parents | Prefix only | Suyama 8 at 40K | Suyama 16 at 40K | Suyama 16 at 32K |
| --- | ---: | ---: | ---: | ---: |
| Six ordinary changed-hit parents | 17.442 s | 15.523 s | 2.073 s | 2.084 s |
| Two ordinary shared misses | 4.437 s | 4.490 s | 4.488 s | 4.495 s |

On the padded Hessian hit, whole wall is 4.436 s with just the
prefix, 0.487 s with eight extra starts at 40K and 0.469 s at
32K. On the two padded shared misses, the corresponding totals
are 9.627, 9.826 and 9.803 s. The selected complete calls show
why the second ordinary wave pays when it adds a split. The two
sixteen-curve bounds have similar measured whole latency. The
stratified panel does not estimate uniform-parent latency, and the
padded branch has only one additional held-out hit.

The controllers charge 16.458/79.056, 43.587/180.699 and
102.702/696.714 wall/child CPU seconds with 158 clear thermal
queries. See `late-tail-b1-width-r1`, `late-tail-b1-confirm-r1` and
`late-tail-b1-factor-r1`.

Commit `4149ce7f` exposes an opt-in allocation that adds
sixteen 32K/3M Suyama starts at ordinary widths and keeps the
padded prefix and handoff on 253–256-bit children. The public
entry reproduces the exact factors, accepted polynomial work
and target SIQS identities on all twelve recorded parents. Resume
after a cancellation reaches the recorded rank-sixteen
stage-two hit without repeating the settled prefix. The new
and existing 40K tail checkpoints reject cross-policy resume.

Committed-only validation uses the same checked native images
on identical arithmetic source. The 29 focused tests, full
2,198-test suite with 41 optional skips, lint and 328 benchmark
imports pass. The two validation controllers charge 27.722/
146.120 and 342.177/487.993 wall/child CPU seconds. See
`qa-suyama-32k-4149ce7f-r2` and
`qa-suyama-32k-4149ce7f-r2-full`.

###### Fresh 32K tail comparison with GMP-ECM

A fresh uniform draw of 768 exact 80-digit parents checks the first
numerical boundary under the padded and 32K allocation modes. All
768 agree at that boundary. The common prefix runs on all 231 late
admissions. Among 187 ordinary admissions it leaves 57 misses.
The packaged 32K tail, native 40K control and pinned GMP-ECM 7.0.7
run the same sixteen ordered Suyama starts. All request B2=3M.
GMP-ECM selects its continuation and uses eight drained processes.
The native arms use eight threads and the same cubic geometry.

| Tail on 57 ordinary prefix misses | Splits | Total tail wall | Total tail CPU | Median wall / CPU on 50 shared misses |
| --- | ---: | ---: | ---: | ---: |
| Packaged 32K | 7 | 2.538 s | 13.737 s | 45.7 / 251.4 ms |
| Native 40K | 7 | 2.792 s | 14.833 s | 49.4 / 272.6 ms |
| GMP-ECM 7.0.7 at 32K | 7 | 4.253 s | 24.146 s | 76.2 / 439.4 ms |

All seven divisors and curve ranks agree. Two native 40K stage-one
hits move to stage two at 32K in both engines. The comparison uses
the same curve starts and nominal bounds at 32K. Actual stage-two
coverage differs by implementation.

Among 44 padded admissions the prefix leaves seven misses. Eight
Hessian starts at either bound find zero additional splits on
these seven. Tail CPU is 1.325 s at 32K and 1.483 s at 40K.
The controller charges 70.498 wall and 151.420 child CPU
seconds with 116 clear thermal readings. See
`late-tail-suyama32k-fresh-r1`.

###### Complete factoring with matched B4c and GMP-ECM tails

All seven fresh ordinary tail hits and six randomly selected
shared misses run through complete Factor calls with the same
140 starts and native SIQS. The GMP-ECM arm replaces only the
added 32K tail, using the same Suyama assignments, bounds and
eight-worker quota. All 39 calls fully reconstruct their input.
The two tails recover the same seven factors at the same ranks
and match all native SIQS visit configurations. The common
target misses use the same seeded ten-worker SIQS job in
all three arms.

| Policy on the 13 selected parents | Whole wall | Cold-process wall | Whole CPU | Tail CPU |
| --- | ---: | ---: | ---: | ---: |
| Prefix and SIQS | 27.518 s | 30.139 s | 216.084 s | 0 |
| Packaged 32K | 14.556 s | 17.192 s | 105.664 s | 2.731 s |
| GMP-ECM 32K tail | 15.029 s | 17.677 s | 107.667 s | 4.899 s |

On the seven tail hits, whole wall is 15.077, 1.962 and
2.169 s in the same order. On six common misses it is
12.441, 12.593 and 12.860 s. The packaged tail is faster
than the GMP-ECM tail in complete Factor wall on all 13
pairs. It saves 0.379 s of tail wall and 0.474 s of whole
wall in aggregate. Selection enriches the hit stratum.

Reweighting to the observed 57-prefix-miss draw gives
a saving of 208 ms per ordinary miss against immediate
SIQS after the prefix, and 43 ms against the GMP-ECM tail.
Resampling the six shared misses while fixing all seven
observed hits gives within-draw intervals of 197–223 ms
and 23–62 ms, respectively. These intervals condition on
the observed hit yield and estimate an affected-child
endpoint. The controller charges 65.691 wall and 437.552
child CPU seconds, peak 215,924,736 B, with 78 clear
thermal queries. See `late-tail-suyama32k-fresh-factor-r1`.

###### Full late ECM schedule against GMP-ECM

The same 231 first late admissions replay from the first curve at
`4149ce7f`. Both engines use the same ordered Suyama starts and
eight-worker allowance through the 140-start prefix
(10 at 200/7,700, 30 at 2K/81K, 100 at 10K/554K).
Ordinary prefix misses get the same 16 additional starts at 32K/3M.
Padded inputs end after the prefix. The native images use threads
and GMP-ECM 7.0.7 uses drained processes. Continuation geometry
and mathematical coverage differ at equal nominal bounds.

| Admission | Targets | Shared split set | B4c ECM wall / CPU | GMP-ECM wall / CPU |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | 187 | 137 | 12.095 / 54.386 s | 22.312 / 100.017 s |
| Padded | 44 | 37 | 1.656 / 6.826 s | 3.673 / 14.355 s |
| All | 231 | 174 | 13.751 / 61.212 s | 25.985 / 114.372 s |

Among the 174 shared splits, both engines return the same divisor
on 172. Twelve same-divisor hits change rank. Across ordinary
shared misses the B4c and GMP-ECM median CPU is 819 and 1,394 ms.
Across padded shared misses it is 561 and 998 ms.

Thirteen selected parents run end to end from the same public
Factor configuration. The GMP-ECM arm replaces the prefix and
eligible tail at the first late target. Other routing, subsequent
ECM and SIQS retain Factor's policy. Selection includes both
changed-divisor cases, five same-divisor hits and six shared
misses. All 26 calls complete with exact reconstruction.

| Policy | Whole Factor wall | Whole CPU | Target ECM wall / CPU |
| --- | ---: | ---: | ---: |
| Packaged B4c | 20.235 s | 143.198 s | 1.099 / 4.918 s |
| GMP-ECM at first late target | 19.687 s | 144.306 s | 1.884 / 8.627 s |

Both changed divisors arise in the 2K/81K tier with identical
stage-one points. At rank 11 on `fresh-32k-382`, GMP-ECM's
linear rectangle hits two prime factors on the same curve.
The residual point orders are 19,819 and 110,711. B4c's
continuation returns the first factor and visits a 64-digit
native SIQS job. The composite GMP-ECM divisor resolves
without a SIQS visit. Whole wall is 0.536 versus 0.154 s.
On `fresh-32k-222`, GMP-ECM's rank-13 hit has residual point
order 109,297. Native single-curve replay misses at 81,000
and recovers the exact divisor at both 109,296 and 109,297.
On padded shared miss `fresh-32k-226`, the same seeded
77-digit SIQS job runs in both arms. Whole wall is 4.418
versus 3.806 s despite lower B4c target ECM wall.

The 13-parent panel deliberately includes every changed-divisor
case. It gives an observed aggregate and leaves the population
whole-call ranking open. The numerical census charges 48.979
wall and 184.523 child CPU seconds. The whole-call controllers
charge 47.076 wall and 294.382 child CPU seconds plus a stopped
startup check. The verifier resumes from the four already
measured calls after correcting its receipt lookup and plan-order
check. See `suyama32k-full-reference-census-r1`,
`suyama32k-full-reference-factor-r1`, `-r3` and
`suyama32k-full-reference-divisors-r4`.

###### Installed compact-cursor schedule against GMP-ECM

A uniform sample of 96 first late admissions from the
separate 1,280-parent draw replays the installed `19d3a7cf`
canonical and padded prefixes with the compact tail and pinned
GMP-ECM 7.0.7. Inputs are disjoint from the original 231-case
full reference comparison. Both methods use the same ordered
starts and nominal bounds, with eight native threads or eight
drained reference processes. Their stage-two coverage differs.

| Engine | Target splits | Total ECM wall | Total ECM CPU | Median wall / CPU on 23 shared misses |
| --- | ---: | ---: | ---: | ---: |
| Installed B4c | 72 | 5.107 s | 22.127 s | 147.5 / 713.6 ms |
| GMP-ECM 7.0.7 | 73 | 10.674 s | 46.012 s | 266.9 / 1,385.7 ms |

Seventy-one divisors match. One shared hit returns a different
divisor and one ordinary admission splits only with GMP-ECM.
The two contrasts and ten shared controls replay through full
Factor. All 24 calls reconstruct and complete. Target ECM CPU
is 4.929 versus 9.256 s and target wall is 1.121 versus 2.022 s
for B4c and GMP-ECM. Whole wall on all 12 parents is 25.444
versus 24.701 s. On the ten shared controls it is 23.003 versus
23.625 s. The panel oversamples the two changed outcomes.

On the extra GMP-ECM split, whole wall is 0.331 s against
1.923 s when B4c invokes 73-digit SIQS. On the changed
divisor, B4c takes 0.518 s and runs 63-digit SIQS, versus
0.746 s with GMP-ECM and 65-digit SIQS. The shared target
misses use identical seeded SIQS configurations.

Independent arithmetic reproduces each reference stage-one
point and the linear stage-two collision. Exact residual
prime orders are 9,377 and 595,379, outside the requested
7,700 and 554,000. The native single-curve replay misses one
below either order and hits at the order. The results support
testing stage-two depth with held starts. Equal nominal bounds
understate the reference's effective coverage on these two
cases. See `current-short32k-reference-r1`,
`current-short32k-reference-factor-r1/r2` and
`current-short32k-reference-witness-r1`.

###### Rounded bounds on both stage-two witnesses

A local whole-call prototype widens only the nominated
native tier, holding the manifest and ordered starts fixed.
At 10K, B2=600,000 recovers the exact rank-130 divisor and
avoids 73-digit SIQS. That parent falls from 2.051 to
0.250 s. At 200, B2=9,500 recovers the rank-two reference
divisor but sends a larger child to SIQS. The earlier split
takes 0.713 s whole, versus 0.561 s for the stock rank-24
split. Both shared misses retain their exact SIQS jobs.
The two widened recipes add 292,400 and 1,510 prefix actions
on their respective miss controls. All eight calls complete
with matching whole factorizations. This is a witness replay
and does not establish a population-level allocation change.
See `current-short32k-wider-parent-r1`.

###### The 600K bound outside the original witness sample

The same installed `19d3a7cf` image replays all 275 first
late admissions outside the earlier 96-case reference sample.
Of these, 131 reach the 10K tier. The study changes only its
paired B2 from 554,000 to 600,000 and holds the ordered
starts and width-specific wheels fixed. Both arms find the
same 66 divisors on the affected cases. One ordinary and one
padded input split earlier, at prefix ranks 62 versus 91 and
46 versus 65. Across 65 shared misses the median added prefix
cost is 4.3 ms wall and 15.7 ms CPU. Aggregate target search
wall and CPU on the affected cases rise from 13.621/61.544 s
to 14.080/63.138 s.

Both earlier splits and four fixed-seed controls replay
through Factor. All 12 calls complete with identical prime
factorizations and native SIQS jobs within each pair. The
two changed parents complete without SIQS in either arm.
Their total whole wall falls from 0.298 to 0.264 s, with
33 ms of savings in the prefix. The four controls take
6.052 and 6.008 s of whole wall with one pair per parent.
Keep the installed 554K bound. The original 600K witness
shows a possible benefit, and this independent sample
measures a recurring miss cost without a new split.

The numerical and whole stages charge 49.199/147.496
and 20.356/98.281 wall/child CPU seconds with 50 and 24
clear thermal checks. See `current-10k-600k-confirm-r1`
and `current-10k-600k-factor-r1`.

###### Fast paired prefix and wider coverage against GMP-ECM

The explicit vector build at `a55de1a1` uses the checked
four-limb PRAC rows and wheel 630 at the ordinary 10K tier.
The 600K experiment changes that tier's B2 alone.
Four interleaved arms replay the same 96 previously
measured first late targets with the same ordered curve
starts. The native arms use eight threads. GMP-ECM 7.0.7
uses eight drained processes and selects its own geometry.

| ECM at the first target | Splits of 96 | ECM wall / CPU | Whole Factor wall on 12 selected parents |
| --- | ---: | ---: | ---: |
| Installed B4c | 72 | 4.913 / 21.905 s | 27.145 s |
| Vector prefix, 554K | 72 | 4.677 / 20.195 s | 28.548 s |
| Vector prefix, 600K | 73 | 4.744 / 20.350 s | 24.836 s |
| GMP-ECM 7.0.7 | 73 | 10.517 / 45.779 s | 26.479 s |

The 554K vector route reproduces all installed divisors
and ranks. At 600K it also recovers the exact reference
factor at rank 130 on the known coverage witness. The
witness's whole elapsed is 2.103 s installed, 2.981 s with
the vector prefix at 554K, 0.330 s at 600K and 0.350 s for
GMP-ECM. The two searches that split at rank 130 avoid the
73-digit SIQS job. A separate padded target keeps the
different first divisor found by B4c.

All 48 whole replays finish with matching prime
factorizations. First-target SIQS visits agree across
common misses. The 12-parent sample retains both earlier
changed outcomes and ten shared controls. On the ten
shared controls, 600K vector and GMP-ECM whole wall is
23.965 and 25.366 s. The paired mean difference across all
12 is −137 ms per parent (within-panel 95% bootstrap
interval −225 to −52 ms). The panel is outcome-stratified
and does not estimate a population speedup.

A separate 112-admission comparison holds the vector image
and tests the two bounds on ordinary children that reach
10K. Both bounds find the same 59 first-target divisors.
One already successful prefix moves from rank 91 to 62.
On 62 common prefix misses, 600K adds a median 3.85 ms wall,
13.34 ms CPU and 290,500 actions. Aggregate target CPU
is 49.243 versus 49.930 s and wall is 11.278 versus
11.332 s. Keep the explicit 554K schedule. The faster
arithmetic offsets the cost of extra coverage on the 96-target
replay. The measured payoff of 600K varies by cohort.

The observed GMP grid at nominal 554K represents 4,350
prime orders above the bound through linear root differences
or sums. The largest is 617,959 and 3,471 are at most 600K.
At nominal 7,700 the corresponding grid covers 305 higher
prime orders, up to 11,161, of which 200 are at most 9,500.
These counts describe the witnessed geometries and prime
orders. A strict wider B2 has its own coverage.

A fixed 245-bit native miss repeats 16 batches at each
bound. Clean CPU is 5.830 versus 6.031 s. The larger plan
retains another 16 KiB, with matching team, baby and GMP
ownership. All tagged native storage releases on close.
The samples place active work under packed PRAC, modular
products, and GCD. The wait fractions differ across
samples, so the clean cost measures the increment.

The four stages charge 36.659/119.789, 140.161/810.306,
36.984/113.239 and 15.452/42.503 seconds of controller
wall/child CPU. All 178 thermal queries are clear.
See `vector4-reference-numeric-r1`, `vector4-reference-factor-r1`,
`vector4-reference-held-r1` and `vector4-coverage-profile-r1`.

###### Packed GCD batches for wider paired coverage

The four-limb candidate writes each affine recovery term
directly into four words and fuses its subtraction with the
running Montgomery product. A 512-term batch fits in the
same recovery buffer as 128 full-width slots. Stage one,
curve starts, wheel 630, and nonunit handling retain their
existing logic. Two isolated builds use 128 or 512 packed
terms to isolate the GCD cadence. Their UBSan fixtures verify
12,000 exact fused products and recovery after an aggregate
GCD equals the modulus. The 512-term recovery has its
proper factor past the original 128-slot limit.

All four arms agree on six pilot splits and all 44 splits
in 100 held-out ordinary admissions. Divisors, stages and
ranks match in this panel. Across the 56 common misses:

| Final paired tier | Elapsed | CPU |
| --- | ---: | ---: |
| Packaged 554K | 4.676 s | 21.187 s |
| Packaged arithmetic, 600K | 4.793 s | 22.068 s |
| Packed 128 terms, 600K | 4.584 s | 20.987 s |
| Packed 512 terms, 600K | 4.424 s | 20.079 s |

Packed 600K at 512 terms has mean paired CPU ratio 0.949 to
packaged 554K (95% bootstrap interval 0.938–0.960) and
wall ratio 0.947 (0.933–0.962). At the same 600K bound the
512-term window saves 4.2% mean paired CPU relative to
128 packed terms. Exact plan enumeration gives 39,277
paired terms per full curve at 600K, with 307 or 77
accumulator GCDs. Miss work falls by 23,000 actions per
hundred curves when the group increases.

Eight selected parents replay 554K, 600K and packed 600K
through complete Factor. All 24 calls reconstruct the same
prime factorizations. On the known GMP-ECM coverage witness
the three arms take 1.949, 0.237 and 0.232 s. Both 600K
arms split at rank 130 and avoid 73-digit SIQS. The other
seven cases keep their SIQS jobs. Their whole elapsed
totals are 8.003, 8.067 and 7.786 s, with a paired
packed-minus-554K interval of −107 to +18 ms per parent.
The known witness explains most of the whole-panel
difference. The wider tier remains experimental.

A separate 69-target panel compares 554K with packed 600K
and packed 618K. The latter includes every higher prime
order of the witnessed GMP grid, whose largest is 617,959.
All three arms find the same 18 divisors at the same stages
and ranks. On 51 misses the packed 618K mean paired ratio
to packaged 554K is 0.957 CPU (0.951–0.962) and 0.965 wall
(0.952–0.980). Relative to packed 600K, 618K adds about
1.4% CPU and elapsed time. Prime-order coverage and observed
yield describe separate outcomes.

At fixed 600K a matched diagnostic repeats 16 complete
misses. Packaged, packed-128 and packed-512 clean CPU is
6.026, 5.775 and 5.525 s. After removing condition waits,
GCDs appear on 292 of 3,658 sampled lane stacks with 128
packed terms and 133 of 3,506 with 512. The instrumentation
shows the call path change. Clean prices measure its cost.
Both packed variants retain the same 1,426,608 tagged
bytes as the original 600K owner and release them on close.

The pilot, confirmation, whole, profile and wider-edge
stages charge 11.760/17.827, 45.242/123.972, 42.612/194.695,
22.741/62.478 and 24.868/73.749 seconds of controller
wall/child CPU, with 342 clear thermal queries. See
`paired-packed-gcd-r1`, `paired-packed-gcd-confirm-r1`,
`paired-packed-gcd-factor-r1`, `paired-packed-gcd-profile-r1`
and `paired-packed-gcd-edge-r1`.

The separate packed image at `eb8b2d3a` uses the same
recovery storage and keeps the 554K curve-assignment
manifest. Its explicit allocation runs the last ordinary
paired tier at 600K and records both bounds. All 18 prior
reference images retain their directory, source and
library identities. The arithmetic oracle under UBSan
checks the fused leaf and saturated recovery beyond the
ordinary batch size. The prior compact-tail checkpoint
resumes with its saved image. The committed-only suite
runs 2,206 tests with 41 optional skips. Lint and all
328 benchmark imports pass.

The public 554K and packed 600K modes reproduce the
known coverage witness at 2.222 and 0.229 s in the
packaging check. The packed mode recovers the rank-130
split in an uninterrupted call and after a cancelled
final tier resumes. Both exact factorizations match the
554K control, which visits target SIQS. A second parent
completes in 0.180 and 0.181 s with matching factors.
These calls verify the explicit route and its saved
bounds. The prototype panels above provide the
fixed-work comparisons.
The first verification attempt reaches the native
checks and stops at three lint line lengths. The corrected
preflight and full suite charge 17.907/35.608 and
345.021/494.058 seconds of wall/child CPU, after
7.970/12.391 seconds on the first attempt. See
`qa-paired-packed4-caeca642-r1`,
`qa-paired-packed4-eb8b2d3a-r2` and its `-full` receipt.

Twelve previously measured targets reprice the committed
packed image and screen the two-carry-chain multiplication
schedule inside its fused stage-two leaf. The GMP oracle
checks both the saved term and exact accumulator. All arms
reproduce three splits and their ranks. Across the nine
shared misses, packaged packed 600K uses 3.051 s of CPU
and 0.695 s elapsed versus 3.374 and 0.732 s for the
554K vector control. The alternate carry schedule uses
3.079 and 0.690 s at identical 600K work. Its paired
intervals include equal cost for both CPU and elapsed, so
the packaged leaf stays selected. The stage charges
8.283/15.214 seconds of wall/child CPU with 24 clear thermal
queries. See `paired-term-two-chain-r1`.

A second screen lets the running accumulator stay below
twice the modulus and keeps each saved recovery term
canonical. The odd modulus and Montgomery radix are
coprime, so multiplication by the radix and addition of
a modulus preserve the GCD. The oracle feeds both
representations and checks the bounded raw product.
On twelve targets the three splits and their ranks agree.
Across nine misses the packaged and raw variants take
3.061 and 3.138 s CPU, with mean paired ratio 1.025
(95% bootstrap interval 0.970–1.099). The elapsed ratio
is 1.022 (0.968–1.092). Keep the packaged leaf.
See `paired-term-redundant-r1`, with 8.158/14.704 s of
wall/child CPU and 24 clear thermal queries.

###### Packed paired work after the compact cubic tail

The checked packed 600K prefix is common to four tail
allocations. All use the same ordered Suyama assignment
generator. The cubic shape uses the compact 32K/3M
image. Paired starts use the packed 10K/600K wheel-630
image. The appended shapes start their paired pass at
the next unsearched ordinal.

Twelve retained cases check feasibility. On six shared
misses, 64 paired starts use 3.4% less CPU and take 10.7%
more elapsed time than 16 cubic. The 64-start arm loses
three of the five known cubic splits and adds one. The
8-cubic plus 40-paired arm adds 15.6% miss CPU. Its
confirmation successor uses 32 paired starts. Keeping
all 16 cubic and appending 32 paired recovers all six
known splits and adds 26.7 ms per miss.

A disjoint set of 112 ordinary-width last-tier
admissions replays the packed prefix. Sixty-two
reach the tail. All prefix results match the
prior 600K search.

| Tail allocation | Splits of 62 | Total tail CPU | Mean wall difference on 50 shared misses |
| --- | ---: | ---: | ---: |
| 16 cubic | 9 | 13.610 s | 0.0 ms |
| 64 paired | 6 | 13.118 s | +7.4 ms |
| 8 cubic, then 32 paired | 8 | 13.988 s | +9.3 ms |
| 16 cubic, then 32 paired | 11 | 19.765 s | +27.3 ms |

Relative to 16 cubic, 64 paired loses six splits and
adds three. The 8-cubic mixture loses three and adds
two. The appended 32 starts preserve all nine cubic
splits and gain two, at ordinals 17 and 18. The earlier
calibration hit at ordinal 34 requires a later paired
wave.

All nine changed parents, two shared hits and six
seeded shared misses go through complete Factor.
The cubic control uses the public packed mode directly.
Each experimental arm changes only the first target's
tail schedule. All 68 calls complete and reconstruct.
Matched target SIQS visits use the same ten-worker
image, recipe and seed.

| Tail allocation | Whole wall on 17 selected parents | Whole wall on six shared misses |
| --- | ---: | ---: |
| 16 cubic | 25.806 s | 14.453 s |
| 64 paired | 28.546 s | 14.570 s |
| 8 cubic, then 32 paired | 25.094 s | 14.386 s |
| 16 cubic, then 32 paired | 19.359 s | 14.556 s |

The two added splits avoid the target SIQS job and
save 6.47 s combined. Reweighting the 17 selected
times by the observed 62-case strata estimates that
the appended mode saves 92 ms per admitted tail.
The within-panel interval is 30–161 ms and conditions
on the observed outcomes. The first two studies and
whole replay charge 3.889/15.437, 25.381/96.425 and
111.212/750.140 wall/child CPU seconds. All 188 thermal
queries are clear. See `packed-tail-frontier-pilot-r1`,
`packed-tail-frontier-held-r2` and
`packed-tail-frontier-factor-r1`.

A separate nine-target check holds the first sixteen
cubic starts fixed and prices one more cubic wave
against shorter paired suffixes. A single paired wave
keeps both recent gains. Three paired waves also find
the older ordinal-34 split. The third cubic wave
finds all three, including the older factor on
ordinal 20. On six shared misses, mean additional
wall/CPU is 5.6/16.0 ms for one paired wave, 22.5/85.0 ms
for three, and 18.2/111.1 ms for the third cubic wave.
See `packed-tail-depth-pilot-r1`, which charges
3.146/14.337 wall/child CPU seconds with six clear
thermal queries.

The fresh draw contains 768 uniform 80-digit parents.
It preserves three prime exits, 160 preprocessing exits,
308 earlier SIQS boundaries, 68 other ECM boundaries and
43 padded targets. Among 186 reached ordinary-width
targets, 134 split in the packed prefix and 52 reach
the tail. The comparison measures complete tail work
on those 52 targets.

| Tail allocation | Splits of 52 | Mean added wall / CPU on 48 shared misses | Whole Factor wall on 10 selected parents |
| --- | ---: | ---: | ---: |
| 16 cubic | 2 | — | 20.870 s |
| 24 cubic | 3 | 17.8 / 110.8 ms | 18.226 s |
| 16 cubic, then 8 paired | 3 | 10.2 / 34.2 ms | 18.258 s |
| 16 cubic, then 24 paired | 4 | 21.7 / 92.5 ms | 15.552 s |

The first additional factor occurs at ordinal 17.
The extra cubic wave finds it in stage one and both
paired suffixes find it in stage two. The second
additional factor is at ordinal 25, the ninth packed
paired start. Both targets have 75 digits. All four
arms keep both original cubic splits.

Both changed parents, two shared hits and six seeded
shared misses run through complete Factor. All 40 calls
reconstruct the same prime factorizations. The 24-start
paired addition reduces elapsed time on the changed
parents from 2.607 and 3.114 s to 0.281 and 0.211 s
and bypasses target SIQS twice. The seeded misses keep
their target SIQS jobs. Reweighting the selected times
by the observed fresh strata estimates 114 ms lower
wall per admitted tail for the longer paired suffix.
The within-panel interval of 84–149 ms conditions on
the two observed gains and samples the matched controls.
The fresh numerical and whole stages charge
53.035/119.288 and 80.301/575.128 seconds of wall/child CPU,
with 96 and 80 clear thermal queries. See
`packed-tail-depth-fresh-r1` and
`packed-tail-depth-factor-r1`.

Two changed parents and two seeded shared misses repeat
with pinned GMP-ECM 7.0.7 replacing the mixed tail.
The prefix, bounds, ordered Suyama starts and native
SIQS handoff are common. The reference selects its
stage-two geometries. Native uses eight threads and
the reference uses eight drained processes. Both
find the same factors at ordinals 17 and 25 in stage
two and complete all four factorizations. Aggregate
target ECM wall/CPU is 0.636/2.779 s native and
0.869/4.031 s reference. Whole Factor wall is 5.131
and 5.394 s. This four-parent panel measures the
checked contrasts and two common misses. The stage
charges 11.980/80.840 wall/child CPU seconds with 16
clear thermal queries. See `packed-tail-depth-reference-r1`.

Two packed waves then replay all 52 reached tails
from the fresh draw and the older ordinal-34 guard.
Both 16 and 24 appended starts retain all four
fresh factors at the same stages and ranks. The
16-start suffix saves 7.1 ms wall and 30.6 ms CPU
on average across 48 common misses. Paired intervals
are 6.5–7.7 ms wall and 29.6–31.5 ms CPU. It misses
the older guard, which the third paired wave splits
at its eighteenth start. These are tuning results
on the same draw. The shorter quota needs independent
confirmation. See `packed-tail-two-waves-r1`, with
7.893/33.268 seconds of wall/child CPU and 18 clear
thermal queries.

An independent 1,536-parent draw compares one, two and
three appended paired waves after the same sixteen
cubic starts. It preserves five prime exits, 372
preprocessing exits, 616 earlier SIQS boundaries,
110 other ECM boundaries and 89 padded targets. The
ordinary packed prefix splits 243 children and sends
101 to the cubic tail.

| Appended paired starts | Total tail splits of 101 | Added tail wall / CPU on 91 common misses | Whole wall on 10 selected parents |
| --- | ---: | ---: | ---: |
| 0 | 8 | — | 18.693 s |
| 8 | 8 | 10.6 / 34.4 ms | 18.614 s |
| 16 | 9 | 16.1 / 63.7 ms | 17.312 s |
| 24 | 10 | 21.7 / 92.0 ms | 14.821 s |

The second paired wave splits a 72-digit child at
paired rank 12. The third splits a 75-digit child at
paired rank 23. Both splits occur in stage two. All 40
Factor calls on the two changed parents and eight
seeded controls complete with the same factorizations.
The added searches bypass target SIQS on their
successful parents. Compared with zero appended starts,
the 24-start mode saves 1.331 s and 2.527 s on the
changed calls. It also retains the same native SIQS
job on every common miss. The within-panel estimate
conditioned on observed outcome counts is 40 ms
faster wall per tail with 24 appended starts, with
interval 15–84 ms. The corresponding interval for
16 appended starts crosses zero. The intervals
describe these outcome counts and measured times.
The stages charge 104.216/229.630 and 76.789/539.010
wall/child CPU seconds with 272 clear thermal queries.
See `packed-tail-depth-confirm-r1` and
`packed-tail-depth-confirm-factor-r1`.

The explicit paired24 mode at `849d5be5` uses the
same native images. All 19 prior reference manifests
still match. The stopped suffix saves eight settled
starts and resumes to rank 12 in a complete 72-digit
split replay. The prefix and compact cubic stage
remain paid. Fresh public replays reproduce both
changed splits, including rank 23 on the 75-digit
target, and the same native SIQS job on a shared miss.
The existing Python SIQS resume policy still applies
if the resumed factorization reaches SIQS.

The full committed-files suite runs 2,208 tests with
41 optional skips. Lint, 328 imports and the prior
compact-cursor checkpoint replay pass. An initial
resume fixture recovered the correct 75-digit split
before its downstream Python SIQS call exhausted the
small test allowance. The 72-digit fixture isolates
the complete suffix resume and the fresh-call check
retains the 75-digit case. The failed preflight,
corrected preflight and full suite charge 8.655/22.418,
24.358/83.921 and 396.295/647.386 seconds of wall/child
CPU. See `qa-paired-suffix-94d5bec5-r1`,
`qa-paired-suffix-849d5be5-r2` and its `-full` receipt.

A separate integer ladder proves the seven observed
suffix hits use residual prime orders from 28,843 to
468,319. The largest stage-one bound needed to retain
one of these specific prime orders is 9,181. These
hits use added curve assignments. The measured
600K prefix retains its separate higher-order
coverage witness. See `packed-suffix-witness-orders`.

A fixed complete miss through the packaged ECM route
profiles owner lifetimes. All observation modes perform
the same 5,284,786 actions per replay, including 54,992
cubic and 974,064 appended actions. Allocation snapshots
tag 8,188,908 continuation bytes at the cubic boundary.
All tagged native owners from that phase release before
the packed phase opens. The paired boundary has
1,426,608 tagged team, plan, baby and GMP bytes.
The final snapshot has zero tagged ECM allocations.
Reachable PyPy heap differs by about 22 KB between
the cubic and closed snapshots. Most of the retained
object volume is interpreter state.

The CPU sample includes 2,886 lane stacks outside
condition waits. The named PRAC path appears in
1,606 and the fused paired term in 378. The F3
step appears in 437. Phase timing attributes
6.54 ms mean elapsed per replay to opening the
paired owner and 25.89 ms to its search. These
prices are from the instrumented pass. Across
14 measured repetitions, clean, phase-timed,
CPU-sampled and allocation-logged CPU is
12.079, 15.450, 15.012 and 23.103 s. Recorder
overhead and timing spread limit direct extrapolation
of the phase prices. The profile charges 22.188/75.591
wall/child CPU seconds with eight clear thermal
queries. See `paired-suffix-profile-r1`.

A small bound screen compares keeping 10K/600K with
reducing stage one to 9.2K, stage two to 470K, or both.
All four variants recover the same seven known factors
at matching stages and ranks. Across six matched
misses, reducing both bounds saves 2.6 ms wall,
13.5 ms CPU and 197,280 paid actions per suffix.
These bounds follow the observed point orders.
Independent yield and complete-call costs remain
open. The stage charges 3.158/5.618 wall/child CPU
seconds with eight clear thermal queries. See
`paired-suffix-bounds-pilot-r1`.

###### Shorter packed suffix bounds and checked image reuse

The verified paired24 route's next uniform 80-digit
draw freezes 1,536 parents and the same ordered 24
suffix starts. The packed prefix and compact cubic
pass settle once per reached parent. The first
controller times out on its seventeenth batch after
256 validated parents and 14 additional complete
rows. The first unresolved parent and its sixteen
parent batch both complete in short diagnostic replays.
The continuation carries all validated rows, retains
two controller censors, and runs the untouched cells
under the original cumulative allowance.

Of the 1,536 dispositions, 101 parents enter the
suffix. The draw also records seven prime exits,
338 preprocessing exits, 597 earlier SIQS boundaries,
128 other ECM boundaries, 95 padded targets, 254
ordinary prefix splits and 14 cubic splits. All
four bound choices find the same four factors at
paired ranks 2, 11, 20 and 23, all in stage two.
An independent integer ladder locates their residual
orders at 11,909, 15,289, 206,821 and 226,553.

| Suffix B1/B2 | Splits of 101 | Mean elapsed change on 97 common misses | Mean CPU change |
| --- | ---: | ---: | ---: |
| 10K/600K | 4 | — | — |
| 9.2K/600K | 4 | −1.11 ms | −5.02 ms |
| 10K/470K | 4 | −2.04 ms | −7.46 ms |
| 9.2K/470K | 4 | −3.36 ms | −12.18 ms |

The paired within-panel intervals for the combined
reduction are 2.67–4.07 ms elapsed and 11.08–13.29 ms CPU
saved. The last row settles 197,280 fewer actions per
complete suffix miss. The interrupted and continued
census, including diagnostic replays, charges
159.175 wall and 229.971 child CPU seconds. All 196
thermal queries are clear. See
`paired-suffix-bounds-fresh-r1`,
`paired-suffix-bounds-timeout-r1` and
`paired-suffix-bounds-fresh-r2`.

A separate exact-work trace divides the suffix
constructor's 3.79 ms median wall into its main
contributors. Checked image creation takes 2.03 ms,
including 0.82 ms for hashing sources, 0.28 ms for
hashing the binary and GMP, and 0.56 ms in dynamic
loading. Compiling the paired plan takes 1.46 ms and
creating the team takes 0.07 ms. Both clean and observed
passes settle the same actions on 15 fixed misses.
Their post-first-replay medians are 151.3 and 149.8 ms
for the complete target ECM search. The observer
prices the constructor's contribution. See
`paired-suffix-open-attribution-r1`, which charges
5.880 wall and 22.416 child CPU seconds.

A route-scoped prototype holds the verified packed
library open across the shared prefix and suffix.
Every native team and plan still has its own
release boundary. A 17-target trial preserves exact
phase outcomes and common-miss actions. Its wall
interval spans an improvement and a regression.
Each new process starts with the same first variant,
so those observations mix load order and run cost.
A separate complete-call stage runs one arm per
process and balances order across parents. See
`paired-suffix-image-reuse-r1`, which charges
7.612 wall and 23.379 child CPU seconds.

All 40 full calls complete and reconstruct on the
four hits and six seeded misses. Target SIQS image,
recipe, worker count and seed match on every miss.

| Complete Factor arm | Wall on 10 parents | CPU on 10 parents |
| --- | ---: | ---: |
| Installed | 16.344 s | 113.945 s |
| Shorter bounds | 15.893 s | 111.976 s |
| Scoped image reuse | 16.272 s | 112.912 s |
| Both changes | 16.379 s | 114.551 s |

The shorter-bounds arm saves 32.2 ms mean target
CPU per parent (paired interval 6.4–59.6 ms).
Its mean whole elapsed change is −45.1 ms
(interval −124.1 to +24.3 ms). Whole elapsed
intervals for the other two comparisons also
include equal cost. Matched misses charge work
outside target ECM with considerably more spread
than the change within the suffix. Keep the
installed mode while the reduced numerical bounds
and the image reuse remain experimental.
See `paired-suffix-bounds-factor-r1`, with
105.917 wall and 493.284 child CPU seconds and
80 clear thermal queries.

A fixed 10K/600K worker comparison uses all four
hits and 12 selected misses. Four and six workers
use 17.30 and 6.55 ms less CPU per common miss than
eight, with 4.89 and 3.96 ms more elapsed time.
Ten workers have similar elapsed time to eight.
Later-lane work across the four hits rises from
37,888 actions with four workers to 123,904 with
eight and 190,976 with ten. The ordered results
and complete miss work agree at every worker count.

The joint replay compares four and eight workers
at the original and shorter bounds across all
101 suffix admissions. All four splits match at
the same stages and ranks. The table uses the 85
common misses held out of the worker comparison.

| Change from eight workers at 10K/600K | Mean elapsed change | Mean CPU change |
| --- | ---: | ---: |
| Four workers at 10K/600K | +4.31 ms | −16.25 ms |
| Eight workers at 9.2K/470K | −2.62 ms | −11.25 ms |
| Four workers at 9.2K/470K | +0.96 ms | −25.84 ms |

At fixed shorter bounds, using four workers adds
3.58 ms elapsed (paired interval 3.10–4.08 ms)
and saves 14.60 ms CPU (13.93–15.27 ms).
At either bound the complete miss action count
agrees across worker counts. The latency evidence
favors keeping eight workers for the suffix.
The two controllers use 3.859/7.314 and
23.813/44.216 wall/child CPU seconds, with 60
clear thermal queries. See
`paired-suffix-workers-pilot-r1` and
`paired-suffix-joint-r1`.

###### Full packed paired24 schedule against GMP-ECM

A seeded sample of 96 targets from the 369 observed
ordinary-width admissions in the new 1,536-parent draw
compares verified `849d5be5` with GMP-ECM 7.0.7.
The two parent-level discovery censors remain outside
the observed admissions. Both arms use the same
ordered Suyama starts and requested bounds at all
five stages, including the 10K/600K prefix and suffix.
The prefix keeps the 554K assignment manifest. Native
threads and drained reference processes use eight
workers. GMP-ECM chooses its stage-two geometry.

| First target | Splits of 96 | Total ECM wall / CPU | Median wall / CPU on 26 shared misses |
| --- | ---: | ---: | ---: |
| Packaged packed paired24 | 70 | 5.792 / 23.788 s | 158.7 / 713.3 ms |
| GMP-ECM 7.0.7 | 70 | 13.493 / 58.223 s | 324.8 / 1,624.6 ms |

Sixty-nine divisors agree. In eight of those cases
GMP-ECM finds the same factor on an earlier curve,
all in stage two, twice at 200/7,700 and six times
at 2K/81K. The remaining split occurs at prefix
rank 45 in both arms. The reference returns the
product of Factor's 14-digit divisor and another
21-digit prime. The independently calculated
stage-one affine point agrees across both engines.
The two primes have residual orders 406,729 and
550,651, both covered by the 600K bounds. The
checked native kernel recovers the additional prime
on the same curve modulo the quotient after the
first prime has been removed. This difference
comes from first-factor settlement versus the
reference's aggregate result.

The differing divisor and six seeded controls
replay through complete Factor. Only the target
ECM search is exchanged. All 14 calls complete
and reconstruct matching factorizations. Shared
misses retain their seeded native SIQS jobs.

| Complete calls on seven selected parents | Whole wall / CPU | Target ECM wall / CPU |
| --- | ---: | ---: |
| Packaged packed paired24 | 7.386 / 51.390 s | 0.597 / 2.312 s |
| GMP-ECM at the first target | 7.996 / 54.093 s | 1.228 / 5.509 s |

On the differing divisor, native uses a four-worker
61-digit SIQS job and takes 0.352 wall and 0.992 CPU
seconds. The reference skips SIQS and takes 0.423
wall and 0.572 CPU seconds. The same-curve recovery
establishes a possible CPU opportunity. The selected
whole panel and single differing divisor give no
population estimate for extending a successful
curve. This sample also leaves broader factor-size
and width regimes unmeasured.

The numerical controller charges 36.221 wall and
98.699 child CPU seconds. The whole-call controllers
charge 30.120 wall and 120.035 child CPU seconds.
The first whole harness recurses before running its
first native search. The correction carries the
valid GMP-ECM call and preserves the frozen order.
The exact diagnostic keeps its first geometry capture
after a result-field error and charges 2.348 wall and
2.304 child CPU seconds across recorded cells and
the continuation controller. All 68 thermal readings
are clear. See `packed24-reference-numeric-r1`,
`packed24-reference-factor-r1/r2` and
`packed24-reference-divisor-r1/r2`.

###### One extra ECM curve on the first quotient

The checked `849d5be5` recipe has 272 first splits in
369 observed ordinary-width admissions. A primality check
leaves 159 composite quotients. Every quotient tries its
winning Suyama start and one independent start under the
same stage bounds and continuation. The original curve
is identified by its paid manifest rank. Each arm uses
one fresh scalar owner. The known GMP-ECM witness is
included as a positive control.

On the other 158 cases, the same curve splits two and a
new start splits three. The successful sets are disjoint.
All five hits are among the 121 quotients of at least 60
digits. The two curves cost 3.64 and 3.68 ms mean CPU,
respectively, across all 158. At 60 or more digits
those costs are 2.82 and 2.86 ms. The 10K and cubic
replays represent more of the smaller-quotient stratum.

All five new hits, the known case and four seeded
shared misses run through complete Factor. The
challengers classify the quotient and derive the
assignment from the live Factor result. A second
proper factor changes the returned divisor to the
exact product of the two factors. All 30 runs
complete with matching prime factorizations.

| Extra curve on ten selected parents | Whole wall / CPU | Target quotient SIQS jobs on six hit parents |
| --- | ---: | ---: |
| Installed | 8.046 / 25.029 s | 6 |
| Replay winning curve | 7.202 / 21.956 s | 3 |
| Independent curve | 6.755 / 19.729 s | 3 |

The two new same-curve hits avoid their quotient SIQS
jobs and save 0.631 wall and 2.555 CPU seconds in
total. The three new independent-curve hits also
avoid those jobs, saving 0.842 wall and 3.142 CPU
seconds. On four shared misses the extra curve and
dispatch cost roughly 3.6 ms per call. The common
quotient jobs match. Parallel SIQS can choose a
different valid first divisor and change work on
its descendants. The miss timing varies enough to
obscure a difference of this size.

A fixed-work trial reuses the same eight-thread
native owner for the winning curve and its quotient.
Each of eight cases at each of the three prefix
bounds runs four paired repetitions. Both ownership
approaches reproduce each original and replay factor
and charge the same work. The extra curve uses one
active lane in the retained team.

| Prefix B1/B2 | Fresh replay wall / CPU | Retained replay wall / CPU |
| --- | ---: | ---: |
| 200/7,700 | 2.30 / 2.30 ms | 0.28 / 0.33 ms |
| 2K/81K | 3.05 / 3.05 ms | 0.73 / 0.80 ms |
| 10K/600K | 7.56 / 7.56 ms | 3.91 / 4.23 ms |

The mean paired replay saving is 2.66 ms wall
(within-panel 95% interval 2.37–2.96) and 2.51 ms
CPU (2.27–2.78). Including the initial owner and
teardown gives similar savings. These data price
plan and team reuse on the winning modulus and
its quotient with matched work. The full timings
above use fresh scalar owners.

The census, whole comparison and ownership replay
charge 15.141/14.910, 52.245/96.432 and 7.300/7.106
wall/child CPU seconds, with 100 clear thermal
readings in total. The first complete-call harness
rejects checked short and numeric SIQS images and
expects all descendant jobs to agree. The corrected
controller preserves the three completed calls
and validates the common quotient job. See
`post-hit-curve-census-r1`,
`post-hit-curve-factor-r1/r2` and
`post-hit-curve-owner-r1`.

###### Held-out retained replay on composite quotients

The existing disjoint 1,536-parent draw supplies
344 ordinary late targets. Replaying the checked
paired24 route on them preserves all 253 original
hits and 91 misses. After a proper divisor, the
experiment admits a composite quotient of 60 or
more digits. Both arms test the quotient inside
the winning team, with sequential modulus resets.
The first divisor remains the published result
in this numerical comparison.

Of the 103 eligible quotients, each extra curve
splits two (95% Wilson interval 0.5–6.8%). The sets
are disjoint. All four splits occur after the
2K/81K tier, which accounts for 51 of the eligible
quotients. The 200 and 10K tiers account for 45
and seven. Across 103 replays, retained same and
independent curves use 0.071/0.079 and 0.072/0.080
wall/CPU seconds, respectively. Eligibility and
assignment preparation add 0.119 wall and 0.118
CPU seconds across 253 first splits. The observed
concentration at 2K motivates a new scoped trial.

The four additional hits and four seeded misses
then run through complete Factor. The experiment
publishes the product of the two valid divisors
after resetting the retained owner. All 24 calls
complete with matching prime factorizations.

| Policy on eight selected parents | Complete wall / CPU |
| --- | ---: |
| Installed | 3.978 / 11.303 s |
| Retained winning curve | 3.313 / 8.890 s |
| Retained independent curve | 3.307 / 9.176 s |

On its two held-out hits, reusing the winning
start avoids both quotient SIQS jobs and saves
0.740 wall and 2.470 CPU seconds. The independent
start avoids two other quotient jobs, saving
0.555 wall and 2.151 CPU seconds. All four shared
misses keep their quotient jobs. Mean measured
added cost on these misses is 0.71 and 0.70 ms
wall, including the live eligibility check.
Complete miss times vary more than the measured
replay cost. The deliberately hit-enriched panel
does not establish an overall choice between
the two starts.

A single strong compositeness witness at base two
admits the same 103 quotients among all 151 odd
quotients of 60 or more digits. Across twelve
alternating rounds its mean CPU price is 33 µs
per check, versus 580 µs for the full classifier.
A failed strong probable-prime test certifies
compositeness. A passing test leaves the quotient
with the ordinary portfolio, which assigns its
certainty separately. The measured match applies
to this sample. The first timing attempt stops at
import because this PyPy lacks gmpy2. The corrected
comparison uses project integer operations.

The held-out census and full comparisons charge
61.395/123.805 and 34.478/52.880 wall/child CPU
seconds. The gate comparison charges 2.102/2.080
controller seconds plus 0.991/0.973 in the first
recorded cells. All 130 thermal readings are clear.
See `post-hit-curve-retained-confirm-r1`,
`post-hit-curve-retained-factor-r1` and
`post-hit-witness-gate-r1/r2`.

###### Packaged two-start follow-up after a 2K split

The explicit paired24 follow-up on `941db519` uses a
base-two strong compositeness witness on quotients of
at least 60 digits after a 2K/81K split. The existing
retained owner first replays the winning start, then
one deterministic independent start if needed. The
prefix, cubic tail and paired suffix have separate
resume identities. A stop during optional work saves
the already published first split, its two children
and the actual charges. Resume abandons the optional
curve and advances the children.

A separate 768-parent draw supplies 186 ordinary
late targets. The packaged mode keeps the original
first splits, tier bounds, match order and image
identities. It admits 28 quotients and recovers three
extra divisors. One comes from the winning start
and two come from the independent start. All three
quotients have 62 digits. The 25 shared probe misses
add a paired mean 1.70 ms elapsed and 1.84 ms CPU.
Total target ECM elapsed/CPU for 186 cases is
9.852/41.592 s for paired24 and 9.987/41.745 s
with the follow-up.

| Complete calls | Paired24 wall / CPU | With follow-up wall / CPU |
| --- | ---: | ---: |
| Three added splits | 1.590 / 3.667 s | 0.974 / 1.215 s |
| Four shared probe misses | 1.470 / 3.885 s | 1.500 / 3.911 s |
| Two ineligible controls | 3.292 / 24.097 s | 3.222 / 24.054 s |
| Nine selected parents | 6.353 / 31.649 s | 5.697 / 29.180 s |

All 18 calls complete with matching prime
factorizations. Every added split avoids its
quotient SIQS job, saving a combined 0.616 wall
and 2.452 CPU seconds. Common probe misses keep
their exact quotient SIQS jobs. The full panel
is deliberately enriched for the changed
outcomes. The recorded payoff and numerical
admission share give separate evidence.

On 160 fixed target replays, clean, phase-timed,
sampled and allocation-logged runs each charge
115,456 actions including 6,326 in each optional
curve. The phase-timed run places both optional
curves at 1.44 ms elapsed and 1.56 ms CPU per
warm target. Across the 159 measured repetitions
the four modes use 3.550, 3.464, 3.595 and 3.627
CPU seconds. Sampling raises traced elapsed from
1.708 to 2.447 s. It includes 427 PRAC stacks
among 731 native lane samples outside condition
waits, with additional paired products and GCD
work. These stacks describe the complete fixed
target search. The phase timer prices the extra
curves.

Allocation stacks attribute 573,440 bytes to
the native team, 30,566 to its plan and 2,224 to
GMP reallocation. The three tracked totals agree
before and after each quotient reset and disappear
after close. Reachable PyPy bytes grow by 20,896
between the first and last live snapshot, while
the live CFFI object counts agree. Thirteen fewer
CData objects are reachable after release. The
traversed heap also includes interpreter storage.

The numerical, whole and profile controllers use
34.730/97.957, 22.082/70.658 and 12.996/19.473
wall/child CPU seconds, with 92 clear thermal
readings. See `quotient-followup-package-study-r1`,
`quotient-followup-package-whole-r1` and
`quotient-followup-profile-r1`.

Committed-only lint, 328 benchmark imports and the
corrected 42-test native preflight pass. The first
preflight had an incorrectly transcribed parent. The
first full suite rejects an automatic ECM file
fingerprint during the cancelled test's descendant
resume. The focused rerun in the same environment
passes. The repeated full suite uses a freshly
extracted copy of the same commit and passes 2,214
tests with 41 optional skips. It checks the original
and new native resume paths.

Across the repeat, file change times move on 189
of 190 recorded paths. Device, inode, size and
modification time agree at the two checkpoints.
Post-suite comparison verifies all 25 native binary
hashes and byte equality for the 114 tracked source
files in that set. These observations record the
metadata changes. The exact trigger of the initial
rejection remains unconfirmed. The two full attempts
cost 342.468/491.582 and 351.946/498.886 wall/child
CPU seconds. See `qa-quotient-followup-941db519-r1`,
`qa-quotient-followup-941db519-r1-full`,
`qa-quotient-followup-identity-r1` and
`qa-quotient-followup-941db519-r2-full`.

###### Verified image reuse and fixed paired-prefix plans

Two ordinary three-tier misses from the packaged
follow-up draw use exact checked `941db519` images.
The clean and observed passes preserve every
assignment and charge. The observer measures image
admission, dynamic loading, native plan construction
and team creation separately. Warm medians over nine
measured repetitions per input give these ranges.

| Paired B1/B2 | Constructor wall | Checked image wall | Native plan wall |
| --- | ---: | ---: | ---: |
| 200/7,700 | 2.02–2.06 ms | 1.75–1.77 ms | 0.032 ms |
| 2K/81K | 2.09–2.30 ms | 1.64–1.68 ms | 0.227–0.231 ms |
| 10K/600K | 3.34–3.36 ms | 1.67–1.68 ms | 1.446–1.459 ms |

Dynamic loading accounts for roughly 0.47–0.52 ms
of each image opening. Team creation is 0.053–0.062
ms. Clean complete prefix medians are 84.35 and
86.43 ms. With observation they are 86.83 and 86.32
ms. The scope and perturbation vary by input.

A separate experimental library constructs the
same native plan using prebuilt prime powers and
PRAC bytes. The independently generated continuation
table stores one byte per record. Even increments
advance the odd prime and the low bit records a
second prime reflected across its wheel center.
The three tables use 45,930 bytes for stage two
versus 183,720 bytes in the expanded records. The
largest increment is 138. The companion library
uses 100,040 bytes on disk. The UBSan oracle compares
every field, power, PRAC opcode and continuation
record with the native compiler. It checks all three
geometries and rejection of unsupported bounds or
wheels.

Four variants replay 24 targets in balanced order
with matched first factors, tier and tail outcomes,
and common miss work. The image-only variant holds
one checked packed handle across the ECM route. Its
plans and teams have their original lifetimes. The
table variant opens a separate verified companion
and creates ordinary destructible plan buffers.
The fourth variant combines those operations.

| Fixed target replay | Mean elapsed change on 12 complete misses | Mean elapsed change on 12 earlier hits |
| --- | ---: | ---: |
| Checked image reuse | −6.21 ms | −1.14 ms |
| Prebuilt plans | −1.96 ms | +1.21 ms |
| Both | −4.87 ms | +0.28 ms |

Across all 24, image reuse saves 3.68 ms mean elapsed
(within-panel paired interval 2.35–5.16 ms) and
3.97 ms CPU. The mean elapsed interval for the
prebuilt plans spans equal cost in both the miss
stratum and the overall panel. The 12 misses
complete all 140 prefix and 40 tail starts.

Ten separate parents price all four arms in fresh
processes through complete Factor. All 40 calls
return the same exact prime factorizations. Shared
target misses retain the same native SIQS jobs.

| Complete calls on ten parents | Whole wall / CPU | Target ECM wall / CPU |
| --- | ---: | ---: |
| Installed | 13.314 / 92.231 s | 0.731 / 2.980 s |
| Checked image reuse | 13.390 / 91.825 s | 0.699 / 2.950 s |
| Prebuilt plans | 13.428 / 91.608 s | 0.897 / 3.155 s |
| Both | 13.338 / 91.945 s | 0.860 / 3.106 s |

Image reuse saves a mean 3.24 ms elapsed in ECM
(paired interval 1.19–5.42 ms). Its mean whole
elapsed change is +7.66 ms (−9.28 to +27.75 ms).
Prebuilt plans add 16.63 ms to target elapsed in
the fresh processes. All whole elapsed intervals
span equal cost.

A separate ownership replay compares image reuse
with keeping its 10K/600K plan alive through the
cubic pass and lending it to the paired suffix.
Each target creates the plan once, uses it with
two independently destroyed native teams, and
releases it once before closing the image. Across
ten held-out misses with identical charged work,
retaining the plan changes mean elapsed by +1.49
ms (−1.63 to +5.50 ms). It remains isolated.

First-call attribution on another eight fresh
targets locates the companion cost in its binding.
Companion verification and dynamic loading take
roughly 0.09 and 0.42 ms. The original binding
costs 22.68 ms median. A separately generated and
verified prepared binding reduces that phase to
0.068 ms. Compared with image reuse alone, the
prepared companion saves 1.24 ms mean target
elapsed on four deep misses and adds 0.41 ms on
four shallow hits. This small cold sample prices
the corrected binding path. Complete Factor time
for that prepared variant remains open.

The attribution, numerical, whole, repeated-plan
and companion stages charge 5.439/17.214,
47.731/126.745, 92.027/405.400, 18.841/52.039
and 26.573/32.948 controller wall/child CPU
seconds, with 200 clear thermal readings. See
`paired-prefix-setup-r1`, `paired-prefix-prebuilt-r1`,
`paired-prefix-prebuilt-r1-whole`,
`paired-prefix-retained-plan-r1` and
`paired-prefix-companion-binding-r1`.

The scoped image heap and CPU replay preserves
5,284,786 actions per target, including 54,992
cubic and 974,064 suffix actions. Clean stock and
scoped measurements use 2.108/9.939 and
2.043/9.875 wall/CPU seconds across fourteen
warm targets. The sampling passes use
2.420/10.040 and 2.227/9.969 seconds. PRAC
accounts for 1,646 of 3,065 and 1,839 of 3,448
lane stacks outside condition waits. Both capture
the cubic tree and transform work. The counted
stacks cover the full target search.

Allocation stacks show 573,440 team bytes and
92,262 plan bytes in the cubic phase. Both sets
have released after the cubic owner closes,
while the checked packed image remains open.
The paired suffix then owns 573,440 team bytes,
195,584 plan bytes and 655,360 bytes for baby
points. Those allocations release at the end of
the scope. PyPy's reachable CData count drops
from 36 with the paired owner to 22 after close.
Allocation logging raises CPU to 15.301 s. The
first recorder supplies the wrong fixture key.
The corrected run preserves the source, case and
work. Both profile controllers charge
24.172/71.267 wall/child CPU seconds with 12
clear thermal readings. See
`paired-prefix-lease-profile-r1/r2`.

The checked image lease has a repeatable
first-target saving in these studies. Whole
elapsed remains uncertain. Retained plans and
the prepared companion remain isolated with
different memory and loading costs.

###### Stage-two orders behind eight earlier GMP-ECM splits

The eight same-factor cases from the 96-target
comparison where GMP-ECM splits earlier all
reproduce at their original sigma. Independent
stage-one arithmetic matches the reference's
affine points. Each early hit is explained by
a linear stage-two collision with a prime
residual order above the requested limit.

| Requested B1/B2 | Exact residual orders on the earlier starts |
| --- | --- |
| 200/7,700 | 8,747 and 10,271 |
| 2K/81K | 89,003, 94,327, 96,059, 98,801, 101,383 and 107,671 |

The packed native image misses all eight at
the requested bounds and finds every original
factor with B2 set to the proved order. For
the two orders 94,327 and 96,059, it also hits
at one below the order because the paired
x-coordinate tests can cover a reflected
index outside the bound. This is a
geometry-dependent effect.

The witnessed reference rectangles test 305
prime orders above 7,700 up to 11,161 and 2,724
above 81K up to 115,693. Their coverage is
81.3% and 90.6% of the corresponding contiguous
prime intervals. Exact recovery on earlier
starts does not determine whether wider work
earns its recurring price on new targets.
The controller uses 8.863 wall and 8.690 child
CPU seconds with 32 clear thermal readings.
See `shallow-reference-rank-orders-r1`.

###### Wider or longer 2K ECM schedules

A pilot on twelve retained middle-tier misses prices
B2=112,000 against the existing B2=81,000 and two
longer quotas at 81,000. Eleven remain misses in all
four arms. On the two separate coverage witnesses,
112,000 recovers the earlier GMP-ECM split on
`fresh-32k-222` and still returns the single native
factor on `fresh-32k-382`. Paired stage two checks
groups of at most 128 terms and returns the first
proper GCD. A wider bound does not collect subsequent
factors from that curve after a successful GCD.

A disjoint draw of 640 uniform 80-digit parents has
194 first late admissions, with 158 reaching the 2K
tier. Both candidates preserve the original ordered
starts and all other tiers. The wider option uses
30 starts at 112,000. The longer option appends five
independent starts at 81,000, pricing about the same
per miss. All arms use eight native threads.

| Middle tier at B1=2K | Middle-tier splits | Final splits | Total ECM wall / CPU | Mean CPU on 91 common middle-tier misses |
| --- | ---: | ---: | ---: | ---: |
| 30 starts at 81,000 | 66 | 133 | 13.631 / 60.057 s | 36.58 ms |
| 30 starts at 112,000 | 66 | 133 | 13.937 / 60.675 s | 41.47 ms |
| 35 starts at 81,000 | 67 | 133 | 13.832 / 60.444 s | 41.79 ms |

All 133 final divisors agree. The extra starts move
one split from start 28 of the 10K tier to start 33 of
the 2K tier. In the complete replay, the three schedules
take 110, 111 and 76 ms on that parent, respectively,
with no native SIQS visits. A sampled shared miss takes
1.510, 1.661 and 1.505 s in the same order, using the
same seeded ten-worker 72-digit SIQS job. All six
complete calls reconstruct and preserve the relevant
SIQS visits.

Keep the current 2K tier. The pilot verifies that search
coverage can recover the historical witness. Neither
candidate adds a final split on the fresh draw, and both
increase total ECM CPU. The whole replays price one moved
split and one miss without estimating a parent-level
population gain. The numerical controllers charge 82.893
wall and 221.778 child CPU seconds, including an empty
checkpoint recorder failure. The revised controller
preserves all 640 admissions and one complete three-arm
case. The six whole calls charge 6.808 wall and 37.248
child CPU seconds. See `late-middle-tier-price-r1`,
`late-middle-tier-fresh-r1`, `late-middle-tier-fresh-r2`
and `late-middle-tier-factor-r1`.

###### Matched CPU budgets for the packed 2K tier

The packed follow-up image from committed-only `941db519`
prices shorter lists of wider starts against the existing
2K/81K tier. All arms run eight threads. The paired plans
and optional quotient probes use each arm's own B2.
Surviving starts and every later tier keep their original
curve assignments. On 16 separate middle-tier misses with
all arms settled, the 81K/30, 96K/28, 108K/26 and 116K/25
recipes use 26.85, 27.30, 26.62 and 27.22 ms of mean ECM CPU.

A disjoint screen of 273 ordinary late targets retains 47
earlier splits that never reach the changed tier. All 226
affected calls settle. Six previously explained GMP-ECM
coverage cases are replayed separately. Each wider arm
finds all six original divisors at 2K. The existing arm
finds five there and the sixth later.

| 2K recipe | 2K splits | Final splits | Total target ECM wall / CPU |
| --- | ---: | ---: | ---: |
| 81K / 30 starts | 97 | 155 | 15.425 / 66.815 s |
| 96K / 28 starts | 96 | 155 | 15.581 / 66.985 s |
| 108K / 26 starts | 95 | 155 | 15.619 / 67.035 s |
| 116K / 25 starts | 96 | 156 | 15.324 / 66.119 s |

On 70 shared final misses, 81K and 116K use 49.949 and
49.876 CPU seconds. Three same-divisor hits move to later
tiers at 116K when the shorter list drops their winning
starts. The new split avoids visiting those later tiers.

All 44 complete calls on 11 selected parents reconstruct
the same exact prime factorizations. The selection includes
both changed divisors, three moved hits and six controls.
The four arms total 15.193, 14.377, 14.837 and 13.495
seconds inside Factor. The selected panel's paired interval
for the 116K wall change spans zero. Shared target SIQS jobs
keep their image, size, seed and worker count.

- On `paired-bounds-fresh-0393`, 116K finds the 19-digit
  divisor on middle-tier start 17. Factor does one 53-digit
  SIQS job. The existing schedule misses and does 72- and
  44-digit SIQS jobs. Complete Factor wall/CPU falls from
  1.518/10.827 to 0.239/0.370 s. From fresh interpreter
  launch through exit, wall falls from 2.073 to 0.788 s.
- On `paired-bounds-fresh-0478`, 108K and 116K find a
  14-digit divisor on middle-tier start 20. The existing
  recipe finds a 17-digit divisor on the first 10K start.
  SIQS grows from 58 to 61 digits and complete Factor
  wall/CPU rises from 0.226/0.509 to 0.394/1.167 s at 116K.

The pilot, screen and first whole replay charge
175.572 wall and 735.894 child CPU seconds with 176
thermal readings. See `quotient-middle-budget-pilot-r1`,
`quotient-middle-budget-screen-r1` and
`quotient-middle-budget-whole-r1`.

The frozen 116K/25 recipe then runs on 328 ordinary
targets from a separate parent draw, excluding calibration
and earlier comparison inputs. Of 266 that reach 2K,
both schedules split 184. The existing recipe finds 112
at 2K and the 116K recipe finds 108. Total target ECM
wall/CPU grows from 18.021/75.101 to 18.256/75.653 s.
On 82 shared final misses, the wider arm adds 1.76 ms
wall and 1.71 ms CPU per target on average.

Both changed divisors reproduce through complete Factor.
On one parent, SIQS grows from 55 to 61 digits and
wall/CPU rises from 0.263/0.453 to 0.424/1.023 s. On the
other, the initial SIQS job grows from 58 to 59 digits
and a 39-digit SIQS call follows. Complete wall/CPU
falls from 0.699/2.073 to 0.341/0.647 s. Each result
is one paired replay. All four calls complete and agree
on the exact prime factorizations.

Independent Montgomery arithmetic proves residual prime
orders of 110,603 and 101,537 for the two changed
wide-arm splits in the first draw. The two in confirmation
have orders 101,477 and 88,093. All four orders exceed
the existing bound. The wider search reaches new
collisions without a net split gain on the confirmation
draw. Keep the existing 2K schedule. Selective work on
expensive composite quotients remains separate from
widening the tier for every start.

The confirmation and both whole pairs use 67.153 wall
and 183.458 child CPU seconds with 90 thermal readings.
See `quotient-middle-budget-confirm-r1`,
`quotient-middle-budget-confirm-whole-r1` and
`quotient-middle-budget-orders-r1`.

###### Matching the 2K reference coverage with a packed wheel

The checked packed image from `7e32bd4c` replays
the original 30 Suyama starts on 16 237–252-bit
middle-tier misses. The native arithmetic stays
the same. Wheel 630 enables fused packed products
and 512-term GCD batches on these moduli.

| 2K continuation | Mean of per-input median wall / CPU | Charged actions per miss | Known reference hits |
| --- | ---: | ---: | ---: |
| 81K, wheel 210 | 9.68 / 31.43 ms | 189,780 | 0/6 |
| 81K, wheel 630 | 9.01 / 28.48 ms | 189,780 | 0/6 |
| 116K, wheel 210 | 10.88 / 36.28 ms | 264,360 | 6/6 |
| 116K, wheel 630 | 9.81 / 31.10 ms | 263,940 | 6/6 |
| 116K, wheel 2,310 | 11.25 / 40.06 ms | 260,460 | 6/6 |

The six known cases replay their single original
reference start. Four repeats per case agree on
the exact factor, stage and rank for each recipe.

The frozen 116K/wheel-630 recipe then replays the
recorded 2K admissions of a separate 3,072-parent
draw. The route preserves all curve assignments,
the 30-start quota and the other tiers. Admitted
post-hit attempts reuse the chosen tier's immutable
plan. The controller's initial runtime projection
underprices complete target searches. Its CPU
allowance admits the first 384 complete pairs in
random order, leaving 150 frozen admissions
unmeasured. All 384 paired searches settle.

| Full target search | 2K splits | Final target splits | Total wall / CPU |
| --- | ---: | ---: | ---: |
| Installed 81K, wheel 210 | 159 | 253 | 41.796 / 189.155 s |
| 116K, wheel 630 | 163 | 253 | 42.300 / 188.117 s |

The four new 2K splits move from the 10K tier.
Three recover the same divisor earlier. One
recovers a different divisor. Independent prime-field
arithmetic proves their stage-one point orders are
84,047, 84,509, 92,639 and 111,641. All four exceed
the installed 81K limit. On 131 shared target
misses the paired changes are +2.06 ms elapsed
(95% interval −1.67 to +5.89 ms) and −7.69 ms CPU
(−20.54 to +5.05 ms) per miss.

The four earlier splits and five seeded controls
replay through complete Factor. The GMP-ECM 7.0.7
arm replaces the 2K primary search at nominal
81K and uses the same 30-start stream with eight
drained processes. It retains the ordinary native
owner for a possible quotient probe. Both native
arms use eight threads. GMP-ECM finds the same
four earlier divisors at the same ranks as wider
B4c. All 27 calls complete with identical exact
prime lists. The four common misses preserve the
original seeded SIQS assignments.

| Engine at the 2K tier | Full Factor wall / CPU | Complete target ECM wall / CPU | Fresh process wall |
| --- | ---: | ---: | ---: |
| Installed B4c | 20.888 / 133.498 s | 0.916 / 3.680 s | 34.208 s |
| Wider B4c | 21.420 / 133.770 s | 0.832 / 3.413 s | 34.542 s |
| GMP-ECM 7.0.7 | 22.180 / 135.577 s | 1.177 / 4.384 s | 36.695 s |

The three same-divisor earlier hits take 0.597,
0.541 and 0.637 s whole, respectively. On the
changed divisor the 52-digit first SIQS job grows
to 56 digits. The complete pair takes 0.330 versus
0.407 s, although target ECM falls from 32 to
15 ms. The GMP-ECM arm obtains the same smaller
divisor in 45 ms of target ECM and takes 1.203 s
whole on this one replay. Across all nine, wider
minus installed wall is +59 ms per case (paired
interval −2 to +146 ms). The comparison selects
for changed outcomes. Keep the existing 2K
allocation. Matched early reference coverage
alone has no demonstrated whole benefit.

A fixed 245-bit miss profiles 120 retained
30-curve batches. Clean CPU is 2.635 and
2.665 s. A short start delay places both runs
inside sampling after the first stock capture
found only waits. The aligned samples increase
CPU by 12% and 29%. Outside lane waits there
are 1,588 and 2,222 stacks. PRAC appears in 830
and 1,181. GCD appears in 122 and 93, and the
fused stage-two term appears in 425 wide stacks.
The ordinary giant-block preparation appears
in 196 stacks at wheel 210 and 134 at wheel 630.
Stack categories overlap, and the instrumented
counts do not price the difference.

Allocation captures retain 573,440 tagged team
bytes in each arm. Wheel 630 adds 655,360 bytes
across eight expanded baby buffers and 24,576
bytes in the plan. The allocation stack starts
at worker batch admission under
`ref_batch_reserve_babies`. The logs show the
team, plan and added baby capacity release at
owner close. Reachable CFFI data objects drop
from 35 to 22 in the wider arm. Allocation logging
raises wide CPU by 37%. The stage-two leaf is
used by both sizes of wheel in principle. Pricing
packed terms at fixed geometry would separate
arithmetic gains from the change in divisor
coverage and baby storage.

The timed stages charge 245.009 wall and
896.491 child CPU seconds with 148 clear
thermal queries. The first whole driver uses
the geometry probe's incompatible process
protocol. The revision uses the checked
streaming probe, carries both native calls and
retains the failed charges. Two short order
oracle revisions correct their call signature
and disambiguate the two affine signs.
See `middle-packed-coverage-price-r1`,
`middle-packed-coverage-fresh-r1`,
`middle-packed-coverage-whole-r1/r2`,
`middle-packed-coverage-orders-r3`,
`middle-packed-coverage-profile-r1` and
`middle-packed-coverage-profile-sample-r2`.

###### Fused stage-two terms at wheel 210

A checked ARM64 experiment keeps the wheel, bounds
and ordered Suyama starts fixed at 200/7,700
and 2K/81K. The fixed-cadence arm uses the in-tree
four-word fused subtraction and Montgomery product
while retaining the ordinary 128-term GCD sequence.
The separate 512-term arm changes that sequence.
Both prototypes pass 5,973 GMP-checked fused
products and saturated-batch recovery under UBSan.

The pilot uses 16 retained 2K misses and 12 retained
hits. At 128 terms the kernel preserves all accepted
actions, factors and ranks. Mean per-input median
CPU through the 30-start miss falls from 43.37 to
42.05 ms. The 512-term arm uses 40.59 ms and
188,730 actions versus 189,780 at the original
cadence. All three arms agree on the 12 outcomes.

Thirty-six independent admitted parents come from
the reserved 2K draw, disjoint from those used for
the initial price. Twenty-four 2K misses and
12 hits preserve factors, rank and accepted work
with 128 terms. On the misses:

| Wheel-210 image | 2K search wall / CPU | 2K open/search/close wall / CPU |
| --- | ---: | ---: |
| Installed | 6.50 / 29.43 ms | 10.35 / 33.43 ms |
| Fused, 128 terms | 6.06 / 27.00 ms | 9.44 / 30.46 ms |
| Fused, 512 terms | 6.43 / 28.81 ms | 10.16 / 32.73 ms |

Rows give means of per-input medians. At 128 terms,
the mean paired elapsed/CPU ratios are 0.937/0.923.
The 95% intervals are 0.912–0.962 and 0.894–0.951.
At 512 terms the paired CPU interval is 0.952–1.007.
At 200/7,700 all 36 ten-start batches miss.
The fixed-cadence arm's paired CPU ratio is 0.948
(0.916–0.979) at identical work.

Twelve separately selected parents replay through
complete Factor on the installed and 128-term
prototype images. All 24 calls reconstruct the
same prime factorizations. The first 2K outcomes
and all accepted work match. The four complete
target misses keep the same seeded SIQS jobs.

| Endpoint on 12 parents | Installed | Fused, 128 terms |
| --- | ---: | ---: |
| First 2K search wall / CPU | 0.067 / 0.238 s | 0.067 / 0.236 s |
| Complete target ECM wall / CPU | 0.959 / 3.914 s | 0.971 / 4.001 s |
| Whole Factor wall / CPU | 21.752 / 134.463 s | 22.692 / 137.220 s |
| Fresh-process wall | 35.646 s | 36.229 s |

The within-panel paired whole elapsed change is
+78 ms per parent (+10 to +154 ms). Most of the
additional CPU occurs after the measured ECM
target. This is a selected replay and leaves
the source of the later cost uncertain. The
whole results give no basis for routing to the
image automatically. The three controllers
charge 133.028 wall and 372.674 child CPU seconds
with 126 clear thermal readings. See
`paired-wheel210-fused-r1`,
`paired-wheel210-fused-confirm-r1` and
`paired-wheel210-fused-whole-r1`.

The explicit `prac-arm64-canonical-vector4-packed-wheel210`
image has a separate source and resume identity.
It chooses the wheel-210 term layout during
stage-two setup and uses the ordinary action at
the 128-term accumulator boundary. The ordinary
action reads the accumulator at this boundary.
The packed recovery path reads the saved terms
in their original order. Older images retain
their source and byte identities.

Committed-only checks at `c7575c52` pass 21
reference manifest checks, the carried UBSan
arithmetic and recovery proof, 19 focused tests,
lint, 328 benchmark imports, and the 2,225-test
suite with 41 optional skips. The first diagnostic
manifest check omitted the older short radix
option. It is corrected in the new verifier.
A separate lint failure is corrected by formatting
the committed build and tests. The checked native
bytes and passing arithmetic proof carry forward.
The full suite uses 431.754 wall and 688.168 child
CPU seconds.

The packaged dispatch replays all 36 numerical
cases with identical accepted work, divisors and
ranks. On the 24 whole-tier misses the mean paired
CPU ratio is 0.951 (95% interval 0.924–0.978) for
search and 0.957 (0.933–0.984) through close.
The corresponding wall ratios are 0.969
(0.954–0.984) and 0.985 (0.971–0.999). At 200
the search CPU ratio is 0.964 (0.935–0.993);
through-close uncertainty spans equal cost.
This recosts the checked build on the same panel
used for the prototype confirmation.

A retained profile uses the same 30 starts in
120 repeats on one 245-bit miss. The clean CPU
observation is 2.773 s installed and 3.237 s
fused on this input. Sampling adds 39% and 46%
CPU on the two runs. Of 2,251 and 2,773 active
lane stacks, the fused ARM64 term appears in 381
candidate stacks. The ordinary product routines
appear in 487 and 321. Both runs still spend much
of their active work in PRAC, and both decode and
normalize giants through the same geometry.
The sample categories overlap.

Both captures retain 573,440 tagged team bytes
and 30,566 plan bytes. The team retains ordinary
wheel-210 baby points in the batch buffer. The
fused term stores four words inside the already
allocated recovery array. The native tagged
groups release at owner close. Reachable PyPy
CFFI data objects fall from 35 to 22 in each arm.
The ready and retained paths run through the
team and immutable plan owners. The native
captures use the same numerical actions as the
clean retained run.

Eight clean interleaved pairs replay that same
retained miss in one process. Per 32 batches the
median CPU is 1.416 s installed and 1.382 s fused.
Median wall is 0.269 and 0.270 s. This replay
does not reproduce the slower retained profile
observation. The 36-case price and one-input
profile answer different questions.

See `qa-fused-wheel210-c7575c52-r1` and its
full-suite receipt, `paired-wheel210-checked-r1`,
`paired-wheel210-checked-profile-r1` and
`paired-wheel210-retained-clean-r1`.

###### Replaying the 10K tier and handing off both divisors

Four archived draws supply 178 ordinary 10K prefix splits.
All 178 reproduce with the current packed paired24
follow-up build from `941db519`. The 10K stage uses
10K/600K and the original 554K curve identities. A
base-two compositeness witness selects 65 quotients of
55 digits or more. The other recorded primary splits
include prime and shorter quotients. The screen runs
the existing policy, one replay of the winning start,
and one independent start in rotated order. The
extra arms retain the winning plan and owner.

| Composite quotient | Eligible | Winning hits | Independent hits | Mean replay CPU, winning / independent |
| --- | ---: | ---: | ---: | ---: |
| 55–59 digits | 51 | 0 | 3 | 4.60 / 4.59 ms |
| 60 or more digits | 14 | 1 | 1 | 3.05 / 3.00 ms |

The 60-digit and larger hits both reproduce earlier
checks, including the combined GMP-ECM divisor on
`paired-bounds-fresh-1226`. Only two eligible quotients
in this band are new to follow-up. In the shorter band,
37 have no earlier follow-up and all three independent
hits are in those 37. None of the 178 targets are censored.

All five hits and four seeded shared misses run under
all three policies through complete Factor. All 27
calls reconstruct matching exact factor lists. Each
additional divisor bypasses the original quotient's
SIQS job. One such parent still slows down. Its
56-digit SIQS case is replaced by more downstream
work, including splitting the product of the
already-known ECM divisors. On the GMP-ECM witness,
the winning replay removes a 61-digit SIQS job and
lowers CPU from 1.005 to 0.400 s with similar wall.

An isolated handoff queues the two known divisors
and the remaining cofactor as three ordinary pieces.
Each policy runs twice on each successful parent,
with reversed order in the second pair. Both use the
same paid ECM probe and verified SIQS images. All twenty calls complete and
agree on the exact factorizations. The combined arm
splits the divisor product again in every pair.

| Handoff on the five successful parents, two calls each | Whole Factor wall / CPU | Fresh process wall | Refactored products |
| --- | ---: | ---: | ---: |
| Combined divisor | 5.974 / 7.482 s | 12.685 s | 10 |
| Separate known parts | 2.254 / 3.817 s | 8.880 s | 0 |

The biggest paired effect is on `packed-depth-fresh-0223`.
Factor repeats ECM on the 33-digit product in both
combined runs. The separate queue lowers the mean
whole Factor time from 1.038 to 0.197 s on that parent.
This panel isolates the handoff on selected hits.
A routine 10K probe still needs a fresh yield and
whole-portfolio comparison.

The three controllers charge 82.539 wall and 148.358
child CPU seconds, with 134 thermal readings. See
`quotient-10k-followup-r1`, `quotient-10k-followup-whole-r1`
and `quotient-10k-split-parts-r1`.

The committed `63998f30` mode keeps the existing 2K
attempts, uses one independent 10K attempt at 55–59
digits, and queues both divisors directly on success.
On a fresh draw of 1,536 uniform 80-digit parents,
389 reach the ordinary prefix and 89 split at 10K.
The new 10K attempt finds no second divisor on 22
eligible quotients. The existing 2K policy adds
four divisors on 52 eligible quotients. All parents
settle at the declared first boundary.

All four 2K successes and five seeded 10K misses
replay through the old and new packaged allocations.
All 18 calls complete and agree on the exact factors.
On the four 2K hits, direct handoff lowers elapsed
time on every parent and total wall/CPU from
1.160/1.346 to 0.671/0.860 s. Fresh process wall
falls from 3.531 to 3.156 s. On five 10K misses,
the original quotient jobs match. Total wall/CPU
is 1.774/4.172 versus 1.885/4.432 s. The extra
ECM uses another 0.049 s of target CPU in these
calls. Wider 10K admission remains experimental.
This selected follow-up panel gives no parent-level
mean across the full draw.

Committed-only verification passes 47 focused tests,
lint and 328 runner imports, then all 2,219 tests
with 41 optional skips. The first fresh recorder
fails before emitting a case because it treats a
prepopulated observation as a repeated boundary.
The revised recorder repeats the same frozen draw
and charges the failed attempt. The fresh discovery
and complete-call controllers together, including
the recorder failure, use 155.514 wall and 215.398
child CPU seconds with 192 thermal readings. See
`quotient-split-fresh-r1/r2` and
`quotient-split-fresh-whole-r1`.

###### Four-word ARM64 arithmetic for shorter ECM quotients

Archived 10K probe misses show a cost jump at the
192-bit word boundary. The isolated native image
uses Montgomery radix 2^256 on three-word moduli
so they can use the existing four-word ARM64 point
and residue routines. It keeps the 128-term stage-two
GCD boundaries. The experiment calls the same C API
with a retained plan in the pinned, rebuilt control
and padded images.

A pilot prices 20 distinct three-word misses and
eight four-word misses, four times each. All five
archived hits also reproduce their factors and
actions through all three images. Median CPU for
three-word misses is 4.201 ms in the pinned image,
4.185 ms in the rebuild and 2.586 ms with padding.

The same images then price every probe from the
fresh 10K attempt cohort. Exact actions and outcomes
agree on all 88 start repetitions. All 19 three-word
quotients use less median CPU under padding than the
rebuild. Pinned, rebuilt and padded median CPU times
are 4.131, 3.995 and 2.566 ms. A resample over the
19 quotients puts the mean of the per-quotient
paired median CPU ratios at 0.590, with a 95% interval
of 0.555–0.620. Keep repetitions grouped by modulus.

The four-word controls grow by roughly 3–4% CPU
against the rebuild in these trials. This image
checks the high word at every packed stage-two
dispatch. A new image should move that eligibility
check outside the hot loop and be priced through the
retained thread team and complete Factor. The scalar
results establish an arithmetic improvement. The
working branch remains opt-in. The two controllers
charge 6.659 wall and 6.120 child CPU seconds with
10 thermal readings. See `quotient-short-radix-pilot-r1`
and `quotient-short-radix-confirm-r1`.

###### Retained three-word point radix in the checked image

Commit `7e32bd4c` builds a separate packed image with
`--short-point-radix`. The packed and ordinary stage-two
routines are selected at stage-two setup. Quotient resets
recompute the Montgomery constants from the current modulus.
The older images retain their source identities and byte
hashes in committed-only preflight.

A matched retained-team screen uses all 22 fresh 10K
probes, five earlier positive controls, and twelve
eight-start four-word misses. The two checked images
settle 117 paired repetitions. Primary factors, quotient
factors, stage, saturation and paid actions agree.
The full batches use eight lanes. Each quotient probe
uses one lane of the retained team.

| Retained work | Distinct moduli | Median CPU, packed / short image | Median wall, packed / short image |
| --- | ---: | ---: | ---: |
| Three-word probe misses | 19 | 4.679 / 3.127 ms | 4.308 / 2.806 ms |
| Four-word probe misses | 3 | 2.854 / 2.862 ms | 2.578 / 2.596 ms |
| Four-word eight-start misses | 12 | 29.149 / 29.693 ms | 6.085 / 6.191 ms |

On three-word misses, the mean of the per-modulus
paired median CPU ratios is 0.640, with a 95% resample
interval of 0.605–0.669. On the twelve full four-word
misses the ratio is 1.0134, with an interval of
1.0064–1.0207. Selection at stage-two setup keeps
the smaller-width gain and leaves a modest cost on
full four-word batches.

All 58 Factor calls on 29 selected parents reconstruct
matching prime factorizations. Both keep the same
allocation, target states, paid ECM action counts and
target SIQS jobs. The target switches the image and
descendants use their usual policy.

| Complete Factor panel | Inputs | Factor wall, packed / short | Target ECM CPU, packed / short | Fresh-process wall, packed / short |
| --- | ---: | ---: | ---: | ---: |
| Three-word probe misses | 19 | 6.571 / 6.149 s | 3.081 / 2.915 s | 35.108 / 35.321 s |
| Four-word probe misses | 3 | 1.270 / 1.291 s | 0.472 / 0.503 s | 6.000 / 6.038 s |
| Known extra divisor | 3 | 0.562 / 0.503 s | 0.259 / 0.255 s | 4.765 / 4.832 s |
| Full wide-route controls | 4 | 17.784 / 18.144 s | 3.292 / 3.289 s | 24.516 / 24.583 s |

For the 19 short probes, the paired per-parent wall
change inside Factor spans −64.2 to +6.7 ms. The workload
does not establish a whole-call gain. The checked image
can be selected for paired ECM experiments.

Separate samples repeat one fixed 40,816-action short
probe and one 324,688-action wide batch. All samples
account for the coordinator and eight lanes. On the
short probe, 289 lane samples include the portable
PRAC multiply and square path in the packed image.
The short image records 312 with the ARM64 PRAC
product or combined add/subtract and none under the
portable helper. The larger wide-batch sampling costs
vary substantially between instrumented and clean
runs. The two images also inline and tail-call their
stage-two routines differently. The stack evidence
locates the short saving and leaves the wide cost
unattributed.

Native allocations are identical at every measured
boundary. One owner retains 573,440 team bytes and
195,584 plan bytes. The first search adds 655,360
baby-point bytes and 2,160 bytes in tracked GMP
reallocations. Rebinding to a three-word modulus
keeps the same retained buffers. They release on
close, when PyPy's reachable CData count falls from
35 to 22 in both images. Native ownership paths run
through the team and batch constructors and the
baby reservation. The totals describe retained
capacity, with separate allocator logging overhead.

The retained, whole and diagnostic controllers use
177.560 wall and 437.524 child CPU seconds with 150
thermal readings. See `short-point-radix-team-r1`,
`short-point-radix-whole-r1` and
`short-point-radix-profile-r1`.

Committed-only preflight verifies 19 retained native
reference manifests, the short and ordinary arithmetic
fixture under UBSan, 16 focused tests, lint and 328
benchmark imports. The full committed suite runs 2,222
tests with 41 optional skips. It charges 404.703 wall
and 655.165 child CPU seconds. See
`qa-short-point-radix-7e32bd4c-r1` and its full-suite
receipt.

Two isolated multiplication trials retain radix 2^256.
Skipping the zero high modulus word verifies 3,510 GMP
oracle tuples and both alias directions. Its 19-modulus
paired CPU ratio has a mean of 0.997 and a 95% interval
of 0.989–1.007. A second kernel also skips the fourth
product row when both operands have three words. It
retains the fourth Montgomery cancellation. The 3,120
oracle tuples cover the canonical range through 192 bits
and the redundant 4N range through 190 bits. The fixed
price on 15 moduli has a mean paired CPU ratio of 0.982
with a 95% interval of 0.935–1.037. Neither isolated
trial establishes a performance gain. They charge
1.677 wall and 0.782 child CPU seconds with 12 thermal
readings. See `short-point-zero-word-pilot-r1` and
`short-point-zero-operands-pilot-r1`.

###### Paired ECM before native SIQS on three-word cofactors

A recorded uniform draw of 1,536 80-digit parents
supplies 35 composite cofactors with 52–58 digits and
at most 192 bits after a verified prefix split. The
matched screen uses identical eight-start streams
on the packed and short images of `7e32bd4c`. Every
factor and winning rank agrees. On shared misses the
two images charge identical ECM actions.

| Eight-curve tier | Splits of 35 | Mean miss CPU, packed / short | Mean miss wall, packed / short |
| --- | ---: | ---: | ---: |
| 2K/81K | 2 | 14.59 / 9.49 ms | 2.79 / 2.20 ms |
| 10K/600K | 5 | 72.05 / 47.28 ms | 12.39 / 8.89 ms |
| 32K/3M | 7 | 263.34 / 172.24 ms | 44.73 / 34.84 ms |

Four of the five 10K hits occur at ranks one through
four. Freeze four starts at 10K/600K and wheel 630,
then compare the extra search with immediate native
SIQS at the descendant's real handoff. The original
Factor allocation and primary search agree between
arms. The extra team fully closes before SIQS can
start. It uses four workers and preserves the exact
four-worker native SIQS job on every shared miss.

| Complete Factor population | Inputs | Factor wall, immediate / extra | Factor CPU, immediate / extra | Fresh-process wall, immediate / extra |
| --- | ---: | ---: | ---: | ---: |
| Screen | 35 | 11.853 / 11.027 s | 24.538 / 22.925 s | 50.562 / 49.987 s |
| Separate confirmation | 46 | 14.368 / 14.638 s | 29.567 / 30.866 s | 65.929 / 65.628 s |

All paired calls complete with matching exact factors.
The four screen hits save 1.186 s of Factor wall and
the 31 misses add 0.360 s. The 95% paired per-parent
interval is −79.8 to +9.6 ms. On the same 12 selected
parents the packed-to-short comparison reduces the
extra wave's paid CPU from 0.337 to 0.221 s. That
subset includes all four hits and gives no population
estimate of a whole-call image gain.

The independent archived draw has the same 46
admissions under the current primary route. Three
numerical hits occur in the fixed wave. Complete
Factor already splits one of those cofactors before
the measured handoff in both policies. The first whole
checker rejects that ordinary completion.
The revised whole controller carries all 42 previously
paid pairs, records the pre-handoff exit, and runs the
four remaining pairs. The combined Factor wall change
on the 46 parents has a 95% paired per-parent interval
of +2.0 to +9.5 ms. The unfiltered wave does not earn
its cost on confirmation.

All six new splits at the live handoff across these
two cohorts follow a 2K primary split. The 56
cofactors left by 10K primary splits have no extra
hit under the fixed wave. This grouping is observed
after the comparison and motivates a predeclared
conditional trial. The initial stages charge 279.057
wall and 353.099 child CPU seconds, including the
recorder failure. See `short-cofactor-crossover-numeric-r1`,
`short-cofactor-crossover-whole-r1`,
`short-cofactor-crossover-holdout-r2` and
`short-cofactor-crossover-confirm-whole-r1/r2`.

###### Conditional short-cofactor pretest after a 2K split

The two prior whole panels show a composition change
within the 55–58-digit band. The median smallest
factor has 17.5 digits after a 2K split on 22 parents,
among factors identified at complete Factor. After
a 10K split it has 23.5 digits on 44 parents. The
trial policy observes the previous tier and current
cofactor width. Those later factors are used only
to explain the measured cohorts.

A new uniform draw of 3,072 80-digit parents records
every original disposition, including 15 primes,
709 preprocessing exits and 1,279 SIQS-first exits.
After both shallow tiers miss, 307 observed prefixes
stop at the predeclared numerical boundary before
starting 10K. Their classification reflects this
recorder boundary. An exact 2K split occurs on 227
parents. Nineteen have an unreduced 52–58-digit
composite of at most 192 bits after the primary
divisor. The four-start 10K/600K stream is derived
from the parent seed, lineage and quotient. All 19
reach the live SIQS handoff in both whole arms.

The short image finds two additional splits, both
on 58-digit cofactors, and both avoid the original
SIQS job. All 38 complete Factor calls reconstruct
the same prime lists. Whole wall/CPU is 5.846/11.142
s for immediate SIQS and 5.766/10.660 s for the new
wave. Fresh-process wall is 50.933 and 50.866 s.
The paired per-parent wall interval is −26.3 to
+13.8 ms. This is an exploratory conditional gain
inside the Factor call, with uncertain net savings.

A preselected width-stratified subset of 12 parents
also runs B4a and GMP-ECM. Each ECM arm uses the
same four Suyama starts and requested B1/B2.
B4a uses its classical whole-curve continuation.
The reference chooses its own stage-two geometry.
All three ECM arms find the same two divisors on
the same ranks. Each shared miss uses the same
checked SIQS job. The B4a native team and the four
single-threaded reference processes drain before
Factor advances to SIQS.

| Algorithm at the measured handoff | Splits of 12 | Extra wave wall / CPU | Factor wall / CPU | Fresh-process wall |
| --- | ---: | ---: | ---: | ---: |
| Immediate native SIQS | 0 | 0 / 0 s | 3.832 / 7.024 s | 32.016 s |
| B4c short image | 2 | 0.110 / 0.226 s | 3.639 / 6.336 s | 31.907 s |
| B4a whole native | 2 | 0.838 / 1.604 s | 4.334 / 7.780 s | 33.133 s |
| GMP-ECM 7.0.7 | 2 | 0.303 / 0.598 s | 3.861 / 6.780 s | 32.293 s |

A repeated native open/search/close trial then
holds all start counts and orders fixed at one,
two and four workers. Across the 17 misses, the
mean of per-input median wall/CPU is 19.43/19.43,
12.53/18.91 and 8.92/18.88 ms, respectively. Every
miss pays 163,264 actions. The serial, two-worker
and four-worker versions pay a mean of 44,667,
51,835 and 95,585 actions across the two hits
while reporting the same ranks. Four workers keep
the lower miss latency. The small hit sample
supports measuring stopping waste separately.

The new draw, reference adapter checks, complete
calls and worker trial charge 409.699 wall and
432.937 child CPU seconds with 308 thermal readings.
See `short-cofactor-2k-admission-r1`,
`short-cofactor-2k-reference-admission-r1`,
`short-cofactor-2k-whole-r1` and
`short-cofactor-worker-price-r1`. The unfiltered wave
stays unselected. The conditional rule remains a
benchmark policy pending stronger complete evidence.

###### Fused arithmetic in the four-curve short pretest

An isolated short-image trial uses the same fused
term at wheel 630 on four-word Montgomery residues
representing three-word moduli. The original
128-term GCD sequence remains in place. An
independent GMP oracle checks all 39,277 terms
of the 10K/600K plan, including saturated recovery.
The curve starts, native worker count and numerical
limits are held fixed.

On the 17 retained misses after a 2K split, mean
per-input median search CPU falls from 23.52
to 20.37 ms. The mean paired CPU ratio is 0.873
(95% interval 0.824–0.918). Open/search/close CPU
falls from 31.36 to 27.66 ms, with mean paired
ratio 0.889 (0.843–0.932). All 19 inputs preserve
the exact two successful divisors, winning ranks,
the saturation count and accepted work.

All 19 parents replay with either four-curve
image at the real SIQS boundary. All 38 calls
reconstruct the same prime factorizations.
The same two successful waves bypass their
original SIQS jobs. Every shared miss keeps the
same seeded SIQS job. These replays price only
the arithmetic change on recorded admissions.

| 19 parent pairs | Checked short image | Fused term prototype |
| --- | ---: | ---: |
| Extra wave wall / CPU | 0.194 / 0.383 s | 0.196 / 0.374 s |
| Whole Factor wall / CPU | 6.100 / 11.328 s | 6.186 / 11.477 s |
| Fresh-process wall | 36.485 s | 38.833 s |

The paired whole wall interval is −18 to +32 ms
per parent. The change remains an isolated
short-image experiment. The two controllers
charge 92.676 wall and 104.614 child CPU
seconds with 92 clear thermal readings. See
`short-cofactor-fused-r1` and
`short-cofactor-fused-whole-r1`.

###### Fixed stage plan for the short four-curve pretest

The isolated image stores the existing 10K/600K
wheel-630 plan alongside the fused short arithmetic.
An independent prime sieve and the in-tree PRAC
compiler generate the plan. The native UBSan oracle
compares 1,229 powers, 39,277 ordered continuation
records and 17,713 opcodes with ordinary compilation.
Two callers borrow the same immutable plan and
release it independently. Other geometry still uses
the ordinary compiler. Invalid options are rejected.

The 19 recorded after-2K inputs repeat both builds
with identical factors, ranks and accepted work.
For the 17 misses, means of per-input medians are
15.37 versus 12.45 ms wall and 30.62 versus
27.11 ms CPU through owner close. Paired mean
elapsed savings are 2.92 ms (95% interval
2.07–3.82 ms). The phase observer changes mean
wall by 0.07 and 0.16 ms, respectively. Plan
construction is the largest removed phase.
The generated library grows from 107,920 to
306,384 bytes.

| Policy on the 19 matched parents | Extra wave wall / CPU | Whole Factor wall / CPU | Fresh-process wall |
| --- | ---: | ---: | ---: |
| Immediate native SIQS | 0 / 0 s | 5.893 / 11.462 s | 35.836 s |
| Compiled fused wave | 0.177 / 0.349 s | 5.807 / 10.858 s | 35.951 s |
| Fixed-plan fused wave | 0.189 / 0.353 s | 5.794 / 10.829 s | 36.185 s |

All 57 complete calls reconstruct matching
prime factorizations. Both four-curve variants
find the same two divisors and skip the original
SIQS jobs. Seventeen shared misses keep their
seeded native SIQS jobs. The fixed-plan whole
elapsed interval versus immediate SIQS spans
−33 to +19 ms per parent, and versus the compiled
wave spans −9 to +8 ms. These are replays on
known admissions. The observed setup gain
does not establish a new handoff policy.

First-use timing on eight of the same parents
finds that plan construction drops from 1.800 ms
to roughly 0.002 ms median. The checked image
opening grows from 2.421 to 3.055 ms. C source
verification rises from 1.232 to 1.589 ms and
the image hash from 0.094 to 0.208 ms. Binding
lookup and dynamic loading change little.
Measured plan removal and the higher verification
cost leave a smaller net cold margin. Single-pair
whole results have more spread than that margin.

A separate heap capture shows 195,584 tagged plan
bytes with the compiler and none with the fixed
plan. Both retain 311,296 tagged team bytes and
327,680 bytes of expanded baby storage. The
compiled plan and its arrays hang from the plan
constructor. The fixed tables occupy the loaded
image, outside the allocator count. All tagged
buffers release at owner close in both arms.
PyPy reachable heap is similar at the retained
and closed boundaries. The matched sampled
work sees the plan compiler on 110 of 760
coordinator stacks in the compiled arm and on
none in the fixed arm. The fixed arm has more
hash frames. The repeated profile changes
timing in both arms and gives allocator and
stack attribution separately from clean pricing.

See `short-fixed-stage-plan-r1`,
`short-fixed-stage-plan-whole-r1`,
`short-fixed-stage-plan-cold-r1` and
`short-fixed-stage-plan-profile-r1`.

###### Reusing one checked image through the short handoff

An isolated whole-call adapter uses the same checked fused
image for the primary paired search and the conditional
four-curve wave. The reuse arm retains one verified handle
across them. All team and plan owners close before the
handle is returned and before native SIQS starts. Numerical
bounds, starts, accepted work, divisors and the shared SIQS
visits agree.

Across 12 parents, opening the same image separately at
each tier takes 111 ms of aggregate short-wave wall. A
single handle reduces it to 82 ms, a paired mean saving
of 2.38 ms (95% interval 1.88–2.78 ms). Complete Factor
wall is 3.604 versus 3.545 s, with an interval spanning
equal cost.

A disjoint archived cohort has 25 parents. Of these, 24
reach the short wave, six find the same extra divisors
in both arms and one completes before the wave. All 50
whole calls reconstruct correctly. The short-wave wall
saving is 2.28 ms per admission (paired interval
2.03–2.56 ms). Whole Factor wall is 7.437 versus 7.443 s
and CPU is 15.019 versus 14.990 s. Fresh-process wall
is 46.218 versus 47.680 s. The measured in-Factor work
does not explain that launch-to-exit difference.

The two controllers charge 164.001 wall and 185.339 child
CPU seconds. See `short-shared-image-whole-r1` and
`short-shared-image-confirm-r1`. The explicit paired
executor option scopes reuse to its own tiers. The
cross-handoff adapter and four-curve policy remain
experimental.

###### Recovering a second divisor from the winning stage-two point

The checked packed image from `7e32bd4c` replays
two earlier GMP-ECM composite-divisor witnesses.
On each witness it preserves the first stage-two
split and recovers the same second divisor. The
retained stage-one point is reduced modulo the
quotient. An independent native replay agrees in
its projective coordinate and curve coefficient.
The retained scan starts at the winning GCD batch
only when the earlier paired records are identical
and no saturated group is outstanding. Otherwise
the scan starts at the first paired record.

| Retained miss controls | Fresh same-curve replay | Retained point, all stage two | Retained point, winning batch onward |
| --- | ---: | ---: | ---: |
| Eight 2K quotients, follow-up B2=116K | 0.543 ms | 0.296 ms | 0.264 ms |
| Eight 10K quotients, follow-up B2=600K | 2.195 ms | 0.889 ms | 0.831 ms |

Entries are median CPU times with plans prepared
and repetitions grouped by input. Four of the
twelve sampled 2K controls split in stage one and
are ineligible. The 2K and 10K witnesses need
6,709 and 9,748 suffix actions versus 8,433 and
37,655 for a complete same-curve replay at their
follow-up bounds. Both witnesses pass the UBSan
driver and recover the exact reference components.

A live pthread prototype copies the point after the
winning lane settles. It charges the second scan,
releases its scratch, and queues the two verified
divisors and exact remaining quotient through the
ordinary Factor handoff. All twelve whole calls
on two witnesses and four controls reconstruct
identical prime lists. On `paired-bounds-fresh-1226`
the second divisor avoids 61-digit SIQS and reduces
whole wall/CPU from 0.355/1.014 s to 0.068/0.112 s
in one pair. The current 2K allocation already finds
its witness's second divisor using an independent
curve. Both 2K witness arms avoid SIQS. All four
miss controls retain their original seeded SIQS job
when visited, with later descendants varying.

An independent archived draw of 1,536 parents has
11 ordinary 10K splits leaving at least 60 digits.
Seven quotients pass the compositeness screen and
six have a stage-two point. All 22 fresh process
calls complete. The added scan finds zero second
divisors. On the six engaged pairs it uses 28.6 ms
of charged probe CPU, and target ECM wall rises
5.75 ms per parent (paired interval +3.04 to
+9.02 ms). Whole Factor wall increases by 0.206 s
across those six, with the original SIQS jobs
unchanged. Across all 11, whole wall/CPU is
3.914/9.061 s versus 4.066/9.463 s. Keep the
retained scan experimental. The selected witness
establishes recoverable coverage at 10K, and the
independent cohort gives no payoff for the width
and stage guard alone.

The controllers charge 25.910 wall and 42.308 child
CPU seconds, with 114 clear thermal readings. The
first whole driver borrows a paired plan that does
not store B1 and stops during follow-up setup. The
corrected driver passes B1 explicitly, carries the
paid control and retains all failed charges.
See `quotient-stage-two-cursor-r1`,
`quotient-stage-two-cursor-whole-r1/r2` and
`quotient-stage-two-cursor-fresh-r1`.

###### Pairing across wheel intervals to recover reference stage-two coverage

The pinned linear 10K/554K reference grid checks 4,350
prime orders above 554,000, through 617,959. A selective
extension with the ordinary nearest-center pairing takes
40,055 wheel-630 comparisons. A strict 618K interval takes
40,423. Both reach the same last giant center.

Allowing baby offsets up to three half-wheels pairs primes
in opposite classes modulo twice the wheel across adjacent
intervals. Ordered matching uses each admissible prime
once, with exhaustive small matching controls. The
wheel-630 schedule has 30,227 comparisons at held
coverage and 33,307 including all 4,350 extra reference
orders. Ordinary 554K needs 36,394. The wider schedule
also needs 102 additional giant centers and has more
baby setup and retained storage.

Both native prototypes independently verify every planned
prime order and affine term under UBSan. The separate
recovery checks include a saturated GCD group and a
factor on the second sign of a pair. They use the exact
Suyama stage-one state and existing fused arithmetic.
The precomputed comparison records encode the center,
offset and admitted signs.

| Complete 10K tier, 100 starts | CPU | Wall | Paid actions |
| --- | ---: | ---: | ---: |
| Installed 554K | 717.3 ms | 142.7 ms | 3,769,800 |
| Strict 618K | 724.7 ms | 142.4 ms | 4,173,400 |
| Repacked 554K orders | 642.7 ms | 134.1 ms | 3,151,900 |
| Repacked 554K and reference extension | 681.8 ms | 137.7 ms | 3,460,500 |

The table uses mean per-input medians across eight
common misses, with plans and teams constructed and
released. The wider candidate's mean paired CPU ratio
is 0.950 (95% bootstrap interval 0.933–0.971). The
matched wall interval is 0.920–1.009. Both wider plans
recover the exact historical 595,379-order divisor.
Both recorded prefix hits agree. An earlier wheel-210
prototype recovers the same witness and matches its
own narrower control's complete CPU, which exceeds
the wheel-630 control.

The two settled pilots charge 68.404 wall and 178.855
child CPU seconds. The first build failure adds 1.206
wall and 0.565 child CPU seconds. See
`paired-linear-coverage-cost-r1`, `paired-repacking-envelope-r1`,
`paired-repacking-pilot-r1/r2` and
`paired-repacking-wheel630-pilot-r1`.

The complete replay compares the checked wheel-630 search
with the wider repacked plan on the historical reference
witness and seven disjoint archived controls. All 16 calls
complete with identical prime factorizations. The wider
plan recovers the exact reference divisor at prefix rank
130 and bypasses the original 73-digit SIQS job. Whole
Factor wall/CPU on this one pair falls from 4.039/24.758 s
to 0.277/0.627 s. Fresh-process wall is 4.666 versus
1.484 s.

The five control misses keep their original SIQS jobs.
Both other controls keep their exact first divisors,
ranks and SIQS jobs. Across all seven, target ECM
wall/CPU is 0.901/4.111 s versus 0.929/4.066 s.
Whole Factor wall/CPU is 29.059/190.034 s versus
28.392/188.163 s. The observed difference on the
controls is mostly outside the measured ECM target.
The seven-case replay does not estimate a population
gain.

The first whole recorder replaced the admitted tier
configuration and ran a different shallow prefix.
Both paid calls are retained with their costs. The
corrected recorder preserves the live configuration
and changes only the selected reference image and tested
stage-two plan. Whole replays charge 85.317 wall and
466.538 child CPU seconds including the failed setup.
See `paired-repacking-whole-r1/r2`. The repacked plan
remains experimental pending independent yield and
complete-cost confirmation.

###### Independent 10K coverage and compact point storage

The previously recorded uniform draw of 3,072 80-digit
parents supplies 307 ordinary first late targets after both
shallower tiers exhaust. This cohort is disjoint from the
repacking pilots. Each of the three checked arms runs the
same 100 ordered Suyama starts. The narrow search uses
554K. The in-tree wider control uses a strict 600K bound.
The experimental geometry includes every prime order of
the strict 600K interval and 879 additional reference orders.

| 10K schedule on 307 targets | Exact splits | Total wall | Total CPU |
| --- | ---: | ---: | ---: |
| Strict 554K | 120 | 22.926 s | 114.381 s |
| Strict 600K | 121 | 24.023 s | 119.115 s |
| Dense repacked reference coverage | 121 | 23.506 s | 116.428 s |

The two wider arms report identical divisors, stages and
ranks throughout. Relative to 554K, both add one split
and move two earlier. On 186 shared misses, the wider
repacked plan has mean paired CPU ratios of 1.032
(95% interval 1.016–1.051) against 554K and 0.979
(0.972–0.988) against 600K. The paired wall ratios are
1.033 (1.019–1.050) and 0.977 (0.968–0.986).
It pays fewer accepted actions than either strict arm.

All three changed cases and three shared controls replay
through complete Factor. All 18 calls return identical
prime factorizations. A same-curve run with pinned
GMP-ECM 7.0.7 confirms the three stage-two divisors at
residual orders 586,609, 568,349 and 593,291. The new
split skips 74-digit SIQS and reduces its complete run
from 4.389 s at 554K to 0.133 s with the strict 600K
and 0.149 s with the repacked plan. Both earlier hits
keep their original SIQS disposition. The three changed
cases together take 4.866/29.411 s wall/CPU at 554K,
0.551/1.147 s at 600K and 0.556/1.154 s repacked.
Shared misses retain the seeded SIQS jobs.

A separate retained profile matches every paid action
across clean, sampled and allocator-observed repeats
within each arm. Sampling shifts CPU and relative wait
time. Setup is on 34 of 2,218 lane samples outside
condition waits at 554K, and 188 of 3,512 in the
wider plan. The stack counts overlap other categories.
Allocator traces assign roughly 0.66 and 1.97 MB of
retained points to eight worker buffers. Tagged native
plan, team and point storage releases on close.

The compact variant keeps 216 affine offsets from
the span of 945. Its rolling recurrence still includes
every omitted denominator in the inversion product.
On saturation it regenerates the original ordered
points to recover a proper divisor. A GMP oracle
checks normalization, exact nonunit factors and
saturation on six cases, including three proper
GCDs from omitted offsets. It checks all 63,534
fused terms, both 512-term GCD paths and same-curve
upper-sign recovery under UBSan.

Both repacked builds keep the same paid work on
eight misses and reproduce all three changed cases.
The compact plan uses 3.7% less open/search/close CPU
than the dense plan on those misses (paired ratio
0.963, interval 0.943–0.983). Its matched ratio
against 554K is 0.972 (0.947–0.999) on this pilot.

See `paired-repacking-independent-r1`,
`paired-repacking-independent-whole-r1`,
`paired-repacking-profile-r1` and
`paired-repacking-compact-r1`. These four stages
charge 246.049 controller wall and 767.313 child
CPU seconds.

On 96 held-out targets, compact storage preserves every
divisor, rank and accepted action of the dense repacked
plan. All three schedules find the same 37 splits. On
59 shared misses, compact versus 600K uses a mean paired
0.952 CPU (0.925–0.980) and 0.946 wall (0.923–0.970).
Against 554K the ratios are 1.053 CPU (1.008–1.105) and
1.043 wall (1.008–1.083). Total CPU is 34.359, 37.508 and
35.413 s for 554K, 600K and compact respectively.

The same profiled wider workload retains about 1.97 MB of
dense baby allocations versus 0.52 MB compact. Both keep
the originally measured 573,440 team bytes and 195,584
plan bytes. All these native allocations release on close.
The observed PyPy retained heap is similar. Sampled and
allocator-observed timings have substantial perturbation
in both builds. Use clean panels for throughput claims.

All 12 complete calls on the six earlier parents preserve
exact factorizations, split ranks and downstream SIQS
jobs. Complete wall is 9.469 versus 8.795 s for 600K and
compact. Target ECM wall is 0.554 versus 0.549 s. The
complete paired interval spans equal cost. The compact
path remains an isolated candidate for the wider schedule.

See `paired-repacking-compact-confirm-r1`,
`paired-repacking-compact-profile-r1`, and
`paired-repacking-compact-whole-r1`. These stages charge
84.874 controller wall and 277.638 child CPU seconds.

A same-work decoder specializes the compact plan's fixed
wheel. It extracts the offset directly, leaves the admitted
sign computation to recovery, and indexes the giant block
with constant 630. The generated ARM64 compact path uses a
multiply for that quotient. The ordinary path keeps its
original dynamic divisor.

The isolated change passes the full stage-two oracle and
preserves all work and outcomes on eight misses and three
prior contrasts. Its pilot paired CPU and wall ratios are
0.917 (0.893–0.944) and 0.861 (0.834–0.883). In a second
96-target subset disjoint from the compact confirmation,
all four arms find the same 40 splits and the two compact
variants preserve every accepted action. Across 56 shared
misses the fixed decoder has the following open/search/close
ratios.

| Control | Mean paired CPU ratio | Mean paired wall ratio |
| --- | ---: | ---: |
| Compact, original decoder | 0.957 (0.945–0.968) | 0.964 (0.951–0.977) |
| Strict 600K | 0.929 (0.914–0.946) | 0.941 (0.923–0.959) |
| Strict 554K | 1.042 (1.007–1.081) | 1.045 (1.013–1.080) |

Total CPU across the 96 targets is 33.802, 37.655,
36.667 and 34.969 s for 554K, 600K, original compact
and the fixed decoder. The best wider candidate remains
isolated. See `paired-repacking-constant-index-r1` and
`paired-repacking-constant-index-confirm-r1`. These
stages charge 82.383 wall and 225.131 child CPU seconds.

Building only the B1 sieve before copying the prepared
stage-two descriptors reduces repeated native construction
and destruction from 1.578 to 0.314 ms median, with the
image already open. UBSan verifies the same 1,229 prime
powers, 1,230 PRAC offsets, 17,713 opcodes, both exact
descriptor tables and nonunit recovery. Eleven matched
pilot cases preserve ranks, factors and accepted actions.
The pilot's execution timing also changes, so the larger
open/search/close difference cannot be assigned to the
sieve removal alone.

A separate 96-target holdout compares strict 554K with
both prepared geometries. All three arms find the same
39 divisors at identical ranks and stages. Across the
57 shared misses, the same-coverage repack has mean
paired wall and CPU ratios of 0.951 (0.925–0.977)
and 0.989 (0.960–1.020). The reference-extended repack
has ratios of 1.015 (0.981–1.051) and 1.050
(1.011–1.090). Total wall/CPU is 7.432/36.593 s
strict, 7.025/35.981 s for the 554K repack, and
7.386/37.778 s for the wider repack. The 554K repack
merits complete handoff testing with equal intended
coverage. The wider plan still trades CPU on misses
for a chance to avoid a much larger SIQS job.

The original recorder stops on an incorrect receipt key
before any native work. The corrected run and holdout
charge 67.063 wall and 184.920 child CPU seconds.
See `paired-repacking-direct-plan-r1/r2` and
`paired-repacking-direct-plan-confirm-r1`.

Seven complete Factor pairs compare the ordinary and prepared
554K plans on four shared misses and three shared hits. Every
pair agrees on starts, divisors, ranks, final factors and seeded
SIQS jobs. Measured 10K elapsed through the owner run is
0.449 versus 0.437 s, with a paired interval spanning equal
cost. The complete target prefix and extension take 0.758
versus 0.768 s. Whole Factor wall is 19.192 versus 19.942 s.
Most of the observed increase is outside target ECM.
Fresh-process wall is 26.068 versus 26.829 s and its paired
interval spans equal cost. The earlier whole recorder
stopped before native work while constructing width buckets.
The corrected replay charges 53.510 wall and 262.379 child
CPU seconds. See `paired-repacking-direct-plan-whole-r1/r2`.

A byte representation stores the signs and an increasing
baby-slot delta with explicit center advances. Both native
plans expand every signed descriptor and preserve the
original work and ordered recovery. The checked 30,227-
and 33,307-record tables use 31,985 and 35,277 stream
bytes. The isolated library shrinks from 355,536 to 173,984
bytes. Startup measurements include source verification.
The first load of the new image has a 245 ms wall reading
with only 5.8 ms CPU and is kept separate from native plan
construction. The fixed-work pilot finds lower complete
tier CPU and elapsed on eight misses. Some of that
difference occurs after construction in unchanged search
code, so it cannot be attributed to descriptor encoding.

Six exact prefixes, distinct from the whole replay,
cross word or byte data with separate or shared image
opening. The shared arms open one checked library per
three tiers. All four preserve the exact factors and ranks.
First prefix elapsed averages 89.34 ms with separate
word-image openings, 84.32 ms with separate byte-image
openings, 80.35 ms with the shared word image and
79.72 ms with the shared byte image. The combined
first-call paired saving is 9.62 ms (2.94–17.25 ms).
On repeated calls the combined whole-prefix interval
spans equal cost. The measured checked-opening wall
drops 6.07 ms on repeats. See
`paired-repacking-byte-plan-r1` and
`paired-repacking-image-scope-r1`. These studies charge
60.807 wall and 109.276 child CPU seconds.

###### Packaged prepared wheel-630 image

The explicit `d0936e08` build adds byte-encoded prepared
554K and reference-extended plans. Its generated
geometry and stage-one PRAC code are checked without
changing earlier native source fingerprints. The committed
checkout builds the new image, verifies 21 earlier
reference manifests, and passes lint, 328 benchmark
imports and 2,235 tests with 41 optional skips. The native
oracle covers all 63,534 affine terms, saturated 512-term
recovery, and three proper GCDs from omitted offsets.
It also verifies identical stage-one powers and programs.

With image sharing enabled for all four arms, the
ordinary paired executor runs 24 randomly selected
late targets and three known coverage contrasts. Every
recovered factor, rank and stage agrees with its earlier
numerical schedule. Both packaged options open one
checked library across the three tiers. The randomly
selected targets have the same outcomes in all arms.

| Prefix on 24 targets | Total wall | Total CPU |
| --- | ---: | ---: |
| Strict 554K | 1.967 s | 8.472 s |
| Strict 600K | 2.027 s | 8.730 s |
| Prepared 554K | 1.860 s | 8.175 s |
| Prepared extended | 2.017 s | 8.871 s |

On 17 shared misses, mean paired prefix wall is
0.957 for prepared 554K versus strict 554K
(95% interval 0.922–0.998). Its CPU interval spans
equal cost. The wider package has mean paired CPU
1.036 versus strict 600K (0.978–1.094). The earlier
isolated prototype's wider CPU advantage does not
reproduce through this paired executor.

The native allocator sees 655,360 baby bytes at the
peak retained basis, fewer than the dense prototype
and more than the separately compact allocation.
This build reuses the ordinary wheel-630 reserve.
The protected 573,440 team bytes and about 179,300
plan bytes are wholly released with the points on
close. Clean, CPU-sampled and allocator-observed
replays reproduce all charged actions. Sampled CPU
is 9.468 s against 7.560 s clean. Of 2,667 lane
samples outside condition waiting, 1,561 include
stage-one PRAC and 358 the fused paired term.
These are overlapping stack counts.

Prefix timing and ownership profiles charge
72.449 controller wall and 119.792 child CPU
seconds. See `qa-repacked630-d0936e08-r1`,
`paired-repacking-package-price-r1` and
`paired-repacking-package-profile-r1`.

Six admitted parents then replay through complete
Factor. The three numerical contrasts each run strict
554K, strict 600K and prepared extended. Three matched
controls also run prepared 554K. All 21 complete calls
agree on exact prime factors and the matched SIQS jobs.
Each paired owner drains and closes before handoff.

On the independent coverage-only split, prepared
extended matches the strict 600K divisor and rank,
and both avoid 74-digit SIQS. Whole elapsed is 4.357 s
at 554K, 0.135 s at strict 600K and 0.138 s prepared.
The three contrast parents use 4.807, 0.504 and
0.539 s in their respective arms. Across the three
shared controls, prepared 554K target elapsed is
0.301 versus 0.317 s at strict 554K. Their whole
elapsed is 4.581 versus 4.310 s. The package preserves
the documented search advantage on the added split.
A whole-factorization speed advantage over strict
600K remains unestablished on this panel.

See `paired-repacking-package-whole-r1`. This stage
charges 41.137 controller wall and 151.742 child CPU
seconds. Committed preflight and full suite checks
charge 432.698 wall and 681.813 child CPU seconds.

###### Allocating late stage-two coverage before SIQS

Another archived draw of 1,536 parents supplies 201
disjoint first late targets. Both packaged arms execute
the same 10, 30 and 100 ordered starts across three
tiers. A width rule uses the wider continuation only
at 74–76 child digits, which are observable at dispatch.

| Prepared continuation policy | Splits | Prefix wall | Prefix CPU |
| --- | ---: | ---: | ---: |
| Strict 554K | 87 | 16.810 s | 75.578 s |
| Extended at 74–76 digits | 88 | 17.255 s | 77.486 s |
| Extended on every target | 89 | 17.640 s | 79.397 s |

On 112 shared misses, extended versus 554K mean
paired ratios are 1.069 wall (95% interval 1.051–1.091)
and 1.074 CPU (1.054–1.098). Complete Factor replays
all four changed cases and four randomly selected
controls. The new 72- and 76-digit splits reduce whole
elapsed from 3.041 to 0.192 s and 6.190 to 0.168 s by
bypassing their original SIQS calls. The width rule
misses the 72-digit split. The pinned nominal 554K
GMP-ECM grid confirms the two new splits and two earlier
hits at orders between 574,183 and 597,859. Those four
orders and all three earlier independent coverage
contrasts fit within strict 600K. The whole replay selects
all changed cases and provides per-case attribution.

On a disjoint draw of 175 late targets, a retained team
executes extended coverage on the first 64 of 100
starts and strict 554K on the remaining 36. Both wider
schedules reproduce the same 60 splits, stages and
ranks. Each moves one split earlier than 554K. The
two-plan schedule charges 2.9% fewer actions than
uniform extension across all 175 targets. On 115
shared misses its wall ratio against uniform extension
is 1.002 (0.991–1.015), and its CPU ratio is 0.998
(0.986–1.011). Mean setup adds 0.52 ms. The observed
search saving and this setup charge are close in wall
time. Both allocation rules remain experimental.

The same checked term generator gives strict 600K
32,624 terms, compared with 30,227 at 554K and
33,307 at the reference extension. This is a
descriptor count. The prepared strict 600K replay
below measures its execution cost.

See `paired-repacking-width-allocation-r1`,
`paired-repacking-width-whole-r1/r2`,
`paired-repacking-front-coverage-r1` and
`paired-repacking-front-holdout-r1`. These runs
charge 247.920 controller wall and 815.011 child CPU
seconds, including the first whole recorder's early
stop before native work.

###### Prepared strict 600K continuation

An isolated image adds strict 600K to the prepared
plans. The same image runs all three bounds. The
independent native oracle under UBSan enumerates
47,869 strict 600K orders, checks all 32,624 affine
terms and verifies the stage-one programs and
saturated recovery.

The 32-target feasibility panel has 24 common
misses and eight known numerical contrasts. Strict
600K keeps every wider factor, stage and rank. Its
mean paired CPU ratio against the reference extension
is 0.954 (95% interval 0.942–0.967). It also times
ahead of 554K while charging more work. The first
554K block runs markedly slower than its repeat, so
this screen does not settle the cost ordering.

A new measurement on the other 174 archived late
targets uses all six arm orders equally. Each arm
finds 59 splits. Every 600K factor, stage and rank
agrees with the reference extension.

| Prepared bound | Late-tier wall | Late-tier CPU |
| --- | ---: | ---: |
| Strict 554K | 13.879 s | 74.103 s |
| Strict 600K | 14.363 s | 76.539 s |
| Reference extension | 14.486 s | 77.339 s |

On 115 shared misses, 600K versus the extension
has a mean paired CPU ratio of 0.991 (0.981–0.999)
and a wall ratio of 0.996 (0.983–1.009). CPU
changes with measurement order. Equal weighting by
which arm runs first gives 0.991 CPU (0.983–0.999)
in a post hoc check. Against 554K, 600K costs
about 3.5% more CPU and 4.0% more wall. Native
temperature and performance-warning readings are
unavailable in these runs.

See `paired-repacking-strict600-r1` and
`paired-repacking-strict600-confirm-r1`. Pricing and
the arithmetic check charge 97.348 wall and 372.449
child CPU seconds. This measurement estimates the
price of the middle bound and validates its observed
coverage. It does not estimate the benefit of the
879 additional extended orders on fresh parents.

All 15 complete Factor replays settle with verified
prime factors. Prepared 600K and the extension agree
on split ranks, follow-up ECM and SIQS jobs. Prepared
600K preserves the three previously observed avoided
SIQS jobs.

| Avoided SIQS job | 554K Factor wall | 600K Factor wall | Extended Factor wall |
| --- | ---: | ---: | ---: |
| 72 digits | 2.844 s | 0.191 s | 0.184 s |
| 74 digits | 4.294 s | 0.140 s | 0.133 s |
| 76 digits | 6.143 s | 0.200 s | 0.213 s |

The two shared controls preserve downstream work.
Their whole times vary by more than the late-tier
cost difference. The three rows above are selected
coverage witnesses. The plan stays isolated.
See `paired-repacking-strict600-whole-r1/r2/r3`.
The first two attempts stop before a complete result
because the isolated checkout needs the checked
downstream library paths. With those charges included,
the whole replay uses 38.150 wall and 157.785 child
CPU seconds.

###### The final four starts at prepared 600K

The 24 complete Factor calls replay six split contrasts
from the three earlier draws and two unchanged controls.
The prepared image executes 554K/100, 600K/96 and
600K/100. The latter two share the same curve identity
and appear in balanced order on the six contrast cases.
For the shortened arm the native caller receives the
first 96 of the original 100 ordered starts. The 200
and 2K tiers and the downstream tail and SIQS builds
keep their existing configurations.

| Contrast group | 554K / 100 wall | 600K / 96 wall | 600K / 100 wall |
| --- | ---: | ---: | ---: |
| Three splits gained by wider coverage | 13.400 s | 0.478 s | 0.485 s |
| Three late splits dropped by the shorter quota | 0.595 s | 5.190 s | 0.636 s |

All three wider-coverage wins remain within 96 starts.
The cut drops three existing splits at ranks 97, 98
and 100. The 16-start polynomial tail recovers the
first two, and the third instead opens 73-digit SIQS.
That parent takes 4.641 s at 96 starts versus
0.146 s at 100. All arms verify complete
reconstruction. Both unchanged controls keep their
downstream SIQS jobs.

On 72 separate shared deep misses with balanced arm
orders, 96 versus 100 at 600K saves 4.59 ms wall
(95% interval 2.91–6.20 ms) and 16.69 ms CPU
(10.23–22.78 ms) per search, including setup and
drain. Against 554K/100, the 600K/96 wall and CPU
intervals span equal cost. The latter still pays
3,256,320 actions versus 3,151,900 at 554K/100.

The ratio of the observed whole penalty across the
six contrasts to the observed shared-miss saving
is about 990 misses in wall or 1,850 misses in CPU.
This is a break-even calculation for these observed
cases. Population incidence and the downstream cost
of future missed splits remain open. The candidate
retains all 100 starts for further testing.

See `paired-repacking-quota96-whole-r1` and
`paired-repacking-quota96-misses-r1`. The controllers
charge 84.094 wall and 334.269 child CPU seconds.
The host returns no usable thermal status in these runs.

###### Worker width with all 100 prepared starts

Thirty archived cases disjoint from the quota panels
run strict 600K with 100 starts and four, six and eight
workers. The 24 misses use equally balanced run orders
within both child-size bands. The six hits cover early,
middle and late ranks. Ordered factors, stages, ranks
and accepted actions match at all three team sizes.

| Workers | Mean deep miss wall | Mean deep miss CPU | Mean discarded actions across six hits |
| --- | ---: | ---: | ---: |
| 4 | 139.85 ms | 468.34 ms | 19,968 |
| 6 | 130.56 ms | 527.62 ms | 27,477 |
| 8 | 106.97 ms | 572.75 ms | 38,400 |

Four workers save 104.40 ms CPU per miss (95%
interval 91.61–117.28 ms) and add 32.89 ms wall
(28.57–37.28 ms) relative to eight. Six workers save
45.13 ms CPU and add 23.59 ms wall. Four workers
also save CPU and add wall in the six selected hits.
Most of the measured CPU difference accrues after
setup, within the native search. These are distinct
elapsed-time and CPU tradeoffs at fixed numerical
coverage. The result does not establish a complete
Factor or concurrent portfolio advantage.

See `paired-strict600-team-width-r1`. The controller
charges 15.170 wall and 47.321 child CPU seconds.

On one repeated fixed miss, both profiled team sizes
pay the same 3,392,000 actions per repeat. The ARM64
Montgomery product and fused paired-term routines
account for 1,217 of 2,194 and 2,031 of 3,458 lane
samples outside condition waits at four and eight
workers. These are stack exposures for the observed
interval. Observation materially changes timings, and
the single-miss capture does not estimate scaling.

At four versus eight workers, the native allocator
records 327,680 versus 655,360 bytes retained for
baby points and 311,296 versus 573,440 for the team.
The shared plan is 162,918 bytes at either width.
These allocations release on close. PyPy reference
arrays account for part of the storage growth and
persist after owner close. The FFI data count drops
when each native owner releases.

See `paired-strict600-team-profile-r1/r2`. The
first CPU sampler could not inspect the worker.
The successful rerun preserves its charges and
the same frozen case. Both diagnostics together
charge 30.303 wall and 66.662 child CPU seconds.

###### Worker width through the SIQS handoff

Twelve additional archived parents replay through
complete Factor with four or eight workers on the
100-start prepared 600K tier. The sample has four
deep hits and four misses in each of the 72–73 and
74–76 child bands. Width changes only on the deep
tier. All 24 calls complete with matched exact
factorizations, accepted ECM actions, curve
identities and ordered results. The original
follow-up ECM and first native SIQS job agree
within each pair. The deep owner drains and frees
its native plan and team before any subsequent
SIQS collection. One pair has different later
SIQS inputs after different valid first SIQS splits.

| Endpoint on 12 pairs | Four workers | Eight workers |
| --- | ---: | ---: |
| Deep tier wall | 0.898 s | 0.725 s |
| Deep tier CPU | 2.724 s | 3.364 s |
| Complete Factor wall | 32.283 s | 31.142 s |
| Complete Factor CPU | 206.808 s | 205.418 s |

The mean paired deep-tier CPU saving is 53.36 ms
(95% interval 35.60–70.78 ms) at four workers.
Mean whole elapsed increases by 95.03 ms
(12.12–194.20 ms). The mean whole CPU difference
has an interval of −49.47 to +309.42 ms. Most
of the elapsed difference lies outside the deep
tier, with phase variation in native SIQS. The
panel establishes the target CPU saving within
the full caller and supports eight as the latency
anchor. It provides no established whole CPU
advantage for four workers in serial parent calls.

See `paired-strict600-team-whole-r1/r2`. The first
controller stops at an overly strict comparison of
later SIQS jobs. The corrected controller carries
both paid arms of that pair and preserves the sample
and charges. The total is 85.717 controller wall and
434.174 child CPU seconds. Thermal readings are
unavailable.

###### Prepared versus ordinary strict 600K

Both arms use the same checked image, eight workers,
strict 600K prime coverage and 100 ordered starts.
The alternate plan factory selects the ordinary
wheel-630 pairing or the prepared packing. All
32 fixed-tier calls per arm agree on factors,
stages and ranks. One paired timing cell includes
all owner setup and drain after the common FFI
library bridge is open.

| On 24 shared misses | Ordinary plan | Prepared plan |
| --- | ---: | ---: |
| Mean charged actions | 4,058,600 | 3,392,000 |
| Mean owner setup wall | 5.58 ms | 3.58 ms |
| Mean deep-tier wall | 114.61 ms | 102.11 ms |
| Mean deep-tier CPU | 610.06 ms | 552.59 ms |

The mean paired prepared/ordinary ratios are
0.892 wall (95% interval 0.876–0.909) and 0.907
CPU (0.891–0.922). The action count reflects the
packing of the same prime orders. Both constructors
execute through the same native binary.

Sixteen complete calls on eight disjoint archived
parents preserve every ordered split, exact final
factorization and SIQS job. Only the targeted 10K
plan factory changes. The layout is compared after
the benchmark bridge loads the image in both arms.
Deep-tier elapsed falls from 0.444 to 0.404 s.
The mean paired saving is 5.02 ms (1.52–8.79).
The deep-tier CPU interval spans equal cost.
Whole wall is 15.975 s ordinary and 16.297 s
prepared. The paired whole difference is
uncertain, and the largest observed differences
are in native SIQS. The evidence supports the
prepared layout as an explicit build candidate
at this bound.

See `paired-strict600-layout-r1` and
`paired-strict600-layout-whole-r1`. The controllers
charge 57.627 wall and 256.709 child CPU seconds.
Thermal readings are unavailable.

###### Packaged strict 600K image

The explicit strict 600K selector adds a checked
image with the same 32,624 records as the timed
prototype. The compiled table stores native words
and the plan copies those records into its normal
owned allocation. The image is 240,048 bytes versus
174,064 bytes for the original 554K/618K image.
The earlier build remains separately selectable.
The native UBSan oracle checks every prime order
and affine term, stage-one programs and saturated
recovery. The committed-only suite accounts for
2,240 tests with 41 skips. Its sole macOS process
inspection test passes separately with system
access. Lint, 328 imports, 32 focused checks and
22 retained reference manifests pass.

Sixteen archived misses replay all three prefix
tiers in fresh interpreter processes. Both arms
use eight workers, the same selected strict
600K interval and one checked image open.

| Endpoint across 16 misses | Ordinary | Prepared |
| --- | ---: | ---: |
| Paid prefix wall | 1.766 s | 1.588 s |
| Paid prefix CPU | 7.661 s | 7.053 s |
| Deep tier wall | 1.537 s | 1.357 s |
| Fresh process elapsed | 23.733 s | 23.509 s |

The mean paired saving for prefix wall is 11.09 ms
(95% interval 8.63–13.70), including checked image
opening. The opening difference alone has an
interval spanning equal elapsed. Fresh process
timing also spans equal elapsed. The latter includes
the interpreter, benchmark imports and exit.

See `qa-strict600-ddb9e5e8-r1/r2`,
`qa-strict600-4891c90d-r3/r4` and
`paired-strict600-packaged-cold-prefix-r1`.

Nine complete Factor pairs in fresh processes
preserve every deep divisor and rank, all final
prime factors and the three known avoided SIQS
jobs. The original follow-up settings are shared.
One pair has a different later SIQS input after
different valid splits on the initial SIQS job.

| Endpoint across nine parents | Ordinary | Prepared |
| --- | ---: | ---: |
| Paid ECM prefix wall | 0.670 s | 0.602 s |
| Complete Factor wall | 21.780 s | 21.053 s |
| Complete Factor CPU | 138.880 s | 137.023 s |
| Fresh process elapsed | 29.698 s | 29.577 s |

The mean paired prefix saving is 7.59 ms
(3.79–12.39). Whole wall and fresh process
elapsed have intervals spanning equal cost.
The complete CPU difference includes variation
in SIQS. See `paired-strict600-packaged-cold-factor-r1`.
The two fresh-process controllers charge
107.418 wall and 351.279 child CPU seconds.

On a retained fixed miss, the native allocator
records 195,584 bytes of plan storage in the
ordinary image and 162,918 in the prepared image.
Both retain 655,360 bytes for baby points and
573,440 for the team, and release those allocations
on close. A single profile run shows a retained
timing reversal. In four alternating clean pairs,
prepared/ordinary CPU ratios are 1.261, 0.941,
0.913 and 0.919. Retained timing remains variable.
See `paired-strict600-package-profile-r1` and
`paired-strict600-retained-order-r1`. They charge
41.542 wall and 117.393 child CPU seconds.

###### Retuning the tail after the prepared 600K prefix

All 115 ordinary-width misses from the checked
prepared-prefix replay enter four tail schedules.
The cubic arm uses the existing cursor 32K/3M
continuation. The paired arm uses prepared strict
10K/600K and eight workers. The mixed arm assigns
the first eight starts to cubic and the next 16
positions to paired ECM after exhaustion.

| Tail | Splits | Mean wall on 97 common misses | Mean CPU on 97 common misses |
| --- | ---: | ---: | ---: |
| 16 cubic | 14 | 62.71 ms | 378.32 ms |
| 8 cubic | 5 | 36.07 ms | 197.14 ms |
| 40 paired | 8 | 48.87 ms | 234.68 ms |
| 8 cubic, then 16 paired | 8 | 58.58 ms | 295.14 ms |

Relative to 16 cubic starts, the eight-start
truncation drops nine splits. The paired arm
gains four and drops ten. The mixed arm gains
one and drops seven. There are 16 distinct
contrasts across the three alternatives. Each
contrast has two numerical outcomes. The whole
replay prices both on the original parent,
using one actual schedule when several have
the same alternate outcome. It also measures
two unchanged misses.

| Complete Factor contrasts | Cases | 16 cubic wall | Alternate wall |
| --- | ---: | ---: | ---: |
| Splits gained by an alternative | 4 | 25.650 s | 0.775 s |
| Cubic splits dropped by an alternative | 12 | 2.998 s | 58.362 s |
| Unchanged misses | 2 | 9.698 s | 9.789 s |

All 36 calls reconstruct. Every change in tail
split status opens or avoids SIQS at the original
child. Retain 16 cubic starts for the selected
prepared-prefix allocation. The four paired-only
splits occur at ranks 18, 27, 36 and 39. They
motivate examining an appended paired schedule
after the 16 cubic starts.

See `strict600-tail-allocation-r1` and
`strict600-tail-allocation-whole-r1`. The controllers
charge 199.573 wall and 890.599 child CPU seconds,
with 98 thermal reads reporting no warnings. The
results are conditional on the archived prepared
prefix misses. Each alternate whole-call contrast
measures its chosen representative.

###### Prepared 600K through the public Factor route

Commit `607bddb8` exposes the prepared prefix and
existing 16-start cubic tail as one explicit
allocation. Every native image matches the earlier
inventory. Committed-only validation passes 39
focused tests, lint, 328 benchmark imports and the
2,241-test suite with 41 skips. The cancellation
fixture resumes inside the real cubic tail. It
retains the paid prefix and the earlier assignment
bound, and the unrelated route version is rejected.

Seven fresh-process whole calls per arm use the
public allocation configuration and checked images.
They reproduce three prefix hits, two cubic hits
and two SIQS handoffs. All factorizations and ordered
ECM states agree. Prepared opens its paired image
once across all three tiers. Packed opens it three
times. Native owners close before the cubic tail
or SIQS opens in both arms.

| Endpoint on the seven selected parents | Packed | Prepared |
| --- | ---: | ---: |
| Paid ECM prefix wall | 0.590 s | 0.532 s |
| Complete wall | 11.105 s | 10.823 s |
| Complete CPU | 69.596 s | 69.398 s |

Prepared saves 8.23 ms mean paired prefix wall
(95% within-panel interval 4.01–13.14 ms). The
complete CPU interval spans equal cost. The seven
parents verify the tested route and are selected
for known boundary outcomes. The replay controller
charges 41.901 wall and 158.740 child CPU seconds.
See `qa-prepared600-route-607bddb8-r1`,
`qa-prepared600-route-607bddb8-r1-full` and
`prepared600-route-whole-r1`.

###### Appended paired waves after the prepared route

The 101 shared cubic misses from the tail
comparison receive one, two or three additional
eight-worker paired waves. Every wave uses the
prepared strict 600K plan and starts after the
16 paid cubic ordinals. An existing packed
24-start schedule is the matched control.

| Appended schedule | Splits | Wall on 97 common misses | CPU on 97 common misses |
| --- | ---: | ---: | ---: |
| Prepared 8 | 1 | 11.78 ms | 42.29 ms |
| Prepared 16 | 2 | 18.49 ms | 79.05 ms |
| Prepared 24 | 4 | 25.20 ms | 115.95 ms |
| Packed 24 | 4 | 28.14 ms | 121.86 ms |

Both 24-start arms recover the same four
divisors. The prepared 24/packed 24 mean
paired ratio is 0.900 wall (95% interval
0.883–0.917) and 0.952 CPU (0.945–0.960).
The 8- and 16-start arms leave some of those
splits outside their budgets. The count
comparison uses the previously inspected cohort.

See `strict600-appended-tail-r1`. The controller
charges 30.549 wall and 57.902 child CPU seconds.

The complete replay appends 24 prepared starts
after the public route exhausts the cubic tail.
All four previously observed paired-only splits
reappear, at suffix ranks 2, 11, 20 and 23. Each
bypasses the original SIQS job. The four selected
parents total 25.506 s with cubic alone and
0.846 s with the append. Both shared controls
preserve their ordered search and SIQS jobs.
They total 7.631 and 9.615 s of whole elapsed.
The larger control difference occurs outside
the 20 ms appended search, with higher charged
downstream work. All 12 calls return matching
prime factorizations.

The appended schedule is experimental. Its
whole wins are measured on the known coverage
witnesses. See `strict600-appended-tail-whole-r1`.
The controller charges 67.688 wall and 319.000
child CPU seconds.

###### Independent draw for the appended paired pass

A fixed uniform draw of 1,536 random 80-digit parents
reaches 378 ordinary first targets in the explicit prepared
route. The checked route finds 262 prefix and seven
cubic splits. All 109 remaining ordinary targets exhaust
the supplemental 24 paired starts without an additional
divisor. The suffix uses the same positions 17–40 and
10K/600K wheel-630 plan as the earlier replay. The
targets include 23, 37, 15, 17 and 17 of widths 72
through 76 digits. None repeats the earlier tail study.

The pass adds 2.822 wall seconds and 13.091 CPU seconds
across the 109 attempts, or 25.9 ms wall and 120.1 ms
CPU per attempt. No attempt is censored. The one-sided
95% binomial upper bound on the conditional hit
probability is 2.71% for this draw. The four earlier
wins remain verified on their selected inputs. The
independent draw fails to confirm the added pass and
the prepared route retains its 16-start cubic tail.

See `strict600-appended-tail-fresh-r1/r2`. The first
controller reads the same visit list for the base and
supplemental calls and rejects the first extra visit.
The corrected controller validates all 24 already paid
rows from that cell, then completes the untouched draw.
Both controllers charge 210.796 wall and 302.791 child
CPU seconds, with no warnings in 128 thermal checks.

Three fixed-seed misses at 72, 73 and 74 digits
also replay through complete Factor, with and without
the append. All six calls reconstruct the same prime
factorizations and the two arms visit identical SIQS
jobs. Whole wall is 9.553 s with C16 and 11.137 s
with C16 plus the append. The directly timed suffix
accounts for 68.7 ms across the three cases. The
remaining elapsed difference occurs outside the
measured suffix in this small control panel. See
`strict600-appended-tail-fresh-whole-r1`, which charges
32.786 wall and 150.541 child CPU seconds.

###### Current prepared route against pinned GMP-ECM

A fixed random sample takes 96 of 471 first late targets
from the independent 80-digit parent draw. It includes
79 ordinary and 17 padded targets, disjoint from the
earlier 96- and 231-target reference panels. The 607bddb8
native images implement the prepared ordinary 600K
prefix and 16-start cubic tail, with the padded legacy
prefix at 253–256 bits. Pinned GMP-ECM 7.0.7 uses the
same ordered Suyama starts and nominal assignment bounds,
with effective continuation geometry selected by each
engine. The measured widths use eight native threads or
eight drained reference processes.

| Target outcomes on 96 inputs | Prepared Factor | GMP-ECM 7.0.7 |
| --- | ---: | ---: |
| Proper splits | 76 | 76 |
| Wall through the target ECM search | 5.887 s | 16.453 s |
| Aggregate target ECM CPU | 27.175 s | 66.475 s |
| Median wall / CPU on 20 shared misses | 195.7 / 1,027.2 ms | 441.7 / 2,343.9 ms |

Seventy-four divisors match exactly. Both differences
occur at 2K on the same ordered curve, and GMP-ECM
returns a product containing Factor's first proper
divisor. No sampled target splits exclusively under
either engine. Independent arithmetic checks both
differences. In the ordinary case the native stage-one
group ending at prime 941 finds the first component.
The group ending at 1619 covers both, and the full
stage-one denominator GCD equals the reference product.
In the padded case, stage one agrees with the reference
and both components' exact residual prime orders,
6,781 and 67,369, are within 81K.

Both difference cases and five fixed-seed controls
replay through complete Factor, exchanging only the
target ECM search in the reference arm. All 14 calls
complete with matching prime factorizations. Common
misses retain the same first native SIQS job.

| End-to-end scope | Prepared Factor wall | GMP-ECM target inside Factor wall |
| --- | ---: | ---: |
| Seven selected parents | 22.445 s | 22.097 s |
| Five shared-result controls | 19.500 s | 20.569 s |
| Ordinary nested stage-one split | 1.922 s | 0.285 s |
| Padded nested stage-two split | 1.023 s | 1.243 s |

The ordinary reference product bypasses a 66-digit
SIQS job. The padded reference product replaces a
64-digit and a 38-digit SIQS job with a 53-digit job
and reduces whole CPU from 2.404 to 1.436 s while
wall rises. Target ECM wall/CPU across all seven is
0.503/2.129 s for prepared Factor and 1.173/4.996 s
for GMP-ECM. The whole panel intentionally contains
both contrasts, which accounted for two of 96 targets
in the numerical panel.

See `prepared600-gmp-fresh-r1`,
`prepared600-gmp-fresh-whole-r1` and
`prepared600-gmp-fresh-orders-r1`. Numerical and whole
controllers charge 45.257/116.330 and 82.605/297.574
wall/child CPU seconds, with clear thermal readings
on all 44 checks.

###### Retained winning-curve replay in the prepared route

The same independent parent draw has 66 ordinary
2K hits whose quotients have at least 60 digits and
a compositeness witness. A single 2K/81K probe
reuses the winning curve and the active native
plan on each quotient. Four yield a second proper
divisor. One follows a stage-one hit and three
follow stage-two hits. All 66 extra probes charge
50.1 ms wall, 53.7 ms CPU and 400,482 actions.
The first factor and rank stay unchanged.

The whole replay includes all four additional
splits and two seeded common misses. All 12
calls complete with matching prime factorizations.
The four extra splits avoid the original quotient
SIQS jobs. Two parents skip SIQS entirely and
two visit smaller 50- or 52-digit children. Their
combined Factor wall/CPU falls from 3.470/10.304 to
0.837/1.031 s. The 66-digit SIQS witness from the
GMP-ECM comparison falls from 1.926 to 0.168 s
in this paired replay. The controls use identical
SIQS jobs and total 1.276 vs. 1.440 s wall. The
control timing spans work outside the probe.

The opt-in prepared winning-follow-up mode performs
this one extra attempt in the measured scope.
See `prepared600-winning-replay-r1` and
`prepared600-winning-replay-whole-r1`. The two
controllers charge 15.138/15.391 and 39.982/52.074
wall/child CPU seconds. The affected comparison is
from a single independent draw of 80-digit parents
and a whole panel selected by outcome.

The tested `233b4b30` package replays the six
parents through the installed selection. The original
rank, setup bounds, winning sigma and probe outcome
all agree. All native owners release before SIQS.
The four gains take 2.834/7.812 s whole wall/CPU on
the prepared control and 0.774/0.971 s with the
follow-up. The two common misses retain their first
SIQS jobs. Their whole wall is 1.338/1.882 s, with
the extra search itself taking 2.13 ms
combined. See `prepared600-winning-package-r1`.
The controller uses 40.402 wall and 50.982 child
CPU seconds. This is a package replay of the same
selected parents.

###### ECM feasibility before direct 78- and 79-digit SIQS

The natural 80-digit parent draw also contains 64
78-digit and 71 79-digit children that reach the
direct ten-worker native SIQS entry. A random
width-balanced sample of 12 each runs a separate
ARM64 Suyama prefix at that boundary. The
ordered tiers are 10 starts at 200/7,700, 30 at
2K/81K and 100 at 10K/554K, with eight workers
and wheel 630 in the deepest tier. The preceding
portfolio and SIQS eligibility are verified on
each parent. The probe stops before relation
collection and preserves the exact unresolved
target in the bounded result.

The 78-digit group splits 6, 1 and 1 across the
three tiers. The 79-digit group splits 3, 6 and 1.
All 24 attempts settle, with 18 validated splits
and 0.918/4.416 s aggregate target ECM wall/CPU.
The trial establishes feasibility of 10-, 40-
and 140-start alternatives at this boundary.
A paired full-factorization comparison is needed
to price their downstream effects. See
`pre-siqs-78-79-ecm-feasibility-r1`; the controller
charges 6.290 wall and 9.752 child CPU seconds.

###### Complete ECM-to-SIQS comparison at 78 and 79 digits

The 24 feasibility parents each run four complete
Factor calls through their actual first direct native
SIQS boundary. The baseline uses the ten-worker SIQS
recipe immediately. The ECM policies allow 10, 40 or
140 Suyama starts from the same full assignment
manifest. They keep the feasibility bounds and close
the native ECM owner before running SIQS or publishing
a proper split. Within each width the four arm positions
rotate over the frozen parent order. Both widths are
interleaved during measurement.

| Child width | ECM starts | ECM splits out of 12 | Whole wall | Whole CPU |
| --- | ---: | ---: | ---: | ---: |
| 78 digits | 0 | 0 | 122.805 s | 841.496 s |
| 78 digits | 10 | 6 | 67.366 s | 428.920 s |
| 78 digits | 40 | 7 | 58.116 s | 356.831 s |
| 78 digits | 140 | 8 | 47.475 s | 295.416 s |
| 79 digits | 0 | 0 | 149.417 s | 1021.480 s |
| 79 digits | 10 | 3 | 116.621 s | 781.885 s |
| 79 digits | 40 | 9 | 50.764 s | 308.610 s |
| 79 digits | 140 | 10 | 37.469 s | 210.655 s |

All 96 calls complete and reconstruct exactly. The
stable first SIQS job matches on every shared miss.
Relative to immediate SIQS, 40 starts save 5.39
and 8.22 s mean whole wall per parent at 78 and 79
digits. The paired 95% bootstrap intervals in this
panel are 2.60–8.11 and 5.18–10.90 s. The deepest
prefix adds one split per width over 40 starts.
The 78-digit case bypasses SIQS and moves from
9.058 to 0.141 s. The 79-digit case trades the
79- and 40-digit jobs for 58-digit SIQS and moves
from 14.218 to 0.315 s. The whole wall savings of
140 versus 40 starts have descriptive paired
intervals of 0.02–2.42 and −0.12–3.47 s per parent.
Both estimates depend substantially on one input.

The benchmark reuses the same 24 parents as
the feasibility panel.
It ranks these four policies at the tested native
handoff and leaves wider or different allocations
for separate measurements.

The first controller reaches its CPU admission
limit after 77 uncensored calls, with 19 complete
four-arm pairs. The second uses the same frozen
order and per-call limits, validates and carries
every paid call, and executes only the 19 remaining
calls. It completes the 24-pair panel. Combined
controller charge is 671.117 wall and 4263.894
child CPU seconds. All 192 thermal queries report
no warnings. See `pre-siqs-78-79-ecm-whole-r1/r2`.

###### Split rank on the remaining 78- and 79-digit targets

The other 111 admitted targets from the same parent
draw have distinct parents and original SIQS children.
The checked search replays their actual boundary and
settles all 140 available starts or stops on a proper
factor. Every stated cutoff uses the exact observed
first factor rank in the fixed manifest.

| Curve cutoff | 78-digit splits out of 52 | 79-digit splits out of 59 |
| ---: | ---: | ---: |
| 10 | 14 | 12 |
| 40 | 32 | 32 |
| 48 | 34 | 32 |
| 56 | 37 | 34 |
| 64 | 38 | 36 |
| 80 | 38 | 38 |
| 140 | 39 | 40 |

The 10K tier adds seven and eight splits over the
40-curve prefix. After curve 80, one 78-digit target
splits at ordinal 97 and two 79-digit targets split
at ordinals 83 and 92. These produce 57-, 63- and
61-digit quotients. All 111 searches charge 6.520 s
wall and 32.808 s CPU in the ECM scope. This stage
observes the full search and therefore prices the
shorter alternatives by split rank alone. See
`pre-siqs-78-79-ecm-holdout-r1`. The controller
charges 38.724 wall and 64.766 child CPU seconds.

###### Complete cost of curves 81 through 140

Five pairs from the remaining targets replay the
actual 80- and 140-start alternatives. They include
all three late splits and one fixed-seed common miss
per width. The 80-start arm uses only the first 40
deep-tier starts from the original manifest. Both
arms preserve the eligible native SIQS route.

On the two 79-digit late splits, both arms complete.
Total wall falls from 29.328 to 1.500 s. The longer
search replaces the original SIQS work with jobs at
63 and 61 digits. On the 78-digit late split, the
80-start arm spends 13.233 s and stops at the shared
1,100 MiB RSS limit with a 45-digit unresolved cofactor.
The 140-start arm completes in 0.565 s through
57-digit SIQS. All results reconstruct, including
the unresolved cofactor on the censored arm.

The two common misses keep identical initial SIQS
jobs. Their measured ECM wall increases by 0.158 s
in total and whole wall increases from 21.708 to
22.648 s. The five pairs quantify the observed late
wins and common-miss cost. The selected panel carries
all late splits for attribution. Controller charge
is 91.365 wall and 595.268 child CPU seconds. The
numerical and whole stages record 40 thermal queries
with no warnings. See `pre-siqs-78-79-ecm-late-cost-r1`.

###### Installed 140-curve direct-SIQS policy

Committed `315d6c46` adds a selectable 78–79-digit
prefix alongside the existing prepared 72–77-digit
route. The exact native resume test interrupts the
10K tier after a published curve prefix, keeps its
build and manifest identity, and recovers the same
factor on resume. The option respects fallback time
and CPU reserves. Focused checks, lint, 328 benchmark
imports and the 2,249-test full suite pass with 41
skips. The checked export retains all 29 native
library identities.

The public package replays the three late splits,
two fixed common misses and four additional targets
sampled without regard to split outcome. All 18
calls complete. Each candidate reproduces the same
ordered assignments, exact split rank and factor as
the earlier numerical record. A shared target miss
visits the same seeded native SIQS job, with no live
ECM owner at entry.

| Scope | Immediate SIQS wall / CPU | 140-start policy wall / CPU |
| --- | ---: | ---: |
| Three late splits | 39.444 / 273.586 s | 1.721 / 4.949 s |
| Two common misses | 21.315 / 149.037 s | 22.167 / 152.166 s |
| Four sampled holdout targets | 41.029 / 285.819 s | 27.725 / 181.581 s |

The two known misses spend 0.379 s combined in the new
ECM call. The four sampled targets have two early
splits and two misses. These timings apply to the
stated panels. See `pre-siqs-78-79-ecm-package-r1`.
Controller charge is 157.686 wall and 1050.982
child CPU seconds.

The cheap-path guard holds the original prepared
policy fixed across checked `233b4b30` and
`315d6c46`. Eight fresh interpreter blocks each
time 96 already-warmed prime or preprocessing
exits. Exact factors, charged work and non-engaged
status agree. Median block wall/CPU is
1.012/1.012 s before and 1.001/1.001 s afterward.
A separate public 75-digit handoff verifies the
same prepared factor and full assigned stream under
both policies. See `direct-siqs-ecm-guard-r1` for
14.453 wall and 24.074 child CPU seconds.

###### Ordered ECM at 78 and 79 digits against GMP-ECM

A separate 24-target sample excludes all nine
installed-package timing inputs and balances the
two cofactor widths. It compares the installed
native 140-curve schedule with pinned GMP-ECM
7.0.7. Both arms use eight lanes, the same ordered
starts and the same nominal tier bounds. The
effective stage-two continuation differs.

| Cofactor width | Native ECM wall / CPU | GMP-ECM wall / CPU | Splits per arm |
| --- | ---: | ---: | ---: |
| 78 digits | 0.522 / 2.205 s | 1.195 / 4.665 s | 11/12 |
| 79 digits | 1.373 / 6.818 s | 2.220 / 11.532 s | 7/12 |

Every proper divisor and unresolved target agrees.
GMP-ECM reaches two of those factors earlier,
at ranks 6 and 36 versus 12 and 50. An independent
ladder and replay of the original GMP-ECM curves
agree on their stage-one points modulo the factor.
The residual orders 8,641 and 101,653 exceed their
nominal upper bounds of 7,700 and 81,000. A single
native curve at the nominal bound misses in both
cases. Raising it to 8,641 or 101,653 reproduces
the split. The native 2K replay also finds its
factor at 101,652, where 101,627 is the reflected
prime across wheel center 101,640. These are target
ECM costs. See `pre-siqs-78-79-ecm-gmp-r1` and
`pre-siqs-78-79-ecm-gmp-orders-r1`.

###### Shallower stage-two coverage at the direct SIQS handoff

The 135 measured 78–79-digit targets compare the
installed schedule with wider 200/9,500 and
2K/116K bounds, separately and together. All arms
reuse the same 140 ordered assignments, wheel 210
at both shallow tiers and the installed 10K/554K
continuation. All 540 searches settle.

| Shallow stage-two bounds | Target splits | Target wall | Target CPU |
| --- | ---: | ---: | ---: |
| 7,700 and 81,000 | 97 | 10.205 s | 52.808 s |
| 9,500 and 81,000 | 97 | 10.069 s | 52.594 s |
| 7,700 and 116,000 | 97 | 10.158 s | 53.756 s |
| 9,500 and 116,000 | 97 | 10.226 s | 53.798 s |

The 9,500 bound advances three identical divisors.
The 116,000 bound advances five and changes one
first divisor. The combined recipe preserves all
nine changes. On 38 shared misses, it uses 3.16 ms
more mean wall and 26.65 ms more CPU. Descriptive
paired 95% bootstrap intervals are −0.49–7.20 ms
wall and 4.40–51.18 ms CPU.

All nine changed outcomes and two seeded common
misses replay through the public Factor route.
The 22 calls complete with matching exact factors
in each pair. The eight earlier identical hits
save 0.073 s in ECM across the panel and keep the
same first SIQS jobs. Their full wall is 8.436 s
with the installed search and 7.905 s with wider
coverage. The two common misses spend 0.431 and
0.438 s in ECM, with 20.334 and 20.037 s whole wall.

The changed first divisor is a 15-digit factor at
start 11 in place of a 12-digit factor at start
20. The independent ladder proves a stage-one
residual order of 106,261 on the newly successful
curve. It replaces the 67-digit SIQS job with
64- and 50-digit jobs and cuts whole wall from
3.259 to 1.239 s. The replay panel includes every
detected change. Its aggregate difference is
conditional on those selections.

See `pre-siqs-78-79-shallow-coverage-r1` and
`pre-siqs-78-79-shallow-coverage-whole-r1`.
Controller charges are 45.824/217.751 and
66.888/343.866 wall/child CPU seconds, with
no warnings in 68 thermal queries.

An independent 138-target draw confirms the
actual direct SIQS admission for each cofactor.
The 81K wheel-210 baseline and both 116K arms
find the same 88 divisors. Both wider arms advance
the same two hits. All 414 searches settle.

| Middle continuation | Target wall | Target CPU |
| --- | ---: | ---: |
| 81K, wheel 210 | 13.043 s | 69.519 s |
| 116K, wheel 210 | 13.187 s | 69.597 s |
| 116K, wheel 630 | 13.153 s | 69.815 s |

The separate draw shows no additional splits or
consistent cost advantage from widening to 116K
or using wheel 630 there. The installed shallow
bounds stand. See
`pre-siqs-78-79-middle-holdout-r1`, with controller
charges of 54.085/223.239 wall/child CPU seconds
and 26 clear thermal queries.

###### Supplemental cubic ECM at direct SIQS handoffs

The two preceding samples leave 38 and 50
cofactors unresolved by the installed 140 starts.
On those 88 targets, compare 16 fresh ordered
Suyama starts at 10K/554K with wheel 630 and at
32K/3M with the compact cubic continuation.
The same independent starts run in eight threads
under each recipe. Neither wave repeats any
installed assignments. All 176 searches settle.

| Extra wave | Initial splits | Independent splits | Total target wall / CPU |
| --- | ---: | ---: | ---: |
| Paired 10K/554K | 0/38 | 0/50 | 3.383 / 16.348 s |
| Cubic 32K/3M | 2/38 | 2/50 | 8.077 / 51.469 s |

All four cubic splits occur in stage two. The
divisors have 19, 21, 23 and 26 digits. Complete
Factor replays use the installed public policy
with an experimental wave after verified prefix
exhaustion. The native owner closes before
SIQS admission. All 12 Factor calls complete
with equal terminal factors in each pair.

| Selected full replays | Installed wall / CPU | With cubic wave wall / CPU |
| --- | ---: | ---: |
| Four added splits | 43.401 / 292.340 s | 1.766 / 6.326 s |
| Two seeded common misses | 25.134 / 172.532 s | 25.117 / 173.485 s |

The four splits prevent two 78-digit and two
79-digit SIQS jobs. The two 78-digit parents
finish without a native SIQS job. The other
two retain 54- and 56-digit jobs. On the
shared misses the extra wave itself costs
0.152 wall and 0.938 CPU seconds in total and
keeps the same original SIQS jobs and seeds.
The whole panel measures the consequences of
every observed split plus two controls. Its
aggregate wall difference applies to those
selected cases. The added wave remains experimental.

See `pre-siqs-78-79-tail-feasibility-r1`,
`pre-siqs-78-79-tail-holdout-r1` and
`pre-siqs-78-79-tail-whole-r1`. Controller
charges are 7.543/31.578, 10.411/42.333 and
98.434/647.376 wall/child CPU seconds, with
all 48 thermal queries clear.

A matched-start reference replay uses pinned GMP-ECM
7.0.7 on the same 88 installed-prefix misses. The
reference recovers one divisor in the original
140 starts, a stage-two split at overall rank 74.
On the separate 16 starts, both engines find the
same four divisors at the same ranks. The sole
reference prefix split is among those four.

An independent prime-field ladder agrees with the
reference stage-one point and proves residual
prime order 575,053 at nominal 10K/554K. A native
single-curve replay misses at 554,000 and 575,052
and finds the same divisor at 575,053 and 600,000.
See `pre-siqs-78-79-tail-gmp-r2` and
`pre-siqs-78-79-tail-gmp-order-r1`. The first
reference invocation stopped on an old checkout
import before searching any inputs. It charged
0.169 wall and 0.135 child CPU seconds. The
corrected run settles all 88, charging 56.239 wall
and 306.191 child CPU seconds with 22 clear
thermal queries.

###### Wider 10K coverage on the installed direct prefix

All 128 targets that reach the installed 10K tier
in the two direct-admission draws run paired 554K
and 600K continuations at wheel 630. Starts and
the first two tiers stay fixed. Both searches
settle on every target.

| Upper bound | Target splits | Target ECM wall / CPU |
| --- | ---: | ---: |
| 554,000 | 40 | 22.520 / 124.210 s |
| 600,000 | 41 | 23.431 / 127.701 s |

The added split recovers the sole reference miss
at overall rank 74. The original 40 splits keep
their divisors and ranks. Widening adds 7.1 ms
mean target wall and 27.3 ms target CPU across
the 128 reached tiers. The broader cubic wave
also finds the same divisor on a separate start,
so the two candidates overlap on this parent.
The numerical comparison uses the two existing
draws, with the candidate chosen after seeing
the reference witness.

Both full Factor replays of the single changed
parent complete with the same terminal factors.
The 600K bound avoids the 78-digit SIQS job and
reduces whole wall/CPU from 10.222/67.276 s to
0.237/0.495 s.

See `pre-siqs-78-79-deep-coverage-r1` and
`pre-siqs-78-79-deep-coverage-whole-r1`. The
controllers charge 51.622/257.146 and 10.857/68.120
wall/child CPU seconds, with all 30 thermal
queries clear.

###### Fresh comparison of the four direct coverage policies

Committed-only `a4d8771a` adds explicit 600K, cubic
and combined allocation variants. All 2,252 tests
run with 41 optional skips. The committed preflight
also passes 61 focused tests, lint and 328 benchmark
runner imports, with all 29 native image hashes
retained. The cubic resume test saves native progress
and recovers the same rank-12 divisor while keeping
the paired tiers paid. A reserve refusal skips cubic
without opening the owner.

A fresh draw of 1,536 uniform 80-digit parents is
disjoint from the two earlier parent draws. It
reaches 143 automatic direct SIQS handoffs in
scope, 73 at 78 and 70 at 79 digits. The census
also records 855 other SIQS boundaries, 522 primes
and other completions, and 16 unresolved portfolio
exhaustions before the observed boundary. Each of
the four policies settles every reached target.

| Direct policy | Splits | Target ECM wall / CPU |
| --- | ---: | ---: |
| Installed prefix | 101/143 | 11.767 / 59.274 s |
| 600K | 101/143 | 12.075 / 61.567 s |
| Cubic | 102/143 | 15.447 / 84.686 s |
| 600K and cubic | 102/143 | 15.451 / 83.858 s |

The same 21-digit divisor appears at cubic rank
10 on one 78-digit target. On 41 shared misses,
the cubic arm adds 89.9 ms of target wall and
608 ms of CPU on average. Descriptive paired
bootstrap intervals are 80.8–98.7 ms wall and
541–675 ms CPU. The new divisor is the only
changed first divisor in the fresh draw.

The changed parent and four seeded controls
replay through the public modes. All 20 complete
calls agree on terminal factors. The cubic choices
skip the 78-digit SIQS task and retain one
57-digit task. Common-result controls keep their
first SIQS job and seed. Later SIQS work varies.

| Complete replay | Installed | 600K | Cubic | 600K and cubic |
| --- | ---: | ---: | ---: | ---: |
| New split, wall / CPU | 10.315 / 67.430 s | 10.147 / 67.457 s | 0.981 / 2.956 s | 0.790 / 2.486 s |
| Two common misses, wall / CPU | 22.416 / 154.875 s | 22.472 / 154.627 s | 22.936 / 156.050 s | 22.759 / 155.681 s |
| Two common hits, wall / CPU | 1.606 / 5.283 s | 0.999 / 3.157 s | 1.081 / 3.429 s | 2.072 / 6.906 s |

The cubic wave spent 3.680 s more ECM wall across
the 143 reached targets and saved 9.334 s of
whole wall on the successful parent. The two
measurements establish scope-specific cost and one
confirmed avoided job. Population benefit remains
uncertain with one added split. The two coverage
changes remain available as explicit choices.

The pilot and remaining frozen cases cost
66.501/188.558 and 193.184/552.393 wall/child
CPU seconds. The full replay costs 122.672/783.951.
All 296 thermal queries are clear.
See `pre-siqs-78-79-coverage-fresh-pilot-r1` and
`pre-siqs-78-79-coverage-fresh-rest-r1`, and
`pre-siqs-78-79-coverage-fresh-whole-r1`.

###### Cubic miss costs at the direct handoff

Current CPU and heap captures replay two seeded
fresh common misses at 259 and 260 bits. Each
clean, sampled and allocation-logged cell settles
352 curves with equal outer actions and polynomial
work. After excluding worker condition waits, PRAC
contains 47% and 48% of the sampled worker stacks.
Its active five-word Montgomery loop uses integrated
operand scanning. GMP packed products account for
26–27%, mainly beneath transposed tree evaluation,
tree construction and reciprocal polynomials.

Cubic roots use the reseeding path on both inputs.
The installed cursor stores four words per coordinate
and its admission ends at 32 bytes. Both inputs
require 33 bytes, so the second giant block repeats
seed inversion.

The native wide-stage allocations retain 11.89 MB
per process after the batch. The baby and product
trees and their packed operands account for most
of that live footprint. The native allocations
release at owner close. The PyPy heap grows about
37 KB and retains almost all of that change after
close, including interpreter and FFI objects.
CPU sampling adds 20–51% CPU and allocation logging
adds 67–217% across these captures. Clean cells own
timing. See `pre-siqs-78-79-coverage-profile-r1`,
charged 22.796 wall and 100.453 child CPU seconds
with 12 clear thermal queries.

###### Reusing the cubic cursor at 33 bytes

An isolated build changes the compact cursor to
five coordinate words and admits only 33-byte
moduli. Current geometry stays fixed. UBSan
covers interruption and retry on both giant
blocks. Independent affine multiplication checks
all 643 ordered giant roots at each of 259 and
263 bits.

All five observed direct-handoff cubic hits
retain their divisors, stages and curve ranks.
Four fixed misses retain the full 16 curves and
54,992 outer actions per call. The candidate
skips 88,992 internal polynomial-work units per
full miss. Four repetitions per input use
1.449 wall / 9.242 CPU seconds in the control
and 1.451 wall / 9.178 CPU seconds with the
five-word cursor. The balanced miss results
show essentially equal elapsed cost. The
prototype remains isolated.

See `cubic-32k-five-word-cursor-r3`, charged
12.310 wall and 43.061 child CPU seconds, with
36 clear thermal queries. Two earlier attempts
are retained. The first passes the build and
UBSan before the probe encounters an obsolete
function name. The second stops before doing
native work on an undefined recorder argument.
They cost 8.305 wall and 7.232 child CPU seconds
combined. The successful comparison carries the
original checked prototype.

###### Nearby stage-one bounds at the direct handoff

The verified short-product image compares 32,000,
30,029 and 28,000 at B2=3M with identical starts,
wheel 4,620 and block 480. The 30,029 bound is the
lowest here that starts at giant row seven.
At 28,000 the search starts at row six. It pays one
more giant row with the same upper endpoint.
All five known hits preserve their divisors,
curve ranks and stages across all three arms.

The initial four misses show 7.2% lower mean
paired CPU at 28K. The 30,029 bound has no clear
cost advantage. On 37 disjoint shared misses,
28K uses 34.850 CPU seconds versus 37.393 at 32K.
Total wall is 6.119 versus 5.976 s. Mean paired
ratios are 0.932 CPU (95% descriptive interval
0.922–0.941) and 1.028 wall (1.012–1.041).
Both arms exhaust all starts on those 37 targets.
The 28K trade favors CPU, with higher eight-worker
elapsed and limited split evidence. The installed
cubic wave uses 32K.

See `cubic-direct-b1-edge-r1` and
`cubic-direct-b1-holdout-r1`, charged 14.872/59.582
and 27.085/85.410 wall/child CPU seconds with 202
clear thermal queries.

###### Cubic worker width and lower bounds through complete Factor

At 28K and 32K separately, interleaved 4-, 6-, 8-,
and 10-worker runs hold the 16 starts and continuation
fixed. Eight fixed 33-byte misses and three split
controls settle exactly. Each bound preserves its
accepted miss work across worker counts. The serial
controls on two misses are slower and use less CPU.
The following totals sum per-input medians over
the eight misses.

| Workers | 32K wall / CPU | 28K wall / CPU |
| ---: | ---: | ---: |
| 4 | 1.149 / 4.292 s | 1.062 / 3.982 s |
| 6 | 0.994 / 4.545 s | 0.943 / 4.293 s |
| 8 | 0.743 / 4.797 s | 0.703 / 4.554 s |
| 10 | 0.764 / 4.900 s | 0.721 / 4.577 s |

The installed 32K image at eight workers uses
0.743 / 4.827 s on the same panel. Eight workers
lead summed miss latency at each bound. Smaller
teams discard fewer actions on the split controls.
One rank-one guard uses 3,437 work units serially
and 27,496 with eight workers at 32K.

A confirmation compares 28K and the installed
32K wave with the real fallback-budget checks
on 29 misses excluded from the worker pilot.
The 28K/32K mean paired ratios are 0.957 wall
(95% descriptive interval 0.944–0.972) and
0.943 CPU (0.934–0.953). The earlier comparison
used the short-product image in both arms and
reported higher elapsed at 28K. This confirmation
includes the installed cursor on two 256-bit
moduli. All complete numerical outcomes agree.

Two split controls and two shared misses replay
through complete Factor. The 28K arm changes
only the target cubic wave. All eight calls
complete, reconstruct, and preserve the first
seeded SIQS job on the misses.

| Whole replay | 32K wall / CPU | 28K wall / CPU |
| --- | ---: | ---: |
| Two hit controls | 1.209 / 4.326 s | 0.971 / 3.463 s |
| Two shared misses | 21.493 / 148.311 s | 21.770 / 148.859 s |

The cubic waves on the two whole-call misses take
0.184 and 0.186 s. The component CPU reduction is
repeatable on the fixed misses. Elapsed evidence
varies by scope, and 32K with eight workers remains
the installed wave.

See `cubic-direct-team-width-r1`,
`cubic-direct-team-confirm-r1/r3` and
`cubic-direct-28k-factor-r1`. A checker initially
used the wrong accepted F3 count on two 256-bit
cases. The revised checker carried 15 exact rows
from the original raw receipts and completed the
14 untouched rows. An intermediate attempt
stopped before launching workers when it treated
thermal output as a result. Paid worker, combined
confirmation and whole stages use 33.452/159.852,
14.356/75.238 and 47.694/306.950 wall/child CPU
seconds. All 48 thermal queries are clear.

###### Exact short transforms at 33-byte direct handoffs

The direct cubic wave uses twelve previously priced
coefficient windows at smaller widths. At 33 bytes,
these products use packed GMP. A new measurement
checks the proposed cyclic periods at 259, 260 and
263 bits. Each period contains both operands,
and its wrapped coefficients fall below the read
window. Maximal coefficients and four dense pairs
match an independent schoolbook product.
Retained limb-CRT transforms use 0.279–0.569 of
packed CPU across the 36 measured shape/modulus
pairs.

An isolated 33-byte selector changes those twelve
products only, with the 32K/3M bounds and starts
fixed. UBSan verifies the live dispatch, both
operand orders, and the existing native arithmetic
and recovery fixture. Five hit controls keep their
factors, ranks and stages. Twelve fixed misses
settle the full 16 starts and use 8.3% less mean
paired wall and 9.6% less mean paired CPU. A
32-byte guard retains its exact work.

The protected replay on 27 disjoint 33-byte misses
settles the same exact native outcomes. The mean
paired ratio is 0.900 wall (95% descriptive interval
0.866–0.928) and 0.874 CPU (0.836–0.904). These
measurements include owner construction, fallback
budget checks and cleanup.

Eight complete calls on two hit and two miss controls
preserve their prime factorizations, cubic outcomes,
and first seeded SIQS jobs. The cubic wave totals
0.345 / 2.110 s wall/CPU in the control and
0.308 / 1.850 s with short transforms. Whole totals
are 26.421 / 172.242 and 27.062 / 171.487 s,
respectively. The measured component improvement
holds inside Factor. Whole elapsed varies with
the later SIQS work on the selected parents.

The product, component, confirmation and whole
stages use 18.888/18.550, 32.920/84.286,
13.751/63.178 and 55.901/345.728 wall/child CPU
seconds, with 130 clear thermal queries. See
`cubic-direct-rns-products-r1`,
`cubic-direct-rns-native-r1`,
`cubic-direct-rns-confirm-r1` and
`cubic-direct-rns-factor-r1`.

The separately selectable image and allocation at
`180b4107` preserve all 29 earlier image identities.
Committed-only QA checks the 30th image, 36 exact
shape/modulus pairs in both operand orders, native
arithmetic and recovery under UBSan, 63 focused
tests, 328 benchmark imports, lint and the full
2,254-test suite with 41 optional skips. The first
build of the new selector omitted its inherited
smaller-width C admission. The existing native
fixture exposed it, and the corrected image
passes that fixture. That preflight charged
11.972/11.269 wall/child CPU seconds. Corrected
preflight and full stages charge 32.466/46.914
and 414.267/673.887.

The installed policy replays the same four
parents with reversed arm order. All eight
calls complete and reproduce the provisional
selector's exact accepted polynomial work, splits
and first SIQS jobs. Cubic wall/CPU sums are
0.284 / 1.749 and 0.284 / 1.745 s. Whole totals
are 24.037 / 164.068 and 25.447 / 170.675 s.
This replay shows the installed route and
scope-specific timing variation. It uses
51.471/336.479 wall/child CPU seconds and 16
clear thermal queries.

The installed images and pinned GMP-ECM 7.0.7
compare on five known hit controls and six
seeded common misses. All arms settle and return
the same factors at the same ranks and stages.
They share the actual starts and nominal 32K/3M
bounds. GMP-ECM uses its automatic continuation
geometry in eight processes. Target time
includes opening and draining each backend.

| 33-byte cubic wave | Splits | Target wall / CPU |
| --- | ---: | ---: |
| Existing Factor | 5/11 | 0.619 / 3.647 s |
| Short-transform Factor | 5/11 | 0.566 / 3.293 s |
| GMP-ECM 7.0.7 | 5/11 | 0.978 / 6.167 s |

On those six common misses, the new Factor
image has mean paired ratios 0.905 wall and
0.892 CPU against the existing image.
See `cubic-direct-rns-packaged-r1` and
`cubic-direct-rns-gmp-r1`. The reference replay
costs 2.843/13.701 wall/child CPU seconds with
eight clear thermal queries.

On a fixed 260-bit miss, matched clean, sampled
and heap cells each settle 384 curves. Packed
GMP products fall from 1,193/4,430 to 449/4,458
active lane samples. The scaled evaluator path
accounts for the largest shift. RNS window paths
rise from 44 to 554 samples. Five-word PRAC now
contains 54% of the active lane samples. These
stacks attribute paths within the wave.

Retained native continuation storage falls from
11.89 to 8.94 MB. Packed slots fall by about
2.44 MB and RNS buffers and tables grow. In the
candidate, tree evaluation owns eight 64 KiB
transform buffers along one allocation path.
These inclusive allocation categories overlap.
Native continuation storage releases on close.
The Python heap grows by about 35–40 KB and
retains nearly all that change after closing.

Clean cells take 2.364 / 16.988 and
2.259 / 14.227 s wall/CPU. Sampled CPU varies
around the clean observations. Heap logging adds
48–54% CPU, so timing claims use clean cells.
See `cubic-direct-rns-profile-r1`. This stage
charges 24.938/117.048 wall/child CPU seconds
and twelve clear thermal queries.

###### Curve-family coverage after the direct cubic wave

The installed 140-start paired prefix leaves 88
78- or 79-digit cofactors in the earlier draws and
42 in the separate direct-coverage draw. On these
130 actual handoffs, the installed cubic native
wave and GMP-ECM 7.0.7 receive the same 16 ordered
Suyama starts at nominal 32K/3M. Both find the
same five divisors at the same ranks and stages.
Factor uses its 32-byte cursor or 33-byte short
transforms. GMP-ECM selects its stage-two geometry.

Seven other native recipes each get 16 starts
and eight lanes at 32K/3M. Both Edwards catalogues
use mapped Montgomery coordinates. The rational
Montgomery 2-by-8 pool has 16 models outside both
released Edwards catalogues. The F2 quotient and
Cd recipes use the generic late short RNS image.
Their pilot Suyama control on that image preserves
the installed wave's results.

| Wave | Hits on five common Suyama splits | Added splits, earlier draws (84 misses) | Added splits, separate draw (41 misses) | Mean wall / CPU on 105 universal misses |
| --- | ---: | ---: | ---: | ---: |
| Factor Suyama | 5 | 0 | 0 | 0.091 / 0.561 s |
| GMP-ECM Suyama | 5 | 0 | 0 | 0.154 / 0.983 s |
| JKL Hessian | 1 | 5 | 3 | 0.114 / 0.666 s |
| Rational Montgomery 2-by-8 | 1 | 4 | 4 | 0.093 / 0.558 s |
| JKL Edwards mapped | 1 | 2 | 2 | 0.091 / 0.556 s |
| EECM 2-by-8 mapped | 1 | 2 | 1 | 0.090 / 0.561 s |
| F2 Suyama-11 quotient | 1 | 3 | 1 | 0.104 / 0.616 s |
| F2 GKL4 quotient | 0 | 3 | 2 | 0.104 / 0.619 s |
| F2 Cd Kummer | 1 | 2 | 2 | 0.101 / 0.620 s |

Across the seven alternatives, 20 distinct
cofactors get an additional split, with overlaps
between families. The added divisors have 20–27
digits. The table compares assignment policies at
equal curve quotas. The families can differ in
actual curve cost and return different divisors.
Costs include mapping starts and closing each
owner, with catalogue loading outside the timed
wave. The comparison exercises executable
`180b4107` and all 1,179 searches settle.

Complete Factor replays keep the installed paired
prefix and 16 ordinary cubic starts. The candidate
wave runs only after both exhaust at the original
cofactor. All 60 calls complete and reconstruct.
The 36 added family outcomes replay every detected
split across the 20 distinct parents. All avoid
the original native SIQS job. The table sums
whole-call wall over each family's detected splits.

| Appended wave | Added split replays | Existing Factor | With appended wave |
| --- | ---: | ---: | ---: |
| JKL Hessian | 8 | 94.216 s | 4.444 s |
| Rational Montgomery 2-by-8 | 8 | 94.199 s | 4.692 s |
| JKL Edwards mapped | 4 | 45.732 s | 1.856 s |
| EECM 2-by-8 mapped | 3 | 32.292 s | 2.005 s |
| F2 Suyama-11 quotient | 4 | 51.681 s | 2.111 s |
| F2 GKL4 quotient | 5 | 61.719 s | 2.556 s |
| F2 Cd Kummer | 4 | 50.860 s | 2.230 s |

The whole-call wall reductions are 9.340–14.250 s
per observed added split. Controls on two common
misses retain the first SIQS job and seed. The
extra Hessian wave costs 194.5 ms wall and
1.060 s CPU across those two calls. These are
selected whole-call replays of added outcomes
and miss controls. The candidate families remain
experimental.

See `direct-cubic-family-screen-r1-{pilot,discover,confirm}`
and `direct-cubic-family-whole-r1`. The numerical
phases charge 7.508/40.156, 82.884/465.671 and
43.182/244.187 wall/child CPU seconds. The whole
replays charge 323.780/2,048.213 seconds. All
208 thermal queries report clear status.

A follow-up gives all 125 incumbent cubic misses
an extra wave of 16 starts. The ordinary arm
uses a separate frozen Suyama stream. The mixed
arms interleave the specified prefixes of that
stream, the Hessian catalogue and the rational
Montgomery pool in one native team. Every mixed
factor, stage and ordinal agrees with the earliest
predicted constituent hit. All 875 calls settle.

| Supplemental 16-start wave | Splits | Mean wall / CPU on 111 universal misses |
| --- | ---: | ---: |
| Fresh Suyama | 5 | 0.088 / 0.564 s |
| Rational Montgomery 2-by-8 | 8 | 0.090 / 0.567 s |
| Translated Hessian | 8 | 0.108 / 0.678 s |
| 8 Montgomery, 8 Suyama | 6 | 0.090 / 0.568 s |
| 8 Hessian, 8 Suyama | 4 | 0.106 / 0.622 s |
| 8 Montgomery, 8 Hessian | 6 | 0.107 / 0.621 s |
| 12 Montgomery, 4 Hessian | 6 | 0.098 / 0.593 s |

Rational Montgomery and the second Suyama wave
share two splits. Six are unique to the rational
pool and three to the ordinary stream in this
panel. Rational Montgomery is the inexpensive
candidate for a fresh draw. Reusing these exposed
cofactors limits the observed ranking to this
screen. See `direct-cubic-family-mix-r1` for the
875 exact outcomes, 95.371 wall and 527.999 child
CPU seconds, and 64 clear thermal queries.

A fresh parent draw gives a different ranking.
The first stage reaches its CPU admission limit
after 912 parents, with 24 settled cubic misses.
The revised stage excludes parents only when
exact division cannot produce an eligible
odd cofactor. It prices the next 1,536 untouched
parents and admits 35 further cubic misses.
Across those 59 cases, the additional Suyama
wave splits three and rational Montgomery
splits two. Both find factors on two of the same
targets, returning different divisors on one.
On 56 shared misses, their mean target walls
are 81.2 and 83.4 ms.

All 14 whole replays complete and reconstruct.
Across the three detected Suyama additions,
whole wall goes from 18.914 to 1.371 s. Rational
Montgomery changes 14.413 to 0.932 s across
its two observed additions. Each added split
bypasses the original SIQS job. Shared misses
retain their first seeded SIQS jobs. This sample
supports another ordinary wave as an opt-in
allowance, with a close family comparison.

The same 59 fresh targets and five existing cubic
hit controls then compare opening two owners
with submitting both ordered waves to one owner.
All 192 searches settle. Both two-wave arms
return the same results and exact ranks. On 56
two-wave misses, each charges 109,984 actions.
Two owners cost 115.1 ms mean wall and 632.0 ms
CPU. One costs 110.6 ms wall and 628.1 ms CPU.
The original 16-start baseline uses 59.5 ms wall
and 318.4 ms CPU in the same sample.

See `direct-cubic-montgomery-fresh-r1-pilot`,
`direct-cubic-montgomery-fresh-r2`,
`direct-cubic-montgomery-fresh-witness-r1`,
`direct-cubic-montgomery-fresh-whole-r2` and
`direct-cubic-suyama-one-owner-r1`. These stages
charge 123.199/366.337, 151.051/393.423,
11.921/71.617, 46.399/357.483 and
19.313/98.814 wall/child CPU seconds. All
232 thermal queries report clear status.

The opt-in mode in `1bd3ebda` reuses all 30
previously checked native images. From committed
files, the suite runs 2,255 tests with 41 skips,
328 benchmark imports pass, and lint passes.
The native recovery fixture interrupts the new
wave after at least 16 starts, resumes within
its saved identity and finds the known stage-two
divisor at rank 26. Committed-only QA takes
365.300 wall and 515.077 child CPU seconds.

On the same 64 targets as the ownership
comparison, Factor and pinned GMP-ECM 7.0.7
take the same 32 starts at nominal 32K/3M.
Both recover eight factors, with complete
agreement on exact divisors, ranks and stages.
On the 56 shared misses, Factor averages
0.254 s wall and 1.395 s CPU, while GMP-ECM
averages 0.382 s wall and 2.299 s CPU. These
times include opening and draining the owners.
GMP-ECM selects its continuation geometry.
See `direct-cubic-32-curves-gmp-r1`. The stage
charges 44.701/230.429 wall/child CPU seconds
with 44 clear thermal checks.

The public 32-curve mode, public 16-curve
control and matched GMP-ECM wave inside Factor
then replay six selected parents. The GMP-ECM
arm replaces only the target cubic wave. All
18 calls complete and produce the same validated
factorization per parent.

| Selected full replays | Factor, 16 curves | Factor, 32 curves | GMP-ECM, 32 curves inside Factor |
| --- | ---: | ---: | ---: |
| Three additional splits | 33.409 s | 1.432 s | 1.884 s |
| Two shared misses | 25.692 s | 28.460 s | 29.698 s |
| One first-wave hit | 0.500 s | 0.544 s | 0.616 s |

Values are whole wall sums. Both 32-curve arms
bypass the three original SIQS calls. All three
arms use the same first SIQS job on each shared
miss. The target ECM sums on those misses are
0.141, 0.327 and 0.615 s. The larger differences
in miss totals include the later SIQS work.
The six parents price specific added outcomes,
shared misses and a first-wave guard. See
`direct-cubic-32-curves-packaged-r1`, which
charges 127.694/737.048 wall/child CPU seconds.
All 36 thermal queries report clear status.

A retained-owner profile uses one fixed 33-byte
shared miss. Five-word PRAC accounts for 930
of 1,856 active sampled lane frames at 16
starts and 2,310 of 4,391 at 32 starts.
Both owners retain 8.94 MB of native stage-two
storage and release it on close. Inclusive
product-tree allocations account for 3.03 MB
and reusable buffers for 0.99 MB. Reachable
PyPy heap grows by about 27–28 KB during the
wave. Most of that growth remains after owner
close.

The longer heap observation leaves one fixed
batch unfinished. Both CPU sample captures and
their clean controls settle. The revised heap
runs use four identical waves per cell, verify
every action and complete before snapshotting
retained and closed states. Logging adds 42%
and 124% CPU relative to the corresponding
short clean observations. Use the clean wave
benchmark for timing conclusions. See
`direct-cubic-32-curves-profile-r1/r2`, with
23.522/124.635 and 14.459/29.335 wall/child CPU
seconds and 18 clear thermal checks.

###### Five-limb PRAC arithmetic at the direct cubic handoff

Two isolated square schedules preserve all
35,840 raw Montgomery residues in each
independent GMP oracle under UBSan. The first
reuses the existing carry loop, loaded modulus
and call frame across two in-place squares.
The second forms the symmetric full square in
registers, then applies five reduction rows.
In dependent chains at 260, 263 and padded
255 bits, median CPU ratios to the committed
kernel are 1.008–1.014 and 1.036–1.039. Both
remain isolated after the kernel screen.

A separate image carries redundant coordinates
between Suyama PRAC programs. Each coordinate
stays below `2N`. Normalization occurs before
the ordered group GCD or a canonical ladder.
The native arithmetic and recovery fixture
passes under UBSan. The installed image,
unchanged rebuild and candidate then replay the
same 32 starts at nominal 32K/3M on six misses
and two hits. All 72 searches settle with the
same observed divisors, ranks and stages. The
54 miss cells also preserve exact accepted work.

On the 18 miss triplets, the unchanged rebuild
uses median paired ratios of 1.009 wall and
1.002 CPU to the committed image. The candidate
uses 1.003 wall and 1.015 CPU. Candidate ratios
to the rebuild are 0.996 wall and 1.009 CPU.
These timings support retaining the committed
normalization schedule at this handoff.

See `prac-sqr-pair5-kernel-r1`,
`prac-sqr5-rows-kernel-r1` and
`prac-redundant-group-r1`. The stages charge
1.923/0.924, 1.949/0.843 and 35.463/100.650
wall/child CPU seconds. All 242 thermal
observations report clear status.

###### Worker count at the 32-start direct cubic allowance

The installed images replay a fixed 32-start
schedule on 15 misses and four exact hit
controls, covering 256–263 bits. Each input
runs four, six, eight, ten and twelve lanes.
Eight lanes run twice in the interleaving.
All 114 calls settle and preserve ordered
divisors, ranks and stages. Each shared miss
executes identical paid arithmetic.

| Lanes | Median wall ratio | Median CPU ratio |
| --- | ---: | ---: |
| 4 | 1.571 | 0.903 |
| 6 | 1.388 | 0.952 |
| 10 | 1.005 | 1.015 |
| 12 | 1.003 | 1.027 |

Each ratio uses the geometric mean of the
two eight-lane controls on the same input.
Four and six lanes trade elapsed time for a
lower CPU charge. Eight remains the latency
baseline for the measured handoff. The larger
teams reach similar elapsed cost in this pilot.
See `direct-cubic-32-worker-width-r1-pilot`,
which charges 22.995/119.341 wall/child CPU
seconds and collects 14 clear thermal checks.

###### Curve allowance beyond the 32-start direct wave

On the 56 fresh targets still unresolved at
32 starts, two longer schedules append frozen
independent starts in the same native owner.
The first 32 starts, 32K/3M bounds and eight
workers stay fixed. All 168 target calls settle.
The 48-start schedule finds no new split.
The 64-start schedule finds a 21-digit divisor
at rank 49 in stage two.

| Ordered allowance | Added splits | Mean wall / CPU on 55 shared misses |
| --- | ---: | ---: |
| 32 starts | 0 | 0.225 / 1.376 s |
| 48 starts | 0 | 0.346 / 2.050 s |
| 64 starts | 1 | 0.439 / 2.708 s |

Complete Factor replays recover the rank-49
divisor and avoid the original 78-digit SIQS
job. The 64-start arm finishes in 0.835 s and
uses a 58-digit SIQS job. The 48-start arm takes
15.001 s. The 32-start arm ends with a schedule
exhaustion at 15.573 s. Both latter calls use
the same seeded first SIQS job.

Two shared misses also retain their original
first SIQS jobs at every quota. One 48-start
call hits the 24 s wall limit. Seven of the nine
whole calls complete, and all reconstruct.
The observed rescue warrants comparison with
lower-cost diversification. The 32-start
allocation remains the current opt-in policy.
See `direct-cubic-after32-depth-r1` and
`direct-cubic-after32-depth-whole-r1`, with
61.454/347.304 and 107.977/621.575 wall/child
CPU seconds and 56 clear thermal observations.

###### Curve diversity after 32 settled Suyama misses

On those same 56 handoffs, eight follow-ups
each get 16 starts and eight workers at
nominal 32K/3M. The ordinary arm reuses starts
33–48 from the depth comparison. The mapped
Edwards and translated Hessian charts use the
width-specific short-transform images. F2 uses
the generic late-short RNS image. All 448
calls settle. Nine distinct targets split
under at least one additional family.

| Appended 16-start wave | Added splits | Mean wall / CPU on 47 universal misses |
| --- | ---: | ---: |
| Ordinary Suyama | 0 | 0.059 / 0.319 s |
| JKL Hessian | 3 | 0.072 / 0.384 s |
| EECM 2-by-8 mapped | 1 | 0.062 / 0.321 s |
| JKL Edwards mapped | 3 | 0.058 / 0.318 s |
| Rational Montgomery 2-by-8 | 0 | 0.056 / 0.315 s |
| Suyama-11 quotient | 3 | 0.074 / 0.354 s |
| GKL4 quotient | 2 | 0.068 / 0.355 s |
| Cd Kummer | 2 | 0.063 / 0.351 s |

The Hessian, JKL Edwards and Suyama-11
waves each recover the same factor found at
ordinary rank 49 using at most eight of their
own starts. Other splits overlap across
families on several targets. These are matched
quota and marginal-cost comparisons. Family
curves and individual continuation work differ.

All 27 complete Factor calls settle. The 14
added outcomes reproduce their exact divisors
at the tested handoff and avoid the original
SIQS jobs across nine distinct parents.

| Appended family | Added split replays | Existing 32-curve Factor | With family wave |
| --- | ---: | ---: | ---: |
| JKL Hessian | 3 | 16.826 s | 1.423 s |
| JKL Edwards mapped | 3 | 20.187 s | 1.617 s |
| EECM 2-by-8 mapped | 1 | 5.221 s | 0.656 s |
| Suyama-11 quotient | 3 | 17.488 s | 1.483 s |
| GKL4 quotient | 2 | 10.148 s | 1.047 s |
| Cd Kummer | 2 | 12.123 s | 1.003 s |

Pairs save 4.432–7.356 s in these selected
replays. Some parent timings appear under
more than one family. The separate 32-curve
replay of the ordinary rank-49 witness finishes
in 6.283 s in this stage. Its earlier schedule
exhaustion remains part of the depth record.
The two shared-miss Edwards controls retain
the same seeded first SIQS jobs and charge
134.6 ms combined for the extra wave itself.

See `direct-cubic-after32-families-r1` and
`direct-cubic-after32-families-whole-r1`.
The two stages charge 30.280/151.421 and
93.732/656.635 wall/child CPU seconds and
collect 92 clear thermal checks.

The fresh check uses all 1,648 untouched
parents from the frozen 4,096-parent draw.
An exact odd-divisor exclusion removes 348
parents from expensive admission. The actual
route reaches 162 direct handoffs. The installed
32-start route splits 118. The remaining 44
admit the new family waves, with 40 universal
misses across the five candidates. Seven parents
exhaust an upstream schedule before SIQS and
remain recorded separately.

| Held-out 16-start allocation | Added splits | Mean wall / CPU on 40 universal misses |
| --- | ---: | ---: |
| Ordinary Suyama | 1 | 0.062 / 0.333 s |
| JKL Edwards mapped | 1 | 0.061 / 0.335 s |
| Independent JKL Hessian | 2 | 0.072 / 0.402 s |
| Suyama-11 quotient | 1 | 0.074 / 0.372 s |
| 10 mapped Edwards and 6 Hessian | 2 | 0.068 / 0.358 s |

Both mixed outcomes come from the six
Hessian starts and agree with the complete
constituent runs. The single pure Edwards
split occurs outside the mixed allocation.
The ordinary wave finds a separate factor.
Independent Hessian has five observed added
splits across the two 56- and 44-target
panels. The additional ordinary wave has one.
The small discordant counts leave the family
ranking uncertain.

All 15 complete Factor calls finish. The
seven detected arm outcomes reproduce four
distinct added targets, each avoiding the
original SIQS job. The two Hessian controls
sum to 12.511 s. Appending pure Hessian
takes 1.036 s across those two parents.
The mixed wave takes 1.027 s on the same two.
Shared-miss replays preserve the original
SIQS job and seed.

See `direct-cubic-after32-families-fresh-r1`
and `direct-cubic-after32-families-fresh-whole-r1`.
The stages charge 126.597/371.420 and
51.249/378.891 wall/child CPU seconds.

A separate feasibility replay verifies lazy
Hessian setup after the settled 32-start
ordinary wave. It reuses the native plan and
team for the 16 translated charts. Both one-
and two-owner runs recover all five exact
Hessian divisors at the same ranks and stages.
All 42 calls settle. Across the 16 shared
misses, both strategies charge 164,992 actions.
Reopening the owner uses 0.170 s wall and
1.002 s CPU on average. Reuse uses 0.164 s
wall and 0.996 s CPU. The result admits the
retained-owner design for an explicit trial
with checkpoint validation.

See `direct-cubic-hessian-owner-reuse-r1`
for the 8.034/41.456 wall/child CPU seconds
and 14 clear thermal observations.

###### Packaged Hessian follow-up after the 32-start wave

The explicit direct route in `ca62ad1a` retains
one native owner for its 32 Suyama curves and
16 independently generated Hessian charts.
Each chart is prepared only after the ordinary
miss. The catalogue generator reproduces the
27 rational charts and verifies non-torsion
at good reduction. A fresh-process checkpoint
replay stops after three prepared charts and
maps exactly thirteen on resume. The saved
native search resumes at the first unpaid
ordinal. The committed suite runs 2,259 tests
with 41 skips, imports all 329 benchmark
modules and passes lint. The 30 native images
match the earlier checked inventory.

Eight selected parents replay with the 32-start
control and the public Hessian option. All 16
calls reconstruct. The option finishes all
eight parents and recovers all five observed
Hessian factors with the same ranks and stages.
Four of the five hit controls finish in both
arms. Their whole wall goes from 22.462 s to
1.874 s. The remaining control exhausts its
schedule at 6.193 s. The option finishes that
parent in 0.523 s with a 58-digit SIQS job in
place of the original 78-digit job.
The shared misses preserve their seeded
first SIQS jobs. The extra wave adds 0.113 s
to observed target ECM wall across those two
misses. The early Suyama split exercises the
lazy chart gate at its original rank.

See `qa-direct-cubic-hessian-ca62ad1a-r1`,
`direct-cubic-hessian-portfolio-resume-r1`
and `direct-cubic-hessian-packaged-r1`.
They charge 365.707/525.139, 1.831/6.044
and 60.800/461.161 wall/child CPU seconds.
All 36 replay thermal observations are clear.

On one fixed 33-byte miss, the two-wave
owner's active lane stacks include 34.2%
ordinary PRAC, 20.2% translated PRAC, and
45.0% wide continuation. Packed products
are present in 24.8% of active frames, and
RNS transforms in 11.1%. These are inclusive
paths. Both arms hold about 8.94 MB beneath
native continuation and release that storage
at close. The chart wave adds 508 bytes to
the observed native retention. The PyPy
ready-to-retained growth is 29.1 KB in the
control and 58.3 KB with the charts. Much of
the additional Python change is in interpreter
reference arrays and small integer tuples.

Sampling adds 2.0% and 6.2% CPU against
its clean fixed work. Short allocation-logging
cells add about 42% CPU. The 22.528/96.981
wall/child CPU seconds in
`direct-cubic-hessian-profile-r1` include all
clean and diagnostic repetitions, with 16
clear thermal checks. The clean and complete
replays price the option separately.

###### Packaged Hessian route against matched-quota GMP-ECM

All 44 distinct 78–79-digit targets from the later natural
post-32 cohort replay the complete ECM allowance at the
direct SIQS handoff. Each target exhausted the native
paired prefix and 32 Suyama starts on admission to that
cohort. The committed Hessian route and pinned GMP-ECM
7.0.7 share the same Suyama starts and nominal bounds
through that prefix. Factor then runs 16 independent
Hessian starts. GMP-ECM takes the already frozen Suyama
starts 33–48. Both arms have eight workers and choose
their own stage-two continuation geometry.

| Direct ECM policy on 44 targets | Splits | Target ECM wall / CPU | Mean wall / CPU on 42 shared misses |
| --- | ---: | ---: | ---: |
| Packaged Factor with Hessian | 2 | 13.659 / 76.078 s | 0.312 / 1.742 s |
| GMP-ECM with Suyama | 0 | 22.451 / 133.092 s | 0.510 / 3.031 s |

Both Factor splits return a 21-digit divisor from a
79-digit cofactor, at Hessian ranks two in stage two
and four in stage one. On shared misses the paired
mean GMP-ECM minus Factor difference is 198 ms wall
and 1,289 ms CPU. Descriptive paired bootstrap 95%
intervals are 183–210 and 1,192–1,368 ms, respectively.
This comparison conditions on exhausting the native
prefix and Suyama wave. It measures these two allocation
policies and leaves general reference coverage and
population completion rates open.

The complete Factor fixture exchanges only the
direct ECM search on the observed child. Both changed
parents and one seeded shared miss at each width replay
under both arms. All eight calls complete and reconstruct.
Each result pair agrees on the prime factorization.

| Selected full replays | Factor with Hessian wall / CPU | GMP-ECM at the direct handoff wall / CPU |
| --- | ---: | ---: |
| Two added splits | 0.978 / 3.770 s | 12.084 / 98.293 s |
| Two shared misses | 10.235 / 85.470 s | 10.509 / 87.635 s |

The added splits avoid two 79-digit SIQS jobs. One
parent finishes without SIQS and the other uses a
59-digit SIQS job. The two shared misses keep their
first SIQS job, recipe and seed. The whole replay
selects both changed outcomes and prices their actual
downstream consequences.

See `direct-cubic-hessian-reference-r1` and
`direct-cubic-hessian-reference-whole-r1`, with controller
charges of 38.205/211.082 and 35.165/276.383 wall/child
CPU seconds. All 38 thermal queries report clear status.

###### Short Hessian coefficients at the direct handoff

An isolated build from `9834ceed` rescales the same
independent chart by a unit so that 26 of 27 catalogue
rows can use signed one-word products over a fixed
dyadic denominator. The other row uses ordinary
products. The original seven denominator guards keep
their order and return the same nonunit outcomes.
An affine check verifies 410 projective comparisons,
and the native arithmetic suite passes under UBSan
with full and short PRAC products at four, five and
six limbs, including coefficient magnitudes of 2^63.

The four-arm 32-plus-16-curve pilot preserves all five
known split divisors, ranks and stages. On the 32 miss
replays, both fixed-representation comparisons match
packet bytes and polynomial work. Rescaling changes
polynomial work relative to the original chart and
keeps all outer actions fixed. With the same scaled
packet and native image, mean Hessian-wave CPU falls
from 366.0 to 355.0 ms when short products are enabled.
Whole ECM CPU falls from 975.0 to 959.9 ms in that
pair, versus 978.2 ms in the committed-image control.

A separate panel uses 24 disjoint prior natural
misses, including three that use the 32-byte image.
It holds bounds, starts, geometry and eight workers
fixed. The table gives candidate minus committed paired
mean and descriptive 95% bootstrap intervals in ms.

| Scope | Mean wall change [interval] | Mean CPU change [interval] |
| --- | ---: | ---: |
| Hessian wave | −3.3 [−6.0, −1.5] | −16.2 [−22.2, −11.2] |
| Both waves including owner costs | +7.9 [−7.8, +35.1] | −10.1 [−19.5, +0.6] |

All confirmation misses charge 164,992 actions.
The Hessian CPU saving appears on all 24 inputs.
The complete two-wave intervals still include
equal cost. Two split witnesses and one shared
miss replay through actual Factor using the
isolated coefficient image at the target wave.
All six calls complete, preserve the exact split
or miss, reproduce the same native SIQS jobs and
reconstruct to the same prime factorization.
The target ECM totals are 2.407 and 2.382 CPU s
and 0.402 and 0.410 wall s. Whole wall is 5.513
and 5.477 s, conditional on these three selections.

The short path stays experimental at this handoff.
See `direct-cubic-hessian-short-coefficients-r1`,
`-confirm-r1` and `-whole-r1`. Controller charges
are 36.982/151.421, 10.340/50.512 and 12.177/85.493
wall/child CPU seconds. All 118 thermal queries
report clear status.

###### Worker count and opening batches for the Hessian follow-up

The current two-wave package replays the same
32 Suyama and 16 Hessian assignments at 32K/3M.
The pilot uses 18 misses, all five Hessian
splits and four earlier Suyama hits. Four, six,
seven, eight and ten workers run the same orders.
Two-worker controls cover one miss per image
width. Eight workers run twice per input. A
separate eight-worker arm opens the chart wave
with four records and then submits the remaining
12 in the same owner, resulting in batches of
four, eight and four. All 191 calls settle.

| Schedule | Median paired miss wall ratio | Median paired miss CPU ratio |
| --- | ---: | ---: |
| Four workers | 1.226 | 0.772 |
| Six workers | 1.270 | 0.873 |
| Seven workers | 1.170 | 0.937 |
| Ten workers | 1.059 | 1.030 |
| Eight workers, four charts first | 1.047 | 0.957 |

Ratios use the geometric mean of the two
installed eight-worker controls per input.
Every miss preserves its 164,992 actions and
per-wave polynomial work. Hits preserve exact
divisors, stages and ordered ranks. Four
charts first cuts speculative actions on the
five Hessian hits from 87,902 to 20,622 in
aggregate. The Suyama split guards never
prepare chart records.

The two eight-worker schedules then replay 24
disjoint natural misses. The four-chart opening
raises mean two-wave wall by 7.5 ms (paired
descriptive 95% interval 6.0–9.1 ms) and saves
41.0 ms CPU (38.4–43.7 ms). The direction
holds on all 24 misses for both endpoints.
The change is concentrated in the chart wave.

All five Hessian splits and one seeded 78-digit
miss reproduce through twelve complete Factor
calls. Terminal factorizations and first native
SIQS jobs agree. On the five selected splits,
whole wall is 2.272 versus 2.182 s, with target
ECM wall of 0.712 versus 0.663 s. The one shared
miss uses 5.533 versus 5.594 s whole and 0.162
versus 0.178 s in the two measured ECM waves.
The uniform eight-worker schedule retains its
latency lead on the miss cohort. The four-chart
opening remains experimental.

See `direct-cubic-hessian-workers-r1`,
`-confirm-r1` and `-whole-r1`. The controllers
charge 33.805/164.368, 8.706/46.477 and
17.735/112.538 wall/child CPU seconds.
All 54 thermal checks report clear status.

###### Taking a tentative factor into account within a grant

An isolated cubic-image scheduler at `e080f440`
lets a worker that finds a factor stop later
lanes within the current grant. Earlier lanes
keep running and the coordinator alone settles
the first contiguous result. Granted work is
drained and charged. A controlled pthread
fixture verifies that an earlier factor wins
even after a later one has stopped its suffix.
It also checks an earlier miss, an external
stop, a later allocation failure and team
reuse. Native arithmetic passes under UBSan.
A real chart checkpoint resumes after eight
settled charts and reproduces the stage-two
factor at rank eleven with identical incurred
work in both images.

The installed image and the modified image
with the switch off and on settle 47 matched
triples. All accepted arithmetic, ranks and
divisors agree. The ten shared miss inputs have
zero discarded work and similar CPU in the
installed and enabled images. The table sums
per-input medians on the five known Hessian
hits and the four known Suyama hits.

| Hit cohort | Changed image, stop off wall / CPU | Same image, stop on wall / CPU |
| --- | ---: | ---: |
| Suyama | 0.310 / 1.859 s | 0.305 / 1.848 s |
| Hessian | 0.691 / 4.143 s | 0.682 / 4.102 s |

On the stage-one Hessian hit, median discarded
actions fall from 12,288 to 8,209. All eight
stage-two hit medians keep their outer action
counts. The finer discarded polynomial work
counter falls by 5.6% on Suyama hits and 2.6%
on Hessian hits. Most speculative work remains.

All fourteen whole Factor calls complete with
matching factorizations and first native SIQS
jobs. On the five Hessian-hit parents, target
ECM wall/CPU is 0.688/4.068 versus 0.690/4.052 s
and whole wall is 2.182 versus 2.191 s. The
shared 78-digit miss keeps its first SIQS job
and the early Suyama guard keeps its rank. The
observed savings stay scoped to discarded work
and the scheduler remains experimental.

The first ordering fixture used a stage-one
bound below the wheel and stopped before
measurement. The corrected fixture uses the
same native builds. See `tentative-factor-suffix-r1`,
`-r2` and `-whole-r1`, charging 9.138/7.706,
27.442/126.654 and 18.529/114.848 wall/child CPU
seconds with 108 clear thermal checks.

###### Eight, sixteen and twenty-four Hessian charts before SIQS

The comparison keeps the 140 paired prefix and
32 ordinary cubic starts fixed. All Hessian
arms use eight workers and 32K/3M. The 8-chart
arm takes the first eight of the existing
16-chart draw. The 24-chart arm appends eight
distinct entries sampled from the remaining
eleven. Each longer packet preserves the
shorter packet byte for byte. All comparisons
use the exact same child and seed within pairs.

| Post-Suyama cohort | 8 charts | 16 charts | 24 charts |
| --- | ---: | ---: | ---: |
| Two earlier natural panels, 100 misses | 4 splits | 5 splits | 6 splits |
| Separate archived natural panel, 120 misses | 1 split | 6 splits | 10 splits |

The separate panel starts with all 130 archived
direct admissions. Ten split in the first 32
ordinary starts and never open charts. On the
110 shared misses, average retained Hessian
wall/CPU is 31.1/193.0, 62.2/387.2 and
93.2/581.1 ms for the three quotas. The 24-minus-16
paired mean difference is 31.0 ms wall and
193.8 ms CPU. Descriptive 95% bootstrap intervals
are 30.3–31.8 and 189.5–199.1 ms respectively.
Extra charts preserve every successful prefix.

Every changed endpoint in both datasets runs
through complete Factor under the two affected
quotas. One seeded shared miss tests all three.
All 25 calls finish and reconstruct, preserving
the first native SIQS job on common misses.

| Selected changed outcomes | Shorter whole wall / CPU | Longer whole wall / CPU |
| --- | ---: | ---: |
| Six splits at ranks 9–16 | 34.326 / 290.628 s | 2.690 / 11.518 s |
| Five splits at ranks 17–24 | 27.565 / 224.170 s | 2.183 / 10.165 s |

The four extra holdout splits alone save 21.151 s
whole wall in their paired replays. The 110 holdout
misses spend 3.408 s additional target ECM wall
in aggregate with the 24-chart quota. These are
separate measurements of the avoided jobs and the
cost on misses. The selected whole replays price
their demonstrated outcomes. Whole-population
completion rates and elapsed gains remain open.

See `direct-hessian-quota-r1`, `-whole-r1`,
`-holdout-r1` and `-holdout-whole-r1`. The
controllers charge 34.299/188.599, 29.082/233.923,
39.009/221.972 and 59.576/452.339 wall/child CPU
seconds, with 158 clear thermal observations.

The explicit 24-chart option at `f6d29605` passes
the committed-only 2,260-test suite with 41 optional
skips, lint and 329 benchmark imports. It reuses
the same 30 native images. Native interruption
tests cover chart setup and active suffix resume
under both 16- and 24-chart checkpoint identities.

Eight ordinary package calls reproduce all five
added 24-chart splits, a 16-chart contrast, and the
seeded universal miss under both quotas. All eight
finish and reconstruct. The five successful
24-chart calls total 2.147 s wall. A separate fresh
process resumes after three paid chart records,
prepares 21 more and recovers the rank-18 factor.
The resume verifier checks both saved and new job
records. The original verifier expected only one
record and rejected the completed replay. The
corrected verifier uses the same paid evidence.

See `qa-direct-cubic-hessian-f6d29605-r1` and
`direct-hessian-24-packaged-r1/r2`. The committed
checks charge 356.656/514.856 wall/child CPU s.
Whole package and resume calls charge
21.873/154.877 s, with 20 clear thermal readings.

A fixed 33-byte miss profiles both package quotas.
Every observed and clean call settles its exact
164,992 or 192,496 outer actions and independently
checked polynomial work. Among active lane frames,
translated PRAC rises from 1,019/4,848 to 1,493/4,795,
while polynomial continuation accounts for
2,105/4,848 and 2,027/4,795. Packed multiplication is
present in about one quarter of active frames in
each arm. Sample shares are inclusive.

The retained native continuation is 8,944,445 B
in both arms, including 3,034,286 B under product
trees and 986,752 B in reusable buffers. Both
release on close. Reachable PyPy heap grows by
58.3 and 62.2 KB from ready to retained. Foreign
cdata drops from 41 to 22 records on close at
the longer quota. Sampling adds 3.2% and 10.5% CPU,
while four-repeat heap logging adds 46.9% and 43.3%.
Clean costs and diagnostic costs are separate.
See `direct-hessian-24-profile-r1`, charging
26.011/118.635 wall/child CPU s and 16 clear
thermal readings.

###### Packaged 24-chart Hessian allowance against 56 GMP-ECM starts

Committed-only `f6d29605` and GMP-ECM 7.0.7
use the same 140 paired-prefix assignments and
initial 32 cubic Suyama starts at the same nominal
bounds. Factor then takes 24 independent Hessian
charts. GMP-ECM takes 24 further frozen Suyama
starts. These extend its earlier 48-start stream
on the repeated targets. Each engine selects its
own continuation and uses eight workers. The
scope conditions on actual handoffs whose native
prefix and 32 starts exhausted.

| Post-Suyama cohort | Factor splits | GMP-ECM splits | Shared splits | Mean ECM wall / CPU on shared misses |
| --- | ---: | ---: | ---: | ---: |
| 44 previous matched targets | 3 | 1 | 0 | 0.364 / 2.028 s Factor, 0.585 / 3.484 s GMP-ECM |
| 120 disjoint natural targets | 10 | 10 | 7 | 0.386 / 2.210 s Factor, 0.598 / 3.689 s GMP-ECM |
| 164 combined | 13 | 11 | 7 | 0.380 / 2.161 s Factor, 0.594 / 3.633 s GMP-ECM |

All matched searches settle. The shared hits yield
the same exact divisors. For the 147 shared misses,
Factor minus GMP-ECM paired mean changes are
−215 ms wall (descriptive 95% interval −224 to
−205 ms) and −1,472 ms CPU (−1,534 to −1,406 ms).
The 120-target independent comparison shows complementary
yield at equal curve quota.

All eleven GMP-ECM winners are in the additional
Suyama assignments, outside the shared 32. A native
single-curve replay at the same nominal bounds
recovers all eleven exact divisors at the same stages.
An independent integer ladder agrees with the reference
stage-one coordinate on all ten stage-two successes.
The reference-only splits in this panel are available
from additional curve assignments in either engine.

All ten result contrasts and two seeded shared misses
replay in Factor. Only the targeted ECM search is
swapped in the reference arm. All 24 calls complete
with identical factorizations within pairs.

| Selected full replays | Factor with 24 Hessian charts | GMP-ECM at the direct handoff |
| --- | ---: | ---: |
| Six Factor-only splits, wall / CPU | 2.836 / 12.187 s | 35.615 / 298.218 s |
| Four GMP-ECM-only splits, wall / CPU | 21.855 / 184.284 s | 2.927 / 15.026 s |
| Two shared misses, wall / CPU | 15.415 / 122.213 s | 15.416 / 123.276 s |

The winning policy avoids the original 78- or
79-digit SIQS job on each contrasting pair. The
shared misses reach the same SIQS recipe and seed.
Their target ECM wall sums are 0.777 and 1.163 s.
The selected whole comparison prices realized different
outcomes and the two common controls.

See `direct-hessian-24-reference-r1`, `-witness-r1`
and `-whole-r1`. Controller charges are
168.430/952.208, 1.777/1.685 and 98.221/758.980
wall/child CPU seconds, with 142 clear thermal
observations.

###### Complementary Suyama starts after the 24-chart wave

An isolated retained-owner fixture appends the
frozen ordinary suffix only after 32 Suyama and
24 Hessian starts have exhausted. On the four
reference-only witnesses, 8, 16 and 24 extra
starts recover one, three and four exact
divisors. Twelve sampled common misses charge
mean elapsed of 27.7, 55.8 and 84.0 ms for the
three suffix lengths. Mean CPU is 177.4, 359.1
and 541.3 ms. All curve starts are the same
ordered prefix of the reference-only suffix.

A full Factor replay appends 24 starts on the same
owner at the detected child. All ten calls
complete and reconstruct. On the four selected
splits, the additional suffix reduces total whole
wall/CPU from 20.856/169.769 s to 2.261/10.142 s.
All four avoid the original native SIQS job.
The seeded common miss retains its first SIQS
job and spends 0.360 versus 0.428 s in target ECM,
with separate whole-call variation. These are
witness and cost checks on selected inputs. The
additional wave remains an experimental allocation.

See `direct-hessian-24-suyama-suffix-feasibility-r1`
and `-whole-r1`. The controllers charge
6.745/37.714 and 39.310/290.058 wall/child CPU
seconds, with 32 clear thermal readings.

###### Fresh Suyama suffix after the 24-chart wave

A new uniform draw of 3,072 80-digit parents runs to its
first native SIQS relation boundary under the checked
`f6d29605` image. Of these, 16 are prime, 1,035 complete
during preprocessing, 1,692 reach other SIQS widths and 21
are censored before the boundary. The installed direct
policy reaches 308 children at 78 or 79 digits and splits
224. Its 84 misses split evenly by width. Each miss
receives three ordered prefixes of the same ordinary
Suyama suffix in the retained native ECM owner. Every
suffix settles. The prior 256-parent pilot contributes
seven admissions, all misses.

| Extra Suyama starts | New splits out of 84 | Mean added wall / CPU on 78 common misses | Estimated mean wall saving per admission, 95% interval |
| ---: | ---: | ---: | ---: |
| 8 | 2 | 27.0 / 170.0 ms | 99 ms (−27 to 300) |
| 16 | 3 | 53.9 / 339.3 ms | 141 ms (−54 to 389) |
| 24 | 6 | 83.7 / 512.1 ms | 297 ms (36 to 622) |

The six exact divisors span 20–24 digits. Five split in
stage two and one in stage one. All six changed outcomes
and two seeded shared misses run through full Factor.
Every call completes and reconstructs. On the six split
cases, the smallest winning quota for each input avoids
the original SIQS job and reduces aggregate whole-call
wall/CPU from 35.145/293.536 to 3.733/17.071 s. Both
controls retain the original first SIQS recipe and seed.

The conditional estimate charges measured suffix costs
on all 84 admissions and credits measured changes outside
the target ECM call on each changed outcome. The paired
bootstrap resamples the 84 handoffs. The 24-start CPU
saving estimate is 2.818 s per admission (95% interval
0.537 to 5.578 s). The added 24-versus-16 wall saving
is still uncertain, at 155 ms per admission (−28 to
386 ms). Whole-call measurements are concentrated on
the changed endpoints. A direct whole-call comparison on
an independent cohort and resumable integration remain
open for the 24-start option.

See `direct-hessian-24-suyama-suffix-fresh-r1-pilot`,
`-main` and `direct-hessian-24-suyama-suffix-fresh-whole-r1`.
The controllers charge 21.872/64.512, 260.887/829.495
and 61.814/475.700 wall/child CPU seconds, respectively.
All 224 thermal readings are clear.

###### Installed Suyama suffix and native SIQS resume

The explicit 24-start Suyama allocation in `750b3629`
reproduces all six retained exact splits and the native
SIQS routes of two seeded shared misses. All ten
uninterrupted calls complete and reconstruct. The
same curve bound, stage-two geometry and native owner
serve all three cubic waves.

In a separate process, an interrupted Factor job
resumes after eight paid Suyama curves and publishes
the same stage-one divisor at rank 16. The ordinary
opening and chart waves remain paid. The resumed
Factor call completes with the uninterrupted native
SIQS descendant, recipe, worker count, image and seed.
The resume restores optional ECM admission on newly
entered descendants and preserves existing paid SIQS
seeds. The 12 package calls charge 26.289 wall and
174.173 child CPU seconds, with 24 clear thermal
observations and 263,159,808 B peak child RSS.

The full committed-only verification at `4892d386`
passes 2,261 tests with 41 skips, including the native
resume and seed regression. Lint, 329 benchmark imports
and identity checks on 30 retained libraries pass.
The controller charges 361.735 wall and 523.763 child
CPU seconds. The package replay checks known endpoints
before the independent comparison.

See `direct-hessian-suyama-packaged-r3` and
`qa-direct-cubic-hessian-4892d386-r1`.

###### Fresh complete Factor comparison of the installed Suyama suffix

A new uniform draw of 2,560 80-digit parents reaches
11 primes, 835 early completions, 1,443 other SIQS
widths, 255 direct 78–79-digit handoffs and 16 bounded
stops before any relation boundary. The current
24-chart policy splits 194 of the 255 direct children.
The frozen rule takes 60 of the 61 remaining children
without observing the additional Suyama results.

Both allocations run through full Factor from each
original parent in separate fresh processes, with
alternating order and the same seed and finite grant.
The checked executable is `750b3629`. The 60 eligible
pairs contain 33 children at 78 digits and 27 at 79
digits. Four route controls cover a prefix split, a
prime, an early completion and a different SIQS
width. All 128 calls complete and reconstruct.

A later configuration audit found a difference
outside the compared ECM handoff. The suffix helper
replaced an already normalized configuration, which
fixed the surrounding ECM tiers to 32 starts at
2,000/147,396 and cleared automatic SIQS selection.
The 24-chart control retained automatic parent
settings. The recorded whole-call costs compare
those two complete configurations. The exact
handoff outcomes retain their measured 140/32/24
prefix and two new splits. A matched automatic
replay is needed to isolate the whole-call effect
of the added wave.

| Allocation | Additional splits | Complete conditional calls | Factor wall / CPU | Cold process wall |
| --- | ---: | ---: | ---: | ---: |
| 24 Hessian charts, automatic parent settings | 0 | 60/60 | 370.382 / 3,113.292 s | 380.365 s |
| 24 Hessian charts, 24 more Suyama starts, fixed parent settings | 2 | 60/60 | 359.632 / 3,030.182 s | 369.665 s |

The stage-two hit at added curve seven reduces its
whole Factor wall from 5.130 to 0.574 s. The stage-one
hit at added curve twelve reduces wall from 7.571 to
0.484 s. Both avoid the original native SIQS job.
The 58 shared misses preserve that job's recipe and
seed. Their added mean whole-call wall/CPU costs
are 15.4/308.5 ms.

The mean paired wall difference is 179 ms in favor
of the suffix configuration, with a 95% interval
of −39 to 494 ms under input resampling. The CPU
difference is 1.385 s (−0.443 to 4.174 s) and the
cold process wall difference is 178 ms (−42 to
477 ms). These historical differences include the
surrounding configuration change. The matched
automatic replay below isolates the added wave.

The census and paired controllers charge 215.459/632.454
and 757.258/6,174.074 wall/child CPU seconds, respectively.
Peak child RSS is 156,893,184 and 319,553,536 B. All 416
thermal readings are clear. See
`direct-hessian-suyama-whole-fresh-r1` for the census and
`direct-hessian-suyama-whole-fresh-r2` for the five
whole-call batches.

###### Matched automatic Factor replay of the Suyama suffix

Both arms construct their parent configurations with
automatic ECM and SIQS selection. The executable is
`750b3629`, whose production sources also pass the
full committed-only check at `4892d386`. The replay
retains exactly the 60 frozen handoffs and four route
controls from the preceding comparison. The two
experiments share inputs and use separate timing
receipts. All 128 calls complete and reconstruct.

| Matched allocation | Additional splits | Complete conditional calls | Factor wall / CPU | Cold process wall |
| --- | ---: | ---: | ---: | ---: |
| 24 Hessian charts | 0 | 60/60 | 376.092 / 3,039.849 s | 386.642 s |
| 24 Hessian charts, then 24 Suyama starts | 2 | 60/60 | 364.690 / 2,967.083 s | 375.213 s |

Curves seven and twelve preserve the two original
rank and stage outcomes. They bypass those target
SIQS jobs. Their combined whole wall is 12.856 s
under the baseline and 1.230 s with the suffix. The
58 shared misses preserve the target SIQS recipe and
seed. They add a mean of 3.9 ms elapsed and 487 ms
CPU per whole call.

The paired mean saving is 190 ms wall per eligible
handoff, with a 95% interval of −52 to 507 ms
under input resampling. Mean CPU saving is 1.213 s
(−0.750 to 4.060 s). The cold mean saving is 190 ms
(−51 to 504 ms). The two changed search outcomes
carry the aggregate saving. The overall speed
effect remains uncertain at this sample size.

The five controllers charge 769.036 wall and
6,038.455 child CPU seconds. Peak child RSS is
320,389,120 B, and all 256 thermal readings are
clear. See `direct-hessian-suyama-whole-fresh-r3`.

###### Equal 80-start allowances against GMP-ECM

A frozen sample of 80 first direct handoffs from the
2,560-parent census is disjoint from the earlier GMP-ECM
comparisons. Selection uses the actual 78–79-digit
relation boundary, with 36 targets at 78 digits and 44
at 79 digits. Both Factor arms use the same automatic
parent configuration. Each reached tier uses up to
eight native lanes or reference processes. The reference is pinned
GMP-ECM 7.0.7 and supplies only the measured handoff.

The first 140 starts use the same manifest and nominal
bounds, with each engine's continuation. The 80-start
tier keeps the same first 32 Suyama starts at 32K/3M.
Factor then tries 24 Hessian charts followed by 24 more
Suyama starts. GMP-ECM runs the same extra 24 Suyama
starts followed by 24 distinct ordinary starts. This
comparison varies chart coverage, continuation and
ownership while holding the numeric allowance fixed.

| Automatic parent recipe | ECM splits | Complete Factor | Whole wall / CPU | Mean ECM wall / CPU on 14 shared misses |
| --- | ---: | ---: | ---: | ---: |
| Factor native | 66/80 | 79/80 | 135.783 / 881.935 s | 0.456 / 2.567 s |
| GMP-ECM 7.0.7 at the handoff | 66/80 | 79/80 | 139.508 / 905.439 s | 0.723 / 4.571 s |

Sixty-four target splits return the same proper divisor
and two return different proper divisors before identical
complete results. Three native splits reach the 32K tier.
The hit on added Suyama curve 12 matches GMP-ECM
curve 44, with the same divisor in stage one. The
14 shared misses use the same first SIQS recipe and
seed. Both policies leave the same 70-digit descendant
unresolved on one parent, with no resource stop.

The paired mean whole-wall saving is 46.6 ms per parent
(95% interval 1.2 to 85.3 ms). Whole CPU saves
294 ms (47 to 525 ms). On shared misses, the ECM-only
wall saving is 267 ms (247 to 287 ms). The mean whole
wall interval on that subset spans zero after SIQS.
Cold wall totals are 148.725 versus 152.503 s.

A preceding fixed-parent run on the same identities
uses 32 ordinary starts at 2,000/147,396 in the
surrounding portfolio and clears automatic SIQS
selection. Its two arms share that configuration.
It repeats all 80 target outcomes and spends
131.542 versus 135.047 s in whole Factor. Its mean
whole-wall interval spans zero. Each recipe is a
separate comparison on the same parents.

The verified `4892d386` automatic comparison charges
304.579 wall and 1,813.923 child CPU seconds, with
306,036,736 B peak child RSS and 320 clear thermal
readings. See `direct-suyama-hessian-80-reference-whole-r3`
and its seven batch receipts. The fixed counterpart is
`direct-suyama-hessian-80-reference-whole-r1`.

###### Edwards after the completed 80-start handoff search

A sample from the 3,072-parent uniform census contains twelve
78-digit and twelve 79-digit targets. The draw uses observed
admission and paid exhaustion, with no Edwards outcomes
available at selection. The current `e415de1f` package
replays all 140 earlier ordinary starts and the 32 ordinary,
24 Hessian and 24 further ordinary starts at the direct handoff.
All 24 targets again exhaust the existing allowance.

Eight fresh EECM starts at 250K/50M with four workers yield
zero additional splits. The extra wave, including owner setup
and release, uses 9.089 s wall and 34.033 s CPU in total, or
0.379 s wall and 1.418 s CPU per admitted target. This is a
component screen on the remaining targets. There is no split
to replay through the complete portfolio. Keep the existing
handoff for this candidate. The controller charges 32.595 wall
and 130.379 child CPU seconds, with 128,155,648 B peak child
RSS and 48 clear thermal readings. See
`direct-edwards-after-80-starts-r1`.

###### 70-digit native SIQS after the direct ECM split

Both equal-quota schedules leave the same proper
70-digit composite after a shared early ECM split of
an even 80-digit parent. Automatic root SIQS selection
uses the signed input's oddness before preprocessing.
The explicit descendant route admits the 79-digit
child but lacks the 70-digit recipe at the next
split. The same remaining cofactor survives the
usual descendant ECM, with no resource stop.

An isolated route connects that boundary to the
existing ten-worker numeric SIQS recipe. It preserves
the first ECM divisor and reconstructs the full parent.
Calling native SIQS after the existing ECM schedule
completes in 1.612 wall and 9.599 CPU seconds.
Applying the configured zero ECM pretest cap before
the same seeded SIQS job completes in 0.911 wall and
6.593 CPU seconds. The current route stops unresolved
at 0.828 wall and 3.191 CPU seconds. Two separate
controls preserve native relation routes and factors.

This initial replay charges 18.052 wall and 118.075
child CPU seconds, with 14 clear thermal readings.
See `anchor70-after-direct-suyama-r2`.

Seven further 80-digit parents outside the reference
cohort have a composite 70-digit quotient after their
observed direct ECM split. Three originals are even and
four are odd. Both tests use the same seven parents
with alternating arm order and the same finite root
grant. The first ECM divisor and exact reconstruction
are preserved in every call.

| Descendant route | Complete parents | Whole wall / CPU | Matched current wall / CPU |
| --- | ---: | ---: | ---: |
| Immediate calibrated native SIQS | 7/7 | 7.635 / 52.070 s | 5.488 / 14.639 s |
| Existing ECM, then calibrated native SIQS | 7/7 | 4.901 / 16.633 s | 5.099 / 13.994 s |

Both current arms complete 6/7. Both new paths finish
the same additional parent, whose current route hits
its memory cap. The immediate recipe runs on all
seven and spends more on each of the six current
completions. The after-ECM recipe opens only on the
missed 70-digit cofactor. Six parents finish without
that added job. Keep the tested ECM schedule before
the new fallback when preparing an explicit option.
Its whole-call effects need wider confirmation.

The two matched controllers charge 16.323/69.644
and 13.471/33.810 wall/child CPU seconds with 56
clear thermal readings. See
`anchor70-after-direct-suyama-fresh-r1` and `-fresh-r2`.

###### Installed 70-digit descendant fallback

The explicit `-with-70-digit-fallback` allocation uses
the calibrated ten-worker numeric recipe after ECM
exhausts on an odd 70-digit descendant of an 80-digit
parent. This allocation has distinct paired and cubic
ECM checkpoint identities. The committed code at
`67d690b4` passes lint, 329 benchmark imports, digest
checks for 30 retained native libraries, and the full
2,263-test suite with 41 skips. The resume regression
interrupts just before native SIQS and verifies its
seed and exact factorization after resumption.

The installed replay preserves the exact early
divisor on eight prototype parents. It reproduces
both original recoveries and finishes 8/8 versus 6/8,
with the extra native job restricted to the two ECM
misses. Whole wall is 5.840 versus 5.812 s and CPU
is 25.226 versus 17.094 s, option and prior allocation.

A disjoint holdout contains 18 parents selected by the
70-digit composite quotient of an observed early ECM
split from the independent 3,072-parent census. There
are eleven even originals and seven odd originals.
Both arms use identical automatic parent selection,
alternating run order and a shared finite allowance.
All 36 calls reconstruct.

| Allocation | Complete parents | Native 70-digit jobs | Aggregate whole wall / CPU |
| --- | ---: | ---: | ---: |
| Prior Suyama suffix | 9/18 | 0 | 18.433 / 59.848 s |
| Suyama suffix with 70-digit fallback | 18/18 | 9 | 19.962 / 107.988 s |

The nine added jobs follow exhausted descendant ECM.
Five recoveries follow plan exhaustion in the prior
allocation on even parents. Four follow a memory
stop on odd parents. The nine shared completions
all finish without the extra native job, with
3.050 versus 3.028 wall seconds in aggregate.
The additional resource costs cover the completed
recoveries. This evidence measures the conditional
70-digit cohort of the explicit allocation.

Committed QA charges 370.265 wall and 587.096
child CPU seconds. The exact package replay and
disjoint holdout charge 14.273/44.695 and
44.401/173.260 wall/child CPU seconds, with
184,516,608 and 206,159,872 B peak child RSS.
All 104 replay and holdout thermal observations
are clear. See `anchor70-after-direct-suyama-packaged-r1`,
`anchor70-after-direct-suyama-confirm-r1-a`, and
`anchor70-after-direct-suyama-confirm-r2-b`.

###### Selective baby normalization in paired stage two

An isolated `4149ce7f` image skips affine X multiplications
for baby offsets that the paired prime wheel never reads.
Both arms retain all original Z denominators in the inversion
and recovery path. At wheel 210 this can skip 162 modular
multiplications per curve. At wheel 630 it can skip 486.
The candidate adds a divisibility check to the reverse pass.

Both native arithmetic fixtures pass UBSan. Three retained
misses per width repeat both native tiers three times,
with identical paid actions. Two stage-two guards per
width preserve the divisor and rank. On ordinary misses
the summed CPU at 2K/81K is 0.290 versus 0.310 s and at
10K/554K it is 4.718 versus 4.832 s. The corresponding
padded results are 0.315 versus 0.311 s and 4.567 versus
4.797 s, with wheel 630 in the deeper tier. The deeper
candidate has a per-input median CPU ratio of 1.018
in both width groups. Wall results vary across lanes
and launches. Keep the existing normalization for this
implementation. The controller charges 16.523 wall and
30.016 child CPU seconds. See `paired-baby-normalization-r1`.

###### Fixed addends and retained paired baby tables

Fresh CPU and heap captures use the checked `4149ce7f`
image on fixed ordinary and padded 10K/554K misses.
Ten repeated 100-curve batches preserve the paid actions
in clean, sampled and heap-observed runs. The observations
change CPU by less than 1% in these cells. Stage-one PRAC
appears on 408 of 932 ordinary and 1,713 of 2,781 padded
active curve samples. Differential addition appears on
133 and 120. Disassembly attributes most of those stacks
to the recurring giant step. Eight samples at each width
land on the two fixed-addend sum and difference calls.
These are counts in one sampling window per width.

The ordinary team and paired plan retain 560 and 175 KiB.
The padded wheel-630 team retains those amounts plus
640 KiB in eight expanded baby tables. Tagged GMP
reallocations add 2,224 bytes at each width. The tagged
native allocations release on owner close. PyPy reachability
grows by about 0.25 MB during the first exercise of each
image, with library and interpreter state still reachable
after the native owner closes.

An isolated prepared-addend kernel computes the fixed
point's X+Z and X-Z once per curve for both recurrences.
At each width, 720 exact coordinate tuples and an aliased
destination check pass under UBSan. The matched tier
replay preserves paid miss work and four stage-two split
ranks. The deeper ordinary candidate has a per-input
median CPU ratio of 0.985, and the padded ratio is 1.010.

Seven independent ordinary-width parents then run from
the public allocation with the checked paired image
substituted only at the first late target. All 14 calls
complete and match final factors, ECM ranks and SIQS
visit identities. The two arms use the same cubic tail
and native SIQS images.

| Image | Whole Factor wall | Whole CPU | 10K tier wall / CPU |
| --- | ---: | ---: | ---: |
| Current | 9.171 s | 68.730 s | 0.636 / 2.996 s |
| Prepared addend | 9.086 s | 68.461 s | 0.636 / 3.007 s |

The 10K tier CPU benefit from retained isolated batches
does not reproduce inside the seven whole calls. The
observed whole-call difference occurs outside that tier.
The current recurrence remains selected.

A separate storage prototype replaces the inline and
expanded baby tables with one growable table per lane.
It allocates before dispatch of the first paired plan,
keeps capacity across smaller plans and skips allocation
for direct-only plans.
Both UBSan fixtures and all matched miss work and split
ranks pass. On the fixed padded heap replay, team and
baby storage together decrease from 1,200 to 912 KiB.
Both layouts release the entire measured native ownership
on close. The wider retained comparison costs 4.606 versus
4.723 CPU seconds on ordinary misses and 4.451 versus
4.569 on padded misses. The smaller buffer layout stays
isolated. See `paired-stage2-current-profile-r1`,
`paired-fixed-addend-r1`, `paired-fixed-addend-factor-r1`
and `paired-single-baby-buffer-r1`.

###### Canonical four-limb products in the current paired prefix

The earlier four-limb ARM64 product is replayed with the
current 10K/554K bounds and wheel 210 on ordinary-width
cofactors. The integrated Montgomery product and final
canonical reduction preserve the existing residue domain.
The raw-word GMP oracle checks 1,440 input tuples per
image under UBSan, with products, both alias directions
and squares across the four-limb headroom boundary.
Stage-two replay preserves all four guard splits and all
paid miss work across ordinary and padded images.

On three ordinary retained misses, three repeats per
parent reduce CPU from 4.700 to 3.968 s at 10K/554K,
with a median per-parent ratio of 0.846. Middle-tier CPU
drops from 0.290 to 0.261 s. Padded controls continue to
use the existing padded kernel. Their deeper CPU ratio
has a median of 1.007.

Ten ordinary parents from a separate uniform-input draw
replay six misses and four final-tier hits through the
public 32K policy. The timed probe substitutes the
canonical image on the first late target's paired prefix.
Every call completes and matches its ordered settlement
and exact factorization. All six first-target SIQS jobs
match. One parent takes different later SIQS routes.

| Paired image | 10K tier wall / CPU | First-target ECM CPU | Whole Factor wall / CPU |
| --- | ---: | ---: | ---: |
| Current | 0.764 / 3.550 s | 5.472 s | 16.578 / 130.819 s |
| Canonical four-limb | 0.662 / 3.006 s | 4.882 s | 16.528 / 130.219 s |

The paired mean tier CPU saving is 54.4 ms per parent
with a within-panel interval of 49.1–59.9 ms. Tier wall
saves 10.2 ms per parent with an interval of 9.0–11.8 ms.
Whole-call wall saves 5.0 ms per parent with an interval
of −5.7 to 17.1 ms. The sample enriches cases that reach
the 10K tier, and the whole-call difference remains
inconclusive at this scope.

A fresh fixed-work profile shows control and candidate
clean CPU of 5.135 and 4.319 s over ten retained batches.
Generic product and reduction functions appear on 203
and two sampled lane stacks. Active and waiting shares
vary across the two captures. The control and candidate
retain the same tagged native team, plan and GMP bytes,
which release on close. See `paired-canonical-current-r1`,
`paired-canonical-current-factor-r1` and
`paired-canonical-current-profile-r1`.

The explicit packaged mode passes the raw GMP oracle, 30
targeted tests, lint, 328 runner imports and ten exact
public replays. The full suite runs 2,199 tests with 41
optional skips and one QS worker-retirement timeout. The same
timeout appears on an earlier committed source. The isolated
test then passes three times on each of the old and new
checkouts.

On six further ordinary misses, the packaged wheel-210
image uses 5.222 rather than 6.323 CPU seconds over
two repeats per parent with the same paid work. Four
stage-result controls keep the same factor, rank and
accepted actions. Wheel 630 uses 4.834 CPU seconds on the
same misses. On all 69 ordinary final-tier admissions
from the separate 640-parent draw, both wheels find the
same 18 divisors at the same ranks and stages. The
remaining 51 targets exhaust both. Aggregate 10K CPU
is 25.725 s at wheel 210 and 23.766 s at wheel 630,
with wall 5.500 s and 5.089 s, respectively. Fixed B2
holds all nominal primes. The wheel changes pairing
and the small reflected window beyond B2. The packaged
whole mode uses wheel 210 at ordinary width. See
`paired-canonical-wheel-price-r1` and
`paired-canonical-wheel-census-r1`.

###### Fused paired term accumulation in the canonical prefix

On the packaged ARM64 canonical wheel-210 tier at 10K/554K,
the first prototype pairs the two relaxed PRAC squares. A
second prototype produces both canonical point-formula squares
with register-resident reductions. Both preserve the six
100-curve misses and the early and late stage-two guards.
The relaxed pair uses 7.800 versus 7.815 CPU seconds and 1.705
versus 1.665 wall seconds. The canonical pair uses 7.886
versus 7.804 CPU seconds. Its 14,400 canonical square outputs
match the independent GMP oracle, including borrow and full
headroom cases. Both square-pair variants stay isolated.

A separate candidate fuses a normalized stage-two difference
with the running Montgomery product. The leaf stores the same
canonical recovery term and uses its registers directly for
multiplication. The final correction occurs before the product
is stored. An independent GMP test checks 12,000 tuples against
both saved outputs under UBSan. The native arithmetic fixture
also passes. All six pilot misses use less tier CPU with the
same numerical work. Aggregate CPU is 8.060 versus 7.732 s.
Both stage-two guards keep their exact divisor, stage and rank.

On the 61 remaining admissions of the separate wheel cohort,
the same 16 stage-two splits retain their divisors and ranks.
All 45 common 100-curve misses pay identical actions. Mean
paired CPU ratio is 0.963 (95% bootstrap interval 0.949–0.972)
and wall is 0.966 (0.947–0.981). Aggregate miss CPU is 19.999
versus 19.216 s and aggregate wall is 4.126 versus 3.970 s.
The CPU interval lies below one at each of the three widths.

Six parents, one tier hit and one tier miss per width, replay
through the public compact-cursor portfolio. All twelve calls
complete with identical factorizations and SIQS job lists.
All three paired tiers at the first target share one checked
build per arm. The downstream compact cubic image is the
same. The stock and fused 10K tier spends 1.934 versus
1.871 CPU s and 0.424 versus 0.412 elapsed s. Whole Factor wall
is 7.935 versus 7.937 s, with a paired interval of −9.2 to
12.9 ms per parent. The confirmed tier improvement supports
testing combinations. Keep the installed portfolio selection.

The two square-pair stages charge 9.420/21.220 and 10.432/21.997
seconds of controller wall/child CPU. The term pilot and
confirmation charge 10.369/22.005 and 15.687/50.426 s.
The initial public runner stops at the paired-prefix build
identity check at 1.761/1.996 s and settles no pair. The
corrected all-tier binding charges 23.932/130.282 s. All 168
thermal queries are clear. See `prac-square-pair4-prefix-r1`,
`prac-square-pair4-prefix-canonical-r1`, `paired-term-arm64-r1`,
`paired-term-arm64-confirm-r1` and `paired-term-arm64-factor-r1/r2`.

A fixed 245-bit miss repeats 16 complete tier runs per
observation. Clean CPU is 6.885 versus 6.561 s. Sampled CPU is
6.856 versus 6.802 s and allocation-observed CPU is 6.833
versus 6.583 s. The sampler adds about 13–19% elapsed time.
The explicit subtraction appears on 263 versus 31 lane
samples and the fused leaf appears on 585 candidate samples.
The shared first Montgomery row also occurs under the new
call site. Stack offsets place the hot leaf samples within
the carry and multiply rows. Both compute profiles still
show about 2,100 lane samples under packed PRAC.

Both owners retain 754,864 tagged native bytes, including
team, plan and live GMP storage. All tagged native ownership
releases on close. The PyPy reachable increase is about
0.315 MB in both images, primarily interpreter state that
remains reachable after close. The CFFI CData count falls
from 35 to 22 on close in both images. The diagnostic charges
15.252 wall and 46.601 child CPU seconds, with 12 clear
thermal queries. See `paired-term-arm64-profile-r1`.

###### Wheel 630 with fused paired term accumulation

A matched four-arm comparison combines the checked canonical
and fused images with wheels 210 and 630. The six-input
feasibility panel and all 106 held-out ordinary-width admissions
hold the 100-start stream, 10K/554K bounds and eight workers.
All four arms recover the same 47 held-out divisors at the
same stages and ranks. In each fixed wheel, the kernel change
preserves accepted numerical work. The two wheel geometries
request the same nominal prime interval and settle different
numbers of paired terms.

| Configuration | Wall on 59 common misses | CPU on 59 common misses |
| --- | ---: | ---: |
| Stock wheel 210 | 5.236 s | 25.797 s |
| Fused wheel 210 | 5.030 s | 24.801 s |
| Stock wheel 630 | 4.839 s | 23.733 s |
| Fused wheel 630 | 4.658 s | 22.809 s |

Against stock wheel 210, the combination's mean paired ratios
are 0.891 wall (95% bootstrap interval 0.881–0.899) and 0.884
CPU (0.881–0.887). Fusion saves 3.9% mean CPU at both wheels.
The additive CPU interaction is small at 0.28% of the stock
wheel-210 cost (interval 0.03–0.53%). The 59 misses cover
12, 31 and 16 cofactors at 30, 31 and 32 bytes.

Twelve parents sampled from the confirmation cohort replay
the public compact-cursor allocation with stock wheel 210, stock wheel
630 and fused wheel 630 at the first admitted target. Wheel
selection varies at 10K. Each arm uses a single checked image
for that target's paired prefix. The polynomial tail and
downstream routing policy use the installed components.
All 36 calls complete with matching prime factorizations.
The first target's SIQS visit agrees wherever it runs.
Two parents make different later SIQS visits after their
matching first job.

| Configuration | Complete Factor wall | 10K-tier wall / CPU |
| --- | ---: | ---: |
| Stock wheel 210 | 14.321 s | 0.772 / 3.427 s |
| Stock wheel 630 | 14.197 s | 0.718 / 3.161 s |
| Fused wheel 630 | 14.227 s | 0.707 / 3.060 s |

The complete Factor wall difference for the combination against
stock wheel 210 is −7.8 ms per parent (interval −53.2 to
38.6 ms). The 10K-tier CPU difference is −30.6 ms per parent
(interval −41.9 to −18.9 ms). Keep the installed selection.

A fresh fixed 245-bit miss executes 16 full tiers per observation.
Clean CPU is 6.595, 6.185 and 6.069 s in the same order. The
stock wheel-630 capture has 122 lane samples in the point
formulas and 116 in normalization, compared with 233 and 204
at wheel 210. The fused leaf appears on 560 lane samples.
The remaining named subtraction samples at wheel 630 fall from
228 to 16. Packed PRAC remains the largest named path.
Sampling adds 11–15% elapsed on this fixed miss. Allocation
recording adds about 12% CPU to the fused run, so the clean
prices drive timing conclusions.

Wheel 630 adds 655,360 tagged bytes in eight expanded baby
tables, allocated at team binding. Fusion leaves the measured
retention unchanged at the same wheel. The 573,440-byte team,
179,200-byte plan, baby tables and tagged GMP storage release
on close. Each PyPy heap adds about 0.32 MB of reachable bytes
and drops from 35 to 22 CFFI CData objects on close.

The pilot, confirmation, complete replay and profile charge
2.618/7.461, 45.041/137.574, 67.682/336.468 and
23.962/67.487 seconds of controller wall/child CPU,
respectively. All 242 thermal queries are clear. See
`paired-term-wheel-pilot-r1`, `paired-term-wheel-confirm-r1`,
`paired-term-wheel-factor-r1` and `paired-term-wheel-profile-r1`.

The next local geometry screen adds wheels 840, 1,050 and
1,260 to an isolated copy of the fused image. At 10K/554K
their combined counts of baby offsets and giant centers are
1,069, 1,044 and 1,063, versus 1,179 at wheel 630. An
independent sieve verifies every nominal stage-two prime once
in each plan under UBSan. The six-input screen preserves all
three factor ranks. The nearby wheels have mixed timing.

Wheel 1,050 has the lowest combined point count of these
candidates. A disjoint 24-admission check preserves all six
hits. On 18 common misses the mean paired ratio to fused
wheel 630 is 0.993 wall (95% bootstrap interval 0.975–1.013)
and 1.002 CPU (0.992–1.013). The smaller point count gives
no clear tier gain. Keep wheel 630 as the faster experimental
configuration to compare with the installed wheel 210.
The two stages charge 8.916/12.198 and 6.666/18.719
controller wall/child CPU seconds, with 72 clear thermal
queries. See `paired-wheel-neighbors-r1` and
`paired-wheel-1050-confirm-r1`.

###### Separate carry chains in four-limb PRAC

The four-limb Montgomery product forms low and shifted high
word vectors for each multiplication and cancellation row.
Each vector addition keeps its carry in ARM64 flags. The
correction row skips the canceled low word and stores the
shifted accumulator directly. The five-word intermediate
bound holds for both vectors because their terms are
nonnegative and the complete row fits below the fifth-word
carry boundary.

The independent GMP fixture checks 69,120 operand tuples
over four, five and six limbs, with 23,040 at the changed
width. It verifies exact redundant residues and both input
aliases under UBSan. The looped and unrolled schedules both
reduce dependent-chain CPU. Looped ratios at the three live
widths are 0.914–0.924 for multiplication and 0.896–0.904
for squaring. The loop advances to full tests because it
has similar timing and less code.

The isolated image changes the four-limb PRAC call sites.
Stage-two canonical point and product arithmetic stays on
the existing paths. On the three fixed 10K stage-one misses,
CPU ratios are 0.886, 0.900 and 0.847. Complete-tier pilot
timing varies and both arms recover the three stage-two
factors at identical stages and ranks.

A fresh kernel comparison uses all 106 targets held out
from the pilot. All four arms preserve the same 47
divisors and exact ordered work at each wheel.

| Configuration | 10K wall on 59 misses | 10K CPU on 59 misses |
| --- | ---: | ---: |
| Installed wheel 210 | 5.546 s | 26.429 s |
| Looped PRAC at wheel 210 | 5.243 s | 24.411 s |
| Fused term at wheel 630 | 4.832 s | 22.933 s |
| Looped PRAC and fused term at wheel 630 | 4.705 s | 21.606 s |

Mean paired CPU ratio for the loop is 0.926 at wheel 210
(95% bootstrap interval 0.914–0.937) and 0.943 at wheel 630
(0.930–0.957). The combination's ratio to the installed tier
is 0.818 CPU (0.811–0.826) and 0.849 wall (0.838–0.860).

Twelve parents, disjoint from the previous whole replay,
run the installed, fused-term and combined configurations
through the public compact portfolio. All 36 factorizations
and complete SIQS job lists match. The three arms use 3.695,
3.104 and 2.959 s of 10K-tier CPU. Whole wall is 15.925,
15.405 and 15.961 s. The combination's mean paired difference
from installed is +3.0 ms per parent (interval −85.7 to
+130.6 ms). One candidate call is 0.628 s slower overall
while its first ECM target is 0.012 s faster. Retain the
installed configuration on the current whole-call evidence.

At wheel 630 a separate 245-bit diagnostic repeats 16 exact
misses. Clean CPU is 6.205 versus 5.692 s. The new leaf
appears in 1,544 candidate lane samples. Disassembly places
the hot offsets in digit loads, high products, and the
two carry chains. Sampled condition waits differ substantially
across builds. The paired clean timing estimates the gain.
Sampling adds 11–15% elapsed. Both builds retain exactly
1,410,224 tagged native bytes and release them on close.
PyPy reachable growth is about 0.32 MB in each run. CFFI
CData objects fall from 35 to 22 on close in both.

The compact 32K/3M image independently passes UBSan, six
fixed misses and two stage-two recovery guards. Across 26
held-out misses the loop preserves all accepted polynomial
and outer work. The mean paired CPU ratio is 0.980
(0.955–1.006) and wall ratio is 1.057 (0.962–1.218).
A single 32-byte miss takes 126 ms with the candidate
versus 45 ms installed on the same paid search. Keep the
installed compact-tail leaf.

The micro, paired pilot, paired confirmation, Factor,
profile, compact pilot and compact confirmation stages
charge 3.683/1.631, 8.110/10.551, 48.854/137.624,
72.957/372.497, 15.017/41.931, 8.829/19.015 and
4.048/13.819 seconds of controller wall/child CPU.
All 518 thermal queries are clear. See `prac-vector-row4-r1`,
`prac-vector-row4-pilot-r1`, `prac-vector-row4-confirm-r1`,
`prac-vector-row4-factor-r1`, `prac-vector-row4-profile-r1`,
`prac-vector-row4-compact-r1` and
`prac-vector-row4-compact-confirm-r1`.

###### Canonical wheels through complete factoring against GMP-ECM

Ten ordinary-width parents from the separate 640-parent draw
replay the same ordered late ECM schedule. The sample includes
four final-tier hits and six misses through the cubic tail.
The two canonical arms change only the 10K tier's paired wheel.
Pinned GMP-ECM 7.0.7 replaces the first target ECM search with its
automatic stage-two geometry at the same nominal bounds and ordered
starts. It uses eight drained processes. The two native arms use
eight threads. Later processing uses Factor in every arm.

| ECM at first target | Whole Factor wall / CPU | First-target ECM wall / CPU | 10K tier CPU |
| --- | ---: | ---: | ---: |
| Canonical wheel 210 | 16.516 / 125.795 s | 1.202 / 5.450 s | 3.558 s |
| Canonical wheel 630 | 16.511 / 126.046 s | 1.175 / 5.245 s | 3.314 s |
| GMP-ECM 7.0.7 | 17.656 / 131.292 s | 2.286 / 10.956 s | — |

All 30 calls complete and return the same exact factorizations.
All arms recover the same four target divisors at the same ordinal
and use identical recorded SIQS visits. Wheel 630 saves 6.9% of
10K-tier CPU versus wheel 210. The paired whole wall difference
between wheels is 0.5 ms per parent, with a within-panel interval
of −93.9 to 85.0 ms. Wheel 630 is 6.5% faster in aggregate whole wall
than GMP-ECM on this sample. The paired mean is 114.5 ms per
parent with a within-panel interval of 52.3–154.2 ms. The sample
conditions on admission to the 10K tier.

A fresh fixed-work profile of both canonical wheels uses ten
retained 100-curve misses per observation mode. Clean CPU drops
from 4.290 to 3.939 s with the changed pairing. Wheel 630 retains
eight expanded 80-KiB baby tables, adding 640 KiB to the native
owner. Team, plan and GMP ownership otherwise match. Tracked native
storage releases on close. PyPy reachable growth is about 0.25 MB
for each wheel. Different portions of each run appear in the
sampling windows, so raw stack counts do not price the difference.
The clean 10K CPU and whole-call rankings support keeping wheel 630
available via the explicit executor. See
`paired-canonical-wheel-factor-r1` and
`paired-canonical-wheel-profile-r1`.

###### Cubic, paired and mixed tails after the canonical wheel-630 prefix

Every one of the 51 ordinary shared 10K misses from the
640-parent draw enters this comparison. The pure paired arm
extends the same ordered tail stream to 64 starts at 10K/554K,
using the canonical wheel-630 kernel. The cubic control uses
16 starts at 32K/3M. The mixed arm takes eight cubic starts
followed, on exhaustion, by 32 paired starts from the next
positions in that stream. All owners use eight workers.

| Tail | Splits of 51 | Aggregate tail wall / CPU | Median CPU on 45 common misses |
| --- | ---: | ---: | ---: |
| 16 cubic | 5 | 2.223 / 12.143 s | 246.95 ms |
| 64 paired | 3 | 2.745 / 12.962 s | 264.67 ms |
| 8 cubic then 32 paired | 5 | 2.699 / 12.914 s | 263.36 ms |

The paired arm retains two cubic hits and adds one distinct
19-digit split. The mixed arm retains four cubic hits and
adds that same paired split. It loses the 22-digit split from
the ninth cubic start. The mixed geometry is exploratory since
the selected ordering follows the observed single-shape outcomes.

All four changed parents, two common hits and two randomly
selected common misses run end to end with the same canonical
wheel-630 prefix. All 24 calls complete and reconstruct. Whole
wall totals are 9.265, 11.633 and 7.941 s in the order above.
Against 16 cubic, the mixed tail saves 2.768 s on the new
paired hit and spends 1.357 s more on the lost cubic hit.
Its two common misses take 5.058 s total versus 4.957 s for
the cubic control. Shared target misses preserve the same
ten-worker native SIQS visit and seed.

Reweighting the selected timings by all 51 observed outcome
class counts estimates that 64 paired starts and the mix
are 122 and 17 ms slower per admitted cofactor, respectively.
For the mix, resampling the two measured common misses while
fixing all six measured hit or changed outcomes gives an
interval from 1 ms faster to 35 ms slower. This estimate is
sensitive to the two common-miss timings and describes the
observed draw. The cubic tail stays selected.
See `paired-canonical-tail-depth-r1`,
`paired-canonical-mixed-tail-r1` and
`paired-canonical-tail-factor-r1`.

###### Lower stage-one bounds for the 16-curve cubic tail

Two earlier uniform-parent draws provide all 51 and 57 ordinary
admissions that exhaust the fixed 140-start prefix. Each comparison
starts the same 16 tail curves in order under the committed
`481c7e17` polynomial image, with eight workers, B2=3M, wheel
4,620, block 480 and the short RNS codec. The 32K controls
reproduce every earlier divisor, rank, stage and accepted F3 charge.

| Tail B1 | Splits in the two draws | Total tail wall / CPU | Median CPU ratio to 32K on common misses |
| --- | ---: | ---: | ---: |
| 32K | 5/51 and 7/57 | 4.567 / 25.507 s | 1.000 / 1.000 |
| 28K | 5/51 and 7/57 | 4.287 / 25.041 s | 0.984 / 0.979 |
| 24K | 4/51 and 6/57 | 4.112 / 23.057 s | 0.901 / 0.901 |

At 28K all 12 factors keep their original rank and stage. At 24K
the fourth and sixteenth starts lose distinct stage-two splits on
`mid2k-471` and `fresh-32k-214`. Independent projective arithmetic
modulo the recovered divisors reproduces the Dickson collisions
at 28K. The witnessed equalities require the extra stage-one
prime multipliers 24,251 and 27,031, respectively.

Both changed parents, one shared hit and two shared misses per
draw run through the public canonical portfolio using the same
stock wheel-210 prefix. Only the selected target's cubic B1
varies. All 24 calls complete and reconstruct the same factors.
At 32K/28K/24K the eight calls take 12.088/12.427/15.799 s of
whole wall and 1.666/1.609/1.605 s of target-tail CPU. The two
24K losses use the ten-worker SIQS handoff and add 3.103 s of
whole wall combined relative to 32K. Shared target misses use
the same SIQS input, recipe, seed and image. The 28K arm saves
tail CPU and takes 0.339 s longer across the complete replay. The four
sampled common misses and the enriched mix limit the whole
comparison. Keep 32K in the packaged route.

Each measured stage holds the performance lock through cleanup.
The numerical cohorts and full replays have 18/20/48 thermal
queries with no warnings. See `paired-canonical-tail-b1-screen-r1`,
`paired-canonical-tail-b1-confirm-r1`,
`paired-canonical-tail-b1-factor-r1` and
`paired-canonical-tail-b1-witness-r1`. Controller wall/child CPU are
13.762/42.308, 15.426/47.285 and 63.647/325.961 s, respectively,
for the three timed stages.

###### Five more short transforms at 32K/3M

A current eight-worker 32K/3M cubic profile on one 247-bit
miss records 2,576 continuation samples, including 1,596
under packed-product dispatch. The dispatch includes 333 RNS
samples. Cubic root generation accounts for 565 samples and
132 reach the integrated-product entry. A separate ARM64
prototype canonicalizes four-limb products before storing the
result. All 4,608 raw GMP cases and the existing native UBSan
fixture pass. It retains both stage-two hit ranks. Matched
median wall is higher on each of three ordinary miss batches.
CPU ratios range from 0.989 to 1.086. Keep the original point
kernel for this geometry.

A scalar shape trace on three 30–32-byte misses isolates
five recurring packed products. The two giant windows have
larger operands at 32K than at 40K. Their products still fit
a 768-term Good–Thomas transform. The 225-by-225 low
window fits a 512-term unwrapped convolution. The 128-by-65
and 64-by-33 middle windows start above their wrapped terms.
At all three widths the fixed-limb transforms use 39–56%
of packed CPU in the independent product tests. The live
selector passes all 15 product-and-modulus oracle cells under
UBSan with maximum and dense residues.

At fixed 16 starts and eight workers, three complete misses
reduce median tail CPU by 1.7%, 4.6% and 4.9% at 237, 243
and 251 bits. The repeated controls vary by 0.6–1.4% in
median CPU. Both stage-two guards retain divisor and rank.
All misses retain the same 54,992 outer actions. Shorter
products change the recorded F3 operation counts.

Two hits and four misses from the separate 768-parent draw
then run through the public canonical mode, with only the
target's polynomial image substituted in the candidate arm.
All 12 calls complete and reconstruct identically, with the
same prefix, factor ranks and complete native SIQS job list.
Tail CPU falls from 1.443 to 1.347 s and tail wall from 0.269
to 0.247 s. Whole Factor wall totals are 12.721 and 12.218 s.
The tail explains 22 ms of the observed 503 ms whole-call
difference. The six outcome-stratified replays establish a
tail cost saving on this panel.

On 34 repeats of the same diagnostic miss, clean retained
CPU falls from 8.138 to 7.887 s. After removing condition-wait
samples, non-RNS packed-dispatch exposure falls from
1,263/4,995 to 422/2,627. Track aggregate CPU via the matched
clean runs because the samples have different wait fractions.
The heap observer locates 1.18 MB less live ownership under
the continuation. Packed slots shrink by 1.01 MB and RNS
allocations grow by 0.39 MB. The categories overlap, and
tracked native owners release in both builds.

The explicit `rns-late-short-32k` codec and
`native-siqs-72-77-child-reference-ecm-short-32k` mode now
select a separate image. The installed package and canonical
control complete six more parents after excluding the prototype
replay. Their target factors, ranks, and first SIQS job agree.
One parent reaches a different later SIQS descendant after
the same initial SIQS job. All 12 final factorizations agree.
Tail CPU falls from 1.325 to 1.230 s, with savings on every
parent. Whole wall is 11.340/11.901 s. The tail wall drops
from 0.249 to 0.237 s. The two whole-call panels give
different wall rankings. Scope the gain to the tail.

See `cubic-32k-current-profile-r1`, `cubic-fused-canonical-r1`,
`cubic-32k-pack-shapes-r1` and `-r2`, and the
`cubic-32k-short-{products,select,factor,profile}-r1` and
`cubic-32k-packaged-factor-r1/r2` receipts.

###### Giant-root batch sizes at the packaged 32K geometry

Two isolated images reduce the simultaneous affine giant-root
progressions from 48 per block to 16/16 and 16/8. The first
and second blocks still publish the same 480 and 163 giant
indices. Each layout agrees with all 1,929 independently
computed affine coordinates across three modulus widths.
Native arithmetic passes under UBSan and both stage-two
guards retain their exact divisor and rank.

The 16/16 and 16/8 layouts save 6.3% and 5.3% CPU on one
243-bit miss, with 4.4% and 4.0% higher wall time. CPU is
within repeated-control spread or higher on the other two
misses. One stage-two guard is slower with both candidates.
The current 48-lane geometry retains its evidence lead.
See `cubic-32k-giant-lanes-r1`.

###### A smaller CRT basis for short cubic windows

An isolated selector allows eight reconstruction primes when
the shorter operand has at most 512 terms and the eight primes'
product exceeds four times the corresponding coefficient bound. A larger operand
promotes the owner to the normal nine-prime basis. An
independent oracle checks 5,120 coefficients, cancellation,
and same-period promotion. Across three affected misses
at 241–243 bits, CPU ranges from 1.7% lower to 1.0% higher.
On six disjoint affected misses, median tail CPU and wall
fall by 0.67% and 0.41%. Repeated controls differ by 1.02%
in median wall ratio. All tested divisors and ranks agree.
The smaller basis remains experimental. See
`cubic-32k-basis-r1/r2` and `cubic-32k-basis-confirm-r1`.

###### Direct limb copies in the cubic packed fallback

An isolated image copies four-word inputs directly into
their zero-padded slots and reduces each output through a
read-only GMP view of aligned scratch. No transform or
integer multiplication changes. The 5,670 independent
coefficient checks under UBSan cover mixed coefficient
sizes, zero tails, full products and middle windows.
Decoded-byte and arithmetic work counters agree.

Three fixed eight-worker misses at 237, 243 and 251 bits
preserve all settled work. CPU changes by +0.25%, −1.92%
and −0.49%. Wall changes by +3.16%, +4.35% and −0.77%.
Both stage-two guards keep their exact factors and ranks.
The current packed fallback stays selected. See
`cubic-32k-packed-slots-r1`.

###### Reused giant recurrence across the 32K cubic blocks

The first 480-root block finishes on a complete group of 48
lanes. Retaining that group's finite differences lets the
163-root block start with one batched advance in place of
a new seed. The polynomial products and root indices agree.
An independent affine oracle matches all 1,929 ordered roots
across three widths. Native UBSan checks cover interruption
of both blocks, exact retry and state reset on the next curve.
A rank-16 guard that requires giant row 638 keeps its split.

All three matched pilot misses save about 2.8–3.0% tail CPU.
On 84 disjoint admissions both images find the same 11
divisors at the same stages and ranks. Median CPU and wall
fall by 2.8% and 2.3% on 73 common misses. Each complete
miss charges 88,992 fewer F3 work units. The experiment
retains about 50 KiB per worker for the recurrence.

The public Factor replay covers two of those hits and four
misses outside the prior whole-call panel. Both images complete
every parent with the same prefix, reconstructed factors and
all SIQS jobs. Tail CPU falls from 1.323 to 1.264 s, with a
saving on all six parents. Tail wall totals are 0.236 and
0.232 s. Whole Factor wall totals are 7.605 and 7.627 s.
The per-parent whole wall differences range from 38 ms slower
to 22 ms faster. Keep the recurrence in the experimental
image pending compact ownership and explicit packaging.
See `cubic-32k-cursor-r1`, `cubic-32k-cursor-confirm-r1/r2`,
and `cubic-32k-cursor-factor-r1`.

The explicit `rns-late-short-32k-cursor` image at `19d3a7cf`
stores 10,448 bytes of cursor payload per worker, down from
51,072 bytes in the prototype. The existing owner releases
the storage and accounts for its GMP capacity. Its separate
allocation mode binds its own checkpoint. The committed
preflight verifies both block retries and resumes a real
checkpoint from the older short-32K image.

Both installed modes fully factor six further parents with
matching splits and SIQS jobs. The compact cursor uses
1.252 versus 1.278 s of total tail CPU, with savings on
five of six parents. Whole wall is 10.454 versus 10.673 s,
with less than 3 ms of that difference in the tail and
opposing whole-call differences above 250 ms. The saving
is supported for the tail. See
`cubic-32k-cursor-packaged-factor-r1`.

On 34 matched repetitions of a 247-bit miss, installed
clean CPU falls from 7.749 to 7.513 s. Among lane stacks
outside condition waits, cubic root work appears in 599
of 4,839 control samples and 210 of 2,209 cursor samples.
The cursor allocation retains eight 12 KiB allocator
blocks and releases all eight on close. Total live tracked
continuation bytes increase by 94,372. Sampling adds about
3% CPU and heap observation roughly doubles it. See
`cubic-32k-cursor-profile-r1`.

###### Shared affine inversions within the cubic seed

A separate prototype batches the ten seed scalar products
at each bit, including the next shared doubling. The model
counts 80 to 26 baby and 228 to 57 first-giant inversions on
the ordinary finite path. Every nonunit replays the ordinary
seed order. UBSan verifies five such recoveries and the
installed cursor's native tests. All 1,929 independent
ordered giant roots agree.

On three matched eight-worker misses at 237, 243 and 251 bits,
CPU changes by −0.94%, +5.02% and −1.79%. Wall changes
by −2.47%, +8.49% and −1.58%. All three hit guards keep their
exact factors, including the second-block rank-16 split.
One-shot hit timing savings leave the miss result unresolved.
The installed cursor keeps the original seed arithmetic.
See `cubic-32k-seed-batch-r1`.

###### Implicit leading coefficients in packed cubic tree products

This trial omits both leading monic coefficients from the
packed operands and restores the two shifted cross terms
before modular reduction. The shift is limb-aligned on the
three tested balanced tree sizes. Independent dot products
agree on 9,534 coefficients across three widths, with a
charged cancellation and exact retry for each shape and width.
The native fixture passes under UBSan.

Median product CPU falls at every width on the 17- and
33-coefficient nodes. The 65-coefficient node uses 0.9%
more CPU at 251 bits, so the complete comparison uses only
the two smaller shapes. In the eight-worker pilot, miss CPU
changes by +1.3%, −4.4%, and −5.1% at 237, 243, and 251 bits.
Repeated controls vary substantially on the latter two.
All three stage-two hit guards preserve their exact rank.

Across 84 independent admissions, both images preserve the
same eleven factors and curve ranks. On 73 common misses,
median CPU and wall fall by 0.39% and 0.82%. The three
width-stratum CPU medians fall by 0.19%, 0.89%, and 0.16%.
Within-draw intervals for the outer two widths span zero.
The cost reduction is scoped to this isolated arithmetic
trial. See `cubic-32k-monic-products-r1/r2`,
`cubic-32k-monic-batch-r1` and `cubic-32k-monic-confirm-r1`.

###### Nine more exact transform windows in the compact cubic tail

Three scalar shape captures identify recurring low products and
middle windows still using Kronecker packing. The compact-cursor
image at `19d3a7cf` runs nine of those shapes through existing
exact modular transforms of lengths 16, 32, 128, 256 and 384.
Each period fits both operands. Any cyclic wrap falls below
the first requested coefficient. A separate dot-product
oracle checks five dense or maximum-residue pairs at each width.
The isolated live selector passes the same checks under UBSan
with both operand orders and the native arithmetic fixture.
Limb-CRT product CPU is 33.6–87.5% of the packed control.

On the three matched eight-worker misses, median CPU falls by
1.6%, 4.3%, and 4.0% at 237, 243, and 251 bits. The first
difference is within the spread of its repeated controls. All
three stage-two guards retain their exact factors and ranks.

A separate 61-admission screen excludes every pilot input.
Both arms reproduce the same eight hits, including stage and
rank, and the same paid search actions on 53 misses. Aggregate
tail CPU is 13.578 versus 13.207 s. On common misses the mean
paired CPU ratio is 0.973, with a 95% bootstrap interval of
0.958–0.990. The wall interval is 0.956–1.040. The 32-byte miss
CPU ratio is 0.955 (0.939–0.972). Both narrower-width CPU
intervals span one.

Public Factor replay samples one hit and one miss per width.
All 12 calls complete with identical factors and the same first
native SIQS job on each common target miss. One pair has later
SIQS visit variation. Control and candidate tail wall/CPU are
0.218/1.097 versus 0.214/1.051 s. Whole wall/CPU are
8.588/62.392 versus 8.627/61.814 s. The candidate saves
tail CPU on this scope, with no supported whole-wall gain.
The selector remains isolated.

The product, batch, held-out tail and whole stages charge
11.356/10.952, 56.154/61.694, 64.104/84.861, and
74.181/180.625 wall/child CPU seconds, respectively. All
88 thermal queries are clear. See `cubic-32k-window-products-r1`,
`cubic-32k-window-batch-r1`, `cubic-32k-window-confirm-r1`
and `cubic-32k-window-factor-r1`.

Paired CPU and heap captures replay one 32-byte miss.
After excluding condition waits, packed multiplication
falls from 635/4,923 to 304/4,598 lane samples, with
retained native continuation storage falling from 8.40 to
7.38 MB. Packed-slot ownership falls by about 596 KB and
RNS ownership grows by about 87 KB. Ownership categories
overlap and all continuation storage releases on close.
Sampling adds 4.2–4.7% CPU in the longer repeat. Allocation
logging roughly doubles CPU, so clean cells own timing.
The two diagnostic stages use 27.817 wall and 112.589
child CPU seconds and 20 clear thermal checks. The second
stage fixes the first sample's active-time coverage while
reusing its complete allocation captures.

On the candidate, scaled tree descent accounts for 377 of
840 RNS samples. A checked enumeration reproduces the
recorded window counts at all three widths and identifies
58 sibling pairs per complete descent that reuse the same
parent polynomial at the same binary period. Sharing those
parent transforms would avoid 9,200 binary butterflies
per reconstruction prime per descent. The arithmetic and
throughput of that reuse remain unmeasured. See
`cubic-32k-window-profile-r1/r2` and
`cubic-32k-sibling-transform-model-r1.py`.

###### Shared parent transforms in the compact cubic tail

This isolated experiment extends the earlier balanced sibling
prototype to the measured 32K/3M binary windows, including the
two unequal splits. It holds the nine-window selector fixed.
A shared spectrum stays in the left workspace while the second
workspace successively projects, transforms and inverts each
sibling product. Both windows use disjoint slots in the existing
CRT accumulator. The next level receives coefficients after the
last cancellation check.

UBSan checks 25,200 independent sibling coefficients and 1,440
complete tree values against Horner evaluation at three widths.
Twenty-one cancellations after the first sibling in a prime
preserve incurred work and untouched output. Each retry
agrees exactly. The observed full-tree butterfly saving is
9,200 per reconstruction prime. The existing native fixture
passes, and three stage-two batch guards retain their factors
and curve ranks.

On twelve held-out 16-curve misses, both images settle 54,992
outer actions at one or eight workers. The table gives aggregate
time for the first call on each owner and the next same-modulus
call, in seconds. Each first call includes owner construction.

| Workers and lifetime | Window wall / CPU | Shared wall / CPU |
| --- | ---: | ---: |
| One, first | 2.043 / 2.034 | 2.044 / 2.027 |
| One, retained | 1.959 / 1.952 | 1.983 / 1.955 |
| Eight, first | 0.495 / 2.681 | 0.563 / 2.808 |
| Eight, retained | 0.442 / 2.596 | 0.501 / 2.698 |

The one-worker median paired CPU ratio is 0.985 first and
0.983 retained. The eight-worker wall sum is sensitive to
a few slow candidate calls. Retain the separate transforms
for the measured route.

A clean paired replay on a separate 32-byte miss uses
12.727/12.504 CPU seconds for 58 repetitions. The longer profile
records 396/4,742 active-lane samples under ordinary scaled
transforms and 379/4,825 under both scaled transform paths in
the candidate. PRAC still accounts for about 52% of active
samples in both. Retained native continuation bytes fall
from 7,381,504 to 7,276,647. Polynomial coefficients and
the next-level workspace are owner-local. The cause of the
slow eight-worker calls remains open. Observer CPU rises about 4–5% for sampling
and about 2.2 times for heap logging, so clean timings
price the candidate.

The batch, concurrency and profile stages use 52.884/58.051,
11.167/19.706 and 24.391/114.558 wall/child CPU seconds with
58 clear thermal checks. See `cubic-32k-sibling-batch-r1`,
`cubic-32k-sibling-concurrency-r1` and
`cubic-32k-sibling-profile-r1`.

###### Worker width on the installed compact cubic tail

The installed `19d3a7cf` image runs the same ordered 16
starts at 32K/3M with four, six, eight and ten workers. The
holdout contains four misses per 30–32-byte width and two
hit guards from the independent admission draw. It excludes
the sibling prototype's pilot, worker probe and the previous
whole replays. Each miss settles 54,992 actions with the
same accepted F3 work. Each guard preserves its factor,
curve rank and stage. The sums include owner construction
and cleanup.

| Workers | Total wall across 12 misses | Total CPU |
| ---: | ---: | ---: |
| 4 | 0.618 s | 2.147 s |
| 6 | 0.608 s | 2.428 s |
| 8 | 0.505 s | 2.763 s |
| 10 | 0.539 s | 2.837 s |

Eight leads elapsed time on all twelve misses. Four uses
about 22% less CPU, with 22% more elapsed time in aggregate.
Eight also leads on the stage-one rank-seven hit. Four
leads on the stage-two rank-two hit and discards 6,874 outer
actions versus 20,622 at eight. Retain eight for the current
tail. A separate worker rule needs additional hit evidence. Controller cost is 3.002 wall and 11.450 child CPU
seconds, with eight clear thermal checks. See
`cubic-32k-team-width-r1`.

###### Grant boundaries and rolling assignment on the compact tail

A bounded recorder accounts for all work in 161 dispatches
on three fixed misses and two hit guards. All 85 zero grants
acknowledge by the last acknowledgment from a worker with work.
Summed elapsed time after the last useful worker returns is
at most 62 microseconds per call. On the misses, first-wave
completion spreads are 1.5–5.0 ms by median across repetitions.
The number of lanes already finished at an earlier grant
boundary varies from zero to seven. Comparing the same
binary with tracing enabled and disabled gives 0.3% more
elapsed time and 1.4% more CPU across the five arm medians.

An isolated native team starts the next available assignment
on a lane that completed at the previous grant boundary. It
records parked outcomes by rank and publishes the first
contiguous factor. Five two-hit streams match independent
single-curve work and exact earliest factor. A work-triggered
cancellation saves eight settled starts and resumes to rank
fourteen. The native fixture passes under UBSan. On six
paired misses, the sums of median whole-tail elapsed time
are 0.269 s fixed and 0.280 s rolling. Both guards retain
their divisor, rank and stage. The rank-two guard pays
1,024 extra discarded actions in the rolling image by the
median of four runs. Keep the fixed waves. This prototype
keeps synchronous grants within each dispatch.

The trace and rolling stages use 5.989/13.864 and
8.991/18.952 seconds of controller wall/child CPU,
with 40 clear thermal checks. See `cubic-32k-grant-trace-r1`
and `cubic-32k-rolling-batch-r1`.

###### Larger finite action grants inside the compact tail

With the installed compact image, hold the curve stream,
eight workers and 4 ms coordinator-poll interval fixed.
Compare nominal grants of 1,024, 2,048 and 4,096 actions
per worker. The nine-miss pilot takes 0.370, 0.380 and
0.361 seconds of elapsed time summed across input medians.
The longest grant lowers dispatches from ten to six per miss.
It is faster on eight of the nine misses. Both guards
preserve the exact factor, rank and stage.

On 32 untouched admissions, the 4,096 arm keeps all three
hits and the exact charged arithmetic on 29 misses. The
miss mean paired wall ratio is 0.975 with a 95% bootstrap
interval of 0.967–0.984. The CPU ratio is 0.992
(0.989–0.996). The three hit times favor the longer
grant on this panel.

The exact checkpoint guard stops both arms at eight
settled curves and resumes to the same rank-fourteen
factor. The synthetic work-triggered cancellation
is observed after 35,688 charged actions at 1,024 and
54,968 at 4,096. The larger grant therefore incurs more
replayed suffix work when cancellation lands at this
boundary.

Six selected parents then run through public Factor, using
all three held-out hits and one miss per width. All twelve
calls complete with identical prime factorizations. First
target SIQS jobs match, and one pair reaches a different
later SIQS job. Tail wall/CPU is 0.231/1.285 versus
0.228/1.264 s. Whole wall/CPU is 6.529/47.162 versus
6.556/47.198 s. Retain the installed 1,024-action grant
given the small measured tail gain, whole-call variation
and extra speculative charge on interruption.

The pilot, confirmation and whole stages use
3.216/14.325, 3.814/17.124 and 66.904/147.934 seconds
of controller wall/child CPU, with 44 clear thermal
checks. See `cubic-32k-quantum-r1`, `cubic-32k-quantum-confirm-r1`
and `cubic-32k-quantum-factor-r1`.

###### Paired four-limb squaring in the compact tail

An isolated ARM64 kernel interleaves the independent
four-limb Montgomery squares in Suyama doubling and
differential addition. It shares the modulus load and
one call frame and keeps both redundant outputs exact.
The independent GMP REDC oracle checks 16,800 raw square
results across six odd moduli, including maximal operands
below 4N and the N < R/16 boundary. It also compares each
result with the existing integrated multiply.
The native arithmetic fixture passes under UBSan.

Dependent paired-loop kernel CPU ratios have medians
0.973, 1.010 and 0.979 across the three live widths.
Six fixed native misses and two hit guards preserve
their exact search and factors. The six miss median wall
ratios range from 0.941 to 0.989 against repeated controls,
and aggregate CPU results are within about 2% per case.

Twenty-six untouched fixed-work misses reproduce the
same 54,992 actions and accepted F3 work. The mean paired
wall ratio is 0.988 (95% bootstrap interval 0.982–0.993)
and the CPU ratio is 0.992 (0.989–0.994). The panel covers
one 30-byte, eighteen 31-byte and seven 32-byte moduli.

Public Factor replay uses five fixed-work misses and
both earlier hit guards. All fourteen calls complete
with identical prime factorizations and SIQS job lists.
Whole wall is 12.740 s stock and 12.693 s with paired
squares. Tail wall is 0.253 and 0.262 s. On the five
misses alone, whole wall is 12.211 and 12.215 s and
tail CPU is 1.170 and 1.161 s. The rank-two hit
preserves accepted arithmetic and incurs more speculative
continuation work in the paired replay. Retain the installed
kernel. The held-out tail effect is measured and the
whole-call timings are mixed.

The kernel, batch, confirmation and whole stages use
0.890/0.349, 8.540/19.022, 3.529/12.940 and
88.222/267.515 seconds of controller wall and child CPU.
All 72 thermal queries are clear. See `prac-square-pair4-r1`,
`prac-square-pair4-batch-r1`, `prac-square-pair4-confirm-r1`
and `prac-square-pair4-factor-r1`.

A separate 32-byte miss replays all 16 starts 58 times
per CPU and allocation observation. Clean CPU is 13.149
and 13.505 s. The paired symbol appears on 636 of 4,941
active lane stacks. Some traces omit its interpreter
frame, so count those separately from named PRAC ancestry.
Both images retain 8,398,623 native continuation bytes
and release them on close. This fixed diagnostic has
a different timing direction from the independent miss
panel. It leaves the timing spread open. The profile stage
uses 23.825 wall and 114.897 child CPU seconds with
12 clear thermal queries. See `prac-square-pair4-profile-r1`.

###### Shorter stage-two bounds for the packaged cubic tail

Independent arithmetic places all 11 observed stage-two
splits in a 108-admission tuning cohort by giant row 299.
At fixed B1=32,000, the 3M, 2.245M and 1.4M B2 settings
reach rows 649, 486 and 303. All three replay the same 12
splits in that cohort, including one from stage one.

On 85 disjoint admissions the three bounds find 12, 11
and 10 splits. Across their 73 common misses, the lower
bounds reduce median tail CPU by 8.7% and 12.4%, and
median tail wall by 9.8% and 13.2%. Independent arithmetic
locates the missing rank-13 and rank-16 splits at rows
445 and 638, respectively.

Both changed parents and six shared controls complete
through Factor in all 24 runs and reconstruct the same
divisors. The 3M, 2.245M and 1.4M arms use 11.521, 13.545
and 15.114 s of whole-call wall on these eight parents.
The lost splits invoke native SIQS. The two affected
parents take 1.85 s longer combined at 2.245M and 3.54 s
longer at 1.4M. The packaged route keeps 3M.
See `cubic-32k-b2-{witness,screen,confirm,factor,held-witness}`.

#### Native SIQS score updates after late ECM

On representative 72- and 77-digit late handoffs, sampled
worker stacks concentrate in large-prime score preparation,
medium-prime marking and recovery. Disassembly places the
hottest large-prime addresses in the loop that updates score
bytes from recorded hit offsets. Live allocations include
about 15.2 and 22.9 MB under worker initialization. Of these,
about 9.8 and 15.6 MB originate in polynomial root and
Gray-update storage. The worker buffers release at join.
The shared graph and published relations persist until owner
close. The PyPy heap changes by about 0.1 MB through the
retained-result boundary. See `siqs-late-collection-probe-r1`,
`siqs-late-collection-profile-r2`, and
`siqs-late-collection-active-r2`.

An isolated build preloads four hit descriptors at a time
and preserves the sequence of byte updates, including at
repeated offsets. The pointer version uses paired AArch64
loads. Per input, 20,480 serial polynomials preserve every
numerical counter and the ordered hashes of all atomic and
combined relations. The exact score, recovery and cancellation
checks also pass.

The complete Factor replay uses six additional ECM misses,
one per width, and three early ECM hits. All 18 calls fully
factor with the same ECM results and target SIQS recipes.
The six handoffs use 15.087 versus 15.061 s whole wall and
122.381 versus 120.422 s CPU. Target collection uses
116.118 versus 114.087 CPU seconds at essentially the
same number of marked positions. Mean paired wall saving
is 0.004 s, with interval −0.018 to +0.021 s. The
three early-hit calls use 1.911 versus 1.831 s wall
with variation across later SIQS visits. The measured
CPU decrease supports the local loop hypothesis. The whole
wall ranking remains uncertain and the candidate stays
isolated. See `siqs-score-preload-screen-r1/r2` and
`siqs-score-preload-parent-r1`.

#### Gray-update table capacity in native SIQS

Two isolated builds size each worker's table to the
largest polynomial family it has accepted. The second
also omits the highest CRT sign from the root increments,
since that sign stays fixed through the reflected Gray
sequence. Three 20,480-polynomial serial prefixes preserve
the ordered atoms, combined rows and numerical counts.
An independent GMP check agrees on the highest changed
sign and last valid step (2,047) of a 90-digit family.

At the parked ten-worker boundary, inclusive polynomial
storage is about 9.8/15.6 MB on the 72-/77-digit inputs.
The two smaller tables bring this to about 5.1/8.7 MB and
4.6/7.9 MB. Parked RSS falls by up to 1.1 MB and the
complete-call peak varies by several MB in either
direction. On three matched native SIQS inputs the
original and repeat use 7.668 and 7.711 s wall.
The sized and pruned builds use 7.669 and 7.677 s.
All complete calls return the same verified factors.
The results show a smaller reservation with uncertain
peak-resident and complete-time effects. See
`siqs-gray-capacity-screen-r1` and
`siqs-gray-capacity-lifetime-r1`.

#### Packed atomic relation payloads in native SIQS

The wide slab prototype gives the graph stable 64 KiB
blocks for its retained factor lists and canonical GMP limbs.
The packed version also stores each eligible factor index
and exponent in one word. Combined rows and exported
relations keep their exact wide format. The candidates
preserve ordered atom and row digests on three identical
20,480-polynomial prefixes. Native recovery and cancellation
checks pass. ASan and UBSan confirm that atom export and
graph release work after repeated block and index growth.

Live allocations attributed to relation publication fall
from 118,030 to 13,971 at a 72-digit retained boundary
and from 38,824 to 1,783 at 77 digits. The groups include
other graph and row allocations. The packed allocations
release at owner close. On three complete native calls the
packed build reduces process peak RSS by 12.1–25.3 MB.

The whole-Factor replay evaluates six additional parents,
one handoff at each 72–77-digit width, and three early
ECM hits. All 18 calls per comparison fully factor with
the same ECM decisions, target SIQS seeds and factors.

| Prototype | Peak RSS saving on six late handoffs | Baseline wall | Candidate wall | Baseline CPU | Candidate CPU |
| --- | ---: | ---: | ---: | ---: | ---: |
| Wide slabs | 5.8–7.3 MB | 15.820 s | 15.913 s | 125.772 s | 126.703 s |
| Packed slabs | 11.8–26.8 MB | 15.799 s | 15.888 s | 128.243 s | 128.421 s |

These are paired comparisons with separate baseline runs.
The packed variant reduces peak RSS on every late handoff
with about 0.6% additional total wall on this panel. The
experimental builds also changed the smaller SIQS recipes.
On the three early-hit guards, baseline versus packed totals
are 1.436 and 2.058 s wall. Most of the spread is in later
62- and 63-digit SIQS calls. The scoped `--packed-atoms`
build option applies the memory layout to the larger recipe
and creates a separate build root. See
`siqs-atom-slab-parent-r1`, `siqs-packed-slab-parent-r1`,
and `siqs-packed-slab-lifetime-r1`.

Committed-only `d0f3e952` builds both selections. The
ordinary short, numeric and larger recipes emit the same
instruction bytes as their validated predecessors under
the same linker identity. The alternate root passes the
explicit native API and targeted relation checks. Lint,
328 benchmark imports and the full 2,176-test suite pass
with 41 optional skips. See
`qa-packed-siqs-atoms-d0f3e952-r1/r2`.

The committed build completes 26 parent calls in its
package replay. On the six reused 72–77-digit handoffs,
peak RSS falls on every pair and wall totals are
17.757/16.977 s for the ordinary/packed builds. Four
additional handoffs also use less peak RSS, by
13.9–29.8 MB, at matched complete wall of 14.599/14.622 s
and CPU of 111.210/109.806 s. Their cold process wall is
15.046/15.069 s. The three early guards finish with the
same exact factor multisets. All 26 calls reconstruct.
The packaged short and numeric recipes emit matching
instruction bytes under a common linker identity. Three
ordinary-build repeats on each of two early guards also
show variation in elapsed time and later SIQS visits.
See `siqs-packed-atom-package-parent-r1` and
`siqs-packed-atoms-early-control-r1`.

#### Stage-two coverage of the earlier GMP-ECM split

An exact ladder verifies the retained ordinal-67 Suyama
curve's affine stage-one point against GMP-ECM. The
reference splits at nominal 10K/554K with its default
linear continuation and when forced to degree two or
three. Its linear root layout uses four blocks of 128
giants. The last giant index is 610,980. The unique
linear collision modulo the recovered 18-digit factor is
between giant 582,420 and baby 5,719. Their difference,
576,701, is the prime order of the nonidentity stage-one
point. Native paired continuation first recovers the
factor at exactly that upper bound.

Thirteen common misses replay the 100 late starts with
eight lanes. Expanded paired coverage at B2=611,000
recovers the known split with all three wheels. Every
other replay remains a miss. Times include plan setup
and release.

| B2 / wheel | ECM wall | ECM CPU |
| --- | ---: | ---: |
| 554,000 / 210 | 1.536 s | 7.737 s |
| 611,000 / 210 | 1.636 s | 8.114 s |
| 611,000 / 630 | 1.511 s | 7.262 s |
| 611,000 / 2,310 | 1.469 s | 7.310 s |

The full-parent replay compares the first and third rows'
settings with unchanged earlier tiers and identical
Suyama streams. All 50 calls complete. On the retained
witness, the wider continuation moves the split from
ordinal 110 to 67, and reduces parent wall from 0.324
to 0.283 s. On the other 24 parents it preserves all
eleven successes at the same ordinals. Whole wall is
36.367 versus 36.206 s. The mean paired difference is
0.007 s per parent (95% interval −0.018 to 0.032 s).
The complete-call ranking remains uncertain. See
`middle-child-rank67-trace-r1`,
`middle-child-rank67-wheel-screen-r1`, and
`middle-child-rank67-portfolio-r1`.

At the wider bound, CPU and heap profiles repeat a
fixed 100-curve miss twelve times per mode. Paid actions
agree between clean and observed calls at each wheel.
Clean CPU falls from 6.572 to 5.869 s at wheel 630.
Generic modular multiplication or squaring appears on
1,132 of 3,773 active curve samples in the wheel-630
capture, outside packed PRAC. The wheel retains eight
expanded baby buffers, 640 KiB total, until owner close.
Both wheels retain 560 KiB below native team creation
and 191 KiB for the numerical plan. Tracked native
storage is released on close. The allocation capture
adds about 2.3% CPU at wheel 630. See
`middle-child-wheel-profile-r1`.

#### Canonical four-limb ARM64 products in the wider plan

An isolated image reuses the integrated ARM64 PRAC
multiply with canonical inputs when N is below one
sixteenth of the radix. The existing final reduction
restores the canonical residue. The native arithmetic
suite passes under UBSan, including independent GMP
products, squares and in-place output checks.

All 26 retained batch calls match outcome and paid
actions at 611,000 with wheel 630. The eleven eligible
inputs use 5.403 versus 4.847 CPU seconds, and the two
out-of-range inputs take 1.767 versus 1.764 s. The first
candidate launch has about 0.24 s extra setup wall.
Execution wall summed over all thirteen calls falls
from 1.454 to 1.364 s.

All 50 complete parent calls reproduce their split
ranks and factor multisets. Across the 24 parents
outside the retained ordinal-67 witness, target ECM
wall is 2.234 versus 2.064 s and complete parent wall
is 35.912 versus 36.489 s. Several later SIQS paths
vary even though the target work, result and shared
handoff parameters agree. Two targeted controls
repeat the complete widened route in the unchanged
binary and reproduce downstream timing or visit
variation. The candidate remains isolated pending
complete-wall evidence. See
`middle-child-arm64-residue-screen-r1`,
`middle-child-arm64-residue-whole-r1`, and
`paired-wheel-downstream-repeat-r1/r2`.

#### Immediate short SIQS on 46–48-digit children

The committed `c512a248` executable compares the extended
route with an isolated 46–48-digit short-image handoff.
The panel includes every first child in that width band
from two retained uniform-input censuses, ten from
60-digit parents and two from 80-digit parents. The
candidate uses immediate short SIQS with four workers.
Both arms observe the same first ECM cofactor on every
parent. Every other admission uses the existing policy.

| Policy | Fully factored | Paid Factor wall | Paid Factor CPU |
| --- | ---: | ---: | ---: |
| Extended range | 10/12 | 7.659 s | 18.772 s |
| Immediate short SIQS at 46–48 digits | 11/12 | 4.724 s | 10.027 s |

The short route completes one additional 60-digit parent
with a 46-digit child. Both 80-digit parents complete
under both policies, in 1.058 s for the extended route and
0.511 s for the short route. All ten common completions
are faster with short SIQS. Paired wall savings range
from 25 to 714 ms, with a median of 67 ms. The two arms
leave the same 41-digit descendant on the remaining
parent. All 24 calls reconstruct without resource stops.

A direct replay splits that 41-digit descendant into
20- and 21-digit probable primes in 0.015 wall seconds with the
same short build. The direct replay establishes feasibility
at that boundary. See `short-46-48-native-handoff-r1`
and `41-after-short-native-handoff-r1`.

#### The 48-to-41 short SIQS chain

The isolated 46–48-digit handoff and an arm adding 41
digits complete all five parents. Two independently
observed first 41-digit children reach four-worker short
SIQS with the additional scope. The 60-digit parent
moves from 0.237 to 0.158 s and the 80-digit parent from
0.190 to 0.107 s. Two 42-digit guards retain the same
short recipe, with paired wall differences below 4 ms.
Both runs of the original 48-digit witness now complete
with a single 48-digit SIQS visit. All ten calls
validate and the controller uses 3.406 wall and 3.714
CPU seconds.
See `short-41-descendant-factor-r1`.

Committed `223c7f1b` adds an opt-in immediate handoff for
41-, 46-, 47- and 48-digit descendants after checked
native admission. Its real Factor replay completes the
original parent through the 48-to-41 chain, using the
short image for both calls. Separate first-child guards
cover 41, 46 and 47 digits. The 71-digit miss still
settles six shallow and twelve wide curves with the
configured prefix, and the interrupted batch resumes to
the same cutoff. These checks use a nonzero caller
pretest allowance and verify the local zero-work
handoff and drain at the new short sizes. The committed
builds, UBSan, lint, 328 runner imports and full suite pass
with 2,169 tests and 41 optional skips. See
`qa-short-descendant-223c7f1b-full-r1`.

### Broad scalar family screen at 90 digits

The `2ef5d5c2` image prices eight wide attempts per recipe at
80K/13M for p20, 80K/130M for p25 and 250K/400M for p30.
Two independent inputs per stratum cover both nonzero
smaller-factor residues modulo three. Variable-base native
recipes use cubic RNS, batch recipes use linear RNS and
GMP-ECM uses automatic continuation at the requested bounds.
The table reports verified splits and aggregate ECM CPU
seconds per stratum, including cold owner setup and cleanup.

| Recipe | p20 | p25 | p30 |
| --- | ---: | ---: | ---: |
| JKL Hessian translated | 2/2 at 0.387 s | 0/2 at 1.397 s | 0/2 at 2.997 s |
| Batch-square | 2/2 at 0.459 s | 0/2 at 1.598 s | 0/2 at 3.574 s |
| Ordinary Suyama | 2/2 at 0.498 s | 0/2 at 1.313 s | 0/2 at 2.668 s |
| GMP-ECM 7.0.7 | 2/2 at 0.661 s | 0/2 at 1.797 s | 0/2 at 4.133 s |
| Suyama-11 quotient | 1/2 at 0.474 s | 0/2 at 1.336 s | 0/2 at 2.690 s |
| JKL Edwards mapped | 1/2 at 0.542 s | 0/2 at 1.250 s | 0/2 at 2.615 s |
| Batch parameter 2 | 1/2 at 0.740 s | 0/2 at 1.644 s | 0/2 at 3.702 s |
| Cd Kummer | 0/2 at 0.691 s | 0/2 at 1.335 s | 0/2 at 2.693 s |
| GKL4 quotient | 0/2 at 0.694 s | 0/2 at 1.331 s | 0/2 at 2.705 s |
| EECM 2-by-8 mapped | 0/2 at 0.620 s | 0/2 at 1.245 s | 0/2 at 2.623 s |

All eleven splits are in stage two. Suyama and GMP-ECM split
the same two inputs at identical ranks, four and seven.
Hessian splits at ranks two and five, and batch-square at one
and six. These results price p20 candidates for complete 90-digit
calls, including native SIQS on misses. The p25 and p30 rows
price misses at one depth each. The first revision encounters an
obsolete catalogue bridge before timing. The second revision binds
the current native entry points and passes the three affine and F3
checks. Its catalogue workers resolve the results directory inside
the archive checkout and fail before searching. The third revision
revalidates the 42 settled results and measures the 18 remaining
cells. The three receipts together charge 64.684 wall and 63.385
child CPU seconds, with a peak child RSS of 101,400,576 B. See
`family-regime-90-screen-r1` through `family-regime-90-screen-r3`.

### Fresh 90-digit p20 portfolios through native SIQS

The committed `508511e8` image runs five policies on two
fresh 90-digit semiprimes with 20-digit smaller factors, one
in each nonzero residue class modulo three. The ECM policies
use six 200/7,700 prefix curves and eight 80K/13M wide curves.
Hessian and ordinary Suyama use four wide workers. Batch-square
and GMP-ECM use one. Native variable-base continuation uses
cubic RNS. Batch-square uses linear RNS and GMP-ECM selects
its continuation independently.

| Policy | ECM splits | Factor wall, residue 1 | Factor wall, residue 2 | Total Factor CPU |
| --- | ---: | ---: | ---: | ---: |
| Batch-square | 1/2 | 56.738 s | 0.453 s | 521.482 s |
| GMP-ECM 7.0.7 | 0/2 | 51.240 s | 72.307 s | 1,134.027 s |
| Four-worker Hessian | 0/2 | 54.607 s | 71.241 s | 1,160.095 s |
| Four-worker Suyama | 0/2 | 58.252 s | 69.397 s | 1,174.458 s |
| Immediate native SIQS | 0/2 | 58.464 s | 68.602 s | 1,170.403 s |

The unique batch-square split is on wide curve six. The nine
misses complete through matching per-input native SIQS seeds,
recipes, images and ten-thread configurations. They take
51–72 s wall with ECM phases below 0.5 s. SIQS on the first
input varies by over seven seconds across the call order,
despite processing about 2.195 million polynomials each time.
This panel establishes actual fallback cost and a candidate
for deeper p20 testing. The batch-square tier summary reports
the outer wrapper's cubic default. The benchmark factory
constructs the batch owner with linear continuation. An exact
replay of the issued parameters using that linear owner
recovers the same factor in stage two at curve six.
All ten calls reconstruct. Controller cost is 564.575 wall
and 5,163.596 child CPU seconds, with a 643,825,664 B peak
child RSS. The 20 thermal queries record no warning. See
`family-regime-90-p20-whole-r1`.

### Deeper ECM-only family screen at 90 digits

On committed `508511e8`, eleven recipes use up to 20 scalar
starts on each of four fresh p25 and four fresh p30 inputs,
with two per nonzero smaller-factor residue modulo three.
The p25 settings are 80K/130M with wheel 30,030 and block
2,160. The p30 settings are 500K/400M with wheel 60,060 and
block 5,760. Native variable-base recipes use cubic RNS.
The fixed-base batch recipes use linear RNS. GMP-ECM 7.0.7
chooses its own continuation. Cells report verified splits
and total ECM CPU seconds including owner setup and release.

| Recipe | p25 | p30 |
| --- | ---: | ---: |
| GKL4 quotient | 2/4 at 4.340 s | 0/4 at 17.247 s |
| Independent Hessian | 2/4 at 6.019 s | 0/4 at 20.581 s |
| Cd Kummer | 1/4 at 4.989 s | 1/4 at 13.248 s |
| EECM 2-by-8 mapped | 1/4 at 5.010 s | 1/4 at 13.501 s |
| Author Hessian | 1/4 at 5.610 s | 0/4 at 20.655 s |
| Suyama-11 quotient | 1/4 at 5.961 s | 0/4 at 17.260 s |
| JKL Edwards mapped | 0/4 at 5.950 s | 2/4 at 11.404 s |
| Ordinary Suyama | 0/4 at 6.035 s | 0/4 at 17.218 s |
| Batch-square | 0/4 at 7.697 s | 0/4 at 25.956 s |
| Batch parameter 2 | 0/4 at 8.054 s | 1/4 at 23.195 s |
| GMP-ECM 7.0.7 | 0/4 at 8.981 s | 0/4 at 30.709 s |

All splits occur in stage two. GKL4 splits on p25 ranks seven
and nine. Independent Hessian splits one of those inputs at
rank 16 and an additional input at rank 18. Mapped JKL Edwards
splits two p30 inputs at ranks eight and five. Cd, EECM and
batch parameter 2 split a different p30 input at ranks one,
three and eight. These results identify complementary starts
for complete-call comparison. The aggregate CPU totals charge
the work incurred through the first factor or quota exhaustion.
A child-relative bridge path caused 12 pre-search failures and
the first run was stopped with 16 validated cells. The repair
uses the linked bridge's absolute path, revalidates those 16
outcomes and settles all 72 remaining cells. Combined controller
cost is 303.877 wall and 296.234 child CPU seconds, with peak
child RSS 101,695,488 B. See `family-regime-90-depth-r1` and
`-r2`.

### Fresh 90-digit p25 and p30 portfolios through native SIQS

The committed `508511e8` image runs three policies on two
disjoint semiprimes per stratum, one in each of the two
nonzero factor residue classes modulo three. Both ECM policies
use six 200/7,700 prefix starts and up to 20 wide starts with
one worker. The p25 candidate is GKL4 quotient at 80K/130M.
The p30 candidate is mapped JKL Edwards at 500K/400M.
Each candidate uses the cubic RNS continuation from the
scalar screen. GMP-ECM uses the same nominal bounds and its
own continuation. Every miss reaches the same checked native
SIQS recipe, seed, binary and ten-thread configuration for
that input.

| Factor width | Policy | ECM splits | Total Factor wall | Total Factor CPU | Cold process wall |
| --- | --- | ---: | ---: | ---: | ---: |
| p25 | GKL4 quotient | 0/2 | 121.548 s | 1,111.034 s | 122.138 s |
| p25 | GMP-ECM 7.0.7 | 0/2 | 124.950 s | 1,130.441 s | 125.560 s |
| p25 | Immediate native SIQS | 0/2 | 122.034 s | 1,141.542 s | 122.654 s |
| p30 | JKL Edwards mapped | 1/2 | 61.437 s | 523.475 s | 62.039 s |
| p30 | GMP-ECM 7.0.7 | 0/2 | 129.146 s | 1,074.089 s | 129.766 s |
| p30 | Immediate native SIQS | 0/2 | 117.729 s | 1,098.972 s | 118.351 s |

Mapped Edwards splits the residue-one p30 input in stage one
on wide curve seven using catalogue row 611. The full call
takes 1.563 s, versus 60.636 s for immediate SIQS and 66.987 s
for GMP-ECM followed by SIQS. On the other p30 input its
4.488 s ECM miss is cheaper than GMP-ECM's 7.700 s miss
and adds time relative to immediate SIQS. At p25, the GKL4
ECM phases take 1.474 and 1.612 s, versus 2.248 and 2.337 s
for GMP-ECM. Both pairs complete in SIQS and whole wall
differences also reflect downstream variation. This panel
supports further mapped Edwards p30 testing. GKL4's p25
split advantage from the scalar panel does not repeat here.

All 12 results reconstruct. Controller cost is 680.718 wall
and 6,083.288 aggregate child CPU seconds, with peak child
RSS 603,717,632 B and zero censored calls. See
`family-regime-90-depth-whole-r1`.

### Deep family screen at 100 digits

On committed `72d2bf50`, two fresh 100-digit composites with 30-digit
smaller factors price two stage-one depths at B2=800M. The smaller
factors occupy the two nonzero residue classes modulo three. Each
recipe has up to 12 attempts per input. Each family keeps its assigned
starts across both depths. Variable-base recipes use cubic RNS
continuation and fixed-base recipes use linear RNS continuation. The
GMP-ECM reference uses its automatic geometry. The EECM arm uses the
released 2-by-8 starts mapped into Factor's Montgomery stage one.

Cells give successful ECM splits and aggregate serial CPU seconds
across both inputs, including native batch setup and cleanup.

| Recipe | B1 250K, B2 800M | B1 1M, B2 800M |
| --- | ---: | ---: |
| B4c Suyama | 0/2 at 5.80 | 0/2 at 11.38 |
| Suyama-11 quotient | 0/2 at 5.81 | 0/2 at 11.53 |
| GKL4 quotient | 0/2 at 5.81 | 0/2 at 11.39 |
| Cd | 0/2 at 5.80 | 0/2 at 11.44 |
| Batch parameter 2 | 0/2 at 7.28 | 0/2 at 17.09 |
| Batch-square | 0/2 at 7.06 | 0/2 at 16.07 |
| JKL Edwards mapped | 0/2 at 5.76 | 1/2 at 7.52 |
| JKL Hessian translated | 0/2 at 8.22 | 0/2 at 21.18 |
| EECM 2-by-8 mapped | 0/2 at 5.77 | 0/2 at 11.36 |
| GMP-ECM 7.0.7 | 0/2 at 8.63 | 0/2 at 19.04 |

Mapped JKL Edwards finds the residue-one factor in stage two on
curve three in 1.466 CPU seconds. Its 12-curve miss on the other
case costs 6.049 seconds. All other cells exhaust 12 attempts.
This screen supports testing the deeper mapped Edwards recipe on
fresh inputs with a matched resource budget. The sample contains
40 settled batches and 471 paid attempts, with zero failed or
censored cells. The controller uses 213.021 wall and 211.620
aggregate child CPU seconds. See `family-regime-p30-r1` in the
local B4c receipts.

### 80-digit p30 and 100-digit p25 portfolio screen

On committed `72d2bf50`, ten recipes each run through the Factor
portfolio on four fresh inputs. The smaller factors at each width
cover both nonzero residues modulo three. Each call gets six
ordinary 200/7,700 curves and up to 12 wide curves. The 80-digit
wide tier uses 500K/400M with wheel 60,060 and block 5,760. The
100-digit tier uses 250K/130M with wheel 30,030 and block 2,160.
Variable-base arms use cubic RNS, batch arms use linear RNS, and
GMP-ECM uses its automatic continuation.

Cells give wall seconds for the whole bounded Factor call. The two
80-digit inputs finish in native SIQS in every arm. At 100 digits,
the curve ranks mark complete factorizations. The other 100-digit
calls exhaust both ECM tiers and return the original cofactor unresolved.

| Recipe | 80 p30, residue 1 | 80 p30, residue 2 | 100 p25, residue 1 | 100 p25, residue 2 |
| --- | ---: | ---: | ---: | ---: |
| B4c Suyama | 7.308 | 10.222 | 1.816 | 1.929 |
| Suyama-11 quotient | 7.237 | 10.754 | 1.822 | 1.826 |
| GKL4 quotient | 7.416 | 10.648 | 1.924 | 1.821 |
| Cd | 7.424 | 10.286 | 1.840 | 1.827 |
| Batch parameter 2 | 8.661 | 12.262 | 0.851, curve 4 | 2.308, curve 11 |
| Batch-square | 8.538 | 11.681 | 2.380 | 2.380 |
| JKL Edwards mapped | 7.383 | 10.477 | 1.928 | 1.917 |
| JKL Hessian translated | 9.576 | 12.393 | 3.324 | 3.044 |
| EECM 2-by-8 mapped | 7.497 | 10.497 | 1.929 | 1.918 |
| GMP-ECM 7.0.7 | 9.129 | 12.252 | 2.811 | 2.793 |

Each 80-digit input uses the same native SIQS recipe, seed, binary
and ten-thread configuration across arms. Suyama takes 2.593/2.613
seconds in ECM and GMP-ECM takes 4.548/4.588. The two 100-digit
batch-2 splits justify a fresh p25 trial with independently seeded
inputs and matched budgets. All 40 receipts reconstruct, with
zero validation failures or resource stops. The controller uses
241.909 wall and 1,209.678 aggregate child CPU seconds, with
308,445,184 B peak child RSS. Thermal readings were unavailable.
See `family-regime-gap-portfolio-r1` in the local B4c receipts.

### Longer 80-digit p30 curve-family screen

The `9d0fc474` image runs 11 recipes on two fresh 80-digit
semiprimes with 30-digit smaller factors, one per nonzero residue
modulo three. Each recipe receives up to 20 scalar starts at
500K/400M. Native variable-base recipes use cubic RNS with wheel
60,060 and block 5,760. Batch recipes use linear RNS. GMP-ECM
7.0.7 selects its own geometry. Cells show ECM CPU seconds,
including owner setup and actual work through the hit or miss.

| Recipe | Residue 1 | Residue 2 |
| --- | ---: | ---: |
| Suyama-11 quotient | 2.306, stage two at rank 11 | 4.159 |
| Author JKL Hessian | 4.941 | 0.805, stage two at rank 3 |
| JKL Edwards mapped | 4.109 | 4.172 |
| Independent Hessian | 4.967 | 4.968 |
| EECM 2-by-8 mapped | 4.091 | 4.098 |
| Ordinary Suyama | 4.129 | 4.119 |
| GKL4 quotient | 4.137 | 4.145 |
| Cd Kummer | 4.144 | 4.142 |
| Batch parameter 2 | 6.724 | 6.642 |
| Batch-square | 6.312 | 6.306 |
| GMP-ECM 7.0.7 | 7.612 | 7.623 |

Only Suyama-11 and the author Hessian catalogue split either input.
Their splits are on different roots. Both warrant a portfolio trial
against immediate SIQS and GMP-ECM on disjoint inputs.
This screen uses ECM alone and leaves the handoff payoff open.
The first run settles 14 cells and records eight pre-search failures
caused by resolving the adapter inside the committed archive. The
repair revalidates all 14 results and runs the eight blocked cells
against the same bridge by absolute path. The combined controller
charge is 110.857 wall and 109.960 child CPU seconds with peak child
RSS 101,056,512 B. All 22 final outcomes validate. The 60 thermal
queries record no warning. See `family-regime-80p30-depth-r1` and `-r2`.

### Complete 80-digit p30 calls with the longer allowance

Four disjoint 80-digit semiprimes with 30-digit smaller factors
compare the two candidates to standard Suyama, GMP-ECM and
immediate native SIQS. Two smaller factors fall in each nonzero
residue class modulo three. The ECM arms receive six ordinary
200/7,700 starts and up to 20 scalar starts at 500K/400M.
Native wide tiers use cubic RNS with wheel 60,060 and block
5,760. GMP-ECM 7.0.7 uses its own continuation. The table sums
actual Factor wall and CPU times over the four inputs.

| Policy | ECM splits | Factor wall | Factor CPU |
| --- | ---: | ---: | ---: |
| Immediate native SIQS | 0/4 | 25.906 s | 220.689 s |
| Author JKL Hessian | 1/4 | 38.129 s | 182.052 s |
| Suyama-11 quotient | 0/4 | 41.543 s | 234.794 s |
| Ordinary Suyama | 0/4 | 41.795 s | 234.578 s |
| GMP-ECM 7.0.7 | 0/4 | 56.596 s | 248.835 s |

Hessian splits one input in stage two at wide rank 17, on
author row 3296. The hit takes 4.375 s versus 6.375 s with
immediate SIQS. Its three misses bring the total wall above
immediate SIQS, which leads on those three inputs. Hessian
uses the least total CPU because its hit avoids one ten-worker
SIQS call. Each fallback agrees with the immediate arm's image,
recipe, seed and ten-thread configuration on the same input.
The first run validates the first SIQS control and stops when
the paired ARM64 ECM image is missing. The repair builds that
image from the same committed source, retains the control and
settles all 19 remaining calls. All 20 calls reconstruct with
zero censors. Combined controller cost is 215.867 wall and
1,132.378 child CPU seconds, with peak RSS 358,121,472 B.
All 42 thermal queries report no warning. See
`family-regime-80p30-depth-whole-r1` and `-r2`.

### Fixed-stream Hessian worker replay at 80-digit p30

The same four inputs and the same 20 author-catalogue
assignments replay through one and four native polynomial
workers. Both routes supply the same checked chart packet
to the normal budget loop, using the 500K/400M bounds and
unchanged short prefix. Immediate native SIQS runs again
on each input. Times sum all four Factor calls in seconds.

| Policy | Factor wall | Factor CPU | ECM wall |
| --- | ---: | ---: | ---: |
| Immediate native SIQS | 25.508 | 223.772 | 0.036 |
| Hessian, one worker | 38.643 | 184.776 | 19.800 |
| Hessian, four workers | 25.709 | 192.607 | 6.435 |

Both Hessian arms recover the same factor in stage two
at rank 17. The complete hit drops from 4.367 to 1.722 s.
The four-lane hit charges 124,629 discarded outer actions
and 656,135,551 discarded polynomial units. Each paired call
agrees in accepted work, settled starts and factor outcome.
The three four-lane misses take 1.476–1.680 s in ECM and
then use the same per-input SIQS image, recipe, seed and
thread count as immediate handoff. Four workers bring the
aggregate wall close to immediate SIQS on this replay. The
sample reuses the selection inputs and leaves the fresh
portfolio ranking open. All 12 calls validate. Controller
cost is 93.786 wall and 604.946 child CPU seconds, peak RSS
369,246,208 B, with no warnings in 24 thermal queries. See
`hessian-p30-topology-r1`.

### Fresh four-worker portfolios at 80-digit p30

Six disjoint inputs contain 30-digit smaller factors, three
in each nonzero residue class modulo three. Every ECM policy
keeps six short scalar starts and up to 20 wide starts at
500K/400M. Factor runs four native polynomial lanes on both
families. The GMP-ECM 7.0.7 wide tier uses four independent
reference processes with automatic continuation. The controls
reuse the same native SIQS configuration, image and seed per
input whenever they hand off. Times sum all six Factor calls.

| Policy | ECM splits | Factor wall | Factor CPU |
| --- | ---: | ---: | ---: |
| Immediate native SIQS | 0/6 | 42.152 s | 371.468 s |
| Four-worker author Hessian | 1/6 | 44.550 s | 342.984 s |
| Four-worker ordinary Suyama | 0/6 | 50.484 s | 403.869 s |
| Four-process GMP-ECM | 0/6 | 56.652 s | 431.379 s |

Hessian splits one input in stage two at rank 20, using
author row 1995 and no discarded actions. That call takes
1.807 s versus 7.193 s for immediate SIQS. The other five
Hessian calls spend 1.413–1.757 s in ECM and then finish in
SIQS. Immediate SIQS leads those five and aggregate wall.
Hessian uses the least aggregate CPU. This confirmation
supports immediate handoff for latency at the tested depth
and leaves other numerical allowances open. The 24 complete
calls reconstruct. Controller cost is 201.552 wall and
1,557.109 child CPU seconds, peak RSS 368,787,456 B. All 48
thermal queries report no warning. See `hessian-p30-fresh-r1`.

### Shorter bounds on the observed 80-digit Hessian hits

Replay three earlier stage-two hits from author rows 4390,
3296 and 1995, plus one verified miss. Lowering B2 also uses
the existing 30,030/2,160 geometry for the shorter interval.
The 400M controls use 60,060/5,760. Each replay runs the same
curve and starting point on the original composite.

| B1 | B2 | Historical hits preserved | CPU on fixed miss |
| ---: | ---: | ---: | ---: |
| 500K | 400M | 3/3 | 0.267 s |
| 500K | 130M | 3/3 | 0.218 s |
| 250K | 400M | 2/3 | 0.182 s |
| 250K | 130M | 2/3 | 0.137 s |

The 500K/130M recipe recovers all three exact factors and
cuts nearly one fifth of the fixed miss cost. Both 250K
recipes miss row 3296. The shorter B2 advances as a candidate
for a new independently seeded allowance comparison. The
selected single-curve replays leave population yield and
complete portfolio cost open. All 16 results reconstruct.
Controller cost is 4.752 wall and 4.589 child CPU seconds,
peak RSS 72,581,120 B. See `hessian-p30-bounds-replay-r1`.

### Fresh matched Hessian continuation bounds at 80-digit p30

Six independent composites with 30-digit smaller factors
compare `B2=130M` and `B2=400M` at `B1=500K`. Both ECM
arms run the same six short scalar starts and the same ordered
20 author-catalogue entries on four wide lanes. The respective
stage-two wheel and block sizes are 30,030/2,160 and 60,060/5,760.
The per-input SIQS image, recipe, seed and thread count match
whenever handoff occurs. The table sums six complete Factor calls.

| Policy | ECM splits | Factor wall | Factor CPU | ECM wall |
| --- | ---: | ---: | ---: | ---: |
| Immediate native SIQS | 0/6 | 38.234 s | 331.998 s | 0.054 s |
| Hessian at 130M | 1/6 | 40.084 s | 310.216 s | 7.399 s |
| Hessian at 400M | 1/6 | 41.541 s | 314.824 s | 8.948 s |

Both ECM arms recover the same stage-two factor at rank seven
on author row 1296. The complete hit takes 0.678 versus 0.785 s.
The shorter continuation lowers whole wall on each paired call.
It lowers discarded polynomial work on the hit from 218,711,681
to 151,302,692 units, while both arms charge 41,543 discarded
outer actions. Immediate SIQS leads wall on the other five
inputs and in aggregate. All 18 calls reconstruct without
censoring. Controller cost is 125.671 wall and 962.641 child CPU
seconds, peak RSS 364,969,984 B. All 36 thermal queries report
no warning. See `hessian-p30-bounds-fresh-r1`.

### Same-curve Hessian representations

Two independently generated Hessian starts per modulus run
on one balanced composite at each of 60, 70, 80, 90 and 100
digits. All three execution paths use the same full stage-one
prime powers at B1=25K and the same cubic RNS continuation
at B2=13M, with wheel 6,930 and block 720. The first path maps
the start and runs translated x-only PRAC. The other two
run the original Hessian coordinates through the F2 full-point
windowed or precomputed stage one and map its output into F3.

All ten matched starts exhaust both stages. Their translated
projective points agree modulo the input and their stage-two
remainder hashes match. Each cell shows CPU seconds for both
curves, including the method's local setup and release.

| Modulus digits | Translated PRAC | Full-point windowed | Full-point precomputed |
| ---: | ---: | ---: | ---: |
| 60 | 0.040 | 0.554 | 0.972 |
| 70 | 0.044 | 0.561 | 0.979 |
| 80 | 0.051 | 0.583 | 1.001 |
| 90 | 0.054 | 0.595 | 1.029 |
| 100 | 0.064 | 0.622 | 1.039 |

The first study stopped at 70 digits because the existing F2
map certifies only cube roots up to 1,024. The revised benchmark
checks the exact cube and supplies `(hX, Y, Z)` to the same
native converter with unit scale when `a = h³` exceeds that
domain. This preserves the original full-point stage-one
calculations. The guard and rare recovery outside the existing
F2 catalogue still need their own evidence. The measured
translated path uses roughly one tenth to one fourteenth of
the CPU of the faster full-point path. This result applies
to the tested implementations and miss bounds. The two stages
use the same mathematical work for each matched start.
Combined controller cost is 16.553 wall and 16.054 child CPU
seconds, peak RSS 108,019,712 B, with no warnings in 40
thermal queries. See `hessian-representation-r1` and `-r2`.

### Broad 60-digit p25 and 100-digit p20 portfolio screen

On committed `6b4de20a`, four independent inputs per stratum
cover both nonzero smaller-factor residues modulo three. All ten
recipes get six prefix curves at 200/7,700 and at most 12 wide
curves. The 60-digit wide tier uses 80K/13M. The 100-digit
tier uses 80K/130M. Automatic B4a runs its own tier policy.
GMP-ECM 7.0.7 uses its automatic continuation geometry. The
catalogue adapters were rebuilt and checked on the same source. The tabulated elapsed times are aggregate API call wall
times, including bounded misses.

| Recipe | 60 p25 ECM splits | 60 p25 wall | 100 p20 complete | 100 p20 wall |
| --- | ---: | ---: | ---: | ---: |
| Immediate native SIQS | 0/4 | 0.927 s | — | — |
| Automatic B4a | 0/4 | 3.707 s | 1/4 | 3.221 s |
| Ordinary Suyama | 0/4 | 2.416 s | 3/4 | 1.966 s |
| Suyama-11 quotient | 1/4 | 2.468 s | 3/4 | 2.109 s |
| GKL4 quotient | 0/4 | 2.471 s | 3/4 | 2.284 s |
| Cd Kummer | 0/4 | 2.461 s | 2/4 | 3.749 s |
| Batch parameter 2 | 0/4 | 3.113 s | 2/4 | 5.274 s |
| Batch-square | 0/4 | 3.018 s | 2/4 | 3.826 s |
| JKL Edwards mapped | 0/4 | 2.425 s | 4/4 | 3.324 s |
| JKL Hessian translated | 1/4 | 3.117 s | 3/4 | 3.764 s |
| EECM 2-by-8 mapped | 0/4 | 2.420 s | 2/4 | 2.953 s |
| GMP-ECM 7.0.7 | 0/4 | 3.285 s | 3/4 | 2.505 s |

All 48 calls at 60 digits complete. Native SIQS misses from ECM
use the same seed, worker count, recipe and binary as immediate
SIQS on each input. Suyama-11 and Hessian split in rounds eight
and five of the wide tier. Neither split repays the measured
portfolio cost. JKL Edwards is the only 100-digit recipe to
finish all four, at settled wide ranks 8, 12, 2 and 10.
Ordinary Suyama and GMP-ECM agree on successes and ranks on
these four cases. Exact reconstruction and known-factor checks
pass across all 92 cells without resource stops. The controller
uses 87.296 wall and 151.591 child CPU seconds. All 184 thermal
queries report no warning. This is a fixed-recipe screen.

### Shallow family portfolios on balanced 60-digit p30 inputs

The checked `508511e8` image runs 13 arms on four fresh
balanced semiprimes with two smaller factors in each nonzero
residue modulo three. The eleven explicit ECM policies use
six 200/7,700 starts and six 10K/554K starts at wheel 630 and
block 72 where applicable. Automatic B4a uses its own
pretesting policy. Immediate native SIQS runs without ECM.
All 52 calls complete through the same native SIQS binary,
recipe and worker count. The explicitly matched arms also
share the native SIQS seed on each input. Every explicit ECM
policy exhausts both allowances.

| Policy | Total Factor wall | Total Factor CPU |
| --- | ---: | ---: |
| Immediate native SIQS | 0.932 s | 4.265 s |
| GMP-ECM 7.0.7 | 1.030 s | 4.435 s |
| Batch-square | 1.177 s | 4.574 s |
| Batch parameter 2 | 1.181 s | 4.570 s |
| Ordinary Suyama | 1.189 s | 4.602 s |
| EECM 2-by-8 mapped | 1.203 s | 4.588 s |
| JKL Edwards mapped | 1.214 s | 4.636 s |
| Independent Hessian | 1.219 s | 4.618 s |
| Suyama-11 quotient | 1.242 s | 4.660 s |
| GKL4 quotient | 1.244 s | 4.654 s |
| Cd Kummer | 1.250 s | 4.662 s |
| Author Hessian | 1.296 s | 4.717 s |
| Automatic B4a | 3.683 s | 16.469 s |

Immediate native SIQS has the lowest aggregate wall and CPU.
This prices shallow pretesting at the measured fallback
cost. Controller cost is 29.806 wall and 82.866 child CPU
seconds, with 128,892,928 B peak child RSS. See
`family-regime-60p30-whole-r1`.

### Local bounds refinement at 100 digits with p20 factors

Four new inputs cover both nonzero residues modulo three.
Suyama, Suyama-11 quotient, mapped JKL Edwards, and GMP-ECM
price four nearby bound pairs. Each recipe keeps the same 12
curve assignments across bounds. Factor's cubic RNS geometry
is fixed at wheel 30,030 and block 2,160. GMP-ECM selects its
own stage-two geometry.

Cells give ECM splits out of four and total CPU seconds.

| Recipe | 50K/40M | 50K/130M | 80K/40M | 80K/130M |
| --- | ---: | ---: | ---: | ---: |
| Ordinary Suyama | 3 at 1.919 | 3 at 2.609 | 3 at 2.179 | 3 at 2.872 |
| GMP-ECM 7.0.7 | 3 at 1.940 | 3 at 3.342 | 3 at 2.467 | 3 at 3.864 |
| Suyama-11 quotient | 1 at 2.758 | 1 at 3.797 | 2 at 2.957 | 2 at 3.905 |
| JKL Edwards mapped | 0 at 2.943 | 1 at 4.108 | 1 at 3.184 | 2 at 4.249 |

Suyama and GMP-ECM recover the same factors at the same
ranks and stages at all four settings. The lower bounds give
the cheapest observed Suyama recipe. Suyama-11 finds the
factor missed by the other three families. Its 80K/40M recipe
finds both observed Suyama-11 splits at lower cost than 80K/130M. JKL needs 80K/130M to
retain both its stage-two splits in this panel. The different
outcomes from the bounded portfolio screen illustrate why
curve coverage needs disjoint confirmation. All 64 ECM batches
reconstruct with no resource stops or thermal warnings.
Controller cost is 59.814 wall and 59.310 CPU seconds.

### Broad 70-digit p20 and p25 portfolio screen

Two inputs per smaller-factor width cover the two nonzero
residues modulo three. The checked `f59edbe6` archive supplies
the ECM and SIQS owners. The ten numerical recipes use six
200/7,700 prefix attempts and up to twelve wide attempts.
The p20 wide bounds are 80K/13M and the p25 bounds 250K/130M.
The GMP-ECM reference selects its continuation internally.
Automatic B4a and immediate native SIQS use their own policies.
Misses use the same SIQS image and worker count. B4a derives its
SIQS seed through its incumbent schedule. The other arms agree
on the per-input SIQS seed.

Each cell is complete Factor wall time in seconds. Parenthesized
numbers identify the wide ECM split rank. All other calls
complete through native SIQS.

| Recipe | p20, mod 3 = 1 | p20, mod 3 = 2 | p25, mod 3 = 1 | p25, mod 3 = 2 |
| --- | ---: | ---: | ---: | ---: |
| Immediate native SIQS | 1.047 | 1.292 | 0.747 | 1.009 |
| Automatic B4a | 1.326 | 1.517 | 0.957 | 1.253 |
| Ordinary Suyama | 1.466 | 1.651 | 1.021 (10) | 2.143 |
| Suyama-11 quotient | 1.695 | 0.391 (9) | 1.903 | 2.141 |
| GKL4 quotient | 0.139 (1) | 1.721 | 1.951 | 2.164 |
| Cd Kummer | 0.384 (9) | 0.334 (7) | 1.924 | 2.215 |
| Batch parameter 2 | 0.331 (5) | 1.800 | 1.247 (8) | 2.742 |
| Batch-square | 1.617 | 1.862 | 2.491 | 2.671 |
| JKL Edwards mapped | 0.376 (9) | 1.689 | 1.957 | 2.136 |
| JKL Hessian translated | 1.784 | 1.988 | 2.813 | 3.066 |
| EECM 2-by-8 mapped | 1.459 | 1.710 | 1.890 | 2.120 |
| GMP-ECM 7.0.7 | 1.659 | 1.960 | 1.705 (10) | 2.950 |

Cd splits both p20 inputs. GKL4 wins the first p20 input,
where it splits on its first wide curve. Immediate SIQS leads
both p25 inputs even where ECM finds the factor. These outcomes
screen useful bounds and quota neighbors. All 48 calls return
the checked factors with zero resource stops or thermal warnings.
Controller cost is 93.511 wall and 358.432 child CPU seconds.
See `family-regime-70-r1` in the local B4c receipts.

Four additional 70-digit p20 inputs compare stage-one bounds of
25K and 80K at B2=13M. The twelve assigned starts per input and
family are held fixed across bounds. Cells give successful
ECM splits and aggregate CPU seconds for the four batches.

| Recipe | 25K / 13M | 80K / 13M |
| --- | ---: | ---: |
| Ordinary Suyama | 0/4 at 1.122 | 2/4 at 1.194 |
| Suyama-11 quotient | 3/4 at 0.946 | 3/4 at 1.277 |
| GKL4 quotient | 0/4 at 1.173 | 2/4 at 1.389 |
| Cd Kummer | 2/4 at 0.953 | 3/4 at 1.307 |
| JKL Edwards mapped | 3/4 at 0.861 | 3/4 at 1.213 |
| GMP-ECM 7.0.7 | 0/4 at 1.274 | 2/4 at 1.712 |

Mapped JKL and Suyama-11 retain their factor and curve rank
at the lower bound. Their misses differ. Cd splits three at
80K, including one additional split on curve twelve. The
low-bound JKL and Suyama-11 recipes and the 80K Cd recipe
advance to independent portfolio comparison. All 48 batches
settle without resource stops or thermal warnings. Controller
cost is 23.820 wall and 23.400 child CPU seconds.

### Fresh 70-digit recipes at comparable ECM CPU cost

Eight new p20 inputs and two p25 guards use frozen p20 recipes.
A measured twelve-curve miss prices each wide quota at roughly
0.4 serial CPU seconds. The candidate tiers follow six ordinary
200/7,700 curves. B2 is 13M in the wide tier. Automatic B4a
uses its incumbent schedule.

Totals are seconds across the eight p20 inputs. Every run
completes, including SIQS fallback on each ECM miss. Process
wall includes interpreter startup, imports and shutdown.

| Recipe | B1 / wide quota | ECM splits | Factor call wall | Process wall | Factor call CPU |
| --- | ---: | ---: | ---: | ---: | ---: |
| Immediate native SIQS | — | 0/8 | 8.146 | 10.136 | 63.522 |
| Automatic B4a | incumbent | 0/8 | 9.736 | 11.747 | 64.744 |
| Ordinary Suyama | 80K / 12 | 6/8 | 4.375 | 6.378 | 18.473 |
| Suyama-11 quotient | 25K / 16 | 4/8 | 6.676 | 8.702 | 33.233 |
| Cd Kummer | 80K / 12 | 2/8 | 8.951 | 10.972 | 49.912 |
| JKL Edwards mapped | 25K / 18 | 1/8 | 10.232 | 12.276 | 57.998 |
| GMP-ECM 7.0.7 | 80K / 8 | 1/8 | 10.272 | 12.292 | 59.116 |

Ordinary Suyama leads immediate SIQS on six p20 inputs and
loses by up to 0.398 s on the other two. On the p25 guards,
Suyama finds one factor and uses 1.784 s combined versus
1.966 s for immediate SIQS, with a loss on the miss. The
other recipes miss both guards and cost 2.371–2.765 s.
Except for automatic B4a, the missed-search arms share
each input's native SIQS seed, recipe and image. Different
ECM quotas and bounds change the curve streams. These data
select a candidate for further tuning on independent and
unenriched inputs. All 70 exact calls settle without resource
stops or thermal warnings. Controller cost is 94.239 wall
and 470.845 child CPU seconds.

A replay gives ordinary Suyama and GMP-ECM the same six
prefix and twelve wide starts at the same nominal bounds.
They find the same six factors at matching ranks and both
miss the other two. B4c/GMP-ECM aggregate elapsed time is
4.225/5.012 s for the complete calls and 1.887/2.672 s for
their ECM phases. B4c whole-call time is 11–29% lower across
the individual pairs. GMP-ECM selects its own continuation,
so the comparison matches assignments and outcomes across
complete implementations. The hit-count gap in the
unequal-quota run disappears with identical starts and
quotas. The 16 replay calls use 13.521 wall and 41.108 child
CPU seconds with no resource stops or thermal warnings.

### Matched Suyama prefixes before native SIQS at 70 digits

A disjoint panel uses the same six cheap curves and a twelve-curve
80K/13M assignment stream. The shorter policy stops after eight
wide curves on a cofactor admitted to native SIQS. All reached
prefixes and matching early hits agree. Both ECM variants share
the immediate policy's SIQS recipe and seed when they hand off the
same target.

Cells give total Factor call wall seconds. Parenthesized values
are ECM splits on the first admitted target.

| Panel | Immediate SIQS | Eight wide curves | Twelve wide curves |
| --- | ---: | ---: | ---: |
| Eight p20 | 7.522 (0) | 7.578 (2) | 6.559 (4) |
| Four p25 | 3.759 (0) | 3.742 (1) | 3.100 (2) |
| Two p30 | 1.781 (0) | 2.341 (0) | 2.582 (0) |

The shorter prefix forgoes two p20 splits at ranks ten and
eleven and a p25 split at rank ten. All fourteen semiprimes
complete with every policy. The tested p30 bounds make no
splits and miss costs favor immediate SIQS on those two cases.

The same experiment observes 128 uniform 70-digit inputs at
their first ECM boundary. Five admit native SIQS, 93 reach
other ECM cofactors and 30 finish in preprocessing. Immediate
SIQS completes all four sampled admissions. Both ECM prefixes
complete three. On the fourth, they split the 70-digit
cofactor and Python SIQS hits the 384 MiB limit on its
57-digit descendant. One cheap-exit guard preserves its
preprocessing route. All 57 calls reconstruct, including
both memory stops. The controller uses 73.167 wall and
346.647 child CPU seconds with no thermal warnings.

A benchmark-only policy composes the existing root pretest
with immediate native SIQS on supported 49–63-digit children.
On the observed parent, the stock ECM replay stops at the
same memory limit. Both composed prefixes preserve the root
starts and split while completing through the 57-digit
native numeric recipe in 0.303–0.308 s. Immediate SIQS on the
parent takes 1.265 s. The child alone takes 0.116 s. A second
root preserves its unaffected ECM route. The replay establishes
feasibility on this observed descendant.

On a disjoint panel, a boundary census finds six native
admissions among 320 uniform 70-digit draws and 17 among
18 generated three-prime inputs. All six uniform admissions
and the first eight enriched admissions enter the paired
comparison. Separate prime and preprocessing guards finish
through their original paths.

| Panel and policy | Complete | Aggregate Factor wall | Aggregate Factor CPU |
| --- | ---: | ---: | ---: |
| Uniform, root plus smaller child | 6/6 | 2.471 s | 7.641 s |
| Uniform, stock root pretest | 5/6 | 3.528 s | 8.674 s |
| Uniform, immediate root SIQS | 5/6 | 6.487 s | 43.771 s |
| Enriched, root plus smaller child | 8/8 | 2.522 s | 4.591 s |
| Enriched, stock root pretest | 5/8 | 5.455 s | 6.515 s |
| Enriched, immediate root SIQS | 6/8 | 11.409 s | 68.504 s |

The provisional policy changes the route of ten 51–59-digit
descendants and keeps each initial ECM assignment and outcome.
An enriched case takes 0.353 s with the child handoff versus
0.243 s with the stock route, which finds a child factor in ECM.
The uniform rows report the admitted subset of the full census.
All 48 runs reconstruct. The controller uses 57.988 wall and
165.203 child CPU seconds with no thermal warnings.

### Shorter stage two at 70 digits

On the fourteen fixed-start prefix cases, retain B1=80K,
the same twelve wide assignments and the cubic polynomial
geometry. B2=3.25M and 6.5M retain five of six splits found
at 13M, including two of the three late splits. Both miss the
same p20 split on curve ten. Twelve-curve miss median CPU
is 0.315, 0.345 and 0.395 s at 3.25M, 6.5M and 13M.
All 42 paid batches settle on exact factors or checked misses.

On eight fresh p20 inputs, 3.25M and 13M retain the same
three ECM splits. Their complete wall totals are 7.522 and
8.071 s, compared with 7.910 s for immediate native SIQS.
Both bounds miss all four fresh p25 inputs. Complete totals
are 4.913 and 5.224 s, compared with 3.632 s for immediate
SIQS. The trials use identical curve starts under both bounds
and the same native SIQS owner and seed where reached. All
36 complete calls reconstruct. The fixed-start and portfolio
controllers use 19.638 and 46.627 wall seconds, respectively.

### CPU-priced 70-digit p30 handoff screen

Four fresh 70-digit semiprimes with 30-digit smaller factors,
two in each nonzero residue class modulo three, run at the
committed `258d359d` executable checkpoint. Each recipe uses
six 200/7,700 prefix attempts and a quota priced near 0.45
serial ECM CPU seconds at 250K/130M. Two four-curve balanced
misses set each quota. Expected full-miss CPU is 0.40–0.53 s
across the recipes. GMP-ECM selects its own continuation.
Hessian and GKL4 both split the first balanced modulus in
stage two, at ranks one and four. A supplemental run retains
those factors and supplies a new balanced modulus for the
second full-miss price of both recipes.

| Recipe | Wide quota | Aggregate Factor wall | Aggregate Factor CPU |
| --- | ---: | ---: | ---: |
| Immediate native SIQS | — | 4.009 s | 31.076 s |
| Automatic B4a | incumbent | 4.732 s | 31.298 s |
| JKL Edwards mapped | 4 | 5.614 s | 32.641 s |
| Ordinary Suyama | 4 | 5.621 s | 32.708 s |
| Suyama-11 quotient | 4 | 5.653 s | 32.442 s |
| Cd Kummer | 4 | 5.665 s | 32.264 s |
| Batch-square | 3 | 5.721 s | 32.530 s |
| GKL4 quotient | 4 | 5.747 s | 32.221 s |
| Batch parameter 2 | 3 | 5.841 s | 32.950 s |
| EECM 2-by-8 mapped | 5 | 5.979 s | 32.873 s |
| GMP-ECM 7.0.7 | 3 | 5.979 s | 32.942 s |
| JKL Hessian translated | 3 | 6.345 s | 32.604 s |

All 52 Factor calls complete through native SIQS, with zero
ECM splits, exact reconstruction and no resource stops. The
repeat immediate control for GKL4 and Hessian takes 4.113 s
wall and 30.885 s CPU. Each input keeps the same SIQS recipe,
image and ten-thread count. Automatic B4a uses its incumbent
fallback seed and all other arms share the immediate seed.
Immediate SIQS leads on each input at the tested allowance.
The controllers use 78.847/20.894 wall and 347.155/100.261
child CPU seconds. All 148 thermal samples report no warning.
See `family-regime-70p30-priced-r1` and
`family-regime-70p30-miss-extension-r1` in the local receipts.

### Matched JKL Edwards representations through stage one

On the same committed image, two balanced moduli each at 60,
80 and 100 digits take four identical ordered starts from the
JKL author catalogue. Compare the F2 full-point twisted
Edwards owner using precomputed chains with the B4c x-only mapped
Montgomery PRAC owner. Both cover the maximal prime powers through
25,000. Stage one reaches the same a24 and projective x-coordinate
on every curve. Both routes report all 24 misses.

| Width | Mapped four-curve batch | Full-point four-curve batch |
| --- | ---: | ---: |
| 60 digits | 0.054–0.055 s | 1.61–1.63 s |
| 80 digits | 0.061–0.063 s | 1.66–1.68 s |
| 100 digits | 0.068–0.069 s | 1.72–1.73 s |

Times include each owner's setup and cleanup. The difference
covers the chain strategy, arithmetic, and orchestration of
these implementations. The comparison stops at the projective
stage-one export. All 12 batches settle exactly. The controller
charges 11.844 wall and 11.726 child CPU seconds with no thermal
warning. Keep mapped PRAC as the current JKL stage-one route.

The earlier `same-edwards-r2` prototype held three author starts
fixed through both ECM stages at 80K/13M. One 60-digit stage-two
hit and two 80-digit misses agree across mapped PRAC and full-point
Lucas, precomputed-chain and window strategies. All stage-one
points and F3 output hashes agree. Mapped per-curve CPU is
0.043–0.057 s. The fastest full-point option in this trial,
windowed stage one followed by F3, uses 0.514–0.741 s. The
controller uses 15.876 wall and 15.070 child CPU seconds.

A prototype supplies the same ordered Edwards starts through
the native curve-source API. Affine and projective setup agree
with the existing per-curve bridge on four eight-curve
misses, a stage-two recovery and two nonunit-guard fixtures.
Terminal stage-one projections and both work counters match.
Projective setup removes one modular inverse and moves chart
setup into C, with initialized-search CPU within 0.9% of the
bridge in all five numerical comparisons. The prototype
remains isolated pending a reason to integrate its additional
catalogue transport and resume state.

#### Packaged native Edwards source

Commit `1dd49f77` adds the explicit `--edwards-source`
image. The source consumes ordered twisted Edwards
records in C and maps each reached point on the same
scalar or pthread ECM owner. The Montgomery x-coordinate
stays projective, omitting the point inversion. Each
native setup is charged and uses the same guard order
as the checked affine mapper.

Both arms use the new checked ARM64 image on the same
twelve 70-digit p20 inputs from the short family race.
The four Edwards starts, 25K/13M bounds, cubic RNS,
and per-input SIQS recipes and seeds are fixed. The
control maps the records into affine Montgomery packets
in Python. The candidate supplies the original coordinates
to the native source.

| Setup | Complete calls | Whole Factor wall / CPU | ECM wall | Median Python packing CPU |
| --- | ---: | ---: | ---: | ---: |
| Affine packet | 12/12 | 18.451 / 132.539 s | 0.428 s | 255 microseconds |
| Native source | 12/12 | 19.159 / 136.668 s | 0.452 s | 18.5 microseconds |

Both recover the same two stage-two factors at ranks
one and four. All accepted polynomial work and
handoffs agree. The new source removes four Python
mapping actions in every pair with the same accepted
native work. The paired mean whole-wall saving is
−59 ms with a 95% interval of −143 to 11 ms.
The change delivers the native source path with whole-call
performance unresolved on this replay.

The committed-only check builds both optional images,
retains the 30 prior native assets by hash, and passes
41 focused tests, lint, 329 benchmark imports and a
direct C API probe under UBSan. An initial probe requested
an unsupported 20 ms slice. The corrected harness
reuses the exact builds and checks a supported slice.
The two focused runs charge 5.324/4.950 and
9.108/8.466 controller wall/child CPU seconds.
The committed-only full suite runs 2,278 tests with
41 optional skips and verifies all 36 build assets.
It charges 429.439 wall and 743.971 child CPU seconds.

A fresh process resumes a paid four-record prefix to
the exact stage-two factor with the same 61 actions as
a fresh search. It rejects a changed record. One
retained owner also rebinds at 60, 80, and 100 digits,
matching the affine control on six independent inputs
and a repeat of the first modulus. Those cases include
a stage-two split and charged polynomial misses.
The timing and resume controllers use 48.195/278.908
and 0.975/1.992 wall/child CPU seconds. All recorded
thermal queries report no warning. See
`edwards-source-package-whole-r1` and
`edwards-source-process-resume-r1`.

#### Short doubling coefficient in mapped PRAC

A separate doubling prototype uses a reduced positive ratio
for a24, scaling both result coordinates by its denominator
divided by the limb radix. Two one-word Montgomery reductions
replace the full coefficient product. The ratio fits the
tested bound on 408 of the 700 released author curves. Across
two inputs per width, exact projective and residue checks
pass, including three moduli near the 4-, 5-, and 6-limb
headroom boundary under UBSan. Isolated doubling CPU improves
by 4.9–5.4% on the 80-digit samples and 7.2–7.5% at 100 digits.
The 60-digit samples use 0.8–1.3% more CPU.

The complete-curve trial feeds identical starts to the native
PRAC and cubic RNS owners. Six of eight starts per modulus
can use the ratio. Across six balanced moduli, stage-one
points, factors, saturation, ECM actions, and F3 work match.
A retained 100-digit p20 start recovers the same stage-two
factor. UBSan rejects invalid ratios and accepts a subsequent
valid start on the same owner. Complete-batch median CPU
changes range from 0.8% lower to 0.2% higher. The 100-digit
medians fall by about 0.3%. The committed formula remains the
control. All 56 batches settle. Controller cost is 40.487 wall
and 39.123 child CPU seconds, with no thermal warning.

On the 100-digit 80K/130M miss batch, 1,139 of 1,544 baseline
CPU stacks include polynomial stage two and 388 include PRAC.
Those stacks include product-tree construction, transposed
evaluation and RNS transforms. Native snapshots retain about
8.25 MB under the wide owner, with 4.55 MB in tree construction
and 1.99 MB under transforms. These paths overlap. The native
allocations disappear after closing the owner. Reachable PyPy
objects stay close to 24.74 MB. Sampled CPU stays within 1%
of clean, while allocation tracing adds about 10%. The matched
clean run uses 2.839 versus 2.857 CPU seconds for four batches.

An isolated tree evaluator reads immutable parent segments
and reciprocal prefixes directly. It agrees with a Horner
oracle on 18,468 values under UBSan, across ordinary and scaled
descent, all layouts, and odd and even trees. The 80- and
100-digit batches record 568,320 fewer coefficient-copy work
units each, with identical factors and outer ECM actions. The
matched medians at those widths remain within 0.5% of control.
The prototype stays out of the committed path.

### Lazy pointwise multiplication in the RNS transform

The binary butterflies leave residues below twice the prime.
With primes below 2^62, a pointwise Montgomery product can
keep that same range. Both inverse paths already accept it.
The prototype removes three conditional corrections per
product. Under UBSan, 49,152 raw products agree with the
independent modular relation, including redundant boundary
inputs. All 42 complete mapped batches agree on factors,
points, and both paid-work counters. Complete-batch CPU at
80 and 100 digits is 0.5–0.9% lower in the initial panel.

A separate native confirmation uses six fresh ordinary Suyama
moduli and a complete four-worker 100-digit p30 replay. At 80
and 100 digits the four fresh batch medians are 0.29–0.41%
lower in CPU, with identical useful work. One 60-digit pair
has an outlier at 2.78× wall and 1.16× CPU. The other three
60-digit pairs fall within 0.9% of the control in CPU.
Both complete p30 replays recover the same factor at the same
curve and paid work. Their new-to-old wall ratios are 1.100
and 0.988, and CPU ratios are 1.034 and 0.986. These samples
leave whole-factor performance uncertain. The confirmation
cost is 42.603 wall and 98.680 child CPU seconds.

A second prototype carries the same redundant range through
the mixed radix-three butterfly. An independent three-point
DFT verifies 98,304 forward and inverse triples under UBSan.
Compared with the pointwise-only prototype, the complete
mapped 100-digit batches save another 0.4–0.7% CPU. The
60- and 80-digit mapped medians are within 0.2% of that
control, with the same exact outputs and arithmetic work.

Against stock on six further Suyama roots, the combined
prototype saves 0.4–0.6% median CPU at 80 and 100 digits.
The first 60-digit candidate call again has an isolated
outlier. The next five pairs are within 1.5% in CPU.
Two complete replays of a second 100-digit p30 case recover
the same factor with 9,594,692 work units in all four calls.
The new-to-old ratios are 1.048 and 0.986 wall, and 1.025 and
0.985 CPU. The existing transform remains the selected path.
The combined confirmation uses 52.754 wall and 134.235 child
CPU seconds. Thermal queries report no warnings.

Two separately built images per arm isolate first-load cost on
the same six-curve 60-digit miss. The first dynamic-library load
takes 148–280 ms across stock and candidate images. The later
loads in fresh processes take 0.7–5 ms. Each first curve batch
takes 185–193 ms and each subsequent batch 171–173 ms, with
identical factor outcomes and work counters throughout. The
initial wall outlier is concentrated in dynamic loading. The
12 checks and four builds use 12.329 wall and 9.808 child CPU
seconds with no thermal warning.

### Fresh 100-digit p25 recipes at comparable CPU cost

Eight further independent 100-digit p25 inputs use six prefix
curves at 200/7,700 and the same wide bounds, 250K/130M. Four
smaller factors are 1 modulo three and four are 2. The earlier
panel prices a frozen quota per recipe for an estimated 3.7
CPU seconds on a full serial miss. Wide continuation uses the
same settings as the preceding 100-digit screen.

| Recipe | Wide quota | Complete | Median miss CPU | Total CPU |
| --- | ---: | ---: | ---: | ---: |
| B4c Suyama | 24 | 4/8 | 3.508 s | 20.451 s |
| Suyama-11 quotient | 24 | 3/8 | 3.530 s | 21.948 s |
| JKL Edwards mapped | 22 | 1/8 | 3.355 s | 25.941 s |
| Batch parameter 2 | 18 | 3/8 | 3.718 s | 26.888 s |
| GMP-ECM 7.0.7 | 16 | 5/8 | 3.705 s | 22.305 s |

GMP-ECM completes two inputs that B4c Suyama leaves unresolved.
B4c Suyama completes one that GMP-ECM leaves unresolved. One
input is solved only by batch-2, on curve 17. Batch-2's two
wins in the previous screen justify retaining it as a challenger.
This panel favors ordinary Suyama as the B4c control for further
p25 bounds tuning. The recipes use different assignments and
continuation geometry. Forty bounded calls reconstruct and
there are no resource stops. Thermal readings were unavailable.
The controller uses 124.160 wall and 123.948 aggregate child
CPU seconds, with 90,406,912 B peak child RSS. See
`p25-family-budget-r1` in the local B4c receipts.

### Retained F3 wheel offsets

The continuation computes the coprime offset table once per
wheel and retains it across curves on the same owner. UBSan
checks 284 cases against independently enumerated offsets,
including alternating wheels and failed imports. In the initial
six-curve prototype, median CPU after the first image load is
0.2%, 0.3% and 0.6% lower at 60, 80 and 100 digits. Outer ECM
actions and outcomes agree. The integrated version retains
the original logical polynomial work counter across lane counts.

Two four-worker 100-digit p30 pairs recover the same factors
with the same outer ECM work. Candidate/control complete wall
ratios are 1.059 and 0.979, with CPU ratios 1.010 and 0.977.
The repeated pairs leave a whole-call gain unresolved. The
batch and whole controllers consume 20.282/30.234 wall and
26.591/105.348 child CPU seconds.

### Short coefficients for translated Hessian curves

A benchmark image rescales the translated Hessian chart by a unit
over the input ring. On the admitted catalogue rows this expresses
the coefficients as one- and two-word signed numerators over 2^64
and 2^128. The native owner checks the binding against the original
chart and sends the rescaled point and coefficients to the same
cubic continuation.

Twelve independent affine point and canonical polynomial checks
pass at 60, 80 and 100 digits under UBSan. The checked image
refuses a changed numerator and then reuses the owner for the
valid chart. It recovers the known 80-digit stage-two split with
the same factor and 7,843 charged actions.

Six fixed four-curve batches on balanced moduli compare the
scaled and unscaled charts with identical points up to scaling,
terminal outcomes and work. Each input has three counterbalanced
pairs. Median paired CPU falls 3.3–3.4% at 60 digits, 2.9–3.6%
at 80 and 3.2–3.7% at 100. Seventeen of 18 pairs favor the
scaled chart. The scope includes native plan and owner setup,
curve conversion, both stages and cleanup. The controller uses
35.467 wall and 34.126 child CPU seconds, with 173,391,872 B
peak child RSS. Thermal readings were unavailable. See
`hessian-dyadic-ecm-r1` in the local B4c receipts.

### One-limb products for both Hessian coefficients

On the current `9d0fc474` executable, an isolated benchmark
rescales the translated chart by `L/2^32`, where `L` clears
the coefficient denominators. Both coefficients then fit the
proved signed one-word product range for 26 of 27 independent
Hessian models. The remaining row uses ordinary products.
An independent affine and polynomial oracle checks all 27
rows at each of 60, 80 and 100 digits under UBSan, including
nonunit recovery and owner reuse. The short and full products
on the scaled chart give identical remainders and work counts.

Six balanced composites take eight fixed curves with four
native lanes. The experiment uses two interleaved repeats
per input, the existing cubic continuation and a separate
unmodified executable control. The table gives median
paired CPU changes for the two inputs at each width.

| Width and bounds | One-word vs full products on the same scaled chart | One-word scaled chart vs committed engine |
| --- | ---: | ---: |
| 60 digits, 80K/13M | −2.29%, −2.02% | −12.94%, −0.44% |
| 80 digits, 250K/130M | −2.96%, −1.98% | +2.12%, −1.22% |
| 100 digits, 1M/800M | −3.45%, −3.16% | −2.35%, −4.17% |

The first 60-digit comparison includes a slow committed
sample. Both 100-digit pairs favor the short path by median
CPU and wall. The rank-13 80-digit p25 replay preserves the
stage-two factor with 2.381/2.383 CPU seconds and 0.651/0.701
elapsed seconds for committed/one-word. Outer actions and
discarded actions match across the replays. Scaling changes
some packed coefficient widths, with measured polynomial
charges changing by at most 0.0013% on complete misses.
This is a complete ECM measurement. It leaves the cost
through native SIQS and the result on independent practical
inputs open.

The first run stopped when its validator required equal work
across scaled and unscaled charts. The second passed the
arithmetic checks and stopped when a JSON list reached the
tuple-only team entry. The third used the same binaries and
settled all 52 timed calls with 104 clear thermal readings.
Combined controller cost is 59.867 wall and 140.245 child
CPU seconds, peak RSS 144,752,640 B. See
`hessian-half-radix-native-r1` through `-r3`.

### Fused one-word coefficient multiplication

The isolated fused kernel combines the numerator product and
Montgomery correction in one limb pass. Under UBSan it agrees
with the two-pass kernel and an independent GMP-integer oracle
on 16,384 cases with one to eight limbs, including aliasing and
redundant inputs. All 81 shallow scalar ECM checks retain the
same affine points, polynomial remainders and spent work.

A four-worker replay compares identical scaled charts in both
images. Across two paired repeats on each 80- and 100-digit
composite, median fused CPU changes are +3.95%, −0.63%,
−4.93% and −0.85%. One 80-digit fused call has a large elapsed
outlier. The 80-digit rank-13 hit again has the same factor
and stage, with 2.160/2.146 CPU seconds for two-pass/fused.
This leaves the gain size uncertain at 100 digits. The
first build stopped in the test fixture. The corrected
test uses the same binaries and settles all 18 timed calls.
Combined controller cost is 23.842 wall and 59.134 child CPU
seconds, peak RSS 143,851,520 B. The 36 timed thermal readings
report no warning. See `hessian-fused-dyadic-native-r1` and `-r2`.

### Short Hessian coefficients in bounded 100-digit portfolios

Four fresh p30 semiprimes take six short starts at 200/7,700
and up to 16 wide starts at 1M/800M. The three Hessian arms
share the same ordered curve and point assignments, with
four native lanes per wide tier. The GMP-ECM 7.0.7 reference
runs the corresponding nominal bounds with its own ordinary
Suyama starts, continuation and four processes. The 100-digit
roots have no eligible native SIQS recipe.

All four fresh roots exhaust ECM in every arm and reconstruct
with the original modulus as the unresolved cofactor.

| Portfolio | Total wall, s | Total CPU, s |
| --- | ---: | ---: |
| Committed independent Hessian | 11.092 | 41.272 |
| Scaled Hessian, two-pass products | 11.059 | 39.180 |
| Scaled Hessian, fused products | 11.330 | 38.983 |
| GMP-ECM | 15.048 | 59.434 |

Both short-product variants use less CPU than the committed
Hessian on each fresh root. The fused variant's lower CPU
aggregate comes with higher elapsed time in this panel.
A retained stage-two success completes on wide rank 16
with all three Hessian images at 2.787/2.811/2.793 wall
seconds and 10.625/10.026/9.884 CPU seconds in table order.
GMP-ECM exhausts on that input. The retained case establishes
preserved search coverage and recovery on a known hit.
Selection among curve families still needs fresh yield evidence.

The first run completed a control and exposed a missing
paired prefix build in the isolated candidate. The next
run built both prefixes under the lock and replayed all
20 calls, with exact reconstruction, no censored calls
and 40 clear thermal readings. Combined controller cost
is 69.322 wall and 240.496 child CPU seconds, with peak RSS
153,354,240 B. See `hessian-p30-short-products-whole-r1`
and `-r2`.

### Matched shorter bounds at 100 digits with p30 factors

The current native image replays 16 identical ordered
starts for each curve pool in four lanes. One retained
Hessian stage-two hit and one retained EECM stage-two hit
are replayed alongside a full miss for each pool. Wheel
60,060 and block 5,760 stay fixed while B1 and B2 are each
halved. Both known factors retain their stage and rank at
every bound. The two controls exhaust at every bound.

| B1 / B2 | Hessian rank-16 hit, CPU s | EECM rank-14 hit, CPU s | Hessian miss, CPU s | EECM miss, CPU s |
| --- | ---: | ---: | ---: | ---: |
| 1M / 800M | 10.005 | 8.108 | 10.465 | 8.340 |
| 500K / 800M | 6.367 | 5.290 | 6.714 | 5.663 |
| 1M / 400M | 9.551 | 7.172 | 9.564 | 7.643 |
| 500K / 400M | 5.522 | 4.652 | 5.843 | 4.851 |

The combined reduction uses 41.8–44.8% less CPU on
these fixed streams. The resulting 500K/400M policy
still requires independent yield evidence. The 16
replays validate without censoring, with controller
33.142 wall and 118.013 child CPU seconds and peak RSS
146,472,960 B. See `p30-native-bounds-matched-r1`.

### Fresh p30 comparison of shorter bounds and more starts

Eight disjoint 100-digit p30 roots cover both nonzero
factor residues modulo three. Each family compares 24
starts at 500K/400M with the first 16 of that same stream
at 1M/800M. Geometry stays at wheel 60,060 and block
5,760. The two native policies use four lanes. GMP-ECM
7.0.7 uses 16 ordinary Suyama starts at 1M/800M, four
reference processes and its automatic continuation.

| Wide ECM policy | Splits | Total wall, s | Total CPU, s |
| --- | ---: | ---: | ---: |
| EECM 2-by-8, 24 at 500K/400M | 1/8 | 14.958 | 56.449 |
| EECM 2-by-8, 16 at 1M/800M | 1/8 | 17.262 | 65.949 |
| Independent Hessian, 24 at 500K/400M | 1/8 | 17.972 | 68.800 |
| Independent Hessian, 16 at 1M/800M | 1/8 | 21.722 | 84.443 |
| GMP-ECM, 16 at 1M/800M | 1/8 | 28.529 | 114.635 |

The four native arms find the same input in stage two,
at rank nine for Hessian and rank 11 for EECM. The extra
eight starts yield no additional split in this panel.
GMP-ECM splits a different input at rank three. With
matched family streams, the shorter recipes lower
aggregate CPU by 14.4% for EECM and 18.5% for Hessian.
These are ECM batches. Eight roots and one split per
arm leave yield uncertainty and whole portfolio
selection open. All 40 batches validate without
censoring and all 80 thermal queries are clear. The
controller charges 106.229 wall and 395.679 child CPU
seconds, peak RSS 147,931,136 B. See
`p30-bounds-budget-fresh-r1`.

### Short p30 allowances through bounded Factor calls

Eight fresh 100-digit p30 semiprimes compare 16 and 24
wide starts at 500K/400M. The two allowances replay the
same first 16 starts within each family. Six scalar
200/7,700 prefix starts are shared across all policies.
Each native wide call uses four lanes. GMP-ECM 7.0.7
uses four processes, the same nominal bounds and its
automatic continuation. A 100-digit root that exhausts
ECM returns an unresolved cofactor.

| Portfolio | Complete | Total wall, s | Total CPU, s |
| --- | ---: | ---: | ---: |
| Independent Hessian, 16 wide starts | 1/8 | 12.995 | 48.405 |
| Independent Hessian, 24 wide starts | 1/8 | 18.414 | 69.639 |
| EECM 2-by-8, 16 wide starts | 0/8 | 10.664 | 39.398 |
| EECM 2-by-8, 24 wide starts | 0/8 | 15.566 | 58.884 |
| GMP-ECM, 16 wide starts | 0/8 | 17.806 | 69.994 |
| GMP-ECM, 24 wide starts | 0/8 | 26.259 | 104.088 |

Both Hessian allocations recover the same factor in stage
two at wide rank 14. Every additional wave exhausts on the
other seven roots. For Hessian, 16 saves 30.5% aggregate
CPU versus 24 while preserving the result on this panel.
The other two families also buy no additional split at 24.
The 100-digit prime and small-trial-factor guards complete
without ECM in all six policies. The 48 measured portfolios
and 12 guards reconstruct. All 120 thermal queries clear,
with no censoring or failures. Controller cost is 112.942
wall and 401.076 child CPU seconds, peak RSS 147,668,992 B.
See `p30-short-allowance-whole-r1`.

### Mixed native chart sources

An isolated image of the committed `9d0fc474` engine supplies
mapped Montgomery and translated Hessian starts to one pthread
team. The owner copies the chart tags at admission. It uses the
existing curve kernels and keeps one assignment order and work
ledger across both chart types. The bridge rejects invalid tags.

On one balanced miss each at 60, 80 and 100 digits, two repeats
compare separate owners, a shared owner with four-curve waves
of the same chart, and a shared owner with both charts in each
wave. Eight Hessian and eight EECM starts are used on each input.
All three modes preserve exact outcomes and work counters. An
ordered stage-two fixture recovers the same factor at rank 16.
The cancellation fixture settles four starts, resumes the 12
remaining starts with its charged work, and rejects a checkpoint
with a changed curve order.

| Width | Same-chart waves wall / CPU | Mixed-chart waves wall / CPU |
| --- | ---: | ---: |
| 60 digits | 0.928 / 0.982 | 0.974 / 0.980 |
| 80 digits | 0.979 / 0.992 | 1.048 / 0.987 |
| 100 digits | 1.002 / 1.008 | 1.062 / 0.981 |

Ratios are paired medians relative to separate owners. Mixing
chart types within a wave raises elapsed time in the 80- and
100-digit replays. The subsequent portfolio trial uses four
same-chart waves with both chart types represented in the batch.
The verified controller settles 21 cells, uses 22.764 wall and
71.202 child CPU seconds, and peaks at 168,050,688 B. All 48
thermal queries clear. Two earlier controllers fail in the
benchmark binding before a complete comparison. Their costs
are 3.263 wall and 2.776 child CPU seconds. See
`ecm-mixed-team-admission-r1` through `-r3`.

#### Direct ordered chart records

An isolated direct byte intake and the existing callback adapter
execute identical chart records at 60, 80 and 100 digits. Both
recover the retained stage-two factor at wide rank 16. Matched
settled actions and polynomial counters agree in all eight
outcomes. The 80-digit miss takes 0.503 s with direct intake
and 0.504 s with the adapter. The comparison verifies parity.

The direct path rejects malformed model, status and length
fields, rejects an improper supplied divisor, and then returns
a proper setup factor after one skip and one saturation. A
cancelled 16-record stream settles four starts, resumes the
remaining 12 and rejects a changed row order. The controller
uses 11.819 wall and 28.945 child CPU seconds with all 24
thermal checks clear. See `packed-chart-team-admission-r1`.

The direct API is exposed by `fd43bf70` as
`NativeECM.run_charts` and `ref_team_begin_charts_bytes`.
Committed-only targeted QA builds all six native variants
and the native SIQS image. It passes 39 native reference
tests, UBSan, prepared binding parity, lint, and 328 runner
imports. The controller uses 24.800 wall and 23.466 child CPU
seconds. See `qa-direct-charts-fd43bf70-r1`.

Full committed-only QA on the same revision passes the native
images, C UBSan checks, prefix and child handoff controls,
Montgomery CRT resume, lint, and 328 benchmark imports. The
2,164-test suite has 41 optional skips. The controller uses
386.983 wall and 623.169 observed CPU seconds. See
`qa-direct-charts-fd43bf70-full-r1`.

### CPU and allocation capture on a deep 100-digit Hessian miss

A retained four-lane owner replays the first fresh miss from
the bounded portfolio. Within each image, the clean, sampled
and allocation-logged runs advance the same 16 curves and
1,256,064 outer actions, with matching F3 charges. CPU sampling
costs 1.3% and 2.6% in the committed and fused captures.
Allocation logging raises CPU by about 21% in both, and the
whole-call rankings use the clean comparisons.

For the fused image, 4,825 of 7,257 active lane stacks include
translated PRAC. The six-limb integrated multiply is the leaf
in 4,222 samples, including both squaring and multiplication
callers. The fused coefficient loop appears in 136. Stage two
appears in 2,383 active stacks, including 1,198 with RNS and
1,005 with tree construction. The coordinator spends most of
its native time waiting for the lanes. Sample counts overlap
where callees share paths.

Both images retain about 60.6 MB below the lane continuation
owners after the miss. The baby-tree paths account for 38.3 MB
inclusive, including 23.2 MB of compact level storage. RNS
paths retain about 17.4 MB inclusive. GMP reallocation sites
appear throughout these paths. The 0.90 MB of shared transform
tables is charged once. The paths overlap and the snapshots
report live storage. The native plan, lane continuation and
transform allocations release on owner close. Reachable PyPy
storage stays near 24.2 MB, with a small caller-owned CFFI
packet still reachable. Controller cost is 26.745 wall and
68.120 child CPU seconds, peak RSS 440,139,776 B in the
instrumented campaign. See `hessian-p30-short-profile-r1`.

#### Six-limb PRAC with one streamed input

Two ARM64 prototypes keep the seven-word accumulator
and one six-word input in registers. Each row streams
the other input with three paired loads. Multiplication
and Montgomery correction each accumulate the low and
shifted high product vectors in separate carry chains.
The accumulator is wide enough for every positive
partial row under the existing PRAC headroom contract.

An independent GMP oracle checks 69,120 raw, canonical
and aliased cases under UBSan, including 23,040 pairs at
the changed width. At 330, 331 and 332 bits, median
dependent-chain CPU ratios against the current kernel
are 0.789–0.791 for multiplication and 0.796–0.798 for
squaring when streaming the modulus. Streaming the left
operand gives ratios of 0.791–0.792 and 0.792–0.794.
Both win every paired cell. The controller charges
2.884 wall and 1.703 child CPU seconds, with
52,772,864 B peak child RSS and 216 clear thermal
readings. See `prac-vector-row6-kernel-r1`.

The streamed-left variant runs in an isolated polynomial
image built from `e415de1f`. The unchanged rebuild matches
the checked image byte for byte. Five retained 100-digit
p30 fixtures replay twice each at 500K/400M with four
workers and identical ordered charts. Two fixtures recover
stage-two factors at ranks nine and eleven. The other
three exhaust 24 starts. Each pair preserves the exact
outcome and both accepted action counts.

| Native ECM panel | Rebuild wall / CPU | Streamed-left wall / CPU |
| --- | ---: | ---: |
| Six miss replays | 27.750 / 104.780 s | 24.562 / 90.971 s |
| Four hit replays | 9.519 / 36.011 s | 8.208 / 30.677 s |

CPU and wall decrease on all ten pairs. The controller
charges 81.766 wall and 272.694 child CPU seconds, with
144,736,256 B peak child RSS and 40 clear thermal readings.
See `prac-vector-row6-native-r1`.

A bounded Factor replay uses six shallow Suyama starts
and sixteen 500K/400M starts on four fresh p30 inputs and
two retained split fixtures. Two further parents verify the
prime and trial-factor exits. Both images preserve the exact
results, ordered factors and accepted work. All four fresh
roots exhaust ECM and return the original cofactor. Both
retained fixtures complete and both cheap parents leave
before ECM.

| Factor panel | Rebuild wall / CPU | Streamed-left wall / CPU |
| --- | ---: | ---: |
| Four fresh p30 roots | 8.765 / 33.537 s | 8.638 / 32.707 s |
| Two retained split fixtures | 3.619 / 13.545 s | 3.399 / 12.492 s |

Three fresh pairs have lower CPU and wall. The remaining
EECM pair has 29.3% higher CPU and 30.1% higher wall with
the candidate. The fresh aggregate gain is smaller than
the fixed native result. The variant remains isolated.
An initial run rejects the shallow image's source hash in
the prototype checkout. The revised run loads the shared
paired prefix from its checked checkout and keeps the
same inputs and combined cap. The two controllers charge
2.827/6.732 and 29.698/97.326 wall/child CPU seconds,
with 40 clear thermal readings. Peak child RSS is
145,440,768 B. See `prac-vector-row6-factor-r1` and
`prac-vector-row6-factor-r2`.

### Three coordinate products in Hessian differential addition

In the translated Hessian chart, compute the direct products
`U = X1 * X2` and `V = Z1 * Z2`. The cross difference
`X1 * Z2 - Z1 * X2` equals `(X1 + Z1) * (Z2 - X2) + (U - V)`.
An isolated ARM64 image evaluates these terms with three
general products. The last sum is below `4N`, within the
input bound of the redundant Montgomery square.

An independent GMP integer oracle checks both coordinates
on 6,144 calls at four, five and six limbs, including
redundant inputs near the headroom limit and every aliased
output. The extended native arithmetic suite passes under
UBSan. Sixteen four-lane ECM calls reproduce the same
settled factors, ranks, outer actions and polynomial work.

| Fixed replay | Median wall ratio | Median CPU ratio |
| --- | ---: | ---: |
| 80-digit p20 miss, 80K/13M | 1.333 | 0.994 |
| 80-digit p25 miss, 250K/65M | 0.960 | 0.985 |
| 100-digit p30 miss, 500K/400M | 1.021 | 0.974 |
| 100-digit p30 hit at rank 14, 500K/400M | 0.890 | 0.957 |

Ratios are candidate/current from two interleaved pairs per
fixture. The p20 wall pairs are 1.666 and 1.001. The replay
controller uses 24.125 wall and 64.983 child CPU seconds.
See `hessian-three-products-r1`.

Four independently drawn 100-digit p30 roots then get the
same six shallow and 16 wide starts in each complete Factor
call. Every call reconstructs and returns the unresolved
root after the full allowance. The rewrite uses 21.943 s
CPU versus 22.122 s for the current build. Total wall rises
from 5.885 to 6.018 s. Per-input wall ratios range from
0.964 to 1.088. The fixed 80-digit hit remains at rank 15
with effectively the same CPU and higher wall in one pair.
The fixed 80-digit miss reaches the identical SIQS fallback
and has ECM wall of 0.496 s versus 0.544 s. Its complete
wall is 7.485 s versus 7.773 s. The first controller's
historical bridge could not extend the prepared FFI object
on the 100-digit path. The second controller retains the
four completed 80-digit calls and uses the direct chart
API to settle the frozen 100-digit cells. Together they
use 32.550 wall and 172.249 child CPU seconds. The rewrite
remains isolated. See `hessian-three-products-factor-r1/r2`.

Paired fresh CPU and heap captures on the fixed 100-digit
miss each execute 32 curves. Clean CPU is 11.638 s current
and 11.344 s with the rewrite. Profiling moves CPU by
−0.8% and +3.8%. Allocation logging adds 16.3% and 19.6%.
Within translated PRAC, sampled six-limb multiplication
frames fall from 3,611 to 3,509, while GMP add/subtract
frames rise from 90 to 164. These counts are inclusive and
the windows cover different amounts of waiting. Both
images retain 56.73 MB below the continuation, with
37.33 MB through the baby tree and 14.89 MB through
the transform owners. Those retaining paths overlap.
Tracked native owners release after close and reachable
PyPy heap stays near 22.9 MB. The capture uses 27.910
wall and 80.996 child CPU seconds. See
`hessian-three-products-profile-r1`.

### Same-curve Edwards coordinate comparison

`same-edwards-r2` uses the same published JKL rows, exact prime powers
and F3 continuation at 80,000/13 million. A first attempt exposed the
F2 setup import’s one-word limit. The revised bounded signed transport
admits the larger rational rows and passes the existing model tests
plus a multiword scaling control.

All paths return the same proper divisor on the 60-digit stage-two
success and agree on the two fixed 80-digit misses. Their canonical
Montgomery points agree projectively and the F3 remainders match. CPU
seconds for the 60-digit success are 0.043 mapped PRAC, 0.684 F2 full
window, 1.473 F2 full precomputed and 2.144 F2 Lucas. The retained
80-digit miss costs 0.055 mapped, 0.513 full window, 1.004 full
precomputed and 1.779 Lucas. This prices complete attempts on the
selected curves, with owner setup effects included in the first
execution. The comparison supports mapping these Edwards points
before stage one at the tested bounds.

A retained full-point profile observes 7,630 rebuilds among 7,837
residual window programs on the second 80-digit curve. Retention
through the full program sequence was tested on the same first
four author curves at 80,000/13 million. In counterbalanced runs,
complete ECM CPU falls from 2.174/2.241 s to 1.765/1.749 s with
12 MiB of compiled-program cache and 8 MiB of C registration
cache. All points, cubic remainders and outcomes agree. The first
curve cost is approximately flat and peak child RSS across the
panel is 104 MB. The result is scoped to this fixed four-curve
batch and the larger caches remain experimental.


On `daccff98`, the native mapped entry point keeps each F2 v4 family’s
starting Montgomery curve and runs B4c PRAC and the same cubic F3
continuation. Six curves per family were timed on one 60-digit and one
80-digit input at 80,000/13 million, wheel 6930, block 720. Each pair
starts in a fresh process. The table gives ECM CPU seconds including
curve construction, plan preparation and owner close.

| Family | 60 v4 → mapped | 80 v4 → mapped |
| --- | ---: | ---: |
| Suyama-11 Edwards | 1.181 → 0.274 | 1.335 → 0.358 |
| Suyama-11 quotient | 1.437 → 0.278 | 1.620 → 0.361 |
| GKL4 Edwards | 1.099 → 0.275 | 1.148 → 0.304 |
| GKL4 quotient | 1.208 → 0.278 | 1.166 → 0.309 |
| Cd | 1.198 → 0.274 † | 1.349 → 0.356 |

The nine matched pairs agree on ordered outcomes, stage-one points and
canonical remainders where continuation runs. All ten agree on proper
divisors and curve rank. † On the first 60-digit Cd curve, v4 recovers
the factor from stage-one coordinate guards. Mapped PRAC reaches a
unit-scale stage-one point and the same factor in cubic stage two.
The matched-work claim excludes that pair. Total measured controller
work was 20.870 wall and 20.429 CPU seconds.


The same mapped interface runs inside complete Factor calls with six
ordinary prefix curves and up to 24 wide curves at the same bounds.
The table gives internal end-to-end wall seconds on two exposed and two
fresh p20 inputs.

| Input | GMP-ECM | B4c Suyama | GKL4 Edwards v4 | GKL4 Edwards mapped | Suyama-11 quotient mapped |
| --- | ---: | ---: | ---: | ---: | ---: |
| Exposed 60, p mod 3 = 1 | 0.321 | 0.291 | 0.455 | 0.192 | 0.404 |
| Exposed 80, p mod 3 = 2 | 1.245 | 1.168 | 1.460 | 0.545 | 1.176 |
| Fresh 60, p mod 3 = 2 | 1.419 | 1.256 | 1.032 | 0.362 | 1.314 |
| Fresh 80, p mod 3 = 1 | 7.723 | 7.669 | 10.108 | 7.514 | 0.320 |

Every call reconstructs completely. For GKL4, all four matched pairs
agree on curve assignments, divisor and discovery rank. On the fresh
80-digit miss, GKL4 ECM falls from 4.222 to 1.422 s, while native SIQS
takes 5.809 and 6.015 s. On that input Suyama-11 quotient finds the
factor on wide curve three, so the large whole-path difference comes
from avoiding SIQS. These small samples leave family choice open. The
controller charged 51.312 wall and 241.563 CPU seconds.


## B4c five-limb ARM64 PRAC multiplication

The opt-in kernel uses integrated operand scanning to keep a six-word
accumulator in ARM64 registers. The path is limited to redundant PRAC
multiplication with five limbs and at least four spare bits in the radix.
The independent check verifies 28,800 products against GMP arithmetic,
including the unreduced representative, the canonical residue and
either output alias. It spans 257–316-bit odd moduli.

At the same 80,000/13 million bounds on a fixed 80-digit mapped quotient
stream, two matched 16-curve trials reduce complete ECM CPU from
0.942/0.913 to 0.753/0.725 seconds. Two independent 80-digit inputs give
matched candidate/control CPU ratios of 0.769–0.800 across four paired
12-curve calls. The separate 60-digit fallback guard gives 1.001 and 1.005.
All comparisons agree on the stage-one points, polynomial coefficients,
outcomes and incurred work.

Two whole Factor pairs change only the mapped quotient kernel. On an
exposed 80-digit early hit, elapsed time is 0.336 to 0.284 s and ECM is
0.256 to 0.208 s. On a fresh 80-digit miss, elapsed time is 8.819 to
8.299 s, aggregate CPU 68.476 to 65.861 s, and ECM 1.423 to 1.140 s.
The latter calls use real native SIQS. The exact same curve outcomes and
factors occur in both pairs. Whole-call timings include SIQS variability
on the miss. This experiment supports the separate `prac-arm64` image.

The four- and six-limb prototypes passed 57,600 additional exact
product and alias checks. On fresh 60-digit inputs, matched complete
ECM CPU ratios are 0.801–0.807. On two 100-digit inputs, ratios are
0.833–0.835 at 80,000/13 million and 0.811–0.829 at
250,000/130 million. All successful pairs agree on work, stage-one
points, F3 remainders and outcomes. Two whole 60-digit calls give
0.405 to 0.355 s on an early hit, and 1.295 to 1.085 s on a fresh
native-SIQS miss. Four initial deep cells refused the F2 B2 limit
before numerical work. The repaired comparison retains the full
B4c plan and uses F2 only to construct the input point.

On top of the installed ARM64 multiplication, a separate candidate uses
that integrated kernel for PRAC squaring. On fresh matched 60-, 80- and
100-digit inputs, the complete ECM CPU ratios versus GMP squaring plus
separate REDC are 0.892–0.897, 0.890–0.893 and 0.914–0.916, respectively.
The independent deeper 100-digit tier at 250,000/130 million gives
0.913–0.915. All ordinary and deep pairs match stage-one points, F3
remainders, factors and charged work. The initial screen used 13.956 wall
and 13.085 CPU seconds. Confirmation used 12.860 wall and 12.708 CPU
seconds. These are mapped ECM results. Whole-factorization effects
still need measurement.

Outlining the portable reduction leaves the ARM64 dispatch
without its former 368-byte stack frame. The compact variant
keeps the same Mach-O text segment size. On independent
60-, 80-, and 100-digit inputs, matched complete-ECM CPU ratios
are 0.990–0.992, 0.983–0.990, and 0.993–0.996. The deeper
100-digit pair gives 0.989–0.993. Canonical points, F3
remainders, factors and charged work agree. The screen and
confirmation used 17.056 and 12.070 controller wall seconds.

Three whole-call checks on the packaged dispatch at `c86c306f`
reproduce the factors, settled curve prefixes and SIQS choices
from `27fca7a2`. Before-to-after wall seconds are 0.902 to 0.888
for the 60-digit fallback, 4.866 to 4.739 for the 78-digit child,
and 6.210 to 6.122 for the four-lane 100-digit search. The
corresponding ECM times are 0.718 to 0.707, 0.965 to 0.952,
and 6.158 to 6.070. Each result is one matched pair. The deeper
pair again finds the same factor on curve 36. The controller
charges 24.733 wall and 116.100 aggregate child CPU seconds.

On the mapped 80-digit profile stream, the clean next-four
curve CPU changes from 0.1546 to 0.1525 s with the same F3
work and charged actions. Native allocation ancestry retains
the same 2,388,912 bytes after five curves and releases the
plan, batch and F3 buffers at close.

## B4c allocation with the five-limb ARM64 image

The short experimental policy holds the same six-curve prefix and
limits the mapped quotient tail to zero curves at 60 digits and four
at 80. The full arm admits up to 24 tail curves. On the known 80-digit
early hit, the original mapped kernel finds the factor on curve three
in 0.320–0.321 s. The two-curve cap hands off after both curves miss,
taking 6.057–6.153 s through native SIQS. Skipped ECM takes 5.653–6.081 s. These pairs
price the actual payoff on one exposed successful stream.

The fresh comparisons use the five-limb ARM64 image for both mapped
arms. All four arms finish on the four semiprimes. Wall seconds follow.

| Input | Incumbent | ECM skipped | Short | Full mapped |
| --- | ---: | ---: | ---: | ---: |
| 60, 20-digit factor | 2.533 | 0.210 | 0.250 | 1.103 |
| 60, 25-digit factor | 2.475 | 0.218 | 0.254 | 0.407 |
| 80, 20-digit factor | 1.249 | 7.569 | 8.128 | 9.103 |
| 80, 25-digit factor | 9.913 | 7.405 | 7.695 | 8.395 |

The incumbent finds the 80-digit, 20-digit-factor case in ECM.
The short and full mapped arms miss on that case and run native
SIQS. On the two fresh uniform draws, the three ECM-enabled arms
complete the 60-digit input. The skip arm instead leaves a
53-digit child at a Python SIQS RSS limit. Every arm exhausts the
80-digit uniform draw with the same 78-digit child. The initial
even 80-digit input does not configure a relation fallback under the
current admission rule. All 24 results reconstruct, including the
five incomplete results.

Direct explicit trials on the observed 53- and 78-digit children
use the existing short and larger images with interpolated parameters.
They each produce a verified factor pair in 0.055 and 4.160 s,
respectively. These direct calls establish feasibility. Complete
portfolio comparisons for these off-anchor routes are a separate scope.

## B4c complete portfolio with the 53/78-digit child route

On committed `c794345e`, the existing route and the new opt-in route
used the same finite ECM schedule. The new route was also run with a
zero ECM ceiling on eligible 53- and 78-digit children only. Each entry
reports wall and aggregate CPU seconds for the original input.

| Input | Existing route | Child route, full ECM | Child route, zero child cap |
| --- | ---: | ---: | ---: |
| 60-digit uniform draw | 0.260 / 0.254 | 0.248 / 0.245 | 0.212 / 0.344 |
| 80-digit uniform draw | 1.232 / 1.232, unresolved | 5.452 / 38.112 | 4.422 / 38.449 |
| 80-digit 25-digit-factor control | 8.281 / 64.792 | — | 8.051 / 63.366 |

The 60-digit full arms find the same factors in ECM. The zero-cap arm
splits the 53-digit child in native SIQS and completes both descendants.
On the 80-digit draw, the existing route returns the 78-digit cofactor.
Both new arms complete via native SIQS with the same seed. Their ECM
wall costs are 1.208 s with the full schedule and 0.015 s with the cap.
SIQS timing varies across the two calls. The odd 80-digit control uses
the same existing SIQS recipe and seed in both arms. All results
reconstruct and the full ECM arms agree on the curve outcomes. This
replay establishes complete-call feasibility on the two observed
children. Independent inputs are needed to select a general ECM ceiling.
The controller used 30.133 wall and 208.669 aggregate child CPU seconds,
with peak child RSS of 303,448,064 bytes.

### Independent child cofactors and a short ECM allowance

The packaged ARM64 engine on `8e4b9669` runs six curves at
(200, 7,700) and up to 24 at (80,000, 13 million). A short arm
keeps the same assignments and caps an eligible child at 48,000
native actions. The GMP-ECM 7.0.7 reference uses the same ordered
Suyama parameters, bounds and quotas with its own continuation
geometry. Each cell reports a single complete call in wall seconds.
Rows with a 53- or 78-digit child start from an even 60- or 80-digit
parent. Factor sizes characterize the workload.

| Parent / child / smaller factor digits | B4c full | B4c short | Zero ECM on child | GMP-ECM full |
| --- | ---: | ---: | ---: | ---: |
| 60 / 53 / 19 | 0.310 | — | 0.141 | — |
| 60 / 53 / 25 | 1.018 | 0.367 | 0.126 | 1.092 |
| 80 / 78 / 17 | 0.302 | 0.338 | 4.658 | 0.403 |
| 80 / 78 / 19 | 0.260 | 0.261 | 4.648 | 0.382 |
| 80 / 78 / 23 | 4.743 | 4.065 | 3.823 | 5.498 |
| 80 / 78 / 38 | 5.082 | — | 4.087 | — |

Both versions of full ECM and the short B4c arm find both exposed
78-digit hits on the fifth wide-tier curve. Skipping ECM on those
inputs takes about 41 aggregate CPU seconds per call. On the
53-digit p25 and 78-digit p23 misses, the short arm settles five
wide curves before handoff and the paired SIQS seeds agree. The full
and zero costs for those two inputs come from the preceding bounded
comparison on the same code and fixtures. All 20 calls reconstruct
and complete. The controllers used 20.706 and 24.115 wall seconds
and 140.954 and 156.128 child CPU seconds. The targeted strata
show how the value of ECM changes with early hit frequency.
Estimating that frequency requires a representative sample of
eligible children.

### Uniform-input child admission

The first-ECM census starts from 384 uniform roots at each of 60
and 80 digits. It runs Factor's actual preprocessing and then
records the first cofactor passed to the ECM executor.

| Root digits | Prime | Other preprocessing exit | Eligible first ECM child | Other first ECM cofactor |
| --- | ---: | ---: | ---: | ---: |
| 60 | 2 | 134 | 13 | 235 |
| 80 | 1 | 76 | 9 | 298 |

Trial stripping alone would have missed seven of the 13 eligible
53-digit children. A separate whole-call comparison excludes the
pilot roots and compares zero with 48,000 ECM actions at the
eligible child. The 13 matched 53-digit pairs all complete.
Zero is faster in 12, with a median short-minus-zero wall cost
of 0.062 s. On eight 78-digit pairs, short ECM avoids SIQS in
seven and reduces median whole wall by 4.378 s. The miss costs
0.331 s more under the short policy. Both policies complete all
eight calls, and all four cheap-exit controls agree. The sample
supports an explicit width-dependent policy for this schedule.
The census covers the first ECM boundary. Later children are
outside that count.

The pilot, census and matched comparison use 10.269, 24.472 and
58.115 controller wall seconds, and 63.990, 24.157 and 373.814
child CPU seconds, respectively.

Exploratory smaller caps of 4,410 and 14,000 actions repeat the
same 13 53-digit roots on `c86c306f`. All 39 calls complete.
Median whole wall is 0.137 s with zero ECM, 0.183 s with the
4,410-action cap and 0.220 s with the 14,000-action cap.
Each nonzero cap is faster on two inputs. The controller uses
14.976 wall and 18.370 aggregate child CPU seconds.
The packaged sized policy separately reproduces the favored arm's
factors, ECM decisions and SIQS seeds on all 25 replayed roots.

## B4c native F2 curve handoff

A native source supplies the existing Suyama-11 quotient, GKL4 quotient
and Cd charts to a scalar B4c batch. The admission check matches 144
stream outcomes exactly against the Python-controlled F2 handoff,
including runs starting at a nonzero index, and checks a proper setup
factor separately. The paired screen keeps the native PRAC and RNS
continuation identical. Across 60/80/100 digits and the three families,
CPU falls 26–45% on 24 failed curves at (400, 7,700) and 4.5–9.3% on
eight failed curves at (80,000, 13 million). Each cell has two runs
per arm on one modulus per digit band. Settled attempts, factors,
equivalent B4c actions and polynomial work agree.

Two benchmark-only whole Factor pairs preserve the ECM schedule and the
complete factorizations. The balanced 60-digit GKL4 case takes 0.927 s
with the Python handoff and 0.905 s with the native source. Both enter
native SIQS with the same seed. The 80-digit Suyama-11 case takes 0.229 s
and 0.220 s and finds its split at stage two of the third wide curve in
both arms. These single pairs establish whole-call feasibility. The
native F2 source used by these comparisons was the earlier probe.

### Packaged F2 tiers against GMP-ECM

The explicit `curve_tiers` path completes both prior handoff inputs on
all five arms. Each arm gets a prefix of six attempts at (200, 7,700)
and up to 24 attempts at (80,000, 13 million). The 60-digit row uses
the same native SIQS seed and recipe in all arms. The GMP-ECM 7.0.7
reference uses Suyama parameters and automatic stage-two geometry.
The three F2 arms use their own chart sequences. Each cell is one
complete Factor call. Times are wall seconds.

| Wide-tier recipe | Balanced 60 digits | 80 digits, p20 ≡ 1 mod 3 | 80-digit split |
| --- | ---: | ---: | --- |
| GMP-ECM | 1.331 | 7.341 | Native SIQS |
| B4c Suyama | 0.908 | 6.800 | Native SIQS |
| B4c Suyama-11 quotient | 1.232 | 0.250 | Wide curve 3 |
| B4c GKL4 quotient | 0.912 | 6.637 | Native SIQS |
| B4c Cd | 0.913 | 0.210 | Wide curve 2 |

All 60-digit searches exhaust their ECM quota. Aggregate CPU there is
2.043 s for GMP-ECM and 1.617–1.667 s across the B4c arms, so the
larger Suyama-11 wall value has little corresponding CPU increase.
At 80 digits the large differences follow from early factors avoiding
SIQS. These results establish packaging and handoff feasibility on the
two exposed inputs. They leave family effectiveness on independent
populations open. The runner used 28.540 s summed child wall time,
166.323 s aggregate child CPU, and 293,994,496 B peak child RSS.

### Independent 60-, 80-, and 100-digit family screen

On committed `fb63498a`, each arm runs a fresh Factor process on the
same nine independently generated semiprimes. These are affected-root
strata. The 60- and 80-digit roots each have two 20-digit-factor inputs
and one 25-digit-factor input. The 100-digit roots have two 30-digit
factors and one 25-digit factor. All arms get six prefix attempts.
The wide quota is 24 attempts at (80,000, 13 million) for 60 and 80
digits, and eight at (250,000, 130 million) for 100 digits. GMP-ECM
uses automatic continuation geometry.

| Wide-tier recipe | 60-digit root ECM splits | 80-digit root ECM splits | 100-digit root ECM splits |
| --- | ---: | ---: | ---: |
| GMP-ECM | 3/3 | 2/3 | 1/3 |
| B4c Suyama | 3/3 | 2/3 | 1/3 |
| B4c Suyama-11 quotient | 2/3 | 2/3 | 0/3 |
| B4c GKL4 quotient | 1/3 | 0/3 | 0/3 |
| B4c Cd | 2/3 | 2/3 | 0/3 |

All 60- and 80-digit calls complete. The 80-digit p25 input reaches
native SIQS in every arm and takes 8.16–8.48 s end to end. At 100
digits only ordinary Suyama and GMP-ECM split the p25 root, both on
wide curve two, in 0.404 and 0.521 s. The p30 roots exhaust the full
quota in all arms. Their full bounded calls take 1.29–1.31 s for
B4c and 1.876–1.877 s for GMP-ECM at the same nominal bounds. The
continuation rectangles and F2 sequences differ. The configured
100-digit portfolio has no SIQS route for the exhausted roots.
These misses remain unresolved. Each A/A repeats Suyama on the
first root in its band. The three launch values span 0.205–0.210,
0.348–0.350, and 1.290–1.291 s respectively. This exploratory panel
does not establish a general family or residue-class ordering.

### Pthread lanes with one ordered F2 source

On the same three 100-digit inputs, each of the three F2 families
exhausts the same eight wide curves at (250,000, 130 million) with
one, two and four workers. Every matched configuration has identical
root outcomes, action charges, F2 work and polynomial work.

| Polynomial workers | Median complete bounded wall, s | Median aggregate CPU, s |
| ---: | ---: | ---: |
| 1 | 1.305 | 1.305 |
| 2 | 0.721 | 1.326 |
| 4 | 0.425 | 1.353 |

The single-worker walls range from 1.302 to 1.601 s. The largest
wall observation takes 1.333 CPU seconds and is retained in the panel.
On the same 80-digit p20 early-hit input, Suyama-11 quotient takes
0.361, 0.253 and 0.216 s with the same split on wide curve six.
The four-worker run charges 15,780 actions on later lanes and uses
0.444 CPU s versus 0.361 s serially. Cd splits on wide curve twelve
in 0.560, 0.365 and 0.254 s with no charged later lanes in this
case. Both families reconstruct identically. These comparisons
reuse the earlier exposed roots and price the worker-count change.

### Sharing RNS tables across workers

A four-worker profile on the 100-digit Suyama-11 continuation now
retains 11 twiddle allocations instead of 44. The allocator reports
528 KiB instead of 2.06 MiB for those arrays, plus a 1.5 KiB table
owner. The private transform buffers, CRT coefficients and tree
state remain per lane. The shared allocations are absent after close.

Twelve pairs of 100-digit whole calls compare the two images with the
same F2 assignments on three previously measured roots. Root outcomes,
actions and F2 and F3 work agree. Median shared-to-private wall and CPU
ratios are 0.996 and 0.999. The 80-digit early hit keeps wide curve six
and takes 0.218 s in both arms. The balanced 60-digit calls enter the
same SIQS recipe with identical ECM work and reconstruct the same
factors. Parallel SIQS sieves different numbers of positions in the
two calls, accounting for the entire difference in end-to-end work.
These measurements support a memory saving with similar elapsed time
on the tested configurations.

### Short exact RNS transforms at wide moduli

Three expensive packed shapes from the 80- and 100-digit continuation
profiles admit 256- or 512-term binary transforms. The 129-by-129 and
257-by-257 monic products peel off both leading coefficients. The
256-by-129 middle product decodes [128, 256), above all wrapped terms.
At 33 and 42 bytes these radix-two routes use 0.35–0.73 of packed CPU
time with retained buffers. Each cell agrees coefficient by coefficient
with an independent GMP schoolbook calculation on dense residues and
on maximal canonical coefficients.

At the same numerical bounds and settled actions, combining the
two selector changes reduces median scalar ECM CPU by 1.4% at
80 digits and 2.8% at 100 digits on the discovery batches. On
separate fixed-work inputs the 80-digit pair reduces wall by 1.1–1.3%
with one worker and 1.5–2.2% with four. The two 100-digit roots show
0.7–2.7% lower wall with one worker and 1.6–3.4% with four. At 60
digits the scalar difference is below 0.4%, so the short admissions
are limited to 33–42-byte moduli.

Ten full Factor calls on five disjoint roots reconstruct, preserve
settled ECM work and take the same SIQS routes. The three smaller
roots complete via native SIQS, whose elapsed time varies. The two
100-digit roots exhaust their ECM quotas. Whole-call observations
are mixed. The replay, whole-call and topology controllers used
45.35, 32.48 and 27.19 wall seconds. Thermal queries in these
experiments returned unavailable readings.

### Committed short RNS portfolio against GMP-ECM

On `230c26f0`, the same three previously observed Suyama workloads
complete on B4c and GMP-ECM 7.0.7 (`1c038e22`). Both arms use the
same ordered Suyama assignments, bounds, quotas and lane counts.
GMP-ECM uses its own stage-two continuation geometry.

| Input | B4c wall / CPU (s) | GMP-ECM wall / CPU (s) |
| --- | ---: | ---: |
| 60-digit p25, native SIQS fallback | 0.894 / 1.591 | 1.373 / 2.065 |
| 80-digit parent, 78-digit p23 child fallback | 4.788 / 33.742 | 5.360 / 34.111 |
| 100-digit p30, four-lane deep tier | 5.672 / 20.192 | 9.724 / 36.049 |

Both SIQS routes match in recipe and seed. The 100-digit arms both
split on deep-tier curve 36. The first two pairs exhaust 30 curves
before SIQS. Each case has one matched pair on a previously exposed
input. The controller used 28.783 wall and 128.671 child CPU seconds.
Thermal readings were unavailable.

### Alternative ARM64 Montgomery schedules

The product-scanning square forms each off-diagonal term once,
doubles the column sum, and interleaves each column with Montgomery
reduction. It agrees with GMP on 69,120 raw results, including
aliasing and operands near the redundant headroom limit. Its median
dependent-square CPU ratios to the current CIOS kernel are
1.146, 1.093 and 1.014 at four, five and six limbs.

Two arithmetic-preserving schedule changes start the reduction
quotient after the first column. The better one also interleaves
the two carry chains. It uses 1.2–4.0% less isolated CPU across
the tested multiply and square modes and passes the same size and
aliasing oracle. Complete native ECM CPU ratios are .997–1.004 at
60 digits, .998–1.003 at 80, and .991–.994 at 100 with one worker.
At 100 with four workers, wall ratios span .984–1.022. Eight
matched pairs settle identical curves, factors and actions.
The whole-batch screen used 17.306 wall and 20.240 child CPU seconds.
The observations support retaining the current stage-one schedule.

### Register-resident six-limb square with row reduction

A benchmark-only ARM64 square forms symmetric products in
registers and applies Montgomery correction row by row to the
full square. It reuses the committed kernels at other widths.
A UBSan oracle exercises 69,120 raw and normalized cases,
including 23,040 six-limb cases that use the new schedule.
The six-limb results and aliased calls agree bit for bit with
the independent reference. Dependent-chain CPU falls 3.3–3.8%
on two moduli. A third varies widely across interleaved pairs.

Matched four-worker ECM batches at 1M/800M preserve all
complete and discarded work. Median CPU changes for two
16-curve independent Hessian misses are −1.50% and −2.88%.
A 12-curve Suyama miss uses 1.78% less CPU. A retained Hessian
stage-two success at rank 16 uses 1.54% less CPU. Median
elapsed changes respectively are +12.40%, −5.83%, −2.50%
and −1.07%. All 14 calls settle and thermal readings are clear.
Controller totals for the kernel and complete replay are
48.147 wall and 154.861 child CPU seconds, with peak RSS
142,114,816 B. See `prac-sqr6-row-kernel-r1` and
`prac-sqr6-rows-replay-r1`.

A separate attribution image clones the current six-limb
multiply's instruction sequence under a distinct label for
stage-one squaring. The tagged sample replays the same exact
16-curve Hessian miss. Of 8,412 active lane samples, 1,237
include the tagged stage-one square and 3,946 include the
ordinary six-limb multiply, which also serves stage-two
squares. The sample adds 3.5% CPU against its own clean
tagged replay. These are sampled shares within the observed
run.

Four fresh 100-digit p30 portfolios compare the square with
the committed independent Hessian engine on identical starts.
Both use six short curves and 16 wide curves at 1M/800M.
The pinned GMP-ECM control uses the same nominal allowances
with its own Suyama stream and continuation. All four roots
remain unresolved in all arms.

| Policy | Total wall | Total CPU |
| --- | ---: | ---: |
| Committed Hessian | 11.111 s | 42.110 s |
| Hessian with the dedicated square | 11.305 s | 41.747 s |
| GMP-ECM | 15.563 s | 61.459 s |

The candidate uses 0.86% less aggregate CPU and 1.75% more
elapsed time, with CPU gains on two inputs and small losses
on the other two. A five-limb 80-digit guard matches settled
work in both pairs with CPU differences below 0.1%. This
panel leaves the square isolated. The 12 portfolio calls
and four guard calls reconstruct and settle. Controller
cost is 43.876 wall and 154.549 child CPU seconds, peak
RSS 158,957,568 B. All 32 thermal readings are clear.
See `prac-sqr6-rows-whole-r1`.

### Six-limb zero-accumulator first row

The explicit ARM64 image computes the first Montgomery multiply
row directly when the accumulator is zero. The remaining rows
use the ordinary carry schedule. A dependent-chain comparison
checks 69,120 inputs with a GMP raw-residue oracle, including
aliasing. The narrower first-row change reduces median six-limb
multiply and square CPU by about 3%. Full row unrolling saves
more only on one of the multiply samples and less on the squares.

On two independently generated 100-digit inputs, six-curve
native batches at 1M/800M use 1.6–2.4% less median CPU with
one or four workers. The 80-digit guard is within 0.4%. Curve
outcomes, discarded work, and outer and polynomial charges agree.
Two initial four-worker whole factorizations move in opposite
directions. Two counterbalanced pairs per input then give these
candidate/control ratios on the same factors and ordered ranks.

| 100-digit p30 input | Wall ratios | CPU ratios |
| --- | ---: | ---: |
| Split on deep curve 50 | 1.010, 0.966 | 1.012, 0.965 |
| Split on deep curve 36 | 0.978, 0.987 | 0.978, 0.985 |

The two medians are 1.2% and 1.7% lower in whole wall.
The thermal queries record no warning in the counterbalanced
trial. The two native and whole-call controllers use 86.405
and 53.525 wall seconds and 176.701 and 188.808 child CPU
seconds. The measured instructions are packaged in explicit
`6b4de20a`.

A fresh four-worker capture at 1M/800M on a balanced
100-digit modulus still finds six-limb Montgomery arithmetic
on 48% of sampled worker stacks. NTT appears on 19%.
The retained native allocation snapshots agree across both
images. The direct stage, RNS window and baby tree allocations
are released at owner close. The instrumented timings serve
only to account for capture overhead.

### Five-limb zero-accumulator first row

The isolated five-limb trial uses the same initial carry
schedule as the six-limb kernel. A GMP oracle checks 23,040
changed-width operand pairs plus four- and six-limb controls,
including maximum redundant inputs and both aliased outputs.
Dependent chains on two 80-digit moduli use about 2% less CPU
for multiply and 4% less for square.

The first native comparison used a prepared CFFI binding in
the control and parsed the binding at startup in the trial.
It remains an unmatched timing record. The corrected replay
uses identical prepared bindings and changes only the verified
assembly. On the 250K/65M chart paths, four counterbalanced
pairs per input preserve factors, curve ranks, paid actions,
polynomial work and discarded work. Ratios are median paired
first-row/current timings.

| Four-worker native replay | Wall ratio | CPU ratio |
| --- | ---: | ---: |
| First 16-curve miss | 1.006 | 0.971 |
| Second 16-curve miss | 0.971 | 0.971 |
| Rank-2 stage-two split | 0.980 | 0.974 |

The CPU reduction appears on all three inputs. The first miss
has mixed wall direction, including a slow first candidate
launch. All 24 calls settle in each panel. The microbenchmark,
unmatched replay and corrected replay take 1.211, 18.060 and
15.937 wall seconds and 0.677, 43.663 and 40.321 child CPU
seconds. See `prac-first-row-five-r1` and
`prac-first-row-five-charts-r1/r2`.

A disjoint panel replays four 80/90-digit p25 roots twice with
each family. Hessian CPU is 2.3–3.7% lower across four cases,
including the same stage-one and stage-two splits at 90 digits.
Edwards CPU is 2.0–2.2% lower in three cases. The fourth
has one slow candidate run and a second run within 1.3% of
control. All 40 calls preserve outcomes and charges, including
the four-limb guard. The controller takes 21.193 wall and
57.651 child CPU seconds. See `prac-first-row-five-fresh-r1`.

A separate four-limb guard uses two 70-digit roots and replayed
controls. An initial comparison halts when a reference repeat
discards less work after the same split. The revised comparison
checks accepted work and records speculative work separately.
All 48 revised calls match both accepted and discarded work
within each cell. Median candidate CPU ratios are .910–1.076
across the four cells. The slowest case is a 16-curve Edwards
miss with a control-repeat ratio of .994. The candidate also
shifts later native functions by 176 bytes. The current
package stays in place while the source of the guard variation
is unresolved. The two guard controllers take 2.342 and
15.590 wall seconds and 3.233 and 28.225 child CPU seconds.
See `prac-first-row-five-guard-r1/r2`.

The address-preserving variant branches to the first row in
the last linked object. The caller supplies the existing
register frame and the loop address. All 230 existing text
symbols keep their addresses in the measured polynomial image.
The independent GMP oracle checks 23,040 changed-width cases.
All 96 chart calls preserve settled and discarded work.

| Four-lane replay | Outlined wall ratio | Outlined CPU ratio | Other CPU ratio |
| --- | ---: | ---: | ---: |
| 70-digit Hessian, residue 1 | 0.999 | 0.998 | 0.998 control repeat |
| 70-digit Edwards, residue 1 | 1.000 | 0.998 | 0.999 control repeat |
| 70-digit Hessian, residue 2 | 1.001 | 1.001 | 1.044 control repeat |
| 70-digit Edwards, residue 2 | 0.997 | 0.998 | 0.997 control repeat |
| 80-digit Hessian, residue 1 | 0.979 | 0.976 | 0.973 inline |
| 80-digit Hessian, residue 2 | 0.980 | 0.977 | 0.973 inline |
| 90-digit Hessian, residue 1 | 0.985 | 0.979 | 0.974 inline |
| 90-digit Edwards, residue 1 | 0.982 | 0.981 | 0.980 inline |

The controls are repeated four times per case in three-arm
order. The outlined variant preserves the four-limb guard and
uses 1.9–2.4% less median paired CPU at five limbs. The
explicit ARM64 build uses it. The timing controller takes
44.311 wall and 114.987 child CPU seconds with 192 clear
thermal readings. See `prac-first-row-five-outline-r3` and
`prac-first-row-five-outline-price-r1`.

Committed-only `786202f8` reproduces the priced instructions
and addresses, passes native arithmetic and resume checks,
lint and 328 benchmark imports, and finishes all 2,164 tests
with 41 optional skips. The QA controller takes 384.448 wall
and 619.975 observed CPU seconds.

Twenty complete Factor calls compare this image with
`fd43bf70` on three fixed 80-digit p25 roots. Both use the
same SIQS binary. The paired committed/control ratios price
execution on the same ordered curve starts.

| Fixed complete call | Pairs | Median ECM wall ratio | Median complete wall ratio | Median complete CPU ratio |
| --- | ---: | ---: | ---: | ---: |
| Hessian stage-two split at rank 15 | 4 | 0.950 | 0.960 | 0.964 |
| Mixed Hessian–Edwards stage-two split at rank 11 | 4 | 0.986 | 0.990 | 0.989 |
| Hessian miss through native SIQS | 2 | 0.963 | 0.981 | 0.993 |

Every call reconstructs and preserves its settled rank
and continuation work. The rank-15 whole-wall ratios range
from .928 to .977. Mixed-hit timing crosses parity. SIQS
wall variation limits attribution of the small whole-miss
difference. The controller takes 44.999 wall and 283.518
child CPU seconds. See `prac-first-row-five-factor-r1`.

### Paired ARM64 PRAC sums and differences

The explicit ARM64 kernel loads both point coordinates once for the
sum and difference. On borrow it adds twice the modulus to the
difference. All 51,840 raw pairs agree with separate GMP operations,
including maximal operands and aliased outputs. Isolated paired CPU
ratios to GMP are .406, .445 and .337 at four, five and six limbs.

Outlining the GMP fallback removes the 64-byte fast dispatch frame.
Twenty matched native ECM pairs on five disjoint roots preserve
outcomes, charged actions, F2 setup and F3 work. The two 80-digit
roots use 0.2–0.3% less median scalar CPU and 0.9–1.0% less
four-worker CPU. The two 100-digit roots use 0.8–1.3% less
median scalar CPU and 1.2–1.4% less four-worker CPU. The 60-digit
scalar guard is mixed and the four-worker median is 1.6% lower.

| Whole Factor workload | Control wall (s) | Paired kernel wall (s) |
| --- | ---: | ---: |
| 60-digit p25, F2 split on wide curve 19 | 0.276 | 0.274 |
| 80-digit p20, F2 split on wide curve 3 | 0.178 | 0.176 |
| 80-digit p25, native SIQS fallback | 6.534 | 6.698 |
| 100-digit p30, Suyama split on deep curve 36 | 5.839 | 5.736 |

All eight calls fully factor and match settled ECM work. In the SIQS
pair, ECM wall falls from 0.288 to 0.284 s and native SIQS wall rises
from 6.170 to 6.335 s. These are individual whole-call observations.
The confirmation and whole-call controllers use 33.166 and 27.185
wall seconds. Thermal readings were unavailable.

### Fixed-prefix ECM allocation before native SIQS

On `2c85f2fb`, two exposed inputs reach a root ECM stage with native
SIQS already admitted. Each arm uses the same ordered Suyama assignments
at 200/7,700, 2,000/81,000 and 10,000/554,000. Both quotas run 10 and
30 curves in the first two tiers. The short and full quotas allow 20
and 100 in the final tier. The B4a control uses one pthread lane and
B4c uses paired ARM64 PRAC with one lane. Stage-two coverage differs.
Both ECM owners close before native SIQS.

| Input | B4a short / full wall (s) | B4c short / full wall (s) | Short / full split |
| --- | ---: | ---: | --- |
| 60 digits, p25 | 1.131 / 3.409 | 0.372 / 0.662 | Native SIQS / native SIQS |
| 80 digits, p20 | 6.548 / 2.674 | 5.780 / 0.497 | Native SIQS / ECM |

All eight calls reconstruct completely. At 60 digits the full B4c
quota adds 0.290 s of ECM and all four SIQS calls take 0.127–0.132 s.
At 80 digits both full arms find the same factor on the 66th curve of
the final tier, avoiding 5.42–5.50 s of native SIQS. The values are
single Factor calls measured inside fresh interpreter processes. The
controller used 22.73 wall and 113.57 aggregate child CPU seconds with
a peak child RSS of 309,411,840 B. Thermal readings were unavailable.

A separate census draws 96 independent uniform inputs per width.
The diagnostic stops at the first actual ECM boundary and preserves
primes and cheap preprocessing outcomes. The admission probe is
the same one used by the timed policy.

| Root digits | Finished in preprocessing including primes | Root ECM with native SIQS ready | Child ECM with native SIQS ready | First ECM without native SIQS ready |
| --- | ---: | ---: | ---: | ---: |
| 60 | 24 | 1 | 1 | 70 |
| 80 | 28 | 1 | 1 | 66 |
| 100 | 15 | 0 | 0 | 81 |

The census has no censors or missing cases. It estimates the reach
of this specific admission mode and leaves completion cost on the
affected random inputs open. The controller used 9.82 wall and 9.71
aggregate child CPU seconds. Thermal readings were unavailable.

#### Complete calls on the four uniform admissions

The four inputs selected by the census run both allowances through
the actual native SIQS boundary. This comparison includes the B4a
scalar image, B4c ARM64 PRAC with one lane, and the ordinary B4a
automatic portfolio, which uses eight ECM workers on these inputs.
Times are seconds inside Factor in fresh processes.

| Native SIQS admission | B4a scalar short / full | B4c short / full | B4a automatic | Outcome with both quotas |
| --- | ---: | ---: | ---: | --- |
| 60-digit root | 0.654 / 0.641 | 0.309 / 0.309 | 0.351 | First-tier curve 5 |
| 60-digit child | 1.095 / 3.076 | 0.404 / 0.682 | 0.953 | Native SIQS |
| 80-digit root | 0.104 / 0.104 | 0.129 / 0.127 | 0.182 | First-tier curve 4 |
| 80-digit child | 8.810 / 10.869 | 8.218 / 8.236 | 8.784 | Native SIQS |

All 20 calls reconstruct completely and the fixed quotas verify
their common curve prefixes. Both child pairs preserve the native
SIQS seed and recipe. On the 80-digit child, reducing B4c from 140
to 60 curves saves 0.363 s of ECM. Native SIQS takes 7.593–7.937 s
across that pair, and their total wall times are close. Both roots
settle in the first tier, before the quotas differ. The scoped
allowance uses the B4a scalar library's policy-checked polling path.
The controller used 57.92 wall and 377.42 child CPU seconds with a
peak child RSS of 324,550,656 B. Thermal readings were unavailable.

A follow-up on the same four inputs uses the existing zero-second
native-SIQS pretest allowance. It skips ECM on the admitted cofactor
and completes through native SIQS with the same terminal factors.
The 60-digit root and child take 0.437 and 0.306 s. The 80-digit
root and child take 7.634 and 7.812 s. On the 80-digit root, the
four-curve split is worth preserving. On the 80-digit child, the
SIQS seed, recipe and binary match the automatic control. The
zero allowance is exploratory on these exposed inputs. Its
controller uses 16.85 wall and 134.70 child CPU seconds, with a
peak child RSS of 305,332,224 B and unavailable thermal readings.

#### First-tier-only prefix on fresh affected inputs

The scalar B4a and B4c executors compare ten curves at (200, 7,700)
with the full 140-curve schedule. Prefix assignments use the full
manifest. Six fresh 60-digit and four fresh 80-digit semiprimes span
small-factor, p20 and p25 classes, with one balanced 60-digit
guardrail. The timed scope includes the native SIQS fallback.

| Input | B4c first tier (s) | B4c full (s) | Full ECM outcome |
| --- | ---: | ---: | --- |
| 60-digit p11 | 0.127 | 0.123 | First-tier curve 2 |
| 60-digit p20, mod 3 = 1 | 0.255 | 0.467 | Final-tier curve 81 |
| 60-digit p20, mod 3 = 2 | 0.240 | 0.357 | Final-tier curve 50 |
| 60-digit p25, mod 3 = 1 | 0.273 | 0.684 | Native SIQS |
| 60-digit p25, mod 3 = 2 | 0.239 | 0.650 | Native SIQS |
| 60-digit balanced | 0.271 | 0.678 | Native SIQS |
| 80-digit p11 | 0.129 | 0.126 | First-tier curve 2 |
| 80-digit p20, mod 3 = 1 | 7.074 | 0.199 | Final-tier curve 5 |
| 80-digit p20, mod 3 = 2 | 6.438 | 0.568 | Final-tier curve 84 |
| 80-digit p25 | 7.229 | 7.982 | Native SIQS |

Both native engines agree on the factor and curve rank on the
late hits. The 60-digit immediate SIQS control takes 0.248–0.285 s
across the six inputs, and the first two curves cut the p11 B4c
call to 0.127 s. The B4a scalar full runs take 1.702–3.081 s on
the other five 60-digit inputs versus 0.229–0.263 s with the
prefix. On the 80-digit p20 cases B4a scalar full takes 0.614
and 2.846 s, while the prefix takes 7.187 and 6.321 s. The
automatic portfolio completes all ten inputs.

All 58 calls reconstruct. The paired recordings verify matching
curve prefixes and preserve the native SIQS seed and recipe when
both arms miss. Two 60-digit prefix repeats differ by 1.2 and 4.8 ms.
The evidence supports offering an explicit prefix limit. At 80 digits
the cost of giving up two observed late hits is much larger than
the missed-search saving on the p25 input. These are exploratory
strata. Controllers charge 32.80 and 78.56 wall seconds and 67.08
and 580.13 child CPU seconds at 60 and 80 digits respectively.
Peak child RSS is 120,520,704 and 316,801,024 B. Thermal readings
were unavailable.

#### Packed F3 coefficient reduction

A retained Barrett inverse passes 3,072 exact comparisons against
`mpz_mod`, including aliased output and the largest numerator for
each tested limb width. Median isolated CPU ratios are 0.695,
0.696 and 0.730 at 60, 80 and 100 digits. Reusing only the normalized
divisor gives 0.939, 0.922 and 0.968.

The same reducer in an isolated `af089a67` F3 image agrees on
all ten canonical continuation outputs and work counters. Direct
F3 CPU medians fall by 0.9–1.6% at 60 and 80 digits. RNS median
ratios are 0.991–0.998, with overlap in the control repeats.
The additional retained capacity is 64 bytes per owner.

Eight matched six-curve native batches with the direct codec agree
on every outcome, settled curve, action charge and polynomial work.
Median complete native CPU ratios on the two 60-digit inputs are
0.995 and 0.995, and on the two 80-digit inputs 0.989 and 0.989.
These are exploratory fixed-work measurements. The continuation
and complete-batch controllers use 11.92 and 8.43 wall seconds
and 10.78 and 8.32 child CPU seconds. Thermal readings were
unavailable.

Four fresh whole Factor inputs repeat the comparison with checked
native SIQS handoff. All outputs, settled curve ranks, ECM work and
SIQS recipe identities match. Times are internal wall seconds.

| Input | ECM GMP reduction / reciprocal | Whole GMP reduction / reciprocal | Completion |
| --- | ---: | ---: | --- |
| 60-digit balanced | 0.404 / 0.400 | 0.630 / 0.622 | Native SIQS |
| 80-digit p20, mod 3 = 1 | 1.191 / 1.175 | 8.555 / 8.375 | Native SIQS |
| 80-digit p25, mod 3 = 2 | 1.102 / 1.096 | 1.182 / 1.175 | Final-tier curve 11 |
| 80-digit p20, mod 3 = 2 | 0.341 / 0.339 | 0.419 / 0.417 | Final-tier curve 3 |

The 80-digit p20 SIQS phase varies by 0.165 s. The p25
control repeat takes 1.180 s overall. The committed decoder
uses the retained inverse for the explicit direct codec on odd
four- and five-limb moduli. Its checked owner adds 56 bytes.
The trial used 24.41 wall and 142.98 child CPU seconds, with
295,649,280 B peak child RSS and unavailable thermal readings.

### Observed descendants of 100-digit inputs

Four uniform inputs reach their first ECM stage with a 90-digit
child. After the escalating 140-curve schedule, B4c completes one
and leaves 54-, 79- and 90-digit cofactors. The existing 53/78-digit
route does not engage on these runs. An isolated calibration adds
54 and 79 to the width predicate and keeps the same ECM grants.

| B4c outcome before the experimental handoff | B4c expanded route | B4a automatic ECM with expanded route |
| --- | --- | --- |
| 54-digit residual, 0.729 s | Native SIQS completes in 0.812 s | Leaves 73 digits in 0.942 s |
| 79-digit residual, 0.667 s | Native SIQS completes in 5.633 s | Native SIQS completes in 6.102 s |
| 90-digit residual, 0.641 s | Leaves 90 digits in 0.648 s | Leaves 90 digits in 0.864 s |
| Complete in 0.225 s | ECM completes in 0.218 s | ECM completes in 0.278 s |

A standalone preflight loads the existing 90-digit native recipe
for the unresolved child. Historical 75-second collection attempts
on a different 90-digit child both censored. Two additional
100-digit roots outside the 90-digit cohort leave 73 and 87 digits
under both backends. Both cheap controls complete in preprocessing.
The expansion trials reconstruct all twelve outcomes and use
20.04 wall and 108.69 aggregate child CPU seconds. The experiment
sources and failures are retained in the local B4c audit.

Four independently generated 100-digit parents supply 54- and
79-digit children after powers of two are removed. Both expanded
backends complete the balanced 54-digit child in native SIQS, in
0.622 and 0.980 s, and the balanced 79-digit child in 5.991 and
6.597 s. The original reference policy leaves both unresolved.
The two children with 19- and 20-digit factors complete during
ECM under both expanded backends. The opt-in keeps that ECM
allowance. All twelve calls reconstruct. The independent panel
uses 20.47 wall and 114.86 aggregate child CPU seconds, with
306,266,112 B peak child RSS.

On the committed expanded route, a follow-up applies a zero ECM
allowance at the actual admitted child. Internal wall seconds are
shown for the full and zero allowances.

| 100-digit parent with a 54-digit child | B4c full / zero | B4a automatic full / zero |
| --- | ---: | ---: |
| Constructed balanced child | 0.625 / 0.108 | 0.999 / 0.110 |
| Constructed p19 child | 0.201 / 0.111 | 0.356 / 0.112 |
| Observed uniform original | 0.804 / 0.333 | 0.940 / 0.941, 73 digits unresolved |

Matched complete calls agree on all terminal factors. Both full
scopes find the p19 in ECM. The zero ceilings use native SIQS,
which completes sooner on that input. Where both arms use SIQS,
the native recipe, seed, binary and thread count agree. The
controller uses 7.27 wall and 16.93 aggregate child CPU seconds.
These are exposed 54-digit cases, and the outcome at 79 digits
depends separately on ECM yield and native SIQS cost.

Four fresh 100-digit parents with constructed 54-digit children repeat
the full versus zero comparison on committed `87ea7d5d`. The table gives
internal wall seconds.

| Smaller child factor | B4c full / zero | B4a automatic full / zero |
| --- | ---: | ---: |
| 13 digits | 0.097 / 0.119 | 0.182 / 0.119 |
| 20 digits | 0.634 / 0.119 | 0.994 / 0.120 |
| 25 digits | 0.631 / 0.116 | 0.990 / 0.117 |
| 27 digits | 0.617 / 0.104 | 0.980 / 0.103 |

Both full policies find the p13 through ECM. B4c finds it on the second
curve of the 2,000/81,000 tier. The other three children finish through
native SIQS in every arm. Each pair agrees on all factors. Matched SIQS calls
use the same selection, build and seed. Zero ECM is faster in seven of
eight pairs, with a 22 ms regression on the B4c p13 case. The controller
uses 8.189 wall and 16.345 aggregate child CPU seconds. The result
prices the 54-digit admission after preprocessing and leaves the best
nonzero allowance and the 79-digit allowance open.

### Positive ECM allowances on 54-digit children

Six fresh 100-digit parents with 54-digit children compare zero,
25,000, 100,000 and full relative ECM work allowances on
`72d2bf50`. The two small B4c caps both retain the first-tier
splits on the p12 and one p13 child. The 25,000 cap saves 38
and 26 ms of wall time compared with immediate SIQS on those
two inputs. On the other four it adds 36–45 ms before SIQS.
The 100,000 cap finds the same two factors and adds 50–62 ms
on the four misses. The two early splits occur on ordinary
curves nine and eight at B1=200.

Both small B4a caps hand off on all six inputs before native
curve work and add 48–65 ms relative to immediate SIQS. A
targeted trace on the p13 miss finds a 212,722-unit build
admission reservation at the refusal. On that input a
750,000 cap passes image admission and refuses the 37,376-unit
program registration before a native curve. These caps price
B4a admission overhead on this build.

All 48 calls reconstruct exactly with no resource stop, and
matched SIQS calls use the same recipe, seed, binary and thread
count. The controller uses 16.289 wall and 25.187 aggregate
child CPU seconds, with 110,313,472 B peak child RSS. Thermal
readings were unavailable. See `fifty-four-child-work-r1` and
`fifty-four-pretest-refusal-r2` in the local B4c receipts.

### Ten B4c curves before the 54-digit handoff

A benchmark-only clip reuses the scheduled curve manifest on
admitted 54-digit children. It compares immediate SIQS, the
first ten curves, and the 25,000-unit allowance on eight fresh
constructed parents, two known early splits and one previously
observed uniform parent.

The prefix preserves both known early split ranks, nine and
eight, saving 24 and 33 ms against immediate SIQS in these
replays. All eight fresh children exhaust the prefix and
complete through SIQS. The prefix adds 37–46 ms against
immediate SIQS and saves 3–15 ms against the 25,000-unit arm.
On the uniform replay it takes 0.351 s versus 0.342 s with
immediate SIQS. The tested prefix remains experimental.
All 33 complete calls reconstruct, and matched SIQS identities
agree. Controller cost is 11.008 wall and 15.205 child CPU
seconds, with 100,106,240 B peak child RSS. Thermal readings
were unavailable.

### ECM allowance on 79-digit children

Four fresh 100-digit parents reduce to 79-digit children.
Three B4c arms keep the same six prefix curves at 200/7,700
and 24 wide curves at 80K/13M. Immediate SIQS skips the search.
The short arm allows 48,000 relative work units. Full B4c
allows the complete schedule. The incumbent B4a arm uses its
ordinary automatic schedule. Cells give complete-call wall
seconds, with ECM marking completion before SIQS.

| Input | Immediate SIQS | B4c short | B4c full | B4a full |
| --- | ---: | ---: | ---: | ---: |
| Fresh p17 | 5.363 | 5.530 | 0.528 ECM | 0.454 ECM |
| Fresh p20 | 4.921 | 5.244 | 5.850 | 5.990 |
| Fresh p23 | 3.543 | 3.773 | 4.584 | 4.548 |
| Fresh p39 | 6.198 | 6.570 | 7.178 | 7.332 |
| Prior p20 replay | 5.790 | 0.145 ECM | 0.146 ECM | 0.996 ECM |

The short B4c arm settles five wide misses on each fresh
input. Full B4c finds the p17 on wide curve 12 and adds
0.93–1.04 wall seconds on the other three. The short and
full B4c arms both find the replayed p20 on wide curve one.
One fresh success accounts for the lower aggregate cost of
full pretesting. All 20 calls reconstruct and complete with
no resource stops, with unchanged SIQS identities across
the B4c arms. Controller cost is 88.013 wall and 680.148
child CPU seconds, with 294,109,184 B peak child RSS. Thermal
readings were unavailable.

### Intermediate B4c allowance on 79-digit children

Five fresh 79-digit children and two replays compare a 104,000
relative work cap with the prior short, full and immediate-SIQS
policies. Every B4c arm keeps the same original 6+24 curve
stream and continuation geometry. The intermediate cap reaches
12 completed wide curves on misses.

| B4c policy | Fresh ECM splits | Total wall | Aggregate CPU |
| --- | ---: | ---: | ---: |
| Immediate SIQS | 0/5 | 26.919 s | 236.157 s |
| 48,000 work units | 1/5 | 23.020 s | 182.140 s |
| 104,000 work units | 3/5 | 10.975 s | 79.783 s |
| Full 6+24 curves | 4/5 | 7.378 s | 43.948 s |

The intermediate allowance retains wide ranks seven, eight and
four on fresh p16, p17 and p22 cases. The full plan also finds
the fresh p19 at rank 14. On the balanced fresh miss, the
intermediate policy takes 5.227 s, compared with 5.733 s for the
full schedule and 4.814 s with immediate SIQS. Both intermediate
replays split at their original ranks, 12 and one. The small
constructed panel supports pricing late opportunities around
those ranks on a separate input population.

All 28 calls complete and reconstruct, with matching downstream
identities and no resource stops. Controller cost is 92.008 wall
and 698.034 child CPU seconds, with 291,520,512 B peak child RSS.
Thermal readings were unavailable.

### First ECM admission on uniform 79-digit children

Draw 160 uniform odd 79-digit integers and multiply each by a
power of two to form a 100-digit parent. Run ordinary preprocessing
and stop at the first actual ECM entry. Nine 79-digit and fourteen
78-digit cofactors admit native SIQS. Twenty-nine calls finish in
preprocessing. The remaining 108 reach other ECM boundaries.
All inputs reconstruct and the observation has zero resource
stops. This is the declared population of embedded uniform
79-digit integers. The 5.753-wall-second census freezes an admitted
cohort for complete policy comparisons.

### ECM allowance and descendant SIQS on admitted 79-digit children

On committed `6b4de20a`, compare allocations on all nine admitted
79-digit cases from the uniform census. The B4c arms use
six 200/7,700 curves and up to 24 at 80K/13M. The middle
allowance caps work at 118,000. The automatic B4a reference
uses its existing tiers and worker policy. The aggregate times
include incomplete bounded calls.

| Allocation | 79-digit ECM splits | Complete factorizations | Wall | CPU |
| --- | ---: | ---: | ---: | ---: |
| Immediate SIQS | 0/9 | 8/9 | 49.776 s | 423.435 s |
| B4c middle | 7/9 | 6/9 | 15.502 s | 97.031 s |
| B4c full | 7/9 | 6/9 | 15.952 s | 96.821 s |
| Automatic B4a full | 8/9 | 7/9 | 11.386 s | 70.316 s |

After ECM splits, the B4c arms exhaust their schedules on
60-, 64- and 67-digit descendants. The experimental expanded mode
has no native SIQS recipe at those widths when the original
100-digit configuration has no SIQS selection. B4a finishes
the 67-digit descendant with ECM and leaves the other two.
Immediate SIQS on the 79-digit case leaves the same 64-digit
descendant on its incomplete call. All 48 calls, including
three cheap-exit guards per arm, reconstruct without a
resource stop. Controller cost is 100.801 wall and 695.269
child CPU seconds. Thermal queries record no warnings.

Both existing native SIQS images split each of the three
observed residuals in direct arithmetic checks. With four
threads, the numeric image takes 0.194, 0.355 and 0.819 wall
seconds at 60, 64 and 67 digits. The short image takes 0.207,
0.374 and 0.914 seconds. All six direct splits reconstruct.

Adding just those widths to the expanded-child lookup in a
benchmark prototype completes all nine replayed parents at
the 118,000 allowance. The matched control completes six.
Aggregate wall is 15.743 s for the prototype and 15.128 s
for the control, and CPU is 95.976 and 93.606 s. The 79-digit
tier receipts and shared SIQS identities agree. All 24 calls
include three cheap-exit guard pairs and have no resource
stops. Controller cost is 34.873 wall and 193.365 child CPU seconds,
with no recorded thermal warning. The prototype was selected
from these residuals and needs independent confirmation.

### Interpolated native SIQS band for smaller descendants

A second census draws 320 independent uniform odd 79-digit
values, embedded in 100-digit parents with powers of two.
Preprocessing completes 77 parents. Native SIQS admission at
the first ECM boundary identifies 16 cofactors at 79 digits
and 19 at 78. The census takes 11.244 wall and 11.090 CPU seconds.

Compare the three-width prototype with the existing route on
all sixteen 79-digit admissions, the first eight 78-digit
admissions, and three cheap exits. Both policies complete
20/24 admitted parents. No result uses the newly eligible
widths. Two ancestor SIQS runs produce different downstream
splits with the same native identity and seed. One completion
changes in each direction. The trial preserves all receipts
and exact reconstruction. It cannot estimate a narrow-route
effect. Controller 140.538 wall and 950.851 CPU seconds.

The fresh misses leave five distinct residuals at widths 49,
58, 65 and 68. Direct four-thread SIQS runs split all five
and the three balanced interpolation guards at 55, 62 and 69
with both the short and numeric images. Numeric elapsed time
ranges from 0.030 to 1.259 seconds. A prototype uses that
image for previously uncovered 49–69-digit widths, while
retaining the measured 53–54 and 78–79 recipes. On the seven
parents selected to exercise the new handoff, matched bounded
calls complete 7/7 with the band versus 4/7 with the control.
New handoffs run at 49, 58, 65 and 68 digits. These are
exploratory replays.

For a disjoint prospective test, take the first two previously
untimed admissions at each of 55, 58, 61, 64, 67 and 69 digits
from the uniform census. Hold the 118,000 ECM allowance and
recipe fixed. The band completes 12/12 against 7/12, including
five new native SIQS splits. Aggregate wall is 6.789 versus
6.053 seconds and CPU is 12.882 versus 6.051 seconds. Two
70-digit boundary controls and three cheap exits retain their
completion outcomes. All 34 calls reconstruct without resource
stops. Controller 20.736 wall and 26.521 child CPU seconds.
Thermal queries report no warnings. These observations price
an explicit handoff on the sampled widths. Unsampled interior
widths use bit-length interpolation.

### ECM allowances before the ranged native SIQS handoff

A committed-image replay on the twelve previously observed
55–69-digit admissions includes three cheap exits and compares
immediate SIQS, two B4c caps, and two incumbent B4a allowances.
B4c retains the same plan and starts, with six 200/7,700 curves
and up to 24 at 80K/13M. The B4a comparisons use the incumbent's
own plan. The same admitted SIQS owner and seed are used on
B4c misses. All 75 calls complete and reconstruct.

| Allowance | In-band wall | In-band CPU | Initial native SIQS handoffs |
| --- | ---: | ---: | ---: |
| Immediate SIQS | 7.165 s | 24.173 s | 12 |
| B4c 48,000 | 7.249 s | 19.509 s | 7 |
| B4c 118,000 | 6.729 s | 12.664 s | 5 |
| B4a 48,000 | 7.554 s | 24.462 s | 12 |
| B4a full | 13.749 s | 46.999 s | 8 |

The replay favors immediate SIQS at 55, 58 and 61 digits, and
additional B4c work at 67 and 69. Freeze a per-cofactor trial
rule of zero work at 49–63 digits, 48,000 at 64–65 and
118,000 at 66–69. The thresholds interpolate between the
sampled widths. Controller cost is 55.313 wall and 140.002
child CPU seconds.

A separate census observes the first actual ECM admission in
256 uniformly drawn original 100-digit integers and 384
100-digit parents formed from independent odd 79-digit draws.
Six uniform originals admit ranged-mode SIQS, one at 68,
three at 78, and two at 79 digits. The two populations have
44 and 100 preprocessing completions, and the embedded sample
has 129 admissions. All 640 reconstruct with no resource stop.

On four previously untimed embedded admissions per band, both
the frozen rule and zero work complete 12/12 in about 7.12 wall
seconds. The rule uses 17.167 CPU seconds versus 23.581 at zero
work. Flat B4c at 118,000 completes 11/12 in 6.446 wall and
12.277 CPU seconds. Full B4a completes 11/12 in 8.357 wall and
25.440 CPU seconds. Both incomplete calls recover a factor
from a 63-digit cofactor and exhaust ECM on its 47-digit
descendant, outside this SIQS mode. On the one uniformly drawn
68-digit admission, the first wide B4c curve completes the
factorization in 0.122–0.123 seconds, versus 0.910 seconds for
immediate SIQS and 0.151 seconds for full B4a. Three cheap-exit
guards finish without engaging ECM or SIQS. All 64 calls
reconstruct without resource stops.

On a replay of the affected parent, the existing short SIQS
image factors the exact 47-digit residual directly in 0.028 s
with four threads. A benchmark-only 46–48-digit immediate
handoff completes the parent in 0.252 s under B4c and 0.442 s
under B4a. The corresponding stock runs exhaust on the same
47-digit residual in 1.041 and 0.998 s. Each pair retains the
same settled ancestor tiers and exact factors agree with the
complete oracle. A 68-digit guard retains its ECM route.
This verifies the handoff on one observed parent, with fresh
46–48-digit admissions needed to value a broader policy.

The width rule saves CPU on the affected embedded cohort with
the same wall and completion as immediate SIQS. The uniform
sample establishes one in-band observation at these widths.
The existing opt-in mode continues to take a caller-supplied
allowance. The rule remains a benchmark prototype.

#### Current short SIQS timing boundary

The committed executable at `67d690b4` replays the earlier embedded
100-digit parent with B4c and two selected natural 60-digit parents
with automatic B4a. Immediate and after-ECM short SIQS both complete
all three. The ranged control completes one, exhausts its schedule
on the 47-digit descendant of the 100-digit parent and exceeds the
384 MiB RSS grant on the 60-digit parent after exhausting ECM on its
46-digit descendant.

For the 100-digit case, the control takes 1.089 s and the immediate
and after-ECM arms take 0.217 and 1.075 s. The 63-digit ancestor has
identical recorded stage events. Both new arms use the same 47-digit
SIQS image, four workers and seed. The 46-digit rescue takes 0.163
versus 0.827 s with immediate and after-ECM handoff. On the other
60-digit parent, ECM already splits the 47-digit target. Immediate
SIQS also completes in 0.172 s, versus 0.225 s for the ranged control.

All nine calls reconstruct and independently checked prime labels
agree. The controller charges 6.796 wall and 11.241 child CPU seconds.
Thermal readings are unavailable. This is a selected-path feasibility
replay. A fresh cohort must price the tradeoff between bypassing
useful ECM and avoiding its misses. See
`short-descendant-timing-boundary-r1` in the local receipts.

#### Natural short-descendant census and installed handoff

A fresh independent draw on the checked `67d690b4` image observes
the first ECM admission after ordinary preprocessing. It retains
all 384 original inputs at each of 60 and 100 digits, with no
censored cases. Thirty natural 60-digit inputs reach ECM first
on a 46–48-digit cofactor (7.8%, Wilson 95% interval 5.5–10.9%).
This occurs on none of the 384 natural 100-digit inputs at the
first boundary. At 100 digits, 289 first ECM admissions retain
at least 80 digits and 214 retain at least 90. The census stops
before ECM and provides no rate for later descendants.

On the first four 60-digit admissions per short width, compare
immediate short SIQS, short SIQS after full ECM and the ranged
control. The automatic B4a cases complete 12/12, 12/12 and 10/12
in 2.811, 6.055 and 6.889 wall seconds respectively. The explicit
B4c schedule uses six curves at 200/7,700 and 24 at 80K/13M.
It completes 12/12, 12/12 and 10/12 in 1.928, 3.725 and 4.400 s.
Each full-search arm obtains ten target ECM splits. In each
backend the after-ECM arm launches short SIQS on its two misses.
Fixed-work and factor rank claims between backends require their
numerical schedules to match.

Use the other 18 natural admissions to compare the existing
`native-siqs-short-descendant-pretest` option with its extended-range
predecessor. The two arms within each backend keep their original
input, settings, and allowance. Every call starts a fresh process.

| ECM backend and explicit route | Complete parents | Whole Factor wall / CPU | Cold wall |
| --- | ---: | ---: | ---: |
| Automatic B4a, extended range | 15/18 | 7.584 / 16.470 s | 10.144 s |
| Automatic B4a, short descendant | 18/18 | 3.445 / 4.543 s | 6.014 s |
| Explicit B4c, extended range | 18/18 | 4.375 / 4.374 s | 8.386 s |
| Explicit B4c, short descendant | 18/18 | 2.153 / 3.240 s | 6.118 s |

The short mode resolves all three B4a controls that exceed the
384 MiB RSS grant following ECM exhaustion. Among shared
completions it saves median wall of 63 ms in B4a and 40 ms in
B4c. B4c is faster on 11 pairs and slower on seven, with paired
differences from −67 to +695 ms. All 36 short jobs use the checked
four-worker image and drain. Exact factors and certainty labels
agree across completed calls. Two unused adjacent-width controls
and two cheap exits preserve completion. The holdout controller
charges 37.438 wall and 47.317 child CPU seconds. Thermal
readings are unavailable. These are conditional costs for observed
admissions. At 100 digits the immediate priority remains the
large first cofactors and the handoff after an actual paid split.

See `short-descendant-natural-r1` and
`short-descendant-installed-holdout-r1` in the local receipts.

#### Paid ECM and complete SIQS handoffs on natural 100-digit parents

A width-stratified pilot follows 16 unused first ECM admissions
from the same 100-digit census and two cheap exits on the checked
`67d690b4` image. The two engines keep the escalating 140-curve
numerical schedule and the explicit 72–77-digit descendant policy.
B4a uses its automatic eight-lane native packet. B4c uses four
native PRAC lanes with paired continuation.

Both engines produce identical split sequences and remainders.
Fourteen of the 16 admissions find a paid ECM split. Six complete
through ECM, seven reach native SIQS after paid ECM, and three
exhaust the applicable ECM schedules with unresolved 80-, 90-
and 92-digit cofactors. The 80-digit cofactor follows a paid split.
The other two remain at their first ECM widths. Including the two
cheap exits, the paid path through actual owner admission takes
19.574 wall / 71.137 CPU seconds for B4a and 6.091 / 14.233 for
B4c. This comparison ends before SIQS collection.

Replaying all seven admitted relation jobs completes all seven
parents with either backend and verifies exact terminal factors.
The 51-, 62-, 63-, 66-, 74-, 76- and 77-digit jobs retain the
observed four-worker recipe, seed and library within each backend.

| ECM backend | Complete parents | Whole Factor wall / CPU | Cold wall |
| --- | ---: | ---: | ---: |
| Automatic B4a | 7/7 | 48.635 / 183.351 s | 51.110 s |
| Explicit B4c | 7/7 | 38.676 / 143.462 s | 40.845 s |

The 74-, 76- and 77-digit cases account for about 90% of B4c
wall. The 77-digit parent takes 15.868 s with B4c. On the unresolved
80-digit cofactor, an isolated after-ECM route admits the existing
calibrated 80-digit image with ten workers. It reaches the same
residual in both backends and both runs stop at the 104 CPU-second
grant without a factor, after 14.588 s under B4c and 15.165 s under
B4a. The controls leave this cofactor unresolved in 0.560 and
1.702 s, respectively. These observations establish admission and
a censored completion endpoint for that residual.

The replay controller uses 126.376 wall and 549.921 child CPU
seconds. Its first run reserves more resources per cell than
remain for three untouched 51- and 63-digit calls. A second
identity carries the earlier charge and settles those three
calls on smaller individual grants within the original group
limit. Every run reconstructs. Thermal readings are unavailable.
The pilot is stratified by first ECM width and the complete-call
sample is conditional on admission. See
`natural100-paid-frontier-r1`, `natural100-paid-handoffs-r1`
and `natural100-paid-handoffs-tail-r1`.

#### Ten-worker SIQS and wider ECM on natural 100-digit descendants

The three natural 100-digit parents that hand off at 74, 76 and
77 digits exercise both installed worker modes on `67d690b4`.
The matched B4c ECM prefix, cofactor, SIQS code and numerical
settings agree. All six work through the native owner and
complete with identical verified factors.

| SIQS workers | 74 digits wall | 76 digits wall | 77 digits wall | Whole Factor wall / CPU |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 7.382 s | 11.537 s | 16.073 s | 34.992 / 132.799 s |
| 10 | 4.693 s | 7.202 s | 10.050 s | 21.946 / 144.266 s |

Marked sieve positions differ by less than 0.03% in each pair.
Native worker CPU increases from 127.139 to 138.549 s. Cold
wall falls from 35.612 to 22.652 s. The controller uses 58.498
wall and 278.386 child CPU seconds. These are three retained
expensive handoffs selected for the worker comparison.

A separate suffix trial uses these three exhausted cofactors
and the 80-, 90- and 92-digit unresolved targets from the same
paid pilot. Each target takes the same eight fresh ordinary
Suyama starts in the 80K/13M and 250K/130M native arms. Pinned
GMP-ECM 7.0.7 uses the same starts at 250K/130M. Both native
arms use four PRAC lanes and cubic RNS continuation. The
reference uses four processes and its automatic continuation.
The shallower arm finds zero splits. Both deep arms find the
same two divisors at ranks two and four, on 76 and 92 digits.
Isolated wall / CPU is 0.887 / 3.144 s for the shallower native
arm, 2.287 / 8.634 s for the deeper native arm and
4.634 / 16.770 s for GMP-ECM. All settle.

The whole Factor replay preserves the original 140-curve prefix
and inserts the deep batch only after exhaustion at each retained
target. The controls and shared misses take the same ten-worker
native SIQS route when applicable.

| Handoff ECM extension | Complete | Whole Factor wall / CPU | Cold wall |
| --- | ---: | ---: | ---: |
| None | 3/6 | 23.226 / 146.397 s | 24.792 s |
| B4c 250K/130M, eight starts | 4/6 | 18.635 / 109.636 s | 20.202 s |
| GMP-ECM 250K/130M, eight starts | 4/6 | 20.197 / 115.899 s | 21.724 s |

Both deeper arms avoid 76-digit SIQS, bringing that parent from
7.378 s to 0.509 s for B4c and 0.646 s for GMP-ECM. They also
complete the previously unresolved 92-digit target by finding its
21-digit prime divisor with a 71-digit probable-prime complement.
The 80- and 90-digit targets remain unresolved. All exact
results and the common paid ECM prefix agree. The whole-call
controller uses 67.331 wall and 376.707 child CPU seconds.
Thermal readings are unavailable. The reused paths establish
feasibility and leave the split rate and net effect on fresh
admissions open. See `natural100-wide-siqs-workers-r1`,
`natural100-wide-ecm-suffix-r1` and `natural100-wide-ecm-whole-r1`.

#### Prospective wide ECM after exhaustion on natural 100-digit descendants

The checked `67d690b4` image follows 52 previously unused
100-digit parents selected by their first ECM width and one
cheap exit. The first exhausted proper odd descendant at
72–100 digits is the sole extension target. This yields 30
targets, seven with a native SIQS admission and 23 without
one. All 53 paths preserve exact reconstruction and settle
without resource stops. Four admitted and eight unresolved
whole-call pairs are frozen before the suffix experiment.

Eight 250K/130M Suyama starts add three stage-two splits
in the 30 eligible paths, one of seven before SIQS and two
of 23 without fallback. The observed ranks are two at 79
digits, one at 93 and three at 94. The same seed rule is
used as in the preceding pilot. All batches settle and
spend 14.200 wall / 54.011 CPU seconds.

| Whole-call cohort | Factor completions, control / extension | Factor wall, control / extension | Factor CPU, control / extension |
| --- | ---: | ---: | ---: |
| Four frozen native handoffs | 4/4 / 4/4 | 31.087 / 20.051 s | 213.232 / 126.986 s |
| Eight frozen targets without fallback | 0/8 / 0/8 | 3.198 / 7.067 s | 8.734 / 23.686 s |
| Two additional split witnesses | 0/2 / 2/2 | 0.716 / 1.190 s | 2.025 / 3.773 s |

The 79-digit case completes in 0.574 s with the extension
versus 15.178 s through SIQS under the control. The other
three native handoff cases take longer with the extension.
They keep the same ten-worker recipe and marked positions
differ by less than 0.06% per case. The median paired wall
difference in the four handoff cases favors the control by
0.506 s. The two additional witnesses both expose 21-digit
divisors. Their complements are probable primes. These two
witnesses are selected after the component splits, apart
from the frozen twelve complete-call pairs.

On five retained stage-two hits from both studies, fixed
polynomial geometry at 80K/130M recovers all five divisors.
The 79-digit hit moves to rank five. At 250K/13M three
divisors recur, and at 80K/13M two recur. Repricing 80K/130M
on all 30 prospective targets preserves the same three
splits and all 27 shared misses. Paid miss wall / CPU
is 8.044 / 30.807 s, versus 13.522 / 51.491 s at 250K/130M.
A whole-call replay reproduces the three changed outcomes
within 0.55 s each and the exact downstream results on two
miss guards. The reduced B1 recipe was chosen after observing
these paths and needs disjoint evidence for adoption.

The 53-parent frontier, 30 suffixes and 28 paired Factor
calls charge 32.563, 20.353 and 71.742 controller wall seconds,
respectively. All checks reconstruct and all thermal readings
are unavailable. See `natural100-wide-ecm-prospective-r1`,
`natural100-wide-ecm-confirm-r1`, `natural100-wide-hit-depth-r1`
and the two `natural100-wide-lower-b1` runs.

#### Installed wide 100-digit descendant policy

`17f1da13` adds the explicit wide-descendant allocation for
the existing four-worker ARM64 reference executor. The first
proper odd descendant of at least 72 digits gets eight
80K/130M Suyama starts after exhausting the standard
140-curve prefix. The checked cubic continuation keeps the
existing native SIQS route on a miss. Resume retains the
settled prefix, cofactor grant and native batch identity.

The committed `76f155a5` image executes all three focused
checks, lint and 329 benchmark imports. The 2,266-test suite
passes 2,224 with 41 optional skips. Its only error is a denied
`ps` process query in the existing RSS observer test. That
test passes under a scoped rerun from the same image. The
native library inventory retains all 30 previous hashes.
The checks verify a mid-batch resume of the real 79-digit hit
at rank five, the original pretest work ceiling, and the seed
at a resumed native SIQS boundary.

A live replay on that image uses the installed policy without
benchmark routing. The three previously measured changes at
79, 94 and 93 digits complete in 0.451, 0.463 and 0.567 s.
The 73- and 97-digit misses preserve the earlier exact
outcomes. The 73-digit job uses the same native SIQS build,
seed, recipe and ten workers. Every replay reconstructs and
preserves the original settled ECM tiers. The controller uses
8.689 wall and 40.602 child CPU seconds. The first replay
runner selected an older Python image and stopped before any
paid factorization. A new runner identity retains that charge
and verifies the correct committed image before dispatch.
See `qa-wide-descendant-76f155a5-r1-{focused,full}`,
`qa-wide-descendant-observer-r1` and
`wide-descendant-packaged-r2`.

#### Installed wide descendant policy on a disjoint uniform draw

The committed `76f155a5` image takes a fresh uniform draw of
96 natural 100-digit integers. Before the first relation job,
40 reach the installed policy's exhaustion boundary. Four
have an eligible native SIQS handoff there and 36 exhaust
without one. There are 18 preprocessing completions, 31
earlier ECM completions, six other relation entries and one
unaffected unresolved parent. No probe hits a resource cap.

The installed eight-start 80K/130M extension opens on all
40 targets and adds one split. Its seventh curve finds a
22-digit divisor of a 94-digit target during stage two and
completes the parent. None of the four SIQS jobs is avoided.
The whole-call panel is frozen before the candidate runs,
using all four relevant handoffs, the first twelve eligible
paths without a fallback, and four already-completed guards.

| Cohort | Factor completions, control / extension | Factor wall, control / extension | Factor CPU, control / extension |
| --- | ---: | ---: | ---: |
| Native handoff | 4/4 / 4/4 | 32.812 / 33.809 s | 220.844 / 226.278 s |
| No fallback | 0/12 / 1/12 | 4.415 / 7.596 s | 12.061 / 24.344 s |
| Earlier completions | 4/4 / 4/4 | 0.502 / 0.455 s | 0.947 / 0.875 s |

The newly completed parent takes 0.620 s. Its control leaves
the cofactor unresolved in 0.327 s. Every SIQS pair retains
the same cofactor, library, seed, recipe and ten-worker team.
Elapsed increases by 59–624 ms on those four pairs.
The 20 measured pairs preserve exact factors and remaining
values where the extension misses. All settle without
resource stops. The controller uses 90.160 wall and 495.213
child CPU seconds. Its scope is conditional on the frozen
admission strata. The disjoint draw supports keeping the
policy opt-in for additional completion.

A controlled profile repeats the ordered eight-curve miss
on fresh case `ind-003`, with a 94-digit modulus. All
observers preserve the exact curve, action and polynomial
counts. Sampling increases the clean CPU from 6.245 to
10.201 s for ten retained batches. Allocation logging raises
it to 18.289 s. The sampled worker stacks put 2,153 of 2,904
samples under the stage-two continuation and 827 under the
RNS window kernel. These groups overlap the polynomial
product dispatcher. The controller spends 712 of 726 main
thread samples waiting. Heap captures attribute 25.44 MB
of live allocations inclusively to stage two, with 14.52 MB
under tree construction and 5.56 MB on RNS paths.
All tracked native allocations release at owner close.
The retained PyPy heap grows by about 42 KB.

A follow-up compares available codecs on six width-stratified
misses and the fresh rank-seven hit. Native variants and
pinned GMP-ECM 7.0.7 use the same Suyama starts and 80K/130M
bounds. They settle all common misses and find the same proper
divisor at rank seven. The native variants use cubic RNS
continuation. GMP-ECM uses its own stage two.

| Backend or codec | Six common misses, wall / CPU |
| --- | ---: |
| Installed B4c RNS | 1.613 / 6.160 s |
| B4c radix-four RNS | 1.541 / 5.892 s |
| B4c fixed-limb CRT | 1.617 / 6.173 s |
| GMP-ECM 7.0.7 | 3.161 / 11.287 s |

Radix four lowers miss CPU by 4.4% in this small component
panel. The fixed-limb CRT arm is close to the existing
codec. The result motivates testing transform and tree
geometry together on fresh paths. See
`wide-descendant-random-r1`, `wide-descendant-profile-r1`
and `wide-descendant-transform-r1`.

#### Two giant blocks for the wide descendant continuation

At 80K/130M with wheel 30,030, the installed block size of
2,160 processes 4,327 giant rows as 2,160, 2,160 and seven.
Blocks of 2,880 and 1,447 retain the same covered rows and
remove one product and remainder pass. The candidate retains
ordinary RNS and the compact baby tree. A two-case layout
screen favored that combination over the tested radix-four,
flat, small-kernel and grouped-evaluation variants.

On six training misses, baseline and repeated baseline CPU
are 6.057 and 5.989 s. A balanced two-block split uses 5.979 s
and the 2,880-row candidate uses 5.962 s. The selected shape
keeps the exact rank-seven factor on the retained hit.

On ten width-stratified targets withheld from geometry
tuning, both variants exhaust the same eight starts in each
call with identical outcomes and no resource stops.

| Maximum giant block | Wall | CPU | Charged polynomial work |
| ---: | ---: | ---: | ---: |
| 2,160 | 2.919 s | 11.201 s | 15.632 billion |
| 2,880 | 2.714 s | 10.390 s | 12.923 billion |

The 2,880-row arm uses less CPU in nine pairs. Its median
paired CPU ratio is 0.942, with observed ratios from 0.781
to 1.078. All ten pairs are misses, so this prices only the
ECM component. The three stages consume 27.775 controller
wall and 71.726 child CPU seconds. See
`wide-descendant-geometry-r1`.

The whole-call replay compares that frozen geometry with
the installed route on the same checked native image.
It replays the four native SIQS handoffs from the uniform
draw, six no-fallback misses from the geometry holdout,
the retained stage-two hit and two earlier-exit guards.
All 26 calls reproduce the exact outcome and paid ECM
tier prefix. Each SIQS pair preserves its cofactor, seed,
recipe, library and ten-worker team. Marked sieve positions
differ by at most 0.022% within a pair.

| Cohort | Complete in both | Installed wall / CPU | Two-block wall / CPU |
| --- | ---: | ---: | ---: |
| Six no-fallback misses | 0/6 | 3.967 / 12.823 s | 3.856 / 12.344 s |
| Four native SIQS handoffs | 4/4 | 32.712 / 220.320 s | 33.642 / 225.612 s |
| Retained seventh-curve hit | 1/1 | 0.655 / 2.151 s | 0.634 / 2.070 s |

The six no-fallback pairs have a median CPU ratio of
0.970 and a range of 0.920–0.977. Their largest process
RSS is 120.91 MB for the installed geometry and 119.21 MB
for two blocks. One 78-digit SIQS pair accounts for the
aggregate wall increase. The other three pairs differ by
at most 93 ms each. The SIQS work is comparable and the
whole-call aggregate offers no demonstrated improvement
for that group. Both earlier-exit guards bypass the suffix.
The whole-call controller uses 83.407 wall and 483.230
child CPU seconds. Thermal telemetry is unavailable.

The native checkpoint settles four curves, closes the
owner, rejects mismatched geometry and resumes to the same
verified stage-two factor at rank seven. The 140-start
prefix and prior grant remain saved. The first checker's
report expected one job record after resume, and failed
after the resumed run produced separate canceled and
completed records. The corrected checker verifies both
records. The first and second checkers charge 0.630/1.613
and 0.637/1.619 wall/child CPU seconds, respectively.
See `wide-descendant-two-block-whole-r1/r2`. The new
geometry remains a measured preview.

The two-block CPU and heap capture repeats the same
94-digit miss used in the original profile. All observers
replay the same ten batches with identical ordered
outcomes and charges. Clean, sampled and malloc-logged
batch CPU totals are 12.360, 14.056 and 16.837 s. Clean
batch CPU ranges from 0.619 to 1.603 s, so these captures
price observer perturbation and attribute the remaining
work. The interleaved clean trials supply speed comparisons.

Stage two appears on 2,095 of 2,820 lane samples, including
957 RNS-window, 810 tree-build and 759 scaled-evaluation
samples. The categories overlap. Tree products call
forward and inverse passes, project GMP limbs into the
prime basis, then accumulate and reduce coefficients.
The main thread waits on 689 of 705 samples. Retained
allocation groups attribute 24.08 MB inclusively to
stage two, with 14.90 MB under tree construction and
6.97 MB along RNS buffer and coefficient paths. The
retained stacks include reads and copies of the tree
coefficients through the evaluator. These native
allocations release on close. Reachable PyPy objects grow
by 44.8 kB between ready and retained snapshots. The
next arithmetic screen should prioritize the product
shapes in the RNS windows. The capture charges 15.900
wall and 47.669 child CPU seconds. See
`wide-descendant-two-block-profile-r1`.

#### Rolling flat storage for wide giant trees

An isolated image reuses two flat coefficient buffers for
the root-only giant tree and retains the compact baby
tree and logical copy charges. Its source hashes differ
only for `trees.c`, with the same GMP and prepared bindings.
It preserves the charged polynomial work on all six misses
and the factor at rank seven. At the two-block geometry,
miss wall / CPU is 1.970 / 6.973 s for nested storage and
2.224 / 6.926 s for flat storage. The flat CPU median
ratio is 0.964, with worse CPU on two cases. Its busiest
process peaks at 104.84 MB, versus 107.07 MB for nested.
The storage reuse has no convincing net timing gain and
remains isolated. The controller uses 10.088 wall and
20.989 child CPU seconds. See `wide-descendant-giant-flat-r1`.

#### Short products in the two-block continuation

A scalar recorder on 33- and 39-byte descendants traces
37 polynomial shapes at 80K/130M with the 2,880-row block
limit. Both cold repeats preserve the eight ordered starts,
terminal outcomes, and F3 charges from the four-worker
replays. Each recorder closes and publishes with zero dropped
shapes. Summed recorded CPU exceeds clean CPU by 19.1% and
2.7%, respectively. Shape ranks guide the next measurement.
The uninstrumented calls supply performance comparisons.

The two most expensive packed shapes on both inputs are
the 65-by-128 middle window [64,128) and the 65-by-65 full
monic product. Each occurs 352 or 440 times, respectively,
per eight starts. The first product's wrapped terms land
before coefficient 64. The second fits period 128 after
the two leading ones are removed and restored. Against the
GMP schoolbook oracle with maximum and seeded dense
coefficients, ordinary RNS preserves each coefficient and
uses 44–45% of packed CPU for the middle window and 82–85%
for the monic product.

The isolated selector stays within 33–42-byte moduli and
the two-block geometry. Live UBSan checks verify exact
coefficients, both operand orders in the cyclic selector,
the monicity guard and packing at 31 and 32 bytes. Four
affected clean ECM misses use 4.512 s CPU with the existing
selector and 4.538 s with the two short transforms, preserving
all outer actions. The two smaller guards keep the original
work. The seventh-curve stage-two hit is unchanged.

Seven whole Factor paths withheld from timing and tuning,
one retained hit and one retained ten-worker SIQS handoff
replay with matching factors, prior tiers and handoff
identity. The seven paths without fallback use 6.446/20.228
wall/CPU seconds with the established selector and
7.749/21.963 with the short transforms. F3 work falls from
8.669 to 5.860 billion units. Median paired CPU ratio is
1.014, with observed ratios from 0.969 to 1.836. One
35-byte pair contributes 1.622 of the 1.734 s CPU increase.
The retained hit and SIQS handoff show no whole-call gain.
The selector stays experimental.

The census, direct products, first live check, corrected
live check and whole replays charge 9.484/8.952,
0.612/0.335, 3.547/3.205, 9.114/18.553 and
45.113/184.916 controller wall/child CPU seconds,
respectively. The first live harness rejected a legitimate
31-byte guard because its input check started at 32 bytes.
It had already checked both affected moduli. The corrected
harness reuses that exact library and checks both lower
guards before timing. See `wide-descendant-shapes-r1`,
`wide-descendant-short-products-r1/r2` and
`wide-descendant-short-products-whole-r1`.

#### Binary convolution with exact correction for the wide products

The same census finds two recurring products of length
4,327 with a selected Good–Thomas period of 6,144. Both
operands fit a 4,096-term cyclic transform. Each of the
231 high coefficients wraps to one distinct low index.
An isolated RNS implementation computes those high
coefficients from a 512-term product of the reversed
231-coefficient suffixes. It subtracts the wrapped
contributions and restores the high coefficients needed
by the full-product caller.

GMP schoolbook checks cover the 1,448-by-2,880 full product
and the 1,447-by-2,881 low window [0,2880) on both recorded
moduli. Maximal and seeded dense coefficients agree at
every requested index. The binary correction uses 74–81%
of the mixed-period CPU in the direct timed products.
Both strategies use the same reconstruction basis. This
stage uses 4.565 wall and 3.837 child CPU seconds including
the isolated native build.

Two counterbalanced four-worker replays at each of five
75–97-digit misses and the retained hit preserve all
ordered starts, exact results and outer actions on misses.
Using each case's two-run mean, total miss CPU falls from
5.205 to 5.072 s and total miss wall is 1.365 and 1.364 s.
Paired CPU ratios across the misses range from 0.941 to
0.995, with median 0.975. The retained factor still
settles at curve seven in stage two. The controller uses
11.820 wall and 29.590 child CPU seconds. The result
advances the candidate to disjoint whole-call, cancellation
and checkpoint checks. See `wide-descendant-wrap-correction-r1`
and `wide-descendant-wrap-batch-r1`.

Eight no-fallback parents from the uniform draw, withheld
from transform timing, now replay through whole Factor with
the same two-block geometry. Both builds keep the same
factors, unresolved cofactors, tier quotas and ordered
outcomes. The same verified stage-two hit and two retained
SIQS handoffs serve as integration guards.

| Whole-call cohort | Complete in both | Mixed period wall / CPU | Binary correction wall / CPU |
| --- | ---: | ---: | ---: |
| Eight withheld no-fallback paths | 0/8 | 7.839 / 25.184 s | 7.072 / 23.028 s |
| Retained seventh-curve hit | 1/1 | 0.674 / 2.191 s | 0.643 / 2.098 s |
| Two retained SIQS handoffs | 2/2 | 16.215 / 105.981 s | 16.866 / 106.730 s |

Median CPU ratio for the eight no-fallback pairs is 0.983,
with ratios from 0.625 to 1.116 and four CPU savings.
One 80-digit case contributes 1.907 of the 2.155 CPU-second
aggregate difference. Process peak RSS in that cohort is
119.93 and 120.23 MB. Both downstream SIQS jobs use the same
input, library, workers, recipe and seed, with marked
positions within 0.004%. Their total wall is higher in the
candidate. These results price a variable whole-call effect
and leave the correction experimental.

A separate UBSan harness cancels after paid work inside
the 512-term tail transform, inside the 4,096-term product
and before correction commits. At each boundary the
same owner restores its scratch mark and retries to the
independently verified coefficients. All 12 interruption
and retry checks pass across the two shapes and moduli.
A saved Factor checkpoint survives a fresh process and
finds the original seventh-curve factor after four curves
were settled. The mixed-period library rejects the same
checkpoint even with the same geometry and outer version.
The restored ledger advances from 6,005,693 to 6,060,649
actions and keeps the prior tier prefix without replay.

Whole, checkpoint and UBSan controllers charge
57.312/272.609, 2.687/3.060 and 3.096/2.803 wall/child
CPU seconds, respectively. Thermal readings are
unavailable. See `wide-descendant-wrap-whole-r1` and
`wide-descendant-wrap-interrupt-r1`.

#### Zero, four and eight starts before wide native SIQS

The 768-parent natural census has seven previously unused
100-digit parents whose first ECM cofactor is 72–79 digits.
The checked `76f155a5` image executes the paid prefix and
stops at the relation boundary. Four reach native SIQS on
the same exhausted target, one at 72 digits and three at
79 digits. The other three reach a different relation
boundary. All seven reconstruct and settle without budget
stops. Survey cost is 4.519 wall and 7.742 child CPU seconds.

The first lower-width and first two upper-width admissions
then run three complete policies. All retain the same paid
prefix. The four-start policy takes the exact first four
starts of the existing eight-start 80K/130M stream. All
three policies complete every parent through the same
ten-worker SIQS handoff. The input, seed, recipe and image
match for each triplet, with marked positions within 0.030%.

| Extra wide ECM starts | Complete | Extra ECM splits | Factor wall / CPU |
| ---: | ---: | ---: | ---: |
| 0 | 3/3 | 0 | 26.813 / 180.851 s |
| 4 | 3/3 | 0 | 27.504 / 184.049 s |
| 8 | 3/3 | 0 | 27.862 / 185.891 s |

In all three triplets whole wall rises with the additional
starts. Isolated tails on all four admissions, including
the untimed fourth whole-call case, exhaust both allowances.
The four- and eight-start sums are 0.504/1.838 and
0.939/3.575 wall/CPU seconds. The complete and isolated
measurements charge 84.852/553.222 and 2.889/6.710
controller wall/child CPU seconds. Thermal telemetry is
unavailable.

The earlier 79-digit witness needs the fifth start of this
80K/130M recipe and avoids a much longer SIQS run. This
fresh three-parent comparison quantifies the cost paid on
misses. The fourth isolated miss adds one coverage observation.
A larger independent eligible sample is needed to estimate
how often either allowance earns that cost. See
`natural100-wide-handoff-quota-r1` and
`natural100-wide-handoff-tail-cost-r1`.

#### Shorter stage-two bounds for the wide descendant search

Six known stage-two divisors replay with the installed
eight starts, B1=80K, the 30,030 wheel and a 2,160-row
block limit. At B2=32,507,474 the last permitted centered
giant index gives 1,080 rows. Cutoffs at 64,939,874,
86,561,474 and 97,372,274 permit 2,160, 2,880 and 3,240
rows. The installed 130M bound gives 4,327.

All four lower bounds preserve the same five divisors and
winning ranks, including curve five at 79 digits and curve
seven in the newer 94-digit case. The earlier 94-digit
case `100-060` misses at all four lower bounds and splits at
rank three at 130M. A two-wave candidate uses 130M for the
first four starts and 32,507,474 for the remaining four.
It retains all six known divisors and ranks. The native
image is reused across waves. Each wave closes its own
plan and workers before the next starts.

A fresh uniform draw of 56 100-digit parents yields 20
wide admissions, three with a matching native SIQS
handoff and 17 without one. There are also ten cheap
completions, 17 earlier ECM completions, eight other
relation arrivals and one unaffected unresolved parent.
None stops under the census budget. All three schedules
find the same proper divisor on curve two of one 92-digit
admission. It is a stage-one split, so the fresh cohort
prices miss cost and provides no additional discriminating
stage-two hit.

| B2 schedule, eight starts | Splits | 19 common misses wall / CPU |
| --- | ---: | ---: |
| 130M throughout | 1/20 | 5.386 / 20.617 s |
| 32.5M throughout | 1/20 | 3.858 / 14.625 s |
| Four at 130M, four at 32.5M | 1/20 | 4.895 / 18.096 s |

The median paired CPU ratios are 0.707 for all-short
and 0.865 for the deep-first schedule. The ranges are
0.581–0.834 and 0.784–1.213. The depth screen, census,
two-wave witness replay and fresh suffix panel charge
10.970/24.463, 29.972/48.968, 4.392/10.043 and
26.899/65.201 controller wall/child CPU seconds,
respectively. See `wide-descendant-b2-r1` and
`wide-descendant-b2-schedule-r1`.

Whole Factor replays take eight width-selected no-fallback
misses and the outer two native SIQS admissions from the
20-case panel. Replays also check the fresh stage-one hit
and the retained 79- and 94-digit stage-two hits.

| Whole-call cohort | 130M wall / CPU | 32.5M wall / CPU | Deep-first wall / CPU | No suffix wall / CPU |
| --- | ---: | ---: | ---: | ---: |
| Eight no-fallback misses | 5.437 / 17.374 s | 5.053 / 15.675 s | 5.528 / 17.319 s | — |
| Two native SIQS handoffs | 16.623 / 107.247 s | 16.246 / 106.353 s | 16.299 / 106.486 s | 15.701 / 104.123 s |

All no-fallback misses retain the same unresolved cofactors.
The two handoffs complete in every arm with the same native
SIQS input, seed, recipe and workers. Marked positions stay
within 0.077% in each case. Both narrower recipes preserve
the 79-digit completion and the fresh stage-one completion.
The retained 94-digit parent completes at 130M and deep-first
in 0.482 and 0.475 s. All-short leaves it unresolved. The
deep-first preview shows no aggregate wall saving on the
eight misses. The two-wave controller uses separate
plan and worker ownership and is priced with this cost.
All 41 calls settle. The controller charges 98.412 wall
and 500.431 child CPU seconds. See
`wide-descendant-b2-schedule-whole-r1`.

A separate four-worker component check prices the two
single-bound schedules against pinned GMP-ECM. Each arm
uses the same sigma stream and nominal bounds. GMP-ECM
uses four reference processes and its own continuation.
Three common misses at 77, 83 and 95 digits give these
totals.

| B2 | Factor ECM wall / CPU | GMP-ECM wall / CPU |
| ---: | ---: | ---: |
| 32,507,474 | 0.590 / 2.234 s | 0.962 / 3.201 s |
| 130,000,000 | 0.957 / 3.668 s | 1.585 / 5.633 s |

All four arms find the same retained valid divisor on
curve two in the separate 92-digit guard. These timings
price the tested schedules at equal labels and starts.
The controller charges 8.521 wall and 19.686 child CPU
seconds. See `wide-descendant-b2-reference-r1`.

The retained-team prototype swaps the immutable bound
plan after the native batch has drained. The same four
threads, lane scratch and modulus-specific transforms serve
both waves. Between 296,328 and 361,864 bytes of shared RNS
tables remain live across each transition. The median plan
swap costs 2.965 ms CPU. Six matched misses preserve each
wave's polynomial work and total actions. CPU is 5.826 s
with separate teams and 5.839 s with one retained team.
Wall is 1.558 and 1.546 s, respectively. Both stage-two
guards keep their divisors and ranks. This comparison
gives no clear cost advantage for retaining the team.
The controller charges 7.462 wall and 18.403 child CPU
seconds. See `wide-descendant-b2-retained-r1`.

An independent x-only stage-one ladder and cubic root
projection identifies the first matching giant row for the
two coverage guards. Curve five at 79 digits collides at
giant 3,003,000 and baby 6,053. The earlier 94-digit
case collides at giant 111,591,480 and baby 11,411 on
curve three. Those rows enter the centered continuation at
nominal B2 values of 2,987,985 and 111,576,465 respectively.
Native runs at one below and exactly at each predicted
threshold confirm the divisor first appears at that boundary
on the tested stream. The proof uses the known prime divisors
only to diagnose coverage. Its controller charges 2.252 wall
and 3.807 child CPU seconds. See
`wide-descendant-b2-collisions-r1`.

Rounding the higher threshold up to 112M retains all six
known splits with a single plan and the same eight starts.
It gives 3,728 rows in two blocks of 2,160 and 1,568.
The 130M control covers 4,327 rows in three blocks.
Six width-stratified shared misses use 1.629/6.215 wall/CPU
at 112M and 1.762/6.748 at 130M. Every CPU pair favors
112M, with a median ratio of 0.904 and a range of
0.891–0.988. Charged F3 work rises from 10.407 to 11.425
billion because the changed block shapes take different
polynomial product paths. Those counters describe work
within each schedule. Clean timing prices the comparison.
The paired controller uses 10.485 wall and 25.508 child
CPU seconds. The cutoffs come from the known witnesses.
Untouched stage-two yield and whole-call costs at 112M
remain open. See `wide-descendant-b2-112m-r1`.

#### Fresh whole-call evidence at 112M

The next disjoint 72-parent uniform draw produces 28 first
wide admissions. Three have an initial native SIQS fallback
and 25 have none. The other 44 parents give 27 earlier ECM
completions, eleven cheap completions, one prime, and five
other relation arrivals. The survey fixes the whole-call
panel before either wide bound is applied.

Both bounds split the same 97-digit descendant on curve six
at stage two. They expose the same 22-digit prime and
75-digit native SIQS job. There are 27 shared misses and no
resource stops. Through the next relation boundary or final
exhaustion, the 25 initially unsupported paths cost
18.684/60.504 wall/CPU at 130M and 17.797/57.386 at 112M.
Their median CPU ratio is 0.952 (0.844–1.176). The three
already eligible paths cost 2.227/6.470 and 2.083/5.977,
respectively. These timings include the paid original
prefix and end before collection.

| Whole-call cohort | 130M wall / CPU | 112M wall / CPU | Complete at each bound |
| --- | ---: | ---: | ---: |
| Six unsupported misses | 4.021 / 12.747 s | 3.813 / 12.018 s | 0/6 |
| Two already eligible native SIQS handoffs | 11.107 / 71.670 s | 11.091 / 70.637 s | 2/2 |
| New stage-two split and SIQS handoff | 7.064 / 44.341 s | 7.124 / 44.202 s | 1/1 |

All six unsupported whole calls use less CPU at 112M,
with median ratio 0.940 and observed range 0.929–0.970.
The three handoffs preserve the cofactor, native image,
recipe, threads and seed. The prime, cheap and earlier
ECM guards skip the suffix. All 24 calls reconstruct.
The new split is added to the frozen whole-call panel as
a separately identified witness.

Independent x-only projection finds the earliest of
27 cubic collisions for that actual winning curve at giant
1,771,770 and baby 14,713. The centered interval admits that
row at B2=1,756,755. A native replay misses at 1,756,754
and splits at the threshold and at 32.5M, at the original
curve-six rank. The witness establishes a cheap route
to the observed divisor.

The survey, paired admission replays, whole calls and
independent collision check charge 37.341/62.438,
58.572/146.972, 51.342/262.200 and 1.544/2.931 controller
wall/child CPU seconds. See `wide-descendant-112m-fresh-r1`
and `wide-descendant-112m-fresh-hit-r1`.

A separate exact six-miss geometry comparison puts the
112M costs against the full-coverage two-block variant.
It also checks the two retained 94-digit splits at every
geometry. All variants reproduce both divisors and ranks.

| B2 and giant block limit | ECM miss wall / CPU |
| --- | ---: |
| 130M, 2,160 | 1.518 / 5.794 s |
| 130M, 2,880 | 1.463 / 5.558 s |
| 112M, 2,160 | 1.461 / 5.546 s |
| 112M, 1,864 | 1.438 / 5.454 s |
| 112M, 2,880 | 1.462 / 5.549 s |

The balanced 112M variant leads aggregate cost on this
small panel. The full-coverage layout with two blocks
comes within 12 ms CPU of the 112M clipping comparison
with the original block setting. See
`wide-descendant-112m-geometry-r1` (17.832 wall and
43.280 child CPU seconds).

The geometry finalists then run in whole Factor on six
unsupported parents withheld from the earlier whole-call
and geometry timing, the remaining native handoff, and
the fresh split witness. All 24 calls retain the same
ordered outcomes, exact reconstruction and native handoffs.
The 130M/2,880 and 112M/1,864 arms have similar whole costs.

| Cohort | 130M / 2,160 wall / CPU | 130M / 2,880 wall / CPU | 112M / 1,864 wall / CPU |
| --- | ---: | ---: | ---: |
| Six unsupported misses | 4.157 / 13.352 s | 4.326 / 13.826 s | 4.329 / 13.738 s |
| Remaining native handoff | 7.887 / 50.152 s | 7.552 / 49.372 s | 7.741 / 49.385 s |
| Fresh split witness | 7.064 / 44.301 s | 7.078 / 44.279 s | 7.017 / 44.281 s |

Matched CPU ratios on the unsupported misses have medians
0.973 and 0.963 for the two candidates. The aggregate values
show no whole-call improvement for the alternate layouts on
those paths. Neither geometry separates clearly in total
cost, so both stay experimental. The whole comparison
charges 64.849 wall and 329.828 child CPU seconds. See
`wide-descendant-112m-geometry-whole-r1`.

A fresh-process 112M checkpoint verifies four paid starts,
closes the first owner, and resumes to the retained stage-two
factor on curve seven without replaying the original prefix.
The same outer checkpoint identity rejects a 130M native
plan. The restored ledger advances from 6,005,693 to 6,060,617
actions. The three cells charge 1.059 wall and 1.984 child
CPU seconds. See `wide-descendant-112m-resume-r1`.

#### Shallow stage two on wide descendants

The committed `76f155a5` image holds stage one at 80K and
keeps the same eight ordered Suyama starts. An anchored
component screen compares four cubic layouts at 3M with
the installed 130M plan on seven observed stage-two hits
and three native SIQS admissions that miss in every arm.

| B2 and wheel | Stage-two splits | Original divisors at original rank | Common-miss ECM wall / CPU |
| --- | ---: | ---: | ---: |
| 130M, 30,030 | 7/7 | 7/7 | 0.645 / 2.453 s |
| 3M, 30,030 | 3/7 | 2/7 | 0.442 / 1.652 s |
| 3M, 2,310 | 2/7 | 1/7 | 0.251 / 0.898 s |
| 3M, 4,620 | 3/7 | 2/7 | 0.240 / 0.834 s |
| 3M, 6,930 | 2/7 | 1/7 | 0.224 / 0.790 s |

Only the original wheel at 3M keeps both early collision
witnesses, on the 79- and 97-digit cofactors. All four
shallow plans lose the retained 94-digit factor and the
rank-two split on the 76-digit cofactor.

A fresh component screen uses 18 synthetic semiprimes
across 77-, 79- and 94-digit moduli with p20, p22 and p24
factors. The frozen 3M plan finds three of the five stage-two
splits from 130M, with one at a later rank. Both plans finish
the same 13 misses. Those misses take 2.925 s wall and
10.850 s CPU at 3M, versus 4.148 s wall and 15.644 s CPU
at 130M. These are enriched ECM component results.
Replacing the installed depth would lose observed
coverage. A whole-call allocation test can compare
the deeper search with a bounded pass or immediate SIQS
after checking native SIQS admission on the actual cofactor.

All 86 cells settle and pass proper-divisor checks. The
anchor and enriched controllers charge 16.098/32.042 and
16.849/40.808 wall/child CPU seconds. See the two receipts
under `wide-descendant-shallow-r1`.

#### Shorter wide ECM after checked SIQS admission

A fresh-call preview on the committed `76f155a5` image
runs the unchanged ordinary ECM prefix. At full prefix
exhaustion on the actual cofactor, it checks whether the
installed SIQS recipe can load, closes the unstarted owner,
and searches the same eight suffix starts. It selects
32,507,474 after admission and retains 130M when the
cofactor has no native SIQS route. The probe consumes no
SIQS seed. The control searches 130M without the probe.
The immediate control omits the suffix before SIQS.

All 19 calls on seven retained parents complete and
reconstruct. The three common misses retain the same
native SIQS cofactor, seed, threads, recipe and library.
The 76- and 79-digit hit guards keep their exact factor
and rank, each avoiding native SIQS. Both initially
unsupported guards retain 130M and the original splits.
The 97-digit guard reaches the same 75-digit native SIQS
job after the split.

| Whole-call cohort | Installed wall / CPU | Admission-aware wall / CPU | Immediate SIQS wall / CPU |
| --- | ---: | ---: | ---: |
| Three admitted ECM misses | 16.601 / 108.689 s | 17.614 / 114.927 s | 18.330 / 118.980 s |
| Two admitted hit guards | 1.290 / 3.724 s | 1.197 / 3.336 s | 22.625 / 152.741 s |
| Two initially unsupported hit guards | 8.202 / 47.723 s | 7.582 / 46.022 s | — |

The native admission checks cost 7.4–15.8 ms wall on
the five supported cases. On the 72-digit miss, SIQS
collection uses 14.023, 20.483 and 26.656 worker CPU
seconds in the table's arm order. The total marked
positions span just 0.034%. This collection variation
dominates the whole-call CPU difference across the
three misses. Removing recorded SIQS collection and
postprocessing CPU leaves 6.200/5.500/4.196 CPU seconds
across the misses. The remainder includes SIQS setup
and other work as well as ECM and the admission probe.

The hit guards establish a benefit to retaining some
ECM coverage on these paths. They were selected using
known hits. In three earlier disjoint uniform draws on
this image, 130M adds zero splits on ten initially
SIQS-eligible targets and three on 78 unsupported ones.
The small eligible count leaves the natural break-even
open. Whole-call timing on the known paths does not
select a depth, so the admission-aware mode stays a
fresh-call preview. Controller cost is 99.335 wall
and 601.510 child CPU seconds. All 38 thermal readings
are unavailable. See `wide-descendant-siqs-aware-r1`.

#### Four more Suyama starts on unsupported descendants

Three disjoint uniform draws supplied 75 distinct proper
descendants of 100-digit parents that had no native SIQS
fallback and exhausted the ordinary prefix and all eight
installed wide starts. The first six cases verify cost and
arithmetic feasibility, and 30 disjoint cases screen a
four-start continuation at 80K/130M. The native arms use
four lanes and the same cubic RNS geometry. GMP-ECM 7.0.7
runs four single-threaded processes on the same new Suyama
starts and nominal bounds as native Suyama. The Hessian
and mapped EECM 2-by-8 arms use independent catalogue
draws keyed to the parent and cofactor. All cells settle.

| Four additional starts | Splits in the 30-case screen | Common-miss ECM wall / CPU |
| --- | ---: | ---: |
| Native Suyama | 2/30 | 5.422 / 16.267 s |
| Translated Hessian | 0/30 | 7.376 / 19.056 s |
| Mapped EECM 2-by-8 | 0/30 | 6.844 / 17.185 s |
| GMP-ECM Suyama | 2/30 | 8.487 / 24.371 s |

Both Suyama arms find identical factors at rank three
of the supplemental batch. The 82- and 83-digit targets
split into 22- and 25-digit primes and probable-prime
complements. The native whole-call preview reuses the
first batch's checked plan and completes the two
parents in 0.834 and 1.106 s. The installed eight-start
search leaves both unresolved. Three whole-call miss
guards retain their unresolved factors, with paid wall
of 2.540 s for the extra starts and 2.129 s installed.

Independent finite-field replay and native boundary
checks first recover the two factors at B2=72,026,955
and 9,114,105, respectively. Rounding the deeper bound
to 73M allows all giant rows in one block at a limit of
2,432 with wheel 30,030. Both clipped layouts retain the
original ranks and factors. In training, three common
misses use 1.650 CPU seconds at 130M, 1.381 at 73M with
the original block limit, and 1.294 at 73M in one block.

The frozen 73M one-block plan then runs against 130M on
the 39 remaining admissions. All 39 outcomes match,
including four stage-two splits at identical ranks.
Across the 35 common misses, ECM uses 3.057 wall /
11.200 CPU seconds at 73M and 3.823 / 14.198 seconds
at 130M. The paired CPU ratio has median 0.791 and
range 0.719–0.866.

| Whole-call cohort | Installed eight wall / CPU | Extra four at 130M wall / CPU | Extra four at 73M wall / CPU |
| --- | ---: | ---: | ---: |
| Four held-out split witnesses | 2.557 / 8.349 s | 3.528 / 11.918 s | 3.478 / 11.637 s |
| Three held-out shared misses | 2.379 / 7.732 s | 2.781 / 9.352 s | 2.755 / 9.106 s |

Both follow-up plans complete all four witnesses. The
installed search leaves them unresolved. All three
miss controls remain unresolved. The 73M preview
closes the first team and opens a separately checked
plan before launching the last four starts. The
relatively small whole-call differences price that
actual ownership path. The completion finding uses
the original parents of selected held-out hits.
It does not establish a population wall-time gain
or a global curve-family ranking.

The pilot, 30-case screen, first whole replay,
boundary check, 73M training, 39-case holdout and
held-out whole replay use 120.743 controller wall
and 263.388 child CPU seconds in total. No thermal
reading returned a warning level. See
`wide-descendant-next-family-{r1,whole-r1,cutoff-r1}`
and `wide-descendant-extra-depth-{r1,whole-r1}`.

#### Packaged four-start wide follow-up

The explicit 80K/73M follow-up at `bc49211f` borrows
one checked native image across the two plans. The
first team and its plan close before the second opens.
The follow-up starts only after the eight wide curves
exhaust on a cofactor with no configured native SIQS
recipe.

| Whole replay cohort | Eight wide starts, wall / CPU | With four-start follow-up, wall / CPU |
| --- | ---: | ---: |
| Six retained split witnesses | 4.038 / 12.866 s | 4.808 / 15.679 s |
| Three shared misses | 2.360 / 7.647 s | 2.741 / 9.107 s |
| Existing native SIQS handoff | 6.771 / 43.420 s | 6.768 / 43.584 s |

The follow-up completes all six retained witnesses.
All six remain unresolved after the installed eight
starts. The three unresolved controls preserve their
partitions. The ready cofactor reaches the same SIQS
seed, recipe, image and thread count in both modes.
The prime and cheap exits bypass the wide batches.

A separate-process chain interrupts the first wide
phase after four settled starts and resumes to finish
it. The next stop occurs with the first phase paid
and the follow-up in flight. Starting the same
checkpoint with a different B2 is rejected. Resuming
with 73M recovers the exact factor at supplemental
rank three while marking the first eight starts
as saved. The root ledger advances from 6,829,580
to 6,883,011 to 6,942,866 charged actions. Both
interrupted owners close before publication.

The 28 replay and checkpoint cells take 35.783
controller wall and 141.370 child CPU seconds.
Every thermal reading is unavailable. The
committed-only suite runs 2,269 tests with 41 optional
skips, passes lint and imports 329 benchmark modules.
The 30 retained native files keep their verified
hashes. See `qa-wide-followup-bc49211f-r1` and
`wide-followup-packaged-r1`. The replay prices
completion on known witnesses and three misses.

#### Fresh uniform sample of the packaged wide follow-up

A disjoint uniform draw of 96 positive 100-digit parents
runs both explicit policies on committed `bc49211f` with
18 wall seconds, 130 CPU seconds and 768 MiB per call.
All 192 calls reconstruct and settle within the limits.
The sample retains all earlier exits and relation jobs.

| Cohort | Parents | Eight starts complete, wall / CPU | With four-start follow-up complete, wall / CPU |
| --- | ---: | ---: | ---: |
| Full draw | 96 | 57, 64.456 / 238.133 s | 57, 69.045 / 254.765 s |
| Unsupported after eight | 35 | 0, 25.346 / 82.655 s | 1, 29.533 / 98.957 s |
| Supported SIQS after eight | 3 | 3, 10.694 / 68.381 s | 3, 11.229 / 69.091 s |
| Original wide hit | 4 | 4, 2.409 / 7.609 s | 4, 2.505 / 7.890 s |

The second supplemental curve splits a 94-digit target
at stage two. Its parent completes in 0.788 s. The
eight-start call leaves that target unresolved in 0.564 s.
The observed supplemental yield is 1/35. A 95%
Wilson interval spans 0.5–14.5% on these admissions.
The paired wall difference totals 4.589 s across
the draw. A paired bootstrap over parents gives a
95% interval of 2.601–6.652 s for that total at this
sample size.

In the other completion difference, neither policy
opens a wide batch. Both run the same four-worker
native SIQS recipe on a 68-digit cofactor with the
same seed and image. One split leaves a 46-digit
descendant and finishes through short SIQS. The
other reaches a 43-digit descendant and leaves it
unresolved. The first benchmark check stopped at
this divergence after both cells had finished.
The corrected controller keeps all 22 paid pairs
from that stage and checks the first SIQS handoff
as well as each exact terminal partition. It assigns
no regression attribution to the unexercised
ECM suffix.

The 16-parent pilot, first main controller and
continuation use 33.426, 46.648 and 100.599 wall
seconds, with 92.042, 152.731 and 291.366 child CPU
seconds. See `wide-followup-uniform-r1` and
`wide-followup-uniform-r2`. The opt-in follow-up
improves one completion through ECM in this draw
and spends more whole-call time.

##### The observed 43-digit SIQS branch

A fresh preview admits odd 43-digit descendants to
the existing short native SIQS image and skips ECM
after successful admission. A recorded-partition
replay holds the first SIQS split fixed at the observed
68-digit boundary. It uses the actual parent, target,
seed and checked native admission. Using the recorded
pair omits the first collection's work for both arms.
The preview finishes the 43-digit cofactor in the
public portfolio, with 0.441 s paid wall including
the earlier prefix. The control leaves it unresolved
after 0.518 s.

Three live pairs use the real first collection in
both arms. All six calls complete. The preview sees
the 43-digit descendant once and finishes it through
the intended short image. Other repeats reach 46- or
49-digit jobs. First handoff identity and exact
reconstruction agree in every pair. These results
establish replay and live feasibility on one retained
parent. Controller charge is 17.492 wall and 52.223
child CPU seconds. See `wide-followup-short43-r1`.

#### Earlier 73M switch at fixed curve identities

For unsupported descendants, the preview keeps the
first four installed starts at 130M and switches the
eight remaining starts to the one-block 73M plan.
The packaged comparison takes eight starts at 130M
and the last four at 73M. The full ordered stream,
80K stage one and four native lanes are shared.
The two plans sequentially borrow one checked image.

The depth change preserves all 14 exact splits and
three misses on the anchor panel. On 27 additional
admissions from the fresh draw, both arms exhaust
all 12 starts. The earlier switch reduces paid
ECM wall from 13.984 to 12.797 s and CPU from
46.712 to 42.740 s. The paired CPU ratio has
median 0.923 and range 0.761–1.071.

| Whole-call cohort | Packaged wall / CPU | Earlier switch wall / CPU |
| --- | ---: | ---: |
| Six shared misses | 5.105 / 16.998 s | 4.867 / 16.117 s |
| Three split guards | 8.093 / 47.802 s | 8.465 / 48.937 s |

The six unresolved calls retain their exact partitions.
All three split guards complete and preserve the winning
rank. One guard still reaches and completes the same
75-digit SIQS job with the same native input and seed.
The whole cost on hit paths varies, and the earlier
switch remains a fresh-call preview. The anchor,
fresh component and whole controllers charge 17.375,
33.845 and 31.841 wall seconds with 46.052, 95.529
and 134.811 child CPU seconds. See
`wide-followup-early-clip-r1` and its whole-call replay.

##### Profile of the single-block 73M wave

On an exact 94-digit miss, eight repetitions of the
ordered eight-start wave match its earlier paid actions
and polynomial counters in all observations. Clean
execution costs 6.972 CPU seconds. Sampling raises
it to 10.114 and allocation logging raises it to
9.352. The instrumented measurements localize work.

Of 2,792 lane samples, 1,916 include continuation,
842 include tree evaluation, 841 include the RNS
window kernel and 700 include tree construction.
These frames overlap. The hot scaled evaluation path
runs from `f3_tree_evaluate` through `scaled_child`
and `f3_window`. The window kernel contains
forward and inverse modular transforms and GMP
reduction after CRT. The `f3_packed` frame also
includes its dispatch to RNS. The main thread has
681 condition-wait samples out of 698.

The retained native continuation holds 21.98 MB
inclusive. The tree constructors account for 14.92 MB
and the RNS window and binding paths account for
4.82 MB, with overlap. In the baby tree, the largest
slab path is `prepare_tree → f3_build_tree → prepare_level`
with 48 allocations totalling 6.00 MiB. The RNS
window's GMP accumulator contributes live reallocations
through `mpz_addmul_ui`. These captures count live
blocks and capacity. All tracked native in-use blocks
release at close. The reachable PyPy heap increases
by 30.9 KB across the retained run.

The first observer attempt finishes its clean run
and fails to attach the macOS sampler. It charges
2.252 wall and 7.551 child CPU seconds. The completed
profile charges 11.896 and 31.036, preserving earlier
expenditure. See `wide-followup-73m-profile-r1` and
`wide-followup-73m-profile-r2`.

The checked radix-four and fixed-limb CRT codecs
then run the same eight-start wave on six width-selected
misses and the fresh 94-digit hit. All three codecs
recover that factor at the same rank. The common-miss
CPU totals are 5.133 s for packaged RNS, 4.760 for
radix four and 4.932 for fixed-limb CRT. On the hit
the respective CPU times are 0.898, 1.000 and 0.929 s.
The profile motivates both changes. The small component
panel leaves whole-call selection open. The controller
charges 9.030 wall and 21.610 child CPU seconds. See
`wide-followup-73m-codecs-r1`.

##### Whole-call codec comparison at fixed 73M geometry

The earlier switch holds the first four starts at
130M with ordinary RNS. The last eight starts use
73M and one block in all arms. Only this second
phase's codec changes. The eight width-stratified
misses had not been timed in either the isolated
codec screen or the earlier whole-call geometry
comparison.

| Codec in the 73M wave | Eight shared whole misses wall / CPU | 73M phase CPU | Two split calls wall / CPU |
| --- | ---: | ---: | ---: |
| Ordinary RNS | 6.590 / 21.733 s | 7.935 s | 1.662 / 5.641 s |
| Radix-four RNS | 6.515 / 21.487 s | 7.701 s | 1.590 / 5.394 s |
| Fixed-limb CRT | 6.501 / 21.372 s | 7.665 s | 1.623 / 5.503 s |

The three policies preserve both factor ranks and
every unresolved partition. Fixed-limb CRT lowers
CPU on all eight paired whole misses, with median
ratio 0.989 and range 0.959–0.999. The corresponding
radix-four ratio is 0.989 with range 0.978–1.008.
The separate 75-digit SIQS guard preserves the factor
and first handoff under ordinary and radix-four RNS.
Its whole-call CPU is 43.836 and 43.921 s, respectively.
Both codec gains are small at this endpoint. The
earlier-switch and codec choices remain experimental.
All 32 cells settle. The controller uses 48.619 wall
and 178.275 child CPU seconds. See
`wide-followup-73m-codecs-whole-r1`.

##### A wider short route on observed SIQS and ECM branches

Nine independent conditional 100-digit parents use a
power-of-two prefix and a 68-digit cofactor with three
sampled prime factors. Their declared factor widths
are 20/23/25, 21/23/24 or 21/22/25 digits. Six baseline
calls complete. Two of the remaining calls leave
43- and 45-digit cofactors after native SIQS. The
third leaves a 45-digit cofactor after ordinary
ECM. All paths and exact residuals are kept.

The wider short-SIQS preview tests these three
cases and the natural 43-digit residual from the
96-parent draw. Three cells hold the first
68-digit SIQS partition fixed, with its collection
work omitted in both arms. The remaining case
keeps its live ECM split. The preview sends all
four to checked short SIQS without further ECM
on the short cofactor. They all complete in a
combined 1.652 s of paid wall. The old allocation
leaves all four unresolved in 2.482 s. This
conditional comparison establishes the mechanism
on observed branches. The observation and paired
controllers charge 12.823 / 36.948 and
6.192 / 12.259 wall / child CPU seconds. See
`wide-short-descendants-r1` and
`wide-short-descendants-r2`.

##### Packaged short SIQS route for 100-digit descendants

The explicit `-wide-100-followup-short` allocation at
`4dadf7b6` admits odd proper descendants from 120 bits
through 45 decimal digits to the existing four-worker
short SIQS image. It grants immediate handoff after
the checked image loads. Its wide plans and resources
match the original follow-up. It binds the new allocation
to a separate checkpoint identity.

| Checked parent cohort | Existing follow-up complete, wall / CPU | With short fallback complete, wall / CPU |
| --- | ---: | ---: |
| Four preserved branches | 0/4, 2.660 / 7.034 s | 4/4, 1.674 / 3.770 s |
| Nine live conditional parents | 7/9, 10.741 / 35.610 s | 9/9, 10.341 / 34.544 s |

Three preserved branches substitute the checked first
SIQS pair. The fourth keeps its live ECM split. In the
nine live pairs the new mode closes a 45-digit cofactor
after ECM and a 44-digit cofactor after a live 68-digit
SIQS split. The matched 68-digit job in the old mode
leaves a 45-digit cofactor in that pair. The live inputs
are the same conditional cohort used in feasibility, with fresh
processes for the packaged comparison.

The replay also checks the original paid wide checkpoint.
The old allocation resumes to the exact rank-three
factor with zero new actions on the saved eight starts.
The new allocation rejects the old envelope. The
first test harness expected a narrower error message
than the actual checkpoint metadata rejection. Both
the original reply and its charge are retained.

All nine committed-only focused checks pass, with lint
and 329 benchmark imports. The committed-only full suite
passes 2,272 tests with 41 optional skips. Both runs verify
the same 30 retained native files by hash. The full run
charges 428.291 wall and 743.888 child CPU seconds.
The whole-call replay and separate compatibility check charge
33.140 / 88.107 and 0.431 / 0.573 controller wall /
child CPU seconds. See `wide-short-packaged-r1` and
`wide-short-checkpoint-compat-r1`.

###### Independent live 60-, 64- and 68-digit cofactors

An independent seed generates six live parents in each
of three declared triple-prime cofactor strata, with
factor widths 19/20/21, 20/21/23 and 21/23/24.
A power-of-two prefix brings each parent to 100 digits.
Both allocations run all 18 inputs on the checked
`4dadf7b6` image with identical root budgets and seeds.
Every result reconstructs and all 36 calls settle
without a resource stop.

| Cofactor digits | Original complete, wall / CPU | Short option complete, wall / CPU |
| ---: | ---: | ---: |
| 60 | 6/6, 1.971 / 4.475 s | 6/6, 1.963 / 4.377 s |
| 64 | 3/6, 2.024 / 4.798 s | 6/6, 1.381 / 2.684 s |
| 68 | 3/6, 8.737 / 29.556 s | 6/6, 7.616 / 25.741 s |
| All | 12/18, 12.732 / 38.828 s | 18/18, 10.960 / 32.803 s |

Four completion differences follow direct admission at
43 or 44 digits after ECM. The other two follow different
partitions from the same 68-digit native SIQS job and use
the existing short recipe at 47 digits in the completed
arm. The new short range activates in ten calls. The
declared cohort prices these conditional branches.
Controller cost is 32.353 wall and 79.712 child CPU
seconds with peak child RSS of 135,217,152 B. All 72
thermal queries return unavailable readings. See
`wide-short-holdout-r1`.

## B4c F3 option and radix-four screens

On committed `07da73cb`, a matched screen exercises the 17 F3 fields and
eight arithmetic execution modes on checked F2 states. The controls cover
shallow 60 and 100 digits and deeper linear and cubic 80-digit continuation.
Candidate runs agree in status, progress, baby roots, canonical remainder
and evaluation values. An independent Horner check validates each anchor.
All 96 supplementary F2 v4 bridge continuations agree across direct and RNS.

The local search over block size, tree layout, linear giant reuse and small
kernels repeats the experiment with a second curve family at each anchor.
On 16-block linear cases, combining giant reuse, flat trees and small kernels
reduces median clean CPU from 1.38 to 0.86 ms at 60 digits and from 2.03 to
1.34 ms at 100 digits. The original block size stays preferable within
that neighborhood. At 80 digits with three blocks, flat trees and small
kernels reduce linear CPU from about 17.9 to 17.2 ms. Cubic CPU is about
19.9 to 19.4 ms with those two settings. These are cold F3 owner screens
on two points per geometry. The route still needs retained and end-to-end
confirmation before selecting a recipe.

An isolated radix-four prototype on `0cc3e5ea` fuses pairs of binary
Cooley–Tukey passes while preserving the inverse ordering and word ranges.
The arrays agree exactly in 936 forward and inverse comparisons over the
full basis and every supported binary length. Complete degree-three
continuations on two checked 80-digit points preserve coefficients,
outcomes, retained bytes and arithmetic work. At the 13-million ceiling,
matched median stage-two CPU drops by less than 1%. At the 800-million
ceiling, with 57 RNS products per continuation, it drops by 2.5–2.8%.
The controller charged 13.891 wall and 12.351 CPU seconds. The result
supports testing the fused arithmetic on independent 60/80/100 inputs.

Six fresh balanced Suyama continuations reproduce the CPU improvement.
Matched medians fall by 1.1–1.3% at 60 digits, 1.6–2.4% at 80 digits,
and 2.3–2.4% at 100 digits, with matching arithmetic and exact outcomes.
Two complete matched 80/100 calls reconstruct identically. The balanced
80-digit whole call takes 9.432 versus 9.627 s, of which ECM takes
2.080 versus 2.175 s. The 100-digit call takes 9.192 versus 9.140 s,
of which ECM takes 9.138 versus 9.084 s. The kernel improvement supports
the explicit `rns-radix4` experiment. The whole calls leave portfolio
selection open.

### Fused codelets with short transforms and fixed-limb CRT

An isolated `65a9973d` image enables the fused binary
codelets in the existing short-transform codec for the
40K/3M cubic tail. Period selection, Good–Thomas indexing
and fixed-limb coefficient CRT stay the same. The native
C arithmetic fixture passes under UBSan with the new
dispatch.

The matched comparison repeats each ordered 16-curve
batch six times with a retained eight-worker owner.
Six misses cover 30-, 31- and 32-byte moduli, two per
width. All preserve paid outer and F3 work. Both
stage-two guards keep their factor and rank. Speculative
work differs on the rank-ten hit. Across the six
misses, ordinary and fused CPU are 10.724 and 10.674 s.
The median fused-to-ordinary CPU ratio is 0.999 and
aggregate wall is 1.964 versus 2.073 s. The fused
codelets remain separately selectable.

The controller uses 14.496 wall and 36.457 child CPU
seconds with 32 clear thermal queries. See
`f3-late-short-fused-r1`.

### Direct tree layouts and explicit RNS

On committed `87ea7d5d`, the same six fresh stage-one points go
through three direct tree layouts and compact RNS at B1=80,000.
The 60/80/100-digit bounds use the 13/130/800-million ceilings,
respectively. Every candidate matches the full rectangles, terminal
states, canonical remainders, baby roots and evaluation values.
The table gives the range of two per-input median CPU ratios against
nested direct over four counterbalanced repeats.

| Digits | Flat direct | Compact direct | Compact RNS |
| --- | ---: | ---: | ---: |
| 60 | 0.964–0.966 | 0.985–0.986 | 0.879–0.882 |
| 80 | 0.982–0.984 | 0.987–0.991 | 0.747–0.752 |
| 100 | 0.975–0.979 | 0.992 | 0.703 |

Compact direct lowers retained owner capacity by 135 KiB on the
80-digit geometry and 270 KiB on the 100-digit geometry. Compact RNS
uses 2.67 and 5.74 MiB less retained capacity than nested direct in
those cells. Flat direct adds capacity at all three tested widths.

The same four configurations run three cold four-curve batches per
arm on each of two fresh 80- and 100-digit inputs. They agree on every
terminal outcome, assignment count and outer work charge. Median
CPU falls from 0.429 to 0.347–0.350 s at 80 digits and from
1.132–1.133 to 0.826–0.829 s at 100 digits with compact RNS.
Flat direct saves roughly 1.5–2% and compact direct stays within 1%.
The arithmetic paths use different F3 operation charges. The
continuation and batch controllers use 17.754/41.658 wall seconds
and 17.344/41.247 child CPU seconds.

A fresh whole-Factor panel keeps the Suyama assignments, six
ordinary prefix curves and up to twelve cubic continuations fixed.
The table gives elapsed seconds for the complete call and its ECM
stage. Matched calls agree on settled curves, factors, unresolved
cofactors and downstream SIQS identity where it engages.

| Input | Direct whole / ECM | RNS whole / ECM | Outcome |
| --- | ---: | ---: | --- |
| 60-digit p25 | 0.609 / 0.391 | 0.598 / 0.376 | Native SIQS completes |
| 80-digit p20 | 0.222 / 0.145 | 0.201 / 0.124 | ECM completes on wide curve one |
| 80-digit p25 | 7.813 / 1.166 | 7.781 / 0.936 | Native SIQS completes |
| 100-digit p20 | 3.303 / 3.255 | 2.419 / 2.370 | Search exhausts with the same cofactor |

The 80-digit p25 spends 6.571/6.766 s in SIQS, absorbing most of
the ECM wall reduction in that pair. Each case has one pair. The
controller uses 24.560 wall and 134.584 aggregate child CPU seconds.
Thermal queries report no recorded warning for the three codec
experiments.

### NTL exact polynomial arithmetic reference

A reference-only build of NTL 11.6.0 uses the same GMP library
as the Factor F3 image from `87ea7d5d`. The two 80/100-digit
composite moduli and all operand coefficients match across arms.
The table gives median CPU milliseconds across three cold launches
per arm, each measuring 64 identical products with one import and
export. A separate single-product pass tests cold setup. An integer
dot-product oracle checks three coefficients per execution. The hashes
of each requested result agree across all arms and repeats.

| Product or window | 80-digit direct / RNS / NTL | 100-digit direct / RNS / NTL |
| --- | ---: | ---: |
| 256 × 129, coefficients [128, 256) | 8.00 / 2.79 / 3.76 | 10.55 / 3.66 / 4.76 |
| 513 × 209, full | 21.48 / 10.54 / 7.21 | 21.88 / 13.12 / 8.76 |
| 1,025 × 1,025, full | 58.00 / 41.20 / 23.20 | 69.38 / 50.71 / 28.41 |
| 2,881 × 721, coefficients [1,024, 3,584) | 93.55 / 95.92 / 41.73 | 131.96 / 131.47 / 50.79 |
| 2,881 × 721, coefficients [800, 3,072) | 92.42 / 45.41 / 40.34 | 130.63 / 56.54 / 49.11 |

The RNS column records 64 products using transforms per eligible batch. The
[1,024, 3,584) window uses packed multiplication under the
`87ea7d5d` selector. NTL is faster for the full products
and F3 is faster for the short cyclic middle window in this panel.
NTL uses a small-prime FFT for these inputs. Its full products use
truncated transforms. The public window comparison computes a low
product and shifts to the requested coefficients. The first
standalone screen left F3 unbound and therefore measured packed
multiplication in both Factor arms. The accepted screen binds an
actual continuation and verifies the transform count explicitly.
The build and corrected comparison charge 22.155/7.835 wall
seconds and 44.222/6.326 aggregate child CPU seconds. These results
price products and imports, and leave complete stage-two costs open.

### Narrowly padded binary transforms in the explicit RNS codecs

The RNS selector can use a binary period up to one quarter larger
than the required coefficient span when the full product fits.
On two fresh moduli, the previously packed 2,881-by-721 window
takes 97.0/130.6 ms for 64 products and 57.3/70.4 ms with the
binary transform at 80/100 digits. All coefficients agree. The
adjacent window that already uses a cyclic transform stays within 1%.

Six independent stage-one states cover complete 60/80/100-digit
continuations. They preserve the full rectangle, terminal state,
baby roots, remainder and evaluation values. At the 800-million
bound, 100-digit continuations move from 232 to 243 RNS products
and use a median 7.2–7.6% less CPU. At 130 million, the 80-digit
cells gain 2.7–4.1% by matched medians with wider individual
variation. The 60-digit controls use 14 transforms per continuation
in both arms.

On four fresh balanced moduli, complete six-curve native batches
include preparation, first use, a second call retaining the same
owner and cleanup. Both 100-digit cases win in all repeats.
Median cold CPU including setup and close is 1.530/1.544 s
before the change and 1.475/1.470 s after. The 80-digit changes
stay within 2% by per-input medians. Outcomes, paid curve counts,
and outer actions agree. F3 operation charges reflect the selected
arithmetic paths.

| Whole Factor input | Control wall / ECM | Padded wall / ECM | Terminal route |
| --- | ---: | ---: | --- |
| Fresh 80-digit p20 | 0.632 / 0.547 s | 0.557 / 0.462 s | ECM wide curve five |
| Fresh 80-digit p25 | 7.205 / 0.950 s | 6.919 / 0.943 s | Native SIQS |
| Fresh 100-digit p30 | 8.065 / 8.006 s | 7.896 / 7.843 s | ECM deep curve 50 |
| Historical 100-digit p30 | 5.811 / 5.757 s | 5.685 / 5.631 s | ECM deep curve 36 |

The 100-digit calls use four polynomial workers. All eight results
complete and agree on factors, ECM prefix and downstream identity.
On the 80-digit p25 case the whole-call variation is mostly in SIQS.
Each row represents one pair. The continuation, native batch and
whole controllers charge 15.879/52.244/44.394 wall seconds and
13.586/51.668/207.324 aggregate child CPU seconds. The tested
selector is committed as `72d2bf50` with exact binary-boundary
and window checks.

### Reusing paired transforms and folding inverse scaling

In a benchmark image, balanced sibling descents share the
projection and forward transform of their common parent.
Two 80-digit and two 100-digit moduli run the same six-curve
native ECM batches with cold and retained owners. Across four
counterbalanced pairs per input, median cold CPU falls by
0.65–0.70% at 80 digits and 0.90–0.99% at 100. Retained
CPU falls by 0.65–0.92% and 0.83–1.29%, respectively.
All outcomes and outer actions agree.

A separate candidate folds inverse normalization and
Montgomery conversion into each prime's CRT weight. A GMP
schoolbook oracle checks 22,656 binary and mixed-radix
coefficients under UBSan. Six independent continuations agree
with direct polynomial arithmetic. The deepest matched
continuations use 0.3–0.8% less median CPU. Four new complete
scalar batches use 0.2–1.0% less median cold CPU and 0.5–1.2%
less with a retained owner.

In one four-worker 100-digit p30 pair, folded weights take
5.609 wall and 18.816 CPU seconds versus 5.243 and 18.383
for the control. Both complete on curve 36 with identical
factors and recorded work and no discarded actions. The pair
leaves the cause of the timing difference open. Both changes
remain benchmark candidates. Thermal readings were unavailable
in the complete folded comparison.

A separate fixed-work four-lane diagnostic prices the same 12
curves at 1M/800M. In two alternating pairs, folded weights
use 0.5–0.7% less CPU. Sampled lane stacks are dominated by stage
one, particularly six-limb Montgomery multiplication. The two
images retain about 60.5 MB on native stage-two allocation paths.
The folded image accounts for an additional 8,192 B under the RNS
owner. Both native owners release those allocations when closed.
This diagnostic supports a small repeatable gain on the fixed
batch and leaves the whole-factor timing difference unresolved.

### Asymmetric RNS products

A packed-product census on five matched 80-digit curves observes
150 packed calls taking 29–30 ms and 30 RNS calls taking 8 ms
with both operands at least 128 coefficients. The largest packed
cost is the 513-by-209 full product. The diagnostic and clean
arms have the same curve and work receipts, with next-four CPU
within 0.002 s in both orders.

The screen compares a shorter-window rule, an asymmetric
operand rule, and a lower monic cutoff. The asymmetric rule
allows a minimum of 192 coefficients on one side and 512 on
the other. It has the lowest complete ECM CPU in all four
comparisons across two 80-digit moduli. Fresh matched pairs at
80,000/13 million reduce 60-, 80-, and 100-digit curve CPU by
3.5–4.5%, 3.6–3.8%, and 3.3–3.4%, respectively. A deeper
100-digit pair at 250,000/130 million gives 1.7–1.8%. Curve
outcomes, charged actions and F3 remainders agree throughout.
The screen and confirmation use 16.877 and 12.222 controller
wall seconds. These are matched curve comparisons.

Three whole-call checks on committed `27fca7a2` compare against
`8e4b9669`. All pairs complete with matching factors, settled ECM
prefixes and SIQS selections. Wall times are 0.928 to 0.897 s
for the 60-digit native-SIQS fallback, 4.828 to 4.739 s for
the 78-digit child fallback and 6.303 to 6.275 s for the
100-digit search that hits on deep-tier curve 36. ECM wall times
are 0.743 to 0.717 s, 1.002 to 0.965 s and 6.250 to 6.223 s,
respectively. Each case has one matched pair. The controller
used 24.972 wall and 117.830 aggregate child CPU seconds.

Pinned GMP-ECM 7.0.7 completes the same three inputs with the same
Suyama assignments, bounds, quotas and lane counts. It uses its
own continuation geometry. Full costs follow as wall / aggregate
CPU seconds.

| Input | B4c `27fca7a2` | GMP-ECM `1c038e22` |
| --- | ---: | ---: |
| 60-digit p25, native SIQS fallback | 0.897 / 1.591 | 1.378 / 2.048 |
| 80-digit parent, 78-digit p23 child fallback | 4.739 / 33.658 | 5.563 / 33.138 |
| 100-digit p30, four-lane deep tier | 6.275 / 22.610 | 9.619 / 35.421 |

All factor results agree. The two SIQS calls use matching recipes
and seeds. The deep pair reaches the same factor on curve 36.
The reference controller used 17.049 wall and 71.061 child CPU
seconds. Each reference input is a single bounded call.

In a fresh profile of the same 80-digit mapped stream, clean CPU
for the next four curves falls from 0.1592 to 0.1546 s with
the identical outer work charge. The fraction of sampled F3
stacks through packed GMP multiplication falls from 74/178
to 40/140. The new build retains 330 kB less native memory
at the sampled boundary, despite 116 kB more RNS-attributed
storage. The owner releases its retained native buffers at close.

## B4c F2 Edwards and Hessian handoff feasibility

Pinned F2 `26125eff` supplies independently checked stage-one exports
to the current B4c F3 image. On the 60/80/100-digit pilot at
B1=2,000 and B2=81,000, 18 states reach continuation. They include
Suyama-11, GKL4, and both JKL Edwards catalogue points through full
and mixed stage one. All 72 continuations agree by degree on canonical
remainder, terminal status and progress across the direct and RNS codecs.

At B1=80,000 and F2's B2 ceiling of 13 million, the 80-digit pilot
completes 24 continuation calls. Each RNS call uses six polynomial
products. JKL direct calls take 19.7–22.4 ms and RNS takes 18.3–21.1 ms.
In matched follow-ups, F2's precomputed stage-one owner uses 2.31 CPU
seconds for the two curves before checked capture. The mixed owner
uses 4.31–4.68 CPU seconds. Initial preparation takes about 80 ms.
The observed cost calls describe the two retained catalogue points
on one modulus. Representative family yield remains open.

The retained JKL profile shows most residual scalar graphs being built
again on the second curve. Replacing the residual double-base builder
with existing window chains in an isolated F2 image lowers two-curve
CPU from 5.57 to 2.18 s and 4.88 to 2.29 s on two 80-digit inputs.
Both inputs preserve ordered outcomes and exact stage-one points.

A same-process prototype constructs the two checked native F2 JKL
curves and runs both ECM stages in B4c. Four complete two-curve miss
calls at 80,000/13 million take 0.123–0.150 s internally. Three fresh
process exits take 0.238–0.239 s and one takes 0.564 s. All eight curves
match the F2 stage-one endpoint. The setup recovery control returns 3
before entering the ECM search.

In a 24-curve exploratory comparison on eight fresh 60/80-digit targets,
JKL finds four factors and Suyama finds three through a common native
engine. Both find three of the four 20-digit factors. JKL finds one
25-digit factor, on curve 21. Both arms exhaust the balanced
80-digit guard in about 1.34 s. The result is scoped to this small
sample and the checked reference catalogue.

On 12 fresh 25-digit-factor inputs at the same bounds, JKL finds three
and Suyama two within 36 assignments. At 24 assignments the counts are
two and one. One success is shared. Both arms use different curve
families in the common native engine, with 387/400 issued curves and
19.72/20.31 CPU seconds. The measured difference leaves broad family
selection open.

An isolated translated two-torsion cubic input accepts F2's actual
Hessian coefficients. Six continuations on three moduli match 72
independently computed remainder coefficients. The beta-one controls
match the existing ordinary Montgomery continuation. A composite with
nonunit beta recovers the expected proper divisor in both codecs.

A separate x-only Hessian stage one passes affine scalar and F3
remainder checks on six author-catalogue curves over 60, 80 and 100
digits. Ladder and PRAC agree on 288 checked coefficients. At
80,000/13 million, four full misses per width use 0.210/0.285/0.340 s
of CPU for Hessian PRAC and 0.172/0.226/0.269 s for Suyama.

On 16 fresh 60/80-digit inputs at the same bounds, Suyama finds 10
factors and Hessian finds six within 24 curves. At one CPU second the
counts are eight and six. Suyama finds three of the eight 25-digit
factors. Hessian finds none. The arms issue 274/281 curves with
13.43/17.62 CPU seconds and no censors. This panel does not support
selecting Hessian for these bounds.

Four fresh complete-factorization pairs on `07da73cb` keep the same
ordinary ECM prefix. A benchmark-only tier selects Edwards or Suyama
at B1=80,000, B2=13 million and a quota of 24. The same B4c native
PRAC and F3 cubic engine runs both families. Edwards uses the checked
F2 Montgomery map. The family owner closes before native SIQS.

All eight calls reconstruct completely. The 60-digit input with a
20-digit factor finishes in the shared prefix. On the corresponding
80-digit input, Suyama finds the factor on wide curve 1 and Edwards
on curve 8, for 1.005 and 1.634 s elapsed. Both families exhaust the
two 25-digit-factor targets and reach native SIQS. At 80 digits the
Suyama/Edwards ECM portion is 2.130/2.246 s and the downstream SIQS
portion is 7.339/6.579 s. The feasibility panel leaves family choice
open.

## B4c initial single-thread GMP-ECM reference gap

Base `749d8c77136bc24fa884d5db82773dcedc61cc30`, with B4a scalar
coalesced yields and 256-action slices. GMP-ECM 7.0.7 source
`1c038e2224992ebb40cb6a87710f64080e67dd09` and the Homebrew arm64 Tahoe
library were pinned. The [reference-only probe](ecm/b4c/gmp_ecm_probe.c) uses
Suyama param 0, degree one and one compute thread. Use the
[existing fixed corpus](inputs/corpora/b4a_production_3p_v1.json)
`3p-failed-{60,80,100}-0` rows and the same sigma `5157293332585384241`.
Two fresh owners per cell run eight identical curves each at B1=10000 and
B2=554000. Retained figures average the two within-owner medians after the
first curve. Times are wall ms.

| Digits | B4a stage one only | GMP-ECM stage one only | GMP-ECM MPZ stage one only | B4a full curve | GMP-ECM full curve |
| --- | ---: | ---: | ---: | ---: | ---: |
| 60 | 10.77 | 4.01 | 10.56 | 19.87 | 5.88 |
| 80 | 12.81 | 4.93 | 12.16 | 24.45 | 7.25 |
| 100 | 15.24 | 5.68 | 13.56 | 28.30 | 8.43 |

All stage-one affine states agree. Stage-one-only arms include their
required preparation and completion boundaries. B4a native phase clocks
measure about 3–5 microseconds for curve setup, 9.68/11.90/14.12 ms for stage
one and 7.33/9.27/10.83 ms for stage two. Observed full-call timing with the
phase clocks enabled differs by 0.2–1.1% from the clean medians. Reference
full minus stage-one-only costs are 1.87/2.32/2.75 ms, including changed
setup/continuation paths. Polynomial block geometry and prime coverage
differ. This establishes an exploratory complete-curve comparison at the
same requested bounds and extension degree. Factor-finding yield requires
independent curves and inputs.

First B4a curve calls average 42.82/47.73/51.93 ms including lazy preparation
after approximately 25 ms of owner setup. Reference first curves take
5.96/7.38/8.50 ms after 5–6 microseconds of public API owner setup. Whole
eight-curve cold processes take 281/315/347 ms versus 50/61/71 ms after
initial binary launch. Both recover 1009 on the separate 80-digit recovery
fixture. No factor-finding or complete-portfolio speedup is established.
Proceed with retained residue arithmetic and owned batches. Local
`v2/audit/b4c/CURRENT.md` retains build identities, all outcomes and charges
including the superseded phase-r1 evaluator stop.

## B4c scalar continuation and batch normalization

The scalar candidate at `98c271db` completed the same seeded eight-curve
batches as B4a and the reference on the three exposed moduli. Its retained
stage-one-only time was 4.66/5.70/6.74 ms per curve versus 4.04/4.93/5.67 ms
for GMP-ECM. Its full curve cost was 14.14/17.02/19.82 ms versus B4a's
20.54/24.53/28.41 ms and GMP-ECM's 5.97/7.25/8.39 ms. The continuation arms
use different geometries.

A scoped 80-digit profile attributed 136 of 769 stack observations to cross
products and the stage-two accumulator in the predominant compiled caller
path, and another 85 to a giant-point GCD. Those are inclusive stack counts
from that path. Native allocation stacks retained a 180,224-byte stage-two
prime vector, a 10,240-byte stage-one vector and 81,920 bytes of batch
capacity until owner close. PyPy heap traversal shows little CFFI-managed
retention relative to the interpreter's heap.

Batch-normalized baby and giant points preserve term GCDs when denominators
are units. Nonunit and leaf recovery use exact native checks. A separate
counterbalanced comparison of the two B4c builds completed 576 curves with
zero failure/censor outcomes. Retained complete-curve wall per curve:

| Digits | Cross product | Batch-normalized |
| --- | ---: | ---: |
| 60 | 14.33 ms | 10.86 ms |
| 80 | 17.63 ms | 12.98 ms |
| 100 | 19.84 ms | 14.29 ms |

The ratios are 0.76/0.74/0.72 for these exposed workloads. Stage-one-only
controls are within 2.3% of the previous version. This is a scoped incumbent
comparison without a population or complete-portfolio effect claim. All
capture, build and clean run charges are in the local B4c tracker.

## B4c paired terms and native-SIQS handoff feasibility

The paired plan records each prime in `(B1,B2]` once, grouping reflected
primes when their affine determinant is shared. A saturated paired term
replays each admitted prime independently. An independent primality
enumerator verified complete coverage. At `B1=10000,B2=554000`, the
210-wheel groups 7,948 of the 44,398 terms. A counterbalanced exploratory
repeat of the matched three-width panel changes retained full-curve costs
from 10.95/12.70/14.36 ms to 9.63/11.43/13.18 ms. Stage-one-only controls
are within 0.9% of the unpaired build. All 576 curve executions complete.

The separate committed `eec052e3` feasibility run used the unpaired
normalized build and the integrated native SIQS recipes. B4a and B4c used
one ECM compute thread with the same escalating 140-curve manifest. Cold
whole-process wall time on the exposed balanced SIQS delivery fixtures:

| Digits | ECM skipped | B4a plus native SIQS | B4c plus native SIQS |
| --- | ---: | ---: | ---: |
| 60 | 0.371 s | 2.714 s | 1.677 s |
| 80 | 10.357 s | 12.782 s | 10.929 s |

All six cases reconstructed and reached the selected native QS recipe.
The 100-digit fixture was ineligible for native SIQS and unresolved on the
no-ECM/no-SIQS route. A separate explicit Python SIQS fallback was censored
at 12 seconds. These are handoff feasibility observations on exposed
balanced fixtures. Uniform-input allocation and factor-size-dependent
success rates remain open. Local runs and charges are tracked in
`v2/audit/b4c/CURRENT.md`.

## B4c explicit pthread curve batches

The same 37 seeded failed-search curves run in each 1/2/4/8-worker arm
at B1=10000 and B2=554000. All 2,664 curve executions complete and every
batch charges the same 1,404,779 actions. The following are retained mean
wall and aggregate CPU seconds per 37-curve batch on the exposed fixtures.

| Digits | 1 worker wall / CPU | 2 workers wall / CPU | 4 workers wall / CPU | 8 workers wall / CPU |
| --- | ---: | ---: | ---: | ---: |
| 60 | 0.310 / 0.310 | 0.222 / 0.369 | 0.135 / 0.357 | 0.093 / 0.413 |
| 80 | 0.393 / 0.393 | 0.299 / 0.511 | 0.194 / 0.538 | 0.138 / 0.651 |
| 100 | 0.422 / 0.422 | 0.338 / 0.586 | 0.215 / 0.616 | 0.148 / 0.732 |

Every selected count performed work in the same dispatch. The eight-worker
latency result comes with higher aggregate CPU. Correctness checks verify
stream-order factor publication and paid discarded work when two lanes find
factors. The availability and scope of the explicit interface are documented
in the [backend guide](../ecm/reference_native/README.md). Worker selection
and complete-portfolio confirmation remain open.

## B4c uniform-input pretest pilot and independent strata

The first two uniform inputs per 60/80/100-digit band from
[b12_f4_master_comparison_v1](inputs/corpora/b12_f4_master_comparison_v1.json)
ran under full matched scalar ECM, skipped ECM, and global pretest caps for
each backend. All outputs reconstruct. The pilot retained each call's
last SIQS status, which can omit an earlier native split. The global
120 ms cap lost a 60-digit completion because the surviving cofactor
could only use Python SIQS. Full B4a/B4c completed that input in 0.185/0.196 s,
while the capped and skipped routes censored at 16 s. Both full routes also
censored on the second 60-digit input. The 450 ms cap completes both 80-digit
inputs under B4c and only the cheap exit under B4a; full ECM completes both
for each backend. Each 100-digit arm completes only its cheap exit.

The explicit native-SIQS pretest policy checks the current cofactor and
actual native-build eligibility before cutting ECM. Its cap starts at the
ECM boundary and includes the admission probe. A targeted test executes the
selected 60-digit native SIQS recipe after a zero-ECM cap. No population
crossover or cap is selected by this small pilot.

The [independent strata](inputs/corpora/b4c_effectiveness_strata_v1.json)
screen runs 20 matching curves on each of 18 independent moduli at
`B1=50000,B2=5000000`, including two inputs per size/factor-size combination.
B4c and GMP-ECM both exhaust 360 curves with zero proper divisors. The 20,
25 and 30-digit strata each have 120 curves per arm. Failed-search execution
is priced. Useful-factor rates and expected time to discovery remain
unidentified at this recipe and sample size. A changed high-yield recipe
requires separate calibration before spending more on this cohort.

## Native SIQS package and automatic admission (25 November 2026)

The implementation is now under `v2/qs`. Fresh eligible SIQS stages prefer the
existing checked native recipes, with Python fallback for unavailable builds
and ineligible/custom policies. This is a packaging/selection change, not a new
performance tuning result. Historical explicit-route measurements below retain
their input, source, startup and power qualifications. See the
[current admission and checkpoint contract](../qs/native_siqs/README.md).

## B5a explicit native SIQS delivery (25 November 2026)

The selected standalone C/GMP/pthread engine is delivered behind explicit
API/CLI selection, with [reproducible recipes and scope](../qs/native_siqs/README.md).
The public route admits odd inputs at exactly 60/70/80/90 decimal digits,
retains negative signs, and reports actual backend/build/recipe. Missing,
stale, unselected and ineligible builds fail; automatic defaults and the
existing Python/ECM routes remain unchanged. Native state does not resume.

Source lineage is B5a `f6b83017`/SOURCE1667, selectively integrated in
`bf4fc765`; separate cleanup is `a982e289`, CLI admission repair `0f5f5f56`.
The short/numeric recipes use cached elimination, larger uses native block
Lanczos with exact matrix fallback. Independent generated cofactor ECM uses
eight curves and bounded Brent/singular/width fallbacks. The DLP base-two gate
can skip composite pseudoprimes; it changes discovery coverage, never exact
relation validation or published primality evidence.

Final committed-only QA passes 1,953 tests (30 expected optional skips), lint
and 321 ordinary benchmark imports. Fresh six-image NEON/scalar builds and
470 native oracle/lifecycle checks have zero skips. Final rebuild applicability
is proved by equal executable TEXT sections, source maps/options/ABI bindings
and owner/recipe Python sources. Three fresh native fixtures cover sparse
scan, batched resieve and large recovery; existing ECM scalar/pthread builds
are rebuilt from committed sources. Default factoring functions/classes and
ECM/resource/rho sources are unchanged; public CLI adds explicit selection.
The sole initial full-suite failure was the old exact help-choice assertion;
its repair and an early validation-driver syntax failure remain charged.

| Shipping input | Whole-process wall (s) | CPU (s) |
| ---: | ---: | ---: |
| 60 digits | 0.5743 | 1.1547 |
| 70 digits | 1.1604 | 7.0986 |
| 80 digits | 7.0863 | 60.6600 |
| 90 digits | 55.5984 | 515.8264 |

These four exposed balanced inputs each complete proper full factors through
the packaged public route. Costs include fresh interpreter/imports, setup,
search, exact checks, result serialization and shutdown. Host: M4 Air, ten
threads, battery power at 83–84%. One observation per input, no A/A or reference
arm: this is shipping applicability, not a new speedup/population estimate.
The actual CLI also completes a negative 60-digit call with the correct sign.

Historical matched SOURCE1667/1668 whole-process geometric native/reference
seconds were 0.2273/0.5442 (60), 1.0797/1.4086 (70A), 1.1464/1.5075 (70B),
and 7.7864/8.5597 (80): ratios 2.394/1.305/1.315/1.099. These are source-era
observations on four exposed inputs/three brackets, with material startup and
A/A variation; they do not establish current public-wrapper or population
speedups. No fresh reference campaign or 90-digit reference claim is added.

Recent negative outcomes remain scoped: the GPU path lost to CPU10; an
alternate multiplier/credit policy regressed 70B CPU about 20%; tested LP
bounds established no complete-latency winner; reducing 80-digit block work
was offset by roughly 17% higher unit CPU. Compact/full-word and norm-policy
alternatives remain unselected; no universal loss is inferred. The private
SQUFOF component has admission only, with no performance replay or shipping
integration. Preparation, medium marking and recovery architecture, broader
independent-input coverage, activation economics and genuine matched matrix
comparisons remain separate follow-ups, not claims of removable time.

Unused adapted word-ECM source/tables/notice, compact/full-word/fixed-setup
plans, presieve/alternate allocation paths and their experimental CLI options
and control-only tests are retired together. Shared matrix, scalar/GMP,
unsupported/singular and exact replay controls remain. Local delivery retains
source/config/input identities, commands, failures and original charge chains:
`v2/audit/b5a/shipping_20261125/`. Generated raw paths marked retired there no
longer promise replayability; useful matrix fixtures and small unfinished
source remain with named consumers.

Owned B5a retention removed 610,873 obsolete generated files (29.68 GiB
logical size); observed filesystem free space rose 27.33 GiB. APFS sharing,
snapshots and other host activity can affect that free-space delta. Required
versioned inputs, A8/D1 matrix payloads, compact numerical/charge records,
small unfinished source, environments and protected changes are retained.

## B4a automatic native activation (13 November 2026)

Normal eligible no-native-flag portfolio calls now engage whole-native C/GMP.
The [default scope](../README.md#automatic-ecm-execution-scope) states the
runtime/build/work and ownership limits. Generic O2/ordinary GMP/coalesced,
scalar 256/team 128, pthread 8 for the default 140-curve plan and scalar for
50/70-digit parent streams are retained. No numerical effort or stream changes.

| Fresh cold ECM band | Independent inputs | Native/default wall ratio | Joint-rule interval |
| --- | ---: | ---: | --- |
| 60 digits | 6 | 0.510 | [0.369, 0.706] |
| 80 digits | 6 | 0.521 | [0.430, 0.633] |
| 100 digits | 6 | 0.506 | [0.372, 0.687] |

These are complete cold first-validated-split or finite-quota endpoints,
including interpreter/startup/preparation and cleanup, with matched actual
production plans against committed pre-activation defaults. The candidate
source is `4f6c0d1`; final `dd5a60f` only removes unconfirmed routes, with an
explicit AST/source applicability proof and 54-call current-source recheck.
Paired normal-log Student-t intervals cluster repetitions by independent
modulus; 99.88095% per-look intervals account for 14 comparisons and three
looks. Normality is an assumption, not established by these small samples.
All 684 measured cold/retained calls reconstruct with no censors or identity
failures; 2,824 validated warmup calls are separate and charged.

The 30-digit candidate and retained 80 comparison stay inconclusive at nine
inputs, so automatic selection keeps their Python routes. Other adopted
retained contrasts support gains. Custom/off-anchor/90-digit recipes remain
extrapolations, not universal count or latency optima. Current below 40 Python
ECM guards add roughly 15–20 ms (5.36–6.78%) of setup/bookkeeping; unchanged
serial cost is not claimed. All 128cheap/random/fallback calls reach valid
endpoints, retaining 42 unsifted inputs and expected-not-engaged cases.

Fresh bounded realQS pairs match12,248 canonical rows at 60 digits and 1,664 at 70.
Eight native threads show zero CPU advance through 10.724 seconds of QS at 60;
all join/release. The70 scalar context is also released. Both arms exhaust
identical 16-family quotas, without resource stops. QS-dominated totals are
only descriptive; no complete factorization, population/p90 or fully powered
balanced completion promotion is established. Earlier complete 3Fevidence and
its limitations remain historical, not silently relabelled.

Final committed-only source passes 1,834 tests (30 optional skips), lint,
321 ordinary imports and selected scalar/pthread builds; OpenMP is optional.
Detailed current costs, failures, exact accounting and B5a integration seam:
`v2/audit/b4a/auto_native_activation_20261112/AUTO_NATIVE_HANDOFF.md` (local).


## B4a native coordination/OpenMP (10 November 2026)

The native coordination/backend phase is complete. A real benchmark-only
OpenMP executor uses the provided LLVM/libomp 22.1.8, `-fopenmp -lomp` and
parallel/for worksharing over the same whole-curve `b4_slice` kernel. Requested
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

Committed source `5194951` passes 1,761 tests (14 optional skips), lint and 310 ordinary benchmark imports with scalar/pthread/OpenMP builds.
Current cold, warm API, full owner CPU/close and telemetry-inclusive owner wall
scopes are separate. Full local table/delivery:
`v2/audit/b4a/native_backends_20261110/DELIVERY.md`.

The reviewed coordination decisions have the following dispositions:

| Mechanism | Disposition |
| --- | --- |
| Separate work/completion signals | Implemented and tested; removed after the matched screen failed its uncertainty/noise gate. |
| Whole-curve OpenMP | Implemented, validated and later integrated as an explicit optional executor; automatic selection retains scalar/pthreads. |
| Calling thread computes in the pthread executor | Not implemented or directly benchmarked. Conditional redesign was not justified by the observed residual costs; this does not establish that it cannot help. |
| Scheduling | Static/dynamic curve schedules were compared. No external cofactorization pipeline was ported; weighted/adaptive scheduling and QoS require measured imbalance. |
| Short-active waiting | Tested without an established useful wall gain; increased CPU. Passive waiting retained for the OpenMP comparison. |
| Polynomial stage-two parallelism and new representations | Outside this coordination scope; continuation and arithmetic work retain their separate owners. |

The full historical research decision is retained locally, Git-ignored, at
`v2/benchmarks/results/b4a/coordination_decision_20261113/RESEARCH_DECISION.md`.
The original remains recoverable from Git history and the verified B4a archive.
Completion covers the scoped experiments and their documented dispositions;
it does not claim that every reviewed technique was implemented or exhausted.

## Remaining B4a native ECM request (9 November 2026)

The scoped explicit recipe uses generic O2/ordinary GMP, coalesced unit yields,
scalar 256/pthread 128 and four threads/dynamic/chunk 1/capacity 32. Registration
uses exact native-root observation. Independent GMP expression fusion supplies
no useful complete-cost improvement and is removed; defaults are unchanged.

Fresh conditional-input comparisons retain failed searches, uncertainty,
observer-censored data and incomplete 80-digit warm confirmation. Explicit
native cheap setup remains measurable; H3/B12 child accounting and combined
integration tables require revalidation. No population/p90 or balanced
completion pass follows. Both committed-only configurations pass 1,756 tests (14 optional skips), lint and 309 benchmark imports. The limb cleanup-monitor failure and full charge remain;
a validated supplement verifies archived evidence and completes cleanup.
Current tables and every charge: `v2/audit/b4a/remaining_native_ecm_20261109/DELIVERY.md`.

## B4a Phase 2 component selection (9 November 2026)

The optional native ECM branch retains corrected childless-root resource
queries and checked build-prepared CFFI binding. Numerical work, semantic
checks, resource decisions and automatic defaults remain unchanged. The
ordinary-division limb prototype stays disabled after inconclusive complete
packet evidence. Generic O2 is retained after bounded O3/M4/LTO/PGO screens;
the measured complete exact-M4 SME pipeline loses and is not integrated.

Final source `b620d6f` passes committed-only ordinary/optional-limb full QA,
lint and benchmark imports. The final cold size matrix and separate warm
anchors compare Python, immutable C1 and selected scalar/T1/T2/T4, retaining
input/history uncertainty and all failures/charges. These component decisions
do not establish a universal Python crossover or full-factor adoption. Phase 3
owns worker/dispatch tuning, combined-cost recalibration and fresh confirmation.
Detailed local handoff: `v2/audit/b4a/phase2_20261109/PHASE2_HANDOFF.md`.

## A7a final local adoption (9 November 2026)

The selected current-collector implementation is adopted locally with H3,
production Y0, nearest-row workers/packets and an explicit serial override.
Rows are S0 below 40; C4/p4 at 40, C4/p8 at 50, C4/p16 at 55, C8/p16 at 60,
C14/p64 at 65 and C8/p64 at 70. Ties choose the smaller size; above 70 is
extrapolated. Existing ECM defaults and portfolio SIQS eligibility stay fixed.

G4 supports 1.97x at 55 and 3.10x at 65 versus matched Y0 S0. At 70,
completed pairs are 2.96x/2.99x, the censored pair gives >2.60x, and C10
completes 3/3 against S0's 2/3. This is approximately 3x on completed pairs,
not an identified aggregate censored-row speedup. The selected 50/60/65/70
recipes come from the three-input worker calibration below. Selected 65/70
recipes differ from G4's C10; calibration indicates faster/tied outcomes
within drift rather than fresh exact-recipe confirmation. C6@60 and C12@65
remain possible cheaper ties from single-input extension screens. No claim
of complete odd-count validation or global optimality follows.

A7a is Done for this explicitly selected integration. New 75/80 probes stay
deferred until after B5a. C3a/B12 dispatch, engagement, allocation and worker
cost tables require revalidation. This adoption does not establish primary
population/p90 gains or a fresh 60-digit balanced guardrail. Existing failed
and censored receipts are preserved. Full premerge and postmerge committed-
files-only tests, lint and benchmark imports are captured locally under
`v2/benchmarks/results/a7a/final-merge-20261109/`; no remote push is included.

## A7a directional worker extension (reported 9 November 2026)

Runtime `42dd142`; 19/19 cold input-0 factorizations and 40 exact prefix
controls reconstruct. Packets and numerical Y0 remain frozen. At 70 the
opening/closing control geometric means shift from 29.99 to 26.73 seconds:
12.20% symmetric drift triggers the predeclared 10% stop. No continuation
inputs, automatic restart or new three-input regime choices follow.

Single-input screens retain C4 at 50/55. At 60, C6/C8 tie while C6 uses
less OS CPU; at 65 C12/C14 tie and C16 loses beyond drift. The C8/C14/C16
differences at 70 are inside drift; no higher-worker gain is established.
Odd counts C3/C5 run once each at 50 and 55; no three-input odd-count
validation runs. C7/C9 at 60 and C13/C15 at 65 are excluded by the frozen
flat-even-bracket rule. The drift stop prevents 70 refinement and all
continuation inputs. Odd-count coverage is therefore incomplete.
C12/C14/C16 oversubscribe the ten-core host. C18/C20 full-factor calls did
not run. These screens do not replace earlier three-input calibration or
establish global optima, fresh guardrails, mainline speedups or defaults.

Owner wall is 66.10 minutes and observed CPU 31,349 seconds; sampled actor
peak owned RSS is 3.586 GiB. The known inner CPU undercount remains qualified.
Five owner-telemetry process reads failed and are retained; per-cell RSS
observers report no failures. Their cause is unverified. All owned actor
groups and the owner have exited; the lock file remains. Implementation QA
passes 1,629 tests (nine optional skips), lint and 295 imports. No new runtime
change accompanies this report.

Full per-configuration wall/CPU/RSS, worker timelines, comparison margins,
controls, stopped ledger, source, failed/passing QA and verified hashes remain
local under `v2/benchmarks/results/a7a/directional-worker-extension-20261108-r1/`
in the main repository. No default adoption, merge, push or 75/80 probe follows.

## A7a reduced worker-count race (8 November 2026)

Current H3-integrated runtime `bce0ad0`; 18 input-0 screens at frozen packets,
then only configurations within 10% of the fastest completed row cell get
inputs 1–2. All 36 full-factor calls complete and reconstruct, as do 40 fixed
prefix controls. One recorder-only launch failure precedes these calls and is
retained. No G4 heldout input was reused for selection.

| Digits / provisional survivor | Three-input wall geometric mean(s) | OS CPU mean(s) | Peak sampled RSS(GiB) | Maximum A/A drift |
| --- | ---: | ---: | ---: | ---: |
| 50 C4/p8 | 15.79 | 70.29 | 0.823 | 2.27% |
| 55 C4/p16 | 26.78 | 123.48 | 0.874 | 4.55% |
| 60 C8/p16 | 62.87 | 423.93 | 1.729 | 1.91% |
| 65 C14/p64 | 173.52 | 1470.90 | 3.082 | 1.08% |
| 70 C8/p64 | 580.75 | 4567.31 | 2.154 | 7.42% |

C6 at 55 also has three inputs: 28.48 s / 143.05 CPU-seconds / 1.115 GiB.
At 70 the three-input C10/C12/C14 means are 582.23/597.51/595.16 s, with
5352/5544/5433 CPU-seconds and 2.585/2.977/3.278 GiB sampled peak RSS.
Those wall differences are ties inside the measured drift; C8 wins the
fewer-workers tie-break and also has lower CPU and RSS. C12/C14 are explicitly
oversubscribed on the ten-core host. No wall winner is invented from that noise.

Other rejected configurations have input-0 evidence only; do not compare
n=1 means to n=3 means or claim a global optimum. All prefix signatures/scanned
positions match; no 10% drift stop occurs. Total owner wall including the prior
recorder launch is 2.81 h, with 77,679 observed CPU-seconds. The inner CPU
counter still underreports for process arms, so costs use OS whole-actor totals;
these nonbinding-grant runs do not validate binding CPU-cap enforcement.

This is internal worker calibration, not default/dispatch adoption, fresh
60/70 guardrails, a mainline or population/p90 claim. Full report, observations,
comparison margins against A/A drift, timelines, failed QA/recorder attempts,
source archives and verified hashes remain local under
`v2/benchmarks/results/a7a/worker-count-race-20261108-r2/` in the main repository.

## A7a slim G4 (8 November 2026)

Runtime `a51de80` after H3 integration; three fresh certified balanced inputs
per cold row, one call per arm/input, matched Y0 strong serial S0 comparator.
Complete actor wall includes startup, JIT, validation and process cleanup.

| Digits / recipe | S0 / candidate complete | Wall speedup | Candidate CPU / S0 |
| --- | --- | --- | --- |
| 55, C4/p16 | 3/3 and 3/3 | 1.97x (98 1/3% CI 1.86–2.09x) | 2.34x |
| 65, C10/p64 interpolation | 3/3 and 3/3 | 3.10x (98 1/3% CI 1.63–5.92x) | 2.90x |
| 70, C10/p64 | 2/3 and 3/3 | Censored; no aggregate latency CI | Not pooled |

At 70 the three candidate times are 500/691/548 s; matched S0 times are
1,480/timeout at 1,800/1,637 s. Completed-pair speedups are 2.96x/2.99x;
the censored pair gives a >2.60x lower bound. No failed control is replaced
with a completed time. All factorizations and unresolved results reconstruct.
A/A signatures/scanned work match; maximum drift is 2.17%, below the 10% stop.
Total owner wall is 2.55 h; maximum sampled aggregate owned RSS is 2.56 GiB.

CPU uses OS whole-actor totals: the process-arm inner counter underreports
and its cause remains unverified. Observed CPU is below the matched limits;
binding CPU-cap enforcement is not established. Profiles/Tier-A/timelines are
off; RSS is sampled, not exact peak physical memory. Three-input t intervals
assume log-normal ratios. This does not establish a mainline/population/p90
claim, independently optimal 65 routing, fresh 60 guardrail or default adoption.
All 75/80 probes remain deferred until after B5a. Detailed report, every raw
receipt, protocol, source archive and verified hashes remain local under
`v2/benchmarks/results/a7a/g4-slim-20261108/` in the main repository.

## A7a completed rerun tranche (7 November 2026)

Named source `ae1cfd9` completes all 92 planned cells in five separately
identified protocols: 44 clean completions, two clean timeouts and 46 valid
CPU/heap/RSS companions, covering 390 process CPU streams and 90 heap dumps.
All prior failures, freezes and charges remain preserved. The new owners cost
6,432.520 wall seconds, 41,621.052 CPU seconds and 5,022,838,440 capture bytes.
Peak diagnostic summed RSS is 3.520 GiB, including possible shared-page counts.
No arithmetic or worker source changed after the applicable committed QA.

| Exposed balanced input / scope | Configuration | Clean seconds |
| --- | --- | ---: |
| 60 digits, third calibration modulus, warm library interval | C8/p16 | 33.253 / 35.141 |
| Same input and numerical policy, warm library interval | Serial Y0 | 116.871 |
| Same input, fresh-process complete actor | C8/p16 | 35.401 |
| Same input and numerical policy, fresh-process complete actor | Serial Y0 | 115.463 |
| 62 digits, first full-factor calibration screen, warm library interval | C8/p16 | 74.936 |
| Same 62-digit input and policy | C8/p32, arrival admission, lookahead 4 | 102.472 |

The opposite-order 60-digit joint rerun retains all ten candidates and frequent
controls. Controls initially rise from 35.953 to 57.411 seconds, then cluster
near 55–57 seconds. Six-/ten-worker alternatives remain near ties in some
blocks; none establishes an improvement over the provisional C8/p16 incumbent.
The third-input serial arm changes thermal state from fair to nominal, so its
similar endpoint controls do not establish comparable intermediate conditions.
Whole-family and 32-polynomial proposals reduce some coordination costs but
do not establish a complete-factor gain. These are exploratory observations,
not nine-sample independent confirmation, individual-flag rejection, a literal
current-master comparison or an all-regime optimum. Confirmation inputs remain
untouched; no defaults, merge or push occurred. Full configurations, complete
cost tables, raw captures and release audits remain under local `v2/audit/a7a/`.

## A7a joint starting screen (7 November 2026)

Source `768727d` tests eight joint configurations on one exposed certified
balanced 60-digit input. Five complete in 45.289–97.284 seconds and three
censor at their wall limits. The same-source C8/p16 incumbent completes in
32.988 seconds. Its closing bracket was unissued when the next whole pair
could not fit M2's remaining allowance; a separately charged M3 supplement
on `c156298` completes in 33.229 seconds, a 0.73% end/start difference.
Only design/test/documentation files changed between these sources.

This block uses ten-second warmup, uninstrumented clean calls with tier-A
timers off, and CPU/heap/RSS companions for every issued repetition. All ten
companions, including the supplementary control and censored factor runs,
pass observation validation. The joint block costs 1,591.585 wall seconds,
6,912.573 CPU seconds and 982,568,746 capture bytes; the closing supplement
costs 92.697 wall seconds and 701.922 CPU seconds. No tested bundle beats
the incumbent on this input. A single bracket cannot exclude transient drift;
one observation per bundle cannot establish independent-input gains, individual
flag effects or per-regime optimality. Untested combinations remain eligible.
Plans, complete cost tables, captures, failures and charges remain local under
`v2/audit/a7a/`.

A conditional local design on a second independent 60-digit calibration input
uses `d389c17`: eight joint local bundles, two prespecified broad exploration
rows and bracketing C8/p16 controls. Its pilot and continuation finish all
24 calls with valid observations, costing 1,721.221 wall seconds, 11,188.663
CPU seconds and 1,316,835,512 capture bytes. The control changes from 37.127
to 56.709 seconds despite identical scanned positions (801,118,176), packet
counts and 5,013 useful rows. Worker CPU rises from 271.451 to 424.386 seconds.
The 52.74% control drift prevents ranking close configurations; raw times
cannot establish individual flag losses or a new optimum. Host snapshots
show background analysis/cloud activity and unchanged swap counters, without
isolating a cause. Further selection requires a separately identified
measurement-stability decision, not an automatic larger repeat of this matrix.

A separate four-control repeatability screen on `d9443d9` writes new captures
outside Documents and records unprivileged Foundation thermal/low-power hints.
Identical C8/p16 calls take 37.159, 40.257, 44.734 and 49.126 seconds, with the
same 801,118,176 scanned positions, assignments and useful rows. The 32.20%
range fails its prospective 10% measurement-admission gate. All observations
are valid; low-power mode stays off and OS thermal state changes from nominal
to fair. Capture relocation alone does not establish stable timing or isolate
the cause. The screen costs 439.963 wall seconds and 3,395.649 CPU seconds.
Configuration selection stops under that protocol. A new comparison must
declare transient versus sustained machine conditions separately from PyPy
warmup and use suitably frequent controls; the drifting matrix is not repaired
by retrospective timing corrections. No per-regime optimum is established.

## A7a current-mainline feasibility (6 November 2026)

The isolated `codex/a7a-regime-tuning` continuation starts from mainline
`e62ec18`. One certified balanced 60-digit calibration modulus completes in
every tested arm under the same Y0 numerical policy, seed and finite grants.
These are exploratory warmed observations with a ten-second warmup and
tier-A counters; S0 is the strong experimental serial control. They are not
a literal master comparison, an accepted speedup or an optimal worker table.

| Arm | Warm factor seconds | Whole-call CPU seconds, including warmup |
| --- | ---: | ---: |
| S0 | 109.148 | 119.351 |
| C4, 16-polynomial packets | 59.136 | 282.707 |
| C6, 16-polynomial packets | 38.095 | 287.134 |
| C8, 16-polynomial packets | 34.854 | 345.741 |
| C10, 16-polynomial packets | 35.006 | 392.062 |

The original four-arm source is `12e4f34`; C8 uses `0c853bc` with its optional
parent CPU snapshot disabled. Every result reconstructs the certified input.
CPU/heap/RSS companions are separate from clean timing. The C4 recorder
failure, repaired missing capture and conservatively reserved unknown worker
CPU remain explicit in the local receipts; its valid clean run was retained.
Its 42.6-second diagnostic versus 59.1-second clean run also exposes drift.

The new parent CPU snapshot has no established benefit: C8 clean times were
34.854 seconds disabled and 36.601 enabled. The memory nursery screen likewise
retains 4 MiB. Its 60-digit 4 MiB controls drifted from 36.262 to 48.996 seconds
on identical scanned work, preventing a setting ranking. At 80 digits, fixed
640-polynomial 4 MiB controls were 11.240/11.185 seconds; 16/64/128 MiB settings
were 11.370/11.332/11.992 seconds. Larger nurseries reduced sampled GC shares
while increasing diagnostic owned RSS sums to approximately 5.4–6.5 GiB at
60 digits and 6.3–6.4 GiB at 80 digits. These sums include shared pages and may
miss peaks. Heap census is live GC-object data, not allocation attribution.

Packed event storage, fused scan, larger inverse/root-transfer caches and
pruned replay have no established full-factor gain in this continuation.
Larger hit storage remains an 80-digit collection lead. Per-regime removals,
independent confirmation, 75/80-digit completion and cold admission remain
open. One balanced 70-digit input completes in 533.568 seconds on `535edd7`
with C10/p16 and tier-A counters. Its original RSS recorder timed out; this
was an observation failure, not production memory exhaustion. The repaired
native-RSS companion on `7c452e3` completes with all CPU streams and heaps;
its instrumented time is not a performance comparison. Automatic QS settings
retain their existing behavior;
native/NEON QS work stays with B5a.

Reproduction uses `v2.benchmarks.qs.a7a.combined` with source-bound plans and
the versioned `regime_corpus.json`. Detailed plans, all failures, capture
indices and charges remain under local `v2/audit/a7a/`; start at `HANDOFF.md`.

## H3 resource-limit correctness delivery (8 November 2026)

The unmerged H3 branch removes internal refusal ceilings and prepaid resource
leases while preserving concrete numerical recipes and retention capacities.
Root wall/CPU are optional, current tree RSS is sampled with an 80% physical-RAM
default, and checkpoint save size is optional. Stage shares hand off remaining
root resources. Saved-history accounting has no durable ledger.

Committed-only `5feff32` passes 1,404 tests (9 optional skips), lint and all 267
benchmark imports. Fixed-work candidate `508c490` matches base `40d2367` on three
QS inputs each at 50/65 digits, two nonempty witnesses, nine fixed ECM cases
and four manifest assignments. These are exact prefix/identity comparisons;
no speedup or 60–80-digit completion claim follows. Historical 75/80 internal
`memory_limit` attribution remains unresolved despite candidate-site coverage.
All failures, receipts, source identities and controller revisions remain local
under `v2/audit/h3_resource_limits/qa/`. C3a, B12, A7a and B4a cost/dispatch tables
need revalidation; no timing, profiling, tuning or native build was performed.

## B12/F4 cold serial repair and component closure (5 November 2026)

The normal production admission path now skips catalogue/source validation for
its measured cheap cold plans: compact64 at 30 digits and fixed32 at 50/70.
No ECM or QS arithmetic is changed. Custom schedules, warm preference and
checked resumes retain ordinary selection. The usual portfolio keeps QS
fallback; the disabled-fallback ECM-only study remains a benchmark endpoint.

Source `c40298e` integrates current master `0efaba1e` and passes committed-only
QA: 1,357 tests (9 optional skips), full lint and 265 benchmark imports. The
initial import inventory incorrectly included a historical source snapshot
loaded as data; that harness failure and its full reservation remain retained.
The passing full suite is reused; only the corrected import check is rerun.

An admission-only check compares `ec4ee79` with `c40298e`, nine fresh processes
per arm/size after separately validated warmup. It never invokes ECM arithmetic
or fallback. Median cold production admission falls from 44.35/43.93/43.95 ms
to 0.033/0.035/0.035 ms at 30/50/70 digits, respectively. New calls construct
no selector and do not import its module. Whole admission-probe processes fall
from about 192–195 ms to 148–149 ms. Twenty-digit admission remains about
0.03 ms. These are admission costs, not new whole-factorization speed ratios.

Explicit direction closes the delivered B12/F4 component, integrated on
mainline at `62c474d` with the selected cold/warm regimes. The ECM-only results
below retain their source identities, quota failures and remaining regressions;
none is upgraded into a general portfolio, balanced-completion or p90 claim.
Native threads, QS workers, serialization and combined E1 work keep their own
scopes. Detailed evidence remains local under `v2/audit/b12_f4/`, including
`closeout_serial_bypass_v1/` and `closeout_serial_bypass_v2/`.

## B12/F4 ECM-only selected-default comparison (5 November 2026)

Source `ec4ee79` compares the unchanged selected cold/warm policy with actual
master `0efaba1e` serial ECM, using identical selected bounds and SEARCHv1
curve manifests. The control adapts curve seeds; it preserves incumbent
arithmetic and full-schedule program/PRAC eligibility. It is not stock-master
CLI behavior. No preprocessing, QS, SSS or balanced-semiprime run is included.

Fourteen previously exposed unbalanced moduli cover 30/40/50/60/70/80/100
digits (two per band). Nine fresh-interpreter cold samples and nine warm
calls after at least three validated seconds per retained context give 504
measured calls. All independent divisor, manifest and process-group cleanup
checks pass. The 18-digit-smaller-factor inputs at the three primary sizes
find factors in all samples:

| Total digits | Cold master / selected, seconds | Cold ratio | Warm master / selected, seconds | Warm ratio |
| --- | --- | --- | --- | --- |
| 60 | 3.0890 / 1.1322 | 2.73x | 2.7191 / 0.4832 | 5.63x |
| 80 | 2.6887 / 1.0917 | 2.46x | 2.3385 / 0.3925 | 5.96x |
| 100 | 2.9498 / 1.1099 | 2.66x | 2.6209 / 0.4877 | 5.37x |

All outcomes remain in the local tables. Both arms exhaust the same quotas
without a factor on the larger-factor 50/60/80/100 inputs and both 70-digit
inputs. Their faster search completion is not a time-to-factor result.
Cold 30/50/70 calls stay serial and incur selector overhead; both 30-digit
fixtures regress, as do the 50/70 fixtures. The cheap 40/15 fixture regresses
cold (0.2450 to 0.4569 seconds), while 40/19 improves. Warm 30/10 also
regresses (0.0041 to 0.0089 seconds). Thus neither universal improvement nor
optimality for every modulus follows from the prior grid selection.

Candidate engagement is 72/126 cold and 126/126 warm measured calls. At the
three successful primary-size fixtures, observed cold aggregate CPU rises
from 2.69-3.09 to 7.88-8.48 seconds; published warm per-call CPU rises from
2.33-2.72 to 3.59-4.47 seconds. Their cold pool handshake costs 0.185-0.189
seconds; observed drain tails are 3-12 ms and final close about 5 ms. Total
cold latency includes interpreter/import/JIT, preparation, validation and close.
Warm startup/warmup and whole-context CPU remain separate. Cancellation CPU
is included in total CPU but is not independently attributed after first factor.
Largest summed worker RSS high-water marks are 1.06 GiB, not a simultaneous
RSS measurement; maximum selected owned reservation is 2.26 GiB under 8 GiB.

The completed revision takes 846.147 wall / 2081.735 observed measurement-cell
CPU seconds. The original one-hour family, including the stopped different-
configuration diagnostic and one failed harness launch, totals 2245.864 wall /
15,858.490 conservative CPU charges under 3600/72,000. Final single-threaded lint passes in a further 3.407 wall /
3.297 CPU seconds, still within those ceilings. The harness launch
failed before ECM imports due to an inherited CPU limit; its full loan remains.
Twenty-three focused tests pass from committed source. Factorer arithmetic is
unchanged by this benchmark extension; its prior full validation remains
separately identified. The full suite was not repeated for this extension.

These are conditional ECM component measurements on exposed inputs, with one
warm pool lifetime per arm/input. Two independent moduli per band cannot
establish a population p90 or general adoption confirmation. No global tuning,
new default change, merge, B12/F4 closure or E1 execution follows. Detailed
protocol, all positive/negative cells, manifests, costs and receipts remain at
`v2/audit/b12_f4/selected_defaults_master_ecm_v2/` locally.

## B12/F4 automatic default integration (5 November 2026)

Automatic cost-gated ECM is promoted on the isolated worker branch by explicit
direction after the frozen comparison below. This is an adoption decision,
not a new performance result or a claim that the balanced completion guardrail
passed. It supersedes the earlier retain-opt-in recommendation; historical
verdicts below retain their original scope. Cold 60/100 medians regress, p90 is censored and observed CPU rises;
these limitations and the pending balanced guard are explicitly retained.

The normal auto CLI and bounded API now select the measured configuration and
own its pool lifecycle. Easy exits do not load the policy or multiprocessing;
unmeasured sizes and unfunded/unsupported calls remain serial. Omitted tiers
at 60/80/100 select the measured escalating140 policy; explicit and saved plans
win. Explicit caller grants and stock QS fallback/checkpoint settings remain.
New schema-13 automatic metadata binds source implementation, policy, seed
and memory; older readers reject it before ignoring worker state.
legacy serial checkpoints do not opt into workers on resume. Integer seeds
retain the measured SEARCHv1 mapping. The packaged production policy copies all
34 measured rows unchanged, with new integration pins; historical controls
and receipts remain immutable. Later code changes invalidate the old profiles.

Focused validation includes real spawn/drain, exact manifests, unchanged serial
RNG/curve receipts, memory/startup refusal, cancellation, error cleanup and no
orphan children. New automatic schema tests reject legacy-reader/downgrade
misinterpretation. Legacy numerical/checkpoint oracles explicitly request
serial; default-path tests check schema 13 and its mathematical subschema.

Implementation `0c4cd18` with fixture corrections `094ab1d` passes committed-only
PyPy 3.11 full validation: 1,337 tests (9 optional skips), lint and 264 benchmark
imports. Final validation costs 75.474 wall / 93.613 observed aggregate CPU
seconds. All eight QA attempts cost 316.460 wall / 395.016 CPU; full conservative
booking is 890 wall / 8,900 CPU under the finite 900 / 9,000 ceiling. The initial
wrong-regime spawn fixture, seven legacy event assumptions, and later schema
fixture failures stay retained with their full loans. No arithmetic or pool
lifecycle defect was found in those failures; frozen baselines remain unchanged.
No failed measurement was rerun because no new performance campaign ran.

Detailed local decision, attempts, resource ledger and handoff are under
`v2/audit/b12_f4/default_adoption_v1/`. The computation lock is released. This
branch changes defaults through the recorded adoption exception; it remains
unmerged/unpushed, B12/F4 remain Open, and E1 stays deferred.

## B12/F4 fresh cofactor-policy comparison (5 November 2026)

The corrected selector is measured from committed-only `9b7eaeb` against actual
master `0efaba1`, with unchanged native runtime `10f64d5` / `4a2f051`. One policy
was frozen before fresh input generation: explicit escalating140 at original
60/80/100-digit inputs, cost-gated process selection at actual cofactor sizes,
and literal stock SIQS fallback/checkpoint settings. This bundles quota,
SEARCHv1 curves and worker choices; it is not a pure parallel-scaling comparison.

All 1,248 process cells validate, including 1,838 timed factorization calls and
50 fixed-work observations. The primary panel has 12 independent unconditioned
uniform integers per size, with nine fresh cold CLI samples and nine warm-call
samples per input/arm. Warm calls use three independently prepared homogeneous
contexts with at least three validated warmup seconds each. Cold includes
interpreter/import/spawn/JIT, factoring, output and shutdown. Both arms receive
the same finite grants: 8 s factoring, 16 s cold censor/20 s cell guard, or 8 s
warm-call censor/60 s pool guard. Missing, refused and incomplete calls remain
censored; repetitions do not add independent moduli.

| Digits | Cold master → policy median (s) | Warm master → policy median (s) | Completion master → policy |
| --- | ---: | ---: | ---: |
| 60 | 0.3181 → 0.4508 | 0.0662 → 0.0244 | 7/12 → 8/12 |
| 80 | ≥16 → 0.7332 | ≥8 → 0.1480 | 4/12 → 7/12 |
| 100 | 0.5138 → 0.6163 | 0.2144 → 0.0738 | 7/12 → 7/12 |

Equal-weight primary completion rises from 18/36 to 22/36, a paired difference
of +11.1 percentage points (95% modulus-bootstrap interval +2.8 to +22.2).
Finite-horizon mean latency, charging each incomplete call its full horizon,
is 8.161 → 6.524 s cold, ratio 0.799 [0.617, 0.957], and 4.046 → 3.159 s warm,
ratio 0.781 [0.591, 0.944]. These are completion-sensitive restricted means,
not raw elapsed time summed across calls or a universal speedup multiple.
Raw primary cold cell wall is 528.0 s for master versus 560.9 s for the policy.
Overall median point estimates are 0.837 → 0.621 s cold and 0.505 → 0.086 s
warm, but their bootstrap intervals are unbounded with censoring. Cold medians
regress at 60 and 100 digits. Every primary p90 remains beyond 16/8 s; N=12 per
band cannot establish a precise tail. No universal median/p90 gain is claimed.

The separate certified ECM-enriched panel completes 11/12 versus master's 4/12:
4/4 versus 0/4 at 60, 3/4 versus 2/4 at 80, and 4/4 versus 2/4 at 100 digits.
It contains direct smaller factors of 15/18 digits and recursive cofactor factors
of 17/20 digits. These conditioned inputs do not replace the uniform population.
Its finite-horizon ratios are 0.197 [0.060, 0.443] cold and 0.168 [0.028, 0.428]
warm. Small per-band cohorts and the 80-digit median loss remain visible.
Auxiliary 30/40/50/70 uniform, prime and power cases all complete; their single
cold sample per case is exploratory and shows roughly 12–50 ms extra CLI cost.

Native receipts show workers engaged on 29/36 uniform moduli in both endpoints
(261/324 timings). Most use ten workers; one smaller-cofactor case uses eight
cold or fourteen warm. Eighteen warm rows lose coarse stage attribution when
stock SIQS checkpoint construction refuses, but their native receipts explicitly
show engagement. All refusals are retained: 26 cold/27 warm stock rows and 18
warm policy rows hit `full SIQS checkpoint exceeds checkpoint_bytes`. This is
the preserved 1 MiB fallback checkpoint limit, not host/worker RAM exhaustion.
No result, arithmetic, worker, watchdog or owned-process cleanup failure occurs.

Primary cold observed aggregate CPU is 511.0 → 2,235.1 s (4.37×); conservative
CPU charges are 1,159.0 → 16,898.7 s. Warm whole-context CPU is 864.5 → 3,128.1 s,
including variable validated warmup work, so it is not an equal-work efficiency
comparison. Peak declared portfolio ownership is 2.264 GiB under an 8 GiB grant,
plus a separate 256 MiB controller. One 81-digit diagnostic observes 827.4 MiB
simultaneous known-parent/worker RSS; it is not a whole-campaign peak or an RSS
theorem. Native ten-worker cold readiness is approximately 0.18–0.20 s in the
clean fixed-work screen; component close is about 5 ms. CLI import/JIT,
metadata, cancellation and selected-wrapper close remain in whole-call costs;
complete attribution is unavailable. Last-ECM selection decision medians are
0.744 ms cold and 0.153 ms warm, excluding separately charged lazy profile setup.

A separately frozen hard pilot compares identical existing 415-curve plans under
serial equivalent-manifest M0 and forced P10. Both complete an 80-digit input
with a 22-digit smaller factor (30.207 → 6.246 s) and a 100-digit input with a
25-digit factor (12.105 → 2.397 s). Stock master exhausts without completion.
These are one timing per input/arm: useful hard-case feasibility, not confirmed
fivefold speedups or coverage of 30–35-digit factors. Balanced 60/70-digit probes
remain incomplete in both arms; the protected guardrail is pending.

Calibration fits only a new 81-digit anchor; 55/75/90-digit model holdouts
predict serial body cost within 4–17%. The selected profile
`b12_f4_targeted_selected_v1.json` is committed before the fresh corpus and keeps
all earlier 33 nominees unchanged. Committed-only `9b7eaeb` passes 1,311 PyPy
3.11 tests (9 optional skips), lint and 263 benchmark imports: 74.135 wall /
88.670 aggregate CPU seconds. Later reporting changes are documentation only.

Measurement cells consume 4,362.476 wall / 10,259.762 observed CPU seconds;
conservative measurement CPU charges are 40,536.575 s. Final booking, including
preparation, QA and all analysis attempts, is 4,862.476 wall / 41,616.575 charged
CPU seconds within the frozen 9,900 / 104,000 ceiling. A preparation path error
and a resource-only auxiliary-grouping correction stay retained, without timing
reruns or primary-inference changes. Detailed report, tables, exact receipts,
ledgers and remaining limits: `v2/audit/b12_f4/targeted_policy_v2/REPORT.md`,
`TABLES.md`, `resources-r2.json` and `HANDOFF.md`. Computation is finished and
its lock is released. Keep this scoped policy opt-in; no defaults, merge, push,
B12/F4 closure or E1 campaign follows.

## B12/F4 cofactor and serial integration (5 November 2026)

The v2 selection adapter fills bounded intermediate-size cost estimates for the
same mathematical plan and active PRAC/ladder path, without extrapolation. It
retains pool-specific crossover estimates and publishes model/anchor provenance.
Portfolio declines now use incumbent serial curves, programs and RNG consumption;
serial resume stays on that branch. A declined call does not pin the context to
one worker. Later worker refusal cannot silently switch to a serial search.

`b12_f4_selection_v2.json` is a new source-pinned training input. It preserves all
33 literal cost/settings anchors from the immutable v1 catalogue. This is an
implementation change. Committed-only `4a2f051` passes 1,308 PyPy tests (9 optional
skips), full lint, 262 benchmark imports and v2 source-pin admission. Final QA
cost is 76.231 wall / 91.446 aggregate CPU seconds. All seven QA attempts cost
86.549 wall / 103.223 CPU seconds; failed attempts and full loans remain retained.
Booking is 645 wall / 1,190 CPU seconds under a separately recorded QA-only
675/1,200 ceiling; the initial 600-wall ceiling was revised after a strict test
style failure, without changing a factoring timeout or resetting any charge.
At that QA checkpoint, new complete-cost performance and fresh confirmation
were NOT RUN; the subsequent targeted comparison above supersedes that pending
status. The protected balanced guardrail remains pending. Tables below retain
earlier source `538462a`; they are not measurements of the changed adapter. Detailed local decision/QA ledger:
`v2/audit/b12_f4/selection_integration_v2/`.

## B12/F4 actual-master complete-cost comparison (5 November 2026)

The completed comparison uses actual committed master `0efaba1` and candidate
runtime/benchmark source `538462a`; its 99 factorer runtime files remain those
of `fc6fea3`. The control resolves stock numerical ECM, SIQS fallback and 1 MiB
QS checkpoint settings. Candidate arms replace only their declared ECM options
and use the frozen source-checked selection catalogue. Both arms receive the
same explicit machine-wide time/CPU/work/memory ceilings. This supersedes the
earlier R64 result for claims about stock settings; historical receipts remain.

All 4,384 process cells and 6,568 timed calls pass reconstruction, source/request
hash and owned-process cleanup checks. There are nine fresh cold CLI timings per
ordinary modulus/arm; warm execution uses three independent homogeneous context
lifetimes, each with at least three validated warmup seconds and three timings.
Cold latency includes interpreter/import/spawn, result construction and shutdown;
warm call latency is secondary, with preparation/warmup/close separately charged.
The cold factoring deadline starts at CLI entry (8 s), with a 16 s whole-call
censor/cleanup horizon; warm calls have 8 s and a 60 s whole-pool guard. Refused,
failed and incomplete outcomes remain in denominators and censored quantiles.

The unconditioned uniform panel has 12 independent moduli at each primary size
60/80/100, and four at auxiliary sizes 30/40/50/70. Completion counts below agree
across cold/warm endpoints. Medians include noncompletion; ≥16/≥8 are unidentified
cold/warm medians within the respective horizon. Repetitions do not add inputs.

| Digits | Cold master → policy (s) | Warm master → policy (s) | Completion master → policy |
| --- | ---: | ---: | ---: |
| 30 | 0.1611 → 0.1773 | 0.0004 → 0.0004 | 4/4→4/4 |
| 40 | 0.1731 → 0.1799 | 0.0012 → 0.0010 | 4/4→4/4 |
| 50 | 0.1862 → 0.1979 | 0.0052 → 0.0015 | 4/4→4/4 |
| 60 | 0.6348 → 0.9162 | 0.1449 → 0.2339 | 6/12→6/12 |
| 70 | ≥16 → ≥16 | ≥8 → ≥8 | 0/4→1/4 |
| 80 | 0.5589 → ≥16 | 0.1832 → ≥8 | 7/12→5/12 |
| 100 | 0.6112 → 0.4754 | 0.1193 → 0.1049 | 6/12→7/12 |

On the equal-weight primary population, the default-schedule policy completes
18/36 versus master's 19/36. Cold median is 0.916 versus 0.586 s; warm median is
0.256 versus 0.183 s. Its restricted-mean latency ratios are 1.059 cold
(95% modulus-cluster interval [0.889, 1.296]) and 1.058 warm [0.884, 1.301].
There is no broad improvement, and the 80-digit completion/latency loss matters.

A separately frozen supplementary panel applies the previously selected explicit
140-curve escalating schedule at all 36 primary uniform inputs. It was added
after some core outcomes were visible, without retuning its settings; it is a
supplementary comparison, not a pristine independent confirmation.

| Digits | Cold master → policy (s) | Warm master → policy (s) | Completion master → policy |
| --- | ---: | ---: | ---: |
| 60 | 0.6348 → 0.3555 | 0.1449 → 0.0463 | 6/12→9/12 |
| 80 | 0.5589 → 0.8683 | 0.1832 → 0.4477 | 7/12→8/12 |
| 100 | 0.6112 → 0.4344 | 0.1193 → 0.1341 | 6/12→7/12 |

Together, caller140 completes 24/36 versus 19/36. Cold median is 0.497 versus
0.586 s; warm median is 0.171 versus 0.183 s. Those point improvements are
uncertain: median-ratio intervals are [0, 3.315] cold and [0, 7.693] warm.
Finite-horizon mean latency is lower: 5.872 versus 7.720 s cold, ratio 0.761
[0.554, 0.946]; 2.996 versus 3.807 s warm, ratio 0.787 [0.586, 0.976]. The paired
completion difference is +5/36, interval [1/36, 9/36]. These are scoped,
censoring-aware comparisons, not an exact median speedup or a p90 claim.
Primary p90 remains beyond the 16/8 s horizons in both arms. The 80-digit
caller140 median regresses despite one additional completion.

The separate certified ECM-enriched panel (four independent inputs per size,
15/17/18/20-digit smaller factors) gives caller140 completion 4/4 versus 1/4 at
60, 4/4 versus 0/4 at 80, and 3/4 versus 0/4 at 100. Candidate cold medians are
1.004/0.808/1.321 s and warm medians 0.220/0.083/0.715 s. Control medians are
unidentified within these grants, so no exact speedup multiple is established.
All 33 recommended regimes were also compared on four other certified enriched
inputs per regime, including every loss. Larger schedules improve several
conditional 70/80/100-digit cells; they do not supply universal winners.

An integration limitation remains: exact-digit/options catalogue lookup often
misses the cofactor produced by preprocessing/recursion and falls back to SEARCHv1
serial. Caller140 engages on only 2/36 cold uniform moduli (18/324 timings),
including none at 100 digits; its warm panel has 9 engaged, 288 serial and 27
refusal rows without a decision receipt. The default panel has zero engaged
cold timings and nine warm. Thus quota/stream changes, serial choices and
parallel execution are bundled; these completion gains cannot be attributed to
workers alone. The opt-in serial SEARCHv1 stream differs from incumbent S0.

Matched primary cold observed aggregate CPU is 578.4 s for S0, 591.2 s for the
default-schedule policy and 912.5 s for caller140 (324 calls each); conservative
charged CPU is 1,226.4/1,239.2/2,532.1 s. Warm whole-context observed CPU is
941.2/1,000.5/1,272.4 s for 108 contexts per arm, including variable validated
warmup work, so it is not equal-work CPU efficiency. All measurement cells total
15,765.3 wall, 33,369.9 observed CPU and 112,869.3 conservatively charged CPU
seconds. Peak declared owned memory is 2.819 GiB. Parent/one-child high-water
marks (296/89.8 MiB) are not simultaneous aggregate RSS. Earlier separate
14–16-worker probes observed about 1.19–1.50 GiB parent-plus-worker RSS. Full
startup/shutdown is in endpoint/cell wall time; selected-wrapper close attribution
is missing, and native counters alone cannot establish total cancellation cost.

One cumulative supplementary reservation refused before dispatch; all 418
acknowledged cells stayed charged. A prospectively committed resource-only
revision raised that lane from 2,000 to 3,000 cumulative wall seconds within the
unchanged 18,000-wall/480,000-CPU campaign ceiling. It completed the remaining
14 cells without reruns or treatment changes. Stock checkpoint refusals remain
censored outcomes; no R64 substitution or successful-only analysis was used.
The 60/70 balanced probes remain incomplete: the protected guardrail is pending.
No default change, global optimum, B12/F4 closure or E1 campaign follows.

Final committed-only report/input checkout `20e6681` passes 1,287 PyPy tests
(9 optional skips), full lint and 262 benchmark imports: 75.649 wall / 90.367 CPU
seconds, with the full 90/220-second reservation retained. Final campaign booking
is 16,345.315 wall / 114,769.283 charged CPU seconds within 18,000 / 480,000. The
shared computation lock is released. Detailed all-regime tables, corpus proofs, receipts, uncertainty and
resource ledger are local under `v2/audit/b12_f4/master_comparison_v1/REPORT.md`,
`ALL_REGIMES.md`, `summary.json`, `cost-summary.json` and `HANDOFF.md`.

## B12/F4 configuration selection and held-out completion (4 November 2026)

Runtime `fc6fea3` includes committed production fallback `01d00f2`. It passes
1,270 PyPy tests (9 optional skips), lint and 261 benchmark imports from a
committed-only checkout. Subsequent benchmark analysis/input changes pass their
focused checks; final full committed-checkout QA is queued. Exact arithmetic,
SEARCHv1 identities, parent leases and serial defaults remain unchanged.

A finite campaign screens 0/1/2/4/6/8/10/12/14/16 workers and bounded reuse,
polling, packet, stage and budget options across 33 explicit size/schedule
regimes at 30/40/50/60/70/80/100 digits. Repeated finalists comprise 1,188
invocations; a targeted decoded-cache ablation adds 108, and missing-state cost
calibration adds 95. Cold timings use fresh interpreters/pools; warm timings use
three independent pool lifetimes with validated warmup and three samples each.
Timing-block labels do not establish temporal pairs: uncertainty resamples
independent processes/pool clusters. These are conditional work measurements,
with near ties, rather than a proof of a global optimum.

Cold cheap calls stay serial under the selected policy. Heavier cold nominees
usually use 4–12 workers; many retained-pool nominees use 12–16. Exactly 140
escalating curves at 60/80/100 select ten workers in both intents. For example,
80/100-digit caller140 fixed-work cold medians are 1.790/1.961 seconds versus
5.985/7.083 serial; warm medians are 1.120/1.382 versus 5.501/6.538. Mathematical
options and curves match within these work comparisons. Counts above ten
oversubscribe the M4; worker IDs imply no physical core class. Dropping the
near-tied 32 MiB stage-two index cache for the 80-digit deep warm nominee lowers
retained state; it does not establish that indexing is generally harmful.

Before fresh generation, the source-pinned catalogue, engagement rule, seeds,
exclusions and 12-modulus scope were frozen. Expected remaining serial ECM work
must exceed fitted cold/started/warm thresholds and a dispatch-wave floor;
cold intent has a one-second minimum. Retained intent assumes 64 compatible
ECM-reaching calls while paying actual first-call startup. Unknown regimes stay
SEARCHv1 serial, distinct from incumbent S0. Full configuration snapshots and the
frozen catalogue are versioned loader inputs.

All 448 fresh calls return checked results with source/seed/request hashes and
owned-group exit proofs. The primary selected scope has 12 independent moduli,
60/80/100 digits with 15/17/18/20-digit smaller factors, and nine fresh cold CLI
timings per modulus/arm. It uses explicit caller140 and matched **64 MiB QS
checkpoint funding**, labeled S0[R64]/POLICY[R64]. A prior unchanged stock
1 MiB QS checkpoint serialization failure remains charged and visible. The
larger grant changes neither numerical fallback settings nor the codec, and
these results do not describe stock resource defaults.

| Cold CLI endpoint | S0[R64] | POLICY[R64] |
| --- | ---: | ---: |
| Complete independent moduli | 10/12 | 11/12 |
| Median latency | 2.920 s | 0.937 s |
| Mean latency restricted at 20 s, preserving noncompletion | 5.343 s | 2.496 s |

The median ratio is 0.321 with modulus-cluster 95% interval **[0.179, 1.110]**:
the 3.12× point improvement does not establish a general median gain. The
prespecified finite-horizon mean ratio is 0.467 [0.140, 0.867]; the completion
difference is +1/12 [0, 3/12]. Four moduli per band give candidate/control
medians 0.688/0.848 seconds at 60, **1.272/1.048 at 80**, and 0.672/5.161 at 100.
The 80-digit regression remains part of the result. The 100-digit subgroup
cannot be selected retrospectively as a newly confirmed scope. Twelve moduli
support only descriptive, uncertain p90 reporting; repeated timings are not
independent inputs. The extra algorithm seed is exploratory and inconclusive.

The same-manifest M0 comparison uses only three timings per modulus and remains
diagnostic. A 52-input unconditioned uniform panel and 28 other enriched inputs
have one timing each: exploratory completion is 35/52 versus 31/52 and 15/28
versus 12/28 respectively. Uniform bands remain separate, with equal-weight
60/80/100 summaries; the pooled auxiliary-size panel is not portfolio acceptance.

Across the same 200 primary/exploratory calls per arm, observed aggregate CPU
is 896.52 seconds for POLICY versus 465.57 for S0. Conservative charges are
7,957.39/865.57 seconds, including retained startup/helper/shutdown allowances;
charges are not measured CPU consumption. Four separately priced RSS probes on
14–16-worker warm configurations observe simultaneous parent-plus-worker peaks
of 1.19–1.50 GiB, versus 2.24–2.83 GiB owned reservations. These omit separately
reserved helpers/controller; sampled RSS and payload bounds are not an exact
whole-process RSS theorem. Instrumented timings do not rank candidates.

Both balanced 60/70-digit pilots remain unresolved: 60 reaches the common
12-second body limit in QS, while 70 exhausts its numerical schedule without
a QS fallback. Both policy calls stay serial. This cannot pass the balanced
completion guardrail. No default promotion, B12/F4 closure, broad portfolio
claim, merge or E1 campaign follows. The current campaign books 14,499.59 wall
and 165,825.32 aggregate CPU seconds under finite 18,000/216,000 ceilings;
bookings retain failures and unused reservations rather than claiming actual
runtime. Earlier phases have separate preserved ledgers. The computation lock
is released; final tooling QA is queued for a later window. Detailed research,
all 33 regime choices/near ties, receipts, budgets and handoff remain local at
`v2/audit/b12_f4/regime_selection_v1/`.

## B4a optional ECM NEON screen (4 November 2026)

An isolated task-branch screen on committed source `c485f2b` compares the
200/266/333-bit two-curve NEON prototype against the B4a scalar C/GMP operation
pattern. This is a standalone arithmetic/hybrid comparison, with no executor
integration or whole-factor performance claim. Exact targeted checks (13 tests)
and full lint pass before timing; the full integrated executor suite remains
future Stage Q.

Nine interleaved batches per arm follow at least three validated PyPy-driver
warmup seconds per arm. Each arithmetic arm computes two independent results
per pair. The complete hybrid includes packing, conversion, normalization and
ordinary GMP reduction; the scalar baseline uses reusable mpz objects.
Times below are median nanoseconds per result; spread and paired uncertainty
are retained with all raw observations.

| Bits | Operation | GMP mpn kernel | NEON kernel | B4a scalar complete | NEON hybrid complete | Hybrid / scalar |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 200 | multiply | 8.51 | 13.04 | 57.68 | 155.78 | 2.70x |
| 200 | square | 7.15 | 12.97 | 56.37 | 128.09 | 2.27x |
| 266 | multiply | 9.65 | 27.70 | 74.05 | 217.14 | 2.93x |
| 266 | square | 8.35 | 28.39 | 74.31 | 191.30 | 2.57x |
| 333 | multiply | 13.50 | 41.36 | 86.68 | 272.54 | 3.14x |
| 333 | square | 11.75 | 41.54 | 85.24 | 231.64 | 2.72x |

NEON lowers the same-layout custom scalar kernel cost by about 5–30%, but its
arithmetic-only cost is 1.53–3.54x GMP's. The complete hybrid costs 2.27–3.14x
the B4a scalar GMP path; every paired 95% interval is above 2.24x. The same
hybrid with scalar arithmetic is also slower than GMP. The layout-only diagnostic
already costs 2.01–2.48x the complete GMP baseline; it is not an exactly
subtractable packing-cost estimate. No measured width/operation advances.

All 378 measured batches and 42 warmup cases validate. The supported interactive
QoS request and class readback succeed throughout; P/E placement remains
unobserved. The arithmetic process has one observed thread. The complete
execution, including failed setup charges, fresh admission, warmup and cleanup,
uses 153.81 wall / 153.60 aggregate CPU seconds inside one 180/360 reservation.
A launcher failure and a pre-timing lint failure remain retained; the corrected
source is frozen before the first timed batch. The shared lock is released and
all owned groups are empty.

**Decision:** close this NEON hybrid prototype without integration and park ECM
SIMD for now. Arithmetic alone also loses to GMP mpn in every case. Preserve
scalar C/GMP and native-thread evaluation; NEON effort belongs to B5a QS scans
and root updates. No persistent SIMD or vector-reduction follow-up is selected. This result concerns one fixed prototype,
one modulus at each width and a repeated 64-pair panel; it does not rule out all
SIMD designs or establish an ECM/portfolio speedup. No excluded reduction work
was added. The timed reusable child command was `pypy3 -B -m
v2.benchmarks.ecm.b4a.neon_screen <frozen-request.json>`, under the shared-lock
owner and exact source/admission checks. Detailed provenance, raw batches and
median/min/max/MAD are local in
`v2/benchmarks/results/b4a-neon-direct-v4/`, `b4a-neon-direct-v5/` and
`v2/audit/b4a/NEON_DIRECT_RESULT_v5.md`. The issued 180/360 charge carries forward
inside Stage A; it does not authorize another screen or restore removed cells.

## B12/F4 512-curve cache amortization (4 November 2026)

A resource-valid follow-up uses the unchanged committed runtime `b62ac7a` and
prior optimized F4 control `344f8f1`, with 5 MiB checkpoint ownership in every
arm. Pure checks in both sources confirm spawn and the 4,423,680-byte checkpoint
bound, including simultaneous buffers. Full committed QA remains 1,046 tests
(9 optional skips) and lint; no arithmetic/executor/default changes accompany
this measurement phase.

One exposed 80-digit modulus with a 20-digit smaller prime uses 512 identical
curves at `(2000,200000)`, seed 7919 and eight spawn workers. N0 is the prior F4
component control; K0 is current options-off; T adds tail-aware packet2; MT adds
2 MiB index preparation to T. N0 is not production S0. Every call checks all
512 curve identities/results. Two declared curves return proper divisors; this
fixed-work search continues after factor discovery.

Five retained-pool blocks include a repeated N0 drift anchor. Each validates
at least three warmup seconds before nine samples. The primary component CLI
comparison has nine interleaved fresh-process samples per arm, including all
startup/JIT/preparation, validation and shutdown costs. A blocking wait replaces
the earlier 50 ms controller polling grid.

| Arm | Warm median | Fresh component CLI median | Mean observed cold CPU |
| --- | ---: | ---: | ---: |
| N0 | 1.48508 s | 2.40574 s | 16.706 s |
| K0 | 1.55182 s | 2.48399 s | 16.945 s |
| T | 1.52758 s | 2.33625 s | 16.761 s |
| MT | 1.43326 s | 2.35565 s | 16.628 s |

Index preparation lowers warm time 6.2% versus T and 7.6% versus K0, with zero
measured index rebuilding after warmup. The warm gain versus N0 is only 3.5%,
while the end anchor drifts +3.3%; source/JIT/block effects remain visible.

Cold MT/K0 has matched timing-block ratio **0.96070**, conditional 95% interval
**[0.93870, 0.98646]**. MT/T is 0.98691 [0.95413, 1.01096]; MT/N0 is 0.98582
[0.94927, 1.01978]. The latter two include parity. Thus the new options-off
comparison supports a scoped cold improvement, but improvement over the actual
prior F4 incumbent remains inconclusive. K0's slower control must not manufacture
an incumbent gain. One exposed modulus supplies no independent-input, population
p90, first-factor or complete-factor claim, and the count is not a universal optimum.

Owned reservations are 1.799–1.818 GB within the 4 GiB executor ceiling, plus
128 MiB controller. Separate cold parent/worker high-water observations are
about 84–86 MB and 638–649 MB summed worker HWMs, not simultaneous aggregate RSS.
Worker readiness is about 0.17 s; whole interpreter/JIT costs remain in the CLI
endpoint. Normal close is about 4 ms; early-factor cancellation is unmeasured.

All 45 invocations return matching arithmetic results. One feasibility recorder
breaks on a transient group-proof permission error; an own-PGID-only late check
proves exit. Its full 20-wall/160-CPU grant remains charged and its failed timing
is excluded. The revised bounded proof passes normal, deadline and deterministic
transient-error checks; only unissued feasibility cells continue. All groups
exit and the lock is released. All earlier refused/failure receipts stay intact.

New-phase booking is 269.18 wall / 3,425.99 aggregate CPU seconds within 600 / 4,800;
observed runtime is 181.24 wall / 1,327.87 CPU seconds, with helper CPU partly
unobserved and conservatively reserved. Prior ledgers remain unchanged. Evidence
is about 3.4 MB under 128 MiB. No default promotion, merge, B12/F4 closure or E1.
The next gate is a small root-lineage-aware first/complete-CLI feasibility and
observable serial/pool engagement calibration. Existing component factor hits
do not guarantee identical portfolio search or completion. Detailed current
report, freezes and handoff: `v2/audit/b12_f4/long_quota_v2/`.

## B12/F4 checked fast paths and complete-cost screen (4 November 2026)

Committed executor source `b62ac7a` passes 1,046 PyPy tests (9 optional skips)
and full lint in a committed-only checkout. Opt-in resource/checkpoint v6 adds
prospective checked work accounting, immutable stage-two index/group preparation,
context binding and tail-aware two-curve packets. Cached indices are read without
per-group tuple copies. Exact arithmetic, mathematical v1 streams, accepted PRAC
eligibility and global serial defaults remain unchanged. All new flags default off.

N0 is prior F4 component source `344f8f1` with previously selected X8 settings;
K0 is the new source with the new flags off. Neither is production S0. T uses
packet2 with singleton tails; M prepares bounded stage-two indices; B uses the
prospective budget. All comparisons here use eight spawn processes. The earlier
4–16-worker results remain separate; this phase does not establish a new count
optimum.

Nine warm calls per cell follow at least three validated warmup seconds. L uses
128 curves at `(2000,200000)`; H uses 32 at `(11000,1100000)`. L/H share one exposed
modulus per size, each with a 20-digit smaller prime. Only L60/L80 use accepted
PRAC; L100 and H retain the ladder.

| Case | N0 warm median | K0 warm median | T warm median |
| --- | ---: | ---: | ---: |
| L60 | 0.33935 s | 0.33745 s | 0.30594 s |
| H60 | 0.43721 s | 0.43203 s | 0.40565 s |
| L80 | 0.41476 s | 0.41555 s | 0.40790 s |
| H80 | 0.51893 s | 0.52522 s | 0.49291 s |
| L100 | 0.52538 s | 0.47147 s | 0.47406 s |
| H100 | 0.61679 s | 0.61982 s | 0.60268 s |

T's equal-weight geometric ratio is 0.93979 versus N0 and 0.95669 versus K0:
about 6.0% and 4.3% lower warm fixed-work time. B at L60 and M at L80 lower
new-source medians about 11.8% and 15.3%, respectively. Combining all options
adds little: 2.2% below N0 and 0.45% below K0; binding alone loses 2.1% versus K0.
L100's source/control difference must not be credited to the packet policy.
Later metadata/packet combination blocks are exploratory. Nine timing repeats
on three moduli do not establish independent-input improvement or population p90.

The primary endpoint uses 81 fresh CLI invocations, nine samples per arm/case,
including interpreter/imports, spawn/JIT, preparation, validation and shutdown:

| Case | N0 cold median | T cold median | Additional challenger |
| --- | ---: | ---: | ---: |
| L60 | 0.92732 s | 0.92407 s | M+T: 0.95633 s |
| L80 | 1.03327 s | 1.03378 s | M: 1.04356 s |
| H100 | 1.20523 s | 1.20822 s | M+T: 1.22050 s |

All T conditional paired timing-block intervals include parity. The controller's
50 ms exit polling also limits small differences. **No convincing new cold-CLI
gain is established.** Extra preparation loses on these short calls. Observed
cold CPU is roughly 5.6/6.2/7.6 seconds; conservative charges retain unpublished
startup/helper/shutdown CPU. Separate parent/worker high-water observations are
about 80 MB and 613–623 MB summed worker HWMs; these are not simultaneous aggregate
RSS. Owned reservations span 1.80–1.93 GB within the 4 GiB executor ceiling, plus
128 MiB controller ownership. Warm reuse eliminates measured index rebuilding.

An eight-call ECM-only first/complete pilot validates certified outputs and
unresolved reconstruction. Both arms complete the 10-/70-digit 80-digit fixture
in about 0.49 s. Both exhaust the exposed 18-/42-digit 60-digit search without a
split. These single observations establish no complete-factor gain; SIQS/SSS
are explicitly disabled, so this is not unchanged-production-fallback evidence.

All 161 runtime cells validate and drain. A separately frozen 512-curve probe is
refused before worker launch: its checkpoint needs 4,423,680 bytes against 4 MiB
funded. This preparation error retains its full 35-wall/240-CPU grant; five later
cells remain NOT RUN. A future resource-valid freeze needs at least 5 MiB and
must reprice simultaneous checkpoint ownership before a new finite allocation.
The earlier failed focused schema check also stays retained/full charged.

New-phase maximum booking is 1,075.20 wall / 11,635.99 CPU seconds within the
1,800 / 12,000 envelope, separately from all previous phases. Observed QA/runtime
CPU lower bounds are about 166/3,861 seconds; helper publication remains incomplete.
No calibrated engagement rule, default adoption, merge, B12/F4 closure or E1.
Larger-quota amortization, matched production complete CLI, balanced 60/70 controls,
uniform random panels and fresh independent-input confirmation remain pending.
Detailed freezes, receipts, report and handoff: `v2/audit/b12_f4/headroom_impl_v2/`.

## B12/F4 complete capture and current-source headroom audit (4 November 2026)

The initial 62 CPU profiles and 83 heap dumps all had prior parsed summaries;
this audit reconciles their full histogram tails and adds 11 targeted current-
source diagnostic cells. All 189 retained raw captures (100 CPU / 89 heap) and
100 JIT-summary logs are now accounted for. No raw evidence or historical freeze
was overwritten. New cells validate identical declared curve results and drain
all their owned groups. Full capture coverage does not establish exhausted
headroom or an optimal configuration for every input.

Current-source CPU scopes cover L/H at 60/80/100 digits; P8 supplies four cases
and equivalent-manifest M0 supplies L80/H60 arithmetic. PRAC remains limited to
its accepted bounds/modulus guard. Current `consume` logical scopes occupy
roughly 24–37% of arithmetic samples, predominantly compiled JIT scopes; that
is not a removable-overhead estimate. All current trace-too-long aborts belong
to parallel parents, with none observed in arithmetic workers. A blanket global
JIT-limit increase is therefore not supported as an arithmetic optimization.

Two current M0 heap lanes show about 1.4/2.1 MB released across close and
0.1/0.3 MB live stage-two deltas at L60/H80. M0 parents retain portfolio imports;
these are cache/arithmetic snapshots, not the slim worker's exact import heap.
The full type tail does not identify a dominant missed allocation. Allocation
churn, inlined operation costs and memory bandwidth remain unresolved.

A deterministic budget prototype comparison fails its unchanged-clone timing
control. Its synthetic ratios are inconclusive for production cost; no budget
implementation or global default was changed. The retained receipts include an
initial adapter error and all unfavorable/null-control results. Remaining F4
candidates include an exact-source checked-budget comparison, immutable
stage-two index/group preparation, context lookup reuse and packet2. These
remain separate from B3a chains, B4a native/SIMD and parked E5a serde work.

New diagnostics use three measured calls after validated warmup (one at the
serial arithmetic probes), so no new speedup/p90/whole-factor claim follows.
The earlier nine-sample cold reuse result remains separately scoped. Maximum
cumulative booking is 1,610.21 wall / 11,947.36 CPU seconds within the unchanged
1,800 / 12,000 envelope; prior QA/failure charges remain. Local detailed coverage,
full per-file hashes and next decisions: `v2/audit/b12_f4/capture_coverage_v1/`.
B12/F4 remain open; no merge, defaults or E1 campaign.

## B12/F4 bounded metadata and import reuse (4 November 2026)

Opt-in resource/checkpoint v5 adds bounded decoded reuse for streamed schedules,
compact packed backing, parent manifest reuse, lightweight worker imports and
the existing reduced stage-two point kernels. Mathematical v1 curves, exact
arithmetic, stage-one acceptance guards and serial defaults remain unchanged.
Full committed arithmetic source `f9473f0` passes 1,026 tests (9 optional skips)
and full lint. Final recorder source `9065fca` passes 12 targeted checks and full lint;
25 arithmetic/execution/portfolio files are byte-identical to the full-suite source. Earlier failed QA/recorder/allocation receipts stay
charged and retained.

Nine fresh CLI samples per arm use identical declared curves and include
imports, spawn/JIT, preparation, validation and shutdown. B8 uses previous/off
settings on the same source; X8 combines slim imports, decoded 2 MiB L / 8 MiB H,
manifest 1 MiB, reduced point kernels and poll 64. M0 uses the same optimized
settings serially, a distinct equivalent-manifest control rather than incumbent
S0's legacy RNG stream.

| Case | Optimized M0 | B8 | X8 |
| --- | ---: | ---: | ---: |
|L60|1.881 s|1.130 s|0.924 s|
|L80|2.201 s|1.205 s|0.975 s|
|H100|3.118 s|1.451 s|1.168 s|
|C80|0.369 s|—|0.468 s|

X8 reduces the substantial fixed-curve CLI medians by 18–20% versus B8, using
about 2.4–2.9 times observed CPU versus optimized M0. Cheap C80 remains faster
serial. These are enriched, exposed fixtures with 20-digit smaller primes
(10 digits at C80), not uniformly sampled random integers. Only three independent
substantial moduli are covered; repeated timings are not independent inputs.
Conditional timing-block intervals support the scoped comparison, not population
p90, first-factor or complete-factorization gains.

At deeper `(50000,5000000)` bounds, one-curve common-seed warm replays improve
16–17% with compact metadata backing. Normal-bound segment/GCD changes are mostly
small; larger segments add little after backing exists. Packets and stage
splitting do not help the selected ablations. Optimized warm count candidates
still vary 10–16; close rankings and block variation remain unresolved. A 2/4/8
MiB nursery bracket yields no clear wall-time gain despite lower GC cost with
8 MiB; observed parent-plus-worker RSS is 1.26/1.55 GB in the 2/8 MiB counter
lanes, excluding controller/helper.

Eligibility clarification: PRAC requires both the accepted B1 schedule and
`10**39 <= n < 10**80`. L60/L80 use it; L100 uses the ladder. Residual profiles
put stage one near 43% and stage two near 55% of counter-phase CPU. Logical JIT
scope samples do not establish how much work-accounting cost is removable.
Warm prime-power recomputation is eliminated; scalar products and remaining
parent planning are small. Global serialization remains E5a.

The finite phase records 214 validated runtime cells and three fully charged
recorder/allocation failures; corrected designs use new identities. Including
retained QA/analysis maxima, booking is 1,310.21 wall / 11,147.36 aggregate CPU
seconds within 1,800 / 12,000; original QA and earlier phase ledgers are unchanged.
No calibrated engagement rule, defaults, merge, B12/F4 closure or E1 campaign.
Independent-input first-factor/complete-CLI comparisons and balanced guardrails
remain NOT RUN. Local report/review/handoff: `v2/audit/b12_f4/headroom_opt_v1/`.

## B12/F4 wider-worker CPU and heap screen (4 November 2026)

Runtime source `a32b9f0` uses explicit spawn processes and unchanged exact ECM.
The bounded screen covers 4/6/8/10/12/14/16 workers at 60/80/100 digits, with
20-digit smaller primes. L uses 128 curves at `(2000,200000)` and retains PRAC within the existing
40–80-digit modulus guard; L100 uses the ladder. H uses 32 curves at `(11000,1100000)` and the existing ladder. L/H share a
modulus at each size: three exposed substantial moduli, not six independent
inputs. All candidate arms preserve identical curves and results.

Cold component CLI medians below use nine fresh interpreters per arm, including
startup, factoring the declared curve set, validation and draining. M0 is the
serial equivalent-manifest arm, distinct from incumbent S0's RNG stream.

| Digits | L: M0 / P8 | H: M0 / P8 |
| --- | ---: | ---: |
| 60 | 2.138 / 1.284 s | 2.800 / 1.437 s |
| 80 | 2.549 / 1.279 s | 3.340 / 1.533 s |
| 100 | 3.025 / 1.364 s | 3.839 / 1.625 s |

P6 marginally wins L60's median, with unresolved P6/P8 timing uncertainty.
Other close count comparisons mostly remain unresolved; P8 is the leading cold
candidate, with roughly 2.3–3.1 times observed CPU versus M0. Cheap eight-curve
controls remain faster serial from a fresh CLI. Warm discovery winners vary
10–16 by size/bounds; close rankings and between-block variation prevent a
global optimum claim. H100's separate clean recheck favors P10 over P16
(0.650 versus 0.694 s mean), paying 5.26 versus 6.16 worker CPU seconds/call.

At H100, heap-observed P10/P16 parent-plus-worker RSS peaks are 0.95/1.46 GB,
excluding
controller and spawn helper. Stage two uses about 62% of measured compute CPU;
parent orchestration is about 0.5% of aggregate CPU samples. Heap-lane GC is
about 2.9%/5.1%, with roughly 26 MB live GC-managed heaps per worker. Capacity
pressure and parent JSON are not the observed dominant warm bottlenecks.
CPU/heap observation costs were measured separately; instrumented timings do
not rank candidates. JIT inlining limits operation-level attribution.

All 288 timing/diagnostic cells validate and leave no owned groups. Observed
cell totals: 942.59 wall / 5,362.38 aggregate CPU seconds; conservative cell CPU
charges 15,029.45 seconds. Observed CPU is a lower bound; unobserved helper
and teardown allowances remain charged. The separately funded ceiling is 3,600 wall / 33,000
CPU seconds with 2 GiB evidence, including previous profiles. Failed QA and a
wrong-ref validation attempt remain recorded and excluded from timing evidence.
Exact runtime-source full QA passes 1,004 tests (9 optional skips); later
analyser/adversarial tests and full lint pass in committed-only checkouts.

The opt-in contract now permits funded counts through 16 and versions resource
checkpoints as v3, repairing durable position-key hashing and parent CPU room.
Mathematical v1 identities and serial defaults remain unchanged. First-factor,
complete-portfolio, balanced-tail and fresh independent-input confirmation are
NOT RUN. No calibrated engagement policy or default adoption follows. Detailed
local report, all count tables and handoff: `v2/audit/b12_f4/counts16_v1/REPORT.md`;
preceding CPU/heap phase: `v2/audit/b12_f4/profiles-v1/REPORT.md`.
B12/F4 and E1 retain their open/deferred status.

## B12/F4 larger-work headroom screen (4 November 2026)

Runtime candidate `8a2bff7` and current incumbent `a2af71b` were pinned in
separate committed checkouts. These are exposed/enriched exploratory inputs,
with one observation per cell, explicit spawn and identical candidate manifests.
All 18 revised cells completed, including fresh CLI startup/output validation
and separate retained contexts with at least three validated warmup seconds.

| Input / fixed work | Cold M0 serial | Cold P4 | Warm M0 | Warm P4 |
| --- | ---: | ---: | ---: | ---: |
| 60 digits, smaller factor 18 digits; 128 curves, B1=2,000/B2=200,000 | 1.910 s | 1.106 s | 1.588 s | 0.508 s |
| 80 digits, smaller factor 20 digits; 32 curves, B1=11,000/B2=1,100,000 | 3.123 s | 1.414 s | 2.701 s | 0.811 s |

Cold incumbent S0 observations were 1.896/3.011 s, with different curve streams.
M0/S1/P2/P4 preserve all curve identities, splits, phases and chain counts.
The 60-digit manifest found a divisor on one curve; the 80-digit manifest found
none. Fixed-work differences do not establish first-factor or complete-factor latency.
Full-tier PRAC remains eligible at B1=2,000; every deeper-bound arm uses the
existing ladder path. The missing cheap warm M0 observation was 0.0591 s.

P4 cold observed CPU was 2.04/1.62 times M0. Warm child CPU counters indicate
about 3.9 active CPU equivalents; parent CPU was small. Helper CPU remains
incompletely observed and conservatively charged. Largest summed worker HWM
was 344 MB and parent HWM 89 MB, not simultaneous aggregate RSS. These results
justify a bounded first-factor/complete-call follow-up, without selecting a
production threshold or proving median/p90 or portfolio gains. Profiling and
heap dumps were not needed for this headroom decision and were not run.

Two initial refusals remain recorded: insufficient checkpoint ownership at
128 curves, then CPU leases filling the envelope without parent headroom.
The revised settings fund a 2 MiB checkpoint and cap individual curves at two
CPU seconds. These are scoped diagnostic settings, not new defaults. All
revisions and charges remain within 600 wall/2,400 aggregate CPU seconds.
Local freezes, detailed costs and limitations: `v2/audit/b12_f4/HEADROOM_REPORT.md`.
B12/F4 remain open; no merge, default adoption or E1 campaign accompanies this.

## B12/F4 runtime QA and initial process screen (3 November 2026)

Runtime source `8a2bff7` passes 987 tests (9 optional skips), full lint and
committed-only validation. The exposed 60/80-digit, ten-digit-smaller-factor
screen uses eight curves at `(2000,147396)`. All cells complete; the 60-digit M0/S1/P2/P4 arms
retain identical curves/results and full-tier PRAC/program eligibility.

One corrected cold CLI observation at 60 digits: S0 0.294 s, equivalent-manifest
M0 0.298 s, S1 0.507 s, P2 0.456 s, P4 0.457 s. S0 uses different serial seeds.
Separate warmed library calls were 0.0606/0.0374/0.0248 s for S1/P2/P4 after
validated retained-context warmup. Pure warm dispatch overhead and warm M0
remain unmeasured. This short prefix does not justify cold worker engagement;
warm scaling warrants targeted calibration, without adopting a count/threshold.
These single observations establish no speedup, complete-factorization benefit,
median/p90 or balanced-tail acceptance. Production defaults remain unchanged.

The first cold endpoint omitted external decoding/validation. Its freeze and
charges remain; a tested correction and separate five-arm cold freeze include
those costs. Earlier QA fixture/pin failures are retained. Historical A7 arms
remain intact through new chained source manifests. Local evidence and next
steps: `v2/audit/b12_f4/RUNTIME_REPORT.md` and `RUNTIME_HANDOFF.md`. No B–E or E1
campaign, wider-worker run, merge or push accompanies this screen.


These are scoped historical observations, not runtime guarantees or a list of
new experiments. [STATUS](../STATUS.md) records current automatic routing and
its evidence limits. Use the [runner guide](README.md) for reproduction and
[pinned history](https://github.com/nishanth17/factor/blob/23458a52e409add326c9fd63cf1f322c6e605569/v2/history/README.md) for frozen source/accounting detail.
Numbers from separate comparisons are not additive portfolio gains.

## Collection and larger-band decisions

### C9a preparation

The bounded 4 November continuation has three separate matched observations:

| Comparison | Previous/control seconds | New/C9a seconds | Timing screens |
| --- | ---: | ---: | --- |
| Same-C9a full60, root transfer (`891eda5` / `ebb35fa`) | 168.974 | 157.717 | false / true |
| Same-C9a full60, hit words (`ebb35fa` / `c8168dc`) | 159.519 | 132.247 | false / false |
| Full70 policies, shared optimized `891eda5` | 2742.095 | 1842.083 | true / false |

Both same-C9a full60 pairs retain 764,077,765 positions, 4,977 rows, 5,830
polynomials and exact factors; additional helper construction/read work stays
charged. The final hit pair has 17.1% lower raw time and 1.5% higher peak RSS
(347,127,808/352,403,456 bytes). Nine warmed 2,048-block collector samples have
12.8%/17.4% lower median cost at 60/70 digits, favorable 9/9 at both sizes,
with identical stores/progress and explained extra work. This is component
evidence; no full70 word-helper result is available.

The separate extended full70 freeze grants 9,000 production seconds per arm,
4 GiB owned storage and 5 GiB process RSS. Both complete with proven factors.
C9a uses 34.3% fewer positions and 10.1% lower peak RSS, while its reserved
workspace is higher. The policy comparison uses the optimized shared runtime,
not a fresh master call. Earlier 900s outcomes and all charges remain preserved.
Each size has one exposed modulus/seed; repeated component samples are not
independent inputs. Historical timing flags are preserved, but the uncalibrated
15% heuristic is no longer a veto in new analyses: warnings accompany retained
validated observations. Independent-input variability and fresh confirmation
remain unmeasured. Paired gains are not multiplied into a population speedup.
Final committed-only
checks pass 1,113 tests (9 skipped), lint and 243 benchmark imports.

One calibrated whole-factor sample on `ebb35fa` attributes substantial cost
to marking, queue construction and GC (37.102s, 23.4% of traced wall). Its
complete mature heap census describes shallow categories, not retained
dominators or allocation rates. Diagnostic timing is separate from clean
evidence. Local detail: `v2/audit/c9a/optimization-83-89.md` and
`verification-89.json`; generated data: `results/c9a/hit-words-89/`, with
earlier worktree locations recorded in the local report. The bounded phase
stops here. The delivered C9a stream is integrated and closed by explicit
direction on 4 November; failed timing/fresh-confirmation gates remain unmet.
C9b owns subsequent validation and headroom analysis. Existing C9a policy
classes remain opt-in.

The final shared-source flat-queue pair on `180576c` factors the same exposed
60-digit input in 268.8/230.4s for incumbent/C9a: 14.3% lower raw candidate time.
Collection is 215.3/202.8s, filtering 9.07/0.90s and preparation 16.49/0.67s.
Peak process RSS is 289.0/331.1MB; accounted workspace is 615.0/567.7MB. Both use
the same 900s production allowance, work grant, input/seed and observer.
Exact reconstruction and independent proven-corpus agreement pass; terminal
work, positions, rows and semantic counters match each arm's earlier packed
queue run. Both revised timing screens fail: control samples are unstable;
C9a's stable post-run ratio is 0.775. Preserve these failures: the raw difference
does not establish a clean population speedup or adoption. Committed-only
1,084 tests (9 skipped), lint and 242 imports pass. Packed-field replay is
replaced by faster flat words; fused scanning remains optional after mixed
integration evidence. Local verification: `v2/audit/c9a/verification-77.json`;
full scope/retained and rejected changes: `v2/audit/c9a/optimization-65.md`.
No further run or quota/default change follows this finite phase.

The subsequent current-source clean pair on `636484b` completes with C0/C1
raw times of 356.3/320.9s, about 9.9% less wall time for C9a on the exposed
balanced 60-digit modulus. Both timing gates fail; no adoption follows.
Collection is 237.5/234.7s, RSS 290.3/350.2MB, and each arm preserves its
historical exact work, coverage, rows and collector counts. Earlier pre-fix
times remain historical rather than matched causal estimates. Separate native
sampling at 50/60/70/80 and a 10,097-atom checked replay highlight polling,
scanning/marking, queue construction and polynomial switches. Two bounded
heap dumps show about 32.1MB incremental live GC memory, with no leak proof.
A nine-sample matched prefix diagnostic measures 0.385s with the RSS callback
versus 0.324s with a constant-false callback. That intervention preserves work
and outputs but is not a production resource-policy change or full-factor
attribution. Stop after bounded analysis; investigate observer cost before a
larger comparison. Details: `v2/audit/c9a/profiling-56.md`,
`verification-62.json` and `verification-64.json`.

The private progress-only collection path on `5b3a6cf` passes 1,070 tests
(9 skips), lint and committed-only benchmark imports. Nine alternating matched
samples after at least three seconds of warmup per mode reduce median
empty-return cost on the captured 26,862-atom / 24,196-partial store from
0.848ms for full snapshots to 0.000899ms for progress. Progress samples vary;
this is a return-cost observation, not whole-factor attribution. Matched
256-block exposed60 prefixes preserve exact serialized stores, work and stable
statistics but show no runtime benefit: C0 snapshot/progress medians are
0.324/0.346s, C1 0.394/0.412s. A separate JIT-off fixed-store retention check
returns to approximately 108MB post-GC live memory through 4,000 calls per
mode. Snapshot calls add allocation/GC work; retained store size does not grow.
This does not rule out growing-run retention issues or establish an RSS or
factoring speedup. Stop after these scoped checks; no adoption follows.
Details: `v2/audit/c9a/snapshot-50.md`, `verification-55.json`; raw replay and
retention evidence remain under `benchmarks/results/c9a/`.

The subsequent bounded 60-digit pair on `f0a5791` completes with C0/C1 raw
wall times of 411.0/487.1s. Both factors verify; both timing checks fail.
C1 uses 764.1M positions / 4,977 rows versus C0's 911.4M / 4,994, with
476.2/342.9MB process RSS. Collection remains the gap at 400.5/287.5s;
elimination is about one second in both. No adoption or independent-input
campaign follows. The diagnostic stage uses 83.6 seconds of its 180-second
allowance. On an actual mature 60-digit store, a cumulative snapshot takes
0.459ms and translates 24,196 partial IDs; the internal caller discards these
record arrays. This supports implementing a private progress-only collection
path while preserving public snapshots, not a measured full-factor gain.
Suppressing reporting counters showed no benefit. Short sentinel calibration
supports investigating rewarming under a separately identified protocol;
all original failures remain unchanged. Details: `v2/audit/c9a/followup-43.md`.

The cost follow-up prepares `cost-report` with scalar solving, rho-first
splitting and serial recovery, after removing repeated sorting, storage work
and impossible recovery. Source `e0acc17` passes 1,065 tests (9 skips), lint
and committed-only imports. Runtime/configuration equivalence is checked
against the serial diagnostic on `193b57c`. On the exposed 50-digit input,
C0/C1 take 24.2/36.2 raw seconds and both factor correctly. C1 uses 66.6M
positions / 1,678 rows versus C0's 71.0M / 1,704, with greater RSS. Serial C1
matches the shared candidate's terminal coverage/rows and charges less work;
all timing gates fail. A representative/late cofactor replay rejects shortened
rho effort: it loses eight useful decompositions and takes longer. No clean
overall speedup, larger-input acceptance or adoption follows. Stop after these
bounded checks; retain the incumbent. Local detailed evidence and source
dispositions: `v2/audit/c9a/cost-investigation-20-40.md` and `cost-review-30.md`.

The larger `7feeca4` screen completes all eight calls on four exposed inputs,
one seed each. At 50/55/60 uneven/62 digits, C0 versus C1 wall seconds are
24.6/49.7, 77.3/135.3, 236.3/375.3 and 777.9/1,059.6. Every factorization
matches independent certificates. Candidate terminal sieve coverage is lower
by about 6.1/8.2/15.3/20.9%, but raw time and process RSS are greater in every
pair. All eight timing gates fail; no clean speed ratio or population benefit
follows. Stage timers identify collection/elimination cost as the next questions.
Stop after this bounded tranche and retain the incumbent. Charges are 7,390
wall/CPU seconds; actual worker lifecycle totals are 2,769.7 wall / 2,787.6 CPU
seconds. Local details: `v2/audit/c9a/complete-screen-19-results.md`.

The repaired pair on `bb0764a` completes both 60-digit calls under the same
900-second and memory grants. C1 uses 764.0M positions and 618.4s; C0 uses
911.4M and 405.9s. Both factorizations match independent certificates. C1
needs 16.2% less terminal sieve coverage on this input but has greater raw time,
RSS and charged work. Accounted workspace is 586.6/629.4MB and RSS is
546.8/339.7MB for C1/C0. Both drift gates fail; no clean speed ratio or
population benefit follows. Stop after the pair, charging 2,010 wall/CPU
seconds; actual worker lifecycle totals are 1,032.7 wall / 1,039.4 CPU seconds.
No adoption follows. Local details: `v2/audit/c9a/feasibility-18.md`.

An actual-data audit reproduces the long-run memory stop exactly: 26,862 atoms,
2,666 rows and 579,211,587 positions. Packed factors occupy 158 slabs / 647KB,
while blanket exponent/context charges alone total 559.5MB. The `09a3a05`
repair charges shared slabs/contexts and integer digit storage explicitly.
Exact store replay with the original helper allowances reduces accounted
workspace from 1,040.1MB to 367.9MB, preserving all records and independently
verifying every closed row. The committed-only checkout passes 1,048 tests
(9 skips), lint and 241 imports. This is an accounting repair, not a measured
RAM reduction or factoring win. No new full comparison is run. Local evidence:
`v2/audit/c9a/ownership-audit-15-17.md`.

A subsequent 60-digit pair on `e4dec4a` (identical runtime to `44b1f94`)
grants 900 seconds each, a higher block ceiling and unchanged memory. C0
finds independently verified factors in 407.8s, with 4,994 closed rows. C1
stops at accounted memory after 362.4s with 2,666 rows and no matrix solve,
using 1.040GB accounted workspace / 349.5MB RSS. Both timing screens fail;
one modulus and unequal terminal coverage establish no yield or speed ratio.
The current candidate fails full-run feasibility under this grant where C0
completes. Stop after the pair. Charges are 2,010 wall/CPU seconds; actual
worker lifecycle totals are 778.5 wall / 783.6 CPU seconds. See local
`v2/audit/c9a/feasibility-14.md`; no adoption or default change follows.

The bounded-retention repair on `44b1f94` passes 1,040 unit tests (9 skips),
lint and committed-only checks. Its new four-call C10a-matched screen finishes
all 67,109,376-position prefixes under unchanged grants. At 60/65 digits the
candidate uses 210.8/192.4MB accounted workspace and 160.2/153.2MB process RSS,
without a memory stop. Its 125/111 closed relations match C0, while measured
charged work is 62.28/55.06 billion versus 7.88/7.92 billion for C0. No staged
opaque record is promoted or converted in these prefixes. All four timing
checks fail again; no complete factorization, speedup or adoption is claimed.
The run stops after four cells and analysis, charging 550 wall/CPU seconds;
actual worker lifecycle totals are 145.0 wall and 146.0 CPU seconds. Longer
yield remains uncertain. Local details: `v2/audit/c9a/feasibility-13.md`.

A follow-up used six short, equal-work prefixes (4,067,359 positions each)
at 60/65 digits, preserving the original memory grants. Full C1 retained
4,430/3,382 unique opaque cofactors: none repeated, converted or contributed
to a closed row. Disabling opaque retention preserved 6/7 closed rows and
reduced accounted ownership from 393.8/416.6MB to 185.6/252.3MB. Restoring only
the incumbent reporting bound also preserved those row counts, while reducing
charged factoring work by about 4.7/5.3 times. Cold diagnostic times are not
speed evidence; longer-horizon yield remains uncertain. The decision is to
revise opaque retention, reporting and conservative per-atom reservations
before raising limits or launching a larger campaign. The linked diagnostic
reserved another 130 wall/CPU seconds within Stage A's existing allocation;
details remain local in `v2/audit/c9a/opaque-investigation-12.md`.

The first matched C10a/C9a screen completed four calls on source `7fa31cb`
after 1,030 unit tests (9 skips), lint and committed-only checks passed.
Both arms used coupled arithmetic. At 60/65 digits C0 finished the fixed-work
prefixes with 125/111 closed relations; C1 stopped at its accounted memory caps
with 33/72 relations over shorter coverage. Opaque cofactors made up about
95–97% of C1's retained atoms. Process RSS stayed below those ownership grants.
All four canary drift checks failed; no clean timing ratio or speedup follows.
Stop before a larger campaign to investigate opaque retention and ownership
accounting. Detailed receipts and the finite decision remain local under
`v2/audit/c9a/feasibility-11.md` and `benchmarks/results/c9a/`.

The independently selectable useful-yield, admission, cycle, duplicate and
packed-record bundle is experimental. Retained complete-call evidence motivates
the comparison but does not measure this implementation. Current preparation
includes certified inputs, structural multiplier/base resolution, immutable
control and bounded runners. No new performance calls or complete-run captures
have executed; no speedup, larger-band feasibility or adoption is claimed.
See [runner commands](README.md#c9a-preparation-and-staged-execution).
The expanded combined bundle has source-level oracles and a revised two-arm
protocol. Before the C10a merge, its full unit suite passed 942 tests (9 skipped),
with lint and committed-only checks passing. Those checks establish no speedup.
The initial historical-control freeze was prepared but no feasibility worker
started before the request to merge current master. A comparison using coupled
policies in both arms requires a new matched source/configuration identity.

### C10a-01 coupled polynomial defaults

**Integrated and enabled for fresh automatic SIQS at every size on 3 November
2026 by explicit user direction, before fresh confirmation.** The selected
bundle is parity2 polynomials, parity2_wide coupled ranking, windowed_pair A
selection, batch root updates and parity_two marking composed with existing
kernels. Standard/even-discriminant fallback, exact extraction, explicit
controls and legacy saved policies remain supported. Existing size parameters,
grants and portfolio bands remain unchanged; no calibrated 61+ route is added.
The [configuration guide](../qs/CONFIGURATION.md#coupled-polynomial-policies)
documents the API and checkpoint semantics.

One exposed balanced semiprime per size was used for complete-call feasibility,
with explicit larger-size configurations. These observations do not establish
a population speedup or performance of every automatic preset.

| Digits / comparison | Control wall seconds | Candidate wall seconds | Outcome and limitation |
| --- | ---: | ---: | --- |
| 60 | 432.656 | 204.734 | Both complete; exploratory. |
| 62 | 935.933 | 708.487 | Both complete; exploratory. |
| 65, original | 1,572.906 | 2,310.505 | Both complete; Low Power Mode enabled during candidate. |
| 65, matched rerun | 2,007.330 | 1,703.859 | Both complete; candidate raw cost 15.1% lower, control native canary drift fails. |
| 70, four-hour restart | User-stopped at 12,705.021 elapsed | 7,603.072 | Candidate complete; control censored. No successful-factor speed ratio. |

Returned factors reconstruct every completed input and match independent
corpus certificates. Runtime certainty remains probable-prime, not upgraded
by the corpus proofs. The 65-digit rerun reproduces every non-timing SIQS
statistic in both arms, including work, positions, families and matrix counts.
The original candidate's SIQS sentinel slows by 2.504 times; the system log
places the power-state change inside that run. No arithmetic regression was
identified. Rerun SIQS canaries pass, but control native post/pre is 0.695,
outside the frozen 15% drift gate. That failed check remains a limitation.
Native-only warmup diagnostics did not resolve the proxy's variability.

V4 short calibration comprises 38 cells, with 2,910 reserved wall/CPU seconds
and 414,862,762,264 settled work units. Earlier calibration, a failed revised
protocol, interrupted 70-digit launches and charged stops remain separate.
The completed 65 follow-up settles 8,930 reserved seconds and 841,500,280,597
work units; recorded numerical phases consume 4,339.326 wall and 4,337.977 CPU
seconds. An additional 2,144.422-second administrative GUI stall is recorded
separately; its CPU is unknown. No factor job was active during the stall.
Matched operational tiers were 1 GiB owned / 3 GiB RSS at 60, 2 / 5 GiB at
62/65 and 4 / 8 GiB at 70. They are grants, not digit-only memory theorems.

Fresh independent-input confirmation, the lower 50/55 supplement and general
all-size performance remain unmeasured. Censoring and the failed canary forbid
a confirmed speed claim. The all-size default decision is a policy promotion
with those evidence exceptions, not a relabeling of the experimental gates.
No further campaign or E1 execution is implied.

Candidate source `4b9a616`, literal control
`0076e256871722d52d849ab344152e0a7535c2ce`, and terminal handoff
`d37b809104c9bfd727c0ba0994121c9060a322ec` remain in Git history. Detailed
research, raw results, resource derivations and the verified archive chain are
local under `v2/audit/archives/c10a01-20261103/`; v12 SHA-256 is
`9d6aed9749b21dd6e177d626423862ab4de95a7897e3ea2240be308802ae2d89`.

### A1b existing fixed-score review

**Retain integrated SIQS defaults and fixed-score opt-ins.** The completed
[review and gap repair](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/a1b_gap_closure.md) has 30 validated prefix
calls on nine exposed independent moduli. Fixed/list loses every pair;
input-level geometric wall/CPU ratios are 1.273/1.273 at 50 digits,
1.468/1.455 at 55 and 1.830/1.830 at 60. It bypasses sparse queues, so these
are bundled scoring/scheduling findings, not isolated arithmetic effects.
No band advances to a complete-factor pilot or fresh confirmation.

The [numerical report](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/a1b_final_results.json) preserves the original
24 observations plus six previously unvisited 55-digit calls, source identities,
failures, missing historical clocks and explicitly revised phase accounts.
Stage A charges are 1465/1470 reserved wall/CPU seconds. Both evidence archives
are verified. Production arithmetic and defaults are unchanged. The study is
terminal; do not rerun historical timing to replace outcomes.

### C10a-07 face and queue

[Combined face/queue defaults are adopted](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/c10a07_default_promotion.md) after production integration and committed
correctness/QA checks. The timing evidence below remains exploratory; the
optional 18-call confirmation was not run. Automatic SIQS jobs use the swapped
coordinate policy and exact queues where eligible, with bounded exact fallback.
No new 61–80 presets or portfolio stages are enabled.

The [completed C10a-07 panel](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/c10a07_panel_results.md) retains 42 timed
calls at 45/50/55/60, preserving every historical freeze. Nine fresh active inputs
complete in every arm. Observed equal-band wall cost falls 22.4% for queue and
23.1% for face+queue, with only 0.86% incremental combined benefit. Missing parent
end drift keeps these exploratory; active continuation drift passes, while 45
is unresolved and its drift fails. The original report nominated queue alone;
the later combined adoption is a separate policy decision.
The [numerical summary](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/c10a07_panel_results.json) records exact costs,
uncertainty, resource accounts and the verified 26.3 MB archive. Committed-only
857-test QA (nine skipped), lint and 215 benchmark imports pass.

The [C10a-07 recovery report](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/c10a07_recovery_results.md) retains the
stopped historical quota/face diagnostics and the completed 24.7-minute cold
historical control. Its new current-mainline calibration uses short exact-work
prefixes, separately measured observer overhead and directly admitted face arms.
At preparation it nominated the existing A1a fused collector at 60; local norm
bounds and an 8 MiB power cache did not advance. Its original screen remains a
preserved preparation artifact, superseded for execution by the completed panel
above. It is not an instruction to run another comparison.

The separate [source-gap follow-up](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/c10a07_source_gap_results.md)
adapts exact sparse block scheduling from the source comparison. Nine matched
prefix pairs on three exposed inputs show 40.4% lower median prefix cost against
the existing fused collector, with identical exact output/coverage counters and
an explicit separate helper reserve. This is not a complete-factoring gain.
Its original six-call complete-cost screen remains frozen and unstarted; the
consolidated panel superseded its execution. Do not add it to the completed
campaign. The later production adoption is recorded above; formal clean confirmation
remains unmet.

The [consolidated collection assessment](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/c10a07_research_assessment.md)
records 42 source/code/evidence dispositions and the resulting Phase 3 order.
The panel's original recommendation is superseded by the combined adoption
above. The optional [18-call design](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/c10a07_recovery_followup.md)
is retained for future validation; it was not run, is not required for closure
and schedules no new campaign. Keep normalized polynomial forms,
cross-B power roots and residual-yield policies distinct; avoid reimplementing
existing polling, fixed scores or batch arithmetic. Those ideas remain backlog
and were outside the completed panel's implementation scope. The source
assessment itself establishes no new performance claim.

### A1a integration and extension

The [A1a integration record](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/a1a_frozen_results.md) compares the
selected density+presieve+scan_fused port with committed pre-integration
mainline at exactly 50 and 55 digits. Preparation includes an immutable owned
baseline, independent arithmetic/resume checks and a fresh-input freeze;
the [frozen execution report](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/a1a_frozen_results.md) accepts a scoped
6.008% complete-cost reduction at 50 digits (99.5% interval: 4.373–7.795%
lower). The 55-digit result remains inconclusive after its one full stability
extension because repeated-cell drift persists. Subsequent
[adoption](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/a1a_default_promotion.md) selects the
integration at native 50–55 digits, inclusive, at 1 GiB owned memory; 51–54
are unmeasured extrapolations and 55 retains its inconclusive timing label.
The completed isolated study's 5.945%/3.214% cost reductions do not
establish additive gains. Forty digits retains control; clean
60-digit results remain inconclusive and the 65-digit pilot showed no
completion within its allowance. Replay that original study from `d61df6c`,
preserving its controls and source hashes. E1 remains deferred.

The [bounded A1a extension](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/a1a_frozen_results.md) separately compares
selected-power periods plus four-stride per-root marking with the exact prior
A1a implementation. Its original integration control, corpus and receipts
remain unchanged. Its separately excluded fresh panel completed all calls,
but the combined extension cost 5.285% more at 50 digits and 2.994% more at
55 digits (99.5% intervals: 4.008–6.245% and 2.432–3.501% higher). Both bands
retain the prior integrated control. This tests the combined extension;
individual-component effects and a direct extended-versus-mainline comparison
remain unmeasured. The extension stays opt-in; E1 remains deferred.

### C10a-04 larger-band routing

The separate [C10a-04 bounded follow-up](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/c10a04_short.md)
compares compact with control at 60 digits, using fresh inputs and a ten-hour
total deadline. Fixed early trend stops are preliminary below nine samples;
they do not satisfy the ordinary accepted timing gate or promote defaults.
The original multi-band campaign remains incomplete and its evidence intact.
The [completed preliminary result](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/c10a04_short_results.md) stopped
after six pairs: compact completed 6/6 versus 5/6 and used 36.16% less total
capped time, with 31.72–40.08% saving per input. The subsequent
[promotion](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/c10a04_default_promotion.md) enables
50–60-digit routing, preserving 50/51 settings and documenting unstable 55
training and unmeasured intermediate sizes.
The [65-digit feasibility spike](https://github.com/nishanth17/factor/blob/23b71fa723b7982f1b1ceb18c426036e5e39290d/v2/studies/c10a04_spike65_results.md) timed
out in both arms at 1800 seconds; no routing above 60 is promoted.

## Collection pacing, DLP and integration

The C10a-05 report separates polynomial windows from
collection exhaustion. A single fixed challenger was compared against the
current C9/C10 plan: 63 training pairs and 27 fresh pairs, 180 validated
complete calls. Fresh 50-digit cost fell 25.99% (95% interval 22.87–28.24%)
over nine matched pairs on three independent certified inputs. Only that
native 1 GiB bundle adopts collection pacing; 40 digits remains on window
pacing after its unstable eighteen-pair extension. The report includes extra
collection, downstream stages, setup, work, storage and charged replay costs.
The 6244.182-second inclusive study charge includes prepaid feasibility/QA;
cold probes and censored profiles are separate. Reproduce the frozen runner
at `96e2aad`; current integration intentionally changes its strict source pin.
Other C10a items, C9a feedback and E1 remain open. These percentages are not
additive with earlier C1/C9/C10 studies.

The larger-band follow-up checks
50+ routing. Nine matched training groups on three 51-digit
products gave 9/9 complete candidates for C9/window, C10/window and
collection pacing, versus 0/9 for the actual 51-digit default. The direct
C10/window-to-collection complete-cost reduction was 28.19% in training
(95% input-cluster interval 27.43–29.07%). After committing selection,
nine fresh matched calls on three newly generated products were 9/9 complete
with the selected bundle versus 0/9 with the previous default. This is a
completion gain, not a speedup against successful baseline factoring.
Inclusive wall/CPU charge was 12,199.720/12,188.535 s, including 3,500 s
prepaid feasibility/QA; a six-group training lease resumed without resetting
charges. The 55-digit one-number pilot finished under a longer 1,200 s grant,
while the 60-digit pilot was censored at that grant. At this decision, only exact 51-digit native routing advanced; the later
C10a-04 extension above covers 52–60 with its stated limitations.

The C10 tranche 1 report records an isolated
2 MiB prime-power plan improvement on fresh complete factoring: 21.83% at
40 digits (95% interval 12.47–24.88%) and 17.79% at 50 digits (16.11–19.48%),
with nine matched validated calls per arm and three independent certified
inputs in each band. The 30-digit control stays selected. The tested 16-family
actual-A ordering did not advance, while normalized polynomials, independent
family diversity and per-job threshold feedback retain explicit C10a gates.
The 50-digit training extension stopped at 11/18 groups under its frozen
whole-group reservation; the fresh 9/9 result, not that partial training
interval, supports the scoped decision. Cold starts, profiles, work and
memory are reported separately. The C10 default decision
routes the exact 40/50-digit native bundles and plan automatically at the
confirmed memory allowance. The six conditional follow-ups were assigned to C10a; this
closes the delivered C10 tranche without claiming the whole size-policy space.
The subsequent C10a-05 decision above resolves only fixed collection pacing.

The subsequent C9 default promotion makes its
confirmed native 50-digit bundle automatic, preserving
explicit limits/settings and saved configurations. Its finite omitted grant
uses the confirmed resource window; this adds no new timing evidence.
The later C10 selector composes its accepted plan with that 50-digit bundle;
the C9 control and its default-promotion report remain historical evidence.

The C9 integration record documents C3/C9 resume
compatibility and preserved study freezes. Remaining literature transfers are
phased into roadmap C9a; E1 and C10a remain separate.

C9.2's adaptive-storage acceptance confirms an
explicit balanced 50-digit bundle: 38.10% less complete-call time than calibrated
SLP and 53.08% less than fixed DLP, with 9/9 valid completions in all arms.
Peak owned reservation rises to 326 MiB (SLP 167, fixed DLP 198). Three
independent inputs and three seeds per input support this narrow scope;
30/40 historical recommendations, C10a calibration and E1 combined acceptance
stay separate from the C9 result.

## C3 continuing optimization

Additional primary research and
diagnostic findings expand the search beyond quick8.
A frozen 84-call instrumented pilot validates all outcomes and finds two
extra-curve hits that avoid SIQS. Matched profiles identify redundant
reservation checks; their candidate reduction passes 600 tests and lint.
The offline stopping fit subsequently completes all
2,052 validated instrumented calibration calls in 2,893.780 active seconds.
It selects 64 curves at 2000/50000 for 30 digits and 64 at 2000/147396 for
40 digits, with nineteen independent root-ECM entrants per band. The table
and every calibration-capture hash are committed before comparison. These
are training projections; no warmed policy promotion follows from the fit.

The complete-call procedure froze
57 revealed subjects, nine seeds and three arms. It stopped after review of
the 513-group training scope: 72 complete matched groups (216 valid
calls) are preserved, with no comparison decision. Its interrupted group grant
remains charged; the protocol is permanently inconclusive and cannot resume.
See the scope decision.

The replacement upstream transfer screen
uses six revealed subjects, nine seeds and six arms: 54 groups, 324 calls.
It tests the protected source presets, retaining the
exact SIQS settings and admission bounds. Promising unstable results may extend
to 18/27 samples only within the separately fixed phase cap. This screening
cannot establish a broad default. A selected candidate still needs disjoint
fresh confirmation. See model limits and the
prepared certificate mechanism.
The initial source-screen results complete
all 324 calls. `escalating140` and `ladder115` show 44.44%/47.39% lower
training CPU cost than fixed32, but uncertainty remains wide. Time concerns
led to deferring the prescribed extension and fresh confirmation, selecting no
policy and retaining defaults. Final committed-only checks pass 653 tests, lint,
154 benchmark imports and 35 certified corpora.
The subsequent default promotion selects
compact64 at 30 digits and the escalating prefix at 40 digits,
subject to existing workspace admission. This separate decision overrides the
earlier defer decision; it does not alter the frozen assessment's null selection,
pass its stability gate, or claim a measured hybrid gain. No new timing search
or extension was initiated. Committed-only verification of the new defaults
passes 663 tests, lint, 154 imports, 35 certified corpora and 57 training inputs.
No round-two fresh inputs exist. Frozen earlier experiments use their source
commits; historical manifests are not repinned to newer production sources.

## C3 bounded ECM allocation and handoff (10 October 2026)

Research, protocol and
acceptance document the new opt-in cumulative pretest,
finite campaign and protected SIQS/SSS transition. Six bundles train on ten
historical inputs; the selected policy is committed before 15 fresh certified
inputs are generated. All 972 fresh calls validate and complete under matched
10^13-work, 5/30-second, 288-MiB native service allowances.

The initial bounded decision retained numerical defaults. Training-selected quick8 costs 51.56% more on the
smaller fresh cohort (cost-change 95% interval −5.36% to +202.05%); uneven
controls regress and seven cells remain unstable after the frozen extensions.
The larger band retains control at training. Explicit reservations do not make
the default 2M grant sufficient: four of five smaller service-policy probes
refuse unfunded fallback floors. Charged active/terminal restore checks pass.

Working/committed-only checks pass 593 tests, full lint, 144 benchmark imports
and 34 certified corpora. Required inputs are versioned; raw receipts remain
ignored and preserved locally. Reproduction commands and all memory, seed,
small-population and source-identity limits are in the acceptance report.
That tranche left broad C3 calibration, G1 and E1 open. The later
numerical promotion is recorded in the preceding C3 section.

## C10a-04 historical freeze

The original 55/60/65-digit campaign remains paused and incomplete. Its
frozen sources and protocols are retained in Git history at `225634b`, with
detailed research and every attempt preserved locally. The separate 60-digit
result informed the 50–60 default promotion; the 65-digit spike
established no completed-factor evidence at its 1800-second grant. See the
linked result and promotion summaries above. E1 remains deferred.

## Historical v1 comparisons


Historical M9 measurements on PyPy 7.3.23 / Python 3.11.15, macOS arm64:

| Complete-factorization batch | Emulated v1 | Repaired v2 (M9) | Elapsed-time reduction |
| --- | ---: | ---: | ---: |
| Original: 5 inputs × 5 seeds | 1.155 ms | 1.078 ms | 6.6% |
| Separate control: 56 inputs × 5 seeds | 21.091 ms | 16.994 ms | 19.4% |

Times cover entire batches, with at least three seconds of validated warmup and
15 samples. Every timed result has checked factors, multiplicities and exact
reconstruction. v1 uses a `lib2to3` syntax/integer-division adapter on the same
PyPy interpreter; this is not a native Python 2 comparison. These measurements
predate later v2 work and do not describe current performance on all inputs.
Invalid baseline outputs receive no speed ratio.

Later v2-to-v2 comparisons show where the newer work helps:

- A bounded 20-digit Phase 2 confirmation raised completion from **70.8% to
  91.1%** under matched 50 ms operation caps. Cohort cost includes unfinished
  outcomes and is not a successful-factorization speed ratio.
- P3.6.1 held-out complete 30-digit cohorts reduced elapsed time by **70.7%
  for SIQS, 77.2% for SSS and 78.6% for SSSf** against their frozen v2 controls;
  all 72 timed attempts per arm completed under the declared configurations.
- SIQS dependency cadence 32 reduced a later complete 30-digit cohort by
  **38.7%** against R3 cadence 1. The isolated R3 reference retained cadence 1;
  later size-scoped defaults have separate adoption evidence. Parallel workers have no demonstrated universal advantage.

See the [runner guide](README.md) and linked studies for protocols, commands,
uncertainty, rejected experiments and size/budget limitations. A recorded
balanced 50-digit success took **19 min 43 s**; one success does not establish
broad coverage. There is no supported “50–60 digits within a minute” guarantee.


The [earlier API guide](https://github.com/nishanth17/factor/blob/24ff153d26ada2ec4beeead07000d183e94fd355/v2/README.md) retains the complete stage/kernel
implementation narratives and scoped losses. Frozen studies and their source
identities remain unchanged.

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

`08d4689` reuses immutable cursor indexes and elides redundant pthread wakeups;
`8263fbe` makes native instruction placement independent of output-path length.
On six exposed fixed-work inputs, deep pthread-four/control is 0.959
[0.938, 0.981] cold and 0.939 [0.913, 0.966] warm. These are individual
98⅓% input-cluster model intervals, without joint/fresh/population coverage.

Current seven-arm complete costs support explicit pthread-eight for sustained
37-curve work, with four retained for shorter/CPU-constrained use. Eight uses
more CPU; ten adds no useful gain, and matched OpenMP-eight retains pthread.
Scalar timing remains inconclusive. Fresh 3F, primary p90 and balanced whole-
factor completion remain unestablished. Automatic routing/defaults are unchanged.

All 252 cost calls, 108 successful recovery calls and 120 cheap cells pass.
Committed-only QA passes 1,781 tests (14 optional skips), lint/format, 311
ordinary imports and three native builds. See the benchmark README for current
conditional contrasts and `v2/audit/b4a/profile_reinvestigation_20261111/3P_HANDOFF.md`
for all costs, profiles/heaps, failures, exact charges and the unexecuted proposal.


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
