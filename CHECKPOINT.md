# Experiment status: WHIR consumer reuse executed; paper saving gate not met

## WHIR consumer: symbolic monomial terms and committed row reuse

[Codeword row reuse](experiments/stir-transpose/codeword.md), source `97abf62`, is the latest executed candidate. The geometric STIR weight terms remain closed under adjacent Lagrange folding; interleaved rows from an already committed codeword supply the corresponding sumcheck inner products. Exact synthetic KoalaBear quintic arithmetic: 520 single-batch and 60 two-batch cases; 216 timed comparisons, 42 independently reproduced count records and sanitizer checks pass. Core post-round-0 chain hybrid/dense paired median 0.87013, compress all-row/dense 0.70016. The core uses full codewords; compress uses selected-row Horner oracles outside timing. Encoding, commitment, grinding and other prover stages are not measured. No actual upstream Rust host/GPU integration, proof bytes or whole-proof comparison yet. Preserve the exact transcript, validate row/domain/layout/field identity and fallback, and admit the candidate only after real independent proof verification and paired timings. This is conventional producer-consumer reuse, not a paper-derived strict saving recursion.

## WHIR transposed sparse evaluation and persistent lifting

[Transposed evaluation](experiments/stir-transpose/README.md), `7844c65`, and [persistent lifting](experiments/stir-transpose/persistent.md), `9b0720b`, establish strong arithmetic controls for the standalone STIR weight model. Sparse FFT remains stronger in the core shape; joint persistent Newton beats the sparse and prior Newton controls in compress. Persistent lifting has 1,296 small cases, 180 exact timed comparisons and 42 independently reproduced count records. In core even free remaining input FFTs cannot beat sparse; the measured output inverse would need 19.80–20.34% fewer logical operations with other costs fixed. This is a scoped budget for a superseded consumer model, not a universal lower bound. Do not keep optimizing the removed transform instead of measuring unavoidable encoding.

## Catalytic networks: conditional call saving and independent-role barrier

[Frame network evidence](experiments/catalytic-frames/README.md), `7844c65`, retains the exact local and small-cover checks plus conditional 23-axis positive call budgets. No positive-saving full transform or all-width recurrence is established. Even the optimistic role-count bound for the smallest positive-budget profile requires 4,587,159,289,856 independent input elements (18.35 TB at four bytes per element) before workspace; the declared word's scalar toll rules out practical widths independently. Do not instantiate the conceptual full group cover. Seek a changed operator or input-dependence model rather than tuning this independent-role schedule.

## Current continuation

The original strict paper-saving goal remains open. The next mathematical workload is actual interleaved Reed–Solomon encoding, especially shared-domain batches and exact cross-round relations, after source and profile verification. Distinguish a candidate's algebraic savings from actual runtime and complete proof generation. The real codeword-reuse host trial is a separate qualification task; no protocol or security changes are required or authorized by the standalone experiments. The older remaining-research section below retains its historical scoped observations.

## FRI cross-round reuse and bounded wide folding (standalone arithmetic timing)

The [FRI experiment](experiments/fri-wide-fold/README.md) executes three exact checkpoint schedules retaining full, adjacent-pair or coefficient-recovery intermediate evaluations. They lose to the coefficient-domain wide-fold control at four threads; expanded-domain extension mixing offsets the saved NTTs. The bounded wide-integer fold precomputes canonical fixed multiplication matrices, accumulates reduced Montgomery input words with proven u64/u128 bounds, and reduces the final dot products exactly. At n=65,536 isolated four-thread folding is 3.56x faster than shared-power extension folding in the standalone C comparison; complete FRI arithmetic is only 3.27% faster. All 720 full-path and 450 isolated-fold timed calls match, 89 small fixtures pass, and operation counts reproduce byte-for-byte including ASan/UBSan. A/A variation remains material. The six-file bundle includes an UNCOMPILED Rust trial overlay, pinned source-anchor checks and explicit linear-passes/wide-fri reference modes. Apply only in a clean detached worktree, run formatting, strict Clippy, exact upstream seal/rejection tests and paired release measurements before admission. No live Rust runtime, dependency lock, proof protocol or security assumption changed. This is conventional exact arithmetic, not the paper's saving recursion or a new complete-proof result.

## DEEP block-evaluation reuse (standalone arithmetic timing)

The [new DEEP experiment](experiments/deep-block-reuse/README.md) retains local block evaluations from tap evaluation through the later mixing challenge, constructs synthetic-division boundary states without a second coefficient scan, and uses divided differences for distinct multiple roots. All tile boundaries and terminal remainders are checked. At n=65,536 with 20 independent base-field rows, one-pole combinations (1,1) reduce counted operations from 29,361,877 to 25,448,677 (13.33% versus whole-power-table serial division); (3,1) reduces 42,224,989 to 34,358,437 (18.63%). Reuse slightly increases counts over the stronger blocked-serial reference. In six independent C processes (450 exact timed calls), four-thread median reuse/blocked-serial ratios are 0.97831 for (1,1) and 0.88846 for (3,1) at n=65,536; the latter multi-root workload is not the existing synthetic circuit's tap set. Relative to blocked-fresh the respective ratios are 0.82219 and 0.82604. Same-source controls expose material noise; no robust >=5% single-root incremental claim follows. 164 small fixtures, negative boundary/remainder checks, repeated operation counts and ASan/UBSan pass. This is classical polynomial algebra and a standalone canonical-field C pipeline, not a Rust HAL, full-proof measurement or the paper's saving recursion. No runtime, dependencies, protocol or security assumptions changed. Explicit proof-local cache ownership and unchanged upstream fallback/remainder behavior are required for integration. No Rust toolchain was available for that experiment.

## Check-polynomial producer/consumer reuse (standalone arithmetic timing)

The [new experiment](experiments/check-split-reuse/README.md) uses the existing inverse DIF intermediate: after the first two stages of length-4n check-polynomial interpolation, the four residue blocks are 4 times the natural-order subgroup evaluations of the split polynomials. The later fourfold expanded DIT never mixes indices modulo four, so one already-known coset can be retained and its butterflies omitted. Both complete coefficients and expanded evaluations are produced in the pinned prover's ordering. At n=65,536 with four base-field input components, the standalone C path reduces actual field operations from 127,926,292 to 104,857,604 (18.03%); no extra scratch array is needed by the pruned variant. At n=8,192 the reduction is 17.59%. In three independent serial processes (180 exact timed calls), reuse-pruned reduces time versus the similarly grouped full-lane C control by median 6.99% and 2.76% respectively, with all six paired comparisons favorable; the larger-size incremental gain is not a robust >=5% claim. The much larger 53.03%/52.51% reductions versus expanded-native include loop/code-generation effects. Reusing the known coset in the separate-coset implementation reduces time 21.79%/21.65% against its like-for-like control but is slower in absolute time than pruning. 258 small fixtures match dense oracles. Executed operation counts reproduce byte-for-byte, including ASan/UBSan. The change is classical exact Fourier intermediate reuse motivated by the paper, not its strict finite saving template or improved exponent. Explicit producer/consumer integration is needed; no Rust toolchain is available here. No runtime source, dependency, security parameter, proof protocol or cryptographic assumption changes; no new HAL or full-proof timing. Earlier proof evidence remains unchanged.

## Coded correlated-image repair and a single-image Clifford barrier

The [new experiment](experiments/coded-repair/README.md) replaces single-image repair intermediates by coset-homogeneous linear superpositions. Exact Steiner DP gives 20 calls for the balanced eight-image lift and nine for the unbalanced four-image lift. A symplectic leading-pivot retraction proves these bounds also for arbitrary single-image Clifford routing, including cross-column changes, under the declared child-call model. The new two-helper coded circuit actually uses 19 calls, optimal in the coset-homogeneous linear model; projection-span inequalities give 18 as a necessary lower bound in the unrestricted constant-linear-combination query model, not an attained circuit. All four primitive fixtures (including 16,777,216 outputs at width three), eight full prediction/repair comparisons, 896 scalar sign checks, 128 independent small-cube brute-force cases, 35,418 small symplectic adjacency checks and 3,756 larger pair checks pass. Complete JSON reproduces byte-for-byte. Extra mixing/scaling outweighs the child-call saving at executed widths: at A=9,f=2 the full coded route takes 100 calls and 91,750,400 field operations versus 101 and 90,177,536 for the optimal tree, and direct 72 and 37,748,736. The isolated coded lift beats the tree in equal-weight arithmetic only for f>=9 in the declared schedule, an impractical volume here. Next change joint independent-input routing, not merely optimize the correlated lift. No strict complete-transform saving, saving recursion, useful cyclic accelerator, timing or proving-time result. Only synthetic finite-field arithmetic; no new cryptographic primitives, curve or pairing assumptions, security-parameter change, Rust runtime or dependency changes.

## Whole Fano block routing and unbalanced character-frame predictor

The [new experiments](experiments/fano-block-frame/README.md) route whole cubic line products, not three full pencils. The coordinate-subspace five-cycle geometry has exact block fitting rank ceil(5d/2) (proved by intersections of channel subspaces), below separate scalar rank 3d. Pooling all 56 line/shift slots attains rank 140; actual full prediction/repair calls fall from 1,893 (scalar) to 1,701 (cross-line) to 1,669 (cross-line-and-shift), on identical 163,840 independent elements, but direct needs 480 and the strong ordinary comparator 645. Mixed-line support witnesses give all-width coefficient independence for the fixed coordinate maps; a coupled incidence-rank/endpoints bound rejects the declared separate full-kernel coordinate-triple model even for arbitrary fitting blocks. The original balanced Fano predictor has full sign-edge rank on all 448 edges. A new four-row unbalanced character frame has six cubic monomials, rank-one error and sign-edge ranks 3,3,4,3,4,4,3. A six-call two-query central factorization and deferred scaling reduce its predictor alone from 28 to 26 calls (no auxiliaries); the full repair still costs 16 more. On 8,388,608 independent elements, full calls fall 44 to 42 and field operations 320,864,256 to 312,475,648, versus direct 28 and 176,160,768. A 5,103-rank coefficient-flattening screen over all 128 central subsets and all contiguous query-stage orders proves that 26 is optimal for the stated boundary/central-stage model, not all circuits. Eight complete block/ordinary runs and 15 frame runs match independent predictor and target oracles. Block JSON reproduced byte-for-byte; frame full arrays and certificates separately reproduced, but a second final combined execution hit the execution limit. No timing, strict complete-transform saving, saving recursion, cyclic accelerator or proof speedup. No runtime Rust or dependency changes; prior acceptance retained.

## Lagrangian caches and cross-side spectral fusion

The [new experiment](experiments/lagrangian-fusion/README.md) replaces nondegenerate plane caches by common degenerate isotropic caches, with an exact two-line free middle factorization. More importantly, spectral synthesis across source slope groups cancels its inverse against destination Fourier axes, changing the destination class structure. On the restricted D=6 width-two geometry, complete pencil calls fall from 188 to 180 and logical operations from 46,694,400 to 45,547,520 on 524,288 independent entries; direct is 64 calls and 9,437,184 operations. The D=8 restricted comparison reduces 380 to 346 calls, while the dense D=6 negative control regresses. All five initial pencils, ten full paired-schedule executions, 192 basis cases and 84 primitive cases pass; complete JSON reproduces byte-for-byte. The charged path still uses separate incidence channels. A random signed-class order proves a coupled rank/free-endpoint bound, excluding the symmetric independent-class model at m<=27 even with free cache realignment and repair. The asymmetric extension leaves necessary one/two-stage headroom but rejects three full active-query pencils in all 650 screened native-scale profiles before repair, even using incompatible optimistic minima. The finite proof is scoped to the declared class-channel and residual-line model; no general Fourier lower bound. 120 symmetric rank profiles and 1,464 asymmetric rank restrictions are independently checked. Next investigate a whole-predictor/repair fused or lower-stage joint operator, not further tuning of three full pencils. No strict saving recursion, new cyclic accelerator, timings or proof speedup. No runtime Rust or dependency changes.

## Cyclic phase rigidity and coarsened auxiliary subspaces

The [new certificates](experiments/cyclic-rigidity/README.md) separate cyclic phase costs from Walsh arithmetic. Sign-compatible cyclic submatrices have rank at most two after diagonal scaling; the natural fixed-Walsh phase skeleton has rank min(n,M/2), and a general fixed sign skeleton obeys the entrywise-square rank bound. The chirp has full balanced-cut rank. Exact rank-one agreement maxima at order eight are 30/64 cyclic and 42/64 Walsh; executed pair-CSE hub repair does not beat the native control. A coarsened label grouping admits a common auxiliary prefix and escapes the earlier independent-class charged inequality when a merge dimension exceeds one; the 1,204 profiles are charged-only budgets and still do not include a saving free route or full repair. An independently checked adaptation of Jacob Sussman's scaled H8/2 circuit reduces unnormalized Walsh logical operations by 9.375% at 65,536 and 11.111% at 262,144, with exact independent outputs; it is a third-party constant-level circuit, not the 2026 paper's recursive saving. All results are exact synthetic arithmetic or scoped certificates, not timings. No new runtime or dependency changes; no proof speedup.

## Direct cyclic Walsh consumer: residual budget rejection

The [direct cyclic uprooting experiment](experiments/cyclic-uprooting/README.md) adapts the 2023 Alman-Rao split-radix factorization to BabyBear, independently of the exhausted grouped-rank route. It executes a direct sum of ordinary Walsh blocks followed by the residual twiddle network, without polynomial packing or jets. All 252 basis cases and five complete synthetic transforms match independent references. Structural zero support is charged in expanded LDE. For 65,536 -> 262,144 the cached arithmetic reference is 6,225,921 operations, the executed bridge costs 7,859,470, and even zero-cost Walsh leaves 7,048,760. The exact full-input recurrence rejects the unscaled residual schedule from 512 through the maximum 2^27 root length under equal unit operation weights. This is not a lower bound on other cyclic circuits or wall time. No 2026-paper saving template, recursive saving, HAL integration or proof speedup. The 2023 bridge is exact but is not admitted; a new residual geometry or fully budgeted hybrid is needed. No Rust or lockfile changes; previous acceptance retained.

## Persistent mixed-basis pencils and general grouped-rank obstruction

The [new experiment](experiments/persistent-pencil/README.md) retains the source/destination plane bases through a genuine three-stage seven-query pencil by alternating the forward middle map and its transpose. At width one, 256 independent rows and 1,048,576 outputs, it removes 2,048 child calls from the same separately closed route: **9,100 versus 11,148**; logical field operations are 161,234,944 versus 173,817,856. The strong ordinary prefix control uses 6,284 calls and 113,000,448 operations; direct uses 3,072 calls and 12,582,912 additions. All four complete runs match independent predictor and final Walsh references. The smaller three-stage composition also passes at width two; sparse half-inverse primitive tests cover widths one through four. Complete JSON reproduction is byte-identical.

A new coefficientwise identity `(K_A * B) + T (K_B * B) T = 2I` proves the sum of source and destination class restriction ranks is at least N for **every fitting matrix** in the existing canonical plane-channel model, including directed/non-XOR matrices. Even free plane boundaries cannot lower the charged residual below one call per label/query-lane. Complement pairs attain that floor; adding queries or seeking other fitting matrices in this model cannot supply residual saving. A separate 72-case constant-weight geometry screen gives genuinely cheaper charged rank (D=9, 84 triples, rank 8), but its literal directional endpoint span floor defeats direct at all screened native-scale arities. The constant-weight result is a rank/support certificate, not an executed full route. Both bounds are restricted-model results. Next change the residual circuit or geometry, not merely the number of pencil stages or global fitting rank. No strict saving, timing, recursion, cyclic transform or proving-speed claim. No Rust or lockfile changes; prior CPU acceptance retained without rerunning Rust checks.

## One-sided Walsh and joint charged/free plane routing

The [new exact experiment](experiments/one-sided-walsh/README.md) replaces paired kernels with normalized one-sided Walsh involutions in BabyBear, defers scaling, and verifies complete 32-label programs at widths one and two. Both previously separate charged and free paths now reuse the same source/destination alternating planes: a Fourier on their common isotropic direction aligns the plane classes by signed gathers, reducing the dense charged cost from 42 to 40 calls per query-lane. Reoptimizing the fitting matrix for grouped rank and occupied endpoint classes gives B=I+Pc, with sixteen independent rank-one complement pairs. The direct-pair routed variant uses **1,216 calls and 268,435,456 logical field operations at width two** (same-width dense separate route 1,852 and 551,550,976). The stronger ordinary factored control uses 1,120 calls and 224,395,264 operations; direct uses 1,024 and 134,217,728. Eleven full route/control cases and three seven-query conditional cases pass exact independent oracles; the small and first width-two pair parts reproduce byte-for-byte. Width-two has the same scalar volume as the earlier paired width-one route, not the same child-call unit.

The exact fixed-plane, separate-line XOR-convolution cost optimum is 1,216, so more fitting-matrix tuning cannot make this schedule save. A half-volume one-sided eigenbasis is checked through width six; the conditional route ties direct at 56 calls with higher arithmetic cost. A sign-rank support-union argument extends the obstruction to the previously executed two-check sparse inverse schedule. These are restricted-model results, not general Fourier lower bounds. Next change the query/repair geometry or the joint residual circuit rather than optimize the exhausted three-query separate-line model. No strict saving, timing, recursion, cyclic transform or proving-speed claim. No runtime or lockfile changes; prior CPU acceptance retained without rerunning Rust checks.

## Syndrome cubic and conditional rank-conservation certificate

The [new syndrome-predictor experiment](experiments/syndrome-predictor/README.md) uses the binary simplex code and seven Fano-line products to give a constant-defect odd cubic with just seven monomials (prior symmetric cubic: 42). The ordinary row-frequency factorization and shared repair tree execute 154 child calls (prior ordinary Hamming: 330). A separate, spectator-conditioned predictor changes the defect amplitude and packs six original-row equivalents plus two aggregate check rows. Its complete cost is **112 child calls, equal to direct**, and 3,651,584 logical field operations (prior packed schedule: 116 and 4,986,368; direct: 112 and 1,835,008). Four complete runs across two seeds match independent Walsh. The packed core is also checked at widths 1–4, and its exact no-padding budget holds for every positive width. The raw certificate reproduced byte-for-byte.

The generalized closed-visit rank-difference argument proves that ordinary query gates and separately closed spectral tables on arbitrary derived rows cannot save child calls when all unresolved eigenspaces remain common and the declared full-channel costs apply. The conditional construction saturates the one-unresolved-pair bound on all 128 transfer matrices. A character-code distance bound also explains why this particular rank-one constant-defect family cannot scale to sublinear predictor degree. Next investigate genuinely joint line-product/row/address routing, rather than tuning the exhausted common-basis model. No strict saving, saving recursion, cyclic transform, timing or proving-speed claim. No Rust or dependency changes; prior CPU acceptance retained, not rerun for Python-only research.

## Conditional eigenspaces and packed multi-check repair

The [new experiment](experiments/packed-repair/README.md) diagonalizes selected pair kernels using one width-f Walsh call plus local two-element orbit maps, evaluates the cubic in the remaining signs, and packs only structurally live inverse correction fibers. The best seven-query run uses **116 child calls and 4,986,368 logical field operations** versus the prior 122 and 7,097,856 (direct: 112 and 1,835,008). This is an exact finite comparison, not a timing result. A compact nine-query batch of 16 independent rows has one or three exceptional rows, achieving the average-derived minimum maximum of three. Its best complete run uses 299 calls versus 288 direct. All seven complete runs, including a second seed at nine queries, agree with independent Walsh and the same-input dense correction inverse. The raw certificate reproduced byte-for-byte; pair identities are independently tested at widths 1–3, and rational support polynomials prove packed call ceilings for all positive widths. Full arrays use width one only.

The seven-query odd cubic matrix-predictor moment bound proves `sum rank(E)>7W` across 64 complementary patterns, so batches W=8,16,...,64 cannot improve on Hamming's maximum error rank W/8 within that degree/model. The conditional ordinary predictor and full basis boundaries already cost at least direct before repair; a useful continuation needs lower-cost shared prediction across row/address information, not further tuning of these boundaries or constant cubic coefficients. No strict saving, recursion, cyclic transform or proof speedup is established. No Rust runtime or lockfile changes; prior CPU acceptance retained, not rerun for standalone Python.

## Shift-frequency compression and rank-one inverse repair

The [new shift-frequency experiment](experiments/balanced-multicache/shift-frequency-fusion.md) removes the zero-character couplings, routes only cross terms among three active modes, and applies a six-pair rank-one inverse instead of an independent check/aggregate on those modes. The complete inverse uses **3,704 child calls and 683,409,408 logical field operations**, down 24.59% and 33.60% from the prior 4,912-call structured candidate. Two independent seeds each match all 8,388,608 final outputs and all 6,291,456 routed intermediate outputs against separate oracles. The original eight multicache files remain unchanged.

A matching/vertex-cover argument gives `sigma >= AW + 6Dr` for this three-query inverse schedule with ordinary charged components and separate literal paired endpoints. The explicit rank-seven matrix has a perfect matching and a 2,552-call floor, above 2,048 direct; further isolated endpoint tuning cannot pass under those assumptions. The seven-query Hamming inverse has exact spectral basis certificates for cubic and constant-defect predictors, but no executed seven-query route or saving. Joint address/row routing, changed repair or a many-query construction remain open. No runtime timing or proof-speedup claim; Rust runtime and locks unchanged, prior CPU validation retained without rerunning Rust checks for this standalone Python experiment.

## Balanced multicache: exact reproduction, saving gate still unmet

The [balanced multicache bundle](experiments/balanced-multicache/README.md) extends the directed single-cache rank obstruction, partitions 512 directed edges into 32 balanced rectangles, shares auxiliary planes, and uses pruned Walsh label mixing. Three complete candidates each match 8,388,608 independent outputs. The best uses 4,912 child-axis calls and 1,029,177,344 logical field operations versus 2,048 and 134,217,728 direct. No strict saving, cyclic integration, or new proving-time result follows. The original eight files are retained byte-for-byte, including the historical execution-environment status in the bundle README.

Subsequent owner-confirmed Apple Silicon CPU reproduction passed all three Python experiments with byte-identical regenerated JSON, and root and CPU integration Rust tests, formatting and strict Clippy. This is owner-reported validation, not independently collected local logs or a timing benchmark. The CPU integration used process-scoped `RISC0_SKIP_BUILD_KERNELS=1`; Metal kernels were not qualified. Runtime source and dependency pins are unchanged. Further work must jointly reduce charged and repair costs or change the geometry, not merely tune endpoint sharing.

## New partial-basis lower-bound certificate

The [seven-query basis-selection certificate](docs/paper-partial-basis-bound.md)
exhaustively checks all 128 subsets of query axes under the fixed-prefix,
one-check, separate-entry/exit model. Even with a free selector, the best
mandatory count is 112 child-axis calls, exactly equal to eight direct
14-axis transforms. For the previously executed five-selected variant,
mandatory calls are 116 and the real selector adds six to yield 122.
This rejects further axis-subset tuning **within that model**, not
joint label mixing, fused stages, or the paper's shared routing. No strict
saving template or new proving-time result follows.

## Latest finite-construction work

The [seven-query Hamming specialization](docs/paper-hamming-repair.md) uses
eight independent shift rows instead of the full complementary batch of 64.
Its exceptional sets partition all 128 query-sign patterns, and an exact
one-check repair handles both exceptional predictor values. This reduces the
required independent input batch eightfold at the same row shape; it is not
an eightfold runtime or peak-memory result.

Both complete ordinary-coordinate programs match all 131,072 output entries
of eight independent 16,384-point Walsh transforms. The partial-basis program
executes **122 child-axis calls**: 80 basis boundaries, 32 predictor calls,
four check calls and six selector calls. Direct transforms use **112**.
The ordinary comparator uses 330. These differ in batch and arity from the
older 808-versus-768 five-query control and must not be compared as absolute
costs for the same job. No new strict-saving template is admitted.

Two additional results make the remaining task more precise:

- A [single-fixed-product chirp bridge](docs/paper-chirp-bridge.md) expresses
  native cyclic evaluation, including fourfold expansion, with one fixed
  ordinary product, a negative fold and diagonals. It preserves the locked
  root and ordering without requiring a doubled-order root. This classical
  reduction supplies a single-product consumer interface for a future paper-derived
  fixed-convolution circuit; the certificate uses a quadratic product oracle.
- The [32-label one-check comparison](docs/paper-one-check-geometry.md)
  constructs a rank-seven charged matrix and closes the remaining rank-five
  cost allowance for the declared separate-endpoint schedule: its optimistic
  floor is 2,064 calls against 2,048 direct calls. Joint address mixing and
  fusion remain outside that rejection.

The executable scripts and raw certificates accompany each note. They report
exact finite arithmetic, not elapsed-time samples. No prover runtime, proof
format, dependency, existing timing dataset or performance claim changed.
An executable template with a strict saving for every required child width,
its recursion, and a sufficiently cheap fixed-convolution implementation are
still needed before a paper-derived complete-proof speedup can be measured.

## Restricted shared-cache rank and cut bound

The [exact 32-label certificate](docs/shared-cache-obstruction.md) gives a
rank--cut obstruction for one auxiliary bilinear source/destination cache per
label with monomial middle transfers and reciprocal free-edge support.
Bipartite off-diagonal support forces charged rank at least 16 of 32;
under the unchanged ordinary charged-kernel cost model this costs at least
18 child-axis calls per original input versus 16 direct, even before repair.
For the explicit rank-seven charged matrix, the 256-edge orthogonality
graph has an exact maximum cut of 160, leaving at least 96 undirected edges
outside any symmetric bidirectional one-cache subset.

An [exact directed three-cycle](results/shared-cache-certificate.json) verifies
that asymmetric routing escapes the bipartite premise but still fails the
small charged-call budget. The [standard-library checker](scripts/shared_cache_certificate.py)
is deterministic, with no large Fourier arrays or timing. These are
restricted-model results and do not establish a saving template, cyclic
accelerator or proof-time improvement. Joint address routing, asymmetric
edges, multiple caches and fused charged kernels remain separate work.

## Latest completed linear-kernel confirmation

The explicit `linear-passes` schedule combines coefficient tiling and shared
FRI powers. The [new complete-proof study](results/linear-passes.md) observes
**7.67%/8.72% median warm/fresh-HAL reductions** against SharedPowers at
65,536 rows and four threads. A separate direct original-CpuHal comparison
observes **53.16%/50.07% reductions**, or **2.135x warm speedup**.
These are paired observations, not multiplied historical ratios.

All **360 timed and 51 oracle/warmup proofs** verify. Timed and non-oracle
warmup seals match original CpuHal exactly; proof size and retained NTT/coset
field payload are unchanged. Fresh validation passed 56 root tests, 25
integration executions, formatting and strict all-target Clippy for both
packages. All seven schedules and the SharedPowers reference have CLI coverage.

The same-source warm-control ratio ranges 0.91799-1.12118.
The control spread and individual single-thread regressions prevent a robust
noise-adjusted 5% incremental claim. Native remains the default. The fixed
18-process protocol completed without further implementation tuning.

Measured source/driver commit:
`5615ff7db4f9e9fd79a165223e4f3cf06f72ed378dd3060c08ffb4d593ea4f63`.
The privacy-cleaned public source is [`a358dd7`](https://github.com/Aevumist/finite-fourier-lab/commit/a358dd7826fd5185249d24f21120d36747f6f76b83d091f3db1fc2670fef5af7).
Rust source, dependency pins, lockfiles, build settings and driver bytes
are unchanged; Cargo package repository metadata has been normalized.
The [privacy cleanup note](docs/history-privacy-cleanup.md) explains why
historical run identifiers and raw fingerprints remain as recorded.
The [raw study](results/linear-passes-linux-x86_64.json) retains every new sample,
process order and source/executable fingerprints. The four runtime source
files were recovered byte-for-byte against recorded hashes; tests and the
confirmation driver were reconstructed and validated. Previous unpublished raw
timing files were unavailable and were not reconstructed or reused.

The mathematical track still has **no strict finite saving or paper-derived
proof speedup**. Three independently checked notes and regenerated certificates
cover [Walsh-to-cyclic corrections](docs/paper-cyclic-bridge.md),
[odd-prime and jet screens](docs/paper-odd-prime-screen.md), and
[binary-carry deformation](docs/paper-carry-bridge.md). They use the pinned native
forward-root convention where applicable. Carry accounting includes known-zero
endpoint planes and smaller target height at unchanged packing capacity.
These results reject specific ordinary implementations, not all Fourier
circuits. A successful continuation still needs a strictly saving template
for every child width and a fully costed cyclic-transform route.

## Previous completed shared-powers checkpoint

The new conventional `shared-powers` HAL schedule has a separate
[complete-proof confirmation](results/shared-powers.md). Relative to the existing
Native implementation at 65,536 rows, final median warm reductions are 7.58% with
one thread and 5.50% with four; fresh-HAL reductions are 8.40% and 11.96%.
A direct four-thread comparison with original CpuHal measures 1.819x warm speedup.
All 360 timed and 51 warmup/oracle proofs in that final series verify; all candidate
and timed reference seals match the original upstream oracle exactly. Small
multithreaded results are variable, so Native remains the default and the new
schedule is explicit. No paper saving-recursion claim follows from this result.

The [raw study](results/shared-powers-linux-x86_64.json) preserves exploration,
final confirmation, both reference identities, noisy same-implementation controls,
method profiles, and source/build fingerprints. The added powers table is local
to one HAL call and costs 1 MiB of temporary field payload at the larger size.

The finite-template track compares paired routing, ordinary symmetric recurrence,
and a common-partial-basis recurrence, with the same one-check first-order
repair and fused whole correction. All three match all 262,144 Walsh output
entries exactly.
The default partial-basis control uses 808 axis calls, including 512 basis-boundary
calls; the ordinary recurrence uses 1,488 and paired routing uses 2,896.
Direct transforms need 768. All fail the saving gate. The recurrence controls
do not execute the rectangle program. Saving recursion and the cyclic-NTT
bridge are unfinished. See the [construction and results](docs/routed-template.md),
[factorization and restricted-model bound](docs/predictor-factorization.md),
[joint routing-cost and preprocessing limits](docs/endpoint-sharing.md),
[partial-basis ledger](results/paper-template.json),
[ordinary recurrence ledger](results/paper-template-symmetric.json),
[paired-route ledger](results/paper-template-routed.json),
[historical Hermite ledger](results/paper-template-hermite.json), and
[unchanged symbolic parameter budget](results/paper-template-budget.json).

The earlier conventional NTT and complete synthetic STARK measurements are
preserved. The new point-evaluation result above is a separate engineering step;
the finite-template work itself supplies no new complete-proof performance claim.

## Confirmed evidence

| Scope | Result | Evidence |
| --- | --- | --- |
| Five-query finite template | Exact outputs for all three strategies; default partial basis: 808 calls, 9,046,016 field operations, 3,260,436 logical payload bytes; strict gate fails | [Report](docs/routed-template.md), [partial ledger](results/paper-template.json), [ordinary ledger](results/paper-template-symmetric.json), [paired ledger](results/paper-template-routed.json) |
| Finite parameter checks | 156 small and 11,685 expanded schedules fail; a separate astronomical conditional call bound passes theta=3/4 without array execution | [Budget](results/paper-template-budget.json) |
| Serial polynomial pipeline | Native median speedups 5.071x, 5.531x and 4.986x at input logs 10/14/18; faster than Fused in every size/process pair | [Report](results/pipeline.md), [raw series](results/pipeline-linux-x86_64.json) |
| Complete synthetic STARK, Native | Six configuration medians: 1.502x–1.775x warm, 1.469x–1.746x fresh-HAL speedup | [Report](results/stark.md), [raw series](results/synthetic-stark-linux-x86_64.json) |
| Complete synthetic STARK, shared powers versus Native | At 65,536 rows: 7.58%/5.50% median warm reductions with 1/4 threads; 8.40%/11.96% fresh-HAL reductions | [Report](results/shared-powers.md), [raw study](results/shared-powers-linux-x86_64.json) |
| Complete-proof controls | Fused also gives substantial gains; coset-only gives about 1.2%–1.3% median warm speedup, with variable four-thread observations | [Ablations](results/stark.md#ablations-what-supplies-the-proof-improvement) |
| Proof bytes | Unchanged: 113,380 bytes at 8,192 rows; 145,764 bytes at 65,536 rows | [Size, verification and memory](results/stark.md#proof-size-verification-and-memory) |

The historical Native proof series contains 30 independent serial processes, 600 timed proofs and
60 warmup proofs. Every generated proof verifies. All 600 timed proofs and 30
candidate warmup proofs equal their corresponding verified baseline warmup seal.
Those historical series retain all raw samples and exact source/build fingerprints.

## Historical shared-powers implementation and validation

The new point-evaluation and measurement changes passed 56 root tests and 13
integration test executions, formatting, and all-target strict Clippy for both
packages. The new independent arithmetic tests cover equal/general extension
points, zero/one/minus-one, reordered and repeated IDs, one/four-thread chunking,
fallbacks, and invalid-input rejection before output mutation. The four schedules
available in that historical checkpoint are covered by complete-proof rejection and exact-seal tests. The separate profiler
keeps instrumentation out of ordinary benchmark timings.

The preceding finite-template change passed 56 root Rust tests, formatting, and
strict Clippy. The release CLI executed and verified all three strategies with the
same seed and source fingerprints. Tests also cover the default CLI strategy,
a second seed, independent predictor/correction and changed-basis oracles, all query-sign patterns,
exact arithmetic/movement/storage ledgers, multi-column endpoint/product
mappings, width-one/width-two conjugation, exhaustive smallest-basis cancellation, and invalid buffer/argument
rejection. The unchanged Python budget and its earlier search/certificate
evidence remain applicable only to their declared symbolic schedule. No integration source
or dependency was changed for that finite-template research step.

The [integration package](integration/README.md) uses the actual pinned prover
and verifier, including Merkle commitments and DEEP/FRI. The candidate HAL is
selectable as Native, Fused, coset-only, shared powers, parallel mixing, FRI powers
or combined linear passes. Native/Fused preserve upstream native
ordering and row-parallel expansion/evaluation boundaries. Coset-only delegates
both NTT operations entirely to unmodified CpuHal.
Shared powers keeps the Native NTT path and changes arbitrary point evaluation.
The three linear-work schedules build on it and replace their declared mixing
and/or FRI operations. Current validation appears at the top of this file.

Native is selected from its clear pipeline result and confirmed complete-proof
improvement over upstream. The proof ablations do not establish a robust 5%
Native-over-Fused advantage across configurations; Fused remains a useful control.

The earlier proof checkpoint passed 39 root tests and 4 integration tests, plus
formatting and strict Clippy for both packages. Its integration tests cover all candidates with exact valid seals,
wrong root/length, corrupt seals and invalid-product rejection. No dependency or
unsafe block was added in this continuation. Independent reviews found no
correctness blocker, source mismatch or numerical-summary discrepancy.

The pipeline measured source commit is
`5d7699d8820bad0942ef951d2a16d551e4f85223abd0f2d38dfd6ee083661167`.
The complete STARK measured source commit is
`bd3774a85885c41b42b9276939fc8484dd19fc2d9e60a9ffbfab7759a0225870`.
Reporting changes for those historical series do not change their measured source.
The newer point-evaluation series identifies its own exact source and executable
hashes. The paper implementation remains a separate executable outside the HAL.

## Remaining research

Two additional structural checks now constrain the next candidate. On the
32 odd directions in six dimensions, a charged rank r leaves at least N-r
active source and destination labels. Under separately executed literal
endpoints and the earlier schedule with two ordinary check transforms per
label, total calls per input are at least 12+r; an eleven-label certificate
forces r>=5, above the direct 16-call threshold before correction. That
numerical rejection does not apply unchanged to the current one-check repair.
The rank certificate remains valid. Separately, a free-edge triangle
prevents one cached auxiliary bilinear convolution per source/destination
from making every middle transfer monomial. These are restricted-model
proofs, not executed Fourier templates or general impossibility results.

1. Find and execute a finite paper template with an actual strict saving. The
   implemented q=2 route's charged-common-transform budget has a specific
   obstruction; merely tuning more instances of that schedule is insufficient.
2. Implement the admitted template's recursion, then the cyclic-NTT convolution
   bridge. A numerical planner or symbolic budget certificate does not execute
   these algorithms.
3. Use the existing conventional operator and STARK evidence as comparison
   baselines. The new profile identifies LDE and hashing as substantial remaining
   work, but no further savings are measured. Actual zkVM/application workloads,
   ARM, SP1 and GPU remain separate work.

This circuit proves a committed multiplication trace for fixed public operands.
It does not establish zkVM, Groth16, production-security or witness-masking
results. Retained-cache bytes are field-buffer payload, not process RSS. No
proof-size reduction or hardware-independent speed guarantee is claimed.
