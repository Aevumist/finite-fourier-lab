# Finite Fourier Lab

Reproducible experiments with exact finite-field Fourier transforms, starting
with the BabyBear NTT used by RISC Zero.

The lab separates two questions: what the finite-Fourier paper's construction
requires, and which conventional kernel changes improve practical NTT runtime.
The original experiments use pinned BabyBear arithmetic; the WHIR studies use pinned KoalaBear arithmetic. Both use exact comparisons.

This is an independent project, unaffiliated with OpenAI, RISC Zero, or Succinct.

**Latest WHIR research (KoalaBear):** [committed codeword row reuse](experiments/stir-transpose/codeword.md) removes the standalone dense STIR weight transform from its post-commit sumcheck consumer. In exact synthetic quintic-extension C experiments, paired median post-round-0 arithmetic-chain time falls by 12.99% for the core hybrid and 29.98% for the compress all-row route against strong dense controls. All 216 timed results match; all 42 count records reproduce. The core uses complete encoded matrices; compress uses selected-row oracles. Encoding, Merkle hashing, grinding and whole-proof costs are excluded. The pinned Ziren host integration remains unimplemented. This is conventional exact algebra, not the paper's saving recursion.

**Earlier WHIR arithmetic:** [transposed sparse evaluation](experiments/stir-transpose/README.md) and [persistent reciprocal spectra](experiments/stir-transpose/persistent.md) compare sparse FFT, rational series and joint short-filter lifting. Core favors sparse FFT; compress favors the joint cached route. The latter's roughly 20% inverse-output arithmetic saving gate applies to the standalone model, not the new codeword consumer. Do not optimize a transform that can be removed.

**Catalytic-network barrier:** [conditional saving and independent-role volume](experiments/catalytic-frames/README.md) records a conditional positive call budget at 23 axes, not a completed saving template. Even the smallest positive-budget profile in the declared independent-role schedule requires about 18.35 TB of input at four bytes per element, before workspace; the scalar toll separately rules out practical sizes. No full positive-saving transform was executed.

**Latest linear-kernel measurements:** the [new confirmation series](results/linear-passes.md)
observes **7.67% less warm proving time** and **8.72% less fresh-HAL time**
than SharedPowers at 65,536 rows with four threads. A separate original-CpuHal
comparison observes **53.16% less warm time (2.135x speedup)**. All 360 timed
proofs and 51 oracle/warmup proofs verify; every non-oracle seal matches exactly.
Same-source controls are noisy, so these are descriptive measurements rather
than a robust noise-adjusted 5% incremental claim. The explicit `linear-passes`
schedule uses conventional coefficient tiling and FRI power reuse; Native
remains the default. The dataset is newly generated after exact core-source
recovery, with all raw samples and current provenance retained.

**New FRI arithmetic research:** [cross-round checkpoint reuse and bounded wide folding](experiments/fri-wide-fold/README.md) rejects three literal checkpoint schedules against the stronger coefficient-domain control. The wide-integer fold observes 3.56x isolated four-thread speedup at n=65,536, but only 3.27% in the full standalone FRI arithmetic sequence. All timed outputs match. An uncompiled Rust trial overlay is available for isolated validation; no new full-proof measurement.

**New DEEP pipeline research:** [cached block evaluations](experiments/deep-block-reuse/README.md) remove a redundant scan when preparing parallel synthetic-division boundaries, including distinct multiple poles. The standalone C experiment observes 13.33% fewer field operations versus whole-power-table serial division at n=65,536 (one-pole combinations), but only 2.17% lower median four-thread time versus the stronger blocked-serial baseline. The separate (3,1) pole workload has an 11.15% median increment. All 450 timed calls match; no Rust HAL or full-proof measurement.

**New check-polynomial pipeline research:** [reuse of the inverse-DIF split](experiments/check-split-reuse/README.md) avoids re-evaluating one known coset, retaining both complete coefficient and expanded-evaluation outputs. The exact standalone C experiment saves 18.03% of field operations at n=65,536 and observes 2.76% lower median time against the similarly grouped full-lane control (6.99% at n=8,192); all 180 timed calls match. No new Rust HAL or full-proof measurement. This is classical intermediate reuse motivated by the paper, not its saving recursion.

**Latest repair research:** [coded correlated-image synthesis](experiments/coded-repair/README.md) proves a 20-call optimum for single-image Clifford routing and executes a 19-call coded helper circuit, optimal under coset-homogeneous linear mixing. The broader query model has an 18-call lower bound. Full prediction/repair is exact but the additional arithmetic outweighs the saved call at tested widths; no strict complete-transform or proving-time saving.

**Earlier whole-predictor experiments:** [Fano block routing and unbalanced character frames](experiments/fano-block-frame/README.md) replace three full pencils with whole-line cross-slot routing and a new rank-one-error cubic predictor. Exact block rank reduces an inferior full route from 1,893 to 1,669 calls (direct 480). The new four-row predictor alone needs 26 calls rather than 28, but complete correction raises the total to 42. A coefficient-flattening bound proves the scoped 26-call predictor optimum. Exact full array verification, no complete-transform or proving-time saving.

**Earlier paper-inspired routing experiment:** [Lagrangian caches and cross-side spectral fusion](experiments/lagrangian-fusion/README.md) execute a new source/destination Fourier cancellation across slope classes. On identical width-two restricted inputs the full pencil uses 180 versus 188 calls (direct 64), and on a restricted D=8 case uses 346 versus 380 (direct 120). The dense control regresses. Coupled signed-class rank and endpoint bounds reject three full pencils in 650 native-scale profiles, while leaving necessary budget headroom for lower-stage joint operators. Exact arithmetic and reproduction only; no strict saving or proving-time claim.

**Earlier finite-field certificates:** [cyclic phase rigidity and coarsened auxiliary subspaces](experiments/cyclic-rigidity/README.md) explain why a low-rank diagonal Walsh wrapper does not directly handle the cyclic phase and identify a charged-only shared-subspace budget outside the earlier class-channel bound. A verified third-party scaled H8/2 control lowers Walsh arithmetic, not cyclic NTT or proving time. The [direct cyclic consumer](experiments/cyclic-uprooting/README.md) is exact but its declared residual network exceeds the native arithmetic budget even with free Walsh at the relevant scales.

**Previous complete paper-derived construction:** [persistent mixed-basis pencils and the general grouped-rank obstruction](experiments/persistent-pencil/README.md) execute a full seven-query predictor and repair at 9,100 calls versus 11,148 with closed routes, still above the ordinary 6,284 and direct 3,072. A general signed-matrix rank identity excludes residual charged savings for all fitting matrices in the canonical class-channel model. A separate constant-weight geometry rank/support certificate identifies a low charged rank but a large literal endpoint span. No strict saving or proof-time improvement follows.

**Earlier one-sided construction:** [one-sided Walsh and joint charged/free plane routing](experiments/one-sided-walsh/README.md) reuse both endpoint planes across charged and free traffic. The reoptimized rank-one complement route executes 1,216 width-two calls (direct 1,024; ordinary factored control 1,120) and 268,435,456 logical field operations at the former paired scalar volume. Exact width-one/two results and a grouped-rank/endpoint cost optimum are recorded. No strict saving or proof-time improvement follows.

**Earlier syndrome-predictor construction:** [syndrome predictors and joint rank budget](experiments/syndrome-predictor/README.md) give a seven-term constant-defect cubic and a separately conditioned packed schedule with 112 child calls, equal to direct. Exact array reproduction and a restricted-model rank-conservation proof explain why the common-eigenbasis prediction/repair approach cannot save calls. No strict saving or proof-time improvement follows.

**Earlier packed-repair construction:** [conditional eigenspaces and packed multi-check repair](experiments/packed-repair/README.md) reduce the seven-query candidate to 116 child calls (direct 112), and execute a compact nine-query three-check batch at 299 calls (direct 288). Exact output and sparse inverse checks pass; uniform positive-width budgets and an odd cubic predictor rank bound are proved. No strict saving or proof-time improvement follows.

**Earlier shift-frequency construction:** the [shift-frequency rank-one inverse](experiments/balanced-multicache/shift-frequency-fusion.md) executes the complete routed program with 3,704 child calls versus the previous 4,912 and direct 2,048. Two full synthetic batches and independent cross-term oracles match exactly. A matching bound rejects the declared three-query separate-endpoint schedule; the seven-query inverse has a spectral certificate only. No strict saving or proving-time improvement follows.

**Balanced multicache:** the [reproducible experiment](experiments/balanced-multicache/README.md) matches 8,388,608 exact outputs in each of three candidates; the best still needs 4,912 child calls versus 2,048 direct. Subsequent owner-confirmed CPU reproduction passed; no paper-derived proof speedup is established. See the [checkpoint](CHECKPOINT.md) for validation scope.

**Earlier finite-construction work:** the [seven-query Hamming repair](docs/paper-hamming-repair.md)
reduces the independent input batch from 64 rows to eight at the same row
shape. Two complete programs exactly recover all 131,072 Walsh outputs; the
partial-basis program still needs 122 child-axis calls against 112 direct.
A [single-fixed-product bridge](docs/paper-chirp-bridge.md) also reduces native
cyclic evaluation to one ordinary fixed convolution, with explicit native
ordering and finite cost thresholds. The paper's fast convolution primitive
is still missing. A [new one-check geometry certificate](docs/paper-one-check-geometry.md)
closes a previously unresolved cost comparison for the declared 32-label
schedule. These are exact constructions and scoped costs, with no new runtime
or complete-proof speedup claim.

**Executed five-query controls:** three [exact implementations](docs/routed-template.md)
use one-check first-order repair and fused whole correction. The default
common-partial-basis control needs **808 shorter-axis calls and 9,046,016 field operations**, including
both basis boundaries. The ordinary symmetric comparator needs 1,488 calls and
14,882,816 operations; the paired route needs 2,896 calls and 40,769,776 operations.
All independent outputs match Walsh exactly. Direct still needs only 768 calls,
so none passes the saving gate. The two recurrence variants are ordinary-kernel
controls, and these are operation counts, not runtime speedups. See the
[factorization and model limits](docs/predictor-factorization.md) and
[joint endpoint costs and preprocessing limits](docs/endpoint-sharing.md).
Saving recursion and a useful cyclic-NTT bridge remain unfinished. Exact checks
now document a [Walsh-to-cyclic correction bridge](docs/paper-cyclic-bridge.md),
[odd-prime and jet-packing screens](docs/paper-odd-prime-screen.md), and a
[binary-carry deformation bridge](docs/paper-carry-bridge.md). Their identities
and declared cost models do not supply a strict saving or proof-time gain.

**Confirmed complete-proof result:** the [synthetic STARK series](results/stark.md)
finds 1.50x–1.77x median warm speedups and 1.47x–1.75x fresh-HAL speedups across
six Native workload/thread configurations. All 600 timed proofs verify and match
the upstream seal exactly; proof size is unchanged. This measures a complete
synthetic core STARK, not zkVM execution or an application proof.

**Previous incremental proof result:** the [shared-powers study](results/shared-powers.md)
measures an additional 7.58% warm time reduction over Native at 65,536 rows with
one thread, and 5.50% with four threads. The four-thread fresh-HAL reduction is
11.96%. A direct fresh comparison with original CpuHal measures 1.819x warm
speedup. All final 360 timed proofs verify and match exactly. This is conventional
sharing of polynomial evaluation powers; small multithreaded results are variable,
so `shared-powers` is explicit and Native remains the default.

The [native-order polynomial pipeline](results/pipeline.md) separately measures
4.95x–5.63x speedups across three sizes and three serial processes. Native beats
fused radix-4 throughout that pipeline series. The [STARK integration](integration/README.md)
retains Native, Fused, coset-only, shared-powers and three linear-work schedules
for comparison. See
[the current checkpoint](CHECKPOINT.md) for validation and remaining work.

The [reusable-plan comparison](results/planned.md) found a **3.27x–3.44x warm
forward speedup** at length 1,048,576 across three serial Linux x86_64 runs.
Inverse speedup was 2.67x–2.73x. This is conventional cached-twiddle NTT
engineering; it remains O(n log n) and is not a full-proof measurement.

The [initial Newton–Toeplitz control](results/README.md) was slower throughout
its run. It uses four ordinary NTTs of length 2n and does not implement the
paper's saving recursion. See [the construction and cost analysis](docs/paper-vs-kernel.md)
for the missing steps and a reproducible, bounded parameter screen.

## What runs today

- Exact natural-order forward and normalized inverse BabyBear NTT adapters.
- A reusable direct NTT plan with both direction tables and no application-time
  workspace allocation.
- Native-order radix-2 and fused radix-4 plans with skipped expansion levels,
  plus a five-variant complete polynomial-pipeline comparator.
- Genuine synthetic STARK generation and verification through the pinned CPU
  HAL, with seven selectable candidates and explicit SharedPowers/Native/upstream references
  in fixed Rayon pools, plus a separate method-level locating profiler.
- A reusable, forward-only Newton–Toeplitz research control.
- A complete one-level five-query Walsh template with actual shared routing,
  exact arithmetic/storage accounting, and a separate strict recursion-budget checker.
- Exact cyclic-bridge, odd-prime and binary-carry certificates with explicitly
  scoped cost models and reproducible JSON reports.
- A complete Hamming-compressed seven-query repair experiment, a one-product
  native cyclic bridge certificate, and a one-check geometry cost certificate.
- Dense-DFT, basis-vector, larger differential, convolution, and input-validation tests.
- A serial-batch benchmark with raw samples, setup cost, warm/cold application
  timings, logical buffer sizes, and a radix-2 operation-count model.

The upstream baseline pins `risc0-zkp = 3.0.6` and `risc0-core = 3.0.2`, matching
the core packages selected by RISC Zero SDK tag `v3.1.0`. Core and polynomial
benchmarks are serial. The separate integration package exercises the production
CPU HAL's Rayon scheduling and complete synthetic core STARKs. Actual zkVM
receipts, GPU kernels and SP1 remain outside these measured workloads.

## Run

Use Rust 1.100 or newer. Initial validation used Rust 1.100.1 on Linux x86_64.
An ordinary host Rust toolchain is sufficient; no RISC Zero guest toolchain,
GPU, account, API key, or private input is needed.

```sh
git clone https://github.com/Aevumist/finite-fourier-lab.git
cd finite-fourier-lab
cargo test --locked
cargo run --release --locked --bin paper-template -- --predictor partial --seed 20261203
cargo run --release --locked --bin paper-template -- --predictor symmetric --seed 20261203
cargo run --release --locked --bin paper-template -- --predictor routed --seed 20261203
python3 scripts/paper_template_budget.py --include-paper-bound
cargo run --release --locked --bin ntt-compare -- \
  --min-log 4 --max-log 16 --repeats 11 --batch 4 \
  --output results/planned-run-1.json
```

The output file must not already exist. Omit `--output` to write JSON to stdout.
Run `ntt-compare --help` for parameters. It checks a 512 MiB logical field-buffer
budget and caps `max-log` at 20. The original control benchmark remains available
as `ntt-bench`, with its own `max-log` cap of 22. These are benchmark resource
limits. The mathematical control supports powers of two up to 2^26 because its
convolution needs a root of order 2n. The direct NTT's field limit is 2^27.

## Use a plan

```rust
use finite_fourier_lab::{FieldElem, Fp, PlannedNtt};

fn main() -> Result<(), finite_fourier_lab::TransformError> {
    let plan = PlannedNtt::new(1024)?;
    let mut values = vec![Fp::ONE; 1024];
    plan.forward(&mut values)?;
    plan.inverse(&mut values)?;
    Ok(())
}
```

Both methods consume and produce natural-order values; inverse normalization is
included. Construction retains 8(n−1) bytes of field-buffer payload for the two
tables. Reuse the plan when appropriate; the smallest cold cases can be slower
than upstream. This BabyBear plan does not implement all generic upstream
signatures, expansion modes, or extension-field operations.

## Read the comparisons

In `ntt-compare`, `planned_over_upstream_*_ratio` is **planned time / upstream
time**, so values below 1 are faster. The [human-readable report](results/planned.md)
instead uses its reciprocal, **upstream time / planned time**, for speedup.
Warm and cold durations cover a whole serial batch; setup constructs one plan
containing both direction tables. Raw samples and all three confirmation runs
are retained. The report defines the paired aggregation and its limitations.

## Read the original control result

`control_over_upstream_warm_ratio` is **control time / upstream time**:
values above 1 mean the control is slower. `upstream_warm_batch`,
`control_warm_batch`, and `control_cold_batch` each time the complete serial batch.
`control_plan_setup` times one reusable plan construction, independent of batch
width. Inputs are deterministic synthetic field elements and both paths receive
the same inputs.

The warm comparison includes each adapter's bit reversal, internal copies,
pointwise products, and diagonal scalings. Both exclude the identical input reset.
The control's cold timing additionally includes one fresh plan and one workspace
allocation. The separate plan-setup measurement excludes workspace allocation.
Deallocation is outside the timers.
Here "cold" means a fresh plan/workspace, **not** a flushed CPU cache or a new
process. Warm measurements alternate execution order.

Memory figures count owned field-buffer payload only. They are not process RSS
or peak prover memory. Butterfly counts are a reference radix-2 model, not
hardware instruction counts.

See [the method and exact identity](docs/method.md),
[the measured smoke result](results/README.md), and
[the paper applicability analysis](docs/paper-vs-kernel.md). A result on this
control does not establish a performance bound for other constructions from the paper.

## Research direction

1. Construct a runnable paper template that passes the finite saving inequality.
   The implemented shared-routing instance supplies a complete correctness and
   cost reference; its q=2 charging schedule cannot win by adding more pencils.
2. Implement the admitted template's recursion and the convolution/Toeplitz
   route to cyclic transforms, with complete arithmetic and workspace costs.
3. Compare a correct cyclic candidate with the existing operator and complete
   STARK baselines. Further conventional proof-phase profiling and actual zkVM
   workloads are separate engineering work, not prerequisites to paper reproduction.

The KoalaBear WHIR arithmetic studies are standalone; real Ziren host integration, SP1, GPU kernels, actual zkVM integration and the new saving recursion remain future work. For the next mathematical study, profile unavoidable interleaved Reed–Solomon encoding and explore exact joint/cross-round operators with fully charged residual and workspace costs. The experimental CPU HAL wrapper and synthetic core STARK
have passed complete-proof performance confirmation on the measured synthetic
circuit. No proof-size reduction follows from replacing an NTT with an equivalent
kernel.

## Public data only

The benchmark collects an allowlisted report: OS/architecture, compiler version,
public dependency versions, numeric run settings, timings, and logical costs.
The compiler identity is captured from Cargo's selected compiler at build time;
only validated, bounded version, commit-hash, and date tokens are embedded. Missing
or noncanonical compiler metadata is reported as `null`.
It does not collect hostnames, usernames, environment variables, Git configuration,
working paths, source inputs, credentials, or application data. Local results are
ignored by default; review an individual result before choosing to publish it.

## License

Original code and documentation are available under either the
[MIT license](LICENSE-MIT) or the [Apache License 2.0](LICENSE-APACHE), at your option.
Dependencies retain their own licenses. See [sources and attribution](docs/method.md#sources).
