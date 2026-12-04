# Complete synthetic STARK measurements for linear proof kernels

The explicit `linear-passes` schedule combines coefficient tiling and FRI
challenge-power reuse. In this new confirmation series, at **65,536 rows and
four threads**, its observed median complete-proof time reduction is
**7.67% warm** and **8.72% with a fresh HAL** relative to unchanged
SharedPowers. The actual median-ratio pairs are **104.393 ms ->
96.391 ms** warm and **104.242 ms -> 95.157 ms** fresh.

A separate direct comparison with the original unmodified CpuHal observes
**53.16% less warm time (2.135x speedup)** and **50.07% less fresh-HAL
time**. Its warm pair is **197.103 ms -> 92.314 ms**. These are direct
paired observations, not multiplied historical ratios.

The same-source controls are noisy and overlap some incremental observations.
This series does not establish a robust, noise-adjusted improvement of at least
5% over SharedPowers, a narrow confidence interval, or a hardware-independent
speed guarantee. Native remains the default; all new schedules are explicit.

These are conventional scheduling and repeated-work optimizations. The
finite-Fourier paper still has no implemented strictly saving finite template,
saving recursion, or paper-derived proof-time improvement in this repository.
The workload is a public synthetic core STARK, without zkVM execution,
application integration, recursion, Groth16 wrapping or witness blinding.

## Evidence origin

This dataset was generated anew on 2026-12-04 after recovery of the four runtime
source files. Those files match their previously recorded SHA-256 values.
The prior unpublished working directory and original timing files were no
longer available. Reconstructed CLI/profile tests and the serial confirmation
driver were validated again. **No previous raw timing samples were reconstructed,
reused, combined with this run, or substituted for missing observations.**

The [raw study](linear-passes-linux-x86_64.json) contains all eighteen complete
process reports, every timing sample, exact source and executable hashes,
process order, timestamps, and all aggregation results. This report describes
that new dataset only. The older published Native and SharedPowers studies
remain separate historical records with their own raw data.

## Implementation and preserved contracts

The pinned upstream [CPU HAL][cpu] parallelizes polynomial mixing by output
combination row. This synthetic circuit has one combination, leaving its
independent coefficient work largely serial. The replacement splits each
combination into **1,024-coefficient tiles**, parallelizes those tiles, and
preserves polynomial accumulation order and existing output values. It validates
actually accessed inputs before mutation and retains upstream behavior for
ignored combination IDs, extra routing/input tails and an incomplete output row.

Upstream FRI folding repeatedly generates the same sixteen extension-field
challenge powers. The replacement builds one **16-entry power array per call**,
omits the first unit-weight multiplication, and processes independent output
indices in **256-position chunks** over safe, disjoint component-plane slices.
It preserves upstream four-bit-reversed fold indexing and the four-plane output
layout. Empty folds remain valid. No challenge state persists across calls.

The implementation is in [linear.rs](../integration/src/linear.rs), selected by
[hal.rs](../integration/src/hal.rs). `parallel-mix` and `fri-powers` retain the
individual components as explicit controls; `linear-passes` combines them.
All three build on SharedPowers. The same-executable `shared-powers` timing
reference delegates mixing and FRI to the original upstream implementation.
NTT paths, circuit, parameters, transcript, verifier and proof statements are
unchanged. No dependency or unsafe code was added.

## Fixed confirmation protocol

The [driver](../scripts/confirm_linear_passes.py) runs six predefined cases in
three serial process rounds. Case order rotates by one position each round.
Every process uses five samples per backend in each warm/fresh group and the
public seed `20261203`; the executable alternates backend order internally.
The full eighteen-process protocol completed without early stopping or sample
selection. Source, driver and executable fingerprints were checked before and
after each process and at finalization.

Each table entry is the median of three within-process candidate/reference
median-time ratios. Ranges are descriptive observations, not confidence
intervals. A ratio below one favors the candidate.

| Rows | Threads | Reference | Warm ratio, median (range) | Warm reduction | Fresh-HAL ratio, median (range) | Fresh reduction |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 8,192 | 1 | SharedPowers | 0.97022 (0.93610-0.97828) | 2.98% | 0.97734 (0.95652-1.02450) | 2.27% |
| 8,192 | 4 | SharedPowers | 0.89703 (0.89512-0.92999) | 10.30% | 0.90497 (0.82222-0.92221) | 9.50% |
| 65,536 | 1 | SharedPowers | 0.98088 (0.97577-1.01922) | 1.91% | 0.97724 (0.96670-0.98473) | 2.28% |
| 65,536 | 4 | SharedPowers | 0.92335 (0.90135-0.96279) | 7.67% | 0.91285 (0.88035-0.94777) | 8.72% |
| 65,536 | 4 | Original CpuHal | 0.46836 (0.45742-0.52430) | 53.16% | 0.49927 (0.49261-0.52335) | 50.07% |

Actual process pairs corresponding to each median warm ratio are:

| Rows | Threads | Reference | Reference warm, ms | Candidate warm, ms | Saved, ms |
| ---: | ---: | --- | ---: | ---: | ---: |
| 8,192 | 1 | SharedPowers | 29.047 | 28.182 | 0.865 |
| 8,192 | 4 | SharedPowers | 14.598 | 13.095 | 1.503 |
| 65,536 | 1 | SharedPowers | 259.037 | 254.083 | 4.954 |
| 65,536 | 4 | SharedPowers | 104.393 | 96.391 | 8.002 |
| 65,536 | 4 | Original CpuHal | 197.103 | 92.314 | 104.789 |

The original-reference fresh pair is **197.523 ms -> 98.617 ms**. Do not
mix absolute durations from different comparison processes to form new ratios.
This series measures the combination directly and does not isolate the extra
contribution of mixing over an FRI-only reference. Component effects are not
added or multiplied.

## Noise and limits

SharedPowers-versus-itself warm ratios are
`0.96406, 0.91799, 1.12118`;
the median is **0.96406**, with range
**0.91799-1.12118**. Fresh-HAL controls have median
**0.94276** and range **0.93895-1.10530**.
These controls should ideally be near one; their spread and apparent gain from
identical code show material execution noise. They are not an optimization.

Both four-thread candidate sizes improve in all three processes, but the control
spread prevents treating the incremental percentages as precise effects.
Single-thread median increments are small; one large single-thread warm process
and one small single-thread fresh process regress. No builds, tests or heavy
research scripts were launched concurrently by this experiment. CPU affinity
and external load were not controlled. No additional tuning or favorable-run
replacement followed this confirmation.

## Timing boundaries

Warm runs follow an actual verified complete proof for each timed backend.
Fresh runs construct the HAL and on-demand caches inside the timer. Both include
allocations, buffer copies, commitments, constraint evaluation, DEEP/FRI and
seal generation, including local power tables.

Fixture generation, expected operand-root preparation, verification, exact seal
comparisons and final returned seal/HAL destruction are outside the timer.
Fresh HAL does not imply CPU-cache flushing. The separate profiling executable
is used by correctness tests but is absent from the ordinary benchmark's timing.
No new method-level profile dataset is claimed in this confirmation.

## Correctness, memory and validation

All **360 timed proofs, 18 upstream oracle proofs and 33 other warmup proofs**
verify: **411 complete proofs**, including **51 oracle/warmup proofs**. Every
timed and non-oracle warmup seal equals the independently generated original
CpuHal seal exactly. Proof bytes remain **113,380** at 8,192 rows and **145,764**
at 65,536 rows. There is no proof-size reduction.

Retained NTT/coset field payload remains **376,808** and **3,014,632 bytes**,
respectively. SharedPowers' existing local evaluation table uses `16n` temporary
field bytes. The FRI helper uses a 256-byte field-power array and sixteen
machine-word offsets, without an output-sized temporary. Mixing retains its
existing call-local power vector. Allocator and Rayon metadata, full proof
buffers and process RSS are outside these field-payload counts; RSS was not
measured.

Fresh repository validation passed **56 root Rust tests**, **25 integration
test executions**, formatting, and strict all-target Clippy for both packages.
Direct arithmetic tests cover one/four threads, zero/one/minus-one and dense
extension challenges, nonzero outputs, partial chunks, ignored routing/tails,
empty folds and invalid shapes before output mutation. Full-proof tests cover
all seven schedules, wrong roots and lengths, corrupted seals and invalid
products. Reconstructed CLI tests cover all schedules and the SharedPowers
reference. Profile tests require the changed phases and consistent proof size.

## Source and reproduction

Measured source and driver commit:
`5615ff7db4f9e9fd79a165223e4f3cf06f72ed378dd3060c08ffb4d593ea4f63`.

Privacy-cleaned public source: [`a358dd7`](https://github.com/Aevumist/finite-fourier-lab/commit/a358dd7826fd5185249d24f21120d36747f6f76b83d091f3db1fc2670fef5af7).
A later privacy cleanup changed commit identity records and repository URLs.
Rust source, dependency pins, lockfiles, build settings and the confirmation
driver are unchanged. The root Cargo manifest differs only in its package
repository URL, so the entire source-tree hash is no longer identical to
the measured tree. Raw `git_head`, source/executable fingerprints and all
timing samples remain exactly as captured, without relabeling the run.
See the [privacy cleanup note](../docs/history-privacy-cleanup.md).

The raw study records every measured Rust/Cargo file SHA-256, the driver hash,
and executable SHA-256. All required source files were committed before the
run, and their bytes match that commit. Later documentation/report commits do
not change the measured source. The release build used pinned lockfiles,
Rust 1.100.1, thin LTO and one codegen unit on Linux x86_64. UTC start/end times
are recorded in the raw study; the reporting date uses Asia/Shanghai.

```sh
cargo test --locked
cargo fmt --check
cargo clippy --locked --all-targets -- -D warnings
cargo test --manifest-path integration/Cargo.toml --locked
cargo fmt --manifest-path integration/Cargo.toml --check
cargo clippy --manifest-path integration/Cargo.toml --locked --all-targets -- -D warnings
cargo build --manifest-path integration/Cargo.toml --release --locked --bins
python3 scripts/confirm_linear_passes.py --output results/my-linear-study.json
```

Choose a fresh output name. The driver preserves a Git-ignored `.partial`
checkpoint after each completed process and rejects existing output/partial
files. It validates every proof report before accepting the aggregate.
Only public deterministic fixtures, settings, timings, logical sizes and coarse
platform/compiler metadata are recorded; no machine paths or private inputs
are part of the published evidence.

[cpu]: https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/hal/cpu.rs
