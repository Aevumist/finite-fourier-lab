# Incremental complete-proof savings from shared evaluation powers

The new `shared-powers` schedule reduces measured complete synthetic STARK
proving time relative to the already optimized Native HAL. In the final source
confirmation at 65,536 rows, median warm time reductions are **7.58% with one
thread** and **5.50% with four threads**. Fresh-HAL reductions are **8.40%** and
**11.96%**, respectively. All proof bytes remain identical to the independent
original upstream proof.

A separate direct comparison at 65,536 rows and four threads measures **1.819x
warm speedup over unmodified CpuHal**, or **45.02% less proving time**. This is a
new paired measurement, not a product of this result and historical speedups.

These are public synthetic core STARK proofs. They do not establish application,
zkVM, recursion, Groth16, witness-masking, or production-security performance.
The improvement is conventional sharing of polynomial evaluation powers. It does
not implement the finite-Fourier paper's strict-saving template, saving recursion,
or cyclic-NTT bridge.

## What changed

The pinned prover evaluates sixteen check polynomials at the same extension-field
point. The original CPU method independently generates the same sequence
`1, x, x^2, ...` for every polynomial. The new method creates one local powers
table and reuses it in independent dot products:

\[
p_j(x)=\sum_{i=0}^{n-1} a_{j,i}x^i.
\]

The coefficient rows stay independent. Only the common point and its powers are
shared; arbitrary and repeated polynomial IDs retain their requested output order.

The fixed rule uses this path for at least two requests, length at least 1,024,
and identical points throughout the call. Power generation uses at most the
current Rayon thread count of chunks, with each chunk seeded by the appropriate
`x.pow(offset)`. Short, singleton, empty, or heterogeneous-point calls use Horner
evaluation. Existing Native, Fused, and coset-only schedules retain their original
point-evaluation implementation.

For `q` equal-point evaluations, the expensive extension multiplications used to
generate powers fall from approximately `q*n` to `n`, plus bounded chunk-seeding
work. Dot products, table initialization, allocation, synchronization, and table
destruction remain inside the proof timer. This arithmetic reduction is not a
runtime prediction; the complete-proof measurements below include those costs.

The relevant upstream contract is
[`prover.rs`](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/prove/prover.rs),
where the check-polynomial call builds identical evaluation points, and
[`hal/cpu.rs`](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/hal/cpu.rs),
which implements the original power loop. These paths are pinned to the revision
recorded in the packaged `risc0-zkp 3.0.6` source.

## References and timing boundaries

`--reference native` compares against the previous optimized HAL. The default
`--reference upstream` retains the original unmodified CpuHal comparison.
Regardless of the timed reference, an independent upstream proof and verifier
remain the correctness oracle. The report schema is `synthetic-stark-v3` and
records both the selected schedule and reference.

Warm runs follow one real proof per timed backend. Fresh-HAL runs construct the
HAL and all retained NTT/coset caches inside the timer. Both include allocations,
copies, commitments, constraints, DEEP/FRI, seal generation, and the new temporary
powers table. Both exclude deterministic fixture and expected-root preparation,
verification, exact seal comparisons, and final returned seal/HAL destruction.
Fresh HAL does not mean CPU-cache flushing.

The final series has three serial processes per configuration, five samples per
backend and warm/fresh group, public seed `20261203`, and rotating process order.
Within each process, backend order alternates. There were no simultaneous builds,
tests, or other benchmark processes initiated by this experiment. The shared host
had no CPU affinity or controlled external load.

## Final comparison against the current Native implementation

The ratios are **candidate time / Native time** within each process; lower is
faster. Each row reports the median of three paired process ratios and their
observed range. Ranges are not confidence intervals.

| Trace rows | Threads | Warm ratio, median (range) | Warm reduction | Fresh-HAL ratio, median (range) | Fresh-HAL reduction |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8,192 | 1 | 0.91706 (0.91515–0.93521) | 8.29% | 0.94335 (0.92843–1.10761) | 5.67% |
| 8,192 | 4 | 0.92744 (0.82058–1.00772) | 7.26% | 0.88528 (0.82726–0.91334) | 11.47% |
| 65,536 | 1 | 0.92418 (0.91804–0.93152) | 7.58% | 0.91604 (0.91407–0.91814) | 8.40% |
| 65,536 | 4 | 0.94496 (0.90324–0.95428) | 5.50% | 0.88039 (0.87235–0.99446) | 11.96% |

For scale, these are the **actual paired runs corresponding to each row's median
warm ratio**, rather than separately aggregated durations:

| Trace rows | Threads | Native warm, ms | Shared powers warm, ms | Saved, ms |
| ---: | ---: | ---: | ---: | ---: |
| 8,192 | 1 | 33.087 | 30.343 | 2.744 |
| 8,192 | 4 | 18.027 | 16.719 | 1.308 |
| 65,536 | 1 | 282.548 | 261.125 | 21.423 |
| 65,536 | 4 | 106.832 | 100.952 | 5.880 |

For the primary four-thread fresh-HAL comparison, the median-ratio run is
**126.329 ms Native -> 111.219 ms shared powers**, saving **15.110 ms**.

### Direct comparison with original upstream

At 65,536 rows and four threads, the three warm ratios against original CpuHal are
0.57178, 0.54981, and 0.54057. The median-ratio run is
**205.271 ms upstream -> 112.860 ms shared powers**, saving **92.410 ms**,
or **45.02%**. The median fresh-HAL ratio is 0.56530, a **43.47%** reduction;
its corresponding pair is **200.887 ms -> 113.561 ms**.

Absolute durations from the upstream comparison must not be substituted into the
Native comparison: they are different processes under variable host load. The
original [Native confirmation series](stark.md) remains an independently pinned
historical record.

## Uncertainty and selection

The final Native-versus-itself control produced warm ratios from **0.98179 to
1.15418**, with median **1.04002**. Its fresh-HAL ratios ranged 0.95311–1.05984.
The same implementation can therefore appear noticeably faster or slower in an
individual four-thread process. Three process ratios do not support a narrow
confidence interval or a hardware-independent 5.5% guarantee.

The 65,536-row single-thread comparison is more consistent: all final warm runs
save 6.85%–8.20%, and all fresh runs save 8.19%–8.59%. The four-thread large case
also improves in every final process, but its cold reduction varies substantially.
The smaller workload has individual regressions. **Native remains the default;
shared powers is an explicit selectable optimization**, not a claim that every
size and machine benefits.

The predeclared primary goal was a raw warm ratio at most 0.95, with a 5% comparison
threshold against the measured control and an allowed fresh-HAL regression of at
most 5%. The final raw primary median is 0.94496. Against the original noisy
control snapshot, the decision helper marks the warm improvement inconclusive and
retains the candidate on the fresh-HAL objective; against the interleaved final
same-source control it finds both objectives improved. Both decisions are retained
in the raw record. This distinction prevents a nominal target crossing from being
presented as a precisely resolved 5% effect beyond noise.

## Opportunity and measured result

Before implementation, the four-thread locating profile attributed 21.040 ms of
127.749 ms to arbitrary point evaluation, approximately 16.5%. That was an upper
bound on the whole-proof opportunity, not a prediction that all of it could be
removed. Inspection of the pinned prover then identified the repeated point.

Two candidates were executed. Pure Horner had a median warm ratio of **1.00136**
against Native across its three processes, so it was not selected as a standalone
improvement. The shared-powers exploration gave **0.88522 warm** and **0.86898
fresh-HAL** medians. Final source confirmation gave the more conservative values
reported above. Exploration is retained separately; it is not substituted for
confirmation or averaged into it.

A compact-input LDE fusion was scoped from the profile but not implemented in
this run. After shared powers met the bounded run's target, work moved to
cross-workload checks, review, and final confirmation. No LDE speedup is claimed.

### Separate locating profiles

The `stark-profile` executable times HAL methods and their dimensions. Its timers
and counter bookkeeping are absent from the normal benchmark. The final profile
has three sampled proofs per schedule/thread case, with identical phase keys and
call counts across those samples and exact accounting of the whole-proof residual.

| Threads | Native point-evaluation median, ms | Shared-powers point-evaluation median, ms |
| ---: | ---: | ---: |
| 1 | 40.195 | 16.092 |
| 4 | 18.086 | 8.052 |

These instrumented, separate-run durations locate the reduction; they are not the
paired whole-proof speedup result. In the selected four-thread profile, LDE takes
27.484 ms, row hashing 29.244 ms, and hash folding 26.884 ms. They remain substantial
costs, but no further optimization or attainable saving has been measured for them.

## Correctness and memory

All **360 timed proofs and 51 warmup/oracle proofs** in the final confirmation
series pass the independent upstream verifier. Every timed proof and every
candidate/Native-reference warmup also matches the upstream oracle seal exactly.
The three upstream-reference processes need two warmup proofs each; the fifteen
Native-reference processes need three, including their independent oracle.

| Trace rows | Exact seal bytes | Retained NTT/coset payload | Largest added temporary powers table |
| ---: | ---: | ---: | ---: |
| 8,192 | 113,380 | 376,808 bytes | 131,072 bytes |
| 65,536 | 145,764 | 3,014,632 bytes | 1,048,576 bytes |

The temporary table is local to a HAL call and is regenerated for every proof.
There is no persistent witness or challenge table cache. Retained field payload
is unchanged, but total memory is not unchanged: the added table costs 1 MiB at
the larger size, plus allocation metadata. Process peak RSS was not measured.

Validation passed 56 root tests and 13 integration test executions (the shared
unit modules run in both binaries), plus formatting and all-target strict Clippy
for both packages. Differential tests cover general extension points, zero/one/
minus-one, arbitrary and repeated polynomial IDs, heterogeneous points, short and
empty requests, dirty output, unchanged inputs, and one/four-thread power chunks.
Invalid dimensions and IDs are rejected before output mutation. Complete-proof
tests cover wrong roots, wrong trace lengths, corrupted seals, and invalid products
for all four schedules. No dependency or unsafe block was added.

## Provenance and reproduction

Measurements were recorded on **2026-12-04, Asia/Shanghai**, with Rust 1.100.1,
the existing pinned dependencies, release thin LTO, one codegen unit, and default
Linux x86_64 compilation. Source ancestry begins at
`563800d59d68348f7ba6c60a9848ae8c9545618d48873a13fb32de03b7c3528c`.

The [raw study](shared-powers-linux-x86_64.json) contains all exploration and final
samples, final profiles, selection decisions, exact source hashes, and executable
hashes. The original locating profiles are included with their recorded source
snapshot; their profiler binary hash was not recorded and is explicitly null.
Final proof executable SHA-256:
`cb0b064b8f2f88c009a85be34fb6750c54c8ea4918c4bd5326f69b10da030f1e`.
The executable and measured source bytes did not change during the final series.
The [Horner control patch](horner-control.patch) and
[shared-powers exploration patch](shared-powers-exploration.patch) identify the
earlier HAL variants against the ancestry commit. Final source removes one
redundant worker-count clamp without changing the arithmetic or chunking. The
patches use zero context; apply them to that ancestry version with
`git apply --unidiff-zero` in a separate checkout.

```sh
cargo test --locked
cargo test --manifest-path integration/Cargo.toml --locked
cargo build --manifest-path integration/Cargo.toml --release --locked --bins

integration/target/release/finite-fourier-stark \
  --log 16 --threads 4 --repeats 5 --seed 20261203 \
  --reference native --schedule shared-powers \
  --output results/my-shared-powers-1.json

integration/target/release/stark-profile \
  --log 16 --threads 4 --repeats 3 --schedule shared-powers \
  --output results/my-shared-profile.json
```

Repeat the proof command serially with fresh output names in three processes.
Use `--reference upstream` for the direct original-baseline comparison. Use
`--reference native --schedule native` for the same-implementation control.
Profile results must remain separate from ordinary proof timings. The final study
contains 18 processes: four Native-reference workload/thread cases, one upstream
comparison, and one same-implementation control, each repeated three times.

The finite-template accounting is unchanged: the current paper-related control
still costs 808 axis calls versus the direct 768. Sharing evaluation powers in this
STARK does not alter that independent-transform experiment or satisfy its strict
saving gate.
