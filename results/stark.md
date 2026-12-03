# Complete synthetic STARK performance

This is the historical Native confirmation series. The later
[shared-powers study](shared-powers.md) measures an additional point-evaluation
optimization against Native and directly against upstream. Current CLI reports
use schema v3 with an explicit reference; the v2 samples below remain unchanged.

The selected Native HAL reduces complete synthetic STARK proving time in every
measured Native confirmation process, including fresh-HAL runs. Across the six
workload/thread configurations, median warm speedups are **1.502x–1.775x**, or
**33.41%–43.65% less proving time**. Median fresh-HAL speedups are
**1.469x–1.746x**. These are directly measured complete core STARK proofs.

All **600 timed proofs** and **60 warmup proofs** passed the pinned upstream
verifier. Each timed and candidate warmup seal also matched its verified baseline
seal byte-for-byte. Proof size is unchanged for these fixtures.

This is a public deterministic multiplication circuit, with its product column
committed by the proof and both operand columns fixed independently by the
verifier. It is not a zkVM receipt, recursion/Groth16 result, application workload,
production-security validation or witness-masking result. The speedup comes from
conventional native-order cached NTT plans and coset reuse; it does not implement
the new finite-Fourier paper's saving recursion.

## Measurement and provenance

- Source commit:
  [bd3774a](https://github.com/Aevumist/finite-fourier-lab/commit/bd3774a85885c41b42b9276939fc8484dd19fc2d9e60a9ffbfab7759a0225870).
- Pinned `risc0-zkp 3.0.6`, `risc0-core 3.0.2`, Rayon 1.11.0, BabyBear and SHA-256.
- Rust 1.100.1, release profile, thin LTO, one codegen unit, default x86_64 target;
  no explicit target CPU, SIMD backend or custom Rust flags.
- Shared Linux x86_64 environment with nine logical CPUs visible. No CPU affinity
  or controlled host load; no simultaneous builds, tests or benchmark processes.
- Native: trace logs 13 and 16, with fixed Rayon pools of 1, 2 and 4 threads.
  Fused and coset-only controls: log 16, with 1 and 4 threads.
- Three separate serial processes per workload/schedule; five samples per
  backend/warm-or-cold group in each process. Thirty processes total.
- One genuine complete proof warms each backend. Every timed proof is generated
  anew, independently verified and compared exactly. Backend order alternates;
  workload and ablation process order rotate across confirmation rounds.
- All operands use public synthetic seed 20261203. No application data is used.
- [Complete raw series](synthetic-stark-linux-x86_64.json) contains all 1,200
  timing samples: 600 proving and 600 verification samples, plus per-process
  configuration, proof bytes, retained-cache payload, nineteen measured source
  hashes and the release executable SHA-256. Source and executable bytes were
  unchanged throughout the series. Warmup timings are not included in the file.

Proving timers include host allocations/copies, constraint evaluation, Merkle
commitments, DEEP/FRI and seal generation. They exclude deterministic fixture
creation, independent expected-root preparation, verification, exact comparisons,
and final returned seal/HAL destruction. Fresh-HAL timing includes constructing a
new HAL and all on-demand NTT/coset caches. CPU caches are not flushed. Verification
is timed separately, excluding expected-root preparation and seal comparison.

## Complete proof speedups

Each speedup is upstream median time / candidate median time within one process.
The table gives the median of the three paired process ratios and their observed
minimum–maximum. Ranges are not confidence intervals. Time reduction is
`1 - 1 / speedup`. These ratios preserve the comparison within each process;
do not reconstruct them by dividing separately aggregated timing medians.

| Trace rows | Threads | Warm speedup, median (range) | Warm time reduction | Fresh-HAL speedup, median (range) |
| ---: | ---: | ---: | ---: | ---: |
| 8,192 | 1 | 1.681x (1.668–1.833) | 40.52% | 1.708x (1.642–1.711) |
| 8,192 | 2 | 1.714x (1.485–1.790) | 41.67% | 1.469x (1.291–1.546) |
| 8,192 | 4 | 1.502x (1.452–1.570) | 33.41% | 1.499x (1.413–1.538) |
| 65,536 | 1 | 1.775x (1.710–1.803) | 43.65% | 1.746x (1.735–1.788) |
| 65,536 | 2 | 1.656x (1.612–1.741) | 39.60% | 1.692x (1.568–1.738) |
| 65,536 | 4 | 1.735x (1.714–1.764) | 42.37% | 1.671x (1.654–1.787) |

For scale, the following durations are **medians of the three process medians**,
in milliseconds per complete proof. Because these are separately aggregated,
their quotient can differ from the paired speedup table above.

| Trace rows | Threads | Upstream warm, ms | Native warm, ms | Upstream fresh, ms | Native fresh, ms |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8,192 | 1 | 55.781 | 32.675 | 56.145 | 33.069 |
| 8,192 | 2 | 35.601 | 22.998 | 36.092 | 23.557 |
| 8,192 | 4 | 24.534 | 16.337 | 25.299 | 16.753 |
| 65,536 | 1 | 518.234 | 287.453 | 514.080 | 287.481 |
| 65,536 | 2 | 313.959 | 180.322 | 309.157 | 197.110 |
| 65,536 | 4 | 207.897 | 118.678 | 203.081 | 121.321 |

A paired example at 65,536 rows and four threads is confirmation round 2:
**207.897 ms upstream -> 119.806 ms Native**, a 1.735x speedup and 42.37% time
reduction. This is the round corresponding to that configuration's median warm
speedup, rather than the fastest selected observation.

The shared host produces visible variation, particularly in the smaller
multithreaded cases. Every Native warm process still improves by at least
1.452x, and every fresh-HAL process by at least 1.291x. These observed lower
bounds are not guarantees on other machines. More threads do not scale linearly
for this narrow circuit; these measurements should not select a universal thread
count for unrelated circuits or hosts.

## Ablations: what supplies the proof improvement?

The controls use the same circuit, pinned prover, verifier and fixed thread pool.
Each candidate is measured in a separate process against its own paired upstream
baseline. The comparison below is at 65,536 rows only.

| Threads | Candidate | Warm speedup, median (range) | Fresh-HAL speedup, median (range) | Retained cache bytes |
| ---: | --- | ---: | ---: | ---: |
| 1 | coset-only | 1.012x (1.002–1.051) | 1.030x (1.029–1.035) | 262,144 |
| 1 | fused | 1.686x (1.595–1.744) | 1.670x (1.636–1.726) | 3,014,632 |
| 1 | native | 1.775x (1.710–1.803) | 1.746x (1.735–1.788) | 3,014,632 |
| 4 | coset-only | 1.013x (0.975–1.042) | 1.046x (0.985–1.109) | 262,144 |
| 4 | fused | 1.646x (1.641–1.759) | 1.676x (1.628–1.727) | 3,014,632 |
| 4 | native | 1.735x (1.714–1.764) | 1.671x (1.654–1.787) | 3,014,632 |

Coset caching alone gives only approximately 1.2%–1.3% median warm speedup here;
it does not establish a 5% time reduction, and the four-thread observations cross
parity. This differs materially from the serial polynomial pipeline, where
coset-only caching saved approximately 22%–25% of elapsed time. The serial result
must not be transferred to the complete-proof workload.

The combined Native implementation and Fused implementation both deliver large
whole-proof gains. Since coset-only does not reproduce those gains, the evidence
points to the NTT replacement as the main contributor in this circuit. This is
an inference from the controls, not an additive phase profile or a measurement of
each optimization's separate share.

Native remains the default because its serial pipeline win is clear and its
complete-proof improvement over upstream is confirmed. These separate-process
proof results do **not** establish a robust 5% Native-over-Fused advantage across
configurations; ranges overlap, and the four-thread fresh-HAL median slightly
favors Fused. Retain Fused as a control rather than claiming it loses every
complete-proof comparison.

## Proof size, verification and memory

| Trace rows | Exact seal bytes, either backend | Native retained cache | Coset-only cache where measured |
| ---: | ---: | ---: | ---: |
| 8,192 | 113,380 | 376,808 bytes | Not measured |
| 65,536 | 145,764 | 3,014,632 bytes | 262,144 bytes |

Fused retains the same 3,014,632-byte payload at 65,536 rows, where it was measured.

Memory is retained field-buffer payload only. It excludes maps, Arc/Mutex,
allocator overhead, active proof buffers and process RSS. The largest measured
Native cache is approximately 2.88 MiB. No peak-memory reduction was measured.

Warm verification durations below are medians of process medians. The same
unmodified verifier handles identical proof bytes; no verifier acceleration is
implemented or claimed. The raw file also preserves all fresh-HAL verification
samples.

| Trace rows | Threads | Upstream seal verification, ms | Native seal verification, ms |
| ---: | ---: | ---: | ---: |
| 8,192 | 1 | 0.459 | 0.461 |
| 8,192 | 2 | 0.453 | 0.455 |
| 8,192 | 4 | 0.441 | 0.468 |
| 65,536 | 1 | 1.134 | 1.169 |
| 65,536 | 2 | 1.094 | 1.098 |
| 65,536 | 4 | 1.124 | 1.078 |

## Validation

The measured source passed 39 root-package tests and four integration tests,
format checks and strict Clippy for both packages. Integration tests exercise all
three schedules, including exact valid-seal equality, wrong root, wrong length,
corrupted seal and invalid-product rejection. The coset-only test checks that no
NTT table payload is retained. Report tests cover schedule selection, bounded
metadata, invalid arguments and non-overwriting output behavior.

The source and raw series received independent reviews. No correctness bypass,
source-fingerprint mismatch or numerical-summary discrepancy was found. No
private application inputs, personal paths or host identifiers are published.

## Reproduce

From the repository root:

```sh
cargo build --manifest-path integration/Cargo.toml --release --locked
integration/target/release/finite-fourier-stark \
  --log 16 --repeats 5 --threads 4 --seed 20261203 --schedule native \
  --output results/my-stark-run-1.json
```

Repeat serially with fresh filenames for three independent processes per
configuration. For the Native grid use logs 13/16 and threads 1/2/4. For the two
controls use `--schedule fused` and `--schedule coset-only` at log 16, threads
1/4. Rotate workload and candidate process order across rounds. Do not run
compilation, other benchmarks or tests concurrently. Exact reproduction of this
historical implementation requires the source commit pinned above, which emits
`finite-fourier-lab/synthetic-stark-v2`. The current checkout emits v3 and retains
the original comparison through `config.reference = upstream`. In either case,
`debug_assertions` must be false.

## Remaining work

This confirmation stage is complete. The earlier approximately fivefold serial
pipeline result now has a separate, measured complete-proof result. Additional
optimization remains possible; the run does not establish a performance limit.

The next useful measurement is an attributed full-proof profile of the selected
HAL, separating NTTs, expansion/copies, hashing/commitments, constraint evaluation
and FRI. Exact remaining cost shares were not measured here. That profile should
decide whether another transform pass, table allocation, or a different prover
phase is worth changing. Actual zkVM and application workloads, ARM hosts, SP1,
GPU kernels and the new paper's saving recursion remain separate research work.
