# Confirmed native-order polynomial pipeline

Three serial release processes select **NativeNtt** over the fused radix-4
candidate for the measured trace-to-polynomial pipeline. Native is faster in
every size/process pair. The complete serial pipeline is **4.95x–5.63x** faster
than the pinned upstream arithmetic across the measured cases. These are
polynomial-pipeline measurements; complete synthetic STARK measurements are
reported separately.

The improvement combines conventional cached twiddles, native ordering, cached
coset powers and skipped expansion levels. It does not implement the new
finite-Fourier paper's saving recursion and remains O(n log n).

## Workload and provenance

- Input lengths 2^10, 2^14 and 2^18; four distinct deterministic rows per batch;
  expansion factor four; seed 20261203.
- Contract: natural trace evaluations -> normalized interpolation -> multiply
  coefficient i by 3^i -> fourfold low-degree extension -> natural coefficients
  and natural codeword. Every variant produces both outputs.
- Three separate serial processes, each with eleven timed samples and two warmups
  per warm path. Variant order rotates within each process.
- Before every pipeline timer, both output buffers are filled with expected+ONE.
  Exact comparisons run after every timed call. Poisoning and comparisons are
  outside all timers equally. Copies, expansion and required reorders are inside.
- Rust 1.100.1, release, thin LTO, one codegen unit; no explicit target CPU or SIMD
  backend. Compiler auto-vectorization is permitted.
- Shared Linux x86_64 environment, nine logical CPUs visible, no affinity or
  controlled host load. No concurrent builds or benchmark processes were run.
- Measured source:
  [5d7699d](https://github.com/Aevumist/finite-fourier-lab/commit/5d7699d8820bad0942ef951d2a16d551e4f85223abd0f2d38dfd6ee083661167).
  [Raw series](pipeline-linux-x86_64.json) includes all samples, twenty source-file
  hashes and the release executable SHA-256. The root numerical source and v2
  comparator were unchanged during these measurements.

The comparison retains all candidate plans in one process. Reported plan memory
describes one reusable pipeline plan, not the comparator's combined footprint.
This run does not include Rayon scheduling, commitments, constraints or FRI.

## Candidate comparison

Speedup is the reference time median divided by the candidate time median within
each process. Each cell gives the median of those three ratios and the observed
minimum–maximum. Ranges are not confidence intervals. Do not reconstruct ratios
by dividing independently aggregated time medians.

| Input n | Expanded n | Upstream / Native | Previous plan / Native | Fused / Native |
| ---: | ---: | ---: | ---: | ---: |
| 1,024 | 4,096 | 5.071x (5.059–5.231) | 2.481x (2.460–2.660) | 1.172x (1.170–1.173) |
| 16,384 | 65,536 | 5.531x (5.445–5.628) | 2.701x (2.669–2.741) | 1.149x (1.136–1.154) |
| 262,144 | 1,048,576 | 4.986x (4.950–5.206) | 2.431x (2.416–2.573) | 1.177x (1.112–1.190) |

Native's median time reduction against Fused is 14.71%, 12.95% and 15.05% at the
three sizes. Even the weakest individual process/size comparison reduces time
by 10.03%, above the experiment's 5% acceptance threshold. Fused remains an
available research control; Native remains the default pipeline schedule.

For scale, these are medians of the three process medians, in milliseconds for
the entire batch of four rows:

| Input n | Upstream | Previous plan | Coset cache only | Fused | Native |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,024 | 0.540 | 0.264 | 0.420 | 0.125 | 0.107 |
| 16,384 | 13.017 | 6.310 | 9.891 | 2.656 | 2.313 |
| 262,144 | 281.349 | 136.293 | 211.680 | 63.031 | 56.423 |

## What the ablation establishes

Caching coset powers alone reduces upstream pipeline time by a median 21.95%,
25.23% and 23.74%. Relative to that cached-coset control, Native provides an
additional 3.948x, 4.208x and 3.800x pipeline speedup. Coset caching therefore
explains a useful part of the improvement, but not the full measured gain.

The previous natural-order plan still performs per-coefficient exponentiation
and a zero-filled expanded natural-order transform. Comparing it with Native
also changes ordering, expansion and normalization scheduling. Its 2.43x–2.70x
improvement is not a pure NTT-kernel ratio.

Standalone natural-order transforms do not show a uniform Native improvement
over the previous plan. Median Native/previous forward time ratios are 1.0045,
0.9716 and 1.0203; inverse ratios are 1.1041, 1.0715 and 1.0069. The pipeline
measurement is the reason for selecting Native here. It does not replace the
earlier standalone-plan result with a claim that every transform is faster.

## Setup, cold execution and retained memory

Setup and cold measurements cover **Native only**. Cold constructs one fresh
pipeline plan and then processes four rows. Caller buffers already exist;
final destruction is outside timing. CPU caches are not flushed.

| Input n | One-plan setup, ms | Cold batch, ms | Upstream / Native cold | Retained plan payload |
| ---: | ---: | ---: | ---: | ---: |
| 1,024 | 0.023 | 0.129 | 4.217x (4.132–4.326) | 45,040 bytes |
| 16,384 | 0.456 | 2.854 | 4.656x (4.139–4.740) | 720,880 bytes |
| 262,144 | 8.776 | 63.747 | 4.407x (4.189–4.414) | 11,534,320 bytes |

Times are medians of process medians; speedups keep the reference/candidate
pairing within each process. Payload is 44n−16 bytes for two bidirectional NTT
plans plus coset powers. This excludes object metadata, allocator overhead,
caller buffers and process RSS. There is no application-time allocation.

## Reproduce

```sh
cargo build --release --locked --bin ntt-pipeline
target/release/ntt-pipeline --logs 10,14,18 --repeats 11 --batch 4 --seed 20261203
```

Run the command three times serially, preserving each JSON response in a fresh
file. The schema must be `finite-fourier-lab/polynomial-pipeline-v2` and
`debug_assertions` must be false. Earlier exploratory samples before output
poisoning were excluded completely from this confirmation series.

## Next measurement boundary

The complete proof also spends time on hashes, commitments, constraints and FRI.
Its columns and transform-size mix differ from this batch. The separate
[complete synthetic STARK series](stark.md) measures 1.502x–1.775x median warm
speedups for the Native HAL. Use the [integration package](../integration/README.md)
to reproduce that workload. Neither result establishes a zkVM or application
proof speedup without measuring the corresponding workload.
