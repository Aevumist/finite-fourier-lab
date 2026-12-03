# Reusable-plan BabyBear comparison

The conventional cached-twiddle plan was faster than the pinned scalar upstream core in all warm forward and inverse cases in three serial confirmation runs. At length 1,048,576, forward speedup ranged from 3.27x to 3.44x and inverse speedup from 2.67x to 2.73x. These are core-operator measurements in a shared environment, not production-HAL or full-proof results.

This improvement comes from the implemented combination of reusable twiddle tables, iterative stages and unit-twiddle specialization. It does not implement the finite-Fourier paper's saving recursion. The original Newton–Toeplitz control remains unchanged as a separate cost experiment. See [why the paper component was slow](../docs/paper-vs-kernel.md).

## Measurement contract

- Pinned BabyBear arithmetic: risc0-zkp 3.0.6 and risc0-core 3.0.2.
- Rust 1.100.1; release profile with thin LTO and one codegen unit; Linux x86_64.
- Three separate serial processes; each covers powers of two from 16 through 1,048,576.
- Four transforms per serial batch; eleven timed samples per measurement after two warmups per warm path.
- Candidate/reference and forward/inverse order alternate. Both receive the same deterministic inputs, reset outside timing.
- Natural-order permutations and inverse normalization are included. Exact output comparisons are outside timing and run after every timed application.
- Setup times one plan containing both forward and inverse tables. Cold forward times one fresh plan plus a whole batch. Drops are outside timing. Cold does not mean cache-flushed.
- No parallel measurements, CPU affinity, controlled load, hardware-counter attribution, explicit SIMD backend, GPU or whole prover. Compiler auto-vectorization is permitted.
- Measured source snapshot: [b099301](https://github.com/Aevumist/finite-fourier-lab/commit/b099301286c00d1c164895ea9046473b6c8a12ce1ce38731db0b248eff631197). Raw data contains source and build fingerprints. A subsequent CLI-only fix rejects missing or non-directory output parents before measurement; the numerical kernel and timed benchmark bodies are unchanged.

## Paired speedups

Speedup means **upstream median time / planned median time**. Each cell gives the median of the three paired run ratios, followed by the observed minimum–maximum. These ranges are not confidence intervals. Times and ratios are kept paired within each run; the aggregation does not divide separately aggregated time medians.

| n | Warm forward speedup | Warm inverse speedup | Cold forward speedup | Retained plan bytes |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 1.33x (1.33–1.36) | 2.45x (2.44–2.47) | 0.83x (0.77–0.85) | 120 |
| 32 | 1.77x (1.55–1.80) | 2.16x (1.64–2.19) | 1.28x (1.18–1.29) | 248 |
| 64 | 2.16x (2.16–2.18) | 2.13x (2.13–2.14) | 1.68x (1.66–1.69) | 504 |
| 128 | 2.52x (2.51–2.52) | 2.21x (2.21–2.22) | 2.05x (2.05–2.07) | 1,016 |
| 256 | 2.76x (2.76–2.77) | 2.37x (2.37–2.38) | 2.33x (2.32–2.34) | 2,040 |
| 512 | 3.02x (3.01–3.03) | 2.52x (2.51–2.52) | 2.59x (2.58–2.59) | 4,088 |
| 1,024 | 3.22x (3.22–3.22) | 2.68x (2.68–2.69) | 2.79x (2.79–2.80) | 8,184 |
| 2,048 | 3.43x (3.42–3.73) | 2.83x (2.83–3.29) | 3.01x (3.00–3.28) | 16,376 |
| 4,096 | 3.83x (3.60–3.89) | 3.19x (2.83–3.22) | 3.40x (3.25–3.44) | 32,760 |
| 8,192 | 3.66x (3.46–4.02) | 3.19x (3.13–3.21) | 3.41x (3.33–3.43) | 65,528 |
| 16,384 | 3.69x (3.41–3.91) | 3.24x (2.82–3.25) | 3.39x (3.34–3.49) | 131,064 |
| 32,768 | 3.78x (3.74–3.91) | 3.18x (3.17–3.29) | 3.30x (3.09–3.43) | 262,136 |
| 65,536 | 3.58x (3.58–3.99) | 2.94x (2.93–3.24) | 3.16x (3.01–3.34) | 524,280 |
| 131,072 | 3.48x (3.43–3.83) | 2.96x (2.81–3.27) | 3.20x (3.08–3.22) | 1,048,568 |
| 262,144 | 3.50x (3.31–3.50) | 2.84x (2.84–2.86) | 3.02x (2.87–3.26) | 2,097,144 |
| 524,288 | 3.40x (3.36–3.66) | 2.89x (2.87–2.97) | 2.99x (2.90–3.07) | 4,194,296 |
| 1,048,576 | 3.30x (3.27–3.44) | 2.69x (2.67–2.73) | 3.06x (2.90–3.28) | 8,388,600 |

The small cold cases expose the setup tradeoff: at n=16, constructing a fresh plan for a batch of four is slower than the upstream operator. The warm result should not be used to select a plan for every one-shot call. At n=1,048,576, cold forward speedup is 2.90x–3.28x for a batch of four, including construction of both tables.

## Cost and interpretation

The plan retains two contiguous tables of n−1 BabyBear elements, or **8(n−1) bytes**, in addition to the caller's input. Application allocates no workspace. This is field-buffer payload, not process RSS; Vec headers, allocator overhead and the scalar normalization constant are excluded. At n=1,048,576, the retained buffers occupy 8,388,600 bytes, just under 8 MiB.

Setup and amortization are recorded for every size. The estimated number of forward transforms required to amortize setup is `setup_median_ns * batch / (upstream_forward_median_ns - planned_forward_median_ns)`, when the measured saving is positive. It is an estimate from medians, not a separate single-transform benchmark or a guarantee for a different batch width.

The experiment removes the per-butterfly twiddle-generation recurrence in the upstream source and specializes multiplication by one. It also changes the execution schedule from recursive to iterative. The measured gain belongs to this combined candidate; no ablation or instruction-counter study assigns a separate percentage to each change.

The baseline is the pinned single-thread core, with a natural-order adapter. It is not a comparison against all optimized NTT libraries, production Rayon scheduling, a GPU, or SP1. The new API is a reusable BabyBear plan, not a drop-in generic replacement for every RISC Zero core signature: expansion and extension-field APIs are not implemented.

## What this says about proof time

An equivalent NTT kernel can lower the time spent in that operator. It does not by itself change the proof format or prove a reduction in proof size. If a fraction f of a prover's original time can use a kernel accelerated by s, and all other costs stay fixed, the conditional whole-prover speedup is `1 / (1 - f + f/s)`. Neither f nor a production-prover speedup was measured here.

## Reproduce

```sh
cargo test --locked
cargo fmt --check
cargo clippy --locked --all-targets -- -D warnings
cargo run --release --locked --bin ntt-compare -- \
  --min-log 4 --max-log 20 --repeats 11 --batch 4 \
  --seed 20261203 --output results/planned-run-1.json
```

Repeat the measurement serially with new output filenames for runs 2 and 3. Existing files are never overwritten. [The complete series](planned-linux-x86_64.json) preserves every sample from all three processes and the exact aggregation rules. Review any new local output before publishing it.

Correctness validation includes independent dense definitions and every small basis vector in both directions, inverse normalization, larger differential checks and plan reuse, invalid-before-mutation behavior, and CLI report/privacy checks. Twenty-two integration tests passed, along with formatting and strict Clippy; the bounded paper-parameter checker passed its self-checks.
