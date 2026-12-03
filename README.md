# Finite Fourier Lab

Reproducible experiments with exact finite-field Fourier transforms, starting
with the BabyBear NTT used by RISC Zero.

The first experiment compares a pinned, single-thread RISC Zero core NTT with
a Newton–Toeplitz factorization used in OpenAI's November 24, 2026 finite
Fourier preprint. The control uses conventional NTTs internally and remains
**O(n log n)**. It does **not** implement the paper's saving recursive
construction, and it is not a production zkVM backend.

This is an independent project, unaffiliated with OpenAI, RISC Zero, or Succinct.

The [initial smoke run](results/README.md) found no speedup: this control was
slower at all 17 measured lengths from 16 through 1,048,576. That result applies
to this component and realization; the complete new recursion remains unimplemented.

## What runs today

- Exact natural-order forward and normalized inverse BabyBear NTT adapters.
- A reusable, forward-only Newton–Toeplitz research control.
- Dense-DFT, basis-vector, larger differential, convolution, and input-validation tests.
- A serial-batch benchmark with raw samples, setup cost, warm/cold application
  timings, logical buffer sizes, and a radix-2 operation-count model.

The upstream baseline pins `risc0-zkp = 3.0.6` and `risc0-core = 3.0.2`, matching
the core packages selected by RISC Zero SDK tag `v3.1.0`. The core functions are
serial; the production HAL's Rayon scheduling, GPU kernels, and full proofs are
outside this experiment.

## Run

Use Rust 1.100 or newer. Initial validation used Rust 1.100.1 on Linux x86_64.
An ordinary host Rust toolchain is sufficient; no RISC Zero guest toolchain,
GPU, account, API key, or private input is needed.

```sh
git clone https://github.com/Aevumist/finite-fourier-lab.git
cd finite-fourier-lab
cargo test --locked
cargo run --release --locked --bin ntt-bench -- \
  --min-log 4 --max-log 16 --repeats 11 --batch 4 \
  --output results/my-run.json
```

The output file must not already exist. Omit `--output` to write JSON to stdout.
Run `ntt-bench --help` for parameters. The CLI checks a 512 MiB logical field-buffer
budget and caps `max-log` at 22; these are benchmark resource limits. The
mathematical control supports powers of two up to 2^26 because its convolution
needs a root of order 2n. The direct NTT's field limit is 2^27.

## Read a result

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

See [the method and exact identity](docs/method.md) and
[the measured smoke result](results/README.md). A result on this control does not
establish a performance bound for other constructions from the paper.

## Research direction

1. Establish repeatable measurements across practical sizes and serial batches.
2. Screen additional paper-derived components using exact operation and memory costs.
3. Integrate a candidate with a prover only after it wins against the same-field
   upstream baseline with all required layout costs included.

KoalaBear/SP1, GPU kernels, production HAL integration, full-proof profiling,
and the new saving recursion remain future work. There is no claim of smaller
proofs or reduced proof-generation time from this first experiment.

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
