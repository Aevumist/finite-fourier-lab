# Synthetic STARK integration

This separate package exercises the actual pinned `risc0-zkp` CPU HAL, prover,
Merkle commitments, DEEP/FRI protocol and verifier. It is a complete **synthetic
core STARK** experiment, not a zkVM guest, recursion receipt, Groth16 proof or
production-security validation. All operands and fixtures are public; this
circuit does not implement witness blinding or make a zero-knowledge claim.

## Statement and verification

For each row, the data column must equal the product of two public operand
columns. A fourth, accumulator column is constrained to zero. The verifier fixes
the trace length and computes the expected operand commitment independently
using the unmodified upstream CPU HAL. It never accepts the code root merely
because the proof supplies it.

Products belong to the committed data column. The verifier does not take a
separate public product list.

## Candidate schedules

Every run compares unmodified `CpuHal<BabyBear>` against one selected candidate.
All candidates cache bit-reversed powers of three for the coset shift.

| `--schedule` | Native forward/inverse transforms | Purpose |
| --- | --- | --- |
| `native` (default) | Reusable `NativeNtt` radix-2 plans | Cached native-order candidate |
| `fused` | Reusable `Radix4Ntt` fused-stage plans | Alternative transform schedule |
| `coset-only` | Unmodified `CpuHal` methods, with no NTT plans | Isolate coset-factor reuse |

Native and fused candidates retain upstream native ordering and the two separate
row-parallel expansion/evaluation stages. Coset-only delegates those entire
methods to upstream. Every other HAL operation is unchanged. The same fixed
Rayon pool runs both backends. Extension-field NTTs in this prover are already
represented by four base-field rows. Candidate selection is an experimental
setting; this package alone does not establish a performance winner.

Every measured seal is verified and required to match the upstream seal exactly.
All three candidates are covered by tests that reject a wrong operand commitment,
a wrong trace length, a modified seal and an invalid product. A match covers both
proof bytes and proof size; no smaller-proof claim follows from an equivalent
kernel.

## Run

From this directory, with the ordinary host Rust toolchain:

```sh
cargo test --locked
cargo fmt --check
cargo clippy --locked --all-targets -- -D warnings
cargo run --release --locked -- \
  --log 13 --repeats 3 --threads 2 --seed 20261203 --schedule native \
  --output results/run-1.json
```

Repeat serially with fresh filenames. `--log` accepts 10 through 16, `--threads`
1 through 8, and `--repeats` odd counts from 3 through 11. These are experiment
resource limits, not mathematical bounds. Existing reports are never replaced.
Use `--schedule fused` or `--schedule coset-only` with separate output files to
measure the alternatives against the same upstream baseline. Do not overlap
performance runs with other benchmarks, builds or tests.

Warm timing follows one complete proof per backend. Cold timing constructs a new
HAL for every proof and includes all on-demand plan/coset construction. Both
include proof-buffer allocations/copies, constraints, Merkle commitments,
DEEP/FRI and seal generation. Both exclude fixture generation, the verifier's
expected code-root preparation, verification and exact comparisons. Final seal
and HAL/cache destruction is outside timing. Cold does not mean cache-flushed.

The `synthetic-stark-v2` report records `config.schedule` and a matching candidate
description. It retains every raw sample and reports within-process ratios of
baseline and candidate medians. Quantiles use the lower empirical index
`sorted[floor((sample_count - 1) * p)]`: with three samples, p10 is the minimum and
p90 is the median. These descriptive fields are not confidence intervals or
reliable tail estimates. Use several independent serial processes and their raw
samples for confirmation; additional repeats inside one process do not replace
independent processes. Record the exact source/build fingerprints with any
published series.

The cached-memory number counts retained field elements only, not total prover
memory or process RSS. Reports contain only explicit settings and schedule names,
OS/architecture, validated compiler identity, timings and logical sizes. They
contain no hostnames, working paths, environment dumps, credentials or private
inputs.

## Confirmed performance series

The [complete synthetic STARK report](../results/stark.md) records three serial
confirmation processes per workload/schedule, with five samples per warm/cold
backend group. Native was measured at logs 13/16 with 1/2/4 threads; Fused and
coset-only controls at log 16 with 1/4 threads. Native's six configuration medians
show 1.502x–1.775x warm speedups and 1.469x–1.746x fresh-HAL speedups. All 600 timed
proofs verify and match exactly. See the report for ranges, timing boundaries,
source fingerprints, proof sizes and attribution limits.

## Dependencies and provenance

This package enables `prove` on the existing pinned `risc0-zkp = 3.0.6` and pins
Rayon 1.11.0, the version recorded by that crate's packaged lockfile. It keeps its
own lockfile and target directory so the main kernel experiment stays small.
`risc0-zkp`'s packaged source identifies upstream revision
`22c5fb90522cb4d9427d4af6c05e747d20be2b7f`.

The production contracts inspected are `src/hal/cpu.rs`
(`batch_interpolate_ntt`, `batch_expand_into_evaluate_ntt`, `zk_shift`),
`src/prove/prover.rs` (`make_coeffs`, `finalize`) and
`src/prove/poly_group.rs` (`PolyGroup::new`) in that published crate. The complete
synthetic circuit is original experimental code in this package; no upstream
test circuit or guest binary is bundled in `risc0-zkp` itself.
