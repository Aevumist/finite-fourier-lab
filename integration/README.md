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

The candidate delegates every HAL operation to `CpuHal<BabyBear>` except native
forward/inverse NTTs and the coset shift. It uses reusable `Radix4Ntt` plans and
cached powers of three, retaining upstream native ordering and the two separate
row-parallel expansion/evaluation stages. The same fixed Rayon pool runs both
backends. Extension-field NTTs in this prover are already represented by four
base-field rows.

Every measured seal is verified and required to match the upstream seal exactly.
Tests also reject a wrong operand commitment, a wrong trace length, a modified
seal and an invalid product. A match covers both proof bytes and proof size; no
smaller-proof claim follows from an equivalent kernel.

## Run

From this directory, with the ordinary host Rust toolchain:

```sh
cargo test --locked
cargo fmt --check
cargo clippy --locked --all-targets -- -D warnings
cargo run --release --locked -- \
  --log 13 --repeats 3 --threads 2 --seed 20261203 \
  --output results/run-1.json
```

Repeat serially with fresh filenames. `--log` accepts 10 through 16, `--threads`
1 through 8, and `--repeats` odd counts from 3 through 11. These are experiment
resource limits, not mathematical bounds. Existing reports are never replaced.

Warm timing follows one complete proof per backend. Cold timing constructs a new
HAL for every proof and includes all on-demand plan/coset construction. Both
include proof-buffer allocations/copies, constraints, Merkle commitments,
DEEP/FRI and seal generation. Both exclude fixture generation, the verifier's
expected code-root preparation, verification and exact comparisons. Final seal
and HAL/cache destruction is outside timing. Cold does not mean cache-flushed.

The cached-memory number counts retained field elements only, not total prover
memory or process RSS. Reports contain only explicit numeric settings,
OS/architecture, validated compiler identity, timings and logical sizes. They
contain no hostnames, working paths, environment dumps, credentials or private
inputs.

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
