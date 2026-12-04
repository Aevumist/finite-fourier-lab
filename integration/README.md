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

By default, a run compares unmodified `CpuHal<BabyBear>` against one selected
candidate. `--reference native` or `--reference shared-powers` instead measures
incremental changes against the corresponding optimized HAL. The independent
upstream seal and verifier remain the correctness oracle for every reference.
All candidates cache bit-reversed powers of three for the coset shift.

| `--schedule` | Native forward/inverse transforms | Purpose |
| --- | --- | --- |
| `native` (default) | Reusable `NativeNtt` radix-2 plans | Cached native-order candidate |
| `fused` | Reusable `Radix4Ntt` fused-stage plans | Alternative transform schedule |
| `coset-only` | Unmodified `CpuHal` methods, with no NTT plans | Isolate coset-factor reuse |
| `shared-powers` | Reusable `NativeNtt` radix-2 plans | Share a local powers table for equal-point polynomial evaluation; otherwise use Horner |
| `parallel-mix` | Same as `shared-powers` | Also tile independent polynomial coefficients for parallel mixing |
| `fri-powers` | Same as `shared-powers` | Also reuse FRI challenge powers and parallelize independent fold outputs |
| `linear-passes` | Same as `shared-powers` | Combine coefficient tiling and FRI power reuse |

Native and fused candidates retain upstream native ordering and the two separate
row-parallel expansion/evaluation stages. Coset-only delegates those entire
methods to upstream. Shared powers retains the Native transform implementation
and changes only arbitrary point evaluation: at least two equal points and
length at least 1,024 use a bounded parallel local powers table. It adds `16n`
temporary field bytes per eligible call, without retaining the table across calls.
The three linear-work schedules build on SharedPowers and replace their declared
mixing and/or FRI operations. Coefficient tiles preserve input accumulation order
and existing output values. The FRI helper builds one sixteen-entry challenge
power array per call, preserves the upstream bit-reversed fold layout, and
processes disjoint output planes together. No challenge state persists across
calls. The same fixed Rayon pool runs both backends. Extension-field NTTs in this prover are already
represented by four base-field rows. Candidate selection is an experimental
setting; this package alone does not establish a performance winner.

Every measured seal is verified and required to match the upstream seal exactly.
All seven candidates are covered by tests that reject a wrong operand commitment,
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

To measure the new point-evaluation optimization against the current Native
implementation, use `--schedule shared-powers --reference native`. Native remains
the default because small multithreaded results are variable. To measure the same
candidate directly against the original implementation, use `--reference upstream`.

Use `--schedule linear-passes --reference shared-powers` for the combined linear
work, or select `parallel-mix` and `fri-powers` for component controls. The
SharedPowers reference keeps the original mixing and FRI implementations in the
same executable. A reproducible three-round, eighteen-process confirmation
across four workload configurations, a same-source control and an
original-upstream comparison is:

```sh
# From the repository root, after building the integration release binaries:
python3 scripts/confirm_linear_passes.py --output results/my-linear-study.json
```

The driver runs serially and records every raw sample plus source and executable
fingerprints. See the [linear-passes report](../results/linear-passes.md) for the
current measurement, limits and newly generated evidence.

Warm timing follows one complete proof per backend. Cold timing constructs a new
HAL for every proof and includes all on-demand plan/coset construction. Both
include proof-buffer allocations/copies, constraints, Merkle commitments,
DEEP/FRI and seal generation. Both exclude fixture generation, the verifier's
expected code-root preparation, verification and exact comparisons. Final seal
and HAL/cache destruction is outside timing. Cold does not mean cache-flushed.

The `synthetic-stark-v3` report records `config.schedule`, `config.reference`, and
matching backend descriptions. Historical v2 reports predate reference selection.
The report retains every raw sample and gives within-process ratios of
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

## Locate costs separately

```sh
cargo run --release --locked --bin stark-profile -- \
  --log 16 --threads 4 --repeats 3 --schedule shared-powers \
  --output results/profile-1.json
```

This separate executable records inclusive HAL method times, call counts, NTT
dimensions, and the whole-proof residual. It verifies every proof against the
original upstream seal. Instrumentation affects its durations; use the ordinary
benchmark for performance comparisons. Repeat limits for the profiler are 1–7.
The ordinary unqualified `cargo run` continues to select `finite-fourier-stark`.

## Confirmed performance series

The [complete synthetic STARK report](../results/stark.md) records three serial
confirmation processes per workload/schedule, with five samples per warm/cold
backend group. Native was measured at logs 13/16 with 1/2/4 threads; Fused and
coset-only controls at log 16 with 1/4 threads. Native's six configuration medians
show 1.502x–1.775x warm speedups and 1.469x–1.746x fresh-HAL speedups. All 600 timed
proofs verify and match exactly. See the report for ranges, timing boundaries,
source fingerprints, proof sizes and attribution limits.

The subsequent [shared-powers study](../results/shared-powers.md) directly compares
the new candidate with Native. At 65,536 rows, final median warm reductions are
7.58% with one thread and 5.50% with four; fresh-HAL reductions are 8.40% and 11.96%.
The final series contains 360 timed proofs, all verified and exactly equal to the
upstream seal. The report preserves the noisy same-implementation control and
individual small-workload regressions, and discloses the additional temporary
1 MiB table at the larger size. This conventional optimization does not implement
the finite-Fourier paper's saving recursion.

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
