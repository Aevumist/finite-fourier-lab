# Experiment status: pipeline continuation checkpoint

This branch preserves tested continuation work. New performance confirmation is
pending; the previously published cached-plan series remains the last confirmed
speedup result. This checkpoint is not a production release or a completed
optimization search.

## Completed and verified

- The prior PlannedNtt comparison and its three raw confirmation runs remain in
  [results/planned.md](results/planned.md).
- Native-order radix-2 and fused radix-4 BabyBear kernels support normalized
  inverse and skipped forward levels for expansion. See src/radix4.rs and the
  native/radix4 tests.
- PolynomialPlan covers interpolation, cached coset shift, 4x expansion,
  evaluation and the final coefficient reorder. Its default is NativeNtt;
  PolynomialSchedule::FusedRadix4 selects the alternate experiment.
- The five-variant ntt-pipeline comparator includes upstream, the previous
  natural-order plan, cached-coset-only, fused and native paths. It poisons all
  outputs before each timed application so stale results cannot pass an exact
  comparison. Poisoning and checks are outside every timer equally.
- [integration/](integration/README.md) generates and verifies a complete
  synthetic multiplication STARK through the pinned upstream prover and public
  verifier. Baseline and candidate seals match exactly; wrong length, wrong
  independently computed operand commitment, modified seal and an invalid
  product are rejected. The current HAL wrapper still uses Radix4Ntt.
- The [small-template experiment](docs/small-templates.md) executes actual
  64-point paired-bit Walsh queries, custom cubic repair and the paper's
  Hermite repair with exact operation counts. It finds no saving for those
  particular schedules. The generic m=63 screen is not a lower bound on all
  possible small predictors.

## Final checkpoint validation

Root package: 39 tests passed. Integration package: 2 circuit tests and 1 CLI
report test passed. Both packages passed strict Clippy; both were formatted.
Both Python parameter/repair checkers passed. The latest five-variant pipeline
passed a debug smoke at input lengths 1, 8 and 256 with two distinct rows.
These debug samples are correctness checks, not performance evidence.

## Pending decisions and measurements

1. Rebuild release binaries from this checkpoint. Release binaries left from
   earlier iterations do not represent all final source changes.
2. Measure the five-variant pipeline serially, using exact guards and all raw
   samples. Choose NativeNtt versus fusion from confirmed data. Earlier fusion
   exploration was not uniformly faster than the previous natural-order plan.
3. Align integration's HAL kernel and attribution with the selected candidate,
   rerun its focused proof tests, then measure complete warm/cold proofs and
   separate verification time in fixed Rayon pools.
4. Publish confirmed source fingerprints, timing distributions, retained-cache
   costs and exact proof sizes. No new complete-proof speedup has been measured.

The synthetic circuit is a committed multiplication trace for fixed public
operands. It is not a zkVM receipt, Groth16 proof, production deployment or a
zero-knowledge masking result. SP1, GPU and actual zkVM integration remain open.
All fixtures are synthetic; public files contain no private application inputs.
