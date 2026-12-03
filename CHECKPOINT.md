# Experiment status: pipeline confirmed, complete STARK measurement ready

The final v2 five-variant polynomial comparison has completed three independent
release processes. Native is the selected default. Complete synthetic STARK
performance confirmation is the next measurement; no whole-proof speedup is
claimed by this checkpoint.

## Confirmed pipeline evidence

- [Native pipeline report](results/pipeline.md) and
  [complete raw series](results/pipeline-linux-x86_64.json).
- Input logs 10, 14 and 18, expansion four, batch four, eleven samples per process.
- Median upstream/Native speedups: 5.071x, 5.531x and 4.986x.
- Native is faster than Fused in every size/process pair, with median elapsed-time
  reductions of 14.71%, 12.95% and 15.05%.
- All timed coefficients, codewords and natural transforms match exactly. Setup,
  cold Native execution, retained payload, source hashes and binary hash are
  recorded. These are serial arithmetic measurements, not whole-proof results.
- The earlier [PlannedNtt result](results/planned.md) remains separately valid;
  its published samples and implementation have been preserved.

## Complete STARK implementation

The [integration package](integration/README.md) uses the real pinned prover and
verifier, including Merkle commitments and DEEP/FRI. The selectable candidate HAL
uses Native by default, Fused for comparison, or cached coset powers alone.
Coset-only delegates both NTT operations entirely to unmodified CpuHal.

Every measured seal must verify and exactly equal the baseline seal. Tests cover
all three candidates, including wrong public operand commitment, wrong length,
altered seal and invalid-product rejection. Schema `synthetic-stark-v2` records
the selected schedule and explicit statistical conventions. Timers and baseline
workloads are common to every candidate.

Validation: root 39 tests and integration 4 tests passed; both packages passed
formatting and strict Clippy. Integration release builds successfully with the
ordinary host toolchain. No new dependency or unsafe block was introduced.

## Pending measurements

1. Measure complete warm and fresh-HAL proofs at logs 13 and 16 in fixed 1/2/4
   thread pools, retaining raw samples from three independent serial processes.
2. Compare Fused and coset-only controls in the same complete-proof workload.
3. Publish exact source/build fingerprints, proof bytes, verification times and
   retained-cache costs. Choose any further optimization from the remaining costs.

The circuit proves a committed multiplication trace for fixed public operands.
It is not a zkVM receipt, Groth16 proof, production deployment or witness-masking
result. SP1, GPU and actual zkVM integration remain open. The paper-derived
[small-template experiment](docs/small-templates.md) remains a separate bounded
negative result; the new paper's saving recursion is not implemented.
