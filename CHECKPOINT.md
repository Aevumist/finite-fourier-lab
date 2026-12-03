# Experiment status: finite template reduced; saving gate not met

The finite-template track now compares a paired-rectangle predictor and a
cheaper elementary-symmetric recurrence, with the same first-order repair and
shared derived lift. Both match all 262,144 Walsh output entries exactly.
The paired version uses 2,936 axis calls; the default recurrence uses 1,528,
versus the historical Hermite baseline's 18,624 and direct transforms' 768.
Both fail the saving gate. The recurrence is an ordinary-kernel control and
does not execute the rectangle program. Saving recursion and the cyclic-NTT
bridge are unfinished. See the [construction and results](docs/routed-template.md),
[factorization and restricted-model bound](docs/predictor-factorization.md),
[recurrence ledger](results/paper-template.json),
[paired-route ledger](results/paper-template-routed.json),
[historical Hermite ledger](results/paper-template-hermite.json), and
[unchanged symbolic parameter budget](results/paper-template-budget.json).

The conventional candidate comparison and complete synthetic STARK confirmation
stage remain complete. Native remains the default. The earlier measurements are
preserved; no new complete-proof performance claim follows from the paper work.

## Confirmed evidence

| Scope | Result | Evidence |
| --- | --- | --- |
| Five-query finite template | Exact outputs for both predictors; default recurrence: 1,528 calls, 18,196,480 field operations, 3,325,972 logical payload bytes; strict gate fails | [Report](docs/routed-template.md), [recurrence ledger](results/paper-template.json), [paired ledger](results/paper-template-routed.json) |
| Finite parameter checks | 156 small and 11,685 expanded schedules fail; a separate astronomical conditional call bound passes theta=3/4 without array execution | [Budget](results/paper-template-budget.json) |
| Serial polynomial pipeline | Native median speedups 5.071x, 5.531x and 4.986x at input logs 10/14/18; faster than Fused in every size/process pair | [Report](results/pipeline.md), [raw series](results/pipeline-linux-x86_64.json) |
| Complete synthetic STARK, Native | Six configuration medians: 1.502x–1.775x warm, 1.469x–1.746x fresh-HAL speedup | [Report](results/stark.md), [raw series](results/synthetic-stark-linux-x86_64.json) |
| Complete-proof controls | Fused also gives substantial gains; coset-only gives about 1.2%–1.3% median warm speedup, with variable four-thread observations | [Ablations](results/stark.md#ablations-what-supplies-the-proof-improvement) |
| Proof bytes | Unchanged: 113,380 bytes at 8,192 rows; 145,764 bytes at 65,536 rows | [Size, verification and memory](results/stark.md#proof-size-verification-and-memory) |

The proof series contains 30 independent serial processes, 600 timed proofs and
60 warmup proofs. Every generated proof verifies. All 600 timed proofs and 30
candidate warmup proofs equal their corresponding verified baseline warmup seal.
Both series retain all raw samples and exact source/build fingerprints.

## Selected implementation and validation

The current finite-template change passed 55 root Rust tests, formatting, and
strict Clippy. The release CLI executed and verified both predictors with the
same seed and source fingerprints. Tests also cover the default CLI strategy,
a second seed, full spectral predictor/lift oracles, all query-sign patterns,
exact arithmetic/movement/storage ledgers, multi-column endpoint/product
mappings, exhaustive smallest-basis cancellation, and invalid buffer/argument
rejection. The unchanged Python budget and its earlier search/certificate
evidence remain applicable only to their declared symbolic schedule. No integration source
or dependency was changed for this research step.

The [integration package](integration/README.md) uses the actual pinned prover
and verifier, including Merkle commitments and DEEP/FRI. The candidate HAL is
selectable as Native, Fused or coset-only. Native/Fused preserve upstream native
ordering and row-parallel expansion/evaluation boundaries. Coset-only delegates
both NTT operations entirely to unmodified CpuHal.

Native is selected from its clear pipeline result and confirmed complete-proof
improvement over upstream. The proof ablations do not establish a robust 5%
Native-over-Fused advantage across configurations; Fused remains a useful control.

The earlier proof checkpoint passed 39 root tests and 4 integration tests, plus
formatting and strict Clippy for both packages. Its integration tests cover all candidates with exact valid seals,
wrong root/length, corrupt seals and invalid-product rejection. No dependency or
unsafe block was added in this continuation. Independent reviews found no
correctness blocker, source mismatch or numerical-summary discrepancy.

The pipeline measured source commit is
`5d7699d8820bad0942ef951d2a16d551e4f85223abd0f2d38dfd6ee083661167`.
The complete STARK measured source commit is
`bd3774a85885c41b42b9276939fc8484dd19fc2d9e60a9ffbfab7759a0225870`.
Later reporting commits do not change the measured executable source. The new
paper implementation is a separate executable; it is not in the measured HAL.

## Remaining research

1. Find and execute a finite paper template with an actual strict saving. The
   implemented q=2 route's charged-common-transform budget has a specific
   obstruction; merely tuning more instances of that schedule is insufficient.
2. Implement the admitted template's recursion, then the cyclic-NTT convolution
   bridge. A numerical planner or symbolic budget certificate does not execute
   these algorithms.
3. Use the existing conventional operator and STARK evidence as comparison
   baselines. Actual zkVM/application workloads, ARM, SP1, GPU and additional
   conventional phase profiling remain separate work.

This circuit proves a committed multiplication trace for fixed public operands.
It does not establish zkVM, Groth16, production-security or witness-masking
results. Retained-cache bytes are field-buffer payload, not process RSS. No
proof-size reduction or hardware-independent speed guarantee is claimed.
