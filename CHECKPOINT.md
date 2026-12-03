# Experiment status: pipeline and complete synthetic STARK confirmed

The candidate comparison and complete synthetic STARK confirmation stage are
complete. Native remains the default. Source, raw measurements and reports are
public; the earlier standalone PlannedNtt and paper-control results are preserved.

## Confirmed evidence

| Scope | Result | Evidence |
| --- | --- | --- |
| Serial polynomial pipeline | Native median speedups 5.071x, 5.531x and 4.986x at input logs 10/14/18; faster than Fused in every size/process pair | [Report](results/pipeline.md), [raw series](results/pipeline-linux-x86_64.json) |
| Complete synthetic STARK, Native | Six configuration medians: 1.502x–1.775x warm, 1.469x–1.746x fresh-HAL speedup | [Report](results/stark.md), [raw series](results/synthetic-stark-linux-x86_64.json) |
| Complete-proof controls | Fused also gives substantial gains; coset-only gives about 1.2%–1.3% median warm speedup, with variable four-thread observations | [Ablations](results/stark.md#ablations-what-supplies-the-proof-improvement) |
| Proof bytes | Unchanged: 113,380 bytes at 8,192 rows; 145,764 bytes at 65,536 rows | [Size, verification and memory](results/stark.md#proof-size-verification-and-memory) |

The proof series contains 30 independent serial processes, 600 timed proofs and
60 warmup proofs. Every generated proof verifies. All 600 timed proofs and 30
candidate warmup proofs equal their corresponding verified baseline warmup seal.
Both series retain all raw samples and exact source/build fingerprints.

## Selected implementation and validation

The [integration package](integration/README.md) uses the actual pinned prover
and verifier, including Merkle commitments and DEEP/FRI. The candidate HAL is
selectable as Native, Fused or coset-only. Native/Fused preserve upstream native
ordering and row-parallel expansion/evaluation boundaries. Coset-only delegates
both NTT operations entirely to unmodified CpuHal.

Native is selected from its clear pipeline result and confirmed complete-proof
improvement over upstream. The proof ablations do not establish a robust 5%
Native-over-Fused advantage across configurations; Fused remains a useful control.

Root 39 tests and integration 4 tests passed; both packages passed formatting
and strict Clippy. Integration tests cover all candidates with exact valid seals,
wrong root/length, corrupt seals and invalid-product rejection. No dependency or
unsafe block was added in this continuation. Independent reviews found no
correctness blocker, source mismatch or numerical-summary discrepancy.

The pipeline measured source commit is
`5d7699d8820bad0942ef951d2a16d551e4f85223abd0f2d38dfd6ee083661167`.
The complete STARK measured source commit is
`bd3774a85885c41b42b9276939fc8484dd19fc2d9e60a9ffbfab7759a0225870`.
Later reporting commits do not change the measured executable source.

## Remaining research

1. Profile the complete proof by phase before selecting further changes. Exact
   remaining shares of NTTs, hashing, constraints, FRI and allocation are unknown.
2. Evaluate actual zkVM/application workloads and other hosts, particularly ARM.
   Their speedups and memory behavior have not been measured here.
3. Treat SP1, GPU and the paper's full saving recursion as separate work. The
   [small-template experiment](docs/small-templates.md) remains a bounded negative
   result for those schedules, not a general impossibility result.

This circuit proves a committed multiplication trace for fixed public operands.
It does not establish zkVM, Groth16, production-security or witness-masking
results. Retained-cache bytes are field-buffer payload, not process RSS. No
proof-size reduction or hardware-independent speed guarantee is claimed.
