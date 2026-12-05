# FRI round reuse versus bounded wide-integer folding

Public synthetic arithmetic research based on `d0ae28755b5dd1600b8b6248990ca42eaaafe56cef4367bfad8942069293d785`. This follows the shared-transform research motivated by the pinned [November 24, 2026 finite Fourier manuscript](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026). The identities below are ordinary radix factorization and exact modular arithmetic, not the manuscript's strict saving recursion or a claim of a new logarithmic exponent.

**Three exact cross-round evaluation-reuse schedules lose to the stronger coefficient-domain wide-fold control at four threads. A bounded wide-integer implementation of the existing coefficient fold is 3.56x faster than the shared-power extension multiplication control in the isolated C fold at n=65,536, but the full FRI arithmetic sequence is only 3.27% faster. No new Rust or full-proof measurement is claimed.**

## 1. The real FRI contract

The source boundary is the pinned RISC Zero revision [`22c5fb9`](https://github.com/risc0/risc0/tree/22c5fb90522cb4d9427d4af6c05e747d20be2b7f), identified by the locked `risc0-zkp 3.0.6` crate. See [`prove/fri.rs`](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/prove/fri.rs), [`hal/cpu.rs`](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/hal/cpu.rs), and the [BabyBear field implementation](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/core/src/field/baby_bear.rs). The existing `linear-passes` reference caches challenge powers and parallelizes coefficient folding. The production parameters used in the large arithmetic fixtures are expansion 4, fold 16, and final coefficient count at most 256. Input and folded state use four component planes of bit-reversed coefficients in the extension algebra Fp[t]/(t^4+11); evaluations and final coefficients have natural order. The standalone C experiment produces and compares every round's full evaluation array and the final coefficient array. It deliberately does not implement Merkle commitments, Fiat--Shamir, query openings, a verifier, or zero-knowledge masking. Its challenge fixtures are supplied independently in advance; no challenge-dependent computation is scheduled before the round that consumes that challenge. This is not a complete proof, and its timings cannot be called proof times.

## 2. Why evaluation reuse is not free

Write the current polynomial P(X)=sum_{r=0}^{15} X^r P_r(X^16), with n coefficients. The next polynomial is Q(Y)=sum_r alpha^r P_r(Y). Set M=4n. In the expanded DIT evaluation from repeated bit-reversed coefficients, the intermediate just before the last four stages consists of 16 contiguous blocks per component, each of length M/16. Block bitreverse_4(r) contains P_r evaluated on the subgroup of order M/16. This follows by applying ordinary radix decomposition to the low four coefficient-index bits. More generally, after all but 4d stages the 16^d blocks hold the corresponding residue polynomials on the subgroup of order M/16^d. The challenge is not needed to compute these intermediate arrays.

After producing the full current evaluation output, folding these blocks with the current challenge gives the entire next evaluation array without a fresh next LDE. For a deeper checkpoint, the same linear combination gives the checkpoint of the folded polynomial. The experiment executes three distinct approaches:

* `checkpoint-wide` retains all required intermediate depths from the first LDE. At each challenge, fold all remaining checkpoints, keeping the first as the next round's evaluations. Invert the final evaluation array to recover the complete final coefficients, checking all high coefficients are zero.
* `pair-inverse` retains only the intermediate before the last four stages in every even-indexed round with a following round. Fold that intermediate to the next full evaluation array. Recover next coefficients by inverse NTT on every fourth evaluation (the unexpanded subgroup), then perform the ordinary coefficient fold in the next round. Pay every recovery transform and its normalization.
* `pair-coeff` uses the same one-checkpoint schedule but computes next coefficients with an additional ordinary coefficient fold instead of inversion.

The control `coeff-wide` evaluates and folds coefficients separately each round. It uses the identical bounded wide folding algorithm as all checkpoint paths. The new paths avoid some NTT operations but perform expensive extension combinations over the expanded domain, which is four times the coefficient volume. For the two-round n=65,536 case, actual instrumented counts are:

| Path | NTT additions/subtractions | NTT nonunit twiddle multiplications | Extension output positions folded |
|---|---:|---:|---:|
| coeff-wide | 17,563,648 | 8,503,304 | 4,352 |
| checkpoint-wide | 16,818,176 | 8,142,856 | 33,792 |
| pair-inverse | 16,973,824 | 8,208,392 | 16,640 |
| pair-coeff | 16,777,216 | 8,126,468 | 20,736 |

NTT normalization and setup are accounted in the full counters separately from the named butterfly counters. One retained intermediate requires 16n base-field words, or 64n bytes, in this literal representation. At n=65,536 that is 4 MiB per checkpoint; the all-depth route needs two such initial checkpoints and scratch. The common comparison buffers allocate capacity for all schedules, and the measurements do not establish peak RSS or a compact-memory implementation. This is not a general impossibility result for arbitrary FRI circuits; it rejects the executed literal cache/recovery schedules against the stronger control on these workloads.

## 3. Exact bounded wide-integer fold

For the pinned field p=2013265921, extension multiplication is convolution of four components reduced modulo t^4+11. A fixed multiplier w=(w0,w1,w2,w3) therefore acts by a 4-by-4 matrix, with entry (c,d) equal to w[c-d] when c>=d and -11*w[c+4-d] otherwise. Precompute these matrices for alpha^r, r=1,...,15. In the original representation, a reduced input word a_raw represents a*R mod p with R=2^32. If the fixed matrix entries are converted to canonical residues, then a_raw*w_canonical already has the desired Montgomery factor R. There is no need to decode the input or encode the result: summing these products modulo p yields the exact reduced Montgomery output word. This preserves the representation used by the pinned field, not merely abstract equality after decoding.

A four-product sum plus an already reduced accumulator is bounded by 4(p-1)^2+p-1 < 2^64. A full component dot product includes the unit-weight first term and 60 products from the 15 remaining residues. Its nonnegative sum is at most 60(p-1)^2+p-1 < 14*2^64. Use a u128 accumulator for this sum, with four-product u64 partial sums. If the low and high 64-bit limbs are L,H, then H<=13 and

    result = ((L mod p) + H*(2^64 mod p)) mod p,
    2^64 mod p = 1172168163.

The last expression fits in u64. The output is in [0,p), with no change to field or extension parameters. The application work per output extension element, excluding the shared challenge-power/matrix setup, is:

| Path | Products | Additions | Modular multiplication/reduction calls |
|---|---:|---:|---:|
| coeff-ext | 285 base-field multiplications | 240 reduced additions | 285 Montgomery multiplications |
| coeff-matrix | 240 base-field multiplications | 240 reduced additions | 240 Montgomery multiplications |
| coeff-lazy4 | 240 integer products | 240 integer additions | 60 integer remainder operations |
| coeff-wide | 240 input products + 4 limb products | 240 accumulations + 4 limb additions | 8 integer remainder operations |

Integer remainder calls and Montgomery multiplication are not equally expensive, and integer carry operations are not free. The table does not assert a 35.6x time improvement. Instrumented counts retain Montgomery field operations, canonical weight decodes, wide integer products/additions/remainders, NTT butterfly counts and folded positions separately. Precomputed constant encodings, copies, comparisons and integer address generation are excluded. There is no value-dependent approximation or truncation.

## 4. Measurements and validation

The exact same cached NTT implementation is used in the ordinary and wide coefficient schedules. `coeff-wide-control` executes precisely the same schedule as `coeff-wide` (A/A). `coeff-matrix` is a stronger fixed-coefficient modular arithmetic control. `coeff-lazy4` reduces every four products; `coeff-wide` combines the whole dot product. All methods include challenge power preparation, coefficient fold, required transforms, reorders, and output writes. Checkpoint methods include checkpoint copies and recovery. Input allocation, precomputed twiddle plans, fixture generation, poisoning, comparisons and destruction are outside application timers. An additional first-fold-only comparison has the same input, challenge and output contract, includes the same setup and writes, and checks each timed result. In the C prototype all inputs are reduced by construction; the draft Rust path below additionally scans for reduced words. Do not transfer the C timing ratios to that port without measuring it.

GCC 14.2.0, Linux x86_64 shared environment, `-O3 -std=c11 -Wall -Wextra -Werror -fopenmp`, no CPU affinity/frequency or external-load control. Six serial processes use rotations 0,2,4 and one/four threads, five warm samples per method and shape. Order rotates within each process. Each process runs 89 small exact fixtures, including 64 basis fixtures at n=16 and zero, unit, minus-unit, dense and maximal raw-word challenges/inputs at the declared small shapes through n=256. The independent oracle uses dense Fourier sums and natural coefficient folds with canonical-residue polynomial convolution. The large fixtures use n=8,192,65,536,262,144, two, two and three rounds respectively. All 720 full arithmetic sequence timed calls and 450 separate first-fold timed calls match exact reference arrays; all methods also receive warm calls and their outputs are poisoned before timed calls. No timing instrumentation in the counted build contributes to the published performance samples. The complete count report reproduced byte-for-byte in a separate invocation and an ASan/UBSan build, including all three large shapes. See the raw report for source/executable hashes and all samples.

Ratios are the median of three within-process ratios of median times. Parentheses are observed ranges, not confidence intervals. Lower is better.

| n | Threads | Fold wide/ext | Fold wide/matrix | Fold wide A/A | Full wide/ext | Full wide A/A |
|---:|---:|---:|---:|---:|---:|---:|
| 8,192 | 1 | .23025 (.21036-.24544) | .29168 | .99998 | .92471 (.91437-.92859) | 1.01575 |
| 65,536 | 1 | .23863 (.23706-.27310) | .29546 | .95673 | .99053 (.93278-1.11054) | 1.00601 |
| 262,144 | 1 | .23023 (.22054-.23113) | .28956 | .97320 | .97025 (.95677-.98388) | 1.00203 |
| 8,192 | 4 | .26779 (.24807-.27438) | .31357 | .99899 | .96209 (.91623-1.00024) | .98750 |
| 65,536 | 4 | .28118 (.22874-.29052) | .33312 | .99899 | .96725 (.95238-.97557) | 1.01289 |
| 262,144 | 4 | .27991 (.27430-.28543) | .33245 | 1.01242 | .96708 (.95535-.99003) | .98353 |

For n=65,536 and four threads, cross-round paths relative to `coeff-wide` are 1.08983 (all-depth), 1.02410 (pair-inverse) and 1.01977 (pair-coeff); all three individual process ratios are above one for all three paths. For n=262,144 and four threads the corresponding ratios are 1.18108, 1.02176, 1.04142. The single-fold speedup is large against both arithmetic controls. The full FRI increment is modest and overlaps the scale of A/A variation; no robust >=5% full arithmetic sequence gain or full-proof gain follows. This is exactly why the complete sequence and isolated fold are measured separately.

## 5. Reproduction

From this directory, with assertions enabled, use a C11 compiler with OpenMP and unsigned 128-bit integers. The measured environment is Linux GCC, not an Apple Silicon or Rust performance result.

    gcc -O3 -std=c11 -Wall -Wextra -Werror -fopenmp -DCOUNT_OPS -o check_fri_count check_fri.c
    ./check_fri_count 0 1 1 1 > counts-reproduced.json
    gcc -O3 -std=c11 -Wall -Wextra -Werror -fopenmp -o check_fri check_fri.c
    for r in 0 2 4; do
      for t in 1 4; do ./check_fri "$r" 5 "$t" 1 > "run-$r-$t.json"; done
    done

Run serially. `counts` in `result.json` is the exact deterministic instrumented output. The six `runs` objects are the original raw timed reports. The sanitizer build uses `-O1 -g -DCOUNT_OPS -fsanitize=address,undefined -fno-omit-frame-pointer` with the other compiler flags. No exploratory runs are included. Do not extrapolate to another platform or combine these ratios with historical proving speedups.

## 6. Draft isolated Rust admission trial (not compiled here)

`wide_fold.rs`, `rust-trial-plan.json` and `prepare_rust_trial.py` are an **uncompiled trial overlay**, not integrated runtime code. They propose an explicit `wide-fri` schedule that differs from `linear-passes` only at the FRI fold dispatch. The draft uses public reduced Montgomery word accessors and construction in the pinned BabyBear implementation, checks reduced input representation with a fallback to the existing fold, and does not change security parameters, verifier, proof semantics, protocol, dependency files or default schedule. Its additional reduced-word scan is part of any real measurement. The trial adds exact arithmetic and maximum-word tests, preserves invalid-shape checks, and extends the existing complete-proof and CLI/profile tests, including exact upstream seals and rejection checks. It permits `--reference linear-passes` and `--reference wide-fri` for same-executable paired and A/A comparisons.

Only apply the overlay in a clean **detached worktree**; the preparation script checks exact pinned Git source blobs and unique replacement anchors before any write. It refuses a branch checkout or dirty worktree. It neither builds nor commits nor pushes. The current execution environment has no Rust compiler, so compilation, Rust formatting, Clippy, tests and complete proof performance remain admission blockers. The locally generated source must pass those gates; do not merge it simply because the C version passes. Use the established isolated Apple Silicon CPU environment with the pinned toolchain/dependency locks. Format the experimental source in the disposable worktree, then run integration tests, formatting check, strict Clippy and release build. Compare `--schedule wide-fri --reference linear-passes` and `--schedule wide-fri --reference wide-fri` in separate serial processes, with upstream seal oracle retained. No changes to the live checkout or production repository are necessary. Root runtime sources and all Cargo manifests/locks are unchanged.

No new cryptographic primitive, curve/pairing assumption, security-parameter change, actual prover-time improvement, strict Fourier saving template or saving recursion is established. The scope of the C validation is exact finite-field arithmetic on public fixtures. A later Rust report must distinguish local proof performance from actual application/zkVM or backend security qualification.
