# Reuse the check-polynomial split in expanded evaluation

Public synthetic research; source baseline `947629f6fea4a25529c3120b04ca90447f1a7cee8a80076cb467ed3c2b4b9e57`.
This experiment changes the computation boundary rather than the finite
predictor or repair parameters. It eliminates a redundant Fourier conversion
in the check-polynomial pipeline, inspired by sharing intermediate transforms
in the pinned [November 24, 2026 finite Fourier manuscript](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026),
particularly `build/kernel.tex` and `build/layers.tex`. The specialization is
ordinary Cooley--Tukey algebra and is not an implementation of the paper's
improved logarithmic exponent. No novelty claim is made for the FFT identity.

**An exact standalone C pipeline saves 18.03% of counted field operations at
65,536 coefficients per split row. Its fastest pruned schedule is 2.76% faster
than the similarly grouped full-lane control by the median of three paired
process ratios. This is not a complete proof measurement.**

## 1. The actual boundary

At the pinned RISC Zero source revision
[`22c5fb9`](https://github.com/risc0/risc0/tree/22c5fb90522cb4d9427d4af6c05e747d20be2b7f),
[`Prover::finalize`](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/prove/prover.rs)
interpolates four base-field components of a check polynomial on the domain
of size 4n. It reinterprets the bit-reversed coefficients as sixteen base-field
rows of length n. [`PolyGroup::new`](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/prove/poly_group.rs)
evaluates those rows on a domain of size 4n, reorders the coefficients to
natural order, and constructs the Merkle commitment. The earlier interpolation
has an intermediate that already contains one quarter of those evaluations.
The experiment computes both natural-order coefficient rows and natural-order
expanded evaluations, with the original bit-reversed residue row order. It
does not omit coefficients needed later for point evaluation and DEEP mixing.
The input represents arbitrary evaluations, not only valid check-polynomial
witnesses; no zero, low-rank or sparsity condition on the input is assumed.

## 2. Exact reuse identity

Let F(X)=sum_(r=0..3) X^r G_r(X^4) with deg G_r<n, M=4n, and omega a
primitive M-th root. Let i=omega^n. For j=0,...,n-1,

    G_r(omega^(4j)) = (1/4) omega^(-jr)
                     sum_(t=0..3) i^(-tr) F(omega^(j+tn)).

This follows by expanding F and using sum_t i^(t(s-r))=4 if s=r, zero
otherwise. The first two unnormalized inverse DIF stages implement exactly
this sum times omega^(-jr), with residue order 0,2,1,3. Thus the four n-entry
blocks equal 4 times the natural-order values of the G_r on the n-subgroup.
The remaining inverse DIF stages on each block with the original 1/(4n)
normalization recover the original coefficients in bit-reversed order. No
second inverse transform or additional normalization is hidden in this step.

To evaluate G_r at all M roots, partition the output indices into cosets
j=4u+c, c=0,1,2,3. For c=0 the values have already been computed. For c>0,
we can either apply an n-point forward transform to the coefficients twisted
by omega^(c*k), or use the original expanded DIT layout. In that layout the
input repeats each bit-reversed coefficient four times and the first two
stages are skipped. All subsequent butterflies have stride divisible by
four, so each lane (index modulo four) is invariant. Initialize the known
lane with the previous inverse-DIF intermediate scaled by 1/4. Initialize
the other lanes with the original repeated coefficients, and omit every
butterfly on lane zero. All remaining twiddles, the output order, and the
resulting coefficients are unchanged. The last coefficient bit reversal is
performed as before. The pruned path needs no additional array scratch or
twist table beyond the ordinary inverse and forward twiddle tables.

The same identity works for a split factor S=2^s and a compatible power-of-two
expansion factor L, provided the input root domain of order Sn and the output
root domain of order Ln induce the same n-th root on the subgroup. The first s
inverse DIF stages give S times the values of each residue polynomial on
that subgroup; the remaining interpolation and all other cosets are paid.
The experiments here instantiate S=L=4 only. This is not an independent
implementation or performance claim for arbitrary S,L.

## 3. Complete arithmetic ledger

Let k=log2(n), and let M(q)=q*log2(q)/2-q+1 be the scalar multiplication
count of the unit-twiddle-skipping full radix-two transform of length q.
For each input component the original inverse of length 4n costs
4n(k+2) add/sub and M(4n)+4n multiplications, including inverse normalization.
The four expanded transforms cost 4*k*(4n) add/sub and
4*(k*(4n)/2-n+1) multiplications. The new inverse has exactly the same
arithmetic. The output uses four copies of the cached coset, each costing n
multiplications by 1/4, and twelve n-point transforms, each costing kn
add/sub and M(n)+(n-1) multiplications (including twist). The pruned lane
schedule has the identical count: every nonzero-lane twiddle is nonunit.
Thus the savings over the full schedule, per split row, are kn add/sub
and M(n)-n multiplications. Both output orders and the original inverse
normalization are included. Copies and permutations are not field operations.

| n | Four-plane original add/sub | Original mul | Reuse add/sub | Reuse mul | Total saving |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8,192 | 8,781,824 | 4,259,860 | 7,077,888 | 3,670,020 | 17.588% |
| 65,536 | 85,983,232 | 41,943,060 | 69,206,016 | 35,651,588 | 18.033% |

The counted build increments counters in actual field operations. It
independently checks these formulas for all six schedules at both sizes;
`result.json` retains the complete executed counts. Those counts reproduce
byte-for-byte in another invocation and in a separately compiled ASan/UBSan
build. The main timing executable has no counting instrumentation.

## 4. Timing and correctness

The standalone program uses canonical uint32_t BabyBear residues and uint64_t
products modulo the fixed prime. It is not the Rust HAL's field implementation.
The control uses cached radix-two arithmetic, as in the existing native plan;
we do not compare against unmodified CpuHal. Methods are:

- `expanded-native`: full inverse, four expanded transforms, coefficient reorder.
- `all-cosets`: equivalent full computation of each of the four cosets with an
  ordinary contiguous n-point transform and the explicit twists.
- `reuse-cosets`: the same coset implementation, retaining the known first coset.
- `reuse-pruned`: use the original interleaved expanded layout, skipping lane 0.
- `expanded-control`: precisely the same code as `expanded-native` (A/A).
- `grouped-full`: full expanded transform using a group-of-four inner loop,
  matching the loop organization of the pruned candidate more closely.

Three serial processes, rotations 0,2,4, run both sizes and five warm samples
per method per size. Within each process all six methods share the same
caller buffers and common precomputed plan; the execution order rotates.
A fixed independent baseline output is retained. Before each timed call the
shared output and coefficient buffers are poisoned. Both buffers are compared
byte-for-byte to the retained oracle after every call. All 180 timed calls
match. There are also five-method comparisons on every basis vector through
input length 128 (split-row n through 32) and one additional deterministic
vector per size: 258 fixtures, including the singleton row. The coefficient
and evaluation outputs for these fixtures are independently checked by dense
finite-field sums. Every process repeats those checks before its timers.
Four base-field input components and sixteen output rows are tested at the
larger sizes, including 1,048,576 independent inputs, 1,048,576 coefficient
outputs, and 4,194,304 evaluation outputs at n=65,536.

GCC 14.2.0, `-O3 -std=c11 -Wall -Wextra -Werror`, Linux x86_64, serial execution
in a shared environment. No affinity, frequency or external-load control.
Application timers include the input copy, all required field operations,
output writes and coefficient bit reversals; plan construction, allocations,
fixture generation, poisoning, verification and destruction are outside.
The common setup time includes the twist table even when the pruned method
would not use it; it is not a per-method cold measurement. No Rust, HAL,
Merkle, full-STARK, zkVM or application proof timings are included.

Ratios below are medians of three within-process candidate/reference median
ratios, with their observed ranges. These are descriptive values, not
confidence intervals. Ratios below one favor the candidate.

| n | Comparison | Ratio (range) | Median reduction |
| ---: | --- | --- | ---: |
| 8,192 | reuse-cosets / all-cosets | 0.78210 (0.76206--0.83861) | 21.79% |
| 65,536 | reuse-cosets / all-cosets | 0.78351 (0.78113--0.78403) | 21.65% |
| 8,192 | reuse-pruned / expanded-native | 0.46971 (0.44845--0.47418) | 53.03% |
| 65,536 | reuse-pruned / expanded-native | 0.47493 (0.46781--0.48239) | 52.51% |
| 8,192 | reuse-pruned / grouped-full | 0.93013 (0.89672--0.93306) | 6.99% |
| 65,536 | reuse-pruned / grouped-full | 0.97240 (0.94573--0.97394) | 2.76% |
| 8,192 | expanded-control / expanded-native | 0.97017 (0.96429--0.97769) | A/A |
| 65,536 | expanded-control / expanded-native | 1.00655 (1.00063--1.01046) | A/A |

The grouped-full control is much faster than expanded-native despite identical
field counts. The large apparent gain versus expanded-native therefore
cannot be attributed to the mathematical reuse alone. Grouped-full is also
faster than the all-cosets control in every process at both sizes. The pruned
path wins all six comparisons with grouped-full, but the gain at the larger
size is small and the A/A control is not a same-source control for the grouped
loop. No robust >=5% larger-size incremental claim follows. Arithmetic counts
do not predict the performance of memory traffic or compiler code generation.

For the pruned method, the necessary plan field payload is the same
8(4n-1) bytes as the expanded control. The separate-coset methods additionally
need 12n bytes of twist factors and 4n bytes of reusable scratch per serial
worker. The actual common benchmark plan includes those arrays for comparison.
This is not peak RSS or complete proof memory. All raw samples are retained in
`result.json`, with source and executable SHA-256. Exploratory preliminary
runs are not part of the fixed three-process series.

## 5. Reproduction

From this directory (Linux, ordinary C11 toolchain, assertions enabled):

    gcc -O3 -std=c11 -Wall -Wextra -Werror -DCOUNT_OPS -o check_reuse_count check_reuse.c
    ./check_reuse_count 3 0 > counts-reproduced.json
    gcc -O3 -std=c11 -Wall -Wextra -Werror -o check_reuse check_reuse.c
    for r in 0 2 4; do ./check_reuse 5 "$r" > "run-$r.json"; done

Run serially in an otherwise idle environment. The `counts` object of
`result.json` is the deterministic instrumented output; the three objects in
`runs` are the original timed outputs, not reconstructed timing samples.
For the separate sanitizer check use `-O1 -DCOUNT_OPS
-fsanitize=undefined,address -fno-omit-frame-pointer` instead of the original
optimization flag, retaining the other compiler flags. Sanitizer execution
is not part of the performance series.

## 6. Admission boundary

This eliminates redundant work at a producer/consumer interface, rather than
replacing an independent general Fourier transform with a cheaper template.
It does not supply the paper's strict finite saving inequality, saving
recursion, or a new generic cyclic NTT algorithm. The source-level proof
path needs an explicit combined check-polynomial interpolation and evaluation
contract, since the existing HAL methods run independently. Do not introduce
an implicit pointer-keyed cache or a mutable hidden coupling between unrelated
HAL calls. A possible integration must retain exact coefficients and codeword
ordering, all commitments and transcript sequencing, original proof parameters
and verifier behavior. It must be tested against the unmodified upstream seal
and verifier and against the strongest existing measured proof schedule, with
separate same-source controls. No integration was performed: this execution
environment lacks the Rust toolchain. The standalone kernel has been tested,
not the RISC Zero implementation. No runtime Rust source, dependency, lockfile,
security parameter, cryptographic primitive or assumption was changed. Earlier
Rust acceptance is retained, not rerun for this standalone experiment.
