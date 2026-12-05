# DEEP coefficient-path reuse through cached block evaluations

Public synthetic finite-field experiment. Baseline:
`c5fd35c7a9daed5d0cd98beeea6cbcf74219e929cb8427ec91234e83b19bdbe0`.
This follows the producer/consumer reuse direction of the
[check-polynomial split experiment](../check-split-reuse/README.md), inspired
by shared computation in the pinned November 24, 2026 manuscript
[The logarithmic exponent of finite Fourier transforms](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026).
The block evaluation and synthetic-division identities are classical exact
polynomial algebra. No novelty claim is made, and this is not an implementation
of the manuscript's saving recursion or improved asymptotic exponent.

**At 65,536 coefficients, 20 independent base-field polynomials and two
single-pole combinations, the standalone C pipeline removes 13.33% of the
counted field operations and 21.94% of median four-thread time versus a
whole-power-table/serial-division control. The stronger identical-block-
evaluation/serial-division control leaves only a 2.17% incremental time
reduction. The three-pole plus one-pole workload has an 11.15% median
incremental reduction versus that stronger control. No HAL or complete proof
measurement has been made.**

## 1. Actual prover boundary and mathematical target

The upstream source is the exact revision
[`22c5fb9`](https://github.com/risc0/risc0/tree/22c5fb90522cb4d9427d4af6c05e747d20be2b7f)
identified by the locked `risc0-zkp 3.0.6` crate. In
[`Prover::finalize`](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/prove/prover.rs),
`batch_evaluate_any` computes the tap evaluations; `poly_interpolate`
constructs the per-register interpolants U. These are committed before drawing
the mixing challenge. Coefficient mixing and `combos_prepare` form each
combination's numerator. `combos_divide` divides successively by the factors
X-z_j, asserts zero remainders, then the prover sums combinations, splits the
extension components into base-field rows and bit-reverses them for FRI.
See [`hal/mod.rs`](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/hal/mod.rs)
and [`core/poly.rs`](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/core/poly.rs).
The latter's synthetic division performs the recurrence, from high to low:

    next = z*cur + p[i]; p[i] = cur; cur = next.

The previous `linear-passes` integration still delegates this operation to
the pinned HAL. It parallelizes across combinations, not across positions
within a combination. The pinned extension is F_p[t]/(t^4+11), p=2013265921
([field source](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/core/src/field/baby_bear.rs)).
Our experiment uses this same algebra, but canonical residues and an independent
C implementation of arithmetic, not the crate's Montgomery field representation.

Fix n coefficients, distinct evaluation points z_0,...,z_(d-1) of a
combination, and a group of independent base-field polynomials P_r. Let U_r
be the unique interpolant of degree < d with U_r(z_j)=P_r(z_j).
For the challenge-derived extension weights w_r, define

    N(X) = sum_r w_r (P_r(X)-U_r(X)),
    D(X) = product_j (X-z_j),   Q(X)=N(X)/D(X).

The quotient exists exactly. The target outputs are all active P_r(z_j),
all U_r coefficients, the complete quotient arrays of both combinations,
and the component-major bit-reversed coefficients of their sum. We require
zero remainders, not only equality of the final sums. The standalone program
supplies deterministic challenge fixtures and does not execute a transcript.
The actual mix-dependent work is scheduled after evaluation and interpolation.

## 2. Reuse a block evaluation rather than recomputing it

Write P_r(X)=sum_b X^(bB) P_(r,b)(X) in contiguous coefficient blocks of
length B. At each active point z_j, form local powers 1,z_j,...,z_j^(B-1)
and shared block-start weights (z_j^B)^b. Compute P_(r,b)(z_j) using the
base-field coefficients and the local extension powers. Then

    P_r(z_j) = sum_b (z_j^B)^b P_(r,b)(z_j).

Every block is independent. The long per-point power table is replaced by
a short reusable table plus block weights and block values. The same
block values are retained until the later mixing challenge is available.
This changes only evaluation scheduling and internal state. It does not
predict the mixing challenge or change when it is drawn.

For the tail starting at coefficient index e, put

    T_e(X) = sum_(i>=e) N_i X^(i-e).

A serial synthetic division enters index e-1 with state T_e(z_0).
For any boundary e=(b+1)B above the low-degree interpolants, N_i is the
weighted sum of the original coefficients. Therefore the local numerator
block evaluation is simply

    N_b(z_j)=sum_r w_r P_(r,b)(z_j).

No second scan of its coefficients is needed. Scan blocks from high to low:

    T_(bB)(z_j) = N_b(z_j)+z_j^B T_((b+1)B)(z_j).

This short recurrence gives every needed boundary evaluation. There is no
need to compute the boundary below block zero; its actual remainder must
be zero. We require B>=d, so the entire interpolant subtraction is in that
block. The implementation uses full power-of-two-sized blocks. General
non-full final blocks would need the corresponding length-specific power.

### Multiple roots without sequential whole-row division

For any polynomial T define the polynomial operator

    L_z T = (T(X)-T(z))/(X-z).

This is synthetic division with remainder discarded only in this *boundary
identity*, not in the final validity check. If Q_1=L_(z_0)N, the tail of Q_1
at e equals L_(z_0) T_e: coefficient i of Q_1 depends only on coefficients
strictly above i. Inductively, the tail after j divisions equals
L_(z_(j-1)) ... L_(z_0) T_e. Its value at z_j is the Newton divided difference

    c_(e,j) = T_e[z_0,...,z_j].

The equality follows from the standard divided-difference recurrence, or
by successively dividing out the first Newton factors of T_e. Compute all
these values from the cached original-tail evaluations using only O(d^2)
extension operations per boundary. The distinct-point inverses are prepared
once per combination, included in the timer. Then each tile performs its d
synthetic divisions in original order, starting with the appropriate cached
boundary state at every stage. Tiles do not need any coefficient produced by
another tile. Their longest local division recurrence is dB steps rather
than dn; a separate boundary scan has n/B steps per point. This is a bound
on the division dependency chain, not the parallel runtime of the complete
proof or even the complete arithmetic pipeline.

### Validation of all division boundaries

The highest tile begins each stage with zero. At the end of every other
tile, the computed outgoing state must equal the next lower tile's supplied
state for that same stage. At the lowest tile, the actual outgoing state
must be zero, exactly the serial remainder check. This proves equivalence
to global division: by descending induction for every stage, the state
passed between tiles equals the serial state, hence all coefficients agree.
It also checks the cache's effect on the actual result instead of blindly
trusting the predicted boundary states. Duplicate roots are outside this
candidate's distinct-point contract; the prototype rejects zero differences.
An integration must preserve upstream behavior with an explicit prevalidated
fallback rather than resampling a challenge or weakening a remainder check.

## 3. Executed arithmetic comparisons

The fixture has four trace-like rows in one combination and sixteen check-like
rows in another, matching the public multiplication-circuit column counts.
For the actual one-pole comparison the points are z and z^4; the separate
three-pole trace fixture uses additional points z*omega^(-j), j=1,2. It is
not the actual multiplication circuit's tap set. The fixed B=1024 is used
for all large measurements; small tests deliberately force shorter blocks
when possible. The experiment is a complete coefficient-path comparison,
not the verifier, Merkle, FRI evaluation or full proof.

All methods include the per-register interpolant calculation, mixing,
coefficient division, remainders and final bit-reversed component output.
The five schedules are:

- `whole-serial`: full shared power tables; divide serially within each
  combination, with combinations independent.
- `blocked-serial`: local shared power tables and weighted recombination;
  same within-combination serial division. This is the stronger evaluation
  baseline and isolates block evaluation from boundary reuse.
- `blocked-fresh`: same block evaluation and coefficient mixing; recompute
  the mixed numerator's block values with independent parallel local Horner
  loops, scan the short boundary array, then divide in parallel tiles.
- `blocked-reuse`: same as `blocked-fresh`, but recover those block values
  from the original evaluation cache. Neither parallel variant assumes
  free boundary construction; both include the scan and every state check.
- `blocked-reuse-control`: identical code to `blocked-reuse` (A/A).

The C implementation of extension multiplication pays 19 base-field
multiplications and 12 base-field additions/subtractions. Field operations
are counted equally, not hardware cycles. All executed arithmetic in the
application is counted, including power-table setup and interpolation
inverses, excluding generation of the fixed input/challenge fixtures, integer
indexing, copying, memory traffic, assertions comparing values and oracles.

| n | Roots per combination | Whole serial | Blocked serial | Blocked fresh | Blocked reuse |
|---:|:---:|---:|---:|---:|---:|
| 8,192 | 1,1 | 3,671,765 | 3,231,563 | 3,733,935 | 3,237,509 |
| 65,536 | 1,1 | 29,361,877 | 25,400,059 | 29,916,511 | 25,448,677 |
| 65,536 | 3,1 | 42,224,989 | 34,280,941 | 43,320,565 | 34,358,437 |

Compared with whole-serial, reuse removes 11.83%, 13.33%, and 18.63% of
field operations. Compared with blocked-fresh, it removes 13.30%, 14.93%,
and 20.69%. Compared with blocked-serial, it adds 0.18%, 0.19%, and 0.23%,
respectively: the potential advantage there is parallel scheduling, not a
smaller arithmetic count. We do not attribute the shared-power-table saving
to the reuse of division boundary values. There is no proof-size saving.

In the active-data ideal layout at n=65,536 and d=(1,1), the full power tables
contain 2n extension elements (2 MiB). The block method needs 2B local powers,
2(n/B) block weights, 20(n/B) cached evaluations and 2(n/B) boundary states:
3,584 extension elements (57,344 bytes), excluding common numerator,
coefficient, output and small setup arrays. The actual comparison allocates
one common capacity for all methods, including inactive maximum-root slots
and full powers. This is a necessary-buffer calculation for a future compact
implementation, **not** an allocated-memory, RSS or memory-bandwidth result.

## 4. Timing and controls

The fixed confirmation series runs six serial processes: rotations 0,2,4,
with one and four OpenMP threads in each round, thread order reversed in the
middle round. Each process executes all three shapes and five warm samples
per method. Method order rotates between samples. A retained reference is
computed outside the timers; each method receives a warm application before
samples. Numerator and output buffers are poisoned before every timed call.
All 450 timed calls are checked entry by entry for the active evaluations,
interpolant coefficients, both quotient arrays and the final output.
All methods use the same allocated buffers. Timers include challenge power
preparation, interpolation inverses, mixing weights, every arithmetic step,
and all required output writes/reorders. Allocation, fixture generation,
poisoning, oracle work, comparisons and destruction are outside. No cold,
Rust, HAL or full-proof timings are claimed.

GCC 14.2.0, Linux x86_64, `-O3 -std=c11 -Wall -Wextra -Werror -fopenmp`,
shared environment, no CPU affinity/frequency or external-load control.
Instrumented arithmetic counts are collected separately at one thread.
The reported ratio is the median of three within-process ratios of median
times, not a ratio of independently aggregated medians. Parentheses give
observed ranges, not confidence intervals. Below one favors the candidate.

| n | Roots | Threads | Reuse / whole | Reuse / blocked-serial | Reuse / blocked-fresh | A/A |
|---:|:---:|---:|---:|---:|---:|---:|
| 8,192 | 1,1 | 1 | 0.85479 (0.79896-0.89894) | 1.08343 (0.95002-1.09524) | 0.87625 (0.75463-0.91952) | 0.97637 (0.91398-0.99795) |
| 65,536 | 1,1 | 1 | 0.79642 (0.79532-0.79687) | 1.03027 (0.98017-1.07749) | 0.82828 (0.80561-0.85899) | 0.98897 (0.91286-1.02342) |
| 65,536 | 3,1 | 1 | 0.68889 (0.64277-0.70565) | 0.97825 (0.92006-1.03975) | 0.73915 (0.71731-0.75842) | 0.99540 (0.99529-1.02000) |
| 8,192 | 1,1 | 4 | 0.77730 (0.72829-0.77927) | 0.98585 (0.94854-1.13030) | 0.88102 (0.77155-0.96789) | 0.98448 (0.86292-1.14999) |
| 65,536 | 1,1 | 4 | 0.78061 (0.69638-0.81061) | 0.97831 (0.90383-0.99149) | 0.82219 (0.72417-0.84107) | 1.05683 (0.90493-1.07865) |
| 65,536 | 3,1 | 4 | 0.66432 (0.65324-0.68600) | 0.88846 (0.78703-0.93217) | 0.82604 (0.78603-0.86285) | 0.97743 (0.92202-1.01732) |

For 65,536 coefficients and four threads, the median paired comparisons
with blocked-serial are 16.277 -> 15.924 ms (1,1) and 24.110 -> 21.421 ms
(3,1), respectively. The incremental median reductions are 2.17% and 11.15%.
The three-pole case is favorable in all three processes, with reductions
6.78%-21.30%; the A/A variation is material, and no formal statistical
confidence or hardware-independent claim follows. The single-pole change
is small relative to same-source noise and is not a robust >=5% improvement.
On one thread the blocked-serial baseline is competitive or faster, with
no reliable increment from dividing in tiles. All eighteen reuse/whole and
reuse/blocked-fresh comparisons favor reuse. The stronger baseline and
A/A are essential: one must not attribute the entire whole-serial improvement
to the boundary-cache scheme. The existing measured Rust proof schedule is
not compared in this experiment. Do not combine these ratios with earlier
full-proof measurements or predict actual end-to-end speedups by multiplying
them.

## 5. Exact validation and reproduction

Every process also checks 164 small fixtures (n=1,2,4,8,16,32; supported
root-count pairs through 3; four input/challenge modes). For the independent
small oracle, the complete polynomials are evaluated by ordinary Horner and
the product of the reconstructed quotient and the full divisor is compared
coefficient by coefficient to the mixed numerator. The interpolants and
component layout are independently checked as well. All five schedules
match. Explicit negative tests inject an incorrect constant numerator
coefficient (serial and blocked checks reject it) and damage one retained
block evaluation (the boundary/remainder check rejects it). Zero challenge
and zero mixing-weight fixtures, maximal base-field coefficients, singleton
rows and distinct multiple roots are included. In zero-challenge multi-root
tests additional distinct points are additive offsets, not a claim that
upstream resamples challenges. The code assumes distinct roots and a tile
at least as wide as the interpolation degree. The large deterministic
fixtures compare against the independently ordered whole-serial computation.

Run serially from this directory, with assertions enabled:

    gcc -O3 -std=c11 -Wall -Wextra -Werror -fopenmp -DCOUNT_OPS -o check_count check_deep_blocks.c
    ./check_count 0 1 1 > counts-reproduced.json
    gcc -O3 -std=c11 -Wall -Wextra -Werror -fopenmp -o check_deep_blocks check_deep_blocks.c
    for r in 0 2 4; do
      if [ "$r" = 2 ]; then ts='4 1'; else ts='1 4'; fi
      for t in $ts; do ./check_deep_blocks "$r" 5 "$t" > "run-$r-$t.json"; done
    done

The instrumented counts reproduce byte-for-byte, including an independent
ASan/UBSan build (`-O1 -DCOUNT_OPS -fsanitize=undefined,address
-fno-omit-frame-pointer`, retaining other flags). The raw report's `counts`
object is the deterministic instrumented output; `runs` preserves the six
original timing objects, with exact source and executable SHA-256 values.
No exploratory timing sample is included in the confirmation series.

## 6. Admission boundary and next work

The most useful candidate for an actual prover is explicit proof-local
ownership of block evaluations from the tap evaluation until coefficient
mixing and division. It must bind the exact input coefficient buffers,
points, row/combination mappings and proof invocation. Do not build an
implicit pointer-keyed cache, retain challenge state across proofs, or change
transcript ordering. Support distinct points with verified preconditions;
fall back to the original path outside the proven contract. All terminal
remainder checks remain required. A proof-level candidate must preserve
commitments, all U coefficients and challenge order, FRI layout, verifier,
proof bytes and security parameters, and validate the same seals and invalid
inputs against unmodified upstream. Test against the strongest current
Rust proof schedule with appropriate A/A controls. The independent check
split and this DEEP scheme are separate candidate changes; measure each
and their combination rather than combine historical ratios.

No Rust toolchain is available in this environment. We did not implement
or test the upstream integration and did not repeat historical Rust
acceptance. No runtime source, dependencies, lockfiles, proof protocol,
security parameters or cryptographic primitives/assumptions were changed.
The mathematical experiments use only existing finite-field arithmetic and
synthetic data. They do not establish security qualification of the existing
backend. A strict finite Fourier saving template, saving recursion, generic
cyclic NTT accelerator and new full-proof speedup remain unestablished.
