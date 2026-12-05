# Persistent reciprocal spectra and output-only lifting

Scope: exact synthetic KoalaBear STIR weight absorption, five independent base-field
coordinates, single-thread C. This continues [the transposed sparse evaluation
experiment](README.md) at the same query/output/domain shapes. No upstream prover,
protocol, transcript, security parameters, SDK, or dependency lock changes. The
November 24 paper's strict finite saving circuits are still not implemented.

## Change the operator rather than the FFT parameters

Write the actual transposed evaluation as five series `S_l=P_l/D`, with the
common denominator `D=prod_j(1-r_j z)` and `deg P_l < Q`. Repeated roots are
allowed; no query occurrence is removed from the transcript. Let `R=1/D`,
`S_l,n=S_l mod z^n`, `R_n=R mod z^n`. For `n>=Q`,

    D S_l,n - P_l = z^n E_l,n,  deg E_l,n < Q.
    S_l,2n = S_l,n - z^n (R_n E_l,n mod z^n).

The first equality follows from congruence modulo `z^n` and the degree bound.
For the second, multiply by `D` and reduce modulo `z^(2n)`; the correction
cancels the residual because `D R_n = 1 mod z^n`. The same identity holds for
`R_n` with numerator 1. The five output prefixes and reciprocal thus share one
source in every lift, rather than building a full reciprocal and then doing
five separate full-length numerator convolutions. The last lift needs no new
reciprocal. At the initial power-of-two length `b0>=Q`, use the existing exact
sparse Fourier prefix for `S_l,b0`, so the numerator need never be constructed.
The coefficients of `E_l,n` depend only on the last Q coefficients of the old
prefix: the tail of its product by D. That tail is computed by a short NTT
product without wraparound, with a shared fixed denominator spectrum.

For a length-L cyclic transform, let `B=L-Q+1`. Each overlapping reciprocal
window consists of up to Q-1 prior coefficients and B new coefficients, with
zero extension. Its cyclic convolution with a length-Q filter is uncontaminated
at positions `[Q-1,Q-1+B)`. (Wraparound terms have index at most Q-2.) Use the
same grid for all lifts. Every complete reciprocal window in an earlier lift
has identical contents in every later lift: coefficients are appended, never
modified. Reuse its bit-reversed forward spectrum; rebuild the formerly partial
last window only if its valid length grows. There is no cross-proof cache or
keyed hidden state. The allocation of cached spectra is at most
`ceil((N/2)/B)*L` base words. In the no-cache control the identical output
algorithm recomputes the window spectrum each time. The allocation, denominator,
head, filters, reciprocal, window transforms and all new work are timed inside
each candidate call; common plan setup and fixture generation remain outside as
in the preceding experiment. The plan chooses the original short-filter rule
`L=next_power_of_two(4Q)`, not a fitted parameter search.

A further exact control computes only the valid inverse-output interval.
In a radix-2 DIT stage of width s, the requested final index set projects
modulo s. Each desired output of the next stage needs the two inputs at its
residue modulo s. Induction backward from the final stage therefore permits
skipping all outputs outside the projection. A live butterfly uses one twiddle
unless its twiddle is 1, and only the required sum and/or difference. The
range code implements that projection without changing normalization or order.

Finally a stronger sparse control compresses each maximal unary frequency-tree
path. If the k-bit frequencies share low residue u modulo `2^(k-m)`, then

    f(i) = omega_k^(u*i) g(i mod 2^m).

The phase can be applied once as a base scalar, rather than applying it to
all five planes at each skipped level. For nonzero u the period is
`2^(k-v2(u))`, with a sign reversal at half that period; the inner period
`2^m` divides the half-period. Use the already available root table where its
length suffices, otherwise a scalar recurrence. The control does not change
the set or order of outputs. This is an exact restricted-output model, not the
paper's full independent-array saving.

## Exact finite certificate: the remaining cost is the output map

`persistent_report.py` derives the inverse-operation ledger from the actual
window geometry and raw counts, independently of the measured totals. At
width L a full inverse costs `3*L*log2(L)/2-L+1` counted add/sub and multiply
operations (the L-1 unit twiddles are skipped). The script counts the projected
output set for the pruned version at every stage and asserts both measured
count differences: saved windows times this cost, and full minus pruned
inverse cost. It does not count address arithmetic, all allocation/copy costs,
root exponentiation, or CPU instructions; equal unit arithmetic weights are
only a mathematical comparison.

For `(D,N,Q)=(2^19,2^18,256)`, L=1024, B=769. There are 346 window visits,
1,905 output inverses, 180 constructed spectra and 166 reuses. The reusable
window count is exactly the executed count, not an asymptotic estimate.
The complete joint route reduces 39,686,682 to 37,306,740 operations (seed
1601); output pruning reduces this further to 36,763,696. The preceding
short Newton and overlap-save Newton execute 48,832,328 and 44,655,784.
But the original sparse comparator uses 31,718,305, and the compressed
frequency-tree comparator 31,464,034. Even making all remaining input-window
FFTs free leaves 34,183,036 operations, above both comparators. This rejects
further input-window caching as the sole solution within this model.

The output inverses alone cost 27,311,985 unpruned or 26,768,941 pruned
operations. With the other executed costs held fixed, the pruned inverse
operator must cost at most 21,469,278 operations to achieve a strict total
count win against the stronger counted sparse control. Across the three
seeds the required inverse reduction is **19.80-20.34%**, not a general
Fourier lower bound. The timing gap in core is larger than the count gap;
meeting the count threshold would not by itself establish a runtime win.

The paper's polynomial multiplication theorem still provides the symbolic
short-product bound described in the previous README. Here the relevant
finite problem is a fixed/common-operand, partially observed Toeplitz product
or a joint inverse-output operator, with different filters and many repeated
windows. There are only 8-bit query counts and 10-bit local FFTs in the core
shape; an independent-array 23-axis catalytic construction cannot be inserted
as-is. The next mathematical target is to reduce the output operator itself,
not to optimize the exhausted input-cache-only direction. The above is a new
finite budget for a different computational graph, not an implementation of
the asymptotic theorem.

## Actual timings and exactness

Final executable: three independent processes per shape, three rotating-order
repetitions per process, all methods compare the entire output including
nonzero initial weights by `memcmp` to the independent direct recurrence.
Each row below gives the median of nine times, in ms. A/A names execute the
same corresponding function; the pairing is within seed and repetition.

| Shape | Sparse | Compressed phase | Short Newton | Overlap-save Newton | Joint uncached | Joint cached | Joint pruned |
|---|---:|---:|---:|---:|---:|---:|---:|
| Core (19,18,256) | 23.953 | 23.847 | 106.283 | 108.582 | 89.608 | 83.447 | 81.415 |
| Compress (24,19,45) | 215.473 | 238.080 | 156.290 | 154.573 | 124.223 | 113.938 | 109.197 |

Compress joint cached / short Newton paired median ratio 0.73710 (range
0.60306-0.89764); joint cached / sparse 0.52629 (0.46273-0.65354).
Joint cached / identical uncached schedule is 0.91679, with one or more
unfavorable comparisons (range 0.90100-1.15788); the complete model change
has a stronger observed gain than cache timing alone. Core remains about
3.45x slower than sparse (paired median). Compressed phase has a small
core counted-operation saving but no reliable time gain and loses on the
compress workload. Output pruning reduces exact counts in both shapes but
its incremental timings are not distinguished from A/A variation. Keep
these controls and do not claim a speedup for them. Compress joint cached
is a competitive arithmetic candidate, not a measurement of the upstream
host or resident GPU path, WHIR, or a complete proof.

All 180 timed outputs match. 1,296 distinct small cases compare four new
routes (cached/uncached joint, pruned joint, compressed phase) to an independent
power-sum oracle including empty, duplicate, clustered and singleton supports;
normal and ASan/UBSan builds pass. All 42 final operation-count records
reproduce byte-for-byte in independent executions. `persistent-summary.json`
contains paired ranges, exact inverse costs and scoped gates. No old test
suites were repeated as a substitute for these new tests.

## Reproduction

Run from this directory. Preserve the historical `newton.c` bytes (and its
provenance) by generating a temporary include with just the historical CLI
entry point renamed. The generated header is not a new implementation.

```sh
build=$(mktemp -d)
sed 's/^int main(/int newton_main(/' newton.c > "$build/newton_driver.h"
cc -O3 -march=native -Wall -Wextra -Werror -I "$build" -I . persistent.c -o "$build/persistent"
"$build/persistent" test
cc -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -Wall -Wextra -Werror -I "$build" -I . persistent.c -o "$build/persistent-sanitized"
"$build/persistent-sanitized" test
for seed in 1601 1602 1603; do "$build/persistent" 19 18 256 3 "$seed" 0; done > core-new.jsonl
for seed in 1601 1602 1603; do "$build/persistent" 24 19 45 3 "$seed" 0; done > compress-new.jsonl
python3 persistent_report.py
```

The summary script reads the committed original records, not the new timing
samples; compare new count records with the original records separately.
Source, input-source pins and benchmark executable hashes are recorded in
`persistent-provenance.json`. No Rust toolchain was available here. The real
host integration and verified complete proof comparison remain outstanding.
