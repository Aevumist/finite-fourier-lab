# Transposed sparse multipoint evaluation in WHIR

Exact synthetic KoalaBear arithmetic, five coordinate planes, single-thread
C experiments. No modified upstream prover, complete proof, GPU result, or
security change. This is a source-grounded candidate consumer for the
finite-Fourier paper, not a realization of its finite saving recursion.

## Source contract

Pin [Ziren 2.1 announcement](https://www.zkm.io/blog/ziren-2-1) and public
source commit [45d5232d](https://github.com/ProjectZKM/Ziren/tree/45d5232d713fc5dc4fd258f768fc516b929f2b50).
The exact `stacked.rs` and `sumcheck.rs` blobs also match at the independently
checked main revision `f25704f8d1ce3d0106f56e56030760626251a352`; the profile
file has since changed. The announcement is not a Git tag assertion.

* [`stacked.rs` lines 649-669, 747-785](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/whir/stacked.rs#L649):
  samples the actual indices, forms powers of `g_prev`, obtains each STIR
  value, observes the required commitments and samples batching challenges,
  then passes the corresponding monomial points and batching coefficients
  to the weight absorption (host fallback if no resident engine absorbs).
* [`monomial.rs`](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/whir/monomial.rs):
  `map_to_pow_lsb` and `mono_table_lsb` imply weight i for query j is r_j^i,
  not a Lagrange weight.
* [`sumcheck.rs` lines 245-284](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/whir/sumcheck.rs#L245):
  claim updates are separate from weight absorption. The source records a
  historical host hotspot: 84 constraints and 2^17 monomial table entries,
  followed by weighted accumulation. That is upstream historical evidence,
  not a measurement of the current profile on our CPU or GPU.
* [`jagged.rs`](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/whir/jagged.rs)
  specifies the representative default core and compress shapes (stacking
  log 21; round-0 folds 3 and 2; starting log inverse rates 1 and 5;
  first-round query counts 256 and 45). Check actual run parameters before
  integration. No parameters are changed here.
* [`kb31_poseidon2.rs`](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/kb31_poseidon2.rs#L12)
  defines KoalaBear and the quintic extension. Since 2^24 divides p-1 for
  p=2130706433, any extension root of order D=2^k, k<=24, lies in the
  embedded base field. The actual subgroup generator and its ordering
  must be preserved. The experiments use a canonical primitive root of the
  required order, not a claim of upstream bit-identical proof bytes.

For N=2^n output weights, D=2^k domain size, and Q query occurrences,
write r_j=omega^index_j and c_j for the batching coefficient. The operation
is w_i += s_i, s_i=sum_j c_j r_j^i, 0<=i<N. It is the transpose of
restricted univariate multipoint evaluation. It has at most Q independent
input coefficients per coordinate plane, not D independent input values.
The existing extension coefficient vector has five coordinates, and all
r_j are base scalars; each coordinate is computed exactly and separately.
Repeated indices are summed, never resampled or dropped from the transcript.
The direct recurrence comparator already avoids extension-field tables and
extension multiplications. It is not a timing of Ziren's existing Rust path.

## Exact alternative models

1. `stir.c`: dense prefix DIT and sparse prefix DIT. Sort bit-reversed
   frequency indices and sum duplicates; recursively skip structurally
   zero subtrees and all unneeded output positions. The output is in
   natural index order. Scratch is bounded by the sum of truncated child
   lengths along one recursion path. When the domain is much larger than
   the prefix, several upper levels retain the same prefix length, so
   even pruning need not be competitive.
2. `series.c`: write S(z)=sum_j c_j/(1-r_j z)=P(z)/D_0(z) with
   D_l(z)=product_j(1-r_j^(2^l) z), deg P<Q. Construct the common
   reciprocal by D_l(z)D_l(-z)=D_(l+1)(z^2), splitting the numerator of
   1/D_l into its even and odd short filters. The five planes share the
   reciprocal and its block transforms.
3. `newton.c`: given R_n=1/D_0 mod z^n, the residual
   E=(D_0 R_n-1)/z^n has degree <Q. Thus
   R_(2n)=R_n-z^n (R_n E mod z^n) mod z^(2n).
   Only the tail of D_0 R_n is needed. For n>=Q it depends on the last
   Q coefficients of R_n. Truncation for n<Q is exact. This removes
   repeated denominator construction and uses only one short filter in
   each lift. Finish with five short numerator convolutions, sharing the
   forward transform of each reciprocal block.
4. `overlap.h`: use cyclic overlap-save rather than overlap-add. Retain
   only uncontaminated output coefficients, pair forward DIF with inverse
   DIT without the spectral permutations, pre-scale fixed filter spectra.
   This reduces measured arithmetic but loses wall time in final tests.
   It is retained as a negative runtime control, not selected by counts.

The finite implementation uses elementary exact arithmetic and ordinary
short NTT convolution. Roots, denominator, numerator and filters depend on
the current queries/challenges; no cross-proof cache or earlier challenge
sampling is assumed. Duplicate roots and zero coefficients are allowed.

## Mathematical transfer of the paper, and finite gate

Reference: OpenAI, [The logarithmic exponent of finite Fourier transforms](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026),
`build/packing.tex`, formal polynomial multiplication theorem, including
its fixed-operand linearization. The theorem gives division-free
multiplication M(t)=O_alpha(t(1+log t)^alpha), alpha>1/2, over arbitrary
fields. This is a different, direct polynomial-product consumer of the
paper, without the expensive complete cyclic-NTT-to-Walsh bridge.

For Q<=N and fixed coordinate count, a balanced product tree of leaves
(D_j,P_j)=(1-r_j z,c_j) combines (D1D2,P1D2+P2D1) in
O(Q (1+log Q)^(alpha+1)) operations. The implementation here instead
uses a simple quadratic small-Q setup. For each Newton lift n>=Q, the
short residual tail is a truncated product of length O(Q), and a length-n
by length-Q convolution splits into blocks of O(Q), costing
O((1+n/Q) M(Q)), including overlap accumulation. For n<Q, ordinary
truncated products cost O(M(n)). The geometric series of lift lengths,
plus the final five numerator products, therefore gives

    O_alpha((N+Q log(Q+1)) (1+log(Q+1))^alpha + Q log D)

field operations including query-root construction, when using the paper's
multiplication circuits for the products. If Q grows, Q log Q=O(N) and
root setup is not dominant, this transfers the sublogarithmic exponent to
the query count rather than the full domain length. For fixed Q the
operator already has a linear output-size bound, so this theorem does not
predict an asymptotic exponent win in N alone. Neither the product-tree
version nor the paper's strict finite convolution circuits have been
implemented in this experiment. The theoretical bound is not a finite
runtime prediction.

Finite target from the executed core counts, seed 1601: the sparse control
counts 31,718,305 add/sub, multiply and negation operations in total.
The overlap-save Newton path counts 44,655,784, of which 41,593,343 are
inside short convolutions and 3,062,441 outside. Holding that latter toll
fixed, a replacement must cost strictly less than 28,655,864 counted
operations across those convolution calls: over 31.10% reduction versus
the existing convolution schedule. The three seeds require reductions
of 31.10-31.30%. This is a necessary counted-arithmetic target for this
particular consumer and equal unit weights, not a universal lower bound,
a sufficient runtime gate, or an instruction to weaken protocol parameters.
The historical 23-axis independent-frame template cannot simply be placed
inside these short products; the output-only/rank-Q model is the new scope.

## Measured evidence

The final binary (`newton.c`) compares all candidates on identical query
occurrences and initial nonzero weights; every full output is compared
by `memcmp` to the direct recurrence. Three independent processes per shape,
three rotating-order samples per method per process. The two A/A methods
invoke exactly the same sparse and overlap-save function as their named
controls. All times are medians in ms (126 timed calls including A/A).

| Shape (k,n,Q) | Direct | Sparse prefix | Series | Short Newton | Overlap-save Newton |
|---|---:|---:|---:|---:|---:|
| Core (19,18,256) | 512.184 | 24.163 | 116.584 | 103.318 | 121.413 |
| Compress (24,19,45) | 176.925 | 218.304 | 167.855 | 150.551 | 172.969 |

Median paired ratios (candidate/baseline): core sparse/direct 0.04683,
compress short Newton/sparse 0.69446, short Newton/direct 0.85621.
The core sparse A/A range is 0.6881..2.5268; compress sparse A/A is
0.8176..1.6792. Overlap-save/same-source A/A is also material (see raw
records). All nine compress short Newton/direct comparisons are favorable
(0.8293..0.8655), but the comparison is standalone arithmetic, not a
statistical admission result on a production host. Overlap-save loses to
ordinary short Newton in all 18 paired samples despite fewer counted ops.
Keep sparse for core and short Newton for the high-expansion candidate;
no cross-shape extrapolation or multiplication of speedups.

Separate three-process, two-sample core dense-control experiment:
545.605 ms direct, 65.275 ms dense prefix, 29.437 ms sparse prefix; median
paired sparse/dense ratio 0.43466. Plan setup in those processes is
2.688..2.982 ms, reported separately. `dense-core.jsonl` preserves it.
The paired suite excludes shared plan setup, includes all method-specific
allocations and scalar preparation, and excludes fixture generation and
initial-weight copying equally. The count ledger includes selected
add/sub/mul/neg operations in the executed loops, not every address,
copy, root exponentiation, inversion, allocation, or setup operation.
It is not a full CPU instruction or complete proof cost ledger.

## Reproduce and next qualification

GCC 14.2.0, Linux x86_64; no host-specific identifiers or binary artifacts
published. The final benchmark executable and source hashes are in
`provenance.json`. No Rust source, SDK lock or live runtime changed.

```sh
cc -O3 -march=native -Wall -Wextra -Werror stir.c -o stir
cc -O3 -march=native -Wall -Wextra -Werror series.c -o series
cc -O3 -march=native -Wall -Wextra -Werror newton.c -o newton
./stir test
./series test
./newton test
for seed in 1601 1602 1603; do ./newton 19 18 256 3 "$seed" 0; done > core-new.jsonl
for seed in 1601 1602 1603; do ./newton 24 19 45 3 "$seed" 0; done > compress-new.jsonl
for seed in 1301 1302 1303; do ./stir 19 18 256 2 "$seed" 0; done > dense-new.jsonl
```

Each test sweep exercises 704 cases over small domain/prefix shapes,
including empty, duplicate and clustered query indices, against an
independent power-sum oracle. The newton sweep checks both Newton variants
for each case. All sweeps pass normal and ASan/UBSan builds (`-O1 -g
-fsanitize=address,undefined -fno-omit-frame-pointer -Wall -Wextra -Werror`).
All 36 final count records reproduce exactly using the same commands with
zero timed repetitions. The dense benchmark is a separate earlier final
source series; use only its own paired ratio, not a ratio across suites.

A real integration must pass the actual query indices, root and coefficient
order into the specialized host weight kernel, preserve the claim, OOD
weights, commitments, grinding, transcript and all verifier checks, and
fall back for unsupported roots/shape. Never merge query occurrences in the
transcript; merging is only an internal linear evaluation. No new crypto
primitive, challenge choice, proof parameter, or soundness/zero-knowledge
assumption is introduced. This candidate only addresses host STIR monomial
weight absorption; resident GPU engine and complete WHIR/zkVM performance
are unmeasured. Measure the actual upstream CPU path and whole proof with
identical inputs, proof settings and verification, then consider whether
this kernel deserves integration. The mathematical research remains focused
on an actually executable short-convolution/partial-output strict saving
that beats the strong sparse prefix baseline, not independent full-array
transform padding or endless conventional NTT tuning.
