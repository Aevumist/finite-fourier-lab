# WHIR interleaved RS: overlap recovery and coordinate-subspace encoding

Exact synthetic KoalaBear quintic arithmetic, continued from the
[committed-row consumer](../stir-transpose/codeword.md). This experiment
investigates the **next committed codeword itself**, not STIR weight
materialization. No upstream code, protocol, transcript, security parameters,
cryptographic assumptions, Rust dependencies or proof objects are changed.

## Actual operator and scoped constraints

Pinned Ziren source [`45d5232d`](https://github.com/ProjectZKM/Ziren/tree/45d5232d713fc5dc4fd258f768fc516b929f2b50):
[`stacked.rs`](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/whir/stacked.rs#L351-L475)
encodes each initial base-field stripe and combines all stripes with powers of
lambda; the first and later folds use transcript-derived extension challenges.
[Lines 577–620](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/whir/stacked.rs#L577-L620)
encode the folded extension-field coefficient vector, with zero padding and
interleaved width `2^next_ff`, before the old query indices are sampled.
The generic encoder's extra bit reversal is not part of this stacked path.
[`jagged.rs`](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/whir/jagged.rs#L68-L141)
and [compress defaults](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/whir/jagged.rs#L565-L615)
fix the representative height-21 folds `[3,6,6]` and `[2,4,4,4]`, starting
log inverse rates 1 and 5, escalating by three bits per commit. Do not change
parameters to make an optimization eligible. The number of actual stripes of a
particular proof and runtime phase shares are not measured here. The source
explicitly supports many stripes, including 544 as a core bound.
The field and power-basis convention are pinned through the same
[Plonky3 field source](https://github.com/ProjectZKM/Plonky3/blob/5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091/koala-bear/src/koala_bear.rs#L70-L78)
and [quintic extension](https://github.com/ProjectZKM/Plonky3/blob/5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091/field/src/extension/quintic_extension.rs#L1-L6):
`p=2^31-2^24+1`, `X^5=1-X^2`, embedded base-field root of order `2^24`
`0x6ac49f88`. Both the row order and field embedding need independent real
integration checks.

## 1. Exact cross-round polyphase recovery

Let B be the old leaf width, C the next leaf width, n the post-fold vector
length, d=n/C, R the old inverse rate. For each old row at y, the old columns
are `E_v(y)=sum_i f[B*i+v] y^i`. After the B-lane Lagrange fold with weights
`w_v`, the folded polynomial has evaluation

    A(y) = sum_v w_v E_v(y).

For initial base stripes s, replace this by
`sum_{s,v} lambda^s w_v E_{s,v}(y)`. This is an exact identity in the extension
field, using already committed rows. The weights are known only after their
original sumcheck challenges have been sampled. It does not replace the
coefficient-domain fold needed by the rest of the original prover.

Write `A(y)=sum_{v=0}^{C-1} y^v P_v(y^C)`, with `P_v` the next residue-class
polynomials. For a primitive C-th root omega,

    P_v(y^C) = y^(-v)/C * sum_{j=0}^{C-1} omega^(-j*v) A(y*omega^j).

The old row domain has size n*R; its C-th powers cover d*R new rows, exactly
one eighth of the new row domain d*8R with coherently nested generators.
In natural row order the overlap indices are 8*j. In a d-point coset
partition of the new domain, the old coset a recovers new coset 8*a. The
normalization and twiddle are mandatory; one old row alone does not supply
all next columns. The remaining seven eighths still need encoding. The old
codeword is an existing commitment, not free new data: every read, fold,
inverse C-point transform, scale and output write is needed for this route.

## 2. Exact arithmetic screen against a strong zero-support control

For a degree-d coefficient vector, use separate d-point cosets, or equivalently
zero-pruned top DIF stages. With k=log2(d), each d-point radix-2 transform
uses d*k additions/subtractions and d*k/2-d+1 nonunity twiddle multiplies.
Each nonidentity coset adds d-1 coefficient twists. Thus the old-overlap
control with R cosets and C extension columns costs

    5*C * (R*(d*k+d*k/2) - (d-1)).

The full control substitutes 8R. The declared recovery uses an ordinary
inverse C-point FFT and precombined `y^(-v)/C` scales. For the initial K
base stripes, one old-row fold costs `5*(2*B*K-1)` base operations, with
precomputed extension weights; for a later extension-input transition even
free extension products leave `5*(B-1)` additions. Here and below the model
counts base operations equally, excludes planning/table setup and address
arithmetic, and does not lower-bound every possible algebraic circuit.

| Transition | B | C | d | Re-encode old overlap | Later fold + IFFT additions only (all scalar products free) |
|---|---:|---:|---:|---:|---:|
| core 0 | 8 | 64 | 4096 | 45,875,520 | initial base stripes |
| core 1 | 64 | 64 | 64 | 2,928,960 | 22,609,920 |
| compress 0 | 4 | 16 | 32768 | 1,884,815,440 | initial base stripes |
| compress 1 | 16 | 16 | 2048 | 691,896,400 | 796,917,760 |
| compress 2 | 16 | 16 | 128 | 220,190,800 | 398,458,880 |

Every later transition loses under this literal dot-plus-inverse-FFT model,
even if all scalar multiplications are free. This does not rule out a different
joint fold/encoder circuit. Initial core loses already at K=1 (17,080,000
extra operations). Initial compress has a conditional saving on the overlap:
789,053,520 ops at K=1, 117,964,880 at K=2, and a 553,123,760-op regression
at K=3. These correspond to about 5.23% and 0.78% of the full encoder's
15,096,873,040 operations for K=1 and 2, before planning and other work.
Do not use the reuse path merely because a row is available.

## 3. Changed model: encode independent basis coordinates, not five arbitrary columns

The base-field coordinate vectors of the initial folded values lie in the span
of the K*B extension constants `lambda^s*w_v`. DFT has base-field coefficients.
If this span has dimension r<5, choose r independent **original public-basis
coordinates** (pivot columns) by exact elimination. Every input coefficient
is determined by these coordinates with a fixed linear reconstruction matrix.
Encode only the r coordinates and restore the missing coordinates of every
output before commitment. This retains the actual original quintic basis,
full output, row order and Merkle leaf bytes. It is not a change of field or
proof format. If rank is full, fall back to the ordinary path; a general
implementation must verify actual rank and coordinate mapping, account for
planning, and must not assume rank from the protocol name. No new openings.

For compress round 0 and a single base stripe B=4, rank is at most four.
This is not true in general for two stripes. For the power-basis element theta,
choose challenges theta and theta^2: the four weights span
`1, theta, theta^2, theta^3`; adding lambda=theta for a second stripe gives
rank five. Core B=8 can attain rank five even with one stripe using
challenges theta, theta^2, theta^4. Later extension-input folding is surjective
when at least one weight is nonzero, and does not enforce a rank defect.
These are explicit field witnesses, not probabilistic assertions about the
actual number of stripes or actual transcript challenges.

The full-domain rank-r cost, excluding setup, is

    (r/5)*full_control + (5-r)*(2*r-1)*n*8R.

The second term restores each omitted coordinate via r multiplications and
r-1 additions at every output. At first compress, r=4, this gives
13,017,022,528 vs 15,096,873,040 operations, a 13.777% reduction. If the
same single-stripe case also uses old overlap recovery on the r coordinates,
its full-domain analytical saving becomes 2,711,093,328 operations (17.958%).
That calculation accounts for all output restoration; it is not a full-domain
execution or runtime extrapolation. The conditional rank change is elementary
linear algebra, **not the paper's strict finite saving template**.

## 4. Direct scalar cross-coset prediction has a near-full-rank residual

The motivating November 24 paper's
[prediction and spectral repair](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex)
uses a known small exceptional set per frequency. It cannot be transferred to
arbitrary shifted cyclic DFTs by simply predicting a new coset from a fixed
scalar combination of earlier cosets. Let T_c = F_d D_c, where D_c has diagonal
`g^(c*t)` for distinct degree indices 0<=t<d and g is the full-domain root.
Predict T_(a+h) using h consecutive prior cosets T_a,...,T_(a+h-1), with
fixed scalars b_i. The residual is

    F_d diag(g^(a*t) q(g^t)),  q(X)=X^h-sum_{i=0}^{h-1} b_i X^i.

F_d and the monomial diagonal are invertible. The h-degree monic polynomial
has at most h roots among the distinct g^t. Therefore residual rank is at
least max(d-h,0), attained by choosing q with min(d,h) of these distinct roots
(and extra factors when h>d). This bound applies to **fixed scalar mixing of
consecutive cosets in the same row coordinates** only, not frequency-dependent,
nonlocal, arbitrary tensor or cyclic Fourier circuits.

At first core (d=4096, 16 cosets), even 15 prior cosets leave residual rank
>=4081. At first compress (d=32768, 256 cosets), even 255 prior cosets leave
rank >=32513 (99.22%). Later small-degree/high-rate shapes may have enough
prior cosets to reach zero rank, but scalar mixing of many full rows has its
own costs; no saving is claimed. `rs_model.py` checks 28 exact polynomial
rank-attainment examples, and records native-scale bounds. This gives a new
scoped obstruction to direct low-rank cross-coset repair, not a general Fourier
lower bound. The fixed-prime tensor saving recursion and useful cyclic bridge
of the paper remain open in this lab.

## 5. Executed evidence and timing boundaries

`rs_model.py` executes 324 small exact cases across old widths 2/4/8, next
widths 2/4/8, rates 1/2/4, three lengths, 1/2/3 base stripes and arbitrary
extension inputs. It compares overlap recovery and projected outputs with
independent Horner evaluation over the whole new small domain, tests explicit
rank witnesses, and checks the 28 rank certificates above. The complete
`result.json` reproduces byte-for-byte.

`project.c` times an explicit canonical-field, zero-support coset radix-2
control versus compact rank-projected encoding with every output restored.
The actual first-compress degree d=32768 and C=16 are used. R_new=256; only
cosets 0,1,255 are executed. In three independent processes, three rotating
order repetitions for each selected coset, every candidate matches every
output byte of the control. Independent Horner checks all small rows or seven
large rows per coset. Timing includes input twist/copy, FFT, and reconstruction;
fixture generation, plans/twiddle tables, allocations, old codeword generation,
verification, and Merkle are excluded. Rank-4 and rank-3 random subspace
controls are synthetic; rank three is not a claim about a real proof.

`overlap.c` uses the same control, with actual quintic fold weights from two
synthetic challenges, powers of lambda, and one/two base stripes. It generates
the **complete old selected coset** outside timing, not the complete old
matrix. Recovers the corresponding complete new coset from its old row
values, not just a selected-row Horner oracle. For K=1 it also executes rank-4
projection alone and joint projected overlap recovery. Selected new cosets
0,8,248. The same output bytes and independent Horner samples are checked.
Gathering old rows, dot products, inverse FFT, scales, output reconstruction
and writes are timed. Preparation of the fold weights, old selected codeword,
scale tables, and already folded coefficient input is excluded. K=2 rank
projection is not attempted; zero fields in raw records mean unavailable.
All challenges are synthetic fixed comparison inputs. No entire full-size
compress matrix, new commitment, PoW, proof, or full prover has been executed.

Median milliseconds and paired ratios over the 27 samples of each shape:

| Dataset | A | A/A | Projection | Old reuse | Joint | Paired ratio(s) vs A |
|---|---:|---:|---:|---:|---:|---|
| rank 4 | 118.832 | 116.224 | 99.045 | — | — | 0.82962 |
| rank 3 | 116.988 | 117.745 | 76.135 | — | — | 0.65639 |
| K=1 overlap | 120.251 | 121.432 | 97.803 | 52.579 | 46.957 | 0.80813 / 0.43603 / 0.38781 |
| K=2 overlap | 122.915 | 122.362 | — | 69.990 | — | 0.57418 |

Each of 108 paired timing records passes exact full-output comparison (two
controls and candidate methods per record); 16 projection and 9 overlap
small profiles pass ASan/UBSan. The report retains A/A ranges and per-coset
paired ratios. Different datasets cannot be combined as independent speedups.
The 17.04% projected and 61.22% joint reductions are **selected-coset C
measurements**, not full-domain encoding or proof time. Actual initial stripe
counts, full-matrix memory traffic, scale-table costs, Rust SIMD/Montgomery,
Merkle, GPU residency and whole-proof phase shares remain unqualified.

## Reproduce

```sh
python3 rs_model.py > reproduced.json
cmp reproduced.json result.json
cc -O3 -march=native -Wall -Wextra -Werror project.c -o project
cc -O3 -march=native -Wall -Wextra -Werror overlap.c -o overlap
cc -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -Wall -Wextra -Werror project.c -o project-san
cc -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -Wall -Wextra -Werror overlap.c -o overlap-san
for k in 1 2 3 5; do for r in 1 2 3 4; do ./project-san "$k" 2 3 "$r" 0 1901; done; done
for k in 1 3 5; do for K in 1 2 3; do ./overlap-san "$k" "$K" 0 2001; done; done
for r in 4 3; do for seed in 1901 1902 1903; do ./project 15 4 8 "$r" 3 "$seed"; done > "new-rank$r.jsonl"; done
for K in 1 2; do for seed in 2001 2002 2003; do ./overlap 15 "$K" 3 "$seed"; done > "new-overlap-$K.jsonl"; done
python3 report.py
```

The report reads committed raw timing records. New timings will vary. Source,
raw result and executable hashes and generic toolchain identity are retained
in `provenance.json`. Rust/Cargo validation is not executed in this C/Python
research environment; no Rust source or lockfile is changed.

## Next decision

First qualify the actual initial stripe count and phase shares, then run a real
Rust host trial with explicit proof-local matrix ownership and rank/fallback
checks. Compare complete encoded matrix and commitment bytes, transcript,
proof and independent verifier; include all memory/setup costs and end-to-end
timings. Do not apply the rejected later-round dot-plus-IFFT schedule.
For the original paper goal, change the remaining independent-input operator:
initial base-field stripe encoding has real volume but generic full rank;
seek a jointly charged tensor/cyclic network using actual zero-support and
shared phase structure, rather than another fixed scalar cross-coset repair.
No strict paper-derived finite template, recursive saving, cyclic accelerator,
complete STARK, real zkVM/application proof acceleration, or new security
qualification is established by this experiment.
