# An executed Hamming-code compression of spectral repair

The paper's [shift predictor and spectral repair][repair] can be specialized
to **eight independent input rows** for seven binary queries. The literal
set of all complementary shifts has 64 rows. A perfect Hamming code reduces
that independent input batch by a factor of eight while preserving its
exceptional fraction, and a selector polynomial handles its two different
exceptional values with **one full check transform**.

The [dependency-free checker](../scripts/paper_hamming_repair_check.py)
executes the complete algorithm in ordinary coordinates over BabyBear.
At child width `f=1`, both executed variants match every one of the 131,072
entries of eight independent 16,384-point unnormalized Walsh transforms.
The common-partial-basis variant uses **122 child-axis calls versus 112
direct calls**, so it **does not pass the strict-saving gate**. The ordinary
variant uses 330 calls. Neither executes the paper's shared rectangles,
saving recursion, a cyclic NTT, or a prover.

The row reduction is a finite specialization derived here from the paper's
prediction and repair mechanism. It is not an eightfold runtime improvement
or a measured eightfold reduction in peak memory. No timing is collected.

## 1. The compressed shifts and their exact exception set

Let `K_0,...,K_6` be commuting involutions, and `F=K_0...K_6`. At a
frequency write `q_j=(-1)^k_j` and `z=product(q_j)`. For a shift `beta`, set

```text
sigma_j = (-1)^beta_j
t_beta  = product(sigma_j)
S_beta  = sum_j sigma_j K_j
P_beta  = t_beta (S_beta^3 - 7 S_beta) / 6.
```

Division by six is valid in BabyBear. This is a field-specific finite
specialization, rather than an assertion that this displayed formula works
over every coefficient ring in the manuscript.
If `c=weight(k xor beta)`, its multiplier is correct on the count window
`2<=c<=5`. The multiplier ratios outside that window are:

| Count c | Predictor multiplier p / z |
| ---: | ---: |
| 0 or 7 | 49 |
| 1 or 6 | -15 |
| 2, 3, 4 or 5 | 1 |

Take the binary Hamming parity-check matrix whose seven columns are the
nonzero three-bit vectors, in integer order `1,...,7`. Its nullspace is a
binary `[7,4,3]` code. Every seven-bit word is within distance one of exactly
one codeword: a zero syndrome needs no correction, while a nonzero syndrome
identifies its unique error position. The all-ones word is in the code.
Quotient codewords by complementation and choose the representatives

```text
0, 7, 25, 30, 42, 45, 51, 52.
```

They are the binary span of `7,25,42`, ordered by their three coefficient
bits. At every sign pattern, exactly one representative is at distance
`0,1,6,7`. It is the unique exceptional input row. Of the 128 sign patterns,
16 give exceptional ratio `49`, and 112 give ratio `-15`.

Each representative is exceptional on 16 of the 128 patterns. Consequently
any choice of shifts has average exceptional fraction `1/8`. If at most one
exceptional row is required, disjointness gives `16R<=128`, or `R<=8`.
This construction attains that largest one-error batch. It improves the
batch size needed for that fraction; it cannot improve the fraction itself.
Using all 64 complementary representatives instead gives eight exceptional
rows at every frequency.

## 2. A one-check repair with two exceptional values

The five-query experiment's constant-defect division cannot be reused:
here `z-p` is either `16z` or `-48z`. Instead form the exact exceptional-row
selector

```text
Delta_beta = (P_beta^2 - 34 F P_beta + 33 I) / 768.
```

For the three possible values `u=z*p` in `{1,-15,49}`, this polynomial is
zero at `u=1` and one at the other two. Define

```text
hx = sum_beta X_beta
hp = sum_beta P_beta X_beta
r  = F hx - hp
Y_beta = P_beta X_beta + Delta_beta r.
```

At a frequency, all summands in `r` vanish except the unique exceptional
one. The selector sends that residual to precisely its own row. Thus
`Y_beta=F X_beta` for arbitrary independent input rows. Only `hx` receives
a full `F` application; no full transform is applied separately to an
original input as a hidden correction oracle.

These are identities in seven independent involutions, so they apply for
every positive child width. The full-array execution below is bounded to
`f=1`; this distinction is recorded in the result.

## 3. Selector synthesis without squaring the predictor

The Walsh expansion of the radius-one ball and its complement gives

```text
16 Delta_beta = 2 I
              + sum_(|S|=2) sigma_S K_S
              - sum_(|S|=6) sigma_S K_S.
```

All weight-four coefficients vanish. Here `K_S=product_(j in S) K_j`.
Across the eight shift representatives, subsets with the same character
can be grouped before one fixed eight-row Walsh transform.

Number query positions by the nonzero syndrome columns `1,...,7`.
For each column `i`, the pairs satisfying `a xor b=i` partition the other
six columns into three disjoint pairs. Their three weight-two monomials
and the weight-six monomial omitting `i` have the same nontrivial character.
There are seven such character classes. The coefficient for that class is

```text
g_i = (K_a K_b + K_c K_d + K_e K_f - K_all_except_i) r.
```

Coefficient zero is `2r`. Place each `g_i` at its three-bit character,
apply `H_8` across those eight coefficient rows at each ordinary address,
and add one sixteenth of the result to `P_beta X_beta`.
The row transform uses `24n` additions; it is fixed row mixing, not an
uncharged width-`f` address transform. Group formation uses `22n` additions
including `2r`, and the final repair adds `8n` additions and `8n` scalar
multiplications.

## 4. The executed ordinary-coordinate kernels

Use fourteen axes of width `f`, ordered
`X_0,...,X_6,Z_0,...,Z_6`, and let `n=2^(14f)` and `w=2^f`.
There is no auxiliary coordinate and no routing-label geometry in this
experiment. The `j`-th pair kernel is

```text
K_j = w^-1 D_j R_j H_Xj H_Zj D_j,
```

where `D_j` is the bilinear sign, and `R_j` exchanges the paired coordinate
blocks. The program actually executes the two width-`f` axis transforms.
Every pair application charges their `2nf` additions, the chirp signs,
its `n` normalizing multiplications and its array accesses. A direct dense
four-point formula does not replace a counted child call.

For the whole operator, with `D` the product chirp and `R` the exchange of
the two seven-axis halves,

```text
F = w^-7 D R H_n D.
```

The initial `D` and final `w^7 D R` therefore recover the unnormalized
Walsh transform. An independent standard butterfly computes the expected
output, outside the candidate and its ledger.

### Initial predictor

Since the signed kernels are involutions, `S^3=19 e_1+6e_3`, so
`P_beta=t_beta(2e_1+e_3)`. The scaled prefix recurrence retains only the
states needed by later queries. Let `alpha=sigma_0` and
`gamma=sigma_0 sigma_1`:

```text
a = K_0 X
b = K_1 a
a += gamma K_1 X
c = 2a

for j = 2,...,6, in the following order:
    c += alpha sigma_j K_j(2X + gamma b)
    if j < 6: b += sigma_1 sigma_j K_j a
    if j < 5: a += alpha sigma_j K_j X

P_beta X = t_beta alpha c.
```

The kernel multiplicities are `1,2,3,3,3,2,1`, totaling fifteen per
original row. The update ordering preserves the old `a` and `b` where
they are required.

### Common partial basis

Let `B` transform only the five `X` axes numbered `1,...,5`. Exact
conjugation turns each selected kernel into the permutation
`z_j <- z_j xor x_j`. The program uses that one common basis throughout
prediction, the check and the selector. Both boundaries are charged.

Only `K_0` and `K_6` remain ordinary. On the residual cache
`K_0 r`, `K_6 r` and `K_0 K_6 r`, using three pair calls. Every selector
monomial then comes from one of those rows or `r` through a composed
permutation on the selected coordinates. There is no dense spectral table.
Because `B^2=w^5 I`, the final wrapper scale becomes `w^2`, not `w^7`.

The ordinary comparator computes the 28 needed selector monomials with a
declared 38-edge tree. It creates six singleton masks, all 21 pairs, a
chain from mask `3` to `127`, and the remaining six weight-six masks from
`127`. Intermediate rows are released when no longer needed. This is an
executed comparator; no optimality claim is made for its tree.

## 5. Complete application cost and the failed saving gate

The complete child-call counts are independent of positive `f`:

| Stage | Partial basis | Ordinary basis |
| --- | ---: | ---: |
| Initial predictors | 32 | 240 |
| One full F check | 4 | 14 |
| Selector monomials | 6 | 76 |
| Original-row basis entry and exit | 80 | 0 |
| **Total** | **122** | **330** |
| **Eight direct transforms** | **112** | **112** |

The partial ratio is `122/112=61/56`. Thus even the weaker necessary
condition `sigma<AW` fails, and this construction cannot supply the
paper's `sigma/W<A^theta` for `theta<1`.

Let `nu(w)=n*(1/2-1/(2w))` be the number of negative entries in one
pair chirp. The executed application field counts are:

| Quantity | Partial basis | Ordinary basis |
| --- | ---: | ---: |
| Child-axis additions | `122nf` | `330nf` |
| Other additions/subtractions | `261n` | `261n` |
| Constant multiplications | `37n` | `181n` |
| Negations | `21nu(w)+8n-4n/w^7` | `165nu(w)+8n-4n/w^7` |
| Logical array reads | `(122f+638)n` | `(330f+817)n` |
| Logical array writes | `(122f+597)n` | `(330f+811)n` |
| Zero-filled entries over the application | `196n` | `231n` |
| Peak live field entries in the declared liveness model | `28n` | `53n` |

At `f=1`, the resulting values are:

| Quantity | Partial basis | Ordinary basis |
| --- | ---: | ---: |
| Application field operations | 7,097,856 | 13,454,848 |
| Plan-setup field multiplications | 1 | 4 |
| Plan-setup field negations | 2 | 2 |
| Application and plan-setup field operations | 7,097,859 | 13,454,854 |
| Logical array reads | 12,451,840 | 18,792,448 |
| Logical array writes | 11,780,096 | 18,694,144 |
| Peak live field payload, bytes | 1,835,008 | 3,473,408 |

The direct transforms require 1,835,008 field additions at this size.
Counting field additions, negations and constant multiplications equally
is an arithmetic convention, not a CPU time model.

The liveness model includes the original inputs, outputs and needed work
arrays. It releases an array after its last algorithmic use, independently
of when Python discards an old local reference. Verification oracles,
Python object headers, integers, allocator retention and interpreter state
are excluded. These are four-byte field-coordinate payload counts, not
measured process memory or RSS. Logical reads and writes count all explicit
candidate field-array accesses, including arithmetic, zero-fill and
permutation passes; they are not measured byte traffic. The implementation
checks that its stage ledgers sum exactly to the application totals.

Width normalization and the final scale are prepared once with explicitly
counted binary powering. For `mu(e)=floor(log2(e))+popcount(e)-1` at positive
`e`, setup uses `mu(f)+mu(2f)` multiplications in the partial variant and
`mu(f)+mu(7f)` in the ordinary variant. Preparing the negative width
normalization and negative final scale costs two further setup negations;
the application selects these constants without further field negation.
The inverses of two and sixteen are fixed integer constants. Constructing the seven character classes,
address bit operations, allocation bookkeeping and loop control are
outside the field-arithmetic count; none has a wall-time claim.

## 6. Reproduction, validation and remaining requirement

```sh
python3 scripts/paper_hamming_repair_check.py > results/paper-hamming-repair.json
```

Run without Python's `-O`, which the script rejects. It validates the width
and the explicit `2^20` input-entry limit before allocating candidate arrays.
The default executes both variants on the same deterministic independent
inputs with public seed `20261204`. The [raw result](../results/paper-hamming-repair.json)
contains the exact script SHA-256, pinned paper revision and repository
HEAD at generation. HEAD is generation provenance, not a claim that the
script already existed in that commit; the script hash identifies its bytes.

Checks include all 128 query-sign patterns and their eight selectors,
pair-kernel and conjugation oracles on every basis vector at widths one and
two, all 131,072 complete output entries per strategy, unchanged original
inputs, expected call counts, complete stage-sum accounting and no remaining
work buffers in the algorithmic liveness model. Only the full width-one
arrays are executed. The general-width identities and cost formulas are
derived separately; the program does not allocate a width-two full template.

This experiment removes a specific batch-size obstacle and makes a
nonconstant-defect one-check repair executable. It does not remove the
[ordinary-kernel restricted-model obstruction](predictor-factorization.md#restricted-model-call-bound).
A next strictly saving construction must change the charged routing or
address-dependent mixing structure as well. Adding this repair alone to
the existing ordinary factorization cannot produce a paper-derived proof
speedup, and no such integration is claimed.

[repair]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex#L50-L263
