# Syndrome predictors and the joint rank budget

This standalone experiment extends the public result at
`e7ed3e0fe8d47df2cb0a26a364ed5b0c619eee8d604b8a6ffcb958fc373547c0`.
It uses the prediction/repair idea of the pinned
[November 24, 2026 manuscript](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026),
particularly `build/repair.tex` and `build/kernel.tex`. The simplex-code
predictor, conditional rank-deficit construction, and closed-visit rank
bound are finite specializations developed here. They are not additional
claims attributed to the manuscript.

**The complete conditional schedule ties, but does not beat, direct
Walsh in child-call count.** The strict saving condition still fails.
No cyclic transform, saving recursion, runtime benchmark, or proving-time
improvement is established.

## 1. A constant-defect cubic with seven monomials

Use seven commuting involutions K_j, indexed by the seven nonzero vectors
j of F2^3, and F = product_j K_j. For a in F2^3 let C_a be the subset
of j with a dot j = 1, and L_a its complement. C_0 is empty. Each other
C_a has weight four, and each L_a is a line of the Fano plane, of weight
three. Products of operators are denoted K_S. The codeword masks are
(0,85,102,51,120,45,30,75), and the seven line masks in that order are
(42,25,76,7,82,97,52).

For eight independent rows indexed by b in F2^3 define

```
P_b = - sum_(a != 0) (-1)^(a dot b) K_(L_a).
```

At a spectral point with query sign (-1)^q_j, let
s(q) = XOR of all j for which q_j=1, and z=product_j (-1)^q_j.
Because L_a is the complement of C_a,

```
p_b / z = - sum_(a != 0) (-1)^(a dot (b+s(q)))
        = 1 - 8 [b=s(q)].
```

Thus exactly one of eight rows is exceptional at every spectral point,
with constant ratio -7. This is a **pure cubic with seven terms**,
compared with 42 nonzero monomials (seven linear and 35 cubic) in the
previous symmetric count predictor. The exception sets are syndrome
cosets, not the radius-one balls of the earlier Hamming construction.
The previous degree-five constant-defect example is not necessary when
we allow a different, nonsymmetric predictor.

There is also a sharp limitation of this character construction. More
generally take R distinct binary character masks c_a of length m and
v_a(q)=(-1)^(c_a dot q). A constant-diagonal-one rank-one error
`E=v v^T` gives `P=z(I-E)` with off-diagonal monomial masks equal to the
complements of c_a XOR c_b. If its degree is at most d then every pair
of masks has Hamming distance at least m-d. The sum of all pairwise
distances is at most m floor(R^2/4): each binary column contributes
at most floor(R^2/4). Hence

```
choose(R,2) (m-d) <= m floor(R^2/4).
```

For even R this implies `d >= m(R-2)/(2(R-1))`, rounded up. For m=7,
R=8 the degree lower bound is three, attained by the simplex code.
For a large R the degree bound approaches m/2, rather than the paper's
sublinear predictor degree. This proof covers arbitrary distinct masks,
not merely linear codes; it does not cover general matrix predictors or
non-character error vectors. If the masks form a linear code, the R-1
nonzero differences are exactly the R-1 distinct predictor monomials.

## 2. Factorize the predictor before applying its queries

Apply H_8 on the independent row dimension, without normalization.
In the resulting row-frequency basis put

```
V = diag(K_(C_a)),    D = diag(K_(L_a)) = F V,
J = all-ones 8-by-8 matrix.
P_hat = D (I-J) V.
```

This follows because the row-Walsh conjugate of the predictor is
`z(I-v v^T)`, with v_a=(-1)^(a dot s(q)). To evaluate it, compute
`t=V x_hat`, `g=sum_a t_a`, then `p_hat_a=K_(L_a)(t_a-g)`.
Each row's two product masks are complementary, so the predictor uses
exactly 7*8 pair-kernel calls, or 112 child-axis calls. No full transform
is independently applied to an original input row as an oracle in the
candidate. H_8 row mixing costs pointwise field operations.

The repair is `K_(L_a) g` in each row-frequency channel. One shared
subset tree on the aggregate g computes all seven lines and the full
mask with 21 additional pair calls. A fixed Fano line hits every other
line: compute its three singleton prefixes, extend each line from one
of these prefixes, then extend that chosen line to the full mask.
The reported tree is constructive, not claimed globally optimal.
The complete ordinary program uses **154** child calls. Its initial
predictor is independently checked against the exact spectral predictor,
and its final output against independent direct Walsh.

If the repair is algebraically moved before D, the two terms
`D(t-Jt)+DJt` cancel to `Dt=F x_hat`. That cancellation just recovers the
direct product at the same call count. It is not a separate saving
algorithm; the ordinary experiment above executes the predictor and
shared repair separately. Its purpose is to expose the reduced predictor
structure and its redundancy, not to present the cancellation as progress
below the direct threshold.

For each normalized pair involution the implementation uses the exact
identity `K_j = w^-1 H_Xj P_j H_Xj`, where P_j maps `(x,z)` to
`(x,z xor x)` and w=2^f. It avoids the two chirp passes of the ordinary
pair wrapper, but still charges two child calls and the normalization.
The earlier dense chirp/partial-Walsh/exchange implementation is an
independent pair oracle. The shear identity is tested on every pair basis
vector for f=1,2,3.

## 3. Conditional rank deficit and fused checks

Convert the first six query pairs to their conditional eigenbasis from
[the prior packed-repair experiment](../packed-repair/README.md). Each
entry and exit costs one width-f Walsh call per selected pair and original
row; the two-element orbit maps are counted as field operations. Hold the
resulting spectator address fixed. The known six signs determine a product
t in {+1,-1} and a syndrome b. The last pair K has either sign. The target
is t K, and the two potential exceptional rows are b (positive branch)
and c=b XOR 7 (negative branch), always distinct.

Use an **address-conditioned** predictor with a different defect amplitude:

```
p_b = -t X_b,    p_c = t X_c,
p_a = t K X_a for a not in {b,c}.
```

At either unresolved sign just one row is wrong, with ratio -1. This is
not a global odd cubic: the conditioned predictor uses the already paid
spectator eigenbasis and changes the defect amplitude from -8 to -2.
Do not attribute its cost to the original Fano cubic alone.

Only six original row equivalents need the unresolved pair predictor.
Pack their entire pair slices across all spectator addresses into six
complete rows. The number is exact, with no padding, for every positive
f; it depends on the two distinct syndrome branches, not the field values.
The omitted rows get the constant predictions above. For their checks set

```
hx = X_b+X_c,    hp = -t X_b+t X_c,
R = t K hx-hp,
K R = t hx-K hp.
```

Compute K hx and K hp on two aggregate rows, in a single packed batch.
The repair on b is `(R+KR)/2` and on c is `(R-KR)/2`; it vanishes on the
other rows. This uses the already computed K^2=I identity rather than
applying another kernel to R. At each sign the correction goes to exactly
the exceptional row. There is no separate transform of either omitted
original row in this algorithm.

The full call count, including selected-basis exit, is

```
2*6*8 + 2*6 + 2*2 = 112 = 2*7*8.
```

The full arrays run at f=1; the separate packed core, with arbitrary known
spectator signs and independent synthetic data, also runs at f=1,2,3,4.
The width-independent identity and packing argument are not inferred from
these four samples. Both full-array strategies are executed at seeds
20261204 and 20261205. All 131,072 outputs per run match direct Walsh.

## 4. Rank conservation across prediction and spectral repair

The remaining obstruction is not the defect count by itself. In one
unresolved pair, fix a selected spectator coordinate. Allow any predictor
`P=A+B K` with constant W-by-W row matrices A,B on that coordinate,
and write r=rank(B). The two errors obey

```
E_+ - E_- = 2(t I-B),
rank(E_+ - E_-) >= W-r.
```

If a separate repair uses g forward row channels H, h backward row
channels L, and arbitrary spectral tables T_+,T_-, with fixed row maps
H,L independent of the unresolved signs, then
`E_+-E_-=L(T_+-T_-)H`. Both g,h are at least W-r. With two child calls
per ordinary pair, and one per forward or backward spectral row, the
combined cost is at least `2r+g+h >= 2W`. This is saturated by our
conditional predictor with ranks (6,1,1,2) for (B,E_+,E_-,E_+-E_-),
forward and backward rank two. The checker independently verifies the
full transfer matrices for all 64 known-sign patterns and both branches.

A broader formulation allows any number of ordinary query gates and
**closed spectral visits** on arbitrary derived work rows. Fix all signs
except q_j in a common eigenbasis. Each ordinary K_j gate acting on one
work row has rank-at-most-one difference when q_j flips; a rank-r gate
on r independent channels has rank-at-most-r difference. A closed visit
on a set S of unresolved pairs converts g rows into the eigenbasis,
applies an arbitrary h-by-g spectral table and returns h rows. Its
matrix difference across q_j has rank at most min(g,h) when j is in S,
and zero otherwise. It charges |S|(g+h) width-f calls. Arbitrary constant
row mixing, and retention of other work rows, are allowed between gates.

Telescoping the product of the two sequences of gate matrices bounds the
rank of their input-output difference by the sum of the individual rank
differences. The exact target changes by a nonzero scalar times I_W, of
rank W. Therefore, with r_j the number of ordinary pair gates on j,

```
r_j + sum_(visits v: j in S_v) min(g_v,h_v) >= W.
```

Summing twice over all unresolved pairs gives the complete lower bound

```
2 sum_j r_j + sum_v |S_v|(g_v+h_v) >= 2 * (# unresolved pairs) * W.
```

This proof permits the check input to be derived from the predictor, many
visits, arbitrary table coefficients, and arbitrary intermediate row
widths. It is **restricted to a common unresolved eigenbasis and the
stated closed-visit cost model**. It does not charge a general sparse
multi-axis inverse as though every output row were dense; variable
spectral support, persistent mixed bases, and joint address reindexing
that mixes different unresolved eigenspaces are not covered. For one
unresolved pair with the fixed spectator packing used here, every active
pair slice is charged and the equality calculation applies pointwise,
so packing does not change the bound. Fully fused single visits also
obey the sign-difference argument. No conclusion about arbitrary Fourier
circuits or the manuscript's general routing follows.

The result explains why reducing a full-rate predictor's rank and then
repairing the missing rank separately cannot be the remaining source of
strict saving in this model. Further research should use the seven-term
Fano structure to explore **joint routing of different line products and
independent row information**, changing unresolved address eigenspaces
rather than spending another iteration on common-basis coefficient tuning.
The character-code degree bound is a separate warning against scaling this
specific predictor to the asymptotic regime without changing its design.

## 5. Exact executed results and scope

All comparisons below are for 8 independent length-16,384 transforms at
f=1, seed 20261204. The new seed-20261205 runs repeat both new ledgers.

| Schedule | Child calls | Logical field operations |
| --- | ---: | ---: |
| Direct Walsh | 112 | 1,835,008 |
| Prior ordinary Hamming | 330 | 13,454,848 |
| Prior partial-basis Hamming | 122 | 7,097,856 |
| Prior packed-repair r=1 | 116 | 4,986,368 |
| Fano cubic, factorized + shared repair tree | 154 | 5,340,160 |
| Conditional rank deficit + fused checks | 112 | 3,651,584 |

The final schedule reduces the previous packed-repair field count by
26.77%, still 1.990 times direct additions. The different count models
have explicit conventions: the new program uses sign-aware negations,
counts all performed normalization multiplications, and omits arithmetic
on public integer indices. It does not count multiplication by a known
+1 where the code simply copies the value. This is not a paired timing
comparison. All performed application additions/subtractions, scalar
multiplications and negations are included in the raw stage ledger.
Setup inversions and the wrapper's normalization power are listed
separately; the binary powering count for the seventh power is four.
The companion's public integer metadata is not included in field counts.

Named permutation and packing counters are not complete physical traffic.
The ordinary tree retains its 21 non-root rows; the named persistent field
array payload is bounded by (6W+22)n entries in the declared program,
excluding temporary arithmetic arrays, metadata and independent oracles.
The conditional core packs 6n predictor and 2n check entries, with no
padding. These are array-volume counts, not a peak-RSS or allocation
measurement. The host uses NumPy int64. A complete optimized implementation
would still need a real memory and timing evaluation. No Rust source,
runtime configuration, dependency or lockfile changed; the prior CPU
acceptance is retained and Rust checks are not rerun for the Python-only
research.

## Reproduction

Use the existing pinned `numpy==2.3.5` environment in a public checkout.
From this directory:

```sh
python verify_syndrome_predictor.py > syndrome_predictor_result.reproduced.json
cmp syndrome_predictor_result.json syndrome_predictor_result.reproduced.json
```

The script binds the earlier packed-repair companion's raw SHA-256 before
import, records its own hash, runs all independent correctness checks, and
emits a deterministic JSON result. The published result was reproduced
byte-for-byte. No inputs beyond public synthetic field values and fixed
public source identities are used.
