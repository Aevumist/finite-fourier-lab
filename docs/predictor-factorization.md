# First-principles predictor reduction and its limits

This note separates executed code from algebraic schedules and model-specific
bounds. The executed comparison is in [routed-template.md](routed-template.md).
It uses the pinned November 24, 2026 manuscript already cited there. The
specializations and restricted-model arguments below concern this finite
BabyBear instance; they do not establish the paper's full saving recursion.

## The redundant work in cubic evaluation

Let the six commuting pair kernels be U and K_0,...,K_4, each an involution.
For sigma_j=(-1)^beta_j and t=product sigma_j,

```text
Q_j = U K_j
T = sum_j sigma_j K_j
P_beta = t U(7T-T^3)/6.
```

If e_r is the degree-r elementary symmetric polynomial of the signed K_j,
then T^3=13e_1+6e_3. Thus the exact same predictor is

```text
P_beta = -t U(e_1+e_3).
```

The original program formed three powers through separate complete pencils.
The new program computes only the needed elementary-symmetric prefix states.
The final two queries do not need all earlier states to be maintained.

## Ordered scaled recurrence

Set alpha=sigma_0 and gamma=sigma_0 sigma_1. Maintain
A=alpha e_1 X, B=gamma e_2 X and C=alpha(e_1+e_3)X. C lives in the output
row; A, B and work are three reusable rows. The first two queries initialize:

```text
A = K_0 X
B = K_1 A
A += gamma K_1 X
C = A
```

Then perform these updates in exactly the listed order:

```text
C += alpha sigma_2 K_2(X + gamma B)
B += sigma_1 sigma_2 K_2 A
A += alpha sigma_2 K_2 X

C += alpha sigma_3 K_3(X + gamma B)
B += sigma_1 sigma_3 K_3 A

C += alpha sigma_4 K_4(X + gamma B)
P_beta X = -t alpha U C
```

C must see the old B, and B must see the old A. All coefficients are signs,
so row additions/subtractions implement them without scalar multiplication.
Only the final sign needs a negation pass on half the representatives.
The fifth sign is fixed positive by the sixteen-representative convention.

Distinguished kernel multiplicities are 1,2,3,2,1, followed by one U:
ten pair kernels, hence twenty axis calls per original row. This identity is
uniform in child width f. It uses the actual width-f primitives, not a hidden
O(f n) bitwise transform in the supposedly nonrecursive work.

## Executed initial-predictor ledger

For W=64, n=4096, f=1:

| Quantity | Count |
| --- | ---: |
| Axis calls | 1,280 |
| Axis fibers | 2,621,440 |
| Axis additions/subtractions | 5,242,880 |
| Other additions/subtractions | 2,621,440 |
| Multiplications | 2,621,440 |
| Negations | 786,432 |
| Index permutations | 2,621,440 |
| Copied field entries | 3,145,728 |
| Zeroed field entries | 0 |
| Reusable workspace field entries | 12,288 |
| **Field operations** | **11,272,192** |

For w=2^f, the general per-original-row count is twenty axis calls,
20n/w fibers, 20nf axis additions, ten other additions per element, ten
multiplications per element, ten pair-kernel permutations per element, and
7n+10(n-n/w) copied elements. Pair-kernel negations are
10(n/2-n/(2w)); the final sign contributes Wn/2 across the batch.

The implementation is checked against an independent spectral evaluation of
the original cubic, with dense independent rows, signed basis/zero fixtures,
poisoned output, reused dirty workspace and exact ledger assertions. All three
complete strategies are also checked against the external Walsh oracle. The
table above describes the ordinary symmetric predictor; the partial-basis
predictor's executed ledger appears below.

## Restricted-model call bound

Consider programs whose only nontrivial address operators are individual calls
to U,K_0,...,K_4 on one work row at a time. All other operations are constant
linear maps across row indices, identical at every address. Arbitrarily many
derived work rows are allowed. The target is F=U K_0...K_4 on W independent
original rows.

In the common eigenbasis, fix all signs except the sign of one pair kernel.
Its two signs are independent of the other five for every f>=1. The target's
W-by-W transfer matrices at +1 and -1 differ by a nonzero scalar times I_W;
the difference has rank W over BabyBear.

A single call to that pair kernel changes one work-row coordinate. Switching
its sign changes the corresponding gate by a matrix of rank at most one.
Telescoping over r_i calls expresses the complete input-output difference as
a sum of r_i matrices of rank at most one. Multiplying by preceding/following
row maps cannot increase those ranks. Therefore r_i>=W for each of the six
independent signs, so at least 6W pair calls, or 12W axis calls, are required.
For this batch that is 768 axis calls.

This bound covers ordinary-kernel polynomial, check and lift circuits under
the stated assumptions. It excludes address-dependent coefficients,
coordinate permutations that change the common eigenbasis, non-diagonal
spectral-table primitives, and the general rectangle/packing mechanism.
It is a restricted-model argument, not a lower bound for arbitrary Fourier
algorithms or a proof that a practical saving construction is impossible.

A common partial basis paid on every original row does not remove this
obstruction within the corresponding diagonal model. If s of the six pairs
are converted, the two boundaries cost 2sW axis calls. Provided later
operations preserve the unresolved kernel eigenspaces and only mix rows
identically at every address, the same sign-rank argument requires at least
2(6-s)W remaining axis calls. The sum is still 12W. This statement assumes
those boundaries and that restricted intermediate model; it does not cover
arbitrary address-dependent mixing or a different routing program.

## The resource cap selects the small binary-label regime

For the declared family using all complementary shifts and Hamming labels,
R=2^(m-1), W=R q^L, D=L(q-2)+2 and A=2(m+D-1). At f=1:

```text
log2(input field entries) = (m-1) + L log2(q) + A
                         = 3m + 2D - 3 + L log2(q).
```

| Parameters | Input field entries | Input bytes |
| --- | ---: | ---: |
| q=2, L=2, m=5 | 2^18 | 1 MiB |
| q=2, L=2, m=7 | 2^24 | 64 MiB |
| q=2, L=2, m=9 | 2^30 | 4 GiB |
| q=4, L=2, m=3 | 2^22 | 16 MiB |
| q=4, L=2, m=5 | 2^28 | 1 GiB |

The current 2^20-entry input cap admits only odd m<=5 for the minimum
q=2,L=2 family and no q>2,m>=3 member of this declared family. This is not
an argument about every possible shift set or label construction. It explains
why growing the manuscript's parameters is not a small next implementation.
The small paired binary route costs A+2 calls/input/pencil, so it has no
per-pencil saving to pay for prediction and repair in the first place.

## Fused whole correction

For the singleton/triple subsets T of five queries, the fifteen masks
`v(T)=15 xor (T & 15)` are exactly 1 through 15. Since beta has four bits,
`t_beta sigma_T=(-1)^(beta dot v(T))`. The complete correction is therefore

```text
coefficient[0] = fa
coefficient[v(T)] = U K_T a
correction_beta = H16(coefficient)_beta = fa - P_beta a.
```

This H16 is four fixed stages across derived rows at each address. Every
addition is charged as pointwise work. It reduces synthesis additions from
14Wn to 4Wn, eliminates signed coefficient initialization, and leaves one
final addition per output entry. It does not transform a width-f address
axis or identify independent original inputs.

The ordinary schedule uses the existing nineteen-pair monomial tree per
label. Direct coefficient writes need two scratch rows and avoid copying
each completed monomial into a second buffer. With four labels, its copy
count is `20*4*n + 19*4*(n-n/2^f)`, or 483,328 at f=1. The correction's
executed field-operation count is 2,060,288, including 152 axis calls.

## Partial-basis comparison: one executed control

Conjugating K_j by one width-f Walsh axis gives the permutation
z_j <- z_j xor x_j. Entry and normalized exit cost two axis calls per original
row. Checks and correction commute with the common basis change, so the boundary
cost is paid once for the complete computation.

The recurrence uses query kernels 1,2,3,2,1 times. Transform the most frequently
used query pairs first, and also transform the auxiliary pair. Let k be the
number of transformed query pairs and r=5-k. All remaining ordinary query
kernels are still charged normally. Each of eight check rows costs 2r calls.

For r<=4, correction can cache active-subset monomials rooted at a and the full
active-subset row obtained from Fa by the already monomial kernels. A spanning
forest produces the other 2^r-2 subsets with one ordinary pair call each.
For r=5, retain the fifteen-term monomial construction with U replaced by a
permutation.

| k | Predictor plus original-row boundaries | Checks | Correction monomials | Total calls | Status |
| --- | ---: | ---: | ---: | ---: | --- |
| 0 | 1,280 | 80 | 144 | 1,504 | Derived |
| 1 | 1,024 | 64 | 112 | 1,200 | Derived |
| 2 | 896 | 48 | 48 | 992 | Derived |
| 3 | 768 | 32 | 16 | 816 | Executed with fused correction |
| 4 | 768 | 16 | 0 | 784 | Derived |
| 5 | 768 | 0 | 0 | 768 | Derived |

Only k=3 is implemented. The other rows remain derived axis-call budgets,
without executable arithmetic, permutation or memory ledgers. No row is
claimed to improve runtime. They show that ordinary partial factorization
approaches direct cost from above. At k=5 the target F itself
is already a permutation: prediction/repair only adds linear work to a direct
factorization, so this endpoint is not a saving-template accomplishment.

The executed k=3 basis transforms X_1, X_2, X_3 and the auxiliary X_5.
Entry and exit cost 512 calls in total. Its unnormalized B satisfies
`B^2=2^(4f) I`; using B at exit requires changing the final wrapper scale
from `2^(6f)` to `2^(2f)`. No extra normalization pass is needed.

For correction set S={1,2,3}, and let M denote a converted pair permutation.
Only K_0 and K_4 remain ordinary. Cache K_0 a and K_4 a. Because
`fa=M_U M_S K_0 K_4 a`, each singleton/triple coefficient can be gathered as:

| T intersect {0,4} | Source | Composed permutation |
| --- | --- | --- |
| Empty | a | U xor (T intersect S) |
| {0} | K_0 a | U xor (T intersect S) |
| {4} | K_4 a | U xor (T intersect S) |
| {0,4} | fa | S xor (T intersect S) |

Here a set in the last column denotes the product of those commuting
permutations. Each coefficient uses one composed gather, not a succession
of materialized intermediate rows. Coefficient zero is copied from fa.
The same four H16 stages then synthesize the corrections.

| Executed stage | Axis calls | Field operations |
| --- | ---: | ---: |
| Basis entry and exit | 512 | 2,097,152 |
| Symmetric predictor | 256 | 4,456,448 |
| Check kernels | 32 | 212,992 |
| Fused correction | 16 | 1,155,072 |
| Remaining repair arithmetic | 0 | 819,200 |
| Chirp and final wrapper | 0 | 391,168 |
| **Complete control** | **816** | **9,132,032** |

The correction copies 311,296 entries, evaluates 278,528 permutations and
uses 8,192 scratch fields. The complete control copies 4,016,128 entries,
evaluates 3,358,720 permutations and uses 307,200 workspace fields. Its
3,325,972-byte logical field payload excludes verification arrays, integer
metadata, allocator overhead and RSS. All counts come from the executed
[report](../results/paper-template.json). Independent character sums test
the changed basis, and complete outputs are checked in the original basis.

For the k=3 ordering, the final ordinary kernel acts on an invertible input map:
with h in {-3,-1,1,3} and a in {-1,1}, its eigenvalues are
(h^2-1)/2+h*a, all in {-1,1,7}, nonzero in BabyBear. The last ordinary call
cannot simply be dropped on the assumption that its derived input is low rank.

The next strict-saving candidate must change the address-mixing model or the
feasible routing construction. Further constant-row polynomial rearrangements
alone do not establish a path below the direct threshold.
The [joint routing-cost and auxiliary-preprocessing analysis](endpoint-sharing.md)
tests two concrete alternatives and states the circuit assumptions each
would need to change.

## A narrow obstruction to mixing completed endpoints

This observation concerns a different, precisely limited model. Fix one
independent input in a common original coordinate system. For a nonzero
direction h in F2^d define `L_h={(b_1 h,...,b_f h): b_c in F2}`. A paired
source endpoint transforms both halves along h. Each output functional is
supported on an affine coset of `L_h x L_h`, with exactly `4^f` nonzero
coefficients. The manuscript's [endpoint construction][kernel] has this
support; nonzero diagonal phases do not change it.

For distinct h and k, `L_h intersect L_k={0}`. Any affine source-support
coset for a completed k endpoint therefore intersects the target h-support
coset in at most one coordinate. A raw input entry also covers at most one.
Consequently, expressing one target h-output directly as a sum of C gathered
rows from completed different-line endpoints or raw entries requires
**C >= 4^f**. Coefficients and output gathers may depend on the address;
cancellation outside the target support cannot create a missing coefficient.
Input permutations must already be incorporated into the stated support
directions, all in the same fixed original input coordinates.

This rules out a fixed number of direct gathers per output uniformly in f.
For fan-in two it also requires depth at least 2f from the available endpoint
values. **It does not prove a total circuit-size lower bound:** shared scalar
intermediates with growing depth may amortize work across outputs. It also
does not cover mixing before paid transforms, intermediate support spaces
containing the target lines, different rectangle decompositions, or joint
source/destination computation. Those remain possible research directions.

[kernel]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex
