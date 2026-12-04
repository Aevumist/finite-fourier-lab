# A charged rank-seven construction and the one-check routing budget

The 32-label binary geometry admits an explicit charged matrix of rank seven
over BabyBear. It still fails the complete child-call gate under the declared
ordinary charged-kernel, literal-endpoint, one-check and five-pair-correction
schedule. A strengthened active-endpoint argument rejects the remaining
rank-five possibility for this schedule at **129/8 calls per input**, against
the direct budget of **16**.

This closes the one-check cost question left open in
[the earlier endpoint note](endpoint-sharing.md). It does not determine
whether a rank-five or rank-six charged matrix exists, or rule out joint
endpoints, fused correction or another Fourier algorithm. No complete transform
or performance measurement is reported here.

## Source and reproduction

The public source is the November 24, 2026 manuscript at revision
`3344da59991ed94f9ba711217b29c1d760badfa6`. The definitions of charged
queries and free endpoints come from [kernel.tex][kernel]; prediction and
spectral repair come from [repair.tex][repair]. The finite matrix and the
one-check specialization below are deductions explored in this repository,
not additional constructions asserted in the manuscript.

```sh
python3 scripts/paper_one_check_geometry_check.py
```

The [raw certificate](../results/paper-one-check-geometry.json) records the
script SHA-256, repository revision at execution, exact matrix checks,
spectral truth tables and rational cost comparisons. The script refuses
`python -O` because its assertions are part of the certificate. It uses no
random input, large Fourier arrays or timer. All transform budgets below are
child-axis call counts, independent of the child width `f >= 1`; they are not
counts of elapsed-time samples or full-proof measurements.

## An explicit rank-seven charged matrix

Use all 32 odd-weight vectors `v` in `F2^6`, with their binary dot product.
A fitting charged matrix over BabyBear must satisfy

```text
B[v,v] = 1
B[v,w] = 0 whenever v != w and dot(v,w) = 1.
```

The remaining off-diagonal transfers lie on free edges with dot product zero.
Let `P` pair each vector with its bitwise complement `v xor 63`, let `A` be
the zero-dot-product adjacency matrix, and let `J` be the all-ones matrix.
Then

```text
B = I - P + A/2
```

fits the required pattern and has rank seven. The complement of an odd-weight
vector is again odd-weight, and its dot product with the original is zero.
Thus the `-P` term creates no forbidden nonzero entry. Every source column
and destination row of this particular matrix has off-diagonal entries.

For an exact rank computation, put `K[v,w] = (-1)^dot(v,w)`. Integer matrix
multiplication verifies

```text
P^2 = I
K^2 = 32(I-P)
KP = PK = -K
KJ = JK = 0
trace(K) = -32
2A = J+K.
```

The complement-even and complement-odd subspaces each have dimension sixteen.
On the even subspace `K=0`; `B` vanishes except on the constant vector, where
its eigenvalue is eight. On the odd subspace `K^2=64I`. Its trace gives six
eigenvalues `+8` and ten eigenvalues `-8`. Since
`B = I-P+(J+K)/4`, these become six eigenvalues four and ten eigenvalues zero
for `B`. Hence `rank(B)=7`. All denominators and nonzero eigenvalues are
invertible in BabyBear.

The script independently checks the rank by modular Gaussian elimination and
checks every eigenvalue multiplicity. It also verifies the integer identity
`(2B)^2 = 8(2B)+4J`. The sign matters: `I-P-A/2` fits the same zero pattern
but has rank eleven. The result establishes only

```text
5 <= minimum fitting rank <= 7.
```

The lower bound five is the certificate below. Neither this calculation nor
the call-budget rejection resolves rank-five or rank-six feasibility.

## The three-query one-check repair

Take

| Parameter | Value |
| --- | ---: |
| Binary routing dimension D | 6 |
| Labels N | 32 |
| Queries m | 3 |
| Independent representatives per label R | 4 |
| Active axes A = 2(m+D-1) | 16 |
| Independent original arrays W = NR | 128 |
| Direct child-axis calls AW | 2,048 |

Write `Q_j = U K_j`, where `U` is the product of the five auxiliary pair
kernels and `K_0,K_1,K_2` are the distinguished pair kernels. All are commuting
involutions. The desired full product is `F=U K_0 K_1 K_2`.

Represent the four complementary shifts by signs `s_0,s_1` and fix `s_2=1`.
For `t=s_0 s_1`, use the linear predictor

```text
P_beta = -t(s_0 Q_0 + s_1 Q_1 + Q_2).
```

At every frequency it equals the desired multiplier `z` on three
representatives and equals `-3z` on the fourth. With independent original
rows `X_beta`, form

```text
hx = sum_beta X_beta
hp = sum_beta P_beta X_beta
fa = (F hx - hp)/4
Y_beta = P_beta X_beta + (I-F P_beta)fa.
```

At the exceptional representative `fa=z X_beta`, while the correction
multiplier is four. At good representatives the correction multiplier is
zero. This proves the repair. The script checks all eight query-sign patterns
and all four basis inputs, and separately checks every correction identity
below. These are spectral checks of the algebra, not full-address transform
executions.

There is one ordinary full-product check per label, costing sixteen child
axis calls. The auxiliary kernels cancel out of the correction:

```text
I-F P_beta = I + s_0 K_0 K_2 + s_1 K_1 K_2 + s_0 s_1 K_0 K_1.
```

The declared correction computes the three even monomials from `fa` using
the following ordinary pair calls. Each pair call costs two child-axis calls.

| Source subset | Applied kernel | Destination subset | Purpose |
| --- | --- | --- | --- |
| Empty | K_0 | {0} | Temporary |
| {0} | K_1 | {0,1} | Retained coefficient |
| {0} | K_2 | {0,2} | Retained coefficient |
| Empty | K_1 | {1} | Temporary |
| {1} | K_2 | {1,2} | Retained coefficient |

A fixed four-row Walsh mixing synthesizes the four corrections pointwise.
Thus this correction schedule costs five pair calls, or ten axis calls, per
label. The next section proves optimality in a restricted ordinary-kernel
model; no optimality over arbitrary address operations or fused computations
is asserted. Pointwise additions and scalar operations are not
included in the rejection ledger; adding their nonnegative cost cannot make
this declared schedule pass its child-call gate.

## Five correction calls are necessary in a restricted model

Start with one arbitrary row `r=fa` and allow arbitrarily many derived work
rows. Suppose the only nonconstant address operations are individual calls to
`K_0,K_1,K_2`, each acting on one work row. All other operations are constant
linear maps across work rows, identical at every address. No other
kernel-dependent starting rows are supplied. The five-call construction above
is optimal in this model.

It suffices to show that the three outputs
`K_0 K_1 r, K_0 K_2 r, K_1 K_2 r` require five calls. The four-row Walsh
mixing is invertible over BabyBear, so these outputs can be recovered from the
four corrections by permitted constant row mixing. Computing the corrections
directly therefore cannot evade their requirement.

In the common eigenbasis, each work row has a scalar multiplier that is a
function of the three independent signs of the kernels. All eight sign
patterns occur already at child width one: take `X_j=1` and
`Z_j=(1-sign_j)/2` for each distinguished pair. Appending zero columns
embeds these witnesses at every child width `f>=1`.

Any program with at most four calls must use each sign at least once. Its
call multiplicities are therefore `(1,1,1)` or a permutation of `(2,1,1)`.
Call the possibly repeated sign `a`, and call the unique signs `b,c` in the
order in which their gates occur. After the unique `c` gate, only `a` gates
can remain. Before that gate every row is independent of `c`, so the gate
introduces one `c`-dependent multiplier `c*h(a,b)`.

Take the coefficient of `c` in each later multiplier. Constant mixing and
subsequent `a` gates keep every such coefficient in

```text
V = span{h, a*h}.
```

This subspace is invariant under multiplication by `a`, because `a^2=1`.
The required outputs `ac` and `bc` force `V` to contain the two independent
functions `a,b`. Since `dim(V)<=2`, it would follow that
`V=span{a,b}`. But multiplication by `a` maps `a` to `1`, which is not in
that span. More explicitly, `1,a,b,ab` are independent over BabyBear, and
`span{a,b}` together with its `a`-multiple has dimension four. This is a
contradiction. Four calls do not suffice, and the displayed five-call program
attains the bound.

The certificate checks the four-point character table, its ranks, the
coefficientwise identity proving invariance of `span{h,a*h}` for arbitrary
`h`, all six three-call and thirty-six four-call orders using every kernel,
and all eight sign realizations. The universal argument is the subspace
proof above; the script does not enumerate possible BabyBear coefficients.

The starting-row and gate restrictions matter. Address-dependent mixing,
coordinate permutations or other address operators, auxiliary-kernel gates,
extra kernel-dependent starting rows, and fusion with predictor, check or
charged work are outside the proof. It does not prove an unconditional lower
bound for correction circuits or Fourier transforms.

## The generic one-check bound

Let `r=rank(B)` for an arbitrary fitting charged matrix. Assume each charged
rank component uses `2D` ordinary axis calls for every query and representative.
Charged work divided by `W=NR` is then `2Dmr/N`.

A column with no off-diagonal entry is a standard basis column, so there are
at most `r` inactive source labels. The same applies to destinations. In the
literal endpoint model, every active source and destination requires at least
two axis calls per representative. This allows each identical endpoint to be
reused and counts only the minimum one endpoint per active label. It gives
the optimistic lower bound `4(1-r/N)` per original input. Actual endpoint
dimensions and multiple distinct endpoints can only increase this schedule's
count.

Together with the displayed check and correction,

```text
sigma/W >= 2Dmr/N + 4(1-r/N) + A/R + 10/R
        = 21/2 + r.
```

All ranks `r>=6` therefore cost at least `33/2=16.5`, exceeding `A=16`.
Ranks below five are excluded by the next certificate. The generic bound
alone would leave rank five at `15.5`; its inactive-endpoint allowance cannot
actually occur at rank five.

## A rank-five certificate survives every single-label deletion

The [earlier certificate](endpoint-sharing.md#an-eleven-label-certificate-that-rank-four-is-impossible)
uses four anchor masks `(1,7,25,31)`. Their fitting principal submatrix is
`I_4`. If a fitting matrix had rank four, choose a factorization
`B[v,w]=x_v dot y_w` whose anchor row and column factors are the four
coordinate vectors. Both factors for a nonanchor are supported on the
coordinates where it has zero binary dot product with the anchors.

Only seven nonanchors are required:

| Nonanchor masks | Allowed factor coordinates |
| --- | --- |
| 2 | {0,2} |
| 8,14,22 | {0,1} |
| 11,19,21 | {1,2} |

Set `z_v,i=x_v,i y_v,i`. The diagonal condition makes the supported `z` values
sum to one. A forbidden pair with support intersection `{i}` forces
`z_v,i z_w,i=0`. A forbidden pair with the same two-coordinate support
forces `z_v,i+z_w,i=1`: the two factor matrices multiply to `I_2`, and hence
their reverse product is also `I_2`. No symmetry of `B` is assumed.

If `z_2,0` is nonzero, forbidden pairs `(2,14),(2,22)` force
`z_14,1=z_22,1=1`. Pairs `(22,11),(14,21)` then force
`z_11,1=z_21,1=0`, contradicting the equal-support pair `(11,21)`.
If `z_2,2` is nonzero, pairs `(2,11),(2,19)` force
`z_11,1=z_19,1=1`; pairs `(11,8),(19,14)` force
`z_8,1=z_14,1=0`, contradicting `(8,14)`. Both entries of row 2 would
therefore be zero, contradicting its diagonal one. This proves rank at least
five using only these eleven labels.

Let `C={1,7,25,31,2,8,14,22,11,19,21}`. Its complement `C xor 63` is
disjoint from `C`. For odd-weight `v,w` in six dimensions,

```text
dot(v xor 63, w xor 63) = dot(v,w).
```

The complemented set therefore supplies the same certificate. Deleting any
single label leaves at least one of the two complete eleven-label sets. The
script checks both copies, all forbidden pairs used by the proof, their
disjointness and all 32 single-label deletions.

Now suppose a fitting matrix has rank five and an inactive column at label
`v`. That column is `e_v`. Deleting its row and column lowers the matrix rank
by exactly one, leaving a fitting principal submatrix of rank four. But that
principal submatrix retains one complete rank-five certificate: a
contradiction. Transposition proves the same statement for inactive rows.
Thus **all source and destination labels are active at rank five**.

## Complete call rejection for the declared schedule

At rank five the endpoint floor strengthens to four calls per input:

```text
sigma/W >= 36*5/32 + 4 + 16/4 + 10/4
        = 129/8 = 16.125 > 16.
```

This is at least 2,064 calls for 128 inputs, sixteen calls above the direct
2,048. Rank six or higher already fails the generic bound. The explicit
rank-seven matrix also has every endpoint active, so its stronger floor is
`147/8=18.375` calls per input, or 2,352 total calls.

| Charged rank | Endpoint reasoning | Complete declared-schedule floor per input | Direct |
| --- | --- | ---: | ---: |
| Below 5 | Rank certificate excludes it | Not applicable | 16 |
| 5 | Every source and destination must be active | 129/8 = 16.125 | 16 |
| At least 6 | Generic active-label bound suffices | At least 33/2 = 16.5 | 16 |
| Explicit rank-7 matrix | Every source and destination is active | 147/8 = 18.375 | 16 |

The rejection is uniform in child width because these call counts do not
depend on `f`. It still concerns one declared construction, not all possible
programs. In particular, it assumes separately executed literal endpoints,
ordinary charged kernels, an ordinary full-product check and the displayed
five-pair correction. Joint mixing of independent labels before transforms,
shared intermediate endpoint transforms, a cheaper correction, or fusion with
charged work would require a new complete accounting. The feasibility of
rank-five and rank-six fitting matrices remains open here.

[kernel]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex
[repair]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex
