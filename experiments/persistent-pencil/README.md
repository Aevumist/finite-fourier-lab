# Persistent mixed-basis pencils and a general grouped-rank obstruction

This independent BabyBear experiment extends the public result at
`d820e5f81f98b80a63459a3a2df7283a82deb0f2988747b926c0176bf619f63d`.
It builds on the pinned [November 24, 2026 manuscript](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026),
particularly `build/kernel.tex` (common-coordinate routing and endpoint
Fourier transforms) and `build/repair.tex` (prediction and repair). The
alternating mixed-basis schedule, grouped-rank identity, and constant-weight
fitting-matrix analysis below are finite deductions in this repository,
not additional claims attributed to the manuscript. They use the
[one-sided Walsh experiment](../one-sided-walsh/README.md) and
[seven-query Hamming repair](../../docs/paper-hamming-repair.md).

**No strict saving template, saving recursion, cyclic NTT or proof-time
gain is established.** Persistent endpoint reuse improves the three-stage
routed predictor, but the strong ordinary predictor still costs less.
A general rank identity closes the independent class-channel strategy even
for non-XOR fitting matrices. The new constant-weight geometry is a
rank/support certificate, not an executed routed array construction.

## 1. Keep the intermediate mixed basis instead of closing every pencil

Let `w=2^f`, `rho^2=w`, and let K_j be the normalized width-f Walsh on the
j-th distinguished axis. The five auxiliary axes have normalized product
U, and Q_j=U K_j. Use D=6, N=32 labels, m=7 distinguished queries, and eight
independent shift rows per label. The total arity is A=m+D-1=12; every row
has n=2^(Af) entries. For each shift beta define

```
S_beta = sum_j (-1)^beta_j Q_j
P_beta = (-1)^weight(beta) (S_beta^3 - 7 S_beta)/6
F = product_j Q_j = U product_j K_j.
```

The Hamming shift representatives are the binary span of masks 7,25,42.
The common auxiliary sign flips every query sign together; for odd m the
predictor-to-target ratio is invariant under that simultaneous flip. At
any spectral point exactly one of the eight shifts is exceptional.

Use the existing balanced geometry but the complementary fitting matrix
`B=I+Pc`. Write P and Q (without a subscript) for the block-diagonal **normalized
source and destination plane basis changes** on the label rows. They are
not the predictor P_beta or the query Q_j. Both are symmetric involutions:
partial Fourier in a nondegenerate two-dimensional plane has square w^2 I
before normalization by w. Its complement stays fixed. The earlier charged
and free common-coordinate transfer decomposition, on one query, is
`Q_j=Q M_j P`. In this representation the middle operator M_j includes the
residual charged axes, free source/destination line endpoints, common
coordinate gathers, and the exact normalization.

Since S_beta is symmetric, the middle pencil T obeys

```
T = Q S_beta P,        T^T = P S_beta Q.
```

Therefore the following actual schedule is exact:

```
z = P x
a = T z                    # Q S_beta x
b = T^T a                  # P S_beta^2 x
c = T b                    # Q S_beta^3 x
predictor = Q [t_beta (c-7a)/6].
```

The reverse middle stage is implemented by exchanging the source and
destination plane classes, the corresponding coordinate gathers/scatters,
and the free-line endpoints. It is not simulated by undoing Q and applying
an ordinary pencil. The first and third outputs have the same mixed basis,
so their linear combination needs just one final Q. All 16 charged rank-one
complement pairs actually transform their two-dimensional residual. The
free edges are also executed, with source and destination lines shared
across all seven queries. Scalar signs are applied to the corresponding
shift rows. This is a multi-query, multi-stage routed predictor, rather than
just a three-query identity or a symbolic cost plan.

For W=NR independent arrays, the charged middle costs mW per stage and the
two free endpoints cost 2W. Initial and final planes cost 4W in total.
The same route closed after every stage costs 3(m+6)W. The persistent version
costs (4+3(m+2))W, saving 8W=2,048 child calls. For any odd number L of
homogeneous symmetric pencil stages, this reduces plane boundaries from
4LW to 4W; for even L use the source plane at exit. No conclusion about an
arbitrary non-symmetric or affine multi-stage predictor follows without
accounting for its row maps and transposes.

### Strong ordinary control: factor the auxiliary operator globally

The common auxiliary product is not intrinsically a cost of each query:
U commutes with all K_j and constant row maps, and U^2=I. For a product
of L homogeneous pencils, the common U can be factored to U^L. Even
products need no U; odd products need one. In the cubic Hamming example,
with signed elementary symmetric polynomials e_i of the K_j,

```
P_beta = t_beta U (2 e_1 + e_3).
```

The prefix recurrence computes this polynomial with fifteen distinguished
kernel applications per original row, and pays the five auxiliary axes once.
This is a stronger comparator than independently closing even the ordinary
pencil at each stage. The persistent route does not beat it. More generally,
for the same L homogeneous pencil stages the complement-pair middle charges
L(m+2)W, already above the LmW distinguished work in the direct ordinary
stage evaluation. Adding the plane boundaries cannot make that comparison
favorable. Extra affine terms or different geometries need their own ledger.

## 2. Complete repair and exact execution

The predictor is evaluated on all independent original rows. Compute one
full F on each label's derived aggregate hx=sum_beta x_beta, and subtract
hp=sum_beta P_beta x_beta. Its residual equals the correct output error at
the unique exceptional row at each spectral address. Apply the previous
half-volume eigenbasis on the seven distinguished axes to the residual,
scatter the spectral error into its Hamming-selected row, and invert only
structurally live fibers. The final sum of predictor and correction is
multiplied by rho^A to recover unnormalized Walsh. The original rows do not
receive a hidden full transform in the candidate.

The packed half-inverse uses the actual strided f-bit fiber layout. At each
axis it combines the positive and negative half slices locally; it packs
only the live difference halves into full width-f call rows. Undo the extra
high-bit butterfly in the packed call locally, include its normalization,
and scatter both inverse half slices. Structural support is determined by
the public exception table and the unions over undone signs, not by the
input values. Both signs of the one-sided normalized Walsh have equal
multiplicity. If U_j(q) is the union of original exception indices across
all undone signs, with j signs remaining, then the exact call count for
that inverse stage (including padding) is

```
ceil(N * sum_q |U_j(q)| / (2*2^j)).
```

The support formula and half-volume packing hold for every positive f,
not just the executed width-one full arrays. For the reverse order of this
seven-query instance the seven inverse counts are 28,48,80,128,128,128,128,
total 668. The aggregate F check costs 384 and the selector entry 112,
so all candidates pay the same 1,164 repair calls.

| Complete seven-query strategy | Predictor calls | Repair calls | Total calls | Logical field operations |
| --- | ---: | ---: | ---: | ---: |
| Direct Walsh | - | - | 3,072 | 12,582,912 |
| Three separately closed routes | 9,984 | 1,164 | 11,148 | 173,817,856 |
| Persistent alternating mixed basis | 7,936 | 1,164 | 9,100 | 161,234,944 |
| Strong ordinary prefix recurrence | 5,120 | 1,164 | 6,284 | 113,000,448 |

All four complete executions (the three strategies on one seed, persistent
on a second seed) agree with the literal independent cubic predictor on
1,048,576 intermediate values per run, and with direct Walsh on 1,048,576
final values per run. Original inputs are unchanged. The persistent
candidate reduces total calls by 18.37% and logical field operations by
7.24% relative to the same separately closed route, not relative to direct.
The ordinary control remains substantially cheaper. The full arrays use
f=1. The actual three-stage forward/transpose/forward route is also checked
on 1,048,576 outputs at f=2 in a smaller m=2 primitive, not a full
seven-query proof or repair. Twelve further sparse inverse primitive cases
cover all three strided axes at widths one through four and compare against
the identical-input dense inverse, including structural zeros and padding.

All application additions/subtractions, executed scalar multiplications and
explicit negations are counted. Array multiplications by signs count as
multiplications when executed by the code; this is an exact logical ledger,
not a claim of equal CPU costs. Integer plan construction, setup constants,
independent reference work, and Python overhead are excluded from application
field operations. Named permutations and packed gathers/scatters do not
measure full physical traffic, peak RSS, or an optimized workspace allocator.
NumPy int64 is not a production BabyBear representation. No elapsed-time
benchmark or new complete STARK result follows.

## 3. A general obstruction to reducing the residual class-channel cost

The preceding persistent schedule can amortize the two plane boundaries.
That makes it important to ask whether the charged residual per query can
become cheaper than one ordinary distinguished query per original row. The
following rank identity answers that question for **every fitting matrix**
in the existing class-channel factorization, not just a particular Fourier
spectrum, XOR convolution, symmetric matrix, or clique partition.

Use an even-dimensional binary space of dimension `D=2+d_A+d_B`, where
the two orthogonal alternating planes have even dimensions d_A,d_B. In
XOR label coordinates `v=(a,b,t)` there are N=2|A||B| norm-one labels;
write q_A,q_B for the binary quadratic forms on those planes. For distinct
v,w, the free edge condition is

```
t_v+t_w = 1+q_A(a_v+a_w)+q_B(b_v+b_w)    (in F2).
```

This follows by expressing the ordinary norm-one coordinates as
`e+a+b+(t+q_A(a)+q_B(b))z` in the standard alternating-plane split. Define
two sign matrices and a sign diagonal over BabyBear:

```
K_A[v,w]=(-1)^q_A(a_v+a_w)
K_B[v,w]=(-1)^q_B(b_v+b_w)
T[v,v]=(-1)^t_v.
```

Let B be ANY field-valued fitting matrix with diagonal one and zero entries
at every forbidden off-diagonal pair. The off-diagonal terms on free edges
cancel, and the diagonal terms add. With `*` denoting entrywise product,

```
(K_A * B) + T (K_B * B) T = 2 I_N.
```

This is a coefficientwise identity, valid for arbitrary allowed coefficients
and directed support. For fixed destination class a, multiplication by
K_A is just an invertible column scaling on that row block. For fixed source
class b, multiplication by K_B is just an invertible row scaling on that
column block. Hence

```
rank(K_A * B) <= sum_a rank(B[class_a,:])
rank(T (K_B * B) T) <= sum_b rank(B[:,class_b]).
```

Rank subadditivity, since 2 is invertible, gives

```
sum_a rank(B[class_a,:]) + sum_b rank(B[:,class_b]) >= N.
```

In the earlier canonical plane alignment, one residual H_t is paid per
independent source-class channel and one per destination-class channel. If
each such class factors the entire prescribed charged transfer separately,
it must have at least the rank of its corresponding restriction of B.
The bound thus proves that even with all plane entry/exit and free endpoint
work supplied for free, the charged class-channel cost cannot be below N
per query-lane. This applies to arbitrary fitting matrices in that model,
including non-XOR matrices and overlapping or cancelling rank factorizations.
The complementary pair construction attains N, so lowering rank(B) alone
is not the correct optimization problem. It also rules out merely adding
more queries to the same class-channel scheme as a source of residual
charged savings. It does NOT exclude a joint transform of channels across
different classes, different basis geometry, fusion across distinct
queries, or the manuscript's general Fourier circuits.

| D=6 fitting matrix | Global rank | Source class rank sum | Destination class rank sum | Charged residual calls per query-lane |
| --- | ---: | ---: | ---: | ---: |
| Identity | 32 | 32 | 32 | 64 |
| I-Pc+G/2 (dense earlier candidate) | 7 | 20 | 20 | 40 |
| I+Pc (complement pairs) | 16 | 16 | 16 | 32 |

The checker constructs the actual independent binary Gram formula in
five plane splits of dimensions six through ten, verifies the sign
identity on every allowed entry and the diagonal, and independently
computes ranks for nine explicit D=6 matrices, including arbitrary
directed coefficients. The general proof is the two signed matrices above,
not an enumeration of possible field coefficients. The companion narrower
Fourier-projection certificate also checks all 65,536 possible projection
support masks at D=6 and the exact affine Fourier-slice relation
`M_1=2J-T_A M_0 T_B^T` on all affine unit coefficients in five splits.
Those checks are retained as independent specialized consistency tests;
translation invariance is no longer an assumption of the main bound.
A separate finite check verifies all 1,792 nonempty orthogonal cliques
in D=6; these are contained in the more general matrix result.

## 4. A different constant-weight geometry: cheap charged rank is not enough

The new geometry takes all k-subsets of a D-element ground set, for odd k,
as distinct binary directions. Their Gram entry is the parity of intersection
size. Define a fitting matrix by

```
B[v,w] = p(|v intersect w|),
p(s) = product_(j=1,3,...,k-2) (s-j)/(k-j).
```

It is one on the diagonal and zero for all forbidden distinct odd
intersections. The denominators are invertible in BabyBear in the screened
range. For triples k=3, write M for the subset incidence matrix on the D
individual ground-set elements. Then `B=(M M^T-J)/2`, and since M*1=3*1,

```
B = M (I-J_D/9) M^T / 2.
```

The columns of M are independent for D>=4 in BabyBear: differences of
triple rows span all coordinate differences, and the nonzero row sum 3
supplies the remaining dimension. Therefore rank(B)=D except at D=9,
where the constant channel vanishes and rank(B)=8. The checker verifies
this dense rank calculation for D=4,...,12. At D=9 this gives 84 labels and
charged ratio `D*rank(B)/N=6/7`, genuinely below one before free endpoints.
It is a different geometry from the previous odd-direction class model.

### General exact ranks without allocating enormous matrices

Put t=(k-1)/2. Expand p(s)=sum_(j<=t) c_j binom(s,j) by finite differences.
Then B=sum_j c_j M_j M_j^T, where M_j is incidence of j-subsets in
k-subsets. For k<=D/2, the harmonic levels i of the subset lattice have
multiplicity binom(D,i)-binom(D,i-1); the eigenvalue of M_j M_j^T at level i
is zero for i>j and otherwise

```
binom(k-i,j-i) binom(D-j-i,k-j).
```

For completeness, write U_l for the up-incidence map from l-subsets to
(l+1)-subsets, and D_l=U_(l-1)^T for the down map. Direct counting gives
`D_(l+1) U_l - U_(l-1) D_l=(D-2l) I`. On h in ker D_i,
`D U^r h=r(D-2i-r+1) U^(r-1) h`. For D<=27 the positive factors used up to
k<=D/2 are nonzero in BabyBear. Inductively this makes D_i surjective and
gives the direct decomposition into U^(k-i) ker D_i of the stated
multiplicities: on the previous-level summands D_i U_(i-1) has nonzero
eigenvalues, so its image splits from ker D_i. Since
`M_j=U^(k-j)/(k-j)!`, applying the displayed down identity and then the up
map gives exactly the eigenvalue formula above. All factorial denominators
are units. Thus we can calculate the rank of B over BabyBear from its
nonzero eigenvalues, not just a characteristic-zero or degree upper bound.
The checker also compares the formula against exact dense ranks whenever
the screened matrix has at most 300 labels.

### Endpoint-direction span floor in the separate literal model

Every label v has free neighbors obtained by replacing one element of v
with an outside element e: the intersection k-1 is even, and p(k-1) is
nonzero. For fixed e, XOR differences between these neighbors span the
(k-1)-dimensional even subspace supported on v. Adding these differences
to any one replacement neighbor also yields the singleton e. Varying e
shows that the free neighbor directions alone span all of v^perp, dimension
D-1. This holds for every odd k>=3 with D>k in the screened range.

In the **separate literal directional endpoint model**, each source partial
transform spans its destination directions and the transposed destination
partial transform spans its source directions. Suppose cache construction
is charged for distinct directional axes relative to each original row,
with each paid transform axis enlarging their combined span by at most one.
The above neighbor span then requires at least D-1 axes on each side for
each row. This is a lower bound on that stated cache construction, not on
arbitrary joint alignment, address reindexings that change eigenspaces, or
interleaved/persistent endpoint circuits. In a pencil with ordinary charged
D-axis components for m active queries, the resulting per-input floor is

```
2(D-1) + m D rank(B)/N.
```

The direct target uses m+D-1 axes. The screen covers 72 pairs with
`6<=D<=27`, odd `3<=k<=D/2`, and tests every positive integer m with
m+D-1<=27 against this floor. All have strictly positive excess, even when
the charged-only ratio falls substantially below one. The arity ceiling
is a chosen native-scale binary experiment filter motivated by the
BabyBear 2^27 root limit; it is NOT a universal limit on Walsh research,
independent batches, or the manuscript's asymptotic circuits. For example:

| D | k | Labels | Rank B | Charged-only ratio | Minimum excess calls per input over direct, screened m |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 3 | 84 | 8 | 6/7 | 37/7 |
| 13 | 3 | 286 | 13 | 13/22 | 129/22 |
| 16 | 5 | 4,368 | 120 | 40/91 | 753/91 |
| 20 | 5 | 15,504 | 190 | 25/102 | 661/51 |

This is an exact rank and direction-span certificate, not a claim that a
full constant-weight routed pencil was executed. It isolates a different
failure mechanism: lower charged rank bought at the cost of many independent
free directions. It also explains why adding large dimensions to the
separate endpoint scheme is not an adequate next native-scale optimization.
A genuinely joint residual factorization or a different predictor/routing
geometry is needed; the grouped-rank bound in Section 3 closes the old
canonical plane factorization, not all possible ways to achieve that goal.

## 5. Reproduction and scope

Use the pinned NumPy 2.3.5 environment, and retain the unchanged public
`../one-sided-walsh/verify_one_sided.py` companion (its SHA-256 is checked
before import). From this directory:

```sh
python verify_persistent_pencil.py > persistent_pencil_result.reproduced.json
cmp persistent_pencil_result.json persistent_pencil_result.reproduced.json
```

The default run executes all certificates and complete arrays. The script
also accepts separate parts `geometry`, `primitive`, `persistent`, `closed`,
`ordinary`, and `second`. The [raw result](persistent_pencil_result.json)
records the exact script and companion hashes, pinned public revisions,
synthetic seeds, all field and movement counts, and verification evidence.
No external input or host metadata is collected. No Rust runtime,
configuration, dependency or lockfile changed; previous CPU validation is
retained and Rust checks are not rerun for this standalone Python experiment.
No strict saving, saving-recursion admission, cyclic NTT integration,
prover timing, or proof-size result is claimed.
