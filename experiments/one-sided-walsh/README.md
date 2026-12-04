# One-sided Walsh queries and joint charged/free plane routing

This experiment extends the public research at
`060c682299b614b30ed3e3b670b558b2bd83ca7da21db64e9d598fb885084983`.
Its source is the pinned [November 24, 2026 manuscript](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026),
particularly `build/kernel.tex` (common-coordinate routing, free endpoints and
width-independent child calls) and `build/repair.tex` (prediction and repair).
It builds on the [balanced geometry and rank-one inverse](../balanced-multicache/shift-frequency-fusion.md)
and the [conditional rank budget](../syndrome-predictor/README.md). The one-sided
specialization, joint plane factorization, sparse-support bound and new
cost-optimality certificate are finite deductions here, not additional claims
attributed to the manuscript.

**No strict saving template, saving recursion, cyclic NTT or proof-time gain is
established.** The new joint charged/free route reduces the complete child-call
count and logical field operations relative to previous routed candidates.
A stronger ordinary, non-routed predictor and the direct Walsh algorithm still
beat it. The new finite basis makes full width-two tests at the former
width-one volume possible; changing the child width is not itself a saving.

## 1. One-sided normalized involutions and deferred scaling

Let w = 2^f and H_f be the unnormalized width-f Walsh matrix. BabyBear has a
square root of two: with r a primitive eighth root, (r+r^-1)^2=2. Use
rho=(r+r^-1)^f, so rho^2=w. The checker verifies the square root and uses
K_j=H_f/rho on one address axis. K_j^2=I. This is a field-specific binary
specialization, not the paper's general coefficient-ring paired kernel.

Use three distinguished query axes and five auxiliary axes. Write U for the
product of the auxiliary involutions, Q_j=U K_j, and F=U K_1 K_2 K_3. The
routing dimension is D=6 and the full arity is A=8 (rather than 16 paired axes).
There are N=32 labels and R=4 independent shift rows per label. Apply H_4 to
the shift-row index and retain the three nonzero frequencies as active lanes.
The rank-one inverse from the earlier experiment gives

```
c_a = -sum_(b != a) Q_(a xor b) x_b
C = F (I-k k^T),    k=(K_1,K_2,K_3)^T
y_a = c_a - K_a sum_b K_b c_b / 2.
```

Every term of the routed cross predictor uses exactly D one-sided child axes.
Use unnormalized kernels Q'_j=rho^D Q_j throughout, including the source and
destination partial transforms. The full unnormalized outputs on the active
lanes are therefore

```
c'_a = -sum_(b != a) Q'_(a xor b) x_b
y'_a = w c'_a - H_a sum_b H_b c'_b / 2,
```

because A-D=2 and rho^2=w. The zero-frequency anchor receives the complete
unnormalized H on its A axes. Finish by the inverse four-row Walsh, dividing
by four. No per-query normalization, bilinear chirp or pair exchange is needed.
The independent cross oracle evaluates the individual unnormalized Q'_j
terms; the independent final oracle is direct Walsh on every original row.
These oracles are not part of the candidate ledger.

For the same eight active width-two axes and 128 rows, the problem has exactly
as many independent scalar entries and direct additions as the historical
16-axis, width-one paired experiment. Child-call counts differ by their
width: 1,024 width-two direct calls cost the same additions as 2,048 width-one
calls. Absolute call counts at different widths must not be compared as
if they were costs for the same primitive.

## 2. Both cached planes can serve charged traffic

Use the earlier 32 odd vectors in F2^6. Let e=1, z=63, A0=span(6,12), and
B0=span(48,30). In the global basis (e,z,A1,A2,B1,B2) the bilinear form is

```
<x,y> = s S + s T + t S + <a,A> + <b,B>,
x=(s,t,a,b), y=(S,T,A,B).
```

The A0 and B0 planes are alternating and mutually orthogonal; z is isotropic
and orthogonal to both, and <e,z>=1. Each source's common cached plane is
B_c={b+<c,b>z : b in B0} for one of four c in B0. Each destination's common
cached plane is A_d for one of four d in A0. **Every B_c is orthogonal to
every A_d**, not just those that occur together in a free rectangle.
The source and destination classes each have eight labels. The balanced
rectangle cover from the previous experiment is used unchanged for the
dense fitting matrix.

Let H_Bc be the unnormalized partial Fourier on B_c, leaving its orthogonal
complement fixed. It is already computed on the three source lanes for the
free rectangles. In the global coordinates the isometry

```
T_c(s,t,a,b) = (s, t+<c,b>, a, b+s c)
```

maps B0 to B_c and is its own inverse. All formulas are applied columnwise
on the f-bit axis words. Let H_t transform the coordinate t to tau. Changing
variables in the partial Fourier sum gives the exact alignment identity

```
(H_t H_Bc X)(s,tau,a,b)
 = (-1)^dot(s+tau,<c,b>) (H_B H_t X)(s,tau,a,b+(s+tau)c).
```

For clarity, in the exponent the inner pairing <c,b> is an f-bit word
computed columnwise; dot is the ordinary binary inner product of two words.
The translation of b and the sign form a single monomial map M_c. It is
self-transpose and involutive because <c,c>=0. Thus the same canonical
source half transform S0=H_B H_t can be obtained from the different already
paid source planes using H_t and a signed gather. The analogous identity
holds for the destination A_d plane, with D0=H_A H_t.

The full common Fourier kernel factors exactly as

```
H_D = D0^T M S0,
M: (s,tau,a,B) -> (tau,s,a,B), phase (-1)^dot(s,tau).
```

The middle map is monomial. This follows directly by expanding the two
partial Fourier kernels and the displayed bilinear form; the source half
sums t,b and the destination half sums s,a. The source and destination
partial transforms are unnormalized, so no hidden factor of w occurs.

### Group rank, not just global rank

The dense charged label matrix B=I-Pc+G/2 (Pc complements the label,
G is orthogonality adjacency) has seven nonzero Walsh frequencies. Each
source plane class fixes the two B0 label-coordinate bits and leaves the
A0 bits and one sign bit free. Each destination class fixes the two A0
bits. Restrict the seven Walsh characters to a class: only five distinct
characters remain, up to fixed signs. Their orthogonality on eight indices
proves their rank is five. Apply the pruned three-bit Walsh to get five
channels in each class, H_t to those channels, and M_c for alignment.
Reconstruct the seven global channels by signed row mixing. Apply the
charged eigenvalue weights and the middle M. At the destination use the
transpose of this class factorization, M_d, and H_t, and add the result to
the existing free destination accumulator **before** the shared final H_Ad.

Thus source H_Bc and destination H_Ad are each executed just once per active
lane for both charged and free routes. The independent ordinary charged
common H_D required 6*7=42 child calls per query-lane; the joint route uses
4*5+4*5=40. Across the six query-lane transfers this removes twelve calls
from the complete program. This is an actual joint row/address circuit,
not a rank budget alone or a common-eigenbasis predictor rearrangement.
The charged field ledger still includes all local/global coordinate gathers,
monomial signs, pruned row mixing and scaling. Extra movements mean the
small arithmetic reduction does not guarantee a runtime improvement.

## 3. Reoptimize the geometry for the new schedule

A matrix of minimum global rank need not minimize endpoint or grouped-rank
cost. Choose instead B=I+Pc. The complement pairs are orthogonal and have
identical source and destination plane classes. B is a direct sum of
sixteen rank-one pair matrices, with rank sixteen. The free remainder is
-Pc, so only the 32 directed complement edges remain. Each source has one
line endpoint in addition to its shared plane, rather than four; each
destination does likewise.

The joint class factorization still applies: the sixteen active Walsh
frequencies restrict to four characters per class. A simpler executed
variant (`complement_pair`) uses the rank-one pair matrices directly.
For each pair v,w=v xor z, the orthogonal sum of their shared A and B
planes has a two-dimensional orthogonal complement with orthonormal basis
(v,w). After the already paid source plane, add the two source rows in
common coordinates; apply just the two residual Walsh axes; distribute
to the two destinations' pre-plane accumulators with the charged sign.
The free route uses the original partial transforms on the plane plus
the line of the unique complementary direction. The charged and free
contributions cancel off-diagonal exactly, with the destination plane
applied once after their accumulation. This eliminates global label
Walsh mixing in the complement case. It is not a claim that the actual
required Fourier transform has low rank.

The 1,216-call result is much better than the dense routed result but still
worse than a strong ordinary control. That control factors the five-axis
auxiliary product out of the entire active-lane cross pencil, applying it
once to each of three lanes, and computes the six remaining distinguished
queries directly. It includes the identical anchor and inverse repair.
This costs 1,120 calls. Algebraic cancellation of the whole predictor and
repair back to direct Walsh costs 1,024; it is not a paper saving circuit.

### Exact optimum within this declared geometry and routing schedule

In the XOR label coordinates (a,b,t) of the earlier experiment, every
allowed nonzero free displacement is uniquely specified by (a,b), since
t=1+q(a,b) with q(a,b)=a1*a2+b1*b2. Let T be the nonzero displacement
support of I-B for an arbitrary fitting XOR-convolution B. Let p_A,p_B
be the sizes of its projections to the two two-bit plane coordinates.
Let S be the nonzero Walsh spectrum of B, and r_s,r_d the sizes of its
projections to (A,t) and (B,t). These are exactly the ranks of the
restrictions to each source and destination class, respectively. Each
frequency is uniquely determined by its two projections.

With the four shared plane axes paid on every active row, use one separately
executed residual line endpoint per occupied opposite-plane class, and
one H_t on each independent class channel in the charged factorization.
The four rectangles incident to a fixed label have distinct line directions
and distinct opposite-plane classes. For a nonempty translation-invariant
support the per-label class counts are p_A,p_B. In this **fixed literal
line-endpoint and class-channel model**, the complete call formula is

```
sigma = 3N(4+p_A+p_B) + 6*4(r_s+r_d) + N(A+6)
      = 832 + 96(p_A+p_B) + 24(r_s+r_d).
```

The empty support has B=I, p_A=p_B=0, r_s=r_d=8, so sigma=1,216. For a
nonempty support, both p_A and p_B are at least one, meaning the free
endpoints, anchor and inverse repair alone already cost at least 1,024.
More strongly, the minimum of the displayed formula is exactly 1,216:

* If p_A+p_B>=4, then r_s,r_d>=1 and sigma>=1,264.
* If p_A+p_B=3, uniqueness of the displacement t implies |T|<=2. Every row
  of B is supported on at most three positions. If r=rank(B), the union of
  supports of any r basis rows must cover all 32 columns (B has nonzero
  diagonal). Thus r>=ceil(32/3)=11. The active spectrum has size r, so
  r_s*r_d>=r and r_s+r_d>=7. Then sigma>=1,288.
* If p_A+p_B=2, T consists of a single nonzero displacement d. B=I+lambda
  P_d has rank 16 for lambda=+/-1, and 32 otherwise. Each projection has
  fibers of size four and hence r_s,r_d>=4, giving sigma>=1,216. The
  complement displacement (a,b,t)=(0,0,1) attains both ranks four.

This proves the optimum over coefficients and supports in the declared
model, not a numerical search over coefficient values. The checker
independently checks the allowed differences and all singleton displacement
spectra for coefficients +1,-1,2, including attainment; the analytic proof
covers the other coefficients and larger supports. The formula includes
both the charged and free work, so lowering a rank while increasing the
endpoint classes cannot give a hidden saving. It is not an unconditional
lower bound on other geometries, joint residual-line circuits, multi-query
predictors, different repair schedules, or Fourier circuits in general.

## 4. A half-volume one-sided eigenbasis and sparse-repair limit

The one-sided normalized H_f is also an involution. There is a useful
width-independent spectral conversion costing half a full child-call row
per input row (when the half volumes are packed without padding). Let
T=H_1/sqrt(2), G=H_(f-1)/sqrt(w/2) and L=[e0,T e0]. Then
L^-1 T L is the two-coordinate interchange. Conjugating that interchange
with diag(I,G) removes G from its off-diagonal blocks, and a local H_1
diagonalizes it. In high-bit blocks a,b, entry and exit are therefore

```
E(a,b) = (a-b + (2/rho) H_(f-1)b,
          a-b - (2/rho) H_(f-1)b)
b = H_(f-1)(p-m)/(2 rho),   a = (p+m)/2+b.
```

The labels p,m here denote the positive and negative eigen-coordinates.
Only one half-volume transform of length 2^(f-1) is performed in either
conversion. Pack two such independent fibers into one width-f Walsh;
undo the extra high-bit butterfly locally and fold its factor of two into
the scalar normalization. All nonrecursive maps take a bounded number
of field operations per entry. The implementation actually executes the
full width-f calls (even at f=1, where the smaller transform is trivial),
charges the undo butterflies and normalization, and uses an explicit
strided-axis gather rather than assuming contiguous fibers.

The checker verifies every basis vector of H_f for f=1,...,6 and tests
nonunit-stride and middle axes independently at widths 2,3,4. It then runs
the previous conditional syndrome construction on seven one-sided axes,
eight independent rows, six selected axes and one unresolved query. Six
rows use the unresolved predictor, two aggregate rows receive fused checks.
The other two outputs are recovered by the exact sum/difference of those
checks. Full calls are 6*8+6+2=56, equal to direct. It executes width one
and width two, with two seeds at width two; the width-two output volume is
131,072, the same as the former paired width-one syndrome experiment. The
extra local basis arithmetic makes this specific literal one-sided
conditional program worse than the previous conditional pair program at
the matched volume. No saving is claimed for it.

A more general consequence closes one of the previously unexamined
common-eigenbasis variants. Fix all unresolved signs except q_j. For a
W-row predictor P and exact target F, let E=F-P; suppose each E(q) has
nonzero rows only in J(q), with |J(q)|<=s. Ordinary individual query gates
on axis j have total count g_j; the telescoping rank-difference argument
bounds rank(P_+-P_-) by g_j. Hence

```
rank(E_+-E_-) >= W-g_j,
|J_+ union J_-| >= W-g_j,
2s >= W-g_j.
```

The union inequality holds also for a matrix predictor with the specified
row support, not just diagonal scalar predictors. In the earlier
support-union packed inverse, inverting an axis marks all slices live if
either sign is structurally live. Any previously undone axes only enlarge
this union. Thus the inverse for axis j must process at least W-g_j full
row-equivalents of support, with the actual sign multiplicities as weights.
For the paired conditional basis each such slice costs one width-f inverse
axis volume; for the one-sided half basis it costs half. With the earlier
**two s-row forward check batches**, paired total costs on j are at least
2g_j+2s+(W-g_j)>=2W. One-sided costs are at least
g_j+s+(W-g_j)/2>=W (ceilings can only increase them). This extends the
closed-dense-visit rank bound to that particular support-union sparse
inverse schedule, not every possible sparse factorization or repair.
The script checks all sign edges and successive support unions on Fano,
nine-query Hamming, and two genuine-deficit constant/monomial controls.
It does not mistake an optimistic rank-difference count for an executed
predictor schedule. The proof is the inequality above, not a sampled
search.

## 5. Executed comparisons and remaining obstacle

The raw report contains eleven complete routed/control runs and three
conditional runs. Each routed/control run checks the entire intermediate
cross pencil and every final output against separate oracles. All original
inputs remain unchanged. For the width-two routing volume there are
8,388,608 final and 6,291,456 intermediate values per run. The complement
pair path passes two independent seeds. All width-one modes use the same
fixture; all width-two modes with the same seed also use the same fixture.

| Complete route/control | Width-f child calls | Field operations, f=1 | Field operations, f=2 |
| --- | ---: | ---: | ---: |
| Direct Walsh | 1,024 | 262,144 | 134,217,728 |
| Dense, separate charged | 1,852 | 1,680,384 | 551,550,976 |
| Dense, joint charged/free planes | 1,840 | 1,676,160 | 551,501,824 |
| Complement, class Walsh | 1,216 | 1,121,280 | not run |
| Complement, direct rank-one pairs | 1,216 | 737,280 | 268,435,456 |
| Identity matrix, joint class route | 1,216 | 1,308,672 | not run |
| Ordinary factored cross + inverse | 1,120 | 589,824 | 224,395,264 |

The new direct-pair route cuts 34.34% of the literal child calls and
51.33% of the logical operations against the same-width dense separate
route at f=2. Relative to the historical paired inverse at the same
scalar volume, 268,435,456 versus 683,409,408 logical operations is a
60.72% descriptive reduction. The historical arithmetic convention
also differs; neither comparison is a paired timing result. The new
route still requires 1.1875 times direct calls and twice the direct
additions when field additions, multiplications and negations count
equally. The ordinary factored control uses fewer operations and calls.

The application ledgers include all executed field additions/subtractions,
normalization/scaling multiplications, and explicit negations. Copying a
known +1 multiple costs no multiplication when the code copies it.
Integer index plans, fixed constant setup and oracle work are excluded.
Named permutation and zero-fill counts are not complete memory traffic or
peak process RSS. The paired and one-sided shapes are not an identical
physical layout or timing comparison. NumPy int64 is not a production
four-byte field representation. No performance claim follows.

The next construction needs a different query/repair geometry or a joint
residual routing circuit that breaks the fixed separate-line schedule.
In particular, the three-query model above cannot be rescued by tuning
the charged fitting matrix, and reducing ordinary predictor rank while
relying on the previous sparse lift cannot remove the joint rank budget.
Investigating more queries, lower-cost joint line-product routing and
repair sharing remains useful. Neither the seven-query tie nor this
improved routed candidate meets the paper's strict saving condition.
No recursion admission, fixed-convolution accelerator, cyclic NTT,
complete proof or timing experiment has been performed.

## Reproduction

Use NumPy 2.3.5. In this directory:

```sh
python verify_one_sided.py > one_sided_result.reproduced.json
cmp one_sided_result.json one_sided_result.reproduced.json
```

The complete report can also be reproduced in bounded independent parts
with `--part small`, `--part wide-plain`, `--part wide-joint`,
`--part wide-pair`, `--part wide-ordinary`, `--part wide-pair-second`.
Start with the small JSON and append the five wide parts' `routes` lists
in that order, verifying identical source and scope metadata; serialize
with `json.dumps(report, indent=2, sort_keys=True) + '\n'`. This is the
same report as the default all-cases execution. The original aggregate
run hit a single-process execution limit, so the published raw report
is assembled from completed separate parts of the same source. The small
part and the first width-two rank-one pair part were each reproduced
byte-for-byte. The half-axis strided gather was corrected before those runs. No Rust source,
configuration or dependency lockfile changed, and no Rust validation was
repeated in this Python-only experiment (the previously accepted CPU
runtime is unchanged). The inputs, seeds and all data in the report are
public synthetic research data.
