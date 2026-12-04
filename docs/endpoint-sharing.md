# Joint routing costs and the limits of auxiliary preprocessing

The [executed partial-basis control](routed-template.md) reduces repeated
kernel work, but its 808 child-axis calls still exceed the direct count of
768. A strict saving needs a structural change. This note examines two
specific alternatives before committing to larger Fourier-array experiments:
a smaller low-rank routing geometry, and cached auxiliary convolutions.

Both arguments are restricted to explicitly stated circuit models. Neither is
a lower bound for arbitrary Fourier algorithms. The matrix facts below were
checked with exact finite arithmetic; no transform arrays or timings were
executed for these candidates. The definitions of common kernels and paired
partial-transform endpoints come from the pinned [routing construction][kernel].
The finite constructions and deductions below are separate from the paper's
general saving theorem. The numerical routing rejection below assumes the
earlier two-check repair schedule. The current one-check implementation
changes that check budget; the stated `12+r` bound must not be carried over
unchanged. The rank certificate and auxiliary-preprocessing obstruction do
not depend on how many checks are retained.

The [new one-check certificate](paper-one-check-geometry.md) now completes
that fresh comparison. It gives an explicit rank-seven charged matrix and
shows that every endpoint is active if a fitting rank-five matrix exists.
With the declared separate endpoints, one ordinary check and five-pair
correction, the rank-five floor is 129/8 calls per input, above the direct 16.
The older two-check calculation below remains historical; rank-five and
rank-six matrix feasibility itself is still unresolved.

## A charged rank must pay for its active endpoints

Let N labels have nonzero norm-one directions d_v in F2^D. A charged matrix B
over BabyBear satisfies

~~~text
B_vv = 1
B_vw = 0 whenever v != w and d_v dot d_w = 1.
~~~

The remainder I-B must be implemented on the free edges, where the direction
dot product is zero. Write r=rank(B), and let R be the number of independent
shift rows per label, so W=NR.

A column of B with no off-diagonal nonzero entry equals a standard basis
vector. Such columns are linearly independent; therefore at most r columns
can have this property. At least N-r source labels have a nonzero off-diagonal
remainder. The same argument for rows gives at least N-r active destinations.

In the literal paired-endpoint implementation, a nonempty free rectangle with
destination span H has

~~~text
1 <= dim(H) <= D-1.
~~~

The lower bound holds because destination directions are nonzero. The upper
bound holds because H is contained in the orthogonal complement of every
source direction, while each source has norm one. The source endpoint
transforms both address halves along H; the destination endpoint transforms
both halves along its complementary space. Each active source and each active
destination therefore requires at least two axis calls per independent shift
row. This gives

~~~text
endpoint calls >= 4(N-r)R.
~~~

This lower bound charges the minimum only once per active label and row. It
permits weighted or overlapping rectangles, cancellation between rectangles,
and reuse of an identical endpoint for the same input across rectangles or
queries. It assumes that endpoints for independent label rows are executed
separately. Joint transforms of mixed labels, derivation of different endpoints
from shared intermediate transforms, and fusion with charged or repair work
are outside this model.

Suppose the charged rank components use 2D ordinary axis calls for each query
and shift row, and the first-order repair uses two ordinary F-checks per label.
With m queries and A active axes per original row,

~~~text
sigma/W >= 2Dmr/N + 4(1-r/N) + 2A/R.
~~~

Any remaining correction adds nonnegative work. This is a joint cost test:
lowering r does not make the off-diagonal remainder disappear.

### The 32-label, six-dimensional candidate

Take all 32 odd-weight vectors in F2^6, with their standard dot product, and
the three-query schedule

~~~text
D=6, N=32, m=3, R=4, A=2(m+D-1)=16.
~~~

The bound becomes

~~~text
sigma/W >= 12+r.
~~~

The four six-bit masks 1, 7, 25 and 31 have pairwise dot product one,
including on the diagonal. Their principal B-submatrix is I_4, so r>=4.
Even this elementary bound gives sigma/W>=16=A before correction. Thus no
charged matrix on this geometry can produce a strict saving under the
declared schedule. A rank-four matrix, if it existed, would still be
insufficient.

The next section strengthens the result to r>=5 and sigma/W>=17. It is not
necessary to reject the schedule, but rules out the original rank-four target
without assuming that B is symmetric.

### An eleven-label certificate that rank four is impossible

Assume rank(B)=4. The anchor submatrix on

~~~text
(a_0,a_1,a_2,a_3) = (1,7,25,31)
~~~

is identity, so a rank factorization B_vw=x_v dot y_w can be chosen with
the anchor row and column factors equal to the four coordinate vectors.
For any other v, forbidden entries against the anchors force both x_v and
y_v to be supported on

~~~text
S_v = {i : v dot a_i = 0}.
~~~

Set z_v,i=x_v,i y_v,i. The diagonal condition gives sum_(i in S_v) z_v,i=1.
Only seven nonanchors are needed:

| Six-bit mask v | S_v |
| --- | --- |
| 2 | {0,2} |
| 8, 14, 22 | {0,1} |
| 11, 19, 21 | {1,2} |

Call a distinct pair forbidden when its dot product is one, so both directed
B-entries vanish. Two elementary consequences suffice:

1. If a forbidden pair v,w has support intersection {i}, then
   z_v,i z_w,i=(x_v,i y_w,i)(x_w,i y_v,i)=0.
2. If a forbidden pair has equal two-element support {i,j}, its two-by-two
   row-factor and column-factor matrices multiply to I_2. Reversing the
   product also gives I_2. Hence z_v,i+z_w,i=1 for each support coordinate.

If z_2,0 is nonzero, forbidden pairs (2,14) and (2,22) force
z_14,1=z_22,1=1. Pairs (22,11) and (14,21) then force
z_11,1=z_21,1=0. But (11,21) is a forbidden pair with equal support {1,2},
which requires these last two values to sum to one: a contradiction.

If z_2,2 is nonzero, pairs (2,11) and (2,19) force
z_11,1=z_19,1=1. Pairs (11,8) and (19,14) then force
z_8,1=z_14,1=0. The forbidden pair (8,14), with equal support {0,1},
again requires the sum to be one.

Thus both z_2,0 and z_2,2 are zero, contradicting B_2,2=1. This proof uses
no symmetry assumption or field-specific division. All dot products, support
sets and forbidden pairs are directly checkable from the eleven masks.
Ranks five and six remain unresolved; their resolution would not rescue the
stated three-query schedule.

## A common auxiliary convolution cannot remove a free-edge triangle

Consider a different proposal: preprocess each input once, before routing,
and cache a corresponding destination postprocessing operator. Work in one
fixed paired coordinate space over F2^D. For a binary D-by-D matrix C, define
the normalized convolution Q_C by its Fourier multiplier

~~~text
Q_C : (-1)^(sum_c X_c^T C Z_c),  c=1,...,f.
~~~

These operators satisfy Q_A Q_B=Q_(A+B) and Q_C^2=I. Here matrix addition is
over F2; the actual transform values are in BabyBear.

The proposed source preprocessing at label v is Q_Av and destination
postprocessing at label w is Q_Bw. Each acts only on that label's auxiliary
coordinates, so

~~~text
A_v d_v = A_v^T d_v = B_v d_v = B_v^T d_v = 0.
~~~

Allow an arbitrary monomial middle transfer M_wv: any permutation with
nonzero address-dependent scalar coefficients. The exact candidate
factorization on every supported directed edge is

~~~text
Q_I = Q_Bw M_wv Q_Av.
~~~

This equation specifies the coordinate convention. The fixed local-to-common
coordinate maps are themselves permutations and may be included in M_wv.
There is no extra edge-dependent change of basis inserted between the three
displayed factors.

Multiplying by the involutions forces

~~~text
M_wv = Q_(I+B_w+A_v).
~~~

If C has binary rank r, every row of Q_C has exactly 4^(rf) nonzero entries.
To see this for one column, sum the Fourier character first over X. The
sum is zero unless the displacement in the first half lies in im(C).
Summing over the resulting affine solution space in Z then requires the
second displacement to lie in im(C^T). Each image has 2^r elements, and all
the resulting coefficients have magnitude 2^(-r). For f columns the
supports multiply. These coefficients remain nonzero in BabyBear.

Consequently Q_C is monomial exactly when C=0, so the candidate requires

~~~text
A_v + B_w = I
~~~

on every supported directed edge.

### The triangle contradiction

Suppose three labels have all six directed edges present. The equations
A_v+B_w=I for v!=w force

~~~text
A_1=A_2=A_3=A,  B_1=B_2=B_3=B,  A+B=I.
~~~

For example, comparing the two edges into label 3 gives A_1=A_2; the other
equalities follow the same way. At any of these labels, auxiliary-only action
requires A d_v=B d_v=0. Therefore

~~~text
d_v = (A+B)d_v = 0,
~~~

contradicting its nonzero direction. One cached auxiliary convolution per
source and destination cannot make every transfer in such a triangle
monomial. Source and destination choices were allowed to differ, as were
the choices between labels.

The obstruction occurs in a concrete rank construction: take the three
vectors e_0-e_1, e_0-e_2 and e_0-e_3, whose integer Gram matrix is G=I_3+J_3.
Then the binary direction Gram matrix 1+G mod 2 is I_3, realized by the three
standard basis directions. The charged matrix G/2 has diagonal one and
off-diagonal 1/2 over BabyBear, so I-G/2 has all six directed off-diagonal
entries nonzero. Any larger construction containing this same triangle
inherits the obstruction for the declared preprocessing family.

More generally, suppose every undirected support edge requires both directed
transfers. A length-two path u-v-w implies A_u=A_w. In a connected component
with an odd cycle, any two vertices are joined by an even walk; all source
matrices must therefore coincide, as must all destination matrices. The same
annihilator contradiction follows. Thus bipartite support is necessary for
each feasible component in this one-cache model. It is not claimed sufficient.

### Why the two-dimensional cancellation does not scale

The complete auxiliary convolution at a norm-one direction d_v has matrix
P_v=I+d_v d_v^T. For orthogonal norm-one directions v and w, the remaining
matrix after this particular preprocessing is

~~~text
I+P_v+P_w = I+d_v d_v^T+d_w d_w^T.
~~~

It kills d_v and d_w and is identity on their common orthogonal complement,
so its rank is D-2. At D=2 it is zero, recovering the implemented paired
route's U S U cancellation. At D=7 its rank is five: this explicit
generalization leaves a substantial transform.

The triangle obstruction rules out more than this particular projector
choice, but only within the stated bilinear-convolution family. General
nonconvolution changes of basis, extra interposed phases, joint mixing of
independent labels, multiple preprocessing classes per label, and different
rectangle decompositions remain outside the argument.

## What a next candidate must change

The finite implementation has removed redundant correction synthesis and
repeated kernels. The remaining strict-saving question concerns where
nontrivial address transforms can be shared.

A useful next candidate must account for charged work, active endpoints,
repair and basis boundaries together. For the 32-label geometry, lowering
charged rank alone cannot rescue the stated literal-endpoint, two-check
schedule. A one-check schedule requires a fresh complete cost comparison. For a
free-edge triangle, one cached auxiliary bilinear convolution per label
cannot eliminate the middle transforms. Joint label mixing, a different
repair circuit, or preprocessing outside this convolution family would
change the assumptions and require a new complete cost ledger.

[kernel]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex
