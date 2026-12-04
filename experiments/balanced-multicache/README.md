# Balanced multicache routing and structured mixing: exact finite experiments

This standalone, public-input research bundle extends the finite Fourier lab at
public commit `19a8c33498f73c2f08de3b164fed5377c85ccd2be6c1f00dee4c9cd20456e0ab`.
It uses the pinned [November 24, 2026 manuscript](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026),
particularly `build/kernel.tex` (charged and free routing) and
`build/repair.tex` (prediction and exact repair). The particular balanced
rectangle decomposition, common-plane fusion and structured row mixing are
finite specializations explored here, not constructions attributed to the manuscript.

**No strict saving template or paper-derived proof speedup is established.**
All three complete candidate programs agree with an independent Walsh oracle
on 8,388,608 outputs. The best executed variant still uses 4,912 child-axis
calls versus 2,048 direct. No timing, prover integration, recursion or cyclic
NTT was executed in this bundle.

## 1. Directed routing does not escape a single-cache rank barrier

Let a charged matrix B have diagonal one and off-diagonal support allowed only
on directed free edges. In the auxiliary bilinear convolution model, a source
cache C_v and destination cache D_w give a monomial middle transfer exactly
when C_v + D_w = I in binary address coordinates. The corresponding source
and destination types are C_v and I-D_v, respectively. They cannot be equal
at a label v: both auxiliary maps annihilate its nonzero distinguished
vector, whereas I does not. Equality of types is necessary for every
supported directed free edge v -> w.

More generally, fix the common invertible kernel Q at one query. If a source
preprocessor S_v and a destination postprocessor T_w are arbitrary invertible
operators and M is the monomial group, the condition

```
Q = T_w * M_wv * S_v,     M_wv in M,
```

requires equality of the left cosets `M*S_v` and `M*T_w^-1*Q`. Assume that
no source/destination cache combination at the same label makes Q monomial.
For auxiliary-only caches this follows from the untouched, nonmonomial
query kernel on that label's distinguished coordinate pair. This formulation
has no assumption that supported edges occur in opposite-direction pairs.

Write s_v,t_v for the source and destination types, with s_v != t_v, and
order all types. Select every label whose destination type precedes its
source type. For any supported directed edge u -> v inside this selected
set, `s_u = t_v < s_v`. Ordering selected labels by their source types
therefore makes the charged principal submatrix triangular with diagonal
one. Its rank equals the selected cardinality, independently of the field
or actual nonzero edge weights. A uniformly random type order selects each
label with probability 1/2, so some order selects at least ceil(N/2).
Consequently `rank(B) >= ceil(N/2)`, even for directed support.

For the 32-label, D=6, m=3 geometry, the ordinary charged-kernel model then
costs at least `2*D*m*16/32 = 18` axis calls per independent input, exceeding
all 16 direct calls before any endpoint or repair work. Asymmetry alone
cannot remove this bottleneck. This strengthens the earlier reciprocal
single-cache obstruction; it is consistent with the earlier directed
three-cycle example (rank two on three labels).

With at most a source types and b destination types per label, assuming their
sets are disjoint, select labels for which every destination type precedes
every source type. The probability is at least `1/binom(a+b,a)`. Every
selected directed edge strictly increases the minimum source type (labels
with no source have no outgoing edges). The same triangular argument gives
`rank(B) >= ceil(N/binom(a+b,a))` in this more general type model. This is
not a lower bound on arbitrary multi-stage Fourier circuits.

`verify_directed_cache_bound.py` independently checks all 7,776 assignments
of five labels to the six distinct ordered pairs of three types, and all
six type orders for each assignment. This checks finite combinatorial
premises; the proof above handles arbitrary coefficients and label counts.

## 2. An optimal-incidence 32-rectangle cover

Take the 32 odd-weight vectors in F2^6 under the standard dot product.
The charged rank-seven matrix is `B=I-Pc+G/2`, where Pc complements all six
bits and G is the zero-dot-product adjacency matrix. Its nonzero free
remainder `I-B` has every one of the 512 directed orthogonal edges.

For a class of compatible auxiliary bilinear caches, let I,J be all its
sources and destinations. They are orthogonal: C kills each source direction
on the left, and acts as the identity on each destination direction. If
`h=dim(span(J))`, then `1<=h<=5`, and

```
|J| <= 2^(h-1),    |I| <= 2^(5-h).
```

Each span contains an odd vector, so the number of odd vectors in it is half
its volume. The ratio of edges to incidences `|I||J|/(|I|+|J|)` is at most
two, attained at 4-by-4. Covering all 512 directed edges therefore needs at
least 256 total source/destination class incidences in this model. This
bound permits overlaps; it counts incidences, not executed transform calls.

Here is a constructive partition attaining it. Let e=1 and z=63 in six-bit
mask notation. Let E consist of even-weight masks with bit zero clear.
It is a four-dimensional alternating nondegenerate space. Decompose E into
orthogonal two-dimensional planes

```
A0 = span(6,12),        B0 = span(48,30).
```

The odd labels are uniquely `e+x+s*z`, x in E, s in F2. Their dot product
is `1+s+t+dot(x,y)`. For each c in E and b in F2 define the isometry

```
T(c,b)(e+x+s*z) = e+x+c+(s+b+dot(c,x))*z,
T(c,b)(x+s*z)   = x+(s+dot(c,x))*z  for even vectors.
```

Translate the source `e+A0` and destination `e+z+B0` by each of the 32
isometries. The two sets are orthogonal and of size four. For any free edge,
unique decomposition of the sum of its E-coordinates in A0+B0 determines
its translation c, and the zero-dot condition determines the unique b.
The rectangles partition all 512 directed edges. The independent checker
also verifies all 131,072 isometry pair identities, all edge multiplicities,
and four source and four destination incidences per label. Thus 256 is
achievable in this specific cache-incidence model.

Within each rectangle the free weights are `-1/2` on all edges plus one on
a complement edge. There is exactly one complement edge in each rectangle.
This is a prescribed pointwise matrix within the rectangle; one need not
allocate another set of transforms to handle the exceptional weight.

## 3. Shared auxiliary planes reduce the endpoint work by half

The span H of each destination set is a nondegenerate direct sum of an
alternating plane `T(B0)` and a norm-one line `T(e+z)`. Its orthogonal
complement K is the corresponding plane `T(A0)` and line `T(e)`.
The binary projectors obey `P_H+P_K=I`. For a symplectic plane spanned by
u,v with dot(u,v)=1, its projector is `u*v^T+v*u^T`; a norm-one line d has
projector `d*d^T`.

Write Q_C for the normalized convolution with multiplier
`(-1)^(sum_columns X^T C Z)`. It satisfies `Q_C Q_D=Q_(C+D)` for every
child width f. Each rank-one term can be evaluated by the two width-f
Walsh axis transforms, with paired coordinate changes and scaling. The
source projector acts only on the source's auxiliary coordinates and the
destination projector acts only on its destination's auxiliary coordinates;
the identity Q_(P_H) Q_(P_K)=Q_I is precisely the common-coordinate transfer.

The four rectangles incident to a fixed source share the same alternating
plane (their translation parameter c differs only within A0). The same
argument for destinations uses B0. Consequently the common source plane
can be computed once per original row and four line kernels applied to
its result. At the destination, line kernels act on the four incoming
rectangle sums, then the common plane is applied once to their sum.
Linearity makes moving that common plane outside the sum exact. This is
cross-rectangle shared intermediate work, not a claim of a one-cache solution.

Each source or destination previously needs four rank-three convolutions,
24 child-axis calls; the fused schedule needs one rank-two and four rank-one
convolutions, 12 calls. Both ends together use 24 calls per independent
input rather than 48. The formula holds for each positive f; only f=1 is
executed for the full arrays.

## 4. Structured label mixing

Let x in E have coordinates x0,x1,x2,x3 in the basis (6,12,48,30), and
put q(x)=x0*x1+x2*x3 over F2. In the new label coordinates `(x,s+q(x))`,
the orthogonality condition between two labels depends on their XOR only,
since q has polar form dot on E. Complementation also depends on XOR.
Thus the charged matrix B is a convolution on the additive label group
F2^5, even though the original proof data remain independent.

Its 32-point Walsh eigenvalues are 8 at label frequency 0 and 4 at
frequencies 19,23,27,28,29,30, with every other eigenvalue zero. The code
checks every matrix entry and all 32 label-basis vectors. It computes only
these seven row-frequency channels, runs the common six-pair kernel on each,
scales by the corresponding eigenvalue divided by 32, and applies the
transpose of the pruned row circuit before scattering to all original labels.
The fixed five-bit row Walsh uses pointwise additions/subtractions across
independent data rows, with explicitly counted negations and scaling; it
is not a free width-f address transform.

The structured version also sums the four source arrays before multiplying
by the shared -1/2 weight, and handles the single complement contribution
with an addition or subtraction before scattering. Logical field-operation
counts treat multiplication by +/-1 within signed additions as the respective
addition/subtraction, not as a separate general field multiplication.

## 5. Full execution and cost ledger

Both original and fused complete programs execute the three-query linear
predictor, all charged and free routes, one full check per label, the five-pair
correction, and the outer phase/exchange maps. The independent inputs have
128 rows (32 labels times four complementary sign representatives), each
of length 65,536 = 2^16. The predictor is
`P_beta = -(s0*s1)*(s0*Q0+s1*Q1+Q2)`, with s2=1; its one-check repair
uses the constant exceptional defect -4F and the exact five-pair correction.
The candidate's check acts on the sum of inputs, not an independent direct
transform of each original row. The direct Walsh oracle runs separately.

The structured version retains this entire program and exact child-call
schedule. All 8,388,608 entries match the independent direct Walsh result
in each of the three runs, with the same canonical little-endian field-output
digest. No original input is modified.

| Complete strategy | Charged axes | Source axes | Destination axes | Check/repair axes | Total axes | Logical field operations |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Direct Walsh | - | - | - | - | 2,048 | 134,217,728 |
| Literal balanced rectangles | 1,008 | 3,072 | 3,072 | 832 | 7,984 | 1,602,486,272 |
| Shared auxiliary planes | 1,008 | 1,536 | 1,536 | 832 | 4,912 | 1,300,496,384 |
| Shared planes + structured row mixing | 1,008 | 1,536 | 1,536 | 832 | 4,912 | 1,029,177,344 |

Sharing planes cuts complete child calls by 38.477% against literal
rectangles. Structured mixing cuts field operations by a further 20.863%
relative to the shared-plane run, or 35.776% relative to literal rectangles.
The best result still has 2.3984 times the direct child-call count and
7.668 times the direct logical field-operation count. These ratios are
**not timings**. The raw JSON separates the application arithmetic and
several named array movements. It does not supply a complete setup,
allocator, peak workspace, or physical memory-traffic ledger; NumPy int64
storage is not a production four-byte BabyBear representation. The programs
are bounded experiments with a pinned host dependency, not Rust integration.

## 6. Remaining bottleneck

For W=128 and A=16, even the weaker `sigma < A*W` necessary condition means
at most 2,047 total child calls. With the current charged and repair schedules
alone paying 1,840 calls, **at most 207 child calls remain for both endpoints**.
The new endpoint schedule needs 3,072. At theta=3/4, the stronger inequality
requires sigma<1,024; charged and repair work by itself already fails.
Further tuning of the same endpoint circuits alone cannot provide a robust
saving recursion at useful exponents. A materially different next candidate
must address charged query sharing and repair together, or use another
finite geometry with a much lower charged rank fraction and cheap endpoints.
The fixed-convolution bridge and actual proof measurement remain downstream.

## Reproduction

In an isolated Python environment, install `numpy==2.3.5`. Then:

```sh
python verify_directed_cache_bound.py
python verify_multicache.py --mode both > multicache_result.json
python verify_multicache_structured.py > structured_result.json
```

Use a fresh output directory or preserve the supplied raw results before
rerunning; the structured run checks the companion script hash and the
reference output digest. The raw files contain the script fingerprints,
public base commit, pinned manuscript revision, and synthetic seed. There
are no user or application inputs, credentials, machine paths, or host
identifiers in this bundle. The entire existing Rust runtime is unchanged.
The repository's Rust tests, format check and Clippy have not been rerun:
this execution environment has no Cargo/rustup and cannot reach the public
Rust distribution host. Accordingly this bundle has not advanced `main`.
