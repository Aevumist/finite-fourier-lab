# A rank--cut obstruction to globally cached symmetric routing

This is a **restricted finite construction certificate**, not a saving
Fourier template. It combines the paper's charged/free routing model with the
one-source/one-destination auxiliary-cache family examined in
[`endpoint-sharing.md`](endpoint-sharing.md). The exact checker is
[`shared_cache_certificate.py`](../scripts/shared_cache_certificate.py), with
[raw output](../results/shared-cache-certificate.json). It uses only the
public BabyBear field and the pinned manuscript at revision
`3344da59991ed94f9ba711217b29c1d760badfa6`, especially
[`kernel.tex`](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex).

## What must be shared

For `N` norm-one routing directions `d_v` in `F_2^D`, the charged matrix `B`
over BabyBear satisfies `B[v,v]=1` and vanishes on every off-diagonal pair
with `dot(d_v,d_w)=1`. The remaining transfer `I-B` must be realized on
orthogonal (free) pairs. Lower charged rank saves common query kernels, but
creates more free transfers. Merely caching endpoint transforms cannot
remove the cost of all those transfers without constraints.

In the restricted cache model, one source and one destination auxiliary
bilinear convolution are fixed per label. The middle transfer on every
supported directed edge must be monomial (address permutation and scalings).
For these convolutions the necessary exact equation is

```
source_cache[v] + destination_cache[w] = I_D  (over F_2),
```

with both caches annihilating their own label direction, on both the left and
right. As proven in the earlier endpoint note, when every supported
undirected edge requires **both directed transfers**, an odd cycle contradicts
these equations. The off-diagonal support graph must be bipartite. This
conclusion does not automatically hold for one-way edges or more general
intermediate circuits.

## 1. Bipartite support forces charged rank at least half the labels

This observation applies to any field, any `N`, and a not-necessarily-symmetric
charged matrix whose **entire off-diagonal support** admits a bipartition
`U | V`. Within each side all off-diagonal entries vanish, while the
diagonal entries are one. Thus

```
B[U,U] = I_|U|,        B[V,V] = I_|V|
rank(B) >= max(|U|,|V|) >= ceil(N/2).
```

For the 32-label, six-dimensional, three-query case, the lower bound is
`rank(B)>=16`. **If** the charged part still uses the declared ordinary
`2*D` axis calls per rank component, per query and per shift row, its
optimistic cost per independent input is already

```
2*D*m*rank(B)/N >= 2*6*3*16/32 = 18 > A=16.
```

This excludes strict saving for the combination of reciprocal-support,
one-cache monomial free transfers, and the *unchanged ordinary charged-kernel
cost model*, before paying any repair or endpoint overhead. It is not a
lower bound for cheaper fused charged kernels or general address-dependent
routing.

## 2. Exactly how many edges resist the cache in the rank-seven matrix

The explicit charged matrix in
[`paper-one-check-geometry.md`](paper-one-check-geometry.md) is

```
B = I - P + A/2,
```

where labels are the 32 odd-weight six-bit vectors, `P` complements all six
bits, and `A[v,w]=1` iff their binary dot product is zero. Modular elimination
checks `rank(B)=7`; every off-diagonal orthogonal pair has nonzero free
transfer in both directions. The undirected free graph is 16-regular, with
`32*16/2=256` edges.

This graph has an **exact maximum cut of 160 edges**. To prove the upper
bound, use its integer character matrix `K=2A-J`, whose checked identities
are `K^2=32(I-P)`, `KP=-K`, and `KJ=0`. They imply that the real symmetric
adjacency matrix `A` has eigenvalues among `16,4,0,-4`, with least
eigenvalue `-4`. For a sign vector `s in {+1,-1}^32`,

```
cut(s) = (32*16 - s^T A s)/4
       <= 32*(16+4)/4 = 160.
```

The bound is attained. Let `x0,...,x4` be the first five bits of an odd-weight
label, and set the last bit to enforce odd parity. Assign the cut sign
`(-1)^f` for the quadratic Boolean polynomial

```
f = x0+x1+x2+x0*x1+x0*x2+x0*x3+x0*x4+x1*x3+x2*x4
    (mod 2).
```

The checker verifies **every coordinate** of `A*s=-4*s`; the cut has 16
vertices on each side and exactly 160 crossing edges. Therefore every
symmetric bidirectional selection of free edges made monomial by **one
fixed cache per label** omits at least `256-160=96` undirected edges,
corresponding to 192 directed transfers. These are edge counts, **not** 96
unavoidable axis calls: the remaining transfers could be grouped in a new
joint circuit.

## 3. Why directed routing remains an escape, but is not a saving here

Take three mutually orthogonal norm-one directions `e0,e1,e2` in `F_2^3`.
Set `B=I-P_cycle` where `P_cycle` sends source `0->1->2->0`. This charged
matrix fits every forbidden-zero condition and has rank two. Each supported
free edge is one-way. For edge `v->w=next(v)` choose

```
source_cache[v] = projector(w)
destination_cache[w] = I - projector(w).
```

These are bona fide *global per-label* cache assignments: their sum is `I`,
and each annihilates the appropriate source or destination direction. The
checker verifies all three edge identities. Thus the reciprocal-support
hypothesis of the bipartite no-go cannot be omitted.

Even this escape loses under the unchanged charged cost model: with
`D=m=N=3`, `rank(B)=2`, charged calls alone average
`2*3*3*2/3=12` per input versus `A=2*(3+3-1)=10` direct. It provides a
correct small directed counterexample to the **scope** of the obstruction,
not a fast transform.

## Reproduce and scope

```sh
python3 scripts/shared_cache_certificate.py > results/shared-cache-certificate.json
```

The script refuses `python -O`, checks exact integer matrix identities,
BabyBear rank, the signed eigenvector witness, graph-edge counts and the
directed three-cycle cache equalities. All arrays are of size at most 32 by
32; no real Fourier input, proof, benchmark or timing is executed. The
result retains a SHA-256 of the executed script and its public base commit;
no machine or private-project metadata are collected.

**Next construction target.** A potentially saving approach must change at
least one of the paid premises: asymmetric label routing with a much lower
charged rank fraction, joint transforms that reuse intermediate address
work across both ends, multiple cache classes, or a genuinely cheaper charged
kernel. Any proposed exception requires an exact `A,W,sigma` program valid
for each child width `f`, a full arithmetic/movement ledger and then a
measured cyclic/prover integration. The present certificate establishes none
of those downstream results.
