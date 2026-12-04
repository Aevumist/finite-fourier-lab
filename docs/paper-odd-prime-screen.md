# Finite screens for radix three, radix five, and jet packing

BabyBear contains third and fifth roots, so the paper's odd-prime identities
specialize exactly. The bounded instances checked here do not provide a
saving template. This note separates the literal construction, a restricted
small-geometry obstruction, and conventional implementations of packed point
products. It reports identities and costs, not timings or proof speedups.

## Literal Hamming labels

The [query construction][kernel] sets `m=1 mod ell`,
`A=2*(m+D-1)`, and gives each work row `ell^(A*f)` entries. For the smallest
allowed `L=ell` and smallest nontrivial power-of-two label alphabet `q=2`,
the direction Gram matrix is

```text
Gamma(v,w) = 1 - distance(v,w)^(ell-1) in F_ell.
```

It is nonzero exactly on the diagonal and complementary label pairs, so
its rank is `D=2^(ell-1)`. The charged matrix is
`B(v,w)=1-distance(v,w)/ell`. Its BabyBear rank is `ell+1`, and the literal
match-indicator expansion uses `2*ell` rectangles [as specified in routing][routing].

| Radix | m | Labels | D | A | Entries per row at f=1 | Literal dense-pencil charged calls per row | Direct axis calls |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 4 | 8 | 4 | 14 | 4,782,969 | 48 | 14 |
| 5 | 6 | 32 | 16 | 42 | 5^42 | 240 | 42 |

The charged counts assume separate `2D`-call common kernels per query, power
and rectangle, with all `m*(ell-1)` query powers active. They exclude free
endpoints and repair. Minimum-rank charged factorizations would still cost
32 and 144 calls for that dense pencil under the same kernel model. A sparse
pencil or a joint factorization needs its own ledger; these are not lower
bounds on arbitrary circuits.

The literal all-shifts recipe has at least `ell^m` rows per label before its
matrix-root and extension expansions [in repair][repair]. The radix-three
case therefore already needs 3,099,363,912 input field entries. A new
compressed-shift construction is outside that statement.

## Smaller geometry and smaller predictors

At at most `2^18` entries per radix-three row, even arity requires `A<=10`.
The paper-congruent `m=4` then forces `D<=2`. At `D=1` there is no orthogonal
routing. At `D=2`, any orthogonal norm-one pair is an orthonormal basis.
Over `F_3` and `F_5`, `x^2+y^2=1` has only the four solutions `+/-e1,+/-e2`.
The verifier checks every nondegenerate symmetric two-dimensional form.

Labels therefore occupy two direction classes, with free transfers only
between classes. A charged matrix must be identity inside each class, so
its rank `r` is at least the larger class size, hence at least half the label
count `N`. Under the separate charged
kernel and paired-endpoint model, one fixed nonzero power across all `m`
active queries costs at least

```text
2*D*m*(r/N) + 4*(1-r/N).
```

The endpoint term follows from `rank(I-B)>=N-r`: the remainder has at least
`N-r` active sources and as many active destinations, each requiring two
axis calls in this model. At `D=2` the bound is at least `2m+2=A`, before
additional powers, predictor repetitions or repair. This model excludes joint
transforms of mixed labels and fusion of charged, endpoint and repair work.
For radix five, even `m=6,D=1` needs `5^12>2^18` entries per row.

Trying smaller query counts would require modifying the paper's congruence
choice. The checker independently evaluates its [count predictor][predictor]
for every window with `0<=u<=v<=m*(ell-1)` and `v-u<m`, counting actual errors,
including accidental agreement outside the window. The best cases are:

| Radix | m | Window | Degree bound | Actual bad-shift fraction | Hermite conversions per input |
| ---: | ---: | --- | ---: | ---: | ---: |
| 3 | 2 | [1,2] | 1 | 4/9 | 16/9 |
| 3 | 3 | [2,4] | 2 | 8/27 | 32/27 |
| 3 | 4 | [2,5] | 3 | 20/81 | 80/81 |
| 5 | 2 | [3,4] | 1 | 16/25 | 64/25 |
| 5 | 3 | [5,7] | 2 | 70/125 | 56/25 |
| 5 | 6 | [9,14] | 5 | 6244/15625 | 24976/15625 |

The last column is the generic [Hermite schedule's][hermite] `4s/W` full-row
conversions. It is not a lower bound for a different repair. At radix-three
`m=4`, just `1/81` of a transform remains for all other work in that schedule.

The prescribed asymptotic window first has degree bound below `m` at `m=325`
for radix three and `m=1546` for radix five. Its corresponding matrix-root
exponents are 729 and 3125. These are degree-bound milestones only, not
finite-saving or crossover thresholds; even `D=1` would require rows of
`3^650` and `5^3092` entries.

## Jet packing is exact, but the screened point products cost more

The checker executes [mixed-radix packing][packing] with
`n=16,e=1,r=9,N=15`: two forward transforms, pointwise truncated products,
one inverse transform, and gathering recover all 31 ordinary product
coefficients exactly for one deterministic pair of operands. It also checks
the no-wrap and gathering index identities for all 256 input monomial pairs.

The manuscript chooses `8n<=erN<=9n`. One packed operand therefore holds at
least four times the base coordinates of an ordinary length-`2n` NTT operand.
For its squarefree odd-prime grid without a field extension, BabyBear permits
only primes 3 and 5, hence `N<=15`. Then `6er>=48n/N>n`, so the displayed
shorter-product induction has not reached smaller arguments.

Extensions allow larger grids. The checker verifies the minimum extension
degree needed for an `N`-th root in each example below; this is not a claim
that every auxiliary root in the manuscript is present. It uses the
[jet Kronecker substitution][jets]
`Y=w, z=w^(2e-1)`. A point operand has length `(2e-1)*(r-1)+e`. Multiplying
each such operand with conventional full-convolution NTTs gives:

| Extension degree e, cyclic N | Point-NTT butterfly ratio at n=2^13 | At n=2^18 |
| --- | ---: | ---: |
| 1, 15 | 15 | 15 |
| 3, 105 | 45/2 | 1785/76 |
| 2, 93 | 279/14 | 1581/76 |
| 2, 465 | 4185/448 | 3255/304 |

The denominator is one conventional ordinary length-`n` product, using three
length-`2n` transforms. The numerator counts only the point products' three
transforms each. Outer transforms, extension reduction, packing, gathering
and copies add cost. These ratios describe that full-convolution implementation;
they do not lower-bound optimal truncated multiplication or every grid choice.

The convolution proof's accelerated synchronized layers depend on the paper's
[tensor-shear lemma][layers], which in turn depends on the prime kernel. An
ordinary inner NTT does not inherit that kernel's logarithmic exponent.

## Reproduction and scope

```sh
python3 scripts/paper_odd_prime_screen.py > results/paper-odd-prime-screen.json
```

Run without Python's assertion-disabling `-O` (the script rejects that mode). The
[script](../scripts/paper_odd_prime_screen.py) also checks every one-pair kernel
coefficient for both radices and the routing identity on the stated labels.
The [report](../results/paper-odd-prime-screen.json) records the script SHA-256,
repository HEAD at generation and pinned paper revision. Repository HEAD is
provenance, not an assertion that the script was already committed at that
revision; its SHA-256 identifies the exact executed file. Only bounded small
oracles are executed; the large resource quantities are integer formulas.

No complete saving template or cyclic-NTT bridge is established. Different
predictors, compressed shifts, fused endpoints, jet algorithms and global
bridges require separate construction and accounting.
In particular, these bounded checks do not establish the paper's required
fixed `A,W,sigma` construction valid for every child width `f`.

[kernel]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex#L48-L74
[routing]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex#L115-L164
[repair]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex#L50-L175
[predictor]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex#L81-L111
[hermite]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex#L188-L263
[packing]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/packing.tex#L37-L67
[jets]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/packing.tex#L141-L161
[layers]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/layers.tex#L20-L104
