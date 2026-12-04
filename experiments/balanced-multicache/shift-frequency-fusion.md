# Shift-frequency compression and rank-one inverse repair

This research extends the [balanced multicache experiment](README.md) using the
[pinned November 24, 2026 manuscript](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026),
particularly `build/kernel.tex` and `build/repair.tex`. The row-frequency
compression, inverse repair, matching bound, and Hamming specialization below
are deductions developed here, not additional claims attributed to the paper.
The original eight files are unchanged.

**No strict saving template or paper-derived proof speedup is established.**
Two complete new programs improve the previous structured multicache
candidate, but remain slower in logical child-call and field-operation models
than direct Walsh. No wall-clock or prover benchmark is reported.

## 1. Cancel the zero-frequency couplings

Write the three commuting involutions as `Q_j = U K_j`, numbered `j=1,2,3`,
where `K_j` is the distinguished pair kernel and `U` is the common product of
auxiliary pair kernels. Set `F = Q_1 Q_2 Q_3 = U K_1 K_2 K_3`.
The original four shift rows have predictor coefficients `-s1`, `-s0`,
`-s0*s1`. Apply the unnormalized four-row Walsh map to the independent
inputs and denote its rows by `x_a`, with `a in {0,1,2,3}`. In these coordinates
multiplication by those signs is XOR translation by `j=1,2,3`, respectively.
The predictor is

```
p_a = -sum_j Q_j x_(a xor j).
```

The existing one-check repair in this basis gives

```
y_0 = F x_0,
y_a = p_a + F Q_a (F x_0 - p_0),  a != 0.
```

Because `F^2=I`, the term `-Q_a x_0` in `p_a` cancels exactly with the
corresponding correction. Thus only the three nonzero row frequencies
participate in the routed cross pencil:

```
c_a = -sum_(j != a) Q_j x_(a xor j),
t = sum_j Q_j x_j,
y_a = c_a + F Q_a t.
```

Each query acts on two, rather than four, row frequencies. The cross pencil
has three input and three output lanes. Source and destination endpoint
computations are shared over the two queries incident to each lane. The
aggregate-based control forms `t = U sum_j K_j x_j` directly and computes
three complementary products using the existing five-pair circuit. The
zero mode receives its own full product; the active original character
inputs do not receive a separate full product. The final inverse four-row
Walsh is normalized by absorbing `1/4` into the existing outer wrapper.

## 2. Eliminate the separate aggregate by a rank-one inverse

In the three nonzero lanes put `k=(K_1,K_2,K_3)^T`. As the kernels commute,
`k^T k = 3I`. For distinct nonzero `a,b`, the remaining index is `a xor b`,
so `F K_a K_b = Q_(a xor b)`. Therefore the complete cross-predictor operator
on the three lanes is

```
C = F (I - k k^T),
(I - k k^T/2)(I - k k^T) = I.
```

Consequently the entire active-lane repair is

```
u = K_1 c_1 + K_2 c_2 + K_3 c_3,
y_a = c_a - K_a u/2.
```

Six distinguished pair kernels per label suffice. There is no independent
full-product check on the active lanes, no recomputation of their original
inputs for an aggregate, and no auxiliary kernel in the correction. The
separate direct zero-mode transform remains explicitly charged. This is an
algebraic repair identity, not a change to any cryptographic verification.
The identities hold for arbitrary positive child width because they use only
commuting involutions and division by two. Full 32-label arrays are executed
at width one only.

## 3. Executed cost and independent correctness checks

The geometry, charged rank seven, 32 labels, three queries, arity 16 and four
original independent shift rows are unchanged. Both new strategies execute
the actual charged and free routes, including pruned label Walsh mixing and
shared source/destination planes. In the cross pencil each query uses two
active source lanes and sends each to the corresponding different nonzero
destination lane. The source and destination share their auxiliary plane
work across queries exactly as in the existing structured implementation.

| Complete strategy | Charged | Source | Destination | Anchor and repair | Calls | Logical field operations |
|---|---:|---:|---:|---:|---:|---:|
| Direct Walsh | - | - | - | - | 2,048 | 134,217,728 |
| Prior shared planes + structured mixing | 1,008 | 1,536 | 1,536 | 832 | 4,912 | 1,029,177,344 |
| Shift-frequency aggregate control | 504 | 1,152 | 1,152 | 1,344 | 4,152 | 721,158,144 |
| Shift-frequency rank-one inverse | 504 | 1,152 | 1,152 | 896 | 3,704 | 683,409,408 |

For general positive child width the candidate uses the same number of axis
calls. Each rank component costs `2D` calls; each active lane and label pays
12 source and 12 destination calls. The aggregate control pays `A+16+10=42`
anchor/repair calls per label, and the inverse pays `A+12=28`. The inverse
cuts calls by 24.59% and logical field operations by 33.60% against the prior
structured candidate, **not** against direct. Its complete costs are still
1.8086 times direct calls and 5.0917 times direct field operations.

The checker tests all 32 combinations of three-query sign patterns and row
basis inputs for both repair identities. Each complete run independently
checks the cross pencil's 6,291,456 intermediate entries using a separate
chirp/partial-Walsh/exchange oracle, and all 8,388,608 final entries against
independent direct Walsh. The aggregate and inverse agree with the historical
canonical digest for seed 20261204. The inverse also passes seed 20261205 with
the same arithmetic ledger, and the original inputs remain unchanged. Oracle
work is outside the candidate cost ledger. No timings, complete traffic,
allocator or RSS measurements are collected; the stage ledger counts logical
field operations and named movements only. All source and result fingerprints
are recorded in the [raw certificate](shift_frequency_result.json).

## 4. Why independent literal endpoints still cannot save at three queries

Let `B` be any charged matrix on `N` labels with diagonal one and rank `r`.
Form the bipartite graph of nonzero off-diagonal transfers, with separate
source and destination vertices. Let `s` be its maximum matching size. A
minimum vertex cover has size `s` by the bipartite matching theorem. Removing
from the original labels every index represented in the cover removes at
most `s` labels; the remaining principal submatrix is identity. Therefore
`r >= N-s`, or `s >= N-r`. This argument permits directed support and does
not assume symmetry, a particular partition, or nonoverlapping rectangles.

In the **separate literal paired-endpoint model**, each free edge is realized
by a source partial transform on an `h`-dimensional space and a destination
partial transform on its complementary `D-h` dimensions. Together they
require `2D` width-f axis calls. Intermediate work may be shared within a
row, provided the row still pays at least the literal cost of any endpoint
it must produce. For the three nonzero row-frequency lanes choose the cycle
`1->2, 2->3, 3->1`, whose XOR differences are the three query indices.
For each matched label edge these lane transfers have distinct source and
destination rows, and different matched edges do not share either endpoint
row. The complete free-endpoint cost is at least `6D s >= 6D(N-r)` calls.
This is a bound in the stated separate-endpoint model, not a lower bound on
joint label/address circuits or arbitrary ways of computing a partial map.

If charged kernels remain ordinary `2D` calls per component per active
query-lane, they cost `12D r` in total. The direct anchor and six-pair repair
cost `N(A+12)`. For any such three-query geometry `A=2(D+2)` and `W=4N`,

```
sigma >= 12D r + 6D(N-r) + N(A+12)
       = A W + 6D r > A W.
```

So lowering the charged rank, changing the rectangle partition, or merely
sharing literal endpoints within rows cannot make this particular complete
schedule strictly saving. Joint charged channels, joint endpoint operations,
a different repair circuit or more queries can change the premises. This
bound explains why optimizing this three-query family alone is not an
adequate research direction.

The checker verifies all 4,096 directed off-diagonal supports on four labels
for the matching/cover and uncovered identity-principal-submatrix properties;
it does not enumerate possible field coefficients. The explicit rank-seven
matrix has a perfect matching on 32 labels (complement edges alone suffice).
Its endpoint floor is 1,152 calls and complete floor is 2,552. The weaker
active-label counting floor of 1,784 for the inverse is recorded in the
certificate to distinguish the stronger matching argument. The actual
endpoint work, 2,304 calls, remains well above both floors. The necessary
budget for this specific inverse to beat direct, holding the charged and
repair costs fixed, would be at most 647 endpoint calls, below the matching
floor. No claim follows for the paper's many-query asymptotic construction.

## 5. A seven-query Hamming inverse to investigate next

For the previously verified [Hamming predictor](../../docs/paper-hamming-repair.md),
there are eight shifts and a unique exceptional shift at each spectral
pattern. Its multiplier ratio `lambda=p/z` is either -15 or 49 on that shift,
and one otherwise, where `z` is the desired product sign. In row-frequency
coordinates define `v_a` as the character of the exceptional shift. On any
retained principal set `S` of `L` modes the predictor is

```
C_S = z (I + c v_S v_S^T),   c=(lambda-1)/8,
C_S^-1 z = I - [c/(1+L c)] v_S v_S^T.
```

For seven nonzero modes the coefficient is `2/13` or `6/43`; these denominators
are invertible in BabyBear. The decoder characters have the exact expansion
`v_a = (sum of three weight-two monomials - one weight-six monomial)/2`
for each nonzero character, grouped by the code's shift characters.
An alternative predictor with constant exceptional ratio -7 is

```
P* = F (I - 8 Delta_beta)
   = (t_beta/2) (sum_j sigma_j K_j - sum_(|S|=5) sigma_S K_S).
```

It has degree five rather than the existing cubic; its seven-mode inverse
coefficient is `1/6`. Thus this alternative trades a more expensive predictor
for a constant inverse coefficient. It is not yet an improved schedule.
The checker verifies both predictors, all 128 sign patterns, the character
expansions, all entries of the conjugated matrices and basis columns of the
full and seven-mode inverse blocks. This is a spectral algebraic certificate,
not a complete executed seven-query routed transform. A next useful candidate
must compute the decoder-character aggregate and inverse lift jointly with a
costed multi-query pencil, and avoid counting independent transforms as free.

## Reproduction and scope

In an isolated environment with the unchanged `numpy==2.3.5` dependency,
from this directory run:

```sh
python verify_shift_frequency_fusion.py > shift_frequency_result.reproduced.json
cmp shift_frequency_result.json shift_frequency_result.reproduced.json
```

Use a new output file to retain the original evidence. The checker binds both
existing companion scripts and the prior structured result before execution.
The inputs, seeds, source references and all reports are public synthetic
research data. No Rust source, runtime configuration or lockfile changed.
The Rust checks are not repeated in this standalone Python-only experiment;
the prior owner-confirmed CPU acceptance remains the evidence for the
unchanged runtime. This experiment does not qualify Metal, cyclic NTT,
saving recursion, or complete-proof speedup.
