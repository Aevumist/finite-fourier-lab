# Small predictors and exact repair: a bounded experiment

The later [five-query routed template](routed-template.md) executes the missing
shared endpoint construction and the complete one-level repair. It is exact
but fails the saving inequality. The three-query results below remain valid
as the earlier, narrower experiment.

The conservative count-window screen in [paper-vs-kernel.md](paper-vs-kernel.md)
does not identify the first possible small predictor. The paper explicitly gives
a three-query binary example with window [1,2]. This experiment instantiates its
predictor and two exact repairs over BabyBear, including the arithmetic needed
to execute them. It finds no saving for the two schedules below. It does not
rule out a better predictor, repair, or sharing construction.

Run the dependency-free check with:

```sh
python3 scripts/small_template_check.py
```

The workload is fixed and small: a 64-point Walsh kernel, eight spectral
classes, and synthetic values. The script does not time execution or inspect
the environment. Field-operation counts are exact for the displayed
implementation; workspace figures use the stated array-liveness model.

## The three-query predictor

Let Q_1, Q_2, Q_3 be commuting involutions, with spectral multipliers
q_j in {1,-1}, and let F=Q_1 Q_2 Q_3 with multiplier z=q_1 q_2 q_3.
For a binary shift beta, define

```text
P_beta = -(-1)^|beta| * sum_j (-1)^beta_j Q_j.
```

This is the paper's predictor `(-1)^|beta| * (2c-3)` on its explicitly
illustrated count window [1,2], rewritten in query variables. Its multiplier
p is z on six of the eight shifts and -3z on the other two. Complementary
shifts have identical predictors. We therefore use the four representatives
0,1,2,3, with one independent input per representative. Exactly one of those
four rows is exceptional at every spectral class. This compressed batch is a
specialization of the Hermite lemma's hypotheses, not a claim to instantiate
the paper's entire universal template. [Source: repair.tex, prediction example
and Hermite repair lemma][repair].

### A custom exact polynomial repair

Since p is either z or -3z and z^2=1, direct substitution gives

```text
F = (7P_beta - P_beta^3) / 6.
```

Division by six is valid in BabyBear. This identity is our elementary
specialization; it is not the paper's Hermite repair algorithm. It avoids a
spectral correction table, but the displayed implementation applies P three
times. Each P contains three query calls. That is nine queries for a product
which can be applied directly in three, before the additional linear passes.
Expanding and cancelling the polynomial can recover the direct product;
the identity itself does not provide an operation-count improvement.

## A genuine paired-bit Fourier kernel

To avoid testing only an abstract scalar identity, use six binary coordinates,
grouped into three pairs. Let S be the unnormalized Walsh matrix H_64 and let

```text
Q_j = S^-1 * diag((-1)^(X_j Z_j)) * S.
```

On each four-point orbit of one pair, the query is particularly simple:

```text
t = (a+b+c+d)/2
(a,b,c,d) -> (t-d, t-c, t-b, t-a).
```

It costs seven additions/subtractions and one multiplication by 1/2 per
orbit. Let D(x)=(-1)^(sum_j x_(2j) x_(2j+1)) and let R exchange the two
coordinates of each pair. Then

```text
Q_1 Q_2 Q_3 x = (1/8) * D * R * H_64 * D * x.
```

This follows by factoring the paired-bit kernel; it specializes the query
construction in [kernel.tex][kernel]. The checker compares both sides on all
64 basis vectors. It also checks the polynomial repair for all eight shifts
on synthetic input and checks every spectral class separately.

The target is therefore a monomially equivalent Walsh transform. It is not
the cyclic BabyBear NTT on a group of order 64. No substitution into a prover
is justified by this small identity check.

## The paper's Hermite repair at W=4, s=1

Take the check matrix H=(1,1,1,1). At a frequency, write h=HX and h_p=H(PX).
There is one exceptional row. The Hermite polynomial and correction table
simplify to

```text
g(y) = (3y-y^3)/2
a    = (z*h_p-h)/2
table output = (a, z*a)
```

After inverse spectral conversion, H^T repeats those two rows into Z and FZ.
The output is `g(P)X - PZ + FZ`. The script verifies this scalar map on all
four batch basis vectors at each of the eight spectral classes, then executes
the complete 64-point construction on a synthetic batch.

The schedule includes all of these costs:

- Three batch predictor applications to form PX, P^2 X and P^3 X: 36 query calls.
- Two check-row sums, two forward Walsh conversions, and the frequency table.
- Two inverse Walsh conversions, including their normalization.
- A fourth predictor application on the repeated lift row. Its three query
  images are shared across all four destination rows: three more query calls.
- Predictor combinations, the Hermite polynomial, and final correction passes.

Thus the implementation uses 39 query calls and four full spectral conversions
for four inputs. A literal implementation that recomputed the lift queries
for each row would use 48 query calls instead. Sharing the lift is already
included in the reported result.

Crucially, **the four spectral conversions alone equal one full conversion per
input**. This schedule consequently supplies no strict saving in that count
even if every predictor and row map were free. This is a statement about this
particular repair schedule, not a lower bound on all algorithms.

## Complete arithmetic and storage accounting

Counts below are produced and self-checked by the script at n=64. All
multiplications are by known field constants, including normalization. A
negation is recorded separately. Indexing, integer loop control, and copies
are not field-arithmetic operations; the buffer column accounts for their
array-storage requirement. There is no claim that these operation classes
have equal CPU costs.

| Implementation | Input rows | Adds/subtracts | Constant multiplies | Negations | Query calls | Full spectral conversions | Peak live array entries |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Direct query product | 1 | 336 | 48 | 0 | 3 | 0 | 128 |
| Custom cubic repair, shift zero | 1 | 1,456 | 272 | 192 | 9 | 0 | 448 |
| Direct query products | 4 | 1,344 | 192 | 0 | 12 | 0 | 512 |
| Hermite repair, shared lift | 4 | 9,168 | 1,328 | 312 | 39 | 4 | 1,344 |

Query calls and spectral conversions are hierarchical counts: their arithmetic
is already included in the adds/multiplies columns and must not be added again.
For example, one 64-point query uses 112 additions/subtractions and 16
multiplications by 1/2. Each unnormalized Walsh conversion uses 384 additions;
each inverse additionally uses 64 normalization multiplications.

The storage model counts live field-array entries in these functional
implementations, including caller inputs and returned outputs, but excluding
verification oracles and O(1) scalar temporaries. Its maxima are 2n and 7n for
the single-row implementations, and 8n and 21n for the four-row implementations.
The cubic repair peaks while the third predictor is being built. The Hermite
repair peaks while building its third batch predictor or the final output.
At four bytes per field entry these correspond to 512, 1,792, 2,048 and 5,376
bytes of logical field storage. They are not Python process memory, and an
in-place implementation could reduce them. No coefficient table or large
matrix-root construction is needed for this linear predictor.

## Which small windows remain worth investigating?

For odd m and a symmetric window [u,m-u], the degree bound is m-2u and the
number of exceptional shifts is

```text
bad = 2 * sum_(j=0)^(u-1) binomial(m,j).
```

The Hermite schedule's full-conversion count per input is `4*bad/2^m` before
any predictor or row-map work. Exact enumeration gives:

| m | Degree bound | Window | Conversion count per input |
| ---: | ---: | --- | ---: |
| 3 | 1 | [1,2] | 1 |
| 5 | 1 | [2,3] | 1.5 |
| 5 | 3 | [1,4] | 0.25 |
| 7 | 3 | [2,5] | 0.5 |
| 9 | 3 | [3,6] | 0.71875 |
| 11 | 3 | [4,7] | 0.90625 |
| 13 | 3 | [5,8] | 1.0673828125 |

Linear central-window predictors leave no strict conversion-count saving
starting at m=3. Cubic windows at m=5,7,9,11 leave room in that one budget,
so the generic m=63 screen does not dismiss them. But this is only necessary
headroom: constructing and charging every predictor, matrix representation,
row map and shared routing call is still required. Neither this checker nor
the prior screen constructs the routing Gram matrix or verifies the complete
`sigma/W < A^theta` inequality. Those missing costs prevent a speedup claim.

The later five-query experiment now supplies an explicit cubic predictor and
completely costed routing schedule. Its 18,624 calls for 64 inputs exceed the
direct budget, and a schedule-specific q=2 obstruction guides subsequent
candidate selection. Repeating the three-query repairs above as a large CPU
benchmark would not answer that remaining question.

[repair]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex
[kernel]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex
