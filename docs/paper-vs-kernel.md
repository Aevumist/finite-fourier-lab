# The paper's saving and the measured NTT control

The later [routed five-query experiment](routed-template.md) now executes
prediction, one-check repair and shared endpoints in one complete template.
It is correct but fails the finite saving inequality. The full saving recursion
and fast convolution primitive described below remain unimplemented. A newer
[single-fixed-product bridge](paper-chirp-bridge.md) now gives an exact native
cyclic/expanded-evaluation interface for a future fast primitive, and a
[Hamming-compressed repair](paper-hamming-repair.md) reduces one finite batch's
row requirement. Neither supplies a strict saving or proof-time result.

The initial Newton–Toeplitz experiment measures one classical realization of a
factorization used in the paper. It does not implement the construction that
produces the paper's claimed logarithmic exponent. Its slowdown therefore
neither measures that construction nor establishes that the paper cannot help a
prover. It does establish that this particular realization is unsuitable as a
faster replacement for the measured upstream NTT.

This note audits the relevant algorithmic dependencies and a bounded parameter
screen. It is not an independent verification of the entire mathematical proof
or its Lean formalization. References below pin the November 24, 2026 manuscript.

## Why the initial control does more work

The [initial method](method.md) realizes the geometric Newton identity

```text
V(q) = D_H * A * D_(c/H) * transpose(A) * D_H,
```

where A is lower triangular Toeplitz. Each Toeplitz application uses a forward
and inverse conventional NTT of length 2n, with its fixed kernel spectrum
precomputed. One forward transform therefore becomes four transforms of twice
the original length, plus pointwise products, diagonal scalings and copies.

In a radix-2 reference model, with n = 2^k,

```text
direct butterfly count:   n*k/2
control butterfly count:  4*n*(k+1)
ratio:                    8*(k+1)/k
```

At n = 2^20, this ratio is 8.4. This is a work-count explanation, not a claim
that measured CPU times must have that exact ratio. Kernel specialization,
cache behavior and the extra linear passes also affect elapsed time.

The identity is [Lemma up:newton-lemma][newton], which explicitly cites earlier
Newton/Vandermonde work. In the paper it connects geometric evaluation to an
already-fast Toeplitz primitive. Implementing that primitive with the ordinary
NTT preserves O(n log n) complexity and adds substantial constant work.

## What supplies the new saving

The paper's prime-radix construction combines three mechanisms:

1. **Prediction:** represent a product of m commuting queries by a low-degree
   count polynomial that is exact on most rows at each frequency.
2. **Exact repair:** use a small set of spectral check rows and further predictor
   applications to correct all exceptional rows, including when their positions
   vary by frequency.
3. **Shared routing:** arrange source and destination rectangles so that shorter
   Fourier calls can be shared across queries and independent input rows.

The first two are [Theorem thm:repair and its lemmas][repair]; the routing and
recursion are in [Theorem thm:kernel][kernel]. With radix ell, a finite template
must transform W independent arrays on A axes with sigma shorter-axis calls,
satisfying

```text
sigma / W < A^theta,   theta > 1/2.
```

After reserving r_pad inactive digits to fill batches, the recurrence is

```text
f = floor((k-r_pad)/A)
b_rec = (sigma/W) * (1 + W/ell^r_pad) < A^theta
T(k) <= C + b_rec*T(f).
```

T counts work per input entry. The strict finite inequality is essential:
changing the exponent in a cost estimate does not construct this template.
The proof takes its parameters sufficiently large and absorbs the fixed
template's coefficients, work rows and passes into constants. It does not
provide a finite-size wall-clock speedup for the sizes measured here.

## Walsh–Hadamard and a cyclic NTT are different transforms

At radix two, the prime tensor kernel is D_2 tensor-powered k times: the
Walsh–Hadamard transform on the group (C_2)^k. Our BabyBear NTT is the cyclic
transform on C_(2^k). Both arrays contain 2^k entries, but their matrices and
group laws differ. A faster Walsh–Hadamard implementation cannot replace a
cyclic NTT merely by changing its name or reordering its output.

The [general-grid theorem][grids] reaches cyclic transforms through additional
machinery. [Synchronized layers][layers] restore borrowed workspace and combine
operations on many axes. [Polynomial packing][packing] uses field extensions
and truncated-polynomial coordinates to obtain faster convolution over the base
field. The fixed-convolution result then supplies the Toeplitz primitive needed
by geometric evaluation. Those steps are absent from the initial control.

For convolution of length n, the packing proof uses T = ceil(log2 n), packed
volume e*r*N = Theta(n), and shorter products satisfying

```text
log2(6*e*r) = O(T^(4/5) * log2 T).
```

This reduces the logarithm of the recursive operand length. The inequalities
hold for sufficiently large sizes with unspecified constants; smaller cases use
direct multiplication. Conventional inner transforms alone do not implement
this saving. The source locations are Theorem thm:conv, equation
poly:eq:descent-cost, and Corollary cor:toe in [packing.tex][packing].

## A reproducible screen for the literal binary recipe

Run the dependency-free checker:

```sh
python3 scripts/finite_template_screen.py
python3 scripts/finite_template_screen.py --max-address-bits 20
```

The script uses integer arithmetic, performs fixed boundary self-checks and
prints bounded JSON. It constructs no exponentially large arrays and collects
no environment data. `--search-limit` bounds its search; `--max-address-bits`
bounds its address-size screen. These limits change the calculation, not the
theorem's parameters or assumptions.

### Distinguish the paper's two uses of D

| Quantity | Meaning | Role |
| --- | --- | --- |
| D_predictor | Count-window width v-u in repair.tex | Predictor degree bound |
| D_Gram | Rank over F_ell of the routing Gram matrix in kernel.tex | Auxiliary axes and arity |

They are unrelated definitions. In particular, the arity formula uses D_Gram,
not D_predictor. This note also distinguishes r_count from the recursion's
r_pad, and the matrix-root exponent from the recurrence coefficient b_rec.

The paper also gives a different small m=3 window. The separate
[small-template experiment](small-templates.md) implements that predictor and
exact repairs; the generic screen below does not rule it out.

### The degree-reduction milestone

The binary kernel chooses odd m, with m >= 3. The prescribed [count window][window]
is

```text
r_count = ceil(log2(2*m))
B       = ceil(sqrt(2*m*r_count))
u       = floor(m/2 - B)
v       = ceil(m/2 + B)
D_predictor = v-u.
```

Our exact enumeration finds m = 63 as the first eligible value where this
degree bound is strictly below m:

| m | r_count | B | [u,v] | D_predictor |
| ---: | ---: | ---: | --- | ---: |
| 13 | 5 | 12 | [-6,19] | 25 |
| 61 | 7 | 30 | [0,61] | 61 |
| 63 | 7 | 30 | [1,62] | 61 |
| 65 | 8 | 33 | [-1,66] | 67 |

This is our calculation from the formulas, not a crossover stated in the paper.
The jump at m = 65 also shows that this condition is not monotone.

For this degree-reduction milestone, the literal recipe already has these
resource requirements:

- [Every binary shift occurs][repair], so there are 2^63 distinct shifts before
  accounting for the matrix-pencil blocks attached to each shift.
- The [routing arity][arity] is A = 2*(m+D_Gram-1). Its [Gram matrix][gram] has unit
  diagonal, hence rank D_Gram >= 1 and A >= 2m. At m = 63, A >= 126.
- A row contains 2^(A*f) entries. Even at the smallest nonempty child width
  f = 1, that gives at least 2^126 entries per row. This omits further routing
  axes and inactive padding digits; it is not an estimate of the true total.

Conversely, at k <= 27 address bits, a nonempty call requires A*f <= k, so
m <= 13 even before padding. The prescribed windows for all eligible odd
m <= 13 contain every possible count from 0 through m. This particular
low-degree truncation therefore supplies no smaller-than-m degree bound there.

These are necessary size conditions for this **degree-reduction milestone**.
The checker does not construct the routing Gram matrix, calculate W or sigma,
or test sigma/W < A^theta. It does not prove that every possible small template
fails, that a different predictor is impossible, or that useful engineering
ideas cannot be extracted from the paper.

### Other constants that the screen deliberately leaves out

[Lemma lem:matrix-root][matrix-root] displays a matrix-pencil construction with
one tensor factor per monomial. For h monomial terms and exponent b_root, its
matrix dimension is b_root^h. The repair construction allocates such blocks to
all shifts and supplies sufficiently many Vandermonde nodes in an extension.
The later routing further expands the set of input rows. These costs are fixed
after choosing a template, but precomputing its constants does not remove its
runtime data and workspace requirements. The script does not estimate them.

## What can reasonably be improved now

The paper's field hypotheses permit the existing BabyBear cyclic transforms:
their lengths are invertible in the field and the required roots are available.
The initial control's length-2n convolution imposes its additional root limit.
These conditions establish algebraic applicability, not a practical speedup.

A bounded construction experiment can check a predictor or exact repair
identity. A practical NTT experiment can improve ordering, twiddle reuse,
radix kernels or memory passes and compare against the same upstream operator.
Such kernel changes must be labeled as conventional optimizations unless they
actually instantiate a new paper mechanism. A measured core-operator gain still
needs production-backend and full-proof measurements before it becomes a claim
about proof-generation time. An equivalent NTT kernel alone does not change the
proof format or establish a reduction in proof size.

[newton]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/layers.tex#L114-L151
[repair]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex
[window]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex#L64-L113
[matrix-root]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex#L128-L176
[kernel]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex
[arity]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex#L48-L51
[gram]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex#L115-L130
[layers]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/layers.tex
[packing]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/packing.tex
[grids]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/grids.tex
