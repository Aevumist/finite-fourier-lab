# Five-query repair and predictor comparisons

Three complete one-level BabyBear Walsh strategies evaluate the same five-query
predictor and one-check first-order repair, with fused whole correction.
Paired rectangles use 2,896 shorter-axis calls; ordinary symmetric recurrence
uses 1,488. The
default common-partial-basis recurrence uses **808 calls**, including both basis
boundaries. All return 64 independent unnormalized 4,096-point transforms exactly.

**None passes the saving gate.** Direct tensor transforms of the same batch
need 768 calls. The partial-basis ratio is 101/96, about 1.0521 times direct;
the ordinary recurrence ratio is 31/16. These are exact operation counts, not
elapsed-time measurements. Both recurrences are ordinary-kernel controls,
with or without a common basis change; they do not execute the rectangle
routing program. Saving recursion and the cyclic-NTT bridge remain unfinished.

## Reproduce

```sh
cargo test --locked
cargo run --release --locked --bin paper-template -- --predictor partial --seed 20261203
cargo run --release --locked --bin paper-template -- --predictor symmetric --seed 20261203
cargo run --release --locked --bin paper-template -- --predictor routed --seed 20261203
python3 scripts/paper_template_budget.py --include-paper-bound
```

The default predictor is `partial`. The programs use public formulas and
synthetic data. The [partial-basis report](../results/paper-template.json),
[ordinary recurrence report](../results/paper-template-symmetric.json) and
[paired-route report](../results/paper-template-routed.json) contain fingerprints
of the same executable and source snapshot. Schema v3 reports the whole
`correction` and the separate `basis_changes`. Their scope flags distinguish
the ordinary-kernel control from the shared-rectangle program. The [historical Hermite report](../results/paper-template-hermite.json)
retains the prior execution and explicitly pins its original source commit.
That baseline was not rerun for this change. The unchanged
[parameter report](../results/paper-template-budget.json) describes its separately
declared symbolic family. No host, account, path or environment metadata is
collected. The template CLI does not start a timer.

## What was implemented

The public source is the November 24, 2026 manuscript at revision
`3344da59991ed94f9ba711217b29c1d760badfa6`. Its [repair construction][repair]
and [shared routing construction][kernel] supply the predictor and operator
identities. The one-check first-order repair, paired decomposition, symmetric
recurrence, fused correction and common partial basis below specialize this
bounded instance. They do not implement the manuscript's literal general-ring
Hermite schedule.

| Parameter | Value | Meaning |
| --- | ---: | --- |
| m | 5 | Commuting queries |
| R | 16 | Independent original rows per label |
| s | 1 | Exceptional representative at each frequency |
| L, q | 2, 2 | Four routing labels |
| D | 2 | Rank of the binary routing Gram matrix |
| A | 12 | Active axes: 2(m+D-1) |
| W | 64 | Independent original arrays: Rq^L |
| f | 1 | Bits per shorter axis |

Axes are `X_0,...,X_5,Z_0,...,Z_5`; pair 5 is auxiliary. Buffers are
label-major, then representative-major. Every original row holds independent
synthetic values. Only derived work arrays share data.

### First-order repair needs only one retained check row

For signs `sigma_j=(-1)^beta_j`, define

```text
S_beta = sum_j sigma_j Q_j
t_beta = product_j sigma_j
P_beta = t_beta (7 S_beta - S_beta^3) / 6
```

On the 32 query-sign patterns, the count predictor agrees with the target
multiplier `z=product_j q_j` on 30 shifts and equals `-15z` on the other two.
Complementary shifts agree. The sixteen representatives therefore have
exactly one exceptional row at each frequency, with `p-z=-16z`.

Sixteen is invertible in BabyBear, so this instance can repair P itself:

```text
hx = sum_beta X_beta
hp = sum_beta P_beta X_beta
fa = (F hx - hp)/16
Y_beta = P_beta X_beta + (I-F P_beta)fa
```

The implicit row `a=F fa=(hx-F hp)/16` equals the exceptional input at each
frequency. Because F commutes with P_beta and `F^2=I`, the correction satisfies
`(I-F P_beta)fa=fa-P_beta a`. On good rows `z-p=0`; on the exceptional row the
correction is `16z` times that input. Thus every independent original row is
recovered exactly. Computing a separately is unnecessary: hp occupies shared
scratch, and only fa is retained per label.

The historical Hermite implementation instead computed
`g(P)X=(3P-P^3)X/2`, requiring two extra full-width predictors. First-order
repair eliminates those predictors; the current one-check form also
eliminates the separate F hp calculation.

The operator F is a normalized involution, not an unnormalized Walsh call:

```text
F = 2^(-6f) D R H D
H = 2^(6f) D R F D
```

D is the bilinear sign map, R exchanges address halves, and H is unnormalized
Walsh. The initial D and final `2^(6f) D R` remain in the complete transform.
In the ordinary basis, F is applied to each label's hx as the product of six
pair kernels, each with its own `2^(-f)` normalization. The four check rows
cost 48 axis calls. The partial basis converts four pair kernels to
permutations, leaving 16 check calls. These transforms act on derived sums,
not directly on any of the 64 original input rows.

### Fusing the whole correction across sixteen derived rows

Write `Q_j=U K_j`, with U the auxiliary pair kernel. The kernels commute and
square to identity. The five-query expansion gives

```text
S_beta^3 = 13 S_beta + 6 sum_{|T|=3} sigma_T Q_T
P_beta = -t_beta U [sum_{|T|=1} sigma_T K_T
                    + sum_{|T|=3} sigma_T K_T].
```

Multiplying by `F=U K_0 K_1 K_2 K_3 K_4` cancels U and complements the
singleton/triple subsets. The resulting fifteen monomials are every
nonempty even subset of the five queries. The fifth query sign is fixed
positive. For each four-bit coefficient index v, define

```text
S(v) = v | (parity(v) << 4)
coefficient[v] = K_S(v) fa
correction_beta = H16(coefficient)_beta = (I-F P_beta)fa.
```

The empty subset supplies coefficient zero directly from fa. The ordinary
schedule connects all sixteen even subsets through five odd intermediate
subsets. Each intermediate is generated from an already completed even row;
its children are written directly into their coefficient rows.

| Odd intermediate subset | New even children | Axis calls per label |
| --- | --- | ---: |
| {0} | {0,1}, {0,2}, {0,3}, {0,4} | 10 |
| {1} | {1,2}, {1,3}, {1,4} | 8 |
| {2} | {2,3}, {2,4} | 6 |
| {0,3,4} | {3,4}, {0,1,3,4}, {0,2,3,4} | 8 |
| {0,1,2,3,4} | {1,2,3,4}, {0,1,2,4}, {0,1,2,3} | 8 |
| **One label** | **Twenty pair calls** | **40** |
| **Four labels** | | **160** |

The unnormalized H16 acts across the fixed representative-row dimension at
each address. Its four stages cost **4Wn pointwise additions**, rather than
the historical lift's 14Wn. No width-f address transform is hidden in those
stages. All monomials are initialized positively, and final repair is one
`output += correction` operation per entry.

The ordinary tree uses one temporary row for its odd intermediate; the common
correction helper reserves two rows for the partial strategy. The ordinary
correction copies 507,904 entries and uses 2,113,536 field operations at f=1.
It receives only the derived fa row. No optimality claim is made for this
monomial tree or for the complete repair circuit.

### Two paired rectangles replace four half-weight rectangles

Labels have directions `d_v=e_parity(v)`. Use the two charged rectangles
`{0,1} x {0,1}` and `{2,3} x {2,3}`, each with weight one. Subtract the four
ordered paired edges `(0,1),(1,0),(2,3),(3,2)`. Their incidence sum is identity.
This nonsymmetric specialization differs from the manuscript's literal
symmetric distance-polynomial expansion.

The ordinary operators cancel as well. If S swaps the query and auxiliary
pairs, `S U=K_j S`, and the opposite-parity charged block is

```text
K_j U S = U S U.
```

That is precisely the free transfer. Same-parity diagonal blocks retain
`K_j U=Q_j`. This identity includes normalization and both address halves;
it is stronger than a label-incidence check alone.

Each source endpoint is computed once per label/row outside the query loop.
Query contributions are summed before the destination endpoint. Each endpoint
now has only one incident free rectangle, so sharing across rectangles saves
zero extra calls; sharing across queries still saves 3,072 calls for the
three-pencil predictor. The CLI keeps these comparisons separate.

Production routing has no full-row spectral oracle. Derived check/correction calls
are recorded separately from charged and free rectangle calls.

### Evaluating the initial predictor without cubic powers

The paired route evaluates the cubic with three pencil passes. The queries
commute and square to identity, so an equivalent program can compute only the
multilinear combinations needed by the result:

```text
T = sum_j sigma_j K_j
e_r = degree-r elementary symmetric polynomial in the signed K_j
T^3 = 13 e_1 + 6 e_3
P_beta = -t_beta U(e_1+e_3)
```

The new recurrence maintains three scaled prefix states and stops updating a
state once later queries no longer consume it. Distinguished kernels occur
1, 2, 3, 2 and 1 times; U occurs once. Ten pair kernels cost twenty axis calls
per original row, or 1,280 calls for all 64 rows. No original inputs are shared,
and every width-f transform is still charged. There is no uncharged bitwise
or dense-transform substitution for a child call.

The [factorization and model limits](predictor-factorization.md) give the exact
ordered recurrence, its general-width ledger, and a restricted-model rank
argument. The CLI preserves these ordinary-basis evaluations as comparators.

### A common partial basis turns frequent kernels into permutations

Let B apply unnormalized width-f Walsh transforms on X axes 1, 2, 3 and 5.
For each selected pair j, exact conjugation gives

```text
B K_j B^-1 : z_j <- z_j xor x_j.
```

The recurrence uses these four pair kernels eight times per original row.
They become permutations; K_0 and K_4 still use ordinary pair kernels.
The changed basis is common to prediction, checks and correction, so entry
occurs once after the chirp and exit once after the complete correction.
Both boundaries are charged: eight calls per original row, or **512 calls**.
Since `B^2=2^(4f) I`, the exit normalization is absorbed into the final
wrapper: its ordinary scale `2^(6f)` becomes `2^(2f)`.

For correction, cache K_0 fa and K_4 fa once per label, and write
K_0 K_4 fa directly into coefficient row one. The other fourteen nonconstant
coefficient rows are gathered through composed permutations from these
three rows or fa. The [factorization note](predictor-factorization.md) gives
the exact selection rule. The four fixed row-Walsh stages are unchanged.
This executes a common-basis control, not shared rectangle routing.

## Executed cost comparison

| Component | Historical Hermite | Paired route | Ordinary symmetric | Partial basis |
| --- | ---: | ---: | ---: | ---: |
| Initial predictor calls | 4,608 | 2,688 | 1,280 | 256 |
| Extra Hermite predictor calls | 9,216 | 0 | 0 | 0 |
| Check-row calls | 192 | 48 | 48 | 16 |
| Historical lift / current correction calls | 4,608 | 160 | 160 | 24 |
| Basis entry and exit calls | 0 | 0 | 0 | 512 |
| **Whole template** | **18,624** | **2,896** | **1,488** | **808** |
| **Application field operations** | **273,596,032** | **40,769,776** | **14,882,816** | **9,046,016** |
| **Direct independent transform calls** | **768** | **768** | **768** | **768** |

The historical column is retained executed evidence from its pinned source.
The other three columns execute on the same current source and synthetic input.
The [preceding two-check snapshot][two-check] used 816, 1,528 and 2,936
calls for the partial, ordinary and paired strategies, respectively. The
one-check form removes 8 calls and 86,016 field operations from the partial
control, and 40 calls and 299,008 operations from each ordinary-basis strategy.
Although correction needs one additional pair call per label, eliminating the
second full check more than pays for it.

The earlier unfused ordinary recurrence used 18,196,480 field operations and
paired routing used 44,083,440. That evidence remains in
[the earlier source snapshot][previous]. The fused two-check snapshot had
already removed 3,014,656 operations from each of those strategies.

Axis calls and fibers describe arithmetic already included in the field
ledger; they are not added twice. Additions/subtractions, multiplications and
negations do not have equal CPU costs. Direct Walsh needs 3,145,728 additions.

| Current application group | Paired route | Ordinary symmetric | Partial basis |
| --- | ---: | ---: | ---: |
| Basis entry and exit | 0 | 0 | 2,097,152 |
| Initial predictor, including scalar combination | 37,159,152 | 11,272,192 | 4,456,448 |
| Row sums, check combinations and final addition | 786,432 | 786,432 | 786,432 |
| Check kernels | 319,488 | 319,488 | 106,496 |
| Fused correction | 2,113,536 | 2,113,536 | 1,208,320 |
| Initial/final monomial maps | 391,168 | 391,168 | 391,168 |
| **Total field operations** | **40,769,776** | **14,882,816** | **9,046,016** |

One-time setup is separate. The paired plan uses three inversions, one
multiplication and 42 negations. Each recurrence plan uses two inversions, one
multiplication and two negations; it allocates no routed coefficient tables.

The caller supplies all arrays; apply performs no field-array allocation.
All strategies use the caller's output for PX and reuse the phased-input
buffer for correction and the final wrapper. The recurrences need three
row-sized temporary buffers for prediction, shared with the check accumulation
and two-row correction helper. Only one check row is retained per label.
The partial strategy copies 3,942,400 field entries and evaluates 3,260,416
index permutations; it does not hide movement behind the reduced arithmetic
count.

| Logical field payload | Historical bytes | Paired route bytes | Either recurrence bytes |
| --- | ---: | ---: | ---: |
| Input | 1,048,576 | 1,048,576 | 1,048,576 |
| Output | 1,048,576 | 1,048,576 | 1,048,576 |
| Workspace | 7,733,888 | 4,522,304 | 1,163,264 |
| Retained field constants/coefficients | 416 | 404 | 20 |
| **Total during application** | **9,831,456** | **6,619,860** | **3,260,436** |

These figures exclude independent verification arrays, integer metadata,
stack scalar temporaries, allocator overhead and RSS. The bounded whole-template
constructor still admits only f=1. An f=2 batch alone contains `64*2^24`
elements, or 4 GiB of input. Smaller-m multi-column tests do not execute the
whole f=2 template.

## The essential remaining obstruction

The partial-basis control has `sigma/W=808/64=101/8`, while `A=12`.
The ordinary recurrence has `93/4` and paired routing has `181/4`.
All fail `sigma/W < A^theta` for every `theta<1`, even before padding.
The partial predictor plus its boundaries already uses the 768 direct calls;
16 check calls and 24 correction calls account for the remaining excess.

For the paired binary-label route, one pencil has average cost

```text
8(m+2)R / (4R) = 2m+4 = A+2.
```

Even one such pencil, with free repair, would already exceed direct. Changing
only the predictor degree, repair window or independent-row count cannot fix
that schedule. The paper's asymptotic sharing mechanism must make pencils
cheap enough to pay for prediction and repair; this small specialization does
not have that amortization.

The recurrence removes redundant evaluation but enters a different restricted
model: ordinary commuting pair kernels plus constant row mixing. The
[factorization note](predictor-factorization.md#restricted-model-call-bound)
shows that this model cannot compute F on W independent rows with fewer than
six pair-kernel calls per input, or 768 axis calls for this batch. This bound
does not cover address-dependent mixing, new coordinate permutations or the
paper's general routing mechanisms. It is not a global Fourier lower bound.

A new saving candidate therefore needs an address-mixing or packing identity
that changes this balance, with a uniform-in-f program and an honest finite
budget. Rewriting more polynomials over the same ordinary kernels cannot
establish a strict saving. The unchanged symbolic search below retains its
original, narrower meaning.

The [endpoint-sharing analysis](endpoint-sharing.md) tests two alternatives:
a 32-label low-rank construction and common auxiliary preprocessing before
the transforms. Its joint rank/endpoint bound rejects the explicitly stated
two-check schedule; the current one-check repair changes that numerical
budget. The free-edge triangle obstruction concerns preprocessing and is
independent of the repair count. Broader address-mixing circuits remain open.

## Candidate search and the binary-label limitation

The unchanged budget script examines the earlier declared family of
central-window predictors evaluated through ordinary Horner pencils, Hermite
repair and the paper's symmetric weighted rectangles. Its archived search
results do not include the new specialized repair and paired decomposition;
they are not an exhaustive search of all possible Fourier algorithms. Its defaults use `A<=27`, `m<=17`, at most sixteen
compressed-shift bits, `L<=8`, and `q<=16`. The 156 resulting schedules contain
no candidate below either the direct A-call budget or the selected exponent
`theta=3/4`. These are symbolic call counts, not 156 executed transforms.

An expanded search uses `A<=256`, `m<=31`, at most thirty compressed-shift
bits, `L<=32`, `q<=256`, and `theta=127/128`. It counts 11,685 schedules,
again with none below the direct A-call budget. These enlarged bounds include
physically infeasible arrays; they broaden the numerical screen, not the
executed-size claim. The archived budget includes this additional search.

```sh
python3 scripts/paper_template_budget.py \
  --max-address-bits 256 --max-shift-bits 30 --max-m 31 \
  --max-L 32 --max-q-bits 8 --theta 127/128
```

The base-field schedule search is capped at `m<=31`, making its compressed
width at most `2^30`, below the BabyBear modulus. This supplies enough distinct
Vandermonde nodes without an unaccounted extension. The search does not count
all field arithmetic or assert that these programs have been compiled.

There is also a schedule-specific obstruction to repeatedly tuning q=2.
In that case D=2 for every L. The charged matrix `p(distance)` restricts to
the identity within either label-parity class, so it has rank at least
`q^L/2`. A sum of charged rank-one rectangles needs at least that many terms.
Charging each common kernel separately for every query therefore costs at
least 2m calls per input per pencil. Two pencils already require

```text
4m > 2m+2 = A   for odd m>=3.
```

This rules out the stated q=2 charging schedule with at least two pencils.
It is not a lower bound for all predictors, all routings, or all Fourier
algorithms. A useful next candidate must change that schedule or the label
construction, rather than only reduce a few linear passes.

## A finite but astronomical paper-bound certificate

`--include-paper-bound` evaluates one explicit choice in the paper's universal
construction using exact integer and rational arithmetic:

```text
L = 16
q = 2^128
m = 2^1024 + 1
matrix-root exponent b = 2^519
theta = 3/4
```

For the declared rectangle schedule, let

```text
D = 16*(q-2)+2
A = 2*(m+D-1)
C = sum_{j=1..8} binomial(16,j)*q^j
I = (129^16-127^16)/2
K = 8*b*D*(I + m*C/q^16) + 2*A/m^3
```

The script checks exactly that `K<2^764` and `A>2^1025`, hence `K^4<A^3`.
Here K is an upper bound on sigma/W conditional on the paper's repair,
matrix-root, endpoint and extension-descent constructions. The report gives
finite symbolic expressions for their batch width and call count.

This is a numerical certificate for the specified call bounds. It is not a
compiled matrix-root program, an independently validated proof of the entire
paper, or an executed saving transform. Even the logarithm of one f=1 row
length would exceed `2^1025`. It establishes neither a practical crossover
nor a lower bound on the smallest possible useful template.

## Recursion accounting and remaining implementation

The planner accepts a rational exponent `theta=p/q` only when

```text
sigma^q < A^p * W^q.
```

It then finds the least r satisfying the paper's sufficient padding bound

```text
[sigma*(2^r+W)]^q < A^p * (W*2^r)^q.
```

For a non-base input width k, it records `f=floor((k-r)/A)`, inactive digits
`s=k-A*f`, batches `ceil(2^s/W)`, and both whole-axis calls and the number of
short-transform fibers. Strict equality boundaries are tested without floats.
The positive planner fixture in the JSON is explicitly synthetic metadata,
not a supplied Fourier template. The planner never dispatches transforms.

The current 56-test root Rust suite, formatting and strict Clippy passed.
The checks cover exact label cancellation on every small
basis input, independent multi-column pencil and product-kernel oracles, all
512 query-sign/representative combinations, fused correction, complete ledgers,
arbitrary workspace contents, full five-query outputs, and invalid buffers and
CLI errors. Independent character-sum basis oracles cover both recurrence bases,
and a small-shape conjugation test covers f=1 and f=2. The historical checkpoint
passed 49 root tests; the three current release
executions and their fingerprints are recorded alongside CHECKPOINT.md.
The budget script independently checks small rectangle identities, ranks,
endpoint costs and strict recursion boundaries. These checks do not validate
the entire manuscript or execute its enormous symbolic construction.

Two nonempty levels of the same template require
`k >= A^2+(A+1)*r`. Even with r=0, A=12 needs at least 144 input bits. A
one-level f=1 run must not be described as execution of those two levels.

Remaining work is a runnable finite template that actually passes its saving
gate, then its recursive execution and the convolution/Toeplitz route to a
cyclic BabyBear NTT. Walsh on `(C_2)^k` is a different operator from the cyclic
NTT on `C_(2^k)`. The [packing construction][packing] is still substantive.
The conventional [complete STARK measurements](../results/stark.md) remain a
separate engineering baseline and are not evidence for this paper mechanism.

[repair]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex
[kernel]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex
[packing]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/packing.tex
[previous]: https://github.com/Aevumist/finite-fourier-lab/tree/7de6cb0d25b4ae18043f5f4827ee582a64991304e5a3b19022afbb01bb60b5b9
[two-check]: https://github.com/Aevumist/finite-fourier-lab/tree/4836f6084fb443236c74fb32ad7fd658cec156f69eaaa268c12c395854ae7661
