# An executable routed Fourier template

The five-query experiment now executes the paper's prediction, full Hermite
repair, and shared endpoint routing on actual BabyBear arrays. It returns
64 independent unnormalized 4,096-point Walsh transforms, with every output
checked against an independent direct transform.

**The complete one-level instance is correct but does not save calls.** It uses
18,624 shorter-axis calls, compared with 768 for direct tensor transforms of the
same batch. The ratio is 24.25. These are exact operation counts, not elapsed
time measurements. The full saving recursion and the cyclic-NTT convolution
bridge remain unimplemented.

## Reproduce

```sh
cargo test --locked
cargo run --release --locked --bin paper-template -- --seed 20261203
python3 scripts/paper_template_budget.py --include-paper-bound
```

Both programs write JSON to stdout and use public formulas and synthetic data.
The archived [executed report](../results/paper-template.json) and
[budget report](../results/paper-template-budget.json) add content fingerprints
of their source files. No host, account, working-directory, or environment
metadata is collected. The Rust command is a correctness and cost experiment;
it does not start a timer.

## What was implemented

The public source is the November 24, 2026 manuscript at revision
`3344da59991ed94f9ba711217b29c1d760badfa6`. Its [repair construction][repair]
and [shared routing construction][kernel] define the mechanisms used here.

| Parameter | Value | Meaning |
| --- | ---: | --- |
| m | 5 | Commuting queries |
| R | 16 | Independent repair rows per label |
| s | 1 | Exceptional repair row at each frequency |
| L, q | 2, 2 | Four routing labels |
| D | 2 | Rank of the binary routing Gram matrix |
| A | 12 | Active axes: 2(m+D−1) |
| W | 64 | Independent input arrays: Rq^L |
| f | 1 | Bits per shorter axis |

The address axes are `X_0,...,X_5,Z_0,...,Z_5`; axis 5 in each half is
auxiliary. Input buffers are label-major, then repair-row-major. Every input
row holds independent synthetic values. No row is borrowed as zero workspace.

### Five-query prediction and Hermite repair

Let the five commuting queries have multipliers `q_j` in `{1,-1}`. For a
binary shift beta define

```text
S_beta = sum_j (-1)^beta_j Q_j
P_beta = (-1)^|beta| (7 S_beta - S_beta^3) / 6
```

This is a BabyBear specialization of the paper's count predictor on the window
`[1,4]`. It equals the target multiplier `z=product_j q_j` on 30 of the 32
shifts, and equals `-15z` on the two remaining shifts. Complementary shifts
produce the same predictor. The sixteen representatives therefore leave one
exceptional row per spectral class.

The field permits division by six, so one predictor uses three applications
of the affine pencil S. This specialization avoids the universal matrix-root
construction for this instance; it does not replace that construction over
every permitted characteristic.

The full-rate Hermite repair uses `H_check=(1,...,1)` and

```text
g(y) = (3y-y^3)/2
h_x = H_check X
h_p = H_check(PX)
a   = (13/2) (z h_p - h_x)       # in spectral coordinates
table output = (a, z a)
final output = g(P)X - PZ + FZ
```

Here Z and FZ are the pointwise lifts of the two inverse-converted table rows.
The coefficient `13z/2` is `(g(p)-z)/(p-z)^2` at the exceptional multiplier
`p=-15z`. All forward and inverse check-row conversions, their normalization,
row sums, four predictor applications and final corrections execute and are
charged. The final lift currently uses the same full routed predictor as the
other three applications.

### Shared routing that actually executes

For labels `v in {00,01,10,11}`, use `d_v=e_parity(v)`. Their Gram matrix is

```text
Gamma(v,w) = 1 - HammingDistance(v,w) mod 2.
```

Four charged rectangles fix one coordinate and bit value, with weight `1/2`.
Eight ordered distance-one singleton rectangles have weight `-1/2`. Their
weighted incidence matrices sum to the identity on labels. Thus all unwanted
cross-label contributions cancel exactly.

At a label of odd parity, the common-coordinate map swaps the distinguished
and auxiliary axes in both halves. A charged rectangle sums the two mapped
source rows, executes the common kernel with four width-f axis transforms,
and distributes the result to its two destinations.

A free rectangle has opposite-parity endpoints. Its ordinary-coordinate
transfer factors as

```text
Q_aux * swap(query, auxiliary) * Q_aux.
```

The source endpoint Q_aux is computed once per input label and repair row,
outside the query loop. All query contributions and both incident free
rectangles are combined before the destination Q_aux. Source and destination
transforms are therefore shared across both queries and rectangles.

Production routing contains no full-row spectral oracle. Its only Fourier
operations are the declared shorter-axis calls. Full spectral conversions in
the repair are separately visible and charged. The direct full Walsh oracle
is confined to tests and the CLI's external verification.

## Exact budget

| Component | Axis calls |
| --- | ---: |
| Charged rectangles in one pencil: 4 × m × 2D × R | 1,280 |
| Four cached source endpoints in one pencil | 128 |
| Four shared destination endpoints in one pencil | 128 |
| One pencil | 1,536 |
| Four predictor applications, three pencils each | 18,432 |
| Sixteen full check-row conversions, A calls each | 192 |
| **Whole template** | **18,624** |
| Direct Walsh transforms on W independent rows: AW | 768 |

Executing each free rectangle separately would require 21,696 total calls.
The endpoint cache removes 3,072 calls, about 14.16% of that literal schedule,
but the remaining count is still far above the direct transform.

The observed finite ratio is

```text
sigma/W = 18624/64 = 291
A = 12
```

Consequently `sigma/W < A^theta` fails for every `theta<1`, even before adding
padding. No padding choice rescues this particular template. The recursion
gate rejects it; no saving recursive execution is claimed.

The complete application records 273,596,032 field operations: additions,
subtractions, constant multiplications and negations. Its 18,624 axis calls
are hierarchical descriptions of work already counted in that arithmetic.
The direct reference needs 3,145,728 additions/subtractions. These operation
classes do not have equal CPU costs and are not hardware instruction counts.
One-time preparation is separate: four inversions, two multiplications and
42 negations. An inversion is not expanded into its multiplication chain.

The caller supplies all field arrays. Apply performs no field-array allocation.

| Logical field payload | Bytes |
| --- | ---: |
| Input | 1,048,576 |
| Output | 1,048,576 |
| Reusable workspace | 7,733,888 |
| Retained field constants and coefficients | 416 |
| **Total during one application** | **9,831,456** |

These figures exclude the independent verification arrays, integer metadata,
stack scalar temporaries, allocator overhead and process RSS. The bounded
whole-template constructor admits f=1. An f=2 batch alone would contain
`64*2^24` elements, or 4 GiB of input before any workspace. The routing primitive
has separate multi-column tests at smaller m; they are not a full f=2
five-query-template run.

## Candidate search and the binary-label limitation

The budget script examines a declared family of central-window predictors
evaluated through ordinary Horner pencils, Hermite repair and the paper's
weighted rectangles. Its defaults use `A<=27`, `m<=17`, at most sixteen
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

The implementation passed 49 root Rust tests, formatting and strict Clippy.
The new tests cover exact label cancellation on every small basis input,
independent multi-column pencil oracles, all ledger formulas, arbitrary
workspace contents, full five-query outputs, invalid buffers and CLI errors.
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
