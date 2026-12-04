# A single-fixed-product bridge to native Fourier evaluation

The native BabyBear Fourier maps admit an exact bridge through **one fixed
ordinary convolution**, followed by a short negative fold and diagonal
scalings. This includes the prover's fourfold expanded evaluation. The
bridge uses the existing native root, including at the maximum supported
root order; it does not require a root of twice that order.

This is a classical chirp reduction, independently derived below, with no
novelty claim. Its possible paper-supplied primitive is the pinned
[fixed-convolution corollary][fixed-convolution]. The executable certificate
uses quadratic multiplication as an independent correctness oracle. It does
**not** implement the paper's fast fixed-convolution circuit, an admitted
saving template, or saving recursion. No timing or proof-speed result is
claimed.

## 1. One fixed ordinary product, without a doubled-order root

Let `m=2^l>=2`, `1<=n<=m`, and let `q` be a primitive `m`-th root over
BabyBear. The desired natural-order outputs are

```text
y_j = sum_(k=0..n-1) x_k*q^(j*k),    0<=j<m.
```

Use the integer identity

```text
j*k = j*(j-1)/2 + k*(k+1)/2 - (j-k)*(j-k-1)/2.
```

Every displayed exponent is an integer, even when `j-k` is negative.
Define the precomputed chirps and input scaling by

```text
a_k = x_k*q^(k*(k+1)/2),                  0<=k<n
h_t = q^(-t*(t-1)/2),                    0<=t<m
c = ordinary_product(a,h),               length n+m-1.
```

The same formula for `h` on all integer indices satisfies

```text
h_(t+m)/h_t = q^(-m*t-m*(m-1)/2) = -1.
```

The first exponent term is a multiple of `m`. Since `m` is even and `q`
is primitive, the second term contributes `-1`. Thus the required
convolution is negative cyclic at length `m`, and its outputs are

```text
d_j = c_j - c_(j+m),                     0<=j<m
y_j = q^(j*(j-1)/2)*d_j.
```

An out-of-range coefficient of `c` is zero. Only `j<n-1` has a possible
upper coefficient, so exactly `n-1` subtractions suffice for the fold.
Substitution of the integer identity proves the output formula for every
input. The fixed operand is `h`; the map is linear in `x`.

The singleton `n=m=1` is the identity and performs no product, fold,
scaling or division. For `n=1<m`, the general formula is valid, but native
evaluation simply repeats the input without field arithmetic. The edge
ledgers record that the general bridge cannot strictly improve that case.

The triangular exponents avoid choosing a square root of `q`. In
particular, the bridge remains defined at `m=2^27` over BabyBear even
though the field has no `2^28`-th root. This is an algebraic root-boundary
claim, not an allocation or measurement of a `2^27`-entry array.

## 2. Native ordering, expansion and inverse normalization

The root convention is the complete `risc0-core 3.0.2` forward table,
pinned by [Cargo.lock](../Cargo.lock):

```text
q = ROU_FWD[l] = 137^(2^(27-l)) mod 2013265921.
```

The certificate checks all 28 table entries and their orders and square
relations. A different primitive root would define a different output
convention and is not silently substituted.

For the native forward operation, an input of length `n=2^k` stores
coefficient `j` at `bitreverse_k(j)`. The bridge gathers that coefficient
while applying its input chirp. With `e` expansion bits, set `m=n*2^e`.
This gives exactly the native operation that repeats each shorter
bit-reversed coefficient `2^e` times and skips the first `e` DIT stages.
The bridge's variable operand remains length `n`; its fixed operand has
length `m`. It does not need to calculate a dense variable product of
lengths `m,m`.

For a complete inverse, use `q^-1` in the same construction, multiply the
natural-order output by `1/m`, and store the coefficients in the required
bit-reversed order. The implementation in the certificate combines this
normalization with the final diagonal. The **forward** ledger below does
not include inverse normalization and must not be quoted as an inverse
cost. Inverse correctness is checked independently against the normalized
dense DFT and by native forward/inverse round trips.

## 3. A finite application budget for the missing primitive

Count field additions, subtractions and multiplications equally. Assume
the chirp constants and the fixed-product plan are already prepared.
The arithmetic comparator is the repository's cached
[`NativeNtt::forward_dit`](../src/radix4.rs), which uses precomputed twiddle
tables and skips unit twiddle multiplications. It is **not** the operation
schedule of unmodified `CpuHal`, whose kernel also updates its running
twiddle values during application. For `n=2^k`, `m=n*2^e`, and `m>=2`,
this cached forward schedule uses

```text
native additions       = k*m
native multiplications = k*m/2-n+1.
```

The latter count omits identity twiddles, including the skipped expansion
stages. The independent radix-two reference in the certificate counts
these operations while executing the small oracles. It checks the
cached comparator's arithmetic schedule; matching native outputs does
not equate that schedule with the original `CpuHal`'s operation count.

In the bridge, only the `k=0` input chirp coefficient is one; only the
`j=0,1` output chirp coefficients are one. Indeed, for a power-of-two
root order `m`, divisibility of `u*(u+1)/2` or `u*(u-1)/2` by `m`
requires its even factor to be divisible by `2m`, apart from a zero
factor. In the stated index ranges no other even factor is that large.
Skipping those unit multiplications gives

```text
input diagonal multiplications  = n-1
output diagonal multiplications = m-2
fold subtractions               = n-1
extra application operations    = m+2*n-4.
```

The certificate counts the executed unit-skipping scalings and fold
subtractions separately from its quadratic product oracle, and checks
these formulas on every tested input length and expansion.

Write `C(n,m)` for the full application cost of an actual length-`n`
variable operand times the fixed length-`m` kernel, producing the ordinary
product. The following necessary comparison for this declared bridge is
also sufficient at the level of these counted field operations:

```text
C(n,m) < k*m + (k*m/2-n+1) - (m+2*n-4).
```

The bound is strict. A product that merely equals the right-hand side
does not save. It is a comparison budget, not an assertion that a circuit
meeting it is available.

| Input n | Output m | Native total operations | Bridge work outside product | Product cost must be strictly below |
| ---: | ---: | ---: | ---: | ---: |
| 8,192 | 8,192 | 151,553 | 24,572 | 126,981 |
| 8,192 | 32,768 | 630,785 | 49,148 | 581,637 |
| 65,536 | 65,536 | 1,507,329 | 196,604 | 1,310,725 |
| 65,536 | 262,144 | 6,225,921 | 393,212 | 5,832,709 |
| 262,144 | 262,144 | 6,815,745 | 786,428 | 6,029,317 |
| 262,144 | 1,048,576 | 28,049,409 | 1,572,860 | 26,476,549 |

These are forward application counts. They exclude root/chirp construction,
kernel preprocessing, coefficient gathering, output reordering, copies,
allocation and memory traffic. A timed candidate must include those costs
under its actual warm/fresh boundary. Equal field-operation counts do not
imply equal running times.

The three stored chirp vectors have lengths `n,m,m` before any sharing or
recomputation. Their combined payload is `n+2m` field elements, apart from
the singleton. The chosen fixed-product algorithm determines additional
plan/workspace requirements. No memory bound for the paper's missing fast
primitive follows from the quadratic oracle's allocation behavior.

## 4. What this changes, and what remains missing

The [initial Newton control](method.md) applies two triangular Toeplitz
maps. This bridge reduces the complete forward Fourier map to one fixed
ordinary product and two diagonals, with an explicit fold. Its rectangular
form covers the actual expanded-evaluation contract, so a future fixed
convolution candidate can be checked against concrete native budgets.

The [paper's fixed-convolution corollary][fixed-convolution] is the relevant
consumer interface: after specializing one operand, its result is a
linear circuit over the same field. For `n<=m`, zero-padding the shorter
operand establishes applicability of the length-`m` result, although a
practical candidate should account for the support it actually uses.

A faster Walsh tensor transform alone does not provide this fixed-product
primitive. The paper's polynomial packing, synchronized layers, shorter
products and associated costs remain substantive dependencies. Replacing
the product with ordinary NTTs also does not inherit the paper's improved
exponent. No admitted finite template, fast product, prover integration,
runtime gain or proof-size reduction is established by this certificate.

## 5. Reproduction

```sh
python3 scripts/paper_chirp_bridge_check.py > results/paper-chirp-bridge.json
```

Run without `-O`; the script rejects disabled assertions. It uses only the
Python standard library. It checks all basis vectors through length 64
against both a separately executed native radix-two reference and dense
DFT, normalized inverse round trips, three additional synthetic vectors
per complete-transform length, and all basis vectors through input length
32 with twofold and fourfold expansion. It also checks 1,089 integer
exponent identities, the full native root chain and 135 negative-period
identities through the maximum root order. Large ledger entries are
integer formulas, not allocated arrays.

The [raw report](../results/paper-chirp-bridge.json) records the executed
script's SHA-256, repository HEAD at generation and the pinned paper
revision. HEAD is generation provenance, not an assertion that the script
was already committed there. The SHA-256 identifies the actual program.
No account, machine-path or host information is collected.

[fixed-convolution]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/packing.tex#L400-L412
