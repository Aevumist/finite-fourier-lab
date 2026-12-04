# A costed binary-carry deformation bridge

This note gives an exact bridge for cyclic and ordinary **convolution** through
a triangular algebra deformation. Its bounded certificate passes, but the
declared ordinary implementation uses more arithmetic than the comparison
convolution. It is not a fast cyclic NTT, a saving tensor template, or a
proof-time result. No novelty claim is made.

The pinned manuscript's [one-parameter deformation][deformation] and
[mixed-radix packing][packing] motivate the experiment. The triangular
binary-carry relations below are the candidate analyzed here; the cited
manuscript does not assert this particular construction. Its split endpoint
has coupled roots, so the manuscript's independent-binomial monomial changes
of basis cannot simply be reused.

## 1. Exact algebras and an untruncated degree bound

Let `N=2^k`, `k>=1`, over a field `K` of odd characteristic. Define

```text
A(t) = K[t][Y_0,...,Y_(k-1)] /
       (Y_i^2 = 1-t+t*Y_(i+1) for 0<=i<k-1, Y_(k-1)^2=1).
```

Adjoining variables from the last one downwards gives a tower of monic
quadratic extensions. Thus the squarefree monomials `Y^a`, with binary
exponents `a_i`, form a free `K[t]`-basis of size `N`.

At `t=0`, the algebra is the group algebra of `(Z/2)^k`, diagonalized by a
Walsh transform. At `t=1`, the map `Y_i -> X^(2^i)` identifies it with
`K[X]/(X^N-1)`.

In a product of two squarefree monomials, a variable's exponent starts at
most two and receives at most one carry from the preceding variable. Reduce
in increasing index order. Each exponent is at most three, and its relation
is used at most once on each branch. Each of the first `k-1` relations adds
at most one to the degree in `t`; the terminal relation adds none. Every
output coefficient therefore has degree at most `k-1`.

For `k>=2`, the product `Y_0 * (Y_0...Y_(k-2))` attains the bound: choosing
every carry term produces `t^(k-1)*Y_(k-1)`, with no other branch reaching
that monomial. The `k=1` case has degree zero. Evaluating a literal truncated
product at `t=1` therefore needs height at least `k` to retain all these
coefficients. This statement concerns that truncation procedure, not other
ways to recover a product.

The certificate reduces all 5,460 basis products through `N=64` **without
truncating their coefficient polynomials**. It checks both endpoint products,
the degree bound and an attaining product. The degree check does not assume
the bound by discarding higher coefficients first.

## 2. The split evaluation is deformed

Over `K[t]/(t^H)`, recursively choose roots

```text
r_(k-1) = epsilon_(k-1)
r_i = epsilon_i*sqrt(1-t+t*r_(i+1)),    r_i(0)=epsilon_i.
```

Here every `epsilon_i` is `+1` or `-1`. Each lift is unique because its next
unknown coefficient has nonzero multiplier `2*epsilon_i`. Evaluation on
these `N` root tuples is invertible: its constant matrix is Walsh, which is
invertible in odd characteristic.

Call this evaluation `E_0(t)`. Its constant coefficient is Walsh; its higher
coefficients are not. A recursive evaluation of terms without and with
`Y_i` applies a butterfly

```text
(a,b) -> (a+u_i*b, a-u_i*b),    u_i=sqrt(1-t+t*r_(i+1)).
```

This is a `k`-stage circuit on jet entries with `Nk/2` butterflies. At the
height `H>=k` used below, its nonidentity twiddle count is

```text
M_k = sum_i 2^i*(2^(k-i-1)-1) = (k-2)*N/2+1.
```

One suffix at each node has all positive signs and gives twiddle one. Every
other suffix differs at an order below `k`, so it remains nonidentity at
this height. The same count holds for the cyclic-root lift at `t=1+z`
described next. An inverse uses inverse unit twiddles and can collect its
factors of two into one final normalization by `1/N`.

These twiddles are generally full jets. Replacing `E_0` with one ordinary
Walsh call would omit input-dependent work.

## 3. Both endpoint maps are paid

Take target height `r>=2` and use the [packing rule][packing]

```text
R=ceil(r/2), U=N/2, n<=R*U
coefficient index b+R*j -> z^b*X^j,    b<R, j<U.
```

Two occupied monomials have summed exponents below `r` and `N`, respectively.
There is no wrap in either target coordinate. Gathering by `b+R*j` gives
ordinary convolution.

At the return endpoint `t=1+z`, the carry relations are

```text
Y_i^2 = -z+(1+z)*Y_(i+1).
```

For `k>=2`, a diagonal scaling `Y_i -> u_i(z)*X^(2^i)` cannot map these to
the target cyclic relations modulo `z^r`: the nonzero constant-basis term
`-z` has no counterpart on the left. This is the obstruction to using the
manuscript's cheap monomial endpoint change for this particular tower.

For the executable BabyBear case, assume `N` divides `p-1`, where
`p=2013265921`. Let `F_N` be ordinary natural-order cyclic evaluation, and
let `E_1(z)` evaluate the carry variables at their unique lifted roots with
constant values `omega^(a*2^i)`. Then

```text
A_1(z) = F_N^-1 * E_1(z),       A_1(0)=I.
```

This is an algebra isomorphism from the deformed endpoint to the target
cyclic jet algebra. The constant evaluation matrices coincide, so both
`A_1` and its inverse exist modulo `z^r`. The certificate uses the forward
root chain of the locked `risc0-core 3.0.2` dependency, with top root 137;
the pin is in [Cargo.lock](../Cargo.lock). This choice fixes the evaluation
convention, without asserting that a new native transform was implemented.

The complete product algorithm is:

1. Apply `A_1^-1` to each packed input modulo `z^r`.
2. Choose each coefficient's degree-`<r` representative and substitute
   `z=t-1`.
3. Evaluate both lifts with `E_0(t)`, multiply the `N` pairs of jets, and
   invert `E_0(t)`.
4. Substitute `t=1+z`, retain coefficients below degree `r`, and apply `A_1`.
5. Gather the ordinary product coefficients.

The two lifted coefficient degrees add to at most `2r-2`; a reduced basis
product contributes at most `k-1`. Thus the product degree is at most
`2r+k-3`, and

```text
H=2r+k-2
```

retains every coefficient before translation back. This proves sufficiency
of the height, not minimality for every restricted input family.

At full packing capacity `n=RN/2`, the split volume is
`NH/n=2H/R` field coordinates per input coefficient. Taking `r` comparable
to `k` keeps this ratio bounded, but it is a substantial constant: the
`k=r=16` example uses `11.5n` split coordinates.

## 4. A complete ordinary application ledger

The small correctness oracle uses dense matrices. The cost test instead
charges a more favorable factored implementation: ordinary cyclic NTTs for
`F_N`, ordinary deformed butterflies for `E_0` and `E_1`, and explicit jet
arithmetic. It does not time either implementation.

| Component | Required application work |
| --- | --- |
| Two `A_1^-1` input maps and one `A_1` output map | `2r` forward and `r` inverse ordinary length-`N` NTTs; two inverse and one forward deformed transform at height `r` |
| Central product | Two forward and one inverse deformed transform at height `H`; `N` height-`H` jet products |
| Input translations | `2N` degree-`<r` translations by `-1` |
| Output translations | `N` degree-`<H` translations by `+1`, keeping `r` coefficients |
| Packing and gathering | Fixed copies/zero-fills and the explicitly counted coefficient additions below |

### Baseline, literal endpoints and known-zero planes

Use the ordinary radix-two application count

```text
M(q,L)=(q-2)*L/2+1,    L=2^q.
```

It excludes identity twiddles. For baseline length
`N0=next_power_of_two(2n-1)` and `q=log2(N0)`, a complete ordinary
convolution uses

```text
baseline additions       = 3*N0*q
baseline multiplications = 3*M(q,N0) + 2*N0.
```

The last `2*N0` pays one inverse normalization and all point products.
A literal full-height endpoint schedule uses

```text
endpoint NTT additions       = 3*r*N*k
endpoint NTT multiplications = 3*r*M_k + r*N.
```

Thus the comparison includes twiddle multiplication, normalization and the
baseline's point products; it does not mistake a butterfly-addition ratio
for a complete arithmetic ratio.

However, that full-height schedule performs avoidable ordinary transforms
on packed data. Each input occupies only `R` coefficient planes and the
target product occupies at most `s=2R-1` planes. Skipping known-zero planes
needs only `2R` forward and `s` inverse ordinary NTTs. With `Q=2R+s=4R-1`,
its endpoint count is

```text
supported endpoint NTT additions       = Q*N*k
supported endpoint NTT multiplications = Q*M_k + s*N.
```

This optimization follows directly from the packing support. The full-height
endpoint count must not be treated as a necessary cost of the bridge.
For even `r`, the highest target plane is also identically zero. Choosing
`r'=r-1=2R-1` preserves `R` and the ordinary input capacity while reducing
the lift height to `H'=H-2`. The report includes this smaller-height schedule
as well as the padded one; neither is asserted to be structurally minimal.

### Remaining arithmetic

For one declared dense schoolbook truncated product of height `h`, initialize
each coefficient with its first term and charge all remaining terms:

```text
J_mul(h)=h*(h+1)/2,    J_add(h)=h*(h-1)/2.
```

Use this primitive for unit-jet twiddles as well, without shortcuts for zero
or identity coefficients inside a nonidentity twiddle. The six deformed
transforms pay `3*M_k` such products at height `r` and `3*M_k` at height `H`.
Their inverse normalizations cost `N*(2r+H)` scalar multiplications. The
central point products pay a further `N` products at height `H`.

For dense Taylor translations with their unit diagonal copied, define

```text
T_minus = r*(r-1)/2
T_plus  = r*H-r*(r+1)/2
S       = 2*N*T_minus + N*T_plus.
```

The translations pay `S` additions and `S` scalar multiplications. Their
binomial constants are already available. At full input capacity the occupied
product rectangle has `(2R-1)*(N-1)` entries and `RN-1` output coefficients.
Gathering therefore pays `G=(R-1)*(N-2)` additions when the first contribution
to each output is copied. Packing itself copies and zero-fills, without field
arithmetic.

The complete declared full-height application totals are consequently

```text
additions = 3*N*k*(H+2r)
          + 3*M_k*(J_add(r)+J_add(H)) + N*J_add(H) + S + G

multiplications = 3*r*M_k + N*(3r+H)
                + 3*M_k*(J_mul(r)+J_mul(H)) + N*J_mul(H) + S.
```

These are exact counts for those chosen primitives, not optimal jet or
translation costs. They count field addition, subtraction and multiplication
equally. No wall-time ratio follows from that convention.

The known-zero-plane variant replaces only the ordinary endpoint terms:
subtract `3rNk` additions and `3rM_k+rN` multiplications, then add the
supported endpoint counts above. All other declared primitives remain the
same. It does not assume every possible support optimization has been found.

| k=r | Ordinary input length n | Complete baseline field operations | Literal full-height endpoint NTT operations | Endpoint NTT operations after zero-plane skips |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 512 | 45,059 | 69,656 | 44,047 |
| 12 | 12,288 | 2,179,075 | 2,555,940 | 1,646,615 |
| 16 | 262,144 | 44,302,339 | 73,400,368 | 47,710,239 |

After these skips, endpoints alone exceed the complete baseline only in the
third displayed case. The other two leave some budget for the remaining
work, so an endpoint-only rejection would be incorrect there. The complete
declared ordinary schedules still exceed the baseline by a wide margin:

| k=r | H | Full-height schoolbook schedule | Same schedule with supported ordinary endpoints |
| ---: | ---: | ---: | ---: |
| 8 | 22 | 1,752,958 | 1,727,349 |
| 12 | 34 | 97,992,534 | 97,083,209 |
| 16 | 46 | 3,787,267,054 | 3,761,576,925 |

Removing the unnecessary highest target plane for even `r` gives the
cheaper same-capacity cases below. These totals include the zero-plane
ordinary NTT skips and use the smaller `r'` and `H'` throughout the declared
jet, normalization and translation schedules.

| k | Reduced target height r' | Reduced lift height H' | Ordinary input length n | Complete supported schoolbook schedule |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 7 | 20 | 512 | 1,436,492 |
| 12 | 11 | 32 | 12,288 | 86,019,448 |
| 16 | 15 | 44 | 262,144 | 3,437,893,988 |

This rejects these declared ordinary schedules in these cases. It does not
rule out other packing choices, fused endpoints, support optimizations or
different circuits.

### Setup, workspace and scope

The application ledger excludes root/table construction, indexing, copies,
zero-fills and memory traffic. A timed implementation must account for them
under its actual setup and execution boundary. No such benchmark is claimed.

Factoring the endpoints avoids storing dense endpoint matrices. The ordinary
butterfly proposal needs `O(N*(H+r))` fixed root and inverse-twiddle
coefficients and `O(NH)` working coordinates. The small oracle deliberately
uses `O(N^2*(H+r))` dense matrix coefficients instead. These two storage
models must not be conflated.

## 5. Reproduction and remaining requirement

```sh
python3 scripts/paper_carry_bridge_check.py > results/paper-carry-bridge.json
```

The [standard-library script](../scripts/paper_carry_bridge_check.py) rejects
Python's assertion-disabling `-O` mode. It checks all 5,460 untruncated basis
products through `N=64`, both multiplication orders for the small inverse
matrices, nonidentity twiddle counts, nine dense independent-input endpoint
cases, six complete packed ordinary convolutions, and the declared ledgers.
Large resource quantities are integer formulas, not allocated arrays.

The [report](../results/paper-carry-bridge.json) binds the script SHA-256,
repository HEAD at generation and pinned manuscript revision. HEAD is
generation provenance; it does not imply that the then-uncommitted script
already existed in that commit. Its SHA-256 identifies the executed file.

A successful continuation of this route needs a completely charged
input-to-product-to-output circuit that fits the comparison budget, including
the actual endpoint maps and deformed split twiddles. Fusion may help, but
these counts do not prove it is the only possibility. The constant term of
`E_0` being Walsh is not sufficient.

This identity supplies no improvement to the paper's charged predictor work.
The independent [prime-tensor requirement][kernel] still needs fixed
`A,W,sigma` with a strict saving for every child width `f`. Neither that
construction nor a prover integration is established here.

[deformation]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/packing.tex#L293-L369
[packing]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/packing.tex#L37-L67
[kernel]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex#L27-L43
