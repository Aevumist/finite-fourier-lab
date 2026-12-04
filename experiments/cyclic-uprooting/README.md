# Direct cyclic consumer: finite-field Walsh uprooting

This is a distinct cyclic-consumer experiment, not a modification of the
persistent-pencil rank model. It adapts Josh Alman and Kevin Rao,
[Faster Walsh-Hadamard and Discrete Fourier Transforms From Matrix Non-Rigidity](https://arxiv.org/abs/2211.06459)
(2023), to the BabyBear field. The motivation is to bypass the generic
polynomial packing, extension, jet and chirp consumer chain for the
[pinned 2026 finite Fourier paper](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026).
The 2023 factorization is not a new result of the 2026 paper, and no
saving Walsh template of that paper is implemented here.

## Exact factorization

Work in F_p, p=2013265921, with the order-2^27 root 137 and its powers.
For M=4q, let w have order M, i=w^q. Split the natural coefficient
vector into the even part E_j=x_{2j}, B_j=x_{4j+1}, C_j=x_{4j-1 mod M}.
The cyclic shift in C makes its twiddle w^{-j}, not w^{3j}.
Replace B,C by B+C,B-C before the smaller transforms. For their
transformed outputs b,c and even transform a, write

    r=(w^j+w^{-j})/2, s=(w^j-w^{-j})/2
    u=r*b_j+s*c_j
    v=i*s*b_j+i*r*c_j
    y_j=a_j+u, y_{j+2q}=a_j-u
    y_{j+q}=a_{j+q}+v, y_{j+3q}=a_{j+q}-v.

These identities follow by expanding the even, +1 mod 4 and -1 mod 4
terms of the DFT. Recursively move the B+C,B-C butterflies before the
remaining split-radix network. If P denotes the preprocessor, then
P_M x concatenates P_{M/2} E, P_q(B+C), P_q(B-C), with P_1 and P_2
identity. Linearity of P_q makes the latter two branches a direct sum
of doubled Walsh blocks H_2 tensor H_h whenever P_q has block H_h.
The even branch retains its blocks. Thus P_M is a direct sum of
independent unnormalized Walsh blocks with explicit input and output
permutations, followed by the residual network T_M. The script executes
those blocks, not a recursive NTT disguised as Walsh. A future exact
Walsh algorithm could replace the block computations without changing
T_M. For expansion, zero coefficients are propagated as structural
zeros, not identified by testing secret/input-dependent values.

At j=0 the odd combination is u=b, v=i*c. At j=q/2 (when q is even),
s=i*r; reuse two products e=r*b, f=s*c to form u=e+f and v=f-e.
The generic j uses four scalar products and two sums before four
output additions. All coefficients are fixed, including i*s and i*r.
Inverse uses w^{-1} and the final inverse-length normalization.
No floating-point arithmetic, complex-number operation weights or
approximation is used.

## Exact arithmetic ledger

The comparator is an independent cached-twiddle radix-two DIT reference
with natural input/output (internal bit reversal). For n=2^k coefficients,
M>=n, it skips the known-zero initial stages by duplication, and skips
unit twiddles. It counts k*M additions/subtractions and k*M/2-n+1
multiplications, plus M for inverse normalization when applicable.
This is the repository's cached native arithmetic model, not a timing
or a claim of running the Rust HAL in this experiment.

For fully populated length 2^k, let A_k,S_k,H_k count residual-network
additions/subtractions, residual scalar products and Walsh additions.
A_0=S_0=H_0=0, A_1=2, S_1=H_1=0. For k>=2, q=2^{k-2},

    A_k=A_{k-1}+2*A_{k-2}+6*q-2
    S_k=S_{k-1}+2*S_{k-2}+4*q-3-2*[q>=2]
    H_k=H_{k-1}+2*H_{k-2}+2*q.

There are no other unit or zero coefficients among the generic r,s,i*r,i*s:
r(t)=+/-1 requires t=+/-1, s(t)=+/-1 requires t=+/-1 +/-sqrt(2).
The four latter candidates are checked not to lie in the order-2^27
subgroup. Multiplying t by i exchanges r and s up to i. The only zero
cases require t^2=+/-1. The selected j range excludes all such cases
except j=0. The exact recurrence screen covers k=2..27, without allocating
those large arrays. From k=9 through k=27, A_k+S_k already exceeds the
entire cached reference, even if all Walsh blocks cost zero. This is
a budget rejection for this unscaled residual schedule under equal
unit field-operation weights, not a general FFT circuit lower bound.

## Executed results

Run from the repository root:

    python experiments/cyclic-uprooting/check_uprooting.py

Uses only the Python standard library. All 252 small basis-vector cases
(n=1..32 powers of two, expansion factors 1,2,4, plus unexpanded inverse)
match a dense finite-field DFT and the independent DIT. Both source and
destination address partitions are checked. Five large deterministic
synthetic cases match the independent DIT entry by entry. The JSON
records separate addition, multiplication and negation counts, block
size and input-support histograms, and the exact recurrence screen.

| n -> M | Reference | Walsh | Residual | Total | Budget if Walsh were free |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8192 -> 8192 | 151553 | 33678 | 157472 | 191150 | -5919 |
| 8192 -> 32768 | 630785 | 79492 | 717253 | 796745 | -86468 |
| 65536 -> 65536 | 1507329 | 334962 | 1587431 | 1922393 | -80102 |
| 65536 -> 262144 | 6225921 | 810710 | 7048760 | 7859470 | -822839 |
| 65536 inverse | 1572865 | 334962 | 1652967 | 1987929 | -80102 |

The last column is reference minus residual, not actual savings.
In the largest expanded case the residual needs a reduction greater than
822839 operations (11.67% of residual) even with zero-cost Walsh; the
actual executed total is 26.24% above the reference. Its largest Walsh
block has just 512 entries (9 axes). Even the full length-2^27 case has
at most 2^13 entries in one block, since only the quarter-length branch
doubles the Walsh block dimension. This directly constrains finite
template placement, independently of the residual arithmetic rejection.

## Interpretation and continuation

This exact alternative bridge removes the need for generic polynomial
multiplication in the identity, but does not remove the need to reduce
the residual twiddle network. A faster Walsh implementation alone cannot
make this specific schedule arithmetically cheaper at the tested scales.
Do not tune the prior grouped-rank model to fit these blocks or treat
the hypothetical zero-Walsh scenario as an executed algorithm.

A new residual factorization, selective/hybrid uprooting with a complete
end-to-end budget, or a direct cyclic geometry would be needed to reopen
this consumer. A saving finite Walsh template remains a separate open
requirement. These are research directions, not implemented improvements.
Operation weights, setup, address/index generation, memory traffic and
allocation are excluded from the counts; no wall-clock, recursive
saving, HAL integration, complete STARK or production proof-speed claim.
No Rust, dependencies, lockfile or earlier acceptance evidence changed.
