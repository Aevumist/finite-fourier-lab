# A costed Walsh-to-cyclic bridge

A faster Walsh transform cannot replace a cyclic NTT by changing ordering or
normalization. This note gives an exact bridge to the repository's native
butterflies and counts its additional work. For blocks of six or more bits,
the displayed corrections alone require more additions than the original
cyclic transform. This rejects this schedule, not every possible bridge or
Fourier circuit. No timing or proof-speed result is claimed.

## Why a native stage is not a large Walsh tensor

The [native forward loop](../src/radix4.rs) applies
`(a,b) -> (a+w*b,a-w*b)` on independent pairs. Let `H_s` be the two-point
Walsh operation on address bit `s`, and `D_s` its twiddle diagonal. A complete
`g`-bit native transform is

```text
T_g = (H_(g-1) D_(g-1)) ... (H_1 D_1) H_0.
```

The certificate uses the exact forward roots of the pinned `risc0-core 3.0.2`
dependency: `ROU_FWD[k] = 137^(2^(27-k)) mod 2013265921`. It checks all
28 entries against that dependency's root table. Choosing another primitive
root would validate a different Fourier convention, even if its own dense
DFT comparison passed. The dependency version is recorded in
[Cargo.lock](../Cargo.lock).

The twiddles depend on lower address bits. They cannot simply be moved past
the lower-bit Walsh operations to collect one tensor transform. The distinction
also survives arbitrary row/column permutations and scalings: Walsh matrices
have only `+1` and `-1` as nonzero two-by-two cross-ratios, while a cyclic
Fourier matrix of order greater than two has a cross-ratio equal to its
primitive root.

The paper's [shear lemma][layers] accelerates `U^tensor(j)`, with
`U=[[1,1],[0,1]]`. A native butterfly layer supplies a direct sum of two-point
blocks, hence `j=1`, regardless of the number of independent pairs. Tensoring
operators across axes is different from batching independent input rows.
The [HAL](../integration/src/hal.rs) batches independent polynomials and keeps
the native ordering.

## An explicit bridge without jets or an extension

Define `R_s=H_s D_s H_s^-1`. The earlier native stages use only lower bits,
so they commute with `H_s`, giving
the following identity, derived here from the native stage factorization:

```text
T_g = R_(g-1) ... R_1 H^tensor(g).

R(w) = (1/2) [[1+w, 1-w], [1-w, 1+w]]
t = ((w-1)/2) * (a-b)
(a,b) <- (a+t,b-t).
```

Each nonidentity correction costs three additions/subtractions and one
multiplication by a precomputed constant. Unit twiddles need no correction.
The complete bridge uses one Walsh transform on the original array, no
additional address dimension, and constant scalar scratch outside the Walsh
implementation. Its constants must be prepared or cached; these are not
claims about the verifier's Python allocation behavior.

For the inverse, use reciprocal twiddles in reverse stage order, then apply
the normalized Walsh transform. The native inverse's normalization remains
part of the operator.

For `n=2^g`, the native transform has

```text
M_g = (g-2)*n/2 + 1
native:       g*n additions + M_g multiplications
bridge:       Walsh work + 3*M_g additions + M_g multiplications.
```

These are forward application counts with all twiddle and correction constants
already available. Constant preparation, indexing and memory traffic are not
included. Addition and subtraction each count as one field operation.

| Bits | Native additions | Correction additions | Remaining Walsh operation budget |
| ---: | ---: | ---: | ---: |
| 2 | 8 | 3 | 5 |
| 3 | 24 | 15 | 9 |
| 4 | 64 | 51 | 13 |
| 5 | 160 | 147 | 13 |
| 6 | 384 | 387 | -3 |
| 13 | 106,496 | 135,171 | -28,675 |
| 18 | 4,718,592 | 6,291,459 | -1,572,867 |

The multiplication counts match, so the negative budget for every `g>=6`
holds even with free Walsh arithmetic: `3*M_g-g*2^g=(g-6)*2^(g-1)+3>0`.
This algebraic comparison applies whenever the required root exists; it is
not an extrapolation from the bounded oracle cases.
The paper's nontrivial binary template
has `A=2*(m+D-1)>=6`, since `m>=3` and `D>=1` [in its query construction][kernel].
Every positive child width would need `g=A*f>=6`, so it cannot fit a
favorable block of this bridge. Walsh row mixing,
padding, scalar operations, workspace and data movement would add work.

## Grouped stages and expanded evaluation

Grouping `g` stages beginning at bit `b` produces a cyclic `2^g` transform
on each strided fiber after the boundary diagonal

```text
x_i <- omega_(2^(b+g))^(j*bitreverse_g(i)) * x_i,
```

where `j` is the fixed value of the lower `b` bits. The phase exponent follows
by multiplying the boundary factor from each group
bit `i_r`: their common-root exponent is
`j*sum_r(i_r*2^(g-r-1))=j*bitreverse_g(i)`.
Across `N` entries, the
internal corrections use `(g-2)*N/2 + N/2^g` multiplications, and the boundary
uses `N*(1-2^-b)*(1-2^-g)`. Their sum is exactly the original group's twiddle
count `g*N/2-N/2^b+N/2^(b+g)`. The same addition budget applies at every offset.

The HAL's fourfold expansion repeats each coefficient four times and skips
two stages. One may Walsh-transform the `n` input entries before repetition,
then correct the `4n` output entries. For `n=2^k`, the native expansion uses
`4*k*n` additions; corrections alone use `3*(2*k*n-n+1)`. At `k=13` these are
425,984 versus 614,403; at `k=18`, 18,874,368 versus 27,525,123.

## Making the shear conversion explicit

The paper proves existence of a finite four-coordinate word and tensors it;
it does not price that word as one Walsh call. A Fourier letter in its
`r`-fold tensor power has `t`-bit Walsh blocks with multiplicity
`binomial(r,t)*2^(r-t)`, for `0<=t<=r`. Thus a `j`-bit tensor shear in that
construction offers Walsh blocks of at most `floor(j/2)` bits [from the
displayed proof][layers].

For odd `j`, one remaining `U` factor is applied separately. The report's
block multiplicities describe the four-coordinate word's tensor component;
they do not include the work of that remaining factor.

An explicit BabyBear specialization, derived and checked here, is

```text
U = D0 H D1 H D2 H D3
D0 = diag(3/8,-5/8), D1 = diag(1,2)
D2 = diag(1,1/3),    D3 = diag(1,4/5).
```

Tensoring uses three full Walsh transforms and four diagonal layers, with
no extension. Ordinary `U^tensor(j)` costs `j*2^(j-1)` additions. Even ignoring
the diagonals, the three-Walsh route needs each Walsh to cost less than one
sixth of ordinary Walsh arithmetic. This does not create a large tensor
shear inside a native butterfly layer.

## Reproduction and limits

Run the standard-library verifier without Python's assertion-disabling `-O`
(the script rejects that mode):

```sh
python3 scripts/paper_cyclic_bridge_check.py > results/paper-cyclic-bridge.json
```

The [script](../scripts/paper_cyclic_bridge_check.py) checks every basis vector
through 64 points against a dense cyclic DFT with native bit-reversed input,
the inverse, expanded evaluation against a dense DFT, twenty grouped-stage
synthetic-vector fixtures, and the
explicit shear word. The [report](../results/paper-cyclic-bridge.json) records
the script SHA-256, repository HEAD at generation and pinned paper revision.
Repository HEAD is provenance, not an assertion that the script was already
committed at that revision; its SHA-256 identifies the exact executed file.

These are exact identities and arithmetic ledgers for the displayed schedules.
They are not a lower bound on all bridges, a minimum arithmetic count, or a
wall-clock comparison. A different fused correction circuit or global
reduction needs its own complete cost and correctness evidence.

[layers]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/layers.tex#L20-L104
[kernel]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex#L48-L74
