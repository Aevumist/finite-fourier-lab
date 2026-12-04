# Cyclic phase rigidity and shared-subspace certificates

Scope: exact finite-field mathematics and synthetic arithmetic experiments only. No wall-clock, prover, or zkVM performance claim. Baseline: `741fbc755246df63f0eee37627492e6e71d17592588ad7381bb23f83aa25ed2b`. Research motivation: OpenAI, *The logarithmic exponent of finite Fourier transforms*, November 24, 2026, pinned openai/math revision `3344da59991ed94f9ba711217b29c1d760badfa6`.

## 1. Cyclic phase is not a free Walsh wrapper

Write M=2^k, q a primitive M-th root in BabyBear, and F[j,x]=q^(jx). The cross ratio of rows j,j' and columns x,x' is q^((j-j')(x-x')). Row/column scalings cancel in this ratio; permutations only relabel it. For sets R,C of at least two distinct addresses, let a,b be the minimum 2-adic valuations of differences within R,C respectively. All cross ratios are signs if and only if a+b>=k-1. After normalizing by one row and column, the entries depend only on the parity of the divided differences, so a sign-compatible submatrix has rank at most two. This excludes literal invertible Walsh blocks of order greater than two extracted solely by row/column selection, permutations and diagonal scaling. It does not exclude intermediate mixing or general Fourier circuits. Exhaustive checks: 61,130 row/column subset pairs at M=4,8 (2,324 compatible).

For the fixed sign skeleton H[j,x]=(-1)^<rev_k(j),x>, define C=F .* H (entrywise product). The sign cancels exactly the bit products with total bit index k-1; higher products already vanish modulo M. Thus the top bit of each address is absent in C. The reduced M/2-square kernel is nonsingular: group its rows by least significant bit and columns by most significant bit. Its block matrix is [Z,Z; ZD,i ZD], where Z is the preceding reduced kernel, D=diag(q^x) and i=q^(M/4). Subtract the first column block from the second; both diagonal blocks are invertible by induction, starting at C_1=[1]. Hence for the first n<=M consecutive columns the rank is min(n,M/2).

Any decomposition into a sum of diag(a_l) H diag(b_l) with this same sign skeleton needs at least that many terms. More generally, with any single fixed sign matrix S, if rank(F .* S)=r, its entrywise square is F(q^2), of rank t=min(n,M/2). The symmetric products of a rank-one expansion give t<=r(r+1)/2. These bounds apply only to the indicated diagonal-sandwich model, not to arbitrary factorizations or different sign matrices per term. At n=65,536, M=262,144 the exact natural-skeleton rank is 65,536, and the arbitrary-fixed-skeleton bound is 362. These large ranks are formula evaluations, not dense allocations. Dense finite-field checks cover M through 512 (26 phase-rank cases, 51 random sign examples).

For the chirp h_j=q^(-j(j-1)/2), split j=a+L b with L=2^s and U=M/L. The L-by-U reshape is diagonally equivalent to the Vandermonde matrix q^(-L a b), giving exact rank min(L,U). The 36 small digit cuts confirm the identity. At M=262,144 the balanced cut has rank 512. This is an obstruction to a low-rank separable chirp wrapper, not a lower bound for general convolution.

## 2. Rank-one hubs and shared corrections

Exact rank-one agreement counts (cyclic vs. Walsh): order 2: 3 vs. 3; order 4: 10 vs. 12; order 8: 30 vs. 42. A matched edge between row and column scalars has product in the root subgroup. Within each connected component gauge the row/column factors into that subgroup without losing any matches; zero factors can be replaced with nonzero ones. Then set the first row exponent to zero by gauge. For the cyclic square, column translation also sets the second exponent to zero. Enumerate the remaining exponents and take the most frequent matching exponent independently in each column. The order-8 cyclic search enumerates 262,144 assignments; the order-8 Walsh search enumerates 128. For the cyclic square, each pair of rows shares at most gcd(j-j',M) matched columns; summing gives sum_x binomial(matches_x,2)<=k M^2/4. The overlap bound and exact maxima are distinct.

A literal separate hub sum plus independent nonzero corrections costs at least M-1+number_of_residual_entries additions for the full-support rank-one witness, before any scalar operations. Sharing may evade that particular floor. An executed deterministic pair common-subexpression eliminator (not globally optimal) evaluates both direct and hub-repair circuits, verified against the dense cyclic kernel on every basis vector and four synthetic vectors per size. The order-8 direct CSE takes 34 logical field operations and hub CSE takes 66 (cached radix-two arithmetic reference: 29). Order-4 costs are 10,16,9 respectively. No strict saving here.

## 3. Stronger independent Walsh arithmetic control

The H8/2 circuit is adapted from Jacob Sussman's [scaled 20-operation circuit](https://github.com/jacobalansussman/wht-fewer-operations/blob/bbb7f830d8c5612465a9922ace566750ce6d09d2/tools/circuits/fast/wht56/circuits/h8_half_20ops.txt), Copyright 2026 Jacob Sussman, Apache-2.0. The `half8` function reexpresses that published circuit in modular vectorized Python with different temporary names. See the accompanying attribution and license. It uses 19 additions/subtractions and one halving. This is a third-party constant-size construction, not an implementation of the 2026 paper's strict recursive template.

Tensor g=floor(f/3) scaled radix-eight stages with f mod 3 radix-two stages. Accumulate the uniform scale and apply the final factor once. For n=2^f, count n*(19g/8+f mod 3) additions and n*g/8 scalar multiplications plus n multiplications if final normalization is nontrivial. The local circuit passed every basis vector; both normalized and unnormalized full transforms match independent butterfly outputs on two synthetic rows at each of 11 sizes through 262,144. Counts per vector:

| n | ordinary WHT | scaled circuit | saving | normalized ordinary WHT | normalized scaled circuit | saving |
|---:|---:|---:|---:|---:|---:|---:|
| 65,536 | 1,048,576 | 950,272 | 9.375% | 1,114,112 | 950,272 | 14.706% |
| 262,144 | 4,718,592 | 4,194,304 | 11.111% | 4,980,736 | 4,194,304 | 15.789% |

Use as a stronger logical-Walsh baseline. No cyclic NTT or prover runtime gain follows. The preceding cyclic-uprooting experiment already established that even free Walsh cannot save its declared total count; substituting this circuit does not rescue that rejected schedule.

## 4. Coarsened label classes: partial escape from the grouped rank bound

In canonical alternating-plane coordinates (a,b,t), retain the sign identity (K_A .* B)+T(K_B .* B)T=2I, with B the diagonal-one fitting matrix, zero on forbidden off-diagonal entries. Merge classes on each side by cosets of subspaces of dimensions h_A and h_B. A lifted plane B_c consists of vectors b+<c,b>z. For c in a coset c0+L the intersection of these planes is the lift of L-perp, of dimension d_B-h_B. This common subspace admits a shared partial Fourier prefix using paired bases. The remaining half-transform has h_B+1 axes; similarly for side A. If R_A and R_B are the sums of the ranks of the restricted fitting matrix over the coarsened groups, the declared charged-only schedule costs C=(h_A+1)R_A+(h_B+1)R_B per query-lane, excluding cache, free routes, and repair.

The row-sign matrix restricted to a coset has at most 2^h_A distinct rows. Using rank submultiplicativity for entrywise products and subadditivity across groups gives 2^h_A R_A+2^h_B R_B>=N. If both h<=1, this implies C>=N: pair-class merging cannot escape the charged-only floor. For larger merges this inference no longer holds.

For constant-weight triples on even D, incidence matrix M0 gives B=(M0 M0^T-J)/2 = M0(I-J/9)M0^T/2. M0 has full column rank D, the middle factor is invertible for these D, and each restriction rank equals the corresponding incidence restriction rank. Verify the sign identity and 1,204 coordinate-prefix grouping profiles in fixed symplectic bases, D=6,8,...,18. This is not a search over every possible grouping/basis. Examples retaining two cache axes per label:

| D | N | charged-only calls |
|---:|---:|---:|
| 10 | 120 | 102 |
| 12 | 220 | 148 |
| 14 | 364 | 202 |
| 16 | 560 | 264 |
| 18 | 816 | 334 |

These are exact rank-based cost profiles, not execution of a complete coarsened routed array program. In particular the ungrouped charged-only D^2 budget is even lower in these examples. They establish a restricted way to escape the individual-class inequality, not a full template improvement. Separate literal free endpoints still span D-1 directions per label per side. The D=10 profile, even ignoring repair, gives per-label floor 18+0.85m vs. direct m+9 (m<=18 for A<=27), so does not pass the declared native-scale budget. Other joint geometries are not ruled out. The remaining paper-derived target is a truly joint free-endpoint and repair circuit, not further isolated charged-rank minimization.

## Reproduction and gate

Use Python with NumPy 2.3.5, assertions enabled: `python check_rigidity.py > reproduced.json`. Compare with `result.json` (the script records its own SHA-256). All input fixtures are synthetic, deterministic and independent of application data. Counts charge field additions/subtractions, nontrivial scalar products and explicit negations equally, not memory movement, integer setup, or CPU cycles. The rank proof and cost profiles are restricted mathematical results. No strict all-width saving template, saving recursion, new cyclic NTT implementation, HAL integration, or end-to-end proving gain has been obtained. Previous validation is retained; no runtime Rust sources, dependencies or lockfiles are changed.
