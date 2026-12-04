# Joint Fano-line block routing and unbalanced character-frame predictors

Public synthetic finite-field research. Baseline: `352ab2904e7114c7fb2e7d4f932081e258c6a2c28202e3285a4806293f41fcac`. Motivated by the pinned [November 24, 2026 manuscript](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026), specifically `build/kernel.tex` and `build/repair.tex`, and the preceding [Lagrangian fusion](../lagrangian-fusion/README.md). These are new finite specializations, not the manuscript's general saving recursion. Neither full route beats direct Walsh. No timings, cyclic acceleration, or proof-speed claim.

## 1. Low degree does not imply low sign-edge rank

Let K_j be commuting normalized width-f Walsh involutions, j=1..7. Write q_j in {+1,-1} for their eigenvalues, z=product q_j, and s(q) for the three-bit syndrome (XOR of all j whose sign is negative). For a in F2^3, C_a={j:a dot j=1}; all nonzero C_a have weight four, their complements L_a are the Fano lines. The earlier eight-row predictor has p_beta=z(1-8[beta=s]). Across any sign edge, z changes sign and the syndrome changes by j. The two diagonal predictor matrices differ by nonzero entries 2z or -6z, so their difference has rank eight, for all 448 edges. This is also checked in the field, not inferred from degree. The auxiliary common product U, if present, also has full difference rank since every predictor value is nonzero.

In the ordinary common-eigenbasis model from [syndrome-predictor](../syndrome-predictor/README.md), flipping an individual query can alter a rank-r gate on r independent row channels by rank at most r. Telescoping gate differences bounds the final difference rank by the sum. Thus this original predictor alone already requires W calls per unresolved one-sided axis, even before repair. The result permits arbitrary constant row maps and additional work rows, but not general address mixing, which changes the eigenspaces. A genuinely different predictor or geometry is needed.

## 2. Whole cubic routing: block-valued fitting across lines and independent rows

Rather than execute three pencils, route the seven complete line products directly. Let D=8 be the active common kernel dimension, A=7+D-3=12 the local address dimension, and use five labels v=0..4 with the following distinguished coordinate triples in the common kernel:

    (0,1,2), (3,4,5), (0,1,6), (2,3,4), (5,6,7).

Two triples are disjoint exactly on the edges of the five-cycle C5. For label v and line l, permute the three local query axes of L_l to its distinguished triple, the five local auxiliaries to its complement, and the four remaining query axes to a fixed common spectator order. Call this coordinate map S_(v,l). The common raw kernel H_D acts only on the first D axes, so the diagonal block S_(v,l)^-1 H_D S_(v,l) is the raw line transform with all five auxiliaries. The mixed transfer S_(w,k)^-1 H_D S_(v,l) for v,w adjacent is also executable with the usual free endpoints: apply H on the destination triple at source (only source auxiliaries), then gather/scatter, and finally H on the destination complement (only destination auxiliaries). This applies even when k != l. The intersection of both neighbor triples at a source is cached once. All source and destination endpoint transforms are shared across line transfers, with output coefficients applied before accumulating destination contributions. The identity is a factorization of the same common H_D, valid at every positive width f, not an approximation or dense oracle.

Use d slots per label. A slot can be a line, or a (shift,line) pair with an independent input row associated to the shift. Let B be a block fitting matrix of size 5d: B_vv=I_d, B_vw=0 on distinct nonneighbors, arbitrary blocks on edges. A rank factorization of B sums slots into charged common-kernel channels and distributes them. Subtract the off-diagonal edge terms using the free transfers. The line signs are attached at destination; cross-shift terms cancel exactly as cross-line terms do. This changes the fitting problem from separate scalar ranks to the fractional/block fitting problem (related to the fractional Haemers bound), a distinct relaxation of the previous class-channel model. No novelty claim for the graph invariant itself.

### Exact five-cycle block-rank optimum

Over any field, factor B=X Y with rank r, X_v Y_v=I_d. Let U_v=image Y_v (dimension d). If v,w are nonadjacent, U_v and U_w intersect trivially, since X_v is injective on U_v and annihilates U_w. For adjacent vertices i,i+1, both U_i and U_(i+1) are contained in ker X_(i+3), of dimension r-d. Hence dim(U_i intersect U_(i+1)) >= 3d-r. The two adjacent intersections inside U_i have zero mutual intersection because its two neighbors are nonadjacent. Their dimensions sum to at most d. It follows that r>=ceil(5d/2).

For two slots per vertex, assign one to the preceding edge and one to the following edge. Each of the five edge channels computes the sum of its assigned slots. Its fitting contribution is a rank-one all-ones block on the two slots. This attains r=5. Repeat for floor(d/2) independent pairs of slots, and if d is odd add a three-clique-cover scalar channel family. The rank is exactly ceil(5d/2), compared with 3d for independent scalar fitting. The certificate checks the resulting matrices in BabyBear for d=1..16 and d=56. For seven lines the block rank is 18 rather than 21. Pooling all 7*8=56 line-and-shift slots at once yields rank 140 rather than 144 (eight separate rank-18 blocks) or 168 (eight separate rank-21 blocks). It achieves the arbitrary block-fitting optimum, not just a better clique partition for these slots.

The canonical mixed-line kernels are independent in the all-width model: for f>=4 assign distinct source query words 0..6; match the four ordered spectator words for a chosen pair of lines, and use three fresh words 7,8,9 on the destination active axes. Exactly the selected ordered line pair has spectator equality, and its active Fourier coefficient is nonzero. This proves independence of the 49 mixed-line kernels by one witness per pair (all checked). The argument allows arbitrary constant row coefficients on these maps; it does not establish independence for arbitrary address-dependent masking or other layouts. Since a uniform template must work for f>=4, constant cross-line coefficient cancellation cannot assume an unproved extra dependency. This is a mathematical witness, not an allocated f=4 full tensor.

### Full prediction and repair execution

For all eight shifts, compute P_beta=-U sum_(a!=0) (-1)^(a dot beta) K_(L_a), where U is the normalized five-auxiliary product. Candidate routes actually execute the charged channels and all free cancellations, not only diagonal terms. Rescale to the raw full-output normalization. Use the one retained check R=H_A(sum_beta x_beta)-sum_beta p_beta on each label, where p_beta is the already scaled prediction. Its error at each frequency belongs to exactly one shift. Apply the selector (1/8) sum_a (-1)^(a dot beta) K_(C_a) to R. The shared constructive prefix tree uses 21 subset calls per label, plus A for the check. No optimality of the repair tree is claimed. Correction is computed by actual row Walsh and the common normalization. Independent ordinary row-frequency factorization supplies the stronger non-routed predictor (complementary masks cost A calls per original row). Both its intermediate and final outputs, and those of all three routed schedules, match independent direct oracles.

| Full width-one workload, 163,840 independent entries | Predictor calls | Repair calls | Total calls | Logical field operations |
| --- | ---: | ---: | ---: | ---: |
| Direct target | - | - | 480 | 1,966,080 |
| Ordinary row-frequency predictor | 480 | 165 | 645 | 5,529,600 |
| Separate scalar line channels | 1,728 | 165 | 1,893 | 12,455,936 |
| Block channels across lines | 1,536 | 165 | 1,701 | 12,062,720 |
| Block channels across lines and shifts | 1,504 | 165 | 1,669 | 11,997,184 |

Full results use two independent seeds. All three routed variants use the same ten directed free label edges and 384 free child calls. The block-plus-shift variant has 40 directed cross-shift slot transfers. The exact optimum lowers total calls 11.83% relative to the independent scalar-line route, but the complete result is far above both strong ordinary and direct. The rank improvement alone is not a saving template.

### General coordinate-triple barrier for separate charged kernels and literal endpoints

For N labels with distinguished coordinate subsets of size b=3 in D coordinates, allow arbitrary fitting blocks of size d=7R, where R independent shift rows are carried per label. Orthogonality is disjointness. Some coordinate belongs to at least 3N/D labels. That label subset is independent in the free graph, so its block principal submatrix is identity, giving rank r>=3dN/D. Further, every source label with no outgoing off-diagonal block consumes d independent columns (supported only on its own block), and every destination label with no incoming off-diagonal block consumes d independent rows. At most r/d labels can be inactive on either side. With each active original row charged a full b-axis source endpoint and (D-b)-axis destination endpoint, a label-level activity bound requires **all R rows active**. For arbitrary block matrices some shifts may be inactive even though the label is active; use the stronger slot argument instead: if a (label,shift) has no off-diagonal contributions in its seven source slots, those seven columns have disjoint private support, hence there are at most r/7 such inactive original rows. Similarly for destination shifts. Thus the optimistic floor under the declared literal endpoints and separate full-D charged kernels is

    D*r + 3*(NR-r/7) + (D-3)*(NR-r/7)
      = D*NR + (6/7)*D*r >= (D+18)*NR.

This exceeds direct A*NR=(D+4)*NR before repair. The statement is for full slot identity fitting on the fixed coordinate maps, separate common charged transforms and literal source/destination endpoints on active rows. It does not cover non-coordinate distinguished subspaces, partial channels, address-dependent masks, or joint charged/free cancellation. It explains why optimizing more coordinate triple covers, even with arbitrary block ranks, is not the next useful task. Cross-characteristic non-coordinate block Gram geometries and nonclique fitting remain open.

## 3. Unbalanced four-character frame: a genuinely lower-rank cubic predictor

Change the predictor, not just the route. Use four independent rows, choose syndrome characters r=(0,1,2,4), and set v_i(q)=(-1)^(r_i dot s(q))=product_(j in C_ri) q_j. Let F=U product_j K_j and z its eigenvalue (include U when present). In the ordinary common eigenbasis define

    P(q) = z (I-v(q)v(q)^T).

The error F-P has rank one at every frequency. Since each v_i^2=1, the diagonal entries of P vanish. Each off-diagonal entry is -z v_i v_k, i.e. -U K_(L_(r_i xor r_k)). The six distinct pair differences of the four chosen characters give six cubic monomials. This is not the previous diagonal eight-row exceptional selector: the rank-one error is generally dense in the four rows. Its rank fraction is 1/4 rather than 1/8. Its eigenvalues are z on a three-dimensional subspace and -3z on one dimension. The frame vectors over the eight syndromes obey sum_s v(s)v(s)^T=8I; normalized, they form two orthogonal bases with cross inner products of magnitude 1/2. These are direct finite identities, not a claim that the earlier character distance bound is violated.

When a query j flips, v changes signs on a subset of rows of size g. Conjugate by diag(v) and write the sign matrix difference as z[2I-J-dd^T], with d containing the ±1 flips. This splits into two blocks 2(I-J_g), 2(I-J_(4-g)), which lose rank exactly when a block has size one. Four queries (j=1,2,4,7) split the rows 1:3; the other three split 2:2. Exact edge ranks are 3,3,4,3,4,4,3. All 128 predictor/error matrices and 448 sign edges are checked over BabyBear. The sum of necessary per-query ranks falls from 28 to 24 in this common-sign model (7 calls per row versus 6). This is a necessary bound, not a circuit achieving all 24.

### Rank-optimal two-rare-query joint operator

Factor P as D(I-J)V, V_i=K_(C_ri), D_i=F V_i. Remove two rare axes from both complementary boundaries. Relabel the four intermediate rows so that K_0 isolates row 0 and K_1 isolates row 1; write x0..x3 for their current inputs. The remaining central operator (with its overall negative sign) has outputs

    -(x1 + K1(x2+x3)),
    -(x0 + K0(x2+x3)),
    -(K1*x0 + K0*(x1+K1*x3)),
    -(K1*x0 + K0*(x1+K1*x2)).

Use u=x2+x3, compute a=K1*u, b=K1*x0, c=K1*x3, then d=K0*u, e=K0*(x1+c), g=K0*(x1+a-c). Output the four indicated sums. This uses three calls on each axis instead of four and attains the sign-edge rank lower bound for the two-query central map. All six possible pairs of rare queries pass the four row basis vectors and four sign combinations. The ordinary complementary boundaries on the other five queries and all auxiliaries are charged.

In the first normalized implementation, per-call normalization and signs cost more than the two-call reduction. Avoid this overhead exactly: multiply the singleton input rows by rho (rho^2=2^f) at their previous diagonal boundaries, leave the other two input rows unchanged, use the same formula with raw H instead of K and no middle negations, then divide singleton output rows by rho and the other rows by rho^2, attaching the minus sign in the next existing scaling. The algebra follows by expanding the four sums. No extra normalization inside the six child calls. The raw-scaled identity also passes all 96 two-query basis/sign cases. All width-f operations are actual strided butterfly calls.

### One-check full repair

Because v_0=1, retain only R=H_A x_0 - p_0, where p_0 is in raw full-target normalization. The exact remaining errors on rows i are K_(C_ri) R; no hidden full transform of the other rows is used in the candidate. The three nonzero masks share query 7, and two also share query 3. Apply this common prefix tree using nine child calls (all three masks normalized by the same rho^4). Check cost A plus nine. This produces the full four independent transforms. Moving the repair back through the entire factorization trivially cancels I-J back to I, giving direct Walsh, not a new saving. The experimental schedules execute the predictor and correction explicitly.

| A,f | Independent entries | Direct calls / ops | Ordinary full calls / ops | Raw fused full calls / ops |
| --- | ---: | ---: | ---: | ---: |
| 7,1 | 512 | 28 / 3,584 | 44 / 8,320 | 42 / 8,320 |
| 7,2 | 65,536 | 28 / 917,504 | 44 / 1,785,856 | 42 / 1,753,088 |
| 9,2 | 1,048,576 | 36 / 18,874,368 | 54 / 33,816,576 | 52 / 33,292,288 |
| 7,3 | 8,388,608 | 28 / 176,160,768 | 44 / 320,864,256 | 42 / 312,475,648 |

For A=7, the predictor **alone** now executes 26 child calls against 28 direct target calls, but full repair brings the count to 42. At width three, moving the normalizations to the boundaries gives an actual 8,388,608-operation reduction relative to the same frame's ordinary full schedule. The full program still requires 1.774 times the direct logical operations. The normalized-fusion control is also executed and is more expensive. All 15 complete runs (three schedules on five fixtures, including a second A=9 width-two seed) match both the independent literal cubic predictor and independent direct target. The construction and count formulas apply at all positive f, but full arrays have only been executed at the stated widths. No speedup or strict saving of the complete transform follows.

## 4. Whole-operator coefficient flattenings: a scoped optimum

One might attempt to fuse more central queries instead of two. For each central subset T of the seven query axes, retain the ordinary complementary boundaries on the rest. In the central map, require each selected query to appear in one contiguous stage, allowing arbitrary constant row maps, arbitrary intermediate row width, and arbitrary stage order. Use its multilinear coefficient tensor: the entry at output i,input k and monomial mask S is the coefficient of that mask in D_T(I-J)V_T. Fix a cut with preceding axes L, current query j, following axes R. Flatten the coefficients of the terms containing j into a matrix with rows (output,monomial in R) and columns (input,monomial in L). If the j stage uses r_j child calls, its q_j coefficient matrix has rank <=r_j. Past and future maps have no q_j dependence; the derivative flattening factors through that rank-r_j matrix. Therefore r_j is at least the exact rank of this flattening. This bound applies even when the central stage itself introduces or drops work rows.

The checker ranks 5,103 exact flattenings and uses subset dynamic programming over all 128 choices of T and all their orders (not a random search). Add W calls for each unselected axis, as required by the declared complementary boundary schedule. The minimum lower bounds for central subset sizes 0..7 are

    28, 27, 26, 26, 26, 26, 27, 28.

The actual two-rare-axis construction attains the best floor of 26. Fusing more axes only into one-pass central stages cannot improve this particular whole predictor below 26, before repair. The bound does not cover repeated/interleaved query stages, changing the outer boundary maps, nonlinear mask control, non-coordinate address routing, or other predictors. For the target itself, the older common-sign rank conservation bound still charges >=A*W across prediction and repair. The next candidate must change their joint information routing; a 24-call predictor rank certificate is not proof that 24 calls can be attained or that a cheaper repair exists.

## Reproduction and scope

Use Python and NumPy 2.3.5, with assertions enabled. From this directory:

    OPENBLAS_NUM_THREADS=1 python check_block_route.py > block_reproduced.json
    OPENBLAS_NUM_THREADS=1 python check_frame_predictor.py > frame_reproduced.json

The final block result reproduced byte-for-byte. The final frame script completed with all outputs and the additional ordered-stage screen. The full array schedule had also completed before adding that screen, with matching ledgers; a second combined final run hit the execution limit and is not recorded as complete. Both final frame certificates were independently re-executed from the final source and exactly match the recorded certificate objects. Source SHA-256 hashes are in the reports. No failed or partial JSON substitutes for a complete report. All values are synthetic. The ledger counts executed field additions/subtractions, nontrivial scalar multiplications and explicit negations equally; it excludes integer index setup, copies, allocations, and independent oracle work. It does not measure peak RSS or wall-clock time. No runtime Rust source, dependency, or lockfile changed; earlier Rust acceptance is retained, not repeated for the standalone experiments.

No strict saving recursion, useful cyclic NTT implementation, HAL integration, new STARK measurement, or actual application proving-time result has been obtained. Keep these two changes in distinct categories: the block fitting improves an inferior route, while the unbalanced frame achieves a new partial predictor deficit but not a complete-transform deficit.
