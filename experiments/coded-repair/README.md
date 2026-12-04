# Coded Fano repair beyond single-image Fourier trees

Public synthetic finite-field research. Baseline: `b501d4f33e9fc71d0f79e64725ceac64171fe4cc1c2552824ee85aa8e0600f9e`. Motivated by the pinned [November 24, 2026 manuscript](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026), particularly `build/repair.tex`, and the [preceding Fano frame experiment](../fano-block-frame/README.md). This is an exact finite specialization, not the manuscript's saving recursion. **The new route lowers a correlated-image child-call count, not the full independent-transform arithmetic or elapsed time.**

## 1. The correlated-image problem

For seven commuting normalized width-f Walsh involutions K_j, index the axes by j=0,...,6, and define

    C_a = {j : a dot (j+1) = 1 over F2},   a in F2^3.
    t_a = K_(C_a) g,   K_S = product_(j in S) K_j.

Every nonzero C_a has weight four and C_a XOR C_b=C_(a XOR b). Here g is **one** arbitrary input array, not eight independent arrays. Generating the eight correlated images is the lift in the balanced Fano predictor's one-check repair. We charge one child call for a width-f Walsh along an entire row axis, and account separately for constant row maps. Field operations include all executed additions, subtractions, nonunit scalar products and explicit negations. No address-dependent assumptions on g are used.

The previous constructive monotone prefix tree used 21 child calls. Exact Steiner dynamic programming on the seven-dimensional binary cube gives optimum 20 for the eight balanced terminals, and 9 for the four unbalanced terminals (a=0,1,2,4). The recurrence for D[S,v] (minimum tree connecting terminal subset S and v) first merges two nonempty terminal subsets at a common vertex u and then minimizes D[A,u]+D[S\\A,u]+dist(u,v) over u and partitions; singleton costs are graph distances. An optimal tree splits at the first branch from v or a terminal, so this recurrence is exact. Reconstructed edges attain both minima. Independently, the checker compares the DP with enumeration of every connected candidate vertex set for all 128 terminal subsets containing zero in the three-cube. The new 20-edge tree has six-bit-depth path to one weight-four terminal (two extra calls along an axis cancel under normalized kernels); raw normalization pays the corresponding scale. It is not just another monotone prefix choice.

## 2. A lower bound that includes arbitrary single-image Clifford bases

The coordinate tree optimum also applies to a substantially larger declared model. Each live row is a single invertible Clifford image U g. Here Clifford means the normalizer (up to nonzero scalars) of binary address translations X(a) and signs Z(b) acting on a field-valued array. It is a linear-operator term, not an elliptic-curve or cryptographic security assumption. Work over the odd BabyBear field, which contains the required square root of two. Free stages may be monomial Clifford maps, copies and scalings. A paid stage applies one width-f Walsh on an f-bit address direction; arbitrary coordinate changes and cross-column Clifford mixing are permitted as compositions of the declared stages. Retaining and reusing intermediate images is allowed. This model excludes adding two different images into one stored row, non-Clifford arbitrary address maps, or independent-input mixing.

Let n be the total address-bit count, V=F2^(2n) with its standard nondegenerate alternating form, and Z the Lagrangian subspace of sign operators. An image U g determines L(U)=U^(-1) Z under the induced symplectic action. The distance between Lagrangians L,L' is n-dim(L intersect L'). A monomial Clifford map preserves Z, so changes L(U) by distance zero; a child Walsh on f bits changes it by distance f (at most f for compositions with free monomial maps).

There is a simple distance-nonincreasing retraction from all Lagrangians to a binary cube. Order symplectic coordinates X_0,...,X_(n-1),Z_(n-1),...,Z_0, so paired positions are reflected. Take leading-pivot positions of row echelon form. An isotropic subspace cannot have both reflected pivot positions i and 2n-1-i: the leading vectors at those positions have precisely one surviving paired term in their alternating pairing, a contradiction. A Lagrangian has n pivots, hence exactly one from each pair. Map it to the n-bit mask indicating the X pivots. This fixes the coordinate Lagrangians. For a subspace inclusion I subset L, every leading position in I is a leading position in L, so their pivot sets are nested. In particular L and L' share at least dim(L intersect L') pivots. Hamming distance of the retracted masks is at most the Lagrangian distance.

Select one predecessor for every computed single image and discard unused images, producing a rooted connecting tree. Map its nodes to the coordinate cube by the retraction, then expand edges into Hamming paths. The desired masks repeat the same seven-bit terminal across all f address columns (spectators are zero). Projection onto each of those f columns gives a connected graph containing the original seven-cube terminals. Sum their required Steiner lengths. The full graph's Hamming edge length is at least f times the corresponding seven-cube optimum, whereas each paid child call contributes at most f. Thus the balanced and unbalanced minima remain **20 and 9** for all positive f, even with cross-column mixed Clifford bases. This is an exact restricted-model lower bound, not a general bound on Fourier circuits.

The checker independently enumerates every Lagrangian in dimensions 2n=2,4,6,8 (3,15,135,2295), checks all adjacent pairs (35,418 in total), and verifies 3,756 additional exact pairs during public seeded symplectic walks on larger spaces of 7,14,21 coordinate pairs. These tests check the pivot/retraction implementation, not replace the proof.

## 3. Change the model: two coded helpers yield a 19-call circuit

Instead of storing a single Fourier image, permit a row to contain a **linear combination of distinct images** of g. The following straight-line program uses normalized K_j (axis numbers zero-based). All variables are derived from the same g.

    o0 = K0 g
    e = K1 o0; o3 = K6 e; o4a = K5 e
    t7 = K3 o3; t3 = K4 o4a
    e = K2 o0; o5a = K3 e; o4b = K6 e
    t5 = K5 o5a; t1 = K4 o4b
    e = K0 (o4a + o4b); o5b = K1 e
    a = K5 o5b                         = t0 + t2
    e = K4 (o5a + o5b)
    b = K0 K1 e                        = t1 + t3 + t6
    c = K3 K6 e                        = t1 + t4 + t6
    t0 = g
    t2 = a - t0; t6 = b - t1 - t3; t4 = c - t1 - t6

There are 19 actual K applications: one initial, four odd-to-even, seven even-to-odd, seven odd-to-root. There are two nontrivial input mixtures, and five decoding additions/subtractions. Every identity follows from K_j^2=I, commutativity, and the simplex-code mask identities. The construction was identified by a bounded quotient-graph search over binary support vectors; the published verification is over BabyBear and does not depend on characteristic-two arithmetic for the application data.

The executable uses the raw H_j=rho K_j, rho^2=2^f=w. Both mixed even rows are multiplied by 1/w immediately after their transform, so the ensuing odd cache has common scale rho^3 and every returned image has scale rho^4. Scale t0 by rho^4; decode with the same linear identities. There is no per-child normalization and no secretly free transform of an original row. A separate scalar oracle checks every one of the 128 sign assignments for f=1,...,7 (896 cases). All identities are algebraic and hold for every positive width, not just the checked sizes.

For input-row volume n_row, the exact arithmetic ledger of this isolated lift, returning all eight images with common raw scale, is:

| Route | Child calls | Add/sub | Scalar multiplication | Total logical operations / n_row |
| --- | ---: | ---: | ---: | ---: |
| Previous monotone tree | 21 | 21 f n_row | n_row | 21f+1 |
| Optimal single-image tree | 20 | 20 f n_row | 2 n_row | 20f+2 |
| Coded helpers | 19 | (19f+7) n_row | 3 n_row | 19f+10 |

The 19-call route is a strict child-call saving over **every** tree in Section 2, not a saving in field operations at the executed widths. Its declared equal-weight arithmetic first beats the 20-call tree for f>=9; even A=7 would then require at least 2^63 entries per input row, well outside practical execution. Do not interpret this extrapolated count as a feasible workload or measured performance.

## 4. Exact optimum within the coset-homogeneous linear-superposition model

Regard operator polynomials as vectors with monomial basis q^S, using q_j^2=1 and constant field coefficients. This is valid over the entire sign cube in the odd field. Let C be the eight-element binary simplex code in F2^7. A stored polynomial is **coset-homogeneous** if its support is contained in one coset of C. Linear mixing within a coset is allowed, and multiplication by q_j moves to the adjacent coset. The coded program above satisfies this rule, including its two mixed helpers. This model is distinct from the single-image Clifford model.

The quotient has 16 cosets, eight even and eight odd. Seven odd classes are neighbors of the root class C and have unique unit-mask representatives; one odd class is remote from the root. Each of the seven nonroot even cosets has exactly three unordered two-unit representatives, disjoint pairs of the seven axes. These facts are exhaustively checked on all masks.

Let a,b,c,d,e count respectively root-to-odd calls, odd-to-nonroot-even calls, nonroot-even-to-root-neighbor-odd calls, nonroot-even-to-remote-odd calls, and root-neighbor-odd-to-root calls. Generating all eight independent code monomials requires a>=1 and e>=7. For every root-neighbor odd vector, call its unique one-step return to the root its potential root image. Consider the evolving span of all actual root images and those potential images. A root-to-odd call adds a potential image already in that span; a return to the root adds an existing potential image. Only nonroot-even-to-neighbor calls can enlarge this span, by at most one dimension per call. Hence c>=7 as well.

Now enlarge the potential space further to include the three possible two-step root images of every nonroot even vector. When a new even vector comes from a root-neighbor odd class, its reverse-path image is already in the old potential space, so it adds at most two dimensions; one from the remote odd class adds at most three. Initially the potential span has dimension one, and at the end it must contain all eight target monomials. With at most 18 calls the previous inequalities force b+d<=3. If d=0, every odd-to-even input is from a neighbor and growth is at most 2b<=6. If d>0, then b<=2 and growth is at most 3b<=6. Neither suffices. Thus 19 is optimal for this homogeneous model. The proof is unaffected by arbitrary linear combinations of previously computed rows **within** a coset. It is not a proof for superpositions across different cosets, general address maps or multiple independent inputs.

## 5. A lower bound allowing arbitrary constant linear combinations

For the less restricted polynomial circuit, allow any mixture of monomials in each intermediate row. Let g_j count calls on query j. Specialize all variables outside a nonempty set S to +1. A call on an omitted variable is then a constant linear combination of existing rows, and each remaining call enlarges the available polynomial span by at most one dimension. The distinct projected terminal monomials are independent over BabyBear. Therefore

    sum_(j in S) g_j >= |{C_a intersect S : a is requested}| - 1.

For the balanced set all 127 nonempty subsets give inequalities. Exact integer enumeration of positive multiplicities (31,824 vectors through the first feasible total) gives minimum 18, with exactly seven feasible profiles, each assigning multiplicity two to a Fano line and three to its complement. This is a necessary bound, not a construction with 18 calls. Together with the verified 19-call upper bound, the arbitrary constant-linear-combination query model is within one call of resolution. The corresponding unbalanced four-image lower bound is exactly 9, matched by its prior tree. Merely allowing nonhomogeneous superpositions in that small frame cannot reduce its lift call count.

The previous common-sign rank-conservation bound still applies to the complete independent-input target, not just this correlated lift. Our new method changes the local representation; it does not yet change the necessary full-target rank flow. In particular a claim of a saving template would still require a genuinely joint predictor, address routing and repair whose total budget is below the direct target cost.

## 6. Complete arithmetic execution

The primitive executes the previous 21-call tree, exact 20-call tree, and new 19-call route on four identical-fixture comparisons, including a spectator axis and a width-three case with 16,777,216 returned field elements. All match an independent bit-partner Walsh oracle. The old balanced Fano predictor is then supplied as a common fixed input to both new repair schedules. Four fresh synthetic fixtures, including two independent seeds at A=7,f=2 and spectators at A=9,f=2, check the predictor against the literal cubic and both complete prediction/repair outputs against direct Walsh, all entry by entry.

| A,f | Independent input entries (full transform) | Direct calls / additions | Full 20-tree route calls / total field ops | Full coded route calls / total field ops |
| --- | ---: | ---: | ---: | ---: |
| 7,1 | 1,024 | 56 / 7,168 | 83 / 28,800 | 82 / 29,696 |
| 7,2 | 131,072 | 56 / 1,835,008 | 83 / 5,046,272 | 82 / 5,144,576 |
| 9,2 | 2,097,152 | 72 / 37,748,736 | 101 / 90,177,536 | 100 / 91,750,400 |

For the large isolated primitive at f=3, the 20-call tree uses 130,023,424 logical field operations; the 19-call route uses 140,509,184. At f=2 the optimum single-image tree itself improves on the previous 21-call tree in the executed arithmetic model. The 19-call result is important because it **escapes a proved structural lower bound**, not because the measured finite arithmetic is cheaper. The full program still loses decisively to direct, and no timing experiment or proof-performance improvement follows.

## 7. Reproduction and security boundary

Use Python with NumPy 2.3.5 and assertions enabled:

    OPENBLAS_NUM_THREADS=1 python check_coded_repair.py > reproduced.json
    cmp result.json reproduced.json

The raw JSON records the executed field ledger, source SHA-256, public seed values, exact correctness flags and all certificates. These operations are mathematical finite-field linear maps on public synthetic data. No elliptic-curve discrete-log or pairing dependency, new cryptographic primitive, security-parameter change, proof-system replacement or protocol modification is introduced. The Clifford-normalizer terminology is purely an algebraic statement about array operators. Correctness of an arithmetic kernel does not qualify the cryptographic security of any existing backend. Rust sources and dependency locks remain unchanged; prior acceptance is retained, not repeated for this standalone Python experiment.

Next target: exploit coded superpositions **across** previously separate address-routing channels, not just on the correlated error lift. The joint cost must include their pointwise mixing and reconstruction; a reduced child-call count alone is insufficient. The 18-versus-19 gap is a bounded open circuit question, not a reason to spend more effort tuning the old single-image tree. No strict complete Fourier template, saving recursion, useful cyclic NTT, HAL integration, actual runtime or new proving-time result is claimed.
