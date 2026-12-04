# Lagrangian caches and cross-side spectral fusion

Public synthetic exact arithmetic only. Baseline: `e9559f4e9416898c91a38e33c3960c27fc7472c3ddbb70a130de36833a7c8cd5`. Research motivation: the pinned November 24, 2026 manuscript [The logarithmic exponent of finite Fourier transforms](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026), specifically `build/kernel.tex` (common-coordinate routing) and `build/repair.tex` (prediction and repair). This is a new finite-field routing specialization, not an implementation of the manuscript's full saving recursion. No runtime or proof speedup is claimed.

## 1. A universal degenerate cache and exact free middle map

Use the normalized-query idea from the earlier one-sided experiment, but count raw Walsh operations here. Take even D=2r+2, with a nondegenerate binary symmetric dot product on the ambient D-dimensional space. Set e=e_0, z=all ones. The plane spanned by e,z is nondegenerate, and its orthogonal complement has a symplectic basis E_i,F_i (i=1..r), with E_i dot F_j equal to delta_ij and all other pairings within either list zero. In canonical coordinates (s,t,a,b), the form is

    <x,y> = s S + s T + t S + a dot B + b dot A.

Each odd label v has coordinates (1,t_v,a_v,b_v), with <v,v>=1. A local basis consists of v, e+(1+t_v)z, E_i+b_vi*z, F_i+a_vi*z. All but the first direction are orthogonal to v. Let lambda be the active distinguished query coordinate, and (s0,A,B0) the auxiliary coordinates. The corresponding ambient coordinate is

    s = lambda+s0,   a = A+lambda*a_v,   b = B0+lambda*b_v,
    t = lambda+(1+t_v)s+b_v dot a+a_v dot b.

These identities are columnwise over F_2; each coordinate holds f bits. Write inner products of two f-bit words as the bit parity of their AND. Linear combinations of words with binary coefficients are XORs. All spectator query axes remain unchanged. Input and output initially use the same label basis; at the end use its dual basis on output by a fixed auxiliary reindexing, independent of the active query. This recovers the ordinary one-sided H_D kernel on the diagonal. Unlike the earlier nondegenerate two-plane cache, the r-dimensional space spanned by the lifted E directions is totally isotropic. Degenerate subspaces are handled by summation coordinates and their dual frequencies, not by an invalid orthogonal projection.

For a free pair v,w with <v,w>=0, first Fourier transform the A coordinates at v to alpha. Shear B0 to B=B0+s0*b_w and transform s0 to nu. At w, use mixed coordinates (mu,eta,beta,E), with mu the active distinguished axis and eta the auxiliary line frequency. Put da=a_v+a_w, db=b_v+b_w. The middle transfer is the signed permutation

    lambda = eta + a_v dot beta
    alpha  = E + mu*db
    nu     = mu + a_w dot alpha
    B      = beta + lambda*db
    phase  = <lambda, da dot alpha> + <mu, da dot beta>.

Apply the destination line Walsh eta -> t0, undo E=e0+t0*b_v by a gather, and transform beta to the local A coordinate. This is exactly the ambient D-axis Walsh transfer from the input label basis of v to the same local basis of w. To verify algebraically, expand the ambient pairing. With global source s_x=lambda+s0, destination s_y=mu+t0, and the lifted coordinates above, summing A fixes alpha=b_y+s_y*b_v and the destination beta=b_x+s_x*b_w. The remaining phase is

    <s_x,mu> + <lambda,s_y> + <v,w><s_x,s_y>
    + <s_x,a_w dot alpha> + <s_y,a_v dot beta>
    + <lambda,a_v dot alpha> + <mu,a_w dot beta>.

For an orthogonal pair the third term vanishes; substituting s_x,s_y gives exactly the two line phases and the signed permutation above. No root extension or hidden normalization is needed. This raw D-axis identity works for every positive f.

The source line depends only on the destination slope b_w, not w's other coordinates or the active query. The destination line depends only on the source slope b_v, so contributions from all sources and all queries with that slope can be accumulated before taking it. Each of the r cache axes is paid once per label on each side, rather than repeated per edge. The line calls are the number of distinct occupied opposite slopes per label. These are literal full-row child calls, not operation counts for a dense matrix oracle.

## 2. A different circuit: cancel source spectral inverses at destination

Let I be a subset of the r symplectic pairs, h=|I|, and J its complement. Take H on the source B_I coordinates in addition to H_A. The source shear then only needs the high slope b_w,J, and the low slope b_w,I is realized by shifting the line frequency by b_w,I dot kappa, where kappa is the transformed B_I coordinate. Indeed, translating B_I by s0*b_w,I multiplies its Fourier coefficient by the sign (-1)^<s0,b_w,I dot kappa>. Thus one source line call serves all low slope variants in a fixed high-slope group. Do not invert this partial Fourier separately for each slope.

Expand that inverse (with scalar 2^(-hf)) in the previous middle map, then apply the destination H on A_I. Its sum forces the inverse frequency to

    kappa = A_I + t0*a_v,I + mu*da_I.

The factor 2^(hf) cancels the inverse normalization. Let K=A_I+t0*a_v,I and E=e0+t0*b_v. The destination's pre-line mixed coordinates are now (mu,eta,K,beta_J,E), and the source is read in its fused cache coordinates (lambda,nu',alpha,kappa,B_J):

    lambda = eta + a_v,J dot beta_J
    alpha  = E + mu*db
    kappa  = K + mu*da_I
    nu'    = mu + a_w dot alpha + b_w,I dot kappa
    B_J    = beta_J + lambda*db_J
    phase  = <lambda, da dot alpha + db_I dot kappa>
             + <mu, da_J dot beta_J>.

The output applies the line transform, undoes both shears, and performs H only on A_J. This gives the same exact free transfer for every positive f, without materializing either the inverse on B_I or the cancelled destination H on A_I. The output slope group must now distinguish (b_v,a_v,I), rather than b_v alone. This is important: the new source sharing does not imply all destination sharing survives.

The full cache boundaries still cost (r+h)+(r-h)=D-2 calls per original row. The free line ledger changes from

    sum_v |{b_w: B[w,v] != 0, w != v}|
      + sum_w |{b_v: B[w,v] != 0, w != v}|

 to

    sum_v |{b_w,J: B[w,v] != 0, w != v}|
      + sum_w |{(b_v,a_v,I): B[w,v] != 0, w != v}|.

For dense triples the increase on the destination can outweigh the source sharing. For a label set restricted to a_v,I=0, the destination class does not refine at all; source coarsening can strictly reduce free work. This restriction is on public geometry, not on the independent values in any input row. The full executions below demonstrate both effects.

## 3. Charged path, full pencil, and executed comparisons

Choose distinct constant-weight triples as labels, optionally restricting the public a_I coordinates to zero. If M is the incidence matrix of the triples on D ground elements, the fitting matrix is B=(M M^T-J_N)/2. It has diagonal one and vanishes at all distinct odd intersections. Equivalently B=M(I-J_D/9)M^T/2. For each query, the executed charged path gathers to the common ambient coordinate system, sums into D incidence channels, applies H_D to all of them, and reconstructs each destination from its three channels minus one third of the sum of all channels, scaled by one half. The free path implements I-B using the signed permutations and slope-group transforms above, with weights +/-1/2. This uses separate charged kernels, not the optimistic shared charged factorization in the next section. For restricted label sets the actual rank of B may be below D; the executed incidence-channel comparator uses D channels in both old and fused paths.

Both paths together execute the entire signed sum of m query operators on N independent original rows of length n=2^((m+D-1)f), then apply the auxiliary dual-coordinate reindexing. This is an actual full pencil, not a full prediction/repair program. Its independent direct comparator factors the common D-1 auxiliary transforms out of the distinguished sum. The direct count is N(m+D-1) child calls plus the actual signed row additions (or first-term negation). All field additions, subtractions, nontrivial scalar products and explicit negations are counted; known first-term copies and unit factors do not count as arithmetic. Integer setup, all verification work and actual memory traffic/RSS are excluded. The gather/copy counters are partial movement ledgers, not full traffic.

| D,m,f | Labels | Entries | Direct calls | Separate charged + symmetric free calls | Total logical field ops (direct / symmetric) |
|---|---:|---:|---:|---:|---:|
| 6,3,1 | 20 | 5,120 | 160 | 348 | 51,200 / 449,024 |
| 6,3,2 | 20 | 1,310,720 | 160 | 348 | 23,592,960 / 136,871,936 |
| 8,3,1 | 56 | 57,344 | 560 | 1,312 | 688,128 / 9,222,144 |
| 6,7,1 | 20 | 81,920 | 240 | 492 | 1,474,560 / 15,523,840 |

For the cross-side fusion, every pair below is on the identical public geometry, inputs, and signed query coefficients, with the charged path unchanged. D=6 unrestricted is a deliberately retained negative control. Other rows restrict a_v,I=0.

| D,m,f | Labels | Entries | Free calls symmetric -> fused | Whole calls symmetric -> fused | Whole field ops symmetric -> fused | Direct field ops |
|---|---:|---:|---:|---:|---:|---:|
| 6,3,1 unrestricted | 20 | 5,120 | 240 -> 260 | 348 -> 368 | 449,024 -> 454,144 | 51,200 |
| 6,3,2, h=1 | 8 | 524,288 | 80 -> 72 | 188 -> 180 | 46,694,400 -> 45,547,520 | 9,437,184 |
| 8,3,1, h=2 | 12 | 12,288 | 188 -> 154 | 380 -> 346 | 1,029,120 -> 997,888 | 147,456 |
| 8,3,1, h=3 | 6 | 6,144 | 72 -> 60 | 264 -> 252 | 503,808 -> 493,056 | 79,872 |

The two-seed width-two restricted run reproduces the same child count reduction and saves 1,146,880 logical operations at each seed. It is a 4.26% reduction in whole child calls and a 2.46% reduction in logical operations on the first seed versus the identical symmetric schedule. The direct comparator remains far cheaper. The fusion shifts work between endpoints and does not create a strict-saving template. No timing experiment is implied by these counts.

All five initial complete pencils, and both schedules on all five fusion fixtures, match the independently implemented direct pencil at every output. Also checked: 192 free-edge basis vectors on the four-label D=4 geometry, and 84 further free-edge/query primitives at widths 1 through 4, including spectator axes. The implementation uses actual strided Walsh calls; no dense substitute supplies a candidate axis operation.

## 4. Joint rank and endpoint obstruction for the symmetric model

We now derive a bound that couples rank with free endpoint cost rather than optimizing either separately. It applies to arbitrary field-valued directed fitting matrices, not only the incidence matrix used in the experiment. In the symmetric model I is empty. Split each fine class b into signed subclasses using c=t_v+a_v dot b. If two labels share b,c, their inner product is one; every off-diagonal fitting entry within a signed subclass must be zero.

In a coarse class G (merging u binary class coordinates), order its signed subclasses uniformly at random. Retain a row v if every different signed subclass hit by a nonzero off-diagonal row entry within G is later in this order. If d_v is the number of those occupied signed subclasses, the probability of retention is 1/(1+d_v). The retained principal matrix is block upper triangular with identity diagonal blocks; hence it is nonsingular. Since rank(B[G,:]) is at least the rank of that matrix, taking expectations gives

    rank(B[G,:]) >= sum_(v in G) 1/(1+d_v).

The transpose proves the corresponding column bound. There are at most 2^(u+1) signed subclasses inside G; if l_v is the total number of occupied free slopes incident on the relevant side, d_v<=min(2*l_v, 2^(u+1)-1). This also holds when the free line incidence is a union across different query fitting matrices. The proof does not require symmetric coefficients or a random-matrix assumption.

In the declared independent coarse-class charged model, the common cached prefix has dimension r-u: intersect the lifted E subspaces of labels whose b vectors differ in a u-dimensional affine subspace. Completing a half-transform along span(E,z) needs u+1 axes for each independent rank channel. At the other endpoint the same argument holds; this isotropic half-space is its own orthogonal complement. Give all extra changes needed to align the cached bases for charged work for free, but charge the D-2 full cache boundary once per original row, even if kept persistent. Thus with m active queries the charged/free residual cost per label, per side, is at least

    l + m*(u+1)/(1+min(2*l,2^(u+1)-1)).

The free term counts one literal line for each occupied opposite slope. For any 1<=m<=27, twice this expression is at least m+1, strictly for m>=2. For u=0,1,2 the minimum is checked for 0<=l<=2^u; larger l cannot lower it. For u>=3, put x=1+2l. AM-GM gives x-1+2m(u+1)/x >= 2*sqrt(8m)-1 > m+1 because 32m>(m+2)^2 for integer m=1..27. Adding both cache boundaries yields at least m+D-1, the direct cost, before repair. This excludes all symmetric persistent-cache, independent coarse-class charged, literal residual-line schedules of this form at these m. It is not a lower bound for arbitrary Fourier algorithms. Omitting full cache boundaries on some rows, fused line synthesis and other charged circuits are outside the stated symmetric bound.

## 5. Asymmetric fusion changes the model, but not enough for three full pencils

In the fused case the source cached subspace lies in L_s=span(z,E_all,F_I), the destination cached subspace lies in L_d=span(z,E_J)=L_s^perp. The ambient Fourier kernel factors along these paired summation subspaces using dual bases even when degenerate. They have dimensions r+h+1 and r-h+1. The label-orthogonal caches are the respective intersections with v^perp and w^perp, of dimensions r+h and r-h. The source fine class is (b,a_I), the destination fine class is b_J. In each coarse affine class merging u coordinates of the source or v coordinates of the destination class, the shared prefix loses at most the corresponding independent dimension; the declared independent class-channel model pays u+1 or v+1 remaining axes per rank channel (use the actual affine span dimension if fewer dimensions occur). As before, treat all cache realignment work as free to obtain an optimistic lower bound on this particular schedule.

Refine both types into the same fine signed source subclasses ((b,a_I),c). Each destination fine class has at most 2^(2h) source fine classes. In a source coarse class there are at most 2^(u+1) signed subclasses, and each occupied opposite slope (a destination fine class) can contribute at most 2^(2h+1) of them. In a destination coarse class there are at most 2^(v+2h+1) signed subclasses and each occupied opposite slope (a source fine class) at most two. Apply the preceding random-order bound on each restriction. The resulting optimistic per-side residual floors for m active queries are

    source:      l + m*(u+1)/(1+min(2^(2h+1)*l,2^(u+1)-1))
    destination: l + m*(v+1)/(1+min(2*l,2^(v+2h+1)-1)).

Here 0<=u<=r+h, 0<=v<=r-h. The minimum over each side's l is taken separately, allowing even incompatible minima; l cannot exceed the opposite class count. Values above m+1 already cost too much to supply a saving. The proof is uniform in f. It does not assume the rank certificate is achieved by a complete coarsened charged implementation. The executed experiments still use separate charged incidence channels.

The exact rational screen covers 650 (D,m,h) combinations with even D>=4, m>=2, h>=1 and m+D-1<=27. The optimistic residual sum leaves strict headroom relative to m+1 in 627 one-stage and 111 two-stage profiles (necessary budget conditions only). In **none** does three times the residual sum fall below m+1. Even the minimum three-stage excess is 2981/1792 calls per original row, before repair, with all changes between cache bases free. This is a rejection of three full active-query pencils in this declared model and native-scale filter, not a universal bound on lower-degree predictors, stages with fewer active queries, different row/address circuits, or Walsh transforms. The corresponding symmetric screen covers 169 (D,m) combinations. The 27-axis screen is motivated by current native cyclic sizes; it is not an abstract restriction on Walsh arity.

The rank arguments are checked against exact field ranks for 120 symmetric class-sum profiles and 1,464 asymmetric coarse-class restrictions, including arbitrary directed and sparse coefficients. The finite screen minimizes rational expressions, not elapsed time or a complete algorithm. In particular, one/two-stage budget headroom does not establish any suitable predictor or repair.

## 6. Reproduction and interpretation

Use Python with NumPy 2.3.5 and assertions enabled:

    python check_lagrangian.py > reproduced.json
    cmp result.json reproduced.json

The complete result reproduced byte-for-byte. The JSON records the script SHA-256, public source pins, exact independent output comparisons, arithmetic and partial movement ledgers, and the scoped rank certificates. The new fused path produces an actual cross-side cancellation and some complete-pencil savings relative to the identical non-fused route. It still loses to direct. The rank bound explains why continuing to optimize a cubic made of three separately realized full pencils in this geometry cannot meet the native-scale goal. The next mathematically distinct candidate needs whole-predictor/repair fusion or a lower-stage joint operator; it cannot be admitted on a charged-rank or residual-call budget alone. No saving recursion, useful cyclic integration, HAL timings, complete STARK or zkVM results. Rust source, dependency locks and earlier acceptance remain unchanged; prior validation is retained, not rerun for this standalone Python experiment.
