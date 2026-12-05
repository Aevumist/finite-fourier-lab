# Consume the committed codeword, not the dense STIR weight

Exact synthetic KoalaBear quintic-extension arithmetic. This is a continuation of
[transposed sparse evaluation](README.md) and [persistent lifting](persistent.md).
It removes the standalone monomial-weight transform from a post-commit
sumcheck consumer, rather than trying to make its inverse FFT cheaper. It does
not implement the November 24 paper's strict finite saving recursion, a modified
upstream prover, or a complete proof. All inputs and challenges are synthetic.

## Source contract and the actual consumer

Use Ziren's announced source revision
[`45d5232d`](https://github.com/ProjectZKM/Ziren/tree/45d5232d713fc5dc4fd258f768fc516b929f2b50).
The actual host fold computes `c0=sum f[2i]*w[2i]`,
`c2=sum (f[2i+1]-f[2i])*(w[2i+1]-w[2i])`, `c1=claim-2*c0-c2`, observes the
three messages, grinds, samples the challenge and folds both vectors.
See [`sumcheck.rs`](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/whir/sumcheck.rs#L130-L177).
[`stacked.rs`](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/whir/stacked.rs#L577-L620)
commits the next interleaved codeword BEFORE sampling the old codeword's query
indices and adding the monomial constraints. The commitment owns a matrix with
one row per subgroup element, and columns are the `2^next_ff` residue classes
of the folded polynomial's coefficient index. The pinned Plonky3 revision
[`5ccd557f`](https://github.com/ProjectZKM/Plonky3/tree/5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091)
from the Ziren Cargo.lock provides [`Mmcs::get_matrices`](https://github.com/ProjectZKM/Plonky3/blob/5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091/commit/src/mmcs.rs#L169-L178).
This gives a potential host-side read-only access point without sending another
opening. The [folded codeword's actual indexing and field](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/whir/stacked.rs#L646-L785)
are part of the integration contract, not inferred from the protocol name.
The field is KoalaBear, `p=2^31-2^24+1`, with the quintic power basis
`X^5=1-X^2` and two-adic generator `0x6ac49f88` at order `2^24`. Sources:
[pinned field](https://github.com/ProjectZKM/Plonky3/blob/5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091/koala-bear/src/koala_bear.rs#L70-L78)
and [extension](https://github.com/ProjectZKM/Plonky3/blob/5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091/field/src/extension/quintic_extension.rs#L1-L6).

## Exact change of computation model

Let the current polynomial vector have length `N=2^m`. Split its weight into
an arbitrary dense component `w_dense` and symbolic monomial terms
`sum_j c_j r_j^i`. This is an exact decomposition, independent of the size or
rank of the dense component. In the actual protocol that component includes
initial and OOD Lagrange equality constraints. A monomial term is closed
under the adjacent Lagrange fold:

    (1-alpha)c*r^(2i) + alpha*c*r^(2i+1)
      = c*(1-alpha+alpha*r)*(r^2)^i.

Thus update only `(c,r)` to `(c*(1-alpha+alpha*r),r^2)`, not a length-N
vector. The root is in the embedded base field; the coefficient and challenge
remain full extension elements. Keep every query occurrence and its batching
coefficient. A repeated root does not justify changing any transcript event.

For a batch of `b` folds set `B=2^b`. The already committed interleaved
codeword row at `y=r^B` supplies the B evaluations

    E_v = sum_{u=0}^{N/B-1} f[B*u+v] y^u,  0<=v<B.

After `t` folds, write `B_t=B/2^t`, `x=r^(2^t)`, `c_t` for the updated term.
The folded row values satisfy

    E_v^(t) = sum_u f^(t)[B_t*u+v] y^u,
    E_v^(t+1) = (1-alpha_t)*E_(2v)^(t) + alpha_t*E_(2v+1)^(t).

This is induction by linearity: the fold pairs columns of the same row, and
`x^B_t=y` throughout. The two sumcheck coefficients contributed by this
monomial term are exactly

    c0_term = c_t * sum_{v=0}^{B_t/2-1} x^(2v) E_(2v)^(t),
    c2_term = c_t*(x-1) * sum_{v=0}^{B_t/2-1}
                          x^(2v) (E_(2v+1)^(t)-E_(2v)^(t)).

To prove the identity, expand the dense inner products and write every index
`i=(B_t/2)*u+v`. Then `x^(2i)=y^u*x^(2v)` and the sum over u is the committed
column evaluation. No Fourier inversion, polynomial multiplication, or dense
STIR weight construction is needed. Sum these contributions with the ordinary
`w_dense` inner products. Use the unchanged claim for c1. After observing the
same messages, the actual next challenge updates the row lanes and the
symbolic coefficient. Fold `f` and `w_dense` normally. At the next batch read
the new codeword rows for the old symbolic terms and any new terms. The final
proof carries the actual folded polynomial as before, not these private
intermediate rows or a new commitment.

### Subgroup and schedule precondition

A term root from the previous query domain of log size `m+s_old` has
`r^B` in a subgroup of order at most `2^(m-b+s_old)`. The next committed
matrix has row domain `2^(m-b+s_new)`; when `s_new>=s_old` and the generators
are coherently nested, the needed row exists exactly. The source's rate
escalation by three bits satisfies this condition in the pinned core and
compress profiles. The root exponent doubles after each fold, so previously
retained roots remain eligible as long as the rates do not decrease. The
implementation uses an exponent on the fixed `2^24` subgroup, verifies row
membership before lookup, and checks actual row index. An integration must
check field, subgroup generator, evaluation ordering, current matrix identity,
width, rate and dimensions; it cannot infer availability merely from a
protocol label. Unsupported cases must convert the current symbolic state to
ordinary weight exactly and use the existing path, or decline the candidate
before entering it. The experiment asserts eligibility, not an upstream
fallback implementation. Never change security parameters to obtain eligibility.

For Q retained terms, the new work is O(Q*B) extension/base arithmetic and
row reads (plus root preparation), because lane widths halve. The ordinary
O(N) dense folding remains. It replaces the previously separate sparse
Fourier transform or rational convolution and dense monomial folding. A
nonincreasing rate would not necessarily have the same row coverage. A large
fold batch or small remaining N can make Q*B expensive; a hybrid may merge
all pending terms into the dense weight once and resume the original path.
The experiment explicitly includes this negative size crossover rather than
claiming the representation always wins.

## Executed evidence

The two drivers use the historical C arithmetic implementations as strong
controls, all with the same quintic power-basis multiplication, initial dense
weight, polynomial, queries, batching powers and challenges. The small suite
checks 520 single batches and 60 two-batch chains against direct full weight
materialization and compares all c0/c1/c2 messages, folded f, full final weight,
claim, and an independent final dot product. It includes empty, duplicate,
clustered, and singleton roots, challenges zero and one, and new OOD/monomial
terms while retaining older symbolic terms. Normal and ASan/UBSan builds pass.
The complete codeword uses the exact pinned root and natural row order;
all selected rows in that control are independently checked by Horner.

`codeword-fold.c` measures absorption plus the following fold batch (not just
absorption). Core uses a full zero-padded, interleaved codeword of 2^16 rows
and 64 extension columns; compress uses only the exact selected rows of a
much larger codeword (computed by independent Horner outside timing). Neither
codeword construction nor Horner checking is counted in either timing. An
existing committed codeword is a premise, not a claimed avoided encoding.
The candidate includes row gathering and its additional preparation. Plan and
fixture construction, common initial state copies, and final verification are
excluded equally. Challenges are fixed for synthetic comparison; real prover
must sample them only after observing the corresponding identical messages.

Three independent processes per shape, three rotating-order repetitions per
method, with same-source A/A controls. Median of nine samples, milliseconds:

| Shape (N,Q,B) | Sparse + dense | Compressed sparse + dense | Joint Newton + dense | Codeword row fold |
|---|---:|---:|---:|---:|
| Core (262144,256,64) | 179.171 | 172.070 | 230.151 | 151.631 |
| Compress (524288,45,16) | 521.875 | 499.328 | 415.494 | 282.682 |

Paired median ratios are 0.88122 against compressed sparse in core and
0.70512 against joint Newton in compress. The strongest named arithmetic
controls are beaten in all nine pairings of their respective shapes; A/A
variation remains material. At seed 1601, core counted operations fall from
101,653,936 to 71,981,902 relative to the compressed-sparse control. The
absorption count becomes zero; the row contribution costs more than the old
*dense fold alone* (which used 70,189,902 ops). That added work is fully included.
Counts cover actual base-field add/sub/mul/neg in the measured loops, including
power-basis extension multiplications, not root exponentiation, all address
arithmetic, copies, memory bandwidth or instructions. The raw count records
are separate runs, not timings. No new paper-derived arithmetic circuit is
being claimed.

`codeword-chain.c` executes every post-round-0 fold batch in the pinned
representative schedules from [jagged.rs](https://github.com/ProjectZKM/Ziren/blob/45d5232d713fc5dc4fd258f768fc516b929f2b50/crates/pcs/src/whir/jagged.rs#L570-L589):
core `[6,6]` with fresh Q `[256,60]` and N `[2^18,2^12]`, compress `[4,4,4]`
with Q `[45,28,20]` and N `[2^19,2^15,2^11]`. It adds two genuine rank-one
Lagrange OOD weight tables per batch, with the OOD construction and claim
answers prepared outside timing for all methods; adding them to the weight is
included. Uses a common arbitrary initial dense component and identical
synthetic extension challenges. Codewords for every core batch are complete;
compress uses selected-row oracles, not actual full matrix memory traffic.
Dense controls are compressed sparse then sparse for core; joint Newton then
geometric recurrence for the smaller high-expansion compress batches. Compare
all-symbolic and first-batch-only symbolic, then merge all pending terms at
switch-over using the named dense control. No extra codeword encoding, Merkle
hashing, query generation or grinding is timed in any route.

| Post-round-0 chain | Dense control | All row folds | Rows first, then dense |
|---|---:|---:|---:|
| Core | 178.342 | 157.258 | 155.467 |
| Compress | 427.047 | 292.868 | 314.196 |

Core hybrid/dense paired median 0.87013 (range 0.77429..0.90933), and hybrid/all
rows 0.98127 (0.88474..1.03965): no robust total-chain selection between the
two row routes. Core second-stage medians are 6.485 ms all rows, 3.867 ms
hybrid and 3.573 ms dense. Compress all rows/dense paired median 0.70016
(0.64526..0.74665); switching after the first batch is worse than all rows.
All 216 final timed runs pass exact comparisons, all 42 count records
reproduce byte-for-byte in separate processes. Both full-size chain controls
at seed 1701 pass ASan/UBSan including exact counts. These are post-commit
arithmetic chains with actual representative dimensions, NOT whole WHIR,
actual upstream host/GPU performance, proof bytes or zkVM timings. The data
also cannot establish a speedup for codeword generation, Merkle, PoW or the
first fold batch. The fraction of real prover time spent in this path is
unknown. `codeword-summary.json` records all paired ranges and A/A controls.

## Reproduce

From this experiment directory, use unmodified historical sources, including
`persistent.c`. The generated driver headers only rename CLI entry points.

```sh
build=$(mktemp -d)
sed 's/^int main(/int newton_main(/' newton.c > "$build/newton_driver.h"
sed 's/^int main(/int persistent_main(/' persistent.c > "$build/persistent_driver.h"
sed 's/^int main(/int fold_main(/' codeword-fold.c > "$build/fold_driver.h"
for src in fold chain; do
  cc -O3 -march=native -Wall -Wextra -Werror -I "$build" -I . \
    "codeword-$src.c" -o "$build/$src"
  cc -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer \
    -Wall -Wextra -Werror -I "$build" -I . "codeword-$src.c" -o "$build/$src-san"
done
"$build/fold" test
"$build/fold-san" test
"$build/chain-san" 0 0 1701
"$build/chain-san" 1 0 1701
for seed in 1601 1602 1603; do "$build/fold" 19 18 256 6 4 3 "$seed" 1; done > new-core.jsonl
for seed in 1601 1602 1603; do "$build/fold" 24 19 45 4 8 3 "$seed" 0; done > new-compress.jsonl
for seed in 1701 1702 1703; do "$build/chain" 0 3 "$seed"; done > new-chain-core.jsonl
for seed in 1701 1702 1703; do "$build/chain" 1 3 "$seed"; done > new-chain-compress.jsonl
python3 codeword-report.py
```

Use zero repetitions for exact count reproduction. The report reads the
committed final records, not the newly generated timing files. Historical
source blobs and final source/executable hashes are in the provenance file.

## What to qualify next

Do not force a new Fourier accelerator into a transform that the actual
consumer can avoid. This identity is exact algebra/producer-consumer reuse,
not the OpenAI paper's exponent improvement, not its finite saving recursion,
and not a proof that its theorem is unnecessary elsewhere. The earlier 20%
partial inverse saving gate is still valid for that discarded standalone
model, not for this new consumer. If the candidate passes real host admission,
locate the remaining unavoidable transforms (especially actual interleaved RS
encoding), profile them, and seek paper-derived strict savings there rather
than optimize an eliminated weight materialization.

A real Rust host trial must read only the correctly bound current committed
matrix (single folded polynomial, actual width, extension coefficient order,
root and row ordering), preserve old-tree openings, batching powers, every
observed message, challenge, grind, proof object and verifier check. Split
state into dense OOD and symbolic terms with explicit proof-local ownership;
use exact conversion on fallback, never change the schedule or sampling to
make a row available. No new Merkle openings or disclosure are required by the
identity. Test the complete host path against the original with fixed inputs
and transcript seed, exact messages/commitments/proof bytes (or explicitly
explain any unrelated nondeterminism), independent verification and rejection
cases, then paired whole-proof timings. A resident GPU engine needs a separate
row access/state design and measurements. No change to the production prover,
public proof protocol, dependency lock, soundness, zero knowledge or new
cryptographic assumptions is authorized or made by this standalone experiment.
