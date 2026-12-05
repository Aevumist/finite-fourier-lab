# Catalytic frame networks: conditional saving, independent-role barrier

Scope: exact synthetic BabyBear arithmetic, not a runtime benchmark. This
experiment preserves the separately executed local and complete small-cover
checks, together with the conditional large-cover cost certificate. It does
not establish a practical strict saving, the full finite saving recursion,
or a proving-time improvement.

## Sources and construction

* OpenAI, [An explicit power saving for the exact discrete Fourier transform,
  2026-09-25](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/An-explicit-power-saving-for-the-exact-discrete-Fourier-transform-September-25-2026),
  especially `build/sections/network.tex` and `local.tex`.
* Community mathematical reference, pinned [integer-mult-bounds](https://github.com/CrocSwap/integer-mult-bounds/tree/80ed882d2a2352529f5be06672459cedf856c1eb):
  `notes/copied-centers-lemma.tex`, `notes/general-clifford-frames.tex`,
  `notes/three-stage-cover-complex.tex`, and
  `references/copied-centers/pr29/paureel-direct-transfer.tex` (copied readout,
  frame and cover constructions; attribution remains with the original
  contributors). The implementation here is independent Python code.

Let C have diagonal a=(1+i)/2 and off-diagonal b=(1-i)/2 with i^2=-1
in BabyBear. Directional copies of C use the binary quadratic phase convention
in `check_catalytic.py`. Orthogonal frame changes telescope between adjacent
frames; the source-suppressed reads and paid center copy restore arbitrary
initial auxiliary values in logical coordinates. This is not a free auxiliary
space assumption.

For odd h in {7,9,11,13,15}, the labels are three-element indicators,
singletons (omitted at h=9), and complements of two-element indicators.
Features are respectively the indicators, (9-h)e_j-2*1, and e_j-e_k.
The fitting matrix is the Gram form 9I-J on those features, each row divided
by its nonzero diagonal. It has diagonal one, vanishes on distinct odd-dot
pairs, and factors into the scatter and gather matrices checked by the code.
Every nonzero off-diagonal term is paid for by a distinct ordered side role.
The local exact word copies a center once for its readout, rather than moving
its original frame back and forth. Complements and frame conversions must
admit the required nonalternating orthogonal bases; nondegeneracy alone is
insufficient.

## Evidence

`result.json` is the retained original run; its source SHA-256 matches
`check_catalytic.py` byte for byte. This result was recovered and checked,
not represented as a second full execution. Four local forward/reverse
checks at h=7, f=1 match independent spectral oracles. These begin in the
specified entrance frames: they do not compute an independent full transform
from raw arrays. Three complete coordinate-cover checks at m=5 (one f=1,
two f=2) match direct C butterflies on all independent data and auxiliary
rows. Each needs 1030 calls versus direct 1000, a negative control.

For the proposed two-stage cover with active dimensions a,b, set m=a+b-1,
N=v_a v_b, L=v_b a r_a+v_a b r_b,
W=2N+v_b(r_a+s_a)+v_a(r_b+s_b). Per group element, the candidate call
budget after paid endpoint correction is Wm-(N-L), assuming the general
frame-aligned cover. The first positive budgets in the 15 screened pairs
occur at m=23: (9,15) saves 600 calls per group element and (11,13) saves
2431. The latter fraction is 17/4075048 (about 0.000417%). The full group
construction has about 2.118e90 input elements at f=1 for (11,13).
The general frame-aligned group construction and all-width recurrence have
not been independently established here. These are conditional exact
budget calculations, not an executed positive-saving full transform or a
lower bound on all possible constructions.

## New independent-role lower bound

`volume_bound.py` independently checks all five fitting families and the
15 role budgets, without enumerating the orthogonal group. In this fixed
schedule, a cover must match each first-stage port to one second-stage port.
Thus the number p of port pairs must be a positive common multiple of the
two label counts, with at least p=lcm(v_a,v_b). For p/v_a and p/v_b local
invocations, each with independent centers and side roles, the input row
count is at least 2p+s_a p/v_a+s_b p/v_b+r_a p/v_a+r_b p/v_b. This assumes
an optimistic matching regardless of whether the geometry permits it.
Even without the group multiplicity, the smallest of the six positive-budget
profiles requires 4,587,159,289,856 elements at f=1 (13,13), or about 18.35
TB at four bytes per element. The 23-axis (11,13) case requires at least
212,535,181,574,144 elements.

There is a second independent barrier in this particular word. Each side
role incurs four explicit scalar updates, and each port at least one
endpoint correction update. Per address their add/sub toll is at least
4s+p. A direct C child call costs 2f operations per address (three add/sub
and one multiply per pair for f binary digits). For conditional call saving
Delta, strict equal-weight arithmetic saving therefore requires
2f Delta > 4s+p, even ignoring all center traffic, extra scalar multiplies,
negations and data movement. Across the six positive-budget pairs the
necessary f is at least 5235; at the corresponding m=29 the address has
151815 bits. This rejects this fixed independent-role word at practical
sizes, even if its conditional cover exists. It is not a lower bound for
arbitrary catalytic algorithms, output-only operators, or sparse Fourier.

Reproduction: `python check_catalytic.py` (NumPy required, historical full
run; do not allocate the conceptual group cover); `python volume_bound.py`
(standard library only, reproduced byte-for-byte against `volume_bound.json`).
The new direction is a restricted output operator with low input rank,
not more tuning of this independent full-transform schedule. See
[STIR transpose](../stir-transpose/README.md).
