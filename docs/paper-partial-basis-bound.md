# Partial-basis boundary accounting for the eight-row repair

The [executed seven-query Hamming experiment](paper-hamming-repair.md) does not
meet the strict saving gate. This certificate excludes an entire family of
*restricted rearrangements* of its existing fixed-prefix predictor: choosing
any subset of query pairs to place in one common partial Walsh basis cannot
reduce the mandatory child-axis calls below direct Walsh, **even if the
selector and all pointwise arithmetic cost nothing**.

This is a structural cost result for the declared schedule, **not** an
unconditional Fourier lower bound or a rejection of the paper's shared
rectangle construction. No new timing or proving result is claimed.

## Charged model

The original experiment has eight independent input rows, seven independent
query pairs, and fourteen width-`f` axes (`f>=1`). Its fixed-prefix
predictor performs kernel calls per row with multiplicities

```text
query index:          0  1  2  3  4  5  6
fixed-prefix calls:   1  2  3  3  3  2  1
```

Each ordinary pair-kernel call costs two child-axis calls. One selected pair
can instead be implemented by address permutation in a common partial Walsh
basis. For a selected set `S`, this model charges its entry **and** exit
on all eight independent input/output rows: `16|S|` calls. The remaining
predictor calls are executed exactly as in the recorded prefix program.
One full-`F` check operates on the aggregated row: in the common basis it
needs `2(7-|S|)` calls; selected pairs are permutations. The selector is
**given for free** as a deliberately optimistic bound.

The resulting mandatory call count is

```text
L(S) = 16|S| + 16 sum_{j not in S} multiplicity[j]
                  + 2(7-|S|).
```

This count assumes no sharing of basis boundaries across independent input
rows and no fusion of the predictor, check, boundaries, or selector. Those
are potential new algorithms, not permitted reorderings of this program.

## Exhaustive finite result

The [checker](../scripts/paper_partial_basis_boundary_check.py) enumerates
every one of the `2^7=128` selected subsets with exact integers:

| Selected query pairs | Minimum mandatory child calls |
| ---: | ---: |
| 0 | 254 |
| 1 | 220 |
| 2 | 186 |
| 3 | 152 |
| 4 | 134 |
| 5 | 116 |
| 6 | 114 |
| 7 | 112 |

The independent direct implementation takes `8*14=112` child-axis
calls. Thus none of these variants offers any strict saving, even
before correction synthesis and non-axis work. The recorded five-selected
variant (pairs 1 through 5) has mandatory count 116; its executed selector
uses another six calls, giving the observed 122. Selecting all seven
pairs amounts to paying for a full transform at the two boundaries,
which matches direct work rather than improving it.

The bound is valid for every positive child width `f` because an axis
call is defined on a width-`f` axis and the ledger counts its repetitions.
This does **not** show a paper-compatible template exists at that width,
or that its actual wall time equals the call count.

## Next construction requirement

Further tuning of selected axes, within these explicit assumptions, cannot
meet the paper's `sigma/W < A^theta` gate (`1/2<theta<1`).
A useful new candidate must change at least one assumption:
share input/output basis work *across independent rows*, jointly route
address-dependent operations across labels, or fuse predictor/check/selector
work so that it is not counted as separate passes. These alternatives need
actual correctness witnesses and complete field-operation, setup,
workspace, and movement accounting before a proving-time comparison.

Reproduction:

```sh
python3 scripts/paper_partial_basis_boundary_check.py > results/paper-partial-basis-bound.json
```

The output is deterministic and uses no external dependencies, timers,
private project inputs, or large arrays. The published JSON is a restricted
model certificate, not benchmark evidence.
