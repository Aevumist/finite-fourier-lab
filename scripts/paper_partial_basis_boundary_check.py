#!/usr/bin/env python3
"""Exact restricted call-budget certificate for the seven-query partial-basis family.

This is a lower bound within the existing eight-row, one-full-check,
fixed-prefix-predictor schedule. It is not a lower bound for arbitrary
Fourier algorithms or fused row/address circuits.
"""
import json

MULTIPLICITY = (1, 2, 3, 3, 3, 2, 1)
ROWS = 8
QUERIES = len(MULTIPLICITY)
ARITY = 2 * QUERIES
DIRECT = ROWS * ARITY


def ledger(mask):
    selected = [j for j in range(QUERIES) if (mask >> j) & 1]
    unselected = [j for j in range(QUERIES) if not ((mask >> j) & 1)]
    entry_exit = 2 * ROWS * len(selected)
    predictor = 2 * ROWS * sum(MULTIPLICITY[j] for j in unselected)
    check = 2 * len(unselected)
    mandatory = entry_exit + predictor + check
    return {"selected_mask": mask, "selected": selected,
            "entry_exit_calls": entry_exit, "predictor_calls": predictor,
            "one_check_calls": check, "mandatory_calls": mandatory,
            "selector_lower_bound": 0,
            "saving_even_with_free_selector": mandatory < DIRECT}


def main():
    assert MULTIPLICITY == (1, 2, 3, 3, 3, 2, 1)
    assert sum(MULTIPLICITY) == 15
    results = [ledger(mask) for mask in range(1 << QUERIES)]
    minima = []
    for n in range(QUERIES + 1):
        choices = [r for r in results if len(r["selected"]) == n]
        best = min(r["mandatory_calls"] for r in choices)
        masks = [r["selected_mask"] for r in choices if r["mandatory_calls"] == best]
        minima.append({"selected_axis_pairs": n, "lower_bound_calls": best,
                       "minimizing_masks": masks})
    assert [r["lower_bound_calls"] for r in minima] == [254, 220, 186, 152, 134, 116, 114, 112]
    assert all(r["mandatory_calls"] >= DIRECT for r in results)
    assert ledger(0)["mandatory_calls"] == 254
    assert ledger(sum(1 << j for j in range(1, 6)))["mandatory_calls"] == 116
    assert ledger(127)["mandatory_calls"] == DIRECT
    print(json.dumps({"schema": "seven-query-partial-basis-bound/v1",
                      "status": "all_128_subsets_rejected_with_free_selector",
                      "scope": "fixed 15-kernel prefix predictor, eight independent rows, one F check, one common partial basis, independent full entry/exit",
                      "queries": QUERIES, "rows": ROWS, "arity": ARITY,
                      "predictor_multiplicity": MULTIPLICITY,
                      "direct_calls": DIRECT,
                      "subsets_checked": len(results),
                      "minima_by_selected_pairs": minima,
                      "limitations": ["The selector cost is optimistically zero.",
                                      "No sharing of basis boundaries across independent rows.",
                                      "No fusion of predictor, check, boundary or selector operations.",
                                      "No claim for paper shared rectangles, saving recursion, cyclic NTT or proof runtime."]}, indent=2))


if __name__ == "__main__":
    main()
