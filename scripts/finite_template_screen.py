#!/usr/bin/env python3
"""Screen the published binary count-window recipe without constructing its arrays.

This is a necessary-size screen for a degree-reduction milestone, not a test of
the full template's call inequality, a crossover estimate, or an impossibility
result. Only exact integer arithmetic and the Python standard library are used.
"""

import argparse
import json
from math import isqrt


REVISION = "3344da59991ed94f9ba711217b29c1d760badfa6"
SOURCE = (
    "https://github.com/openai/math/blob/"
    + REVISION
    + "/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-"
    "November-24-2026/build/"
)


def ceil_sqrt(value):
    root = isqrt(value)
    return root if root * root == value else root + 1


def count_window(m):
    """repair.tex's prescribed window at radix two; kernel.tex requires odd m."""
    if m < 3 or m % 2 == 0:
        raise ValueError("m must be odd and at least 3")
    r_count = (2 * m - 1).bit_length()  # ceil(log2(2*m))
    radius = ceil_sqrt(2 * m * r_count)
    lower = (m - 1) // 2 - radius
    upper = (m + 1) // 2 + radius
    degree = upper - lower
    return {
        "m": m,
        "r_count": r_count,
        "radius_B": radius,
        "window_u": lower,
        "window_v": upper,
        "D_predictor": degree,
        "matrix_root_exponent": 1 << (max(2, degree) - 1).bit_length(),
        "degree_bound_below_m": degree < m,
        "window_covers_every_count": lower <= 0 and upper >= m,
    }


def first_degree_reduction(max_m):
    for m in range(3, max_m + 1, 2):
        case = count_window(m)
        if case["degree_bound_below_m"]:
            return case
    return None


def self_check():
    # Fixed boundary cases, reasoned from the displayed count-window formulas.
    # m=61 has [0,61]; m=63 excludes exactly 0 and 63; the r_count jump
    # at m=65 expands the window again. This milestone is not monotone.
    fields = ("r_count", "radius_B", "window_u", "window_v", "D_predictor")
    expected = {
        3: (3, 5, -4, 7, 11),
        13: (5, 12, -6, 19, 25),
        61: (7, 30, 0, 61, 61),
        63: (7, 30, 1, 62, 61),
        65: (8, 33, -1, 66, 67),
    }
    for m, values in expected.items():
        if tuple(count_window(m)[key] for key in fields) != values:
            raise RuntimeError("count-window self-check failed")
    if [ceil_sqrt(n) for n in (0, 15, 16, 17)] != [0, 4, 4, 5]:
        raise RuntimeError("integer square-root self-check failed")
    if first_degree_reduction(61) is not None:
        raise RuntimeError("lower search boundary self-check failed")
    if first_degree_reduction(63)["m"] != 63:
        raise RuntimeError("first degree-reduction self-check failed")


def bounded_integer(lower, upper):
    def parse(value):
        number = int(value)
        if not lower <= number <= upper:
            raise argparse.ArgumentTypeError(f"require {lower} <= value <= {upper}")
        return number

    return parse


def report(max_address_bits, search_limit):
    first = first_degree_reduction(search_limit)
    max_m = max_address_bits // 2
    address_cases = [count_window(m) for m in range(3, max_m + 1, 2)]
    return {
        "schema": "finite-fourier-lab/finite-template-screen-v1",
        "scope": "published binary count-window recipe; exact-integer size screen",
        "source_revision": REVISION,
        "sources": {
            "count_window_and_matrix_root": SOURCE + "repair.tex#L64-L176",
            "routing_arity": SOURCE + "kernel.tex#L48-L51",
            "routing_gram_rank": SOURCE + "kernel.tex#L115-L130",
            "finite_saving_and_padding": SOURCE + "kernel.tex#L252-L319",
        },
        "search": {"odd_m_min": 3, "max_m": search_limit},
        "first_degree_reduction_case": first,
        "resource_bounds_at_first_case": None
        if first is None
        else {
            "all_shift_count_log2": first["m"],
            "minimum_arity_A": 2 * first["m"],
            "minimum_row_entries_log2_at_f1": 2 * first["m"],
            "assumptions": [
                "every binary shift occurs; shift count is 2^m",
                "A=2*(m+D_Gram-1), with D_Gram>=1",
                "one row has 2^(A*f) entries and child width f>=1",
                "these bounds omit matrix-root, routing and padding overhead",
            ],
        },
        "address_screen": {
            "max_address_bits": max_address_bits,
            "necessary_max_m_from_A_ge_2m": max_m,
            "eligible_odd_m_count": len(address_cases),
            "first_degree_reduction_case_under_bound": first_degree_reduction(max_m),
            "all_prescribed_windows_cover_every_count": all(
                case["window_covers_every_count"] for case in address_cases
            )
            if address_cases
            else None,
            "assumption": "A*f<=k with f>=1, before nonnegative padding bits",
        },
        "fixed_boundary_cases": [count_window(m) for m in (3, 13, 61, 63, 65)],
        "not_evaluated": [
            "D_Gram and rectangle routing",
            "polynomial monomial count and matrix-root dimension",
            "actual batch width W and extension representation",
            "call count sigma or the inequality sigma/W < A^theta",
            "an end-to-end speedup, crossover or universal impossibility",
        ],
        "self_checks": "passed",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-address-bits", type=bounded_integer(1, 4096), default=27)
    parser.add_argument("--search-limit", type=bounded_integer(3, 10001), default=255)
    options = parser.parse_args()
    self_check()
    print(json.dumps(report(options.max_address_bits, options.search_limit), indent=2))


if __name__ == "__main__":
    main()
