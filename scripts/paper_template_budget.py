#!/usr/bin/env python3
"""Exact finite budgets for declared binary Fourier-template schedules.

The executable m=5 route is audited separately from unexecuted parameter
candidates and an optional enormous paper-bound certificate.  No transform
arrays, machine metadata, private inputs, or third-party packages are used.
"""

import argparse
import itertools
import json
import re
from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt


MODULUS = 2013265921
REVISION = "3344da59991ed94f9ba711217b29c1d760badfa6"
SOURCE = (
    "https://github.com/openai/math/blob/"
    + REVISION
    + "/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-"
    "November-24-2026/build/"
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def rational(value):
    value = Fraction(value)
    return {"numerator": value.numerator, "denominator": value.denominator}


def ceil_sqrt(value):
    root = isqrt(value)
    return root + (root * root < value)


@lru_cache(maxsize=512)
def route_parameters(length, alphabet):
    """Exact binary rank, charged rectangles, and free incidences.

    For even q, differences of Gram rows span L coordinate spaces of
    dimension q-1.  Their only common direction is the constant function,
    giving L(q-2)+1 dimensions; one original row adds a dimension.
    """
    require(2 <= length <= 128, "routing length must be between 2 and 128")
    require(
        alphabet >= 2 and alphabet & (alphabet - 1) == 0,
        "alphabet must be a power of two at least 2",
    )
    require(alphabet.bit_length() <= 257, "alphabet exceeds the bounded budget")
    bits = alphabet.bit_length() - 1
    degree = length // 2
    values = []
    for matches in range(degree + 1):
        value = Fraction(1)
        for index in range(1, degree + 1):
            value *= Fraction(2 * index - length + matches, 2 * index)
        values.append(value)
    coefficients = []
    while values:
        coefficients.append(values[0])
        values = [right - left for left, right in zip(values, values[1:])]
    charged = sum(
        comb(length, index) * alphabet**index
        for index, value in enumerate(coefficients)
        if value
    )
    incidences = ((1 + bits) ** length - (1 - bits) ** length) // 2
    free = ((3 * alphabet - 2) ** length - (2 - alphabet) ** length) // 2
    return {
        "L": length,
        "q": alphabet,
        "log2_q": bits,
        "labels": alphabet**length,
        "gram_rank_D": length * (alphabet - 2) + 2,
        "charged_rectangles": charged,
        "charged_coefficients": coefficients,
        "free_rectangles": free,
        "free_incidence_per_label_per_side": incidences,
    }


def central_predictor(m, degree):
    """Odd central-count polynomial, with complementary shifts identified.

    At m<=31, interpolation denominators are invertible and R<=2^30 is
    below the BabyBear modulus, so all Vandermonde nodes can be distinct
    in the base field. Horner evaluation needs exactly degree pencils per predictor
    application.  This is a field specialization, not the universal paper's
    matrix-root implementation.
    """
    require(3 <= m <= 31 and m % 2 == 1, "base-field schedule m must be odd, between 3 and 31")
    require(1 <= degree <= m and degree % 2 == 1, "degree must be odd and at most m")
    lower = (m - degree) // 2
    rows = 1 << (m - 1)
    exceptions = sum(comb(m, index) for index in range(lower))
    applications = 1 if exceptions == 0 else 4
    return {
        "m": m,
        "degree": degree,
        "window": [lower, m - lower],
        "repair_rows_R": rows,
        "exception_rows_s": exceptions,
        "predictor_applications": applications,
        "pencil_stages": applications * degree,
    }


def schedule_budget(m, degree, length, alphabet, reuse_binary_endpoints=False):
    predictor = central_predictor(m, degree)
    route = route_parameters(length, alphabet)
    require(
        not reuse_binary_endpoints or alphabet == 2,
        "the declared endpoint cache is proved only for q=2",
    )
    rows = predictor["repair_rows_R"]
    labels = route["labels"]
    dimension = route["gram_rank_D"]
    arity = 2 * (m + dimension - 1)
    charged = 2 * dimension * rows * m * route["charged_rectangles"]
    incidences = 1 if reuse_binary_endpoints else route["free_incidence_per_label_per_side"]
    free = 2 * dimension * rows * labels * incidences
    pencil_calls = charged + free
    conversions = 4 * predictor["exception_rows_s"] * labels
    sigma = predictor["pencil_stages"] * pencil_calls + conversions * arity
    width = rows * labels
    return {
        **predictor,
        "L": length,
        "q": alphabet,
        "labels": labels,
        "gram_rank_D": dimension,
        "arity_A": arity,
        "batch_width_W": width,
        "charged_rectangles": route["charged_rectangles"],
        "free_rectangles": route["free_rectangles"],
        "free_incidence_per_label_per_side": route["free_incidence_per_label_per_side"],
        "reuse_binary_endpoints": reuse_binary_endpoints,
        "charged_axis_calls_per_pencil": charged,
        "free_axis_calls_per_pencil": free,
        "axis_calls_per_pencil": pencil_calls,
        "full_row_spectral_conversions": conversions,
        "axis_calls_for_spectral_conversions": conversions * arity,
        "call_count_sigma": sigma,
        "sigma_over_W": rational(Fraction(sigma, width)),
        "conversion_cost_over_direct": rational(Fraction(4 * predictor["exception_rows_s"], rows)),
        "saving_below_direct_A": sigma < arity * width,
    }


def recursion_certificate(arity, width, sigma, theta=Fraction(3, 4)):
    """Validate the strict inequality, then find the least padding exponent.

    This checks a supplied call budget.  Acceptance does not execute or
    independently establish the algorithm represented by that budget.
    """
    theta = Fraction(theta)
    require(arity >= 2 and width >= 1 and sigma >= 1, "require A>=2, W>=1, sigma>=1")
    require(max(arity, width, sigma).bit_length() <= 4096, "certificate integers exceed 4096 bits")
    require(Fraction(1, 2) < theta < 1, "require 1/2 < theta < 1")
    require(theta.denominator <= 128, "theta denominator must not exceed 128")
    p, q = theta.numerator, theta.denominator
    result = {
        "arity_A": arity,
        "batch_width_W": width,
        "call_count_sigma": sigma,
        "theta": rational(theta),
        "accepted": False,
    }
    sigma_power = sigma**q
    threshold = arity**p * width**q
    if sigma_power >= threshold:
        result["reason"] = "strict initial inequality sigma^q < A^p W^q fails"
        return result

    def padded(exponent):
        rows = 1 << exponent
        return sigma_power * (rows + width)**q < threshold << (q * exponent)

    upper = 0
    if not padded(upper):
        upper = 1
        while not padded(upper):
            upper *= 2
    lower = -1
    while upper - lower > 1:
        middle = (upper + lower) // 2
        if padded(middle):
            upper = middle
        else:
            lower = middle
    result.update({
        "accepted": True,
        "minimum_padding_r": upper,
        "first_positive_child_k": arity + upper,
        "first_two_recursive_levels_k": arity**2 + (arity + 1) * upper,
        "reason": "strict initial and padded inequalities pass exact integer comparison",
    })
    return result


def plan_recursion_level(k, certificate):
    """Return volume accounting for one declared recursion level; no dispatch."""
    require(0 <= k <= 4096, "planned exponent k must be between 0 and 4096")
    if not certificate["accepted"]:
        return {"k": k, "status": "rejected", "reason": certificate["reason"]}
    arity = certificate["arity_A"]
    width = certificate["batch_width_W"]
    sigma = certificate["call_count_sigma"]
    padding = certificate["minimum_padding_r"]
    child = (k - padding) // arity
    if child <= 0:
        return {"k": k, "status": "base_case", "child_f": 0}
    inactive = k - arity * child
    independent = 1 << inactive
    batches = (independent + width - 1) // width
    axis_volume = 1 << (arity * child)
    fibers = 1 << ((arity - 1) * child)
    return {
        "k": k,
        "status": "planned_only",
        "child_f": child,
        "inactive_digits_s": inactive,
        "independent_input_rows": independent,
        "batches": batches,
        "recursive_axis_calls": sigma * batches,
        "entries_per_axis_call": axis_volume,
        "fibers_per_axis_call": fibers,
        "child_axis_entry_volume": sigma * batches * axis_volume,
        "child_fiber_transform_count": sigma * batches * fibers,
    }


def best_odd_cubic(m):
    """Exhaust all competitive odd cubics over BabyBear on these count levels.

    A cubic matching at most one positive level loses to an interpolant
    through the two heaviest levels.  Every remaining candidate is uniquely
    determined by a pair of levels, since the interpolation determinants
    here are nonzero modulo BabyBear.  Rational coefficients describe those
    field elements without changing this exhaustive field comparison.
    """
    require(3 <= m <= 63 and m % 2 == 1, "cubic m must be odd, between 3 and 63")
    best = None
    for first, second in itertools.combinations(range(1, m + 1, 2), 2):
        y_first = (-1) ** ((m - first) // 2)
        y_second = (-1) ** ((m - second) // 2)
        cubic = (Fraction(y_second, second) - Fraction(y_first, first)) / (second**2 - first**2)
        linear = Fraction(y_first, first) - cubic * first**2
        cubic_mod = cubic.numerator * pow(cubic.denominator, -1, MODULUS) % MODULUS
        linear_mod = linear.numerator * pow(linear.denominator, -1, MODULUS) % MODULUS
        good = sum(
            2 * comb(m, (m - level) // 2)
            for level in range(1, m + 1, 2)
            if (linear_mod * level + cubic_mod * level**3) % MODULUS
            == (-1) ** ((m - level) // 2) % MODULUS
        )
        candidate = (good, -first, -second, linear, cubic)
        if best is None or candidate > best:
            best = candidate
    good, first, second, linear, cubic = best
    return {
        "m": m,
        "positive_interpolation_levels": [-first, -second],
        "coefficient_of_S": rational(linear),
        "coefficient_of_S_cubed": rational(cubic),
        "good_compressed_shifts": good // 2,
        "repair_rows_R": 1 << (m - 1),
        "exception_rows_s": ((1 << m) - good) // 2,
        "conversion_cost_over_direct": rational(Fraction(4 * ((1 << m) - good), 1 << m)),
        "scope": "all odd cubics over BabyBear on these bounded count levels",
    }


def bounded_search(max_address_bits, max_shift_bits, max_m, max_length, max_q_bits, theta):
    """Search only small central-count/Horner schedules; do not build rows."""
    candidates = []
    p, q = theta.numerator, theta.denominator
    count = 0
    passing = 0
    below_direct = 0
    conversion_rejections = 0
    for m in range(3, min(max_m, max_shift_bits + 1) + 1, 2):
        for length in range(2, max_length + 1):
            for bits in range(1, max_q_bits + 1):
                alphabet = 1 << bits
                arity = 2 * (m + length * (alphabet - 2) + 1)
                if arity > max_address_bits:
                    continue
                for degree in range(1, m + 1, 2):
                    budget = schedule_budget(m, degree, length, alphabet, alphabet == 2)
                    sigma, width = budget["call_count_sigma"], budget["batch_width_W"]
                    score = Fraction(sigma**q, width**q * arity**p)
                    count += 1
                    passing += score < 1
                    below_direct += sigma < arity * width
                    conversion_rejections += budget["axis_calls_for_spectral_conversions"] >= width * arity
                    candidates.append((score, count, budget))
                    candidates.sort(key=lambda item: (item[0], item[1]))
                    if len(candidates) > 6:
                        candidates.pop()
    return {
        "bounds": {
            "max_address_bits_at_f1": max_address_bits,
            "max_compressed_shift_bits": max_shift_bits,
            "max_m": max_m,
            "max_L": max_length,
            "max_log2_q": max_q_bits,
        },
        "theta": rational(theta),
        "candidate_count": count,
        "strict_saving_count": passing,
        "saving_below_direct_count": below_direct,
        "conversion_only_rejections_below_A": conversion_rejections,
        "best_candidates": [item[2] for item in candidates],
        "scope": "declared central-count Horner schedules; q=2 endpoint caching, literal endpoints for q>=4",
        "coverage_limits": [
            "Counts axis calls only; field operation counts and wall-clock performance are outside this search.",
            "Generic parameter programs are not executed; these are budgets for the stated algebraic schedules.",
        ],
    }


def large_paper_bound():
    """One explicit finite upper-budget certificate for the universal recipe.

    The finite constants below are intentionally not a runnable-size plan.
    Only integer sizes and the call-ratio bound are evaluated.
    """
    m = (1 << 1024) + 1
    route = route_parameters(16, 1 << 128)
    dimension, labels = route["gram_rank_D"], route["labels"]
    arity = 2 * (m + dimension - 1)
    r_count = (2 * m - 1).bit_length()
    radius = ceil_sqrt(2 * m * r_count)
    predictor_degree = 2 * radius + 1
    root_exponent = 1 << (predictor_degree - 1).bit_length()
    check(
        [index for index, value in enumerate(route["charged_coefficients"]) if value]
        == list(range(1, 9)),
        "large bound charged coefficient support mismatch",
    )
    pencil = 2 * dimension * (
        Fraction(m * route["charged_rectangles"], labels)
        + route["free_incidence_per_label_per_side"]
    )
    bound = 4 * root_exponent * pencil + Fraction(2 * arity, m**3)
    check(bound.numerator**4 < arity**3 * bound.denominator**4, "large finite paper bound failed")
    check(bound < 1 << 764 and arity > 1 << 1025, "large finite power-of-two bounds failed")
    check(root_exponent == 1 << 519, "paper matrix-root exponent mismatch")
    return {
        "status": "exact_finite_upper_budget_certificate_only",
        "L": 16,
        "q": "2^128",
        "m": "2^1024 + 1",
        "labels": "2^2048",
        "gram_rank_D": "16*(2^128 - 2) + 2",
        "arity_A": "2^1025 + 2^133 - 60",
        "r_count": r_count,
        "predictor_degree": "d = 2*ceil(sqrt(2*m*1026)) + 1",
        "matrix_root_exponent_b": "2^519",
        "charged_rectangles_C": "sum(binomial(16,j)*(2^128)^j, j=1..8)",
        "free_incidence_I": "(129^16 - 127^16)/2",
        "sigma_over_W_upper_bound_K": "8*b*D*(I + m*C/q^16) + 2*A/m^3",
        "theta": rational(Fraction(3, 4)),
        "exact_comparison_K_fourth_lt_A_cubed": True,
        "simpler_exact_bounds": ["K < 2^764", "A > 2^1025", "4*764 < 3*1025"],
        "finite_batch_construction": {
            "monomial_slots": "h=(m+1)^d, padded with zero terms",
            "unexpanded_repair_rows": "R=2^m*b^h=2^t, t=m+519*h",
            "exception_bound": "s=floor(R/(2*m^3))",
            "extension_rank": "E=2^(t-1)",
            "expanded_batch_width": "W=E*R*q^16",
            "expanded_calls": "sigma=E*(8*b*D*R*(m*C+q^16*I)+4*s*q^16*A)",
        },
        "limits": [
            "The matrix-root and cyclotomic-extension constructions are symbolic and have not been executed.",
            "The call model does not establish a CPU crossover, memory feasibility, or a cyclic-NTT reduction.",
            "The explicit sizes are astronomical: even log2 of one f=1 array length is A>2^1025.",
        ],
    }


def gf2_rank(columns):
    pivots = {}
    for column in columns:
        while column:
            bit = column.bit_length() - 1
            if bit not in pivots:
                pivots[bit] = column
                break
            column ^= pivots[bit]
    return len(pivots)


def enumerate_route_check(length, alphabet):
    """Independently enumerate small rectangle identities and endpoint ranks."""
    route = route_parameters(length, alphabet)
    labels = list(itertools.product(range(alphabet), repeat=length))
    size = len(labels)
    gram_columns = [
        sum(((1 + sum(a != b for a, b in zip(source, target))) % 2) << index
            for index, source in enumerate(labels))
        for target in labels
    ]
    check(gf2_rank(gram_columns) == route["gram_rank_D"], "enumerated Gram rank mismatch")
    total = [[Fraction(0) for _ in labels] for _ in labels]
    charged_count = 0
    for order, coefficient in enumerate(route["charged_coefficients"]):
        if not coefficient:
            continue
        for positions in itertools.combinations(range(length), order):
            for letters in itertools.product(range(alphabet), repeat=order):
                members = [i for i, label in enumerate(labels)
                           if all(label[pos] == value for pos, value in zip(positions, letters))]
                for source in members:
                    for target in members:
                        total[target][source] += coefficient
                charged_count += 1
    choices = []
    bits = route["log2_q"]
    for bit in range(bits):
        suffix = 1 << (bits - bit - 1)
        for prefix in range(1 << bit):
            left = tuple(range(prefix * 2 * suffix, (prefix * 2 + 1) * suffix))
            right = tuple(range((prefix * 2 + 1) * suffix, (prefix * 2 + 2) * suffix))
            choices.extend(((left, right), (right, left)))
    free_count = 0
    incidence_in = [0] * size
    incidence_out = [0] * size
    endpoint_calls = 0
    for distance in range(1, length + 1, 2):
        weight = Fraction(-1)
        for index in range(1, length // 2 + 1):
            weight *= Fraction(2 * index - distance, 2 * index)
        for unequal in itertools.combinations(range(length), distance):
            equal = [i for i in range(length) if i not in unequal]
            for common in itertools.product(range(alphabet), repeat=len(equal)):
                for different in itertools.product(choices, repeat=distance):
                    source_sets = [None] * length
                    target_sets = [None] * length
                    for index, letter in zip(equal, common):
                        source_sets[index] = target_sets[index] = (letter,)
                    for index, pair in zip(unequal, different):
                        source_sets[index], target_sets[index] = pair
                    sources = [i for i, label in enumerate(labels)
                               if all(value in letters for value, letters in zip(label, source_sets))]
                    targets = [i for i, label in enumerate(labels)
                               if all(value in letters for value, letters in zip(label, target_sets))]
                    h = gf2_rank([gram_columns[index] for index in targets])
                    check(h == 1 + sum(len(part) - 1 for part in target_sets), "endpoint span rank mismatch")
                    endpoint_calls += 2 * (len(sources) * h + len(targets) * (route["gram_rank_D"] - h))
                    for source in sources:
                        incidence_in[source] += 1
                        for target in targets:
                            check((gram_columns[target] >> source) & 1 == 0, "nonorthogonal free rectangle")
                            total[target][source] += weight
                    for target in targets:
                        incidence_out[target] += 1
                    free_count += 1
    check(charged_count == route["charged_rectangles"], "charged rectangle count mismatch")
    check(free_count == route["free_rectangles"], "free rectangle count mismatch")
    check(all(value == route["free_incidence_per_label_per_side"] for value in incidence_in + incidence_out), "free incidence mismatch")
    check(endpoint_calls == 2 * route["gram_rank_D"] * size * route["free_incidence_per_label_per_side"], "literal endpoint call count mismatch")
    check(all(total[i][j] == int(i == j) for i in range(size) for j in range(size)), "weighted rectangle identity failed")


def self_check():
    for length, alphabet in ((2, 2), (3, 2), (2, 4)):
        enumerate_route_check(length, alphabet)
    literal = schedule_budget(5, 3, 2, 2)
    cached = schedule_budget(5, 3, 2, 2, True)
    check((literal["call_count_sigma"], cached["call_count_sigma"]) == (21696, 18624), "m5 schedule call accounting mismatch")
    check(cached["batch_width_W"] == 64 and cached["arity_A"] == 12, "m5 shape mismatch")
    rejected = recursion_certificate(12, 64, 18624)
    check(not rejected["accepted"] and "minimum_padding_r" not in rejected, "failed certificate received padding")
    equality = recursion_certificate(16, 16, 128)
    check(not equality["accepted"], "strict initial boundary accepted equality")
    synthetic = recursion_certificate(16, 16, 64)
    check(synthetic["minimum_padding_r"] == 5, "strict padded boundary mismatch")
    check(synthetic["first_two_recursive_levels_k"] == 341, "two-level boundary mismatch")
    check(plan_recursion_level(20, synthetic)["status"] == "base_case", "base boundary mismatch")
    first = plan_recursion_level(21, synthetic)
    check((first["child_f"], first["inactive_digits_s"], first["batches"]) == (1, 5, 2), "first level shape mismatch")
    check(first["child_axis_entry_volume"] == 64 * 2 * (1 << 16), "child volume mismatch")
    check(first["fibers_per_axis_call"] == 1 << 15, "fiber count mismatch")
    check(plan_recursion_level(340, synthetic)["child_f"] == 20, "lower two-level boundary mismatch")
    check(plan_recursion_level(341, synthetic)["child_f"] == 21, "two-level boundary mismatch")
    check(plan_recursion_level(27, rejected)["status"] == "rejected", "uncertified recursion was planned")
    verified_cubics = []
    for m, expected in ((3, 0), (5, 1), (7, 8), (9, 46), (11, 232), (13, 1093)):
        cubic = best_odd_cubic(m)
        check(cubic["exception_rows_s"] == expected, "exhaustive odd cubic count mismatch")
        verified_cubics.append(cubic)
    # The proposed shared final-lift polynomial identity is checked but its
    # lower call budget is deliberately not included in the executed audit.
    for spectrum in range(32):
        query = [-1 if spectrum >> j & 1 else 1 for j in range(5)]
        for shift in range(16):
            terms = [(-value if shift >> j & 1 else value) for j, value in enumerate(query)]
            sign = -1 if shift.bit_count() % 2 else 1
            predictor = sign * Fraction(7 * sum(terms) - sum(terms) ** 3, 6)
            expanded = -sign * (sum(terms) + sum(terms[i] * terms[j] * terms[k]
                               for i, j, k in itertools.combinations(range(5), 3)))
            check(predictor == expanded, "shared-lift cubic identity failed")
    for value in ("1e1000000000", "3/0", "1/2", "1/1", "3/0000004"):
        try:
            parse_theta(value)
        except argparse.ArgumentTypeError:
            pass
        else:
            raise RuntimeError("unbounded or invalid theta accepted")
    check(parse_theta("3/4") == Fraction(3, 4), "rational theta parsing failed")
    try:
        central_predictor(33, 3)
    except ValueError:
        pass
    else:
        raise RuntimeError("base-field schedule exceeded its Vandermonde-node bound")
    return verified_cubics


def bounded_integer(lower, upper):
    def parse(value):
        number = int(value)
        if not lower <= number <= upper:
            raise argparse.ArgumentTypeError(f"require {lower} <= value <= {upper}")
        return number
    return parse


def parse_theta(value):
    try:
        require(len(value) <= 7 and re.fullmatch(r"[0-9]{1,3}/[0-9]{1,3}", value) is not None,
                "theta must be a bounded integer fraction such as 3/4")
        theta = Fraction(value)
        require(Fraction(1, 2) < theta < 1 and theta.denominator <= 128, "require 1/2<theta<1 and denominator<=128")
        return theta
    except (ValueError, ZeroDivisionError) as error:
        raise argparse.ArgumentTypeError(str(error)) from error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-address-bits", type=bounded_integer(1, 256), default=27)
    parser.add_argument("--max-shift-bits", type=bounded_integer(2, 30), default=16)
    parser.add_argument("--max-m", type=bounded_integer(3, 31), default=17)
    parser.add_argument("--max-L", type=bounded_integer(2, 32), default=8)
    parser.add_argument("--max-q-bits", type=bounded_integer(1, 8), default=4)
    parser.add_argument("--theta", type=parse_theta, default=Fraction(3, 4))
    parser.add_argument("--plan-k", type=bounded_integer(0, 4096), default=27)
    parser.add_argument("--include-paper-bound", action="store_true")
    options = parser.parse_args()
    verified_cubics = self_check()
    cached = schedule_budget(5, 3, 2, 2, True)
    actual_certificate = recursion_certificate(cached["arity_A"], cached["batch_width_W"], cached["call_count_sigma"], options.theta)
    synthetic = recursion_certificate(16, 16, 64, Fraction(3, 4))
    result = {
        "schema": "finite-fourier-lab/paper-template-budget-v1",
        "scope": "exact call accounting and bounded plans; no array execution or wall-clock claim",
        "source_revision": REVISION,
        "sources": {"repair": SOURCE + "repair.tex", "routing_and_recursion": SOURCE + "kernel.tex"},
        "implemented_m5_cached_schedule": cached,
        "m5_literal_endpoint_schedule": schedule_budget(5, 3, 2, 2),
        "implemented_schedule_recursion_certificate": actual_certificate,
        "implemented_schedule_recursion_plan": plan_recursion_level(options.plan_k, actual_certificate),
        "synthetic_certificate_for_planner_verification_only": synthetic,
        "synthetic_plan_at_first_two_levels": plan_recursion_level(341, synthetic),
        "small_odd_cubic_search": verified_cubics,
        "bounded_parameter_search": bounded_search(
            options.max_address_bits, options.max_shift_bits, options.max_m,
            options.max_L, options.max_q_bits, options.theta,
        ),
        "q2_schedule_obstruction": {
            "claim": "at least two pencils cannot beat A for this charged common-transform schedule, for any L and odd m>=3",
            "reason": "p(distance) restricts to identity on each parity class, so charged rank-one rectangles C>=2^(L-1); D=2 gives charged calls/input/pencil>=2m",
            "comparison": "two pencils cost at least 4m > 2m+2 = A, before free endpoints or repair conversions",
            "scope": "this rectangle charging and per-query schedule only; not a universal lower bound",
        },
        "unexecuted_final_lift_opportunity": {
            "identity": "P_beta = -(-1)^|beta|*(sum_i epsilon_i Q_i + sum_{i<j<k} epsilon_i epsilon_j epsilon_k Q_i Q_j Q_k)",
            "candidate_query_calls_per_label": 19,
            "construction": "five singles, four pairs inside partition {0,1}|{2,3,4}, and ten triples; each triple contains a stored pair",
            "not_included_in_implemented_call_budget": True,
        },
        "self_checks": "passed: rectangle identities, Gram and endpoint ranks, call totals, strict recursion boundaries, cubic enumeration, lift identity",
        "limits": [
            "A budget is tied to its declared schedule; lower algebraic bounds do not prove that schedule was executed.",
            "The bounded search is not a universal impossibility result or a crossover estimate.",
            "The recursion planner reports volumes and never dispatches transforms.",
            "Four full-row conversions per exceptional row are charged at A axis calls each, independently at every routing label.",
        ],
    }
    if options.include_paper_bound:
        result["explicit_large_paper_bound"] = large_paper_bound()
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
