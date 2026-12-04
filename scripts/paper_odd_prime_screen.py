#!/usr/bin/env python3
"""Bounded exact oracles for the pinned paper's odd-prime routes.

Research certificates only: no benchmarks, external packages, or prover edits.
All positive conclusions are identities; all rejection bounds name their model.
"""

import hashlib
import itertools
import json
import subprocess
from fractions import Fraction
from math import comb, isqrt, log2
from pathlib import Path

P = 2013265921
REVISION = "3344da59991ed94f9ba711217b29c1d760badfa6"
SOURCE = (
    "https://github.com/openai/math/blob/" + REVISION
    + "/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-"
    "November-24-2026/build/"
)

if not __debug__:
    raise SystemExit("This certificate requires assertions; run without -O.")


def provenance():
    script = Path(__file__).resolve()
    try:
        revision = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=script.parent.parent,
            stderr=subprocess.DEVNULL, text=True, timeout=5,
        ).strip()
    except (OSError, subprocess.SubprocessError):
        revision = None
    return {"script_sha256": hashlib.sha256(script.read_bytes()).hexdigest(),
            "repository_revision_at_run": revision,
            "paper_revision": REVISION,
            "field_modulus": P}


def root(order):
    assert (P - 1) % order == 0
    factors = [x for x in range(2, order + 1) if order % x == 0
               and all(x % d for d in range(2, isqrt(x) + 1))]
    for base in range(2, 100):
        value = pow(base, (P - 1) // order, P)
        if all(pow(value, order // q, P) != 1 for q in factors):
            assert pow(value, order, P) == 1
            return value
    raise AssertionError("no root found in bounded base search")


def rank(matrix, modulus):
    a = [[x % modulus for x in row] for row in matrix]
    pivot = 0
    for col in range(len(a[0])):
        candidate = next((i for i in range(pivot, len(a)) if a[i][col]), None)
        if candidate is None:
            continue
        a[pivot], a[candidate] = a[candidate], a[pivot]
        scale = pow(a[pivot][col], -1, modulus)
        a[pivot] = [x * scale % modulus for x in a[pivot]]
        for i in range(pivot + 1, len(a)):
            scale = a[i][col]
            if scale:
                a[i] = [(x - scale * y) % modulus
                        for x, y in zip(a[i], a[pivot])]
        pivot += 1
        if pivot == len(a):
            break
    return pivot


def paired_kernel_oracle(ell):
    zeta = root(ell)
    inv_ell = pow(ell, -1, P)
    checks = 0
    for a in range(1, ell):
        inv_a = pow(a, -1, ell)
        for x, y, s, t in itertools.product(range(ell), repeat=4):
            spectral = sum(pow(zeta, ((x-s)*u + (y-t)*v + a*u*v) % ell, P)
                           for u, v in itertools.product(range(ell), repeat=2))
            spectral = spectral * inv_ell**2 % P
            kernel = inv_ell * pow(zeta, (x-s)*(t-y)*inv_a % ell, P) % P
            assert spectral == kernel
            checks += 1
    return {"ell": ell, "root": zeta, "coefficient_checks": checks,
            "identity": "inverse Fourier of zeta^(aXZ) equals ell^-1 zeta^((x-s)(t-y)/a)"}


def hamming_oracle(ell):
    # The smallest literal L>=ell and nontrivial power-of-two q.
    q, width, m = 2, ell, ell + 1
    labels = list(itertools.product(range(q), repeat=width))
    distance = [[sum(x != y for x, y in zip(v, w)) for w in labels]
                for v in labels]
    gram = [[(1 - pow(k, ell - 1, ell)) % ell for k in row]
            for row in distance]
    charged = [[(1 - k * pow(ell, -1, P)) % P for k in row]
               for row in distance]
    d = rank(gram, ell)
    charged_rank = rank(charged, P)
    assert d == 2**(ell - 1)
    assert charged_rank == ell + 1
    for i, v in enumerate(labels):
        for j, w in enumerate(labels):
            rectangles = sum(int(v[h] == letter and w[h] == letter)
                             for h in range(width) for letter in range(q))
            assert charged[i][j] == rectangles * pow(ell, -1, P) % P
            remainder = (int(i == j) - charged[i][j]) % P
            if remainder:
                assert gram[i][j] == 0
    a = 2*(m+d-1)
    return {"ell": ell, "q": q, "L": width, "m": m,
            "charged_cost_model": "Separate 2D-call kernels per rectangle and active query power; all m*(ell-1) powers active; no fusion",
            "labels": len(labels), "gram_rank_D": d,
            "charged_rank": charged_rank, "literal_charged_rectangles": 2*ell,
            "A": a, "row_entries_f1": ell**a,
            "shift_rows_lower_bound": ell**m,
            "total_entries_before_matrix_root_or_extension": ell**a * ell**m * len(labels),
            "charged_calls_per_row_per_power_rank_lower_bound": str(Fraction(2*d*m*charged_rank, len(labels))),
            "charged_calls_per_row_all_powers_rank_lower_bound": str(Fraction(2*d*m*charged_rank*(ell-1), len(labels))),
            "literal_charged_calls_per_row_all_powers": str(Fraction(2*d*m*2*ell*(ell-1), len(labels))),
            "direct_axis_calls_per_row": a}


def two_dimensional_geometry_oracle(ell):
    forms = 0
    forms_with_free_pair = 0
    for a, b, c in itertools.product(range(ell), repeat=3):
        if (a*c-b*b) % ell == 0:
            continue
        forms += 1
        def pairing(x, y):
            return (a*x[0]*y[0]+b*(x[0]*y[1]+x[1]*y[0])+c*x[1]*y[1]) % ell
        unit = [v for v in itertools.product(range(ell), repeat=2)
                if pairing(v, v) == 1]
        pair = next(((v, w) for v in unit for w in unit if pairing(v, w) == 0), None)
        if pair is None:
            continue
        forms_with_free_pair += 1
        v, w = pair
        # Orthogonal norm-one vectors are a basis. Relative to this basis,
        # x^2+y^2=1 has precisely these four solutions for ell=3 or 5.
        assert set(unit) == {v, w, tuple(-x % ell for x in v), tuple(-x % ell for x in w)}
    return {"ell": ell, "nondegenerate_symmetric_forms_checked": forms,
            "forms_with_orthogonal_norm_one_pair": forms_with_free_pair,
            "unit_vectors_when_free_pair_exists": 4,
            "geometry": "two orthogonal direction lines, with two signs each"}


def count_distribution(ell, m):
    distribution = [1]
    for _ in range(m):
        updated = [0] * (len(distribution) + ell - 1)
        for c, count in enumerate(distribution):
            for digit in range(ell):
                updated[c+digit] += count
        distribution = updated
    assert sum(distribution) == ell**m
    return distribution


def integer_binomial(n, h):
    if n >= 0:
        return comb(n, h) if h <= n else 0
    return (-1)**h * comb(h-n-1, h)


def predictor_values(ell, m, lower, upper):
    zeta = root(ell)
    degree = upper-lower
    return [pow(zeta, lower % ell, P) * sum(
                pow(zeta-1, h, P) * integer_binomial(c-lower, h)
                for h in range(degree+1)) % P
            for c in range(m*(ell-1)+1)]


def strict_degree_window_screen(ell, m):
    zeta = root(ell)
    distribution = count_distribution(ell, m)
    best = None
    windows = 0
    for lower in range(len(distribution)):
        for upper in range(lower, min(len(distribution), lower+m)):
            windows += 1
            vals = predictor_values(ell, m, lower, upper)
            bad = sum(count for c, count in enumerate(distribution)
                      if vals[c] != pow(zeta, c % ell, P))
            candidate = (bad, upper-lower, lower, upper)
            if best is None or candidate < best:
                best = candidate
    bad, degree, lower, upper = best
    return {"ell": ell, "m": m, "count_distribution": distribution,
            "windows_screened": windows,
            "best_window_among_degree_bound_below_m": [lower, upper],
            "degree_bound": degree, "actual_bad_shifts": bad,
            "all_shifts": ell**m,
            "hermite_full_conversions_per_input": str(Fraction(4*bad, ell**m)),
            "includes_accidental_correct_counts_outside_window": True}


def published_window(ell, m):
    r = (2*m-1).bit_length()
    t = 2*m*r
    radius = isqrt(t)
    radius += radius*radius < t
    radius *= ell-1
    lower = m*(ell-1)//2-radius
    upper = (m*(ell-1)+1)//2+radius
    degree = upper-lower
    b = ell
    while b < max(2, degree):
        b *= ell
    return {"m": m, "window": [lower, upper], "degree_bound": degree,
            "matrix_root_exponent": b, "hermite_pencil_stages": (ell+2)*b}


def published_screen(ell):
    omitted = next(published_window(ell, m) for m in range(ell+1, 20001, ell)
                   if published_window(ell, m)["degree_bound"] < m*(ell-1))
    reduced = next(published_window(ell, m) for m in range(ell+1, 20001, ell)
                   if published_window(ell, m)["degree_bound"] < m)
    return {"ell": ell, "first_prescribed_window_omitting_a_count": omitted,
            "first_prescribed_degree_bound_below_m": reduced,
            "search_domain": "m > 1, m = 1 mod ell; increasing order",
            "minimum_row_entries_log2_at_degree_gate": 2*reduced["m"]*log2(ell)}


def dft(values, zeta, inverse=False):
    n = len(values)
    if inverse:
        zeta = pow(zeta, -1, P)
    result = [sum(value * pow(zeta, i*j % n, P)
                  for j, value in enumerate(values)) % P for i in range(n)]
    if inverse:
        result = [value*pow(n, -1, P) % P for value in result]
    return result


def ordinary_product(a, b):
    result = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] = (result[i+j]+x*y) % P
    return result


def packing_oracle():
    # This is exactly mixed-radix packing with e=1, not a new asymptotic FFT.
    n, r, n_cyclic = 16, 9, 15
    assert 8*n <= r*n_cyclic <= 9*n
    r_input = (r+1)//2
    # Check no-wrap and gathering for every pair of occupied input monomials.
    for left, right in itertools.product(range(n), repeat=2):
        left_j, left_degree = divmod(left, r_input)
        right_j, right_degree = divmod(right, r_input)
        assert left_degree + right_degree < r
        assert left_j + right_j < n_cyclic
        assert left_degree+right_degree+r_input*(left_j+right_j) == left+right
    zeta = root(n_cyclic)
    a = [(17*i*i+5*i+3) % P for i in range(n)]
    b = [(11*i*i*i+7*i+1) % P for i in range(n)]
    spectra = []
    for operand in [a, b]:
        packed = [[0]*r for _ in range(n_cyclic)]
        for i, value in enumerate(operand):
            j, degree = divmod(i, r_input)
            packed[j][degree] = value
        transformed = [[0]*r for _ in range(n_cyclic)]
        for degree in range(r):
            column = dft([row[degree] for row in packed], zeta)
            for j, value in enumerate(column):
                transformed[j][degree] = value
        spectra.append(transformed)
    products = [ordinary_product(x, y)[:r] for x, y in zip(*spectra)]
    unpacked = [[0]*r for _ in range(n_cyclic)]
    for degree in range(r):
        column = dft([row[degree] for row in products], zeta, inverse=True)
        for j, value in enumerate(column):
            unpacked[j][degree] = value
    answer = [0]*(2*n-1)
    for j, row in enumerate(unpacked):
        for degree, value in enumerate(row):
            index = degree+r_input*j
            if index < len(answer):
                answer[index] = (answer[index]+value) % P
            else:
                assert value == 0
    assert answer == ordinary_product(a, b)
    return {"n": n, "e": 1, "r": r, "N": n_cyclic,
            "packing_volume": r*n_cyclic, "product_coefficients_checked": len(answer),
            "input_index_pairs_checked_for_no_wrap_and_gathering": n*n,
            "transformed_synthetic_operand_pairs_checked": 1,
            "outer_transform_root": zeta}


def next_power_two(n):
    return 1 << (n-1).bit_length()


def packing_ntt_child_screen():
    # Conventional full convolution for every pointwise jet multiplication.
    # Count only its three FFTs. Outer transforms and field reductions add cost.
    cases = []
    for logn in [13, 18]:
        n = 1 << logn
        for e, n_cyclic in [(1, 3), (1, 5), (1, 15), (3, 105), (2, 93), (2, 465)]:
            assert pow(P, e, n_cyclic) == 1
            assert all(pow(P, smaller, n_cyclic) != 1 for smaller in range(1, e))
            r = (8*n+e*n_cyclic-1)//(e*n_cyclic)
            assert 8*n <= e*r*n_cyclic <= 9*n
            operand_length = (2*e-1)*(r-1)+e
            child_ntt = next_power_two(2*operand_length-1)
            assert (P-1) % child_ntt == 0
            ratio = Fraction(n_cyclic*child_ntt*(child_ntt.bit_length()-1),
                             2*n*(logn+1))
            cases.append({"n": n, "e": e, "N": n_cyclic, "r": r,
                          "extension_degree_scope": "minimum degree for an N-th root over BabyBear",
                          "base_field_volume": e*r*n_cyclic,
                          "jet_kronecker_operand_length": operand_length,
                          "point_product_NTT_length": child_ntt,
                          "point_NTT_butterflies_vs_direct_product_ratio": str(ratio),
                          "ratio_float": float(ratio),
                          "paper_recursive_argument_6er_below_n": 6*e*r < n})
    return cases


def main():
    assert P-1 == 3*5*(1 << 27)
    report = {
        "schema_version": 1,
        "provenance": provenance(),
        "source_revision": REVISION,
        "source_equations": {
            "query_and_arity": SOURCE + "kernel.tex#L48-L74",
            "hamming_and_rectangles": SOURCE + "kernel.tex#L115-L164",
            "generic_predictor": SOURCE + "repair.tex#L64-L111",
            "matrix_root": SOURCE + "repair.tex#L128-L175",
            "pencil_stages": SOURCE + "repair.tex#L245-L263",
            "hermite_repair": SOURCE + "repair.tex#L188-L240",
            "jet_packing": SOURCE + "packing.tex#L37-L67",
            "jet_kronecker": SOURCE + "packing.tex#L141-L161",
        },
        "base_field_grid": {"factorization_of_p_minus_one": "3*5*2^27",
                            "available_distinct_odd_prime_axes": [3, 5],
                            "maximum_squarefree_odd_grid_N": 15},
        "paired_kernel_oracles": [paired_kernel_oracle(ell) for ell in [3, 5]],
        "minimum_literal_hamming_instances": [hamming_oracle(ell) for ell in [3, 5]],
        "small_geometry_oracles": [two_dimensional_geometry_oracle(ell) for ell in [3, 5]],
        "published_window_gates": [published_screen(ell) for ell in [3, 5]],
        "small_predictor_screens": [strict_degree_window_screen(ell, m)
                                    for ell, m in [(3, 2), (3, 3), (3, 4), (5, 2), (5, 3), (5, 6)]],
        "jet_packing_identity_oracle": packing_oracle(),
        "ordinary_NTT_instantiation_of_point_products": packing_ntt_child_screen(),
        "scope": [
            "No implementation or timing claim for an odd-prime saving template.",
            "No cyclic-NTT bridge is established by these tensor identities.",
            "Bounded identities and parameter screens do not establish a uniform-f saving construction.",
            "Charged-rank counts presume separate ordinary 2D-axis kernels per rank component.",
            "The packing point-product ratios describe conventional full-NTT child products only.",
            "Other predictors, fused endpoints, jet algorithms and custom geometries are not ruled out."
        ]}
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
