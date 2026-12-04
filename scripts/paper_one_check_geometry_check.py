#!/usr/bin/env python3
"""Exact charged geometry and one-check budget certificate, not a transform.

The rank-seven matrix is explicit. The rank-five lower bound is a mathematical
certificate whose graph premises are checked here. The call rejection applies
only to the separately charged schedule stated in the output and companion note.
No large Fourier arrays, timing, or data-dependent random fixtures are used.
"""
import hashlib
import json
import subprocess
from fractions import Fraction
from itertools import product
from pathlib import Path

FIELD = 2013265921
REVISION = "3344da59991ed94f9ba711217b29c1d760badfa6"
SOURCE = (
    "https://github.com/openai/math/blob/" + REVISION
    + "/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-"
    "November-24-2026/build/"
)
LABELS = [v for v in range(64) if v.bit_count() % 2]
ANCHORS = [1, 7, 25, 31]
NONANCHORS = [2, 8, 14, 22, 11, 19, 21]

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
    return {
        "script_sha256": hashlib.sha256(script.read_bytes()).hexdigest(),
        "repository_revision_at_run": revision,
        "paper_revision": REVISION,
    }


def dot(v, w):
    return (v & w).bit_count() % 2


def matrix_product(left, right):
    """Integer matrix product, without modular reduction."""
    assert left and right and len(left[0]) == len(right)
    columns = list(zip(*right))
    return [[sum(x * y for x, y in zip(row, column))
             for column in columns] for row in left]


def linear_combination(*terms):
    n = len(terms[0][1])
    return [[sum(scale * matrix[i][j] for scale, matrix in terms)
             for j in range(n)] for i in range(n)]


def rank_mod(matrix):
    """Independent Gaussian elimination over the declared BabyBear field."""
    work = [[v % FIELD for v in row] for row in matrix]
    rank = 0
    for column in range(len(work[0])):
        pivot = next((row for row in range(rank, len(work))
                      if work[row][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        inverse = pow(work[rank][column], -1, FIELD)
        work[rank] = [v * inverse % FIELD for v in work[rank]]
        for row in range(rank + 1, len(work)):
            factor = work[row][column]
            if factor:
                work[row] = [(x - factor * y) % FIELD
                             for x, y in zip(work[row], work[rank])]
        rank += 1
    return rank


def charged_geometry():
    n = len(LABELS)
    identity = [[int(i == j) for j in range(n)] for i in range(n)]
    complement = [[int(v ^ w == 63) for w in LABELS] for v in LABELS]
    orthogonal = [[int(dot(v, w) == 0) for w in LABELS] for v in LABELS]
    character = [[1 if dot(v, w) == 0 else -1 for w in LABELS]
                 for v in LABELS]
    ones = [[1] * n for _ in range(n)]
    zero = [[0] * n for _ in range(n)]

    assert matrix_product(complement, complement) == identity
    assert matrix_product(character, character) == linear_combination(
        (32, identity), (-32, complement))
    negative_character = linear_combination((-1, character))
    assert matrix_product(character, complement) == negative_character
    assert matrix_product(complement, character) == negative_character
    assert matrix_product(character, ones) == zero
    assert matrix_product(ones, character) == zero
    assert sum(character[i][i] for i in range(n)) == -32
    assert linear_combination((2, orthogonal)) == linear_combination(
        (1, ones), (1, character))

    variants = []
    for sign, expected_rank in [(1, 7), (-1, 11)]:
        # Work with 2B, which has integer entries and the same BabyBear rank.
        twice_b = linear_combination(
            (2, identity), (-2, complement), (sign, orthogonal))
        assert all(twice_b[i][i] == 2 for i in range(n))
        assert all(twice_b[i][j] == 0
                   for i, v in enumerate(LABELS)
                   for j, w in enumerate(LABELS)
                   if i != j and dot(v, w) == 1)
        rank = rank_mod(twice_b)
        assert rank == expected_rank
        active_sources = sum(any(twice_b[i][j] != 0 for i in range(n) if i != j)
                             for j in range(n))
        active_destinations = sum(any(twice_b[i][j] != 0 for j in range(n) if i != j)
                                  for i in range(n))
        assert active_sources == active_destinations == 32
        if sign == 1:
            assert matrix_product(twice_b, twice_b) == linear_combination(
                (8, twice_b), (4, ones))
            assert matrix_product(twice_b, ones) == linear_combination((16, ones))
            eigenvalue_multiplicities = {}
            for eigenvalue, expected in [(0, 25), (8, 6), (16, 1)]:
                multiplicity = n - rank_mod(linear_combination(
                    (1, twice_b), (-eigenvalue, identity)))
                assert multiplicity == expected
                eigenvalue_multiplicities[str(eigenvalue)] = multiplicity
        else:
            eigenvalue_multiplicities = {}
            for eigenvalue, expected in [(0, 21), (8, 10), (-16, 1)]:
                multiplicity = n - rank_mod(linear_combination(
                    (1, twice_b), (-eigenvalue, identity)))
                assert multiplicity == expected
                eigenvalue_multiplicities[str(eigenvalue)] = multiplicity
        variants.append({
            "B_formula": "I - P_complement " + ("+" if sign == 1 else "-")
                         + " A_orthogonal/2",
            "rank_over_babybear": rank,
            "eigenvalue_multiplicities_of_twice_B": eigenvalue_multiplicities,
            "matrix_entries_checked": n * n,
            "diagonal_and_forbidden_zeros_verified": True,
            "active_source_labels": active_sources,
            "active_destination_labels": active_destinations,
        })
    return {
        "labels": LABELS,
        "definitions": {
            "P_complement": "P[v,w] = 1 iff v xor w = 63",
            "A_orthogonal": "A[v,w] = 1 iff dot_F2(v,w) = 0",
            "K": "K[v,w] = (-1)^dot_F2(v,w)",
            "J": "all-ones matrix",
        },
        "integer_identities_checked": [
            "P^2 = I", "K^2 = 32(I-P)", "KP = PK = -K",
            "KJ = JK = 0", "trace(K) = -32", "2A = J+K",
            "(2B_plus)^2 = 8(2B_plus)+4J", "(2B_plus)J = 16J",
        ],
        "variants": variants,
        "fitting_minimum_rank_known_interval": [5, 7],
        "rank_five_or_six_feasibility_resolved": False,
    }


def rank_certificate(labels):
    """Check graph premises, not arbitrary unknown matrix assignments.

    The rank-four contradiction is written out in the companion Markdown.
    Its two branches use the support and forbidden-pair facts verified here.
    """
    anchors, nonanchors = labels[:4], labels[4:]
    assert len(labels) == 11 and len(set(labels)) == 11
    assert all(dot(v, w) == 1 for v in anchors for w in anchors)
    supports = [[i for i, anchor in enumerate(anchors) if dot(v, anchor) == 0]
                for v in nonanchors]
    assert supports == [[0, 2], [0, 1], [0, 1], [0, 1],
                        [1, 2], [1, 2], [1, 2]]
    relabel = dict(zip(ANCHORS + NONANCHORS, labels))
    forbidden_pairs = [(2, 14), (2, 22), (22, 11), (14, 21), (11, 21),
                       (2, 11), (2, 19), (11, 8), (19, 14), (8, 14)]
    mapped_pairs = [[relabel[v], relabel[w]] for v, w in forbidden_pairs]
    assert all(dot(v, w) == 1 for v, w in mapped_pairs)
    return {
        "anchor_labels": anchors,
        "nonanchor_labels": nonanchors,
        "nonanchor_supports_against_anchors": supports,
        "forbidden_pairs_used_by_proof": mapped_pairs,
        "all_graph_premises_verified": True,
        "proven_rank_lower_bound": 5,
    }


def active_endpoint_certificate():
    first = ANCHORS + NONANCHORS
    second = [v ^ 63 for v in first]
    assert set(first).isdisjoint(second)
    assert all(dot(v, w) == dot(v ^ 63, w ^ 63)
               for v in LABELS for w in LABELS)
    remaining_certificates = []
    for deleted in LABELS:
        retained = [i for i, certificate in enumerate([first, second])
                    if deleted not in certificate]
        assert retained
        remaining_certificates.append({"deleted_label": deleted,
                                       "retained_certificate_indices": retained})
    return {
        "disjoint_rank_five_certificates": [rank_certificate(first),
                                            rank_certificate(second)],
        "complement_preserves_all_binary_dot_products": True,
        "single_label_deletions_checked": remaining_certificates,
        "rank_five_implies_every_source_and_destination_is_active": True,
        "argument": "An inactive row or column is a standard basis row or column. "
                    "Deleting its label lowers rank by one, but the remaining "
                    "principal submatrix still contains a rank-five certificate.",
    }


def three_query_repair():
    shifts = list(product([1, -1], repeat=2))
    count = 0
    for query in product([1, -1], repeat=3):
        target = query[0] * query[1] * query[2]
        predictors = [-s0 * s1 * (s0 * query[0] + s1 * query[1] + query[2])
                      for s0, s1 in shifts]
        assert sum(p != target for p in predictors) == 1
        assert all(p == target or p == -3 * target for p in predictors)
        for original in range(4):
            values = [int(i == original) for i in range(4)]
            hx = sum(values)
            hp = sum(p * x for p, x in zip(predictors, values))
            fa = Fraction(target * hx - hp, 4)
            output = [p * x + (1 - target * p) * fa
                      for p, x in zip(predictors, values)]
            assert output == [target * x for x in values]
            count += 1

    monomial_checks = 0
    for k0, k1, k2, auxiliary in product([1, -1], repeat=4):
        query = [auxiliary * k0, auxiliary * k1, auxiliary * k2]
        target = auxiliary * k0 * k1 * k2
        for s0, s1 in shifts:
            predictor = -s0 * s1 * (s0 * query[0] + s1 * query[1] + query[2])
            correction = 1 + s0 * k0 * k2 + s1 * k1 * k2 + s0 * s1 * k0 * k1
            assert 1 - target * predictor == correction
            monomial_checks += 1

    # Each ordinary pair kernel toggles one query-subset bit.
    # Two temporary odd subsets supply the three retained even subsets.
    schedule = [(0, 0, 1), (1, 1, 3), (1, 2, 5), (0, 1, 2), (2, 2, 6)]
    available = {0}
    for source, query, destination in schedule:
        assert source in available and source ^ (1 << query) == destination
        available.add(destination)
    assert {3, 5, 6}.issubset(available)
    return {
        "representatives_per_label": 4,
        "spectral_basis_input_cases": count,
        "correction_monomial_identity_cases": monomial_checks,
        "exceptional_representatives_per_frequency": 1,
        "exceptional_predictor_multiplier_relative_to_target": -3,
        "retained_check": "fa = (F hx - hp)/4",
        "correction": "(I-F P_beta)fa",
        "declared_correction_pair_schedule": [
            {"source_subset": source, "query": query, "destination_subset": destination}
            for source, query, destination in schedule],
        "declared_correction_pair_calls_per_label": len(schedule),
        "declared_correction_axis_calls_per_label": 2 * len(schedule),
        "full_address_transforms_executed": False,
    }


def restricted_correction_bound():
    """Verify the finite linear-algebra premises of the five-call proof.

    The proof handles arbitrary BabyBear coefficients and arbitrarily many
    derived rows. It does not enumerate field coefficients or Fourier inputs.
    Only constant row mixing and one-row K_0/K_1/K_2 gates are admitted.
    """
    signs = list(product([1, -1], repeat=2))
    characters = [[1, a, b, a * b] for a, b in signs]
    target = [[a, b] for a, b in signs]
    multiply_a = [[int(i == j) * signs[i][0] for j in range(4)]
                  for i in range(4)]
    identity = [[int(i == j) for j in range(4)] for i in range(4)]
    target_image = matrix_product(multiply_a, target)
    assert matrix_product(multiply_a, multiply_a) == identity
    assert rank_mod(characters) == 4
    assert rank_mod(target) == 2
    assert target_image == [[1, a * b] for a, b in signs]
    assert rank_mod([row + image for row, image in zip(target, target_image)]) == 4

    # Verify M[h,Mh]=[h,Mh]swap coefficientwise in h. Its two sides are
    # linear in h, so checking the four coordinate vectors is universal.
    swap = [[0, 1], [1, 0]]
    for basis in range(4):
        h = [[int(i == basis)] for i in range(4)]
        mh = matrix_product(multiply_a, h)
        orbit = [row + image for row, image in zip(h, mh)]
        assert matrix_product(multiply_a, orbit) == matrix_product(orbit, swap)

    order_counts = {}
    for calls in (3, 4):
        checked = 0
        for order in product(range(3), repeat=calls):
            if set(order) != {0, 1, 2}:
                continue
            repeated = max(range(3), key=order.count)
            unique = [j for j in range(3) if j != repeated]
            assert order.count(repeated) <= 2
            assert all(order.count(j) == 1 for j in unique)
            before, last = sorted(unique, key=order.index)
            assert order.index(before) < order.index(last)
            assert all(j == repeated for j in order[order.index(last) + 1:])
            checked += 1
        order_counts[str(calls)] = checked
    assert order_counts == {"3": 6, "4": 36}

    # At f=1, set each X_j=1 and Z_j=(1-sign_j)/2. This realizes every
    # independent query-kernel sign; append zero columns for any larger f.
    realizations = []
    for signs_three in product([1, -1], repeat=3):
        x = [1, 1, 1]
        z = [(1 - sign) // 2 for sign in signs_three]
        actual = [1 if xj * zj == 0 else -1 for xj, zj in zip(x, z)]
        assert actual == list(signs_three)
        realizations.append({"kernel_signs": list(signs_three), "X": x, "Z": z})
    return {
        "minimum_pair_calls_in_declared_correction_model": 5,
        "matching_constructive_pair_calls": 5,
        "required_nonconstant_outputs": ["K_0 K_1 r", "K_0 K_2 r", "K_1 K_2 r"],
        "initial_data": "one arbitrary row r and its constant linear combinations; no other precomputed kernel-dependent rows",
        "allowed_nonconstant_gates": "one of K_0,K_1,K_2 on one work row",
        "allowed_other_operations": "arbitrary address-independent constant linear mixing of work rows",
        "common_eigenbasis_character_table_1_a_b_ab": characters,
        "target_c_coefficients_a_b_rank": 2,
        "target_and_a_multiplied_target_rank": 4,
        "multiply_by_a_squared_is_identity": True,
        "universal_orbit_closure_identity": "M_a [h,M_a h] = [h,M_a h] [[0,1],[1,0]]",
        "orbit_closure_identity_basis_cases": 4,
        "all_variable_present_gate_orders_checked": order_counts,
        "independent_sign_realizations_at_child_width_one": realizations,
        "all_child_widths": "Append zero columns to each f=1 frequency witness.",
        "proof_boundary": "Excludes address-dependent row mixing, new address operators or permutations, auxiliary-kernel gates, extra kernel-dependent starting rows, and fusion with checks or charged work.",
    }


def call_budgets():
    m, d, labels, rows = 3, 6, 32, 4
    axes = 2 * (m + d - 1)
    width = labels * rows
    check = Fraction(axes, rows)
    correction = Fraction(10, rows)
    rank_five = Fraction(2 * d * m * 5, labels) + 4 + check + correction
    assert rank_five == Fraction(129, 8) > axes
    ranked = []
    for rank in range(6, labels + 1):
        charged = Fraction(2 * d * m * rank, labels)
        endpoints = 4 * (1 - Fraction(rank, labels))
        total = charged + endpoints + check + correction
        assert total == Fraction(21, 2) + rank > axes
        ranked.append({"rank": rank, "calls_per_input_lower_bound": str(total)})
    explicit_rank_seven = Fraction(2 * d * m * 7, labels) + 4 + check + correction
    assert explicit_rank_seven == Fraction(147, 8) > axes
    return {
        "m": m, "D": d, "N": labels, "R": rows, "A": axes, "W": width,
        "direct_axis_calls": axes * width,
        "one_check_axes_per_label": axes,
        "declared_correction_axes_per_label": 10,
        "generic_floor": "sigma/W >= 2Dmr/N + 4(1-r/N) + A/R + 10/R = 21/2 + r",
        "rank_five_all_active_floor_per_input": str(rank_five),
        "rank_five_all_active_floor_total_calls": int(rank_five * width),
        "rank_five_excess_above_direct_total_calls": int((rank_five - axes) * width),
        "rank_at_least_six_floors": ranked,
        "explicit_rank_seven_all_active_floor_per_input": str(explicit_rank_seven),
        "explicit_rank_seven_all_active_floor_total_calls": int(explicit_rank_seven * width),
        "all_fitting_ranks_rejected_for_declared_schedule": True,
        "child_width": "Call budgets are independent of f for every f >= 1.",
        "pointwise_arithmetic_setup_and_movement_counted": False,
        "rejection_uses_child_calls_alone": True,
    }


def main():
    print(json.dumps({
        "schema": "one-check-geometry-v1",
        "field": FIELD,
        "provenance": provenance(),
        "sources": {
            "prime_tensor_and_routing": SOURCE + "kernel.tex",
            "prediction_and_repair": SOURCE + "repair.tex",
            "prior_rank_certificate": "docs/endpoint-sharing.md",
        },
        "status": "explicit rank-seven charged matrix and scoped one-check schedule rejection; no admitted saving template",
        "charged_geometry": charged_geometry(),
        "active_endpoint_certificate": active_endpoint_certificate(),
        "three_query_one_check_repair": three_query_repair(),
        "restricted_correction_call_bound": restricted_correction_bound(),
        "declared_schedule_budgets": call_budgets(),
        "limitations": [
            "The matrix construction and finite one-check specialization are explored here; they are not claimed as new theorems of the cited manuscript.",
            "The rejection assumes ordinary charged kernels, separately executed literal endpoints, one ordinary full-product check, and the displayed five-pair correction.",
            "Joint label transforms, shared intermediate endpoints, cheaper or fused correction, and fusion with charged work are outside this cost comparison.",
            "Five correction pair calls are minimal only for one arbitrary starting row, constant address-independent row mixing, and individual K_0,K_1,K_2 gates. This is not a bound for other address operators or shared starting intermediates.",
            "Only 5 <= minimum fitting rank <= 7 is established; rank-five and rank-six feasibility remain unresolved.",
            "The script checks finite matrices, proof premises and spectral truth tables. It executes no full-address Fourier template, recursive saving program, cyclic bridge, benchmark, or prover.",
            "The child-call rejection omits nonnegative pointwise arithmetic, setup and movement costs. It is not a complete application ledger or a runtime claim.",
        ],
    }, indent=2))


if __name__ == "__main__":
    main()
