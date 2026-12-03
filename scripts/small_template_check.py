#!/usr/bin/env python3
"""Exact, bounded checks of a three-query Fourier predictor and two repairs.

This is a 64-point Walsh kernel experiment over BabyBear, not a cyclic NTT,
wall-clock benchmark, full saving template, or impossibility result.
Only public formulas and deterministic synthetic inputs are used.
"""

import json
from dataclasses import asdict, dataclass
from math import comb


MODULUS = 2013265921
N = 64
INV2 = pow(2, -1, MODULUS)
INV6 = pow(6, -1, MODULUS)
REVISION = "3344da59991ed94f9ba711217b29c1d760badfa6"
SOURCE = (
    "https://github.com/openai/math/blob/"
    + REVISION
    + "/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-"
    "November-24-2026/build/"
)


def check(condition):
    if not condition:
        raise RuntimeError("small-template self-check failed")


@dataclass
class Operations:
    additions_or_subtractions: int = 0
    constant_multiplications: int = 0
    negations: int = 0
    query_calls: int = 0
    spectral_conversions: int = 0

    def add(self, a, b):
        self.additions_or_subtractions += 1
        return (a + b) % MODULUS

    def sub(self, a, b):
        self.additions_or_subtractions += 1
        return (a - b) % MODULUS

    def mul(self, a, constant):
        self.constant_multiplications += 1
        return a * constant % MODULUS

    def neg(self, a):
        self.negations += 1
        return -a % MODULUS


def coefficients(shift):
    sign = -1 if shift.bit_count() % 2 else 1
    return [-sign * (-1 if shift >> j & 1 else 1) for j in range(3)]


def query_in_place(values, axis, operations):
    """S^-1 diag((-1)^(X_j Z_j)) S on one pair of binary coordinates."""
    operations.query_calls += 1
    stride = 1 << (2 * axis)
    for base in range(0, len(values), 4 * stride):
        for offset in range(stride):
            i = base + offset
            a, b, c, d = (values[i + j * stride] for j in range(4))
            total = operations.add(operations.add(a, b), operations.add(c, d))
            half = operations.mul(total, INV2)
            for j, value in enumerate((d, c, b, a)):
                values[i + j * stride] = operations.sub(half, value)


def query_copy(values, axis, operations):
    result = values.copy()
    query_in_place(result, axis, operations)
    return result


def combine_entry(queries, shift, index, operations):
    signs = coefficients(shift)
    positive = [j for j in range(3) if signs[j] > 0]
    if not positive:
        return operations.neg(
            operations.add(
                operations.add(queries[0][index], queries[1][index]),
                queries[2][index],
            )
        )
    negative = next(j for j in range(3) if signs[j] < 0)
    return operations.sub(
        operations.add(queries[positive[0]][index], queries[positive[1]][index]),
        queries[negative][index],
    )


def predictor(values, shift, operations):
    queries = [query_copy(values, j, operations) for j in range(3)]
    return [combine_entry(queries, shift, i, operations) for i in range(len(values))]


def direct(values, operations):
    result = values.copy()
    for j in range(3):
        query_in_place(result, j, operations)
    return result


def polynomial_repair(values, shift, operations):
    first = predictor(values, shift, operations)
    power = predictor(first, shift, operations)
    power = predictor(power, shift, operations)
    return [
        operations.mul(operations.sub(operations.mul(a, 7), b), INV6)
        for a, b in zip(first, power)
    ]


def walsh_in_place(values, operations, inverse=False):
    operations.spectral_conversions += 1
    half = 1
    while half < len(values):
        for base in range(0, len(values), 2 * half):
            for j in range(half):
                a, b = values[base + j], values[base + half + j]
                values[base + j] = operations.add(a, b)
                values[base + half + j] = operations.sub(a, b)
        half *= 2
    if inverse:
        scale = pow(len(values), -1, MODULUS)
        for i, value in enumerate(values):
            values[i] = operations.mul(value, scale)


def phase(index):
    parity = sum(((index >> (2 * j)) & 1) * ((index >> (2 * j + 1)) & 1) for j in range(3))
    return -1 if parity % 2 else 1


def swap_pairs(index):
    return ((index & 0b010101) << 1) | ((index & 0b101010) >> 1)


def walsh_oracle(values):
    transformed = [phase(i) * value % MODULUS for i, value in enumerate(values)]
    walsh_in_place(transformed, Operations())
    scale = pow(8, -1, MODULUS)
    return [phase(i) * transformed[swap_pairs(i)] * scale % MODULUS for i in range(N)]


def predictor_batch(rows, operations):
    return [predictor(row, shift, operations) for shift, row in enumerate(rows)]


def row_sum(rows, operations):
    result = []
    for column in zip(*rows):
        total = column[0]
        for value in column[1:]:
            total = operations.add(total, value)
        result.append(total)
    return result


def hermite_repair(rows, operations):
    """The paper's Hermite lemma specialized to W=4, s=1, H=(1,1,1,1)."""
    first = predictor_batch(rows, operations)
    check_x = row_sum(rows, operations)
    check_p = row_sum(first, operations)
    walsh_in_place(check_x, operations)
    walsh_in_place(check_p, operations)
    for i in range(N):
        # a=(z*H(PX)-HX)/2; the table returns a and z*a.
        value = check_p[i] if phase(i) == 1 else operations.neg(check_p[i])
        check_p[i] = operations.mul(operations.sub(value, check_x[i]), INV2)
        check_x[i] = check_p[i] if phase(i) == 1 else operations.neg(check_p[i])
    walsh_in_place(check_p, operations, inverse=True)
    walsh_in_place(check_x, operations, inverse=True)

    power = predictor_batch(first, operations)
    power = predictor_batch(power, operations)
    # H^T repeats one row. Share its three query images across all four rows.
    lift_queries = [query_copy(check_p, j, operations) for j in range(3)]
    result = []
    for shift in range(4):
        output = []
        for i in range(N):
            g = operations.mul(
                operations.sub(operations.mul(first[shift][i], 3), power[shift][i]),
                INV2,
            )
            pz = combine_entry(lift_queries, shift, i, operations)
            output.append(operations.add(operations.sub(g, pz), check_x[i]))
        result.append(output)
    return result


def spectral_self_check():
    for k in range(8):
        q = [-1 if k >> j & 1 else 1 for j in range(3)]
        z = q[0] * q[1] * q[2]
        p = [sum(c * value for c, value in zip(coefficients(beta), q)) for beta in range(8)]
        check(p.count(z) == 6 and p.count(-3 * z) == 2)
        check(all(p[beta] == p[beta ^ 7] for beta in range(8)))
        check(all((7 * value - value**3) * INV6 % MODULUS == z % MODULUS for value in p))
        check(sum(value != z for value in p[:4]) == 1)
        for basis in range(4):
            x = [int(i == basis) for i in range(4)]
            hx, hpx = sum(x), sum(p[i] * x[i] for i in range(4))
            a = (z * hpx - hx) * INV2 % MODULUS
            za = z * a % MODULUS
            result = [
                ((3 * p[i] - p[i] ** 3) * INV2 * x[i] - p[i] * a + za) % MODULUS
                for i in range(4)
            ]
            check(result == [z * value % MODULUS for value in x])


def central_window_cases():
    cases = []
    for m in range(3, 14, 2):
        for degree in (1, 3):
            if degree >= m:
                continue
            lower = (m - degree) // 2
            bad = 2 * sum(comb(m, j) for j in range(lower))
            width = 1 << m
            cases.append({
                "m": m,
                "window": [lower, m - lower],
                "predictor_degree_bound": degree,
                "exception_count": bad,
                "shift_count": width,
                "hermite_conversion_count_per_input": {"numerator": 4 * bad, "denominator": width},
                "conversion_count_alone_below_one": 4 * bad < width,
            })
    return cases


def main():
    spectral_self_check()
    for basis in range(N):
        values = [int(i == basis) for i in range(N)]
        check(direct(values, Operations()) == walsh_oracle(values))
    fixture = [(i * i + 17 * i + 23) % MODULUS for i in range(N)]
    direct_ops = Operations()
    expected = direct(fixture, direct_ops)
    repair_ops = Operations()
    check(polynomial_repair(fixture, 0, repair_ops) == expected)
    for shift in range(1, 8):
        check(polynomial_repair(fixture, shift, Operations()) == expected)
    rows = [[(value + 31 * row + i * row) % MODULUS for i, value in enumerate(fixture)] for row in range(4)]
    batch_ops = Operations()
    expected_batch = [direct(row, batch_ops) for row in rows]
    hermite_ops = Operations()
    check(hermite_repair(rows, hermite_ops) == expected_batch)
    check(asdict(direct_ops) == dict(additions_or_subtractions=336, constant_multiplications=48, negations=0, query_calls=3, spectral_conversions=0))
    check(asdict(repair_ops) == dict(additions_or_subtractions=1456, constant_multiplications=272, negations=192, query_calls=9, spectral_conversions=0))
    check(asdict(hermite_ops) == dict(additions_or_subtractions=9168, constant_multiplications=1328, negations=312, query_calls=39, spectral_conversions=4))
    print(json.dumps({
        "schema": "finite-fourier-lab/small-template-check-v1",
        "scope": "exact three-query paired-bit Walsh kernel; not a cyclic NTT or timing result",
        "field": "BabyBear",
        "modulus": MODULUS,
        "n": N,
        "source_revision": REVISION,
        "sources": {"predictor_and_hermite_lemma": SOURCE + "repair.tex", "paired_bit_queries": SOURCE + "kernel.tex"},
        "verification": {"spectral_classes": 8, "hermite_spectral_basis_cases": 32, "walsh_equivalence_basis_vectors": N, "synthetic_polynomial_repair_shifts": 8, "synthetic_hermite_batch_rows": 4, "exact": True},
        "single_row_direct": asdict(direct_ops),
        "single_row_custom_polynomial_repair_shift_zero": asdict(repair_ops),
        "four_row_direct": asdict(batch_ops),
        "four_row_paper_hermite_repair_shared_lift": asdict(hermite_ops),
        "workspace_model": {
            "units": "live array entries including caller input and returned output; excludes O(1) scalar temporaries, Python objects and verification oracles",
            "single_row_direct": 2 * N,
            "single_row_custom_polynomial_repair": 7 * N,
            "four_row_direct": 8 * N,
            "four_row_hermite_repair": 21 * N,
            "note": "Dataflow bounds for these functional implementations, not process RSS or lower bounds; in-place schedules can reduce storage.",
        },
        "central_window_cases": central_window_cases(),
        "limits": [
            "The m=63 screen concerns a different, conservative universal window, not the first possible small predictor.",
            "The custom cubic repair is an independent specialization, not the paper's Hermite algorithm.",
            "Query and spectral-conversion counts are hierarchical; do not add them again to the primitive arithmetic counts.",
            "No routing Gram matrix, rectangle-sharing template, sigma/W saving inequality, cyclic-NTT reduction, CPU speedup, or full proof is evaluated.",
            "Conversion overhead rules out a strict conversion-count saving for this m=3 Hermite schedule, not all possible small algorithms.",
        ],
        "self_checks": "passed",
    }, indent=2))


if __name__ == "__main__":
    main()
