#!/usr/bin/env python3
"""Exact small binary-carry deformation certificate; not a fast transform.

All arithmetic is in BabyBear. Dense endpoint matrices intentionally make
every coordinate change executable. The ledger separately charges the faster
ordinary butterfly endpoint schedule, so it does not reject a proposal merely
because this small oracle uses dense matrices.
"""
import hashlib
import json
import subprocess
from fractions import Fraction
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
            "repository_revision_at_run": revision, "paper_revision": REVISION}


def cyclic_root(k):
    # Match the locked risc0-core 3.0.2 ROU_FWD chain; coefficients use
    # natural-order cyclic evaluation rather than native bit-reversed input.
    assert 1 <= k <= 27
    w = pow(137, 1 << (27-k), P)
    assert pow(w, 1 << k, P) == 1
    assert pow(w, 1 << (k-1), P) != 1
    return w


def polynomial_add(a, b):
    """Exact polynomial addition, with no assumed degree cap."""
    return mod(add(a, b, max(len(a), len(b))))


def polynomial_mul(a, b):
    """Exact product, retaining every coefficient rather than truncating."""
    out = [0] * (len(a) + len(b) - 1)
    for i, left in enumerate(a):
        for j, right in enumerate(b):
            out[i+j] = (out[i+j] + left*right) % P
    return out


def add(a, b, h):
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(h)]


def mod(a):
    return [x % P for x in a]


def scale(a, s, h):
    return [((a[i] if i < len(a) else 0) * s) % P for i in range(h)]


def mul(a, b, h):
    out = [0] * h
    for i, x in enumerate(a[:h]):
        for j, y in enumerate(b[: h - i]):
            out[i + j] = (out[i + j] + x * y) % P
    return out


def unit(h):
    return [1] + [0] * (h - 1)


def root_with_constant(b, c, h):
    assert c * c % P == b[0] % P
    out = [c] + [0] * (h - 1)
    inv = pow(2 * c % P, -1, P)
    for d in range(1, h):
        out[d] = (b[d] - sum(out[i] * out[d - i] for i in range(1, d))) * inv % P
    assert mul(out, out, h) == mod(b)
    return out


def evaluation_matrix(k, h, endpoint):
    """Rows are roots; columns are squarefree monomials in the carry tower."""
    n = 1 << k
    assert h >= 1 and endpoint in (0, 1)
    w = cyclic_root(k)
    matrix = []
    for label in range(n):
        roots = [None] * k
        roots[-1] = scale(unit(h), 1 if label % 2 == 0 else -1, h) if endpoint == 1 else scale(unit(h), 1 if not (label >> (k - 1) & 1) else -1, h)
        for i in reversed(range(k - 1)):
            nxt = roots[i + 1]
            if endpoint == 0:
                b = [1] + [0] * (h - 1)
                for d in range(1, h):
                    b[d] = (nxt[d - 1] - (1 if d == 1 else 0)) % P
                c = -1 if label >> i & 1 else 1
            else:
                b = list(nxt)
                for d in range(1, h):
                    b[d] = (b[d] + nxt[d - 1] - (1 if d == 1 else 0)) % P
                c = pow(w, label * (1 << i), P)
            roots[i] = root_with_constant(b, c % P, h)
        row = []
        for mask in range(n):
            value = unit(h)
            for i in range(k):
                if mask >> i & 1:
                    value = mul(value, roots[i], h)
            row.append(value)
        matrix.append(row)
    return matrix


def mat_apply(a, x, h):
    return [mod([sum(mul(row[j], x[j], h)[d] for j in range(len(x))) for d in range(h)]) for row in a]


def base_inverse(a):
    n = len(a)
    work = [[a[i][j] % P for j in range(n)] + [int(i == j) for j in range(n)] for i in range(n)]
    for col in range(n):
        pivot = next(i for i in range(col, n) if work[i][col])
        work[col], work[pivot] = work[pivot], work[col]
        work[col] = scale(work[col], pow(work[col][col], -1, P), 2 * n)
        for i in range(n):
            if i != col:
                factor = work[i][col]
                work[i] = [(work[i][j] - factor * work[col][j]) % P for j in range(2 * n)]
    return [row[n:] for row in work]


def inverse_series(a, h):
    """Precompute an exact inverse of a jet matrix by coefficient recurrence."""
    n = len(a)
    inv0 = base_inverse([[a[i][j][0] for j in range(n)] for i in range(n)])
    result = [[[inv0[i][j]] + [0] * (h - 1) for j in range(n)] for i in range(n)]
    for d in range(1, h):
        rhs = [[sum(a[i][j][s] * result[j][l][d - s] for s in range(1, d + 1) for j in range(n)) % P for l in range(n)] for i in range(n)]
        for i in range(n):
            for l in range(n):
                result[i][l][d] = -sum(inv0[i][j] * rhs[j][l] for j in range(n)) % P
    return result


def check_matrix_inverse(a, inverse, h):
    """Check both product orders over the jet ring on the small matrices."""
    n = len(a)
    for left, right in [(a, inverse), (inverse, a)]:
        for i in range(n):
            for j in range(n):
                value = [0] * h
                for inner in range(n):
                    value = mod(add(value, mul(left[i][inner], right[inner][j], h), h))
                assert value == ([int(i == j)] + [0] * (h-1))


def deformed_twiddle_count(k, h, endpoint, matrix):
    """Count nonidentity suffix twiddles, including prefix multiplicities."""
    assert endpoint == 1 or h >= k
    count = 0
    for bit in range(k):
        for suffix in range(1 << (k-bit-1)):
            label = suffix if endpoint == 1 else suffix << (bit+1)
            if matrix[label][1 << bit] != unit(h):
                count += 1 << bit
    assert count == (k-2)*(1 << (k-1)) + 1
    return count


def monomial_product(k, a, b):
    """Exact polynomial reduction in t, without presupposing its degree."""
    exponents = tuple(((a >> i) & 1) + ((b >> i) & 1) for i in range(k))
    states = {exponents: [1]}
    for i in range(k):
        new = {}
        for exps, coeff in states.items():
            assert exps[i] <= 3
            if exps[i] < 2:
                new[exps] = polynomial_add(new.get(exps, []), coeff)
                continue
            low = list(exps)
            low[i] -= 2
            if i == k - 1:
                key = tuple(low)
                new[key] = polynomial_add(new.get(key, []), coeff)
            else:
                key = tuple(low)
                new[key] = polynomial_add(new.get(key, []), polynomial_mul(coeff, [1, -1]))
                low[i + 1] += 1
                key = tuple(low)
                new[key] = polynomial_add(new.get(key, []), polynomial_mul(coeff, [0, 1]))
        states = new
    assert all(all(exponent in (0, 1) for exponent in exps) for exps in states)
    return {sum(e << i for i, e in enumerate(exps)): coeff for exps, coeff in states.items() if any(coeff)}


def carry_product(k, x, y, h):
    n = 1 << k
    out = [[0] * h for _ in range(n)]
    for a in range(n):
        for b in range(n):
            ab = mul(x[a], y[b], h)
            if not any(ab):
                continue
            for dest, weight in monomial_product(k, a, b).items():
                out[dest] = mod(add(out[dest], mul(ab, weight, h), h))
    return out


def cyclic_product(x, y, h):
    n = len(x)
    out = [[0] * h for _ in range(n)]
    for a in range(n):
        for b in range(n):
            dest = (a + b) % n
            out[dest] = mod(add(out[dest], mul(x[a], y[b], h), h))
    return out


def shift(a, c, h):
    from math import comb
    return [sum(a[j] * comb(j, d) * pow(c, j - d, P) for j in range(d, len(a))) % P for d in range(h)]


def endpoint_matrix(k, r):
    """A = F^-1 E_1: deformed coordinates at 1+z -> ordinary cyclic coordinates."""
    n = 1 << k
    w = cyclic_root(k)
    e = evaluation_matrix(k, r, 1)
    ninv = pow(n, -1, P)
    return [[[sum(pow(w, (-i * s) % n, P) * e[s][j][d] for s in range(n)) * ninv % P for d in range(r)] for j in range(n)] for i in range(n)]


def packed_case(k, r):
    n = 1 << k
    h = 2 * r + k - 2
    endpoint = endpoint_matrix(k, r)
    assert [[endpoint[i][j][0] for j in range(n)] for i in range(n)] == [[int(i == j) for j in range(n)] for i in range(n)]
    inverse_endpoint = inverse_series(endpoint, r)
    check_matrix_inverse(endpoint, inverse_endpoint, r)
    split = evaluation_matrix(k, h, 0)
    inverse_split = inverse_series(split, h)
    check_matrix_inverse(split, inverse_split, h)
    endpoint_twiddles = deformed_twiddle_count(k, r, 1, evaluation_matrix(k, r, 1))
    split_twiddles = deformed_twiddle_count(k, h, 0, split)
    def execute(x, y):
        bx = [shift(v, -1, h) for v in mat_apply(inverse_endpoint, x, r)]
        by = [shift(v, -1, h) for v in mat_apply(inverse_endpoint, y, r)]
        sx, sy = mat_apply(split, bx, h), mat_apply(split, by, h)
        product = mat_apply(inverse_split, [mul(a, b, h) for a, b in zip(sx, sy)], h)
        assert product == carry_product(k, bx, by, h)
        recovered = mat_apply(endpoint, [shift(v, 1, r) for v in product], r)
        assert recovered == cyclic_product(x, y, r)
        return recovered
    # Distinct inputs; this is not an equal-input or shared-data certificate.
    for seed in range(3):
        x = [[((a + 1) * 17 + (d + 3) * 11 + seed * 23) % P for d in range(r)] for a in range(n)]
        y = [[((a + 5) * 29 + (d + 1) * 7 + seed * 31) % P for d in range(r)] for a in range(n)]
        execute(x, y)
    radix = (r + 1) // 2
    length = radix * (n // 2)
    for seed in range(2):
        left = [(i + 1) * 13 + seed * 17 for i in range(length)]
        right = [(i + 3) * 19 + seed * 23 for i in range(length)]
        x, y = [[0] * r for _ in range(n)], [[0] * r for _ in range(n)]
        for i in range(length):
            x[i // radix][i % radix] = left[i]
            y[i // radix][i % radix] = right[i]
        product = execute(x, y)
        gathered = [0] * (2 * length - 1)
        for j, row in enumerate(product):
            for b, value in enumerate(row):
                dest = b + radix * j
                if dest < len(gathered):
                    gathered[dest] = (gathered[dest] + value) % P
                else:
                    assert value == 0
        expected = [0] * len(gathered)
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                expected[i + j] = (expected[i + j] + a * b) % P
        assert gathered == expected
    return {"k": k, "N": n, "r": r, "H": h, "dense_independent_input_cases": 3,
            "ordinary_packed_convolution_cases": 2, "ordinary_input_capacity": length,
            "both_matrix_inverse_orders_checked": True,
            "endpoint_nonunit_twiddles_checked": endpoint_twiddles,
            "split_nonunit_twiddles_checked": split_twiddles,
            "non_diagonal_endpoint_coefficients": sum(any(v[1:]) for i, row in enumerate(endpoint) for j, v in enumerate(row) if i != j)}


def ordinary_endpoint_ledger(k, r):
    """Application-only costs for explicitly declared ordinary primitives."""
    assert k >= 2 and r >= 2
    n = 1 << k
    h = 2*r+k-2
    radix = (r+1)//2
    capacity = radix*(n//2)
    native_n = 1 << ((2*capacity-2).bit_length())
    native_log = native_n.bit_length()-1
    twiddles = (k-2)*(n//2)+1
    native_twiddles = (native_log-2)*(native_n//2)+1
    native_butterflies = 3*(native_n//2)*native_log
    target_endpoint_butterflies = 3*r*(n//2)*k
    baseline_adds = 2*native_butterflies
    baseline_muls = 3*native_twiddles+2*native_n
    endpoint_adds = 2*target_endpoint_butterflies
    endpoint_muls = 3*r*twiddles+r*n
    # Packed inputs occupy only R coefficient planes. Their target product
    # occupies 2R-1 planes, so known-zero ordinary NTTs can be skipped.
    supported_output_height = 2*radix-1
    supported_ntt_count = 2*radix+supported_output_height
    supported_endpoint_adds = supported_ntt_count*n*k
    supported_endpoint_muls = supported_ntt_count*twiddles+supported_output_height*n
    full_butterfly_adds = 3*n*k*(h+2*r)

    # Dense truncated products: initialize each coefficient with its first
    # product, then add its remaining terms. No zero-coefficient shortcuts.
    jet_muls = lambda height: height*(height+1)//2
    jet_adds = lambda height: height*(height-1)//2
    # Dense Taylor matrices copy their unit diagonal and charge every
    # off-diagonal scalar product and accumulation.
    input_shift_off_diagonal = r*(r-1)//2
    output_shift_off_diagonal = r*h-r*(r+1)//2
    shift_ops_each_kind = 2*n*input_shift_off_diagonal+n*output_shift_off_diagonal
    # At full input capacity, the occupied product rectangle has
    # (2R-1)(N-1) entries, gathered into RN-1 coefficients.
    gathering_adds = (radix-1)*(n-2)
    all_adds = (full_butterfly_adds
                + 3*twiddles*(jet_adds(r)+jet_adds(h)) + n*jet_adds(h)
                + shift_ops_each_kind + gathering_adds)
    all_muls = (3*r*twiddles + n*(3*r+h)
                + 3*twiddles*(jet_muls(r)+jet_muls(h)) + n*jet_muls(h)
                + shift_ops_each_kind)
    supported_all_adds = all_adds-endpoint_adds+supported_endpoint_adds
    supported_all_muls = all_muls-endpoint_muls+supported_endpoint_muls
    assert endpoint_adds+endpoint_muls > baseline_adds+baseline_muls
    assert supported_all_adds+supported_all_muls > baseline_adds+baseline_muls
    return {"k": k, "N": n, "r": r, "H": h,
        "ordinary_input_capacity": capacity, "split_jet_field_coordinates": n*h,
        "split_volume_per_input_coefficient": str(Fraction(n*h, capacity)),
        "native_length": native_n, "native_three_transform_butterflies": native_butterflies,
        "native_three_transform_additions": baseline_adds,
        "native_transform_twiddle_multiplications": 3*native_twiddles,
        "native_inverse_normalization_multiplications": native_n,
        "native_pointwise_multiplications": native_n,
        "native_total_field_operations": baseline_adds+baseline_muls,
        "target_endpoint_ordinary_NTT_butterflies_alone": target_endpoint_butterflies,
        "target_endpoint_ordinary_NTT_additions": endpoint_adds,
        "target_endpoint_ordinary_NTT_twiddle_multiplications": 3*r*twiddles,
        "target_endpoint_ordinary_NTT_normalization_multiplications": r*n,
        "target_endpoint_ordinary_NTT_total_field_operations": endpoint_adds+endpoint_muls,
        "support_aware_endpoint_ordinary_NTT_forward_count": 2*radix,
        "support_aware_endpoint_ordinary_NTT_inverse_count": supported_output_height,
        "support_aware_endpoint_ordinary_NTT_additions": supported_endpoint_adds,
        "support_aware_endpoint_ordinary_NTT_multiplications": supported_endpoint_muls,
        "support_aware_endpoint_ordinary_NTT_total_field_operations": supported_endpoint_adds+supported_endpoint_muls,
        "support_aware_endpoint_to_complete_native_ratio": str(Fraction(supported_endpoint_adds+supported_endpoint_muls, baseline_adds+baseline_muls)),
        "support_aware_endpoint_alone_exceeds_baseline": supported_endpoint_adds+supported_endpoint_muls > baseline_adds+baseline_muls,
        "endpoint_to_native_butterfly_ratio": target_endpoint_butterflies/native_butterflies,
        "endpoint_to_native_butterfly_ratio_exact": str(Fraction(target_endpoint_butterflies, native_butterflies)),
        "endpoint_to_complete_native_field_operation_ratio": str(Fraction(endpoint_adds+endpoint_muls, baseline_adds+baseline_muls)),
        "complete_full_height_butterfly_additions": full_butterfly_adds,
        "full_height_to_native_butterfly_addition_ratio": full_butterfly_adds/baseline_adds,
        "full_height_to_native_butterfly_addition_ratio_exact": str(Fraction(full_butterfly_adds, baseline_adds)),
        "additional_deformed_transform_butterflies_on_jets": 3*(n//2)*k,
        "split_transform_butterflies_on_jets": 3*(n//2)*k,
        "endpoint_unit_jet_twiddle_products_height_r": 3*twiddles,
        "split_unit_jet_twiddle_products_height_H": 3*twiddles,
        "deformed_transform_normalization_multiplications": n*(2*r+h),
        "split_jet_multiplications": n,
        "nonunit_twiddles_per_deformed_transform": twiddles,
        "input_translations": {"count": 2*n, "height": r,
                               "off_diagonal_terms_each": input_shift_off_diagonal},
        "output_translations": {"count": n, "input_height": h, "output_height": r,
                                "off_diagonal_terms_each": output_shift_off_diagonal},
        "packing_field_arithmetic": 0,
        "gathering_additions_at_full_capacity": gathering_adds,
        "declared_schoolbook_schedule_total_additions": all_adds,
        "declared_schoolbook_schedule_total_multiplications": all_muls,
        "declared_schoolbook_schedule_total_field_operations": all_adds+all_muls,
        "support_aware_endpoint_schoolbook_schedule_total_additions": supported_all_adds,
        "support_aware_endpoint_schoolbook_schedule_total_multiplications": supported_all_muls,
        "support_aware_endpoint_schoolbook_schedule_total_field_operations": supported_all_adds+supported_all_muls,
        "precomputation_and_data_movement_counted": False,
        "status": "declared complete ordinary schedules exceed baseline; zero-plane endpoint savings are explicitly included; no general lower bound"}


def main():
    counts = []
    for k in range(1, 7):
        n = 1 << k
        max_degree = 0
        for a in range(n):
            for b in range(n):
                product = monomial_product(k, a, b)
                assert {j: v[0] for j, v in product.items() if v[0]} == {a ^ b: 1}
                assert {j: sum(v) % P for j, v in product.items() if sum(v) % P} == {(a + b) % n: 1}
                max_degree = max(max_degree, max(d for v in product.values() for d, c in enumerate(v) if c))
        assert max_degree == k - 1
        if k >= 2:
            attaining = monomial_product(k, 1, (1 << (k-1))-1)
            assert attaining[1 << (k-1)] == [0]*(k-1)+[1]
        counts.append({"k": k, "N": n, "independent_basis_products": n * n,
                       "maximum_product_t_degree": max_degree, "polynomial_reduction_is_untruncated": True})
    packed = [packed_case(k, r) for k, r in [(2, 2), (3, 2), (3, 3)]]
    ledgers = [ordinary_endpoint_ledger(k, r) for k, r in [(8, 8), (12, 12), (16, 16)]]
    # For even padded r, r-1 has the same ceil(r/2), retains every target
    # product coefficient, lowering endpoint height by one and H by two.
    reduced_ledgers = [ordinary_endpoint_ledger(k, r-1) for k, r in [(8, 8), (12, 12), (16, 16)]]
    for padded, reduced in zip(ledgers, reduced_ledgers):
        assert padded["ordinary_input_capacity"] == reduced["ordinary_input_capacity"]
        assert padded["H"]-reduced["H"] == 2
    print(json.dumps({"schema": "binary-carry-deformation-v2", "field": P,
        "provenance": provenance(),
        "sources": {"packing": SOURCE + "packing.tex#L37-L67",
                    "one_parameter_deformation": SOURCE + "packing.tex#L293-L369",
                    "jet_multiplication": SOURCE + "packing.tex#L141-L161",
                    "prime_tensor_requirement": SOURCE + "kernel.tex#L27-L43",
                    "cyclic_root_convention": "risc0-core 3.0.2, ROU_FWD[k]=137^(2^(27-k)); see Cargo.lock"},
        "status": "exact diagnostic bridge; no novelty or saving claim; dense oracle is not an efficient implementation",
        "basis_products": counts, "complete_packed_endpoint_cases": packed,
        "declared_ordinary_endpoint_ledgers": ledgers,
        "same_capacity_reduced_target_height_ledgers": reduced_ledgers,
        "limitations": ["The triangular carry deformation is a specialization explored here, not a construction asserted in the cited manuscript.",
                        "Dense matrices are bounded correctness oracles; the ordinary butterfly ledger is a separately declared implementation model.",
                        "All ledgers exclude constant setup, indexing and memory movement; none is a runtime measurement.",
                        "No saving template valid for every child width f, joint predictor improvement, or prover speedup is established."]}, indent=2))


if __name__ == "__main__":
    main()
