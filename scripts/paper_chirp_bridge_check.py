#!/usr/bin/env python3
"""Exact single-fixed-product bridges to the native BabyBear Fourier maps.

This classical chirp reduction is a possible consumer of the pinned paper's
fixed-convolution corollary. The quadratic product oracle below does not
implement that corollary's fast circuit, collect timings, or prove a speedup.
"""

import hashlib
import json
import subprocess
from pathlib import Path

P = 2013265921
PAPER_REVISION = "3344da59991ed94f9ba711217b29c1d760badfa6"
PAPER_SOURCE = (
    "https://github.com/openai/math/blob/" + PAPER_REVISION
    + "/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-"
    "November-24-2026/build/packing.tex#L400-L412"
)
# Pinned risc0-core 3.0.2, src/field/baby_bear.rs, RootsOfUnity::ROU_FWD.
NATIVE_FORWARD_ROOTS = (
    1, 2013265920, 284861408, 1801542727, 567209306, 740045640, 918899846,
    1881002012, 1453957774, 65325759, 1538055801, 515192888, 483885487,
    157393079, 1695124103, 2005211659, 1540072241, 88064245, 1542985445,
    1269900459, 1461624142, 825701067, 682402162, 1311873874, 1164520853,
    352275361, 18769, 137,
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
    return {
        "script_sha256": hashlib.sha256(script.read_bytes()).hexdigest(),
        "repository_revision_at_run": revision,
        "paper_revision": PAPER_REVISION,
        "paper_primitive_source": PAPER_SOURCE,
        "field_modulus": P,
    }


def root(bits):
    assert 0 <= bits <= 27
    value = pow(137, 1 << (27 - bits), P)
    assert value == NATIVE_FORWARD_ROOTS[bits]
    assert pow(value, 1 << bits, P) == 1
    if bits:
        assert pow(value, 1 << (bits - 1), P) == P - 1
    return value


def bit_reverse(index, bits):
    return int(f"{index:0{bits}b}"[::-1], 2) if bits else 0


def ordinary_product(a, b):
    """Independent quadratic oracle; not the proposed fast primitive."""
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = (out[i + j] + x * y) % P
    return out


def chirp(values, output_bits, inverse=False):
    """Natural-order evaluation through one fixed ordinary product.

    Return actual application counts outside that product. Unit scalar
    multiplications are skipped. Inverse normalization is combined with
    the final diagonal; the forward closed-form ledger is not reused for it.
    """
    n = len(values)
    m = 1 << output_bits
    assert 1 <= n <= m and n & (n - 1) == 0
    if inverse:
        assert n == m
    if m == 1:
        return [values[0] % P], {
            "input_diagonal_multiplications": 0,
            "output_diagonal_multiplications": 0,
            "fold_subtractions": 0,
            "fixed_product_calls": 0,
        }
    q = root(output_bits)
    if inverse:
        q = pow(q, -1, P)
    input_muls = 0
    a = []
    for k, value in enumerate(values):
        factor = pow(q, k * (k + 1) // 2, P)
        if factor != 1:
            value = value * factor % P
            input_muls += 1
        a.append(value % P)
    fixed_kernel = [pow(q, -j * (j - 1) // 2, P) for j in range(m)]
    c = ordinary_product(a, fixed_kernel)
    folded = c[:m]
    for j in range(n - 1):
        folded[j] = (folded[j] - c[j + m]) % P
    scale = pow(m, -1, P) if inverse else 1
    out = []
    output_muls = 0
    for j, value in enumerate(folded):
        factor = pow(q, j * (j - 1) // 2, P) * scale % P
        if factor != 1:
            value = value * factor % P
            output_muls += 1
        out.append(value)
    return out, {
        "input_diagonal_multiplications": input_muls,
        "output_diagonal_multiplications": output_muls,
        "fold_subtractions": n - 1,
        "fixed_product_calls": 1,
    }


def dense_dft(values, output_bits, inverse=False):
    m = 1 << output_bits
    q = root(output_bits)
    if inverse:
        assert len(values) == m
        q = pow(q, -1, P)
    scale = pow(m, -1, P) if inverse else 1
    return [sum(x * pow(q, i * j, P) for j, x in enumerate(values))
            * scale % P for i in range(m)]


def native_chirp(bit_reversed_values, expand_bits=0):
    n = len(bit_reversed_values)
    bits = n.bit_length() - 1
    assert n == 1 << bits
    natural = [bit_reversed_values[bit_reverse(j, bits)] for j in range(n)]
    return chirp(natural, bits + expand_bits)


def native_chirp_inverse(values):
    bits = len(values).bit_length() - 1
    natural, counts = chirp(values, bits, inverse=True)
    return [natural[bit_reverse(j, bits)] for j in range(len(values))], counts


def native_radix_two(values, expand_bits=0):
    """Count the cached NativeNtt DIT schedule, including unit-twiddle skips.

    This is not the unmodified CpuHal operation schedule: twiddles are
    already prepared, and no per-application cur updates are charged.
    """
    n = len(values)
    bits = n.bit_length() - 1
    assert n == 1 << bits
    out = [value % P for value in values for _ in range(1 << expand_bits)]
    adds = muls = 0
    for stage in range(expand_bits, bits + expand_bits):
        half = 1 << stage
        step = root(stage + 1)
        for block in range(0, len(out), 2 * half):
            for j in range(half):
                a, b = out[block + j], out[block + half + j]
                if j:
                    b = b * pow(step, j, P) % P
                    muls += 1
                out[block + j] = (a + b) % P
                out[block + half + j] = (a - b) % P
                adds += 2
    return out, {"additions": adds, "multiplications": muls}


def forward_ledger(bits, expand_bits=0):
    assert 0 <= bits and 0 <= expand_bits and bits + expand_bits <= 27
    n, m = 1 << bits, 1 << (bits + expand_bits)
    native_add = bits * m
    native_mul = bits * (m // 2) - n + 1
    identity = m == 1
    input_muls = 0 if identity else n - 1
    output_muls = 0 if identity else m - 2
    folds = 0 if identity else n - 1
    overhead = input_muls + output_muls + folds
    return {
        "scope": "forward_application_only",
        "input_length": n,
        "output_length": m,
        "native_additions": native_add,
        "native_multiplications": native_mul,
        "identity_without_product": identity,
        "fixed_product_calls": 0 if identity else 1,
        "fixed_ordinary_product_operand_lengths": [] if identity else [n, m],
        "ordinary_product_output_length": 0 if identity else n + m - 1,
        "input_diagonal_multiplications": input_muls,
        "output_diagonal_multiplications": output_muls,
        "fold_subtractions": folds,
        "extra_application_operations": overhead,
        "strict_upper_bound_for_product_operations": native_add + native_mul - overhead,
        "additional_twice_output_length_root_required": False,
        "setup_copies_indexing_memory_traffic_included": False,
    }


def check_counts(bits, expand_bits, actual_chirp, actual_native):
    expected = forward_ledger(bits, expand_bits)
    for key in ("input_diagonal_multiplications", "output_diagonal_multiplications",
                "fold_subtractions", "fixed_product_calls"):
        assert actual_chirp[key] == expected[key]
    assert actual_native == {"additions": expected["native_additions"],
                             "multiplications": expected["native_multiplications"]}


def transform_oracles():
    full = []
    expanded = []
    for bits in range(7):
        n = 1 << bits
        for basis in range(n):
            values = [int(j == basis) for j in range(n)]
            actual, counts = native_chirp(values)
            expected, reference_counts = native_radix_two(values)
            natural = [values[bit_reverse(j, bits)] for j in range(n)]
            assert actual == expected == dense_dft(natural, bits)
            check_counts(bits, 0, counts, reference_counts)
            recovered, _ = native_chirp_inverse(actual)
            assert recovered == values
        for seed in range(3):
            values = [(19 * i * i + (seed + 7) * i + 11 * seed + 1) % P
                      for i in range(n)]
            assert chirp(values, bits)[0] == dense_dft(values, bits)
            assert chirp(values, bits, inverse=True)[0] == dense_dft(values, bits, inverse=True)
        full.append({"bits": bits, "basis_vectors": n,
                     "additional_synthetic_vectors": 3,
                     "native_forward_and_normalized_inverse": "exact"})
    for bits in range(6):
        n = 1 << bits
        for expand_bits in (1, 2):
            for basis in range(n):
                values = [int(j == basis) for j in range(n)]
                actual, counts = native_chirp(values, expand_bits)
                expected, reference_counts = native_radix_two(values, expand_bits)
                natural = [values[bit_reverse(j, bits)] for j in range(n)]
                assert actual == expected == dense_dft(natural, bits + expand_bits)
                check_counts(bits, expand_bits, counts, reference_counts)
            expanded.append({"input_bits": bits, "expand_bits": expand_bits,
                             "basis_vectors": n, "exact": True})
    return full, expanded


def main():
    full, expanded = transform_oracles()
    for j in range(-16, 17):
        for k in range(-16, 17):
            assert (j * (j - 1) + k * (k + 1)
                    - (j - k) * (j - k - 1)) // 2 == j * k
    roots = [root(bits) for bits in range(28)]
    assert all(roots[k] * roots[k] % P == roots[k - 1] for k in range(1, 28))
    for bits in range(1, 28):
        m = 1 << bits
        q = root(bits)
        for t in (-7, -1, 0, 1, 9):
            lhs = pow(q, -(t + m) * (t + m - 1) // 2, P)
            rhs = -pow(q, -t * (t - 1) // 2, P) % P
            assert lhs == rhs
    result = {
        "status": "exact_single_fixed_product_reduction_no_speed_claim",
        "provenance": provenance(),
        "method_origin": "classical chirp identity, independently derived",
        "fast_paper_fixed_convolution_implemented": False,
        "arithmetic_comparator": {
            "name": "repository cached NativeNtt forward application",
            "source": "src/radix4.rs, NativeNtt::forward_dit",
            "precomputed_twiddle_table": True,
            "unit_twiddle_multiplications_skipped": True,
            "unmodified_CpuHal_operation_schedule": False,
            "scope": "Application field operations only; table setup and upstream cur updates are not counted",
        },
        "native_root_chain": {"source": "risc0-core 3.0.2, RootsOfUnity::ROU_FWD",
                              "entries_checked": len(roots), "top_root": roots[-1],
                              "maximum_log_n": 27, "forward_roots": roots},
        "native_full_transform_oracles": full,
        "native_expansion_oracles": expanded,
        "signed_exponent_identity_pairs": 33 * 33,
        "negative_periodicity_checks": 27 * 5,
        "edge_forward_ledgers": [forward_ledger(0, e) for e in (0, 1, 2)],
        "forward_ledgers": [forward_ledger(k, e) for k in (13, 16, 18) for e in (0, 2)],
        "limitations": [
            "Quadratic ordinary-product oracle, not the paper saving recursion",
            "Forward ledger excludes inverse normalization; inverse correctness is checked separately",
            "No timing, complete-proof acceleration or proof-size claim",
            "Ledger excludes setup, copies, indexing and memory traffic",
            "Fixed convolution is not supplied by a fast Walsh transform alone",
        ],
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
