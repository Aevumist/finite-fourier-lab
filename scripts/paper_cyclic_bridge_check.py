#!/usr/bin/env python3
"""Exact, bounded Walsh-to-native-NTT bridge oracles and arithmetic ledgers.

No production edits, external packages, or timings. The conventional oracle
only validates algebra; no sub-logarithmic complexity is assumed or inherited.
"""

import hashlib
import json
import subprocess
from fractions import Fraction
from math import comb
from pathlib import Path

P = 2013265921
INV2 = pow(2, -1, P)
REVISION = "3344da59991ed94f9ba711217b29c1d760badfa6"
SOURCE = (
    "https://github.com/openai/math/blob/" + REVISION
    + "/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-"
    "November-24-2026/build/"
)
# risc0-core 3.0.2, src/field/baby_bear.rs, RootsOfUnity::ROU_FWD.
# A generic primitive root gives an isomorphic DFT, not necessarily the
# repository's exact forward convention. Check the entire pinned root chain.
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
    return {"script_sha256": hashlib.sha256(script.read_bytes()).hexdigest(),
            "repository_revision_at_run": revision,
            "paper_revision": REVISION,
            "field_modulus": P}


def omega(logn):
    assert 0 <= logn <= 27
    value = pow(137, 1 << (27-logn), P)
    assert value == NATIVE_FORWARD_ROOTS[logn]
    assert pow(value, 1 << logn, P) == 1
    if logn:
        assert pow(value, 1 << (logn-1), P) != 1
    return value


def native_root_chain_oracle():
    roots = [omega(k) for k in range(28)]
    assert all(roots[k]*roots[k] % P == roots[k-1] for k in range(1, 28))
    return {"source": "risc0-core 3.0.2, RootsOfUnity::ROU_FWD",
            "entries_checked": len(roots), "maximum_log_n": 27,
            "top_root": 137, "root_formula": "137^(2^(27-log_n)) mod p",
            "forward_roots": roots}


def bitrev(i, bits):
    return int(f"{i:0{bits}b}"[::-1], 2) if bits else 0


def wht(values):
    out = list(values)
    half = 1
    while half < len(out):
        for block in range(0, len(out), 2*half):
            for j in range(half):
                a, b = out[block+j], out[block+j+half]
                out[block+j], out[block+j+half] = (a+b) % P, (a-b) % P
        half *= 2
    return out


def native(values, first=0):
    out = list(values)
    adds = muls = 0
    for s in range(first, len(out).bit_length()-1):
        half = 1 << s
        step = omega(s+1)
        twiddles = [pow(step, j, P) for j in range(half)]
        for block in range(0, len(out), 2*half):
            for j, w in enumerate(twiddles):
                a, b = out[block+j], out[block+j+half]
                if j:
                    b = b*w % P
                    muls += 1
                out[block+j], out[block+j+half] = (a+b) % P, (a-b) % P
                adds += 2
    return out, {"adds": adds, "muls": muls}


def corrections(values, first=0, inverse=False):
    out = list(values)
    adds = muls = 0
    stages = range(first, len(out).bit_length()-1)
    if inverse:
        stages = reversed(stages)
    for s in stages:
        half = 1 << s
        step = omega(s+1)
        if inverse:
            step = pow(step, -1, P)
        coeffs = [(pow(step, j, P)-1)*INV2 % P for j in range(half)]
        for block in range(0, len(out), 2*half):
            for j in range(1, half):
                a, b = out[block+j], out[block+j+half]
                delta = (a-b)*coeffs[j] % P
                out[block+j], out[block+j+half] = (a+delta) % P, (b-delta) % P
                adds += 3
                muls += 1
    return out, {"adds": adds, "muls": muls}


def direct_native_dft(values):
    k = len(values).bit_length()-1
    root = omega(k)
    return [sum(x*pow(root, i*bitrev(j, k), P) for j, x in enumerate(values)) % P
            for i in range(len(values))]


def complete_bridge_oracles():
    cases = []
    for k in range(1, 7):
        n = 1 << k
        for basis in range(n):
            x = [int(i == basis) for i in range(n)]
            expected, original_cost = native(x)
            assert expected == direct_native_dft(x)
            actual, correction_cost = corrections(wht(x))
            assert actual == expected
            recovered, _ = corrections(actual, inverse=True)
            recovered = [v*pow(n, -1, P) % P for v in wht(recovered)]
            assert recovered == x
        m = (k-2)*(n//2)+1
        assert original_cost == {"adds": k*n, "muls": m}
        assert correction_cost == {"adds": 3*m, "muls": m}
        cases.append({"bits": k, "basis_vectors": n, "native": original_cost,
                      "corrections": correction_cost,
                      "remaining_total_Walsh_operation_budget": k*n-3*m})
    return cases


def expansion_oracles():
    cases = []
    for k in range(1, 6):
        for e in [1, 2]:
            n = 1 << k
            full = n << e
            for basis in range(n):
                x = [int(i == basis) for i in range(n)]
                expanded = [v for v in x for _ in range(1 << e)]
                expected, native_cost = native(expanded, first=e)
                root = omega(k+e)
                dense = [sum(value*pow(root, i*bitrev(j, k), P)
                             for j, value in enumerate(x)) % P
                         for i in range(full)]
                assert expected == dense
                transformed = wht(x)
                repeated = [v for v in transformed for _ in range(1 << e)]
                actual, correction_cost = corrections(repeated, first=e)
                assert actual == expected
            m = k*(full//2)-n+1
            assert native_cost == {"adds": k*full, "muls": m}
            assert correction_cost == {"adds": 3*m, "muls": m}
            cases.append({"input_bits": k, "expand_bits": e,
                          "basis_vectors_checked_against_dense_DFT": n,
                          "Walsh_entries": n, "correction_entries": full,
                          "native": native_cost, "corrections": correction_cost})
    return cases


def grouped(values, first, width):
    # Exactly width consecutive DIT stages, with arbitrary lower-bit values.
    out = list(values)
    end = first+width
    for s in range(first, end):
        half = 1 << s
        step = omega(s+1)
        for block in range(0, len(out), 2*half):
            for j in range(half):
                a, b = out[block+j], out[block+j+half]*pow(step, j, P) % P
                out[block+j], out[block+j+half] = (a+b) % P, (a-b) % P
    return out


def grouped_bridge(values, first, width):
    out = list(values)
    q = 1 << width
    low = 1 << first
    step = omega(first+width)
    for block in range(0, len(out), q*low):
        for j in range(low):
            # These boundary phases collect all spectator-dependent twiddles.
            fiber = [out[block+j+i*low]*pow(step, j*bitrev(i, width), P) % P
                     for i in range(q)]
            fiber, _ = corrections(wht(fiber))
            for i, value in enumerate(fiber):
                out[block+j+i*low] = value
    return out


def grouped_oracles():
    cases = []
    for first in range(4):
        for width in range(1, 6):
            n = 1 << (first+width+1)
            x = [(17*i*i+13*i+7) % P for i in range(n)]
            assert grouped(x, first, width) == grouped_bridge(x, first, width)
            native_m = width*n//2 - n//(1 << first) + n//(1 << (first+width))
            inner_m = ((width-2)*(1 << (width-1))+1)*(n//(1 << width))
            boundary_m = (n//(1 << (first+width)))*((1 << first)-1)*((1 << width)-1)
            assert native_m == inner_m+boundary_m
            cases.append({"first_stage": first, "width": width,
                          "dense_synthetic_vectors_checked": 1,
                          "spectator_boundary_muls": boundary_m,
                          "internal_correction_muls": inner_m,
                          "original_muls": native_m})
    return cases


def tensor_diagonal(values, diagonal):
    bits = len(values).bit_length()-1
    return [v*pow(diagonal[0], bits-i.bit_count(), P)*pow(diagonal[1], i.bit_count(), P) % P
            for i, v in enumerate(values)]


def tensor_shear(values):
    out = list(values)
    half = 1
    while half < len(out):
        for block in range(0, len(out), 2*half):
            for j in range(half):
                out[block+j] = (out[block+j]+out[block+j+half]) % P
        half *= 2
    return out


def three_walsh_shear_oracle():
    # U = D0 H D1 H D2 H D3, valid over BabyBear with no extension.
    ds = [(3*pow(8, -1, P) % P, -5*pow(8, -1, P) % P),
          (1, 2), (1, pow(3, -1, P)), (1, 4*pow(5, -1, P) % P)]
    for bits in range(1, 7):
        n = 1 << bits
        for basis in range(n):
            x = [int(i == basis) for i in range(n)]
            actual = tensor_diagonal(x, ds[3])
            for index in [2, 1, 0]:
                actual = tensor_diagonal(wht(actual), ds[index])
            assert actual == tensor_shear(x)
    return {"identity": "U=D0 H D1 H D2 H D3",
            "diagonals_as_rationals": [["3/8", "-5/8"], ["1", "2"], ["1", "1/3"], ["1", "4/5"]],
            "basis_vectors_checked": sum(1 << k for k in range(1, 7)),
            "tensor_bridge": "three full Walsh transforms plus four diagonal layers",
            "ordinary_tensor_shear_adds": "j*2^(j-1)",
            "necessary_Walsh_fraction_ignoring_diagonals": "less than 1/6 of ordinary Walsh additions"}


def practical_costs():
    result = []
    for k in range(13, 19):
        n = 1 << k
        m = (k-2)*n//2+1
        result.append({"bits": k, "n": n, "native_adds": k*n,
                       "native_twiddle_muls": m,
                       "correction_adds_before_Walsh": 3*m,
                       "correction_over_native_add_ratio": str(Fraction(3*m, k*n)),
                       "fourfold_expansion": {
                           "Walsh_entries": n, "correction_entries": 4*n,
                           "native_adds": 4*k*n, "native_twiddle_muls": 2*k*n-n+1,
                           "correction_adds_before_Walsh": 3*(2*k*n-n+1)}})
    return result


def manuscript_word_block_volumes():
    return [{"shear_bits_j": j, "word_tensor_power_r": j//2,
             "tensor_word_coordinates": 4**(j//2),
             "remaining_U_factor_for_odd_j": j % 2,
             "max_Walsh_bits": j//2,
             "blocks_by_Walsh_bits": [
                 {"Walsh_bits": t, "multiplicity": comb(j//2, t)*2**(j//2-t),
                  "volume_fraction": str(Fraction(comb(j//2, t), 2**(j//2)))}
                 for t in range(j//2+1)]}
            for j in [13, 16, 18]]


def main():
    print(json.dumps({
        "schema_version": 1,
        "provenance": provenance(),
        "scope": "exact no-jet bridge; no speedup or optimality claim",
        "sources": {"native": "src/radix4.rs, NativeNtt::forward_dit",
                    "HAL_shape": "integration/src/hal.rs",
                    "paper_shear_word": SOURCE + "layers.tex#L20-L104",
                    "paper_query_arity": SOURCE + "kernel.tex#L48-L74"},
        "native_root_chain_oracle": native_root_chain_oracle(),
        "complete_transform_oracles": complete_bridge_oracles(),
        "expanded_transform_oracles": expansion_oracles(),
        "grouped_stage_oracles": grouped_oracles(),
        "explicit_shear_word": three_walsh_shear_oracle(),
        "practical_costs": practical_costs(),
        "manuscript_four_coordinate_word": manuscript_word_block_volumes(),
        "limitations": [
            "This proves exact identities and costs for displayed schedules, not minimal cyclic-NTT complexity.",
            "Arithmetic counts are application-only, with constants already available; no setup, memory or runtime claim is made.",
            "A different fused correction circuit or different global bridge could have different costs.",
            "Walsh template mixing, packing, batch padding, extension and temporary space remain additional costs.",
            "The direct bridge itself needs no field extension, no extra address dimension and O(1) in-place scalar scratch."
        ]}, indent=2))


if __name__ == "__main__":
    main()
