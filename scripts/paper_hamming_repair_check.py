#!/usr/bin/env python3
"""Execute a Hamming-code specialization of the finite Fourier repair.

Public synthetic inputs only. This is a complete ordinary-coordinate Walsh
experiment, with no timers and no saving or cyclic-NTT claim.
"""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import sys


P = 2013265921
M = 7
A = 2 * M
SHIFT_BASIS = (7, 25, 42)
SHIFTS = tuple(
    (SHIFT_BASIS[0] if i & 1 else 0)
    ^ (SHIFT_BASIS[1] if i & 2 else 0)
    ^ (SHIFT_BASIS[2] if i & 4 else 0)
    for i in range(8)
)
INV2 = (P + 1) // 2
INV16 = (15 * P + 1) // 16
INPUT_LIMIT = 1 << 20
REVISION = "3344da59991ed94f9ba711217b29c1d760badfa6"
SOURCE = (
    "https://github.com/openai/math/blob/" + REVISION
    + "/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-"
    "November-24-2026/build/repair.tex"
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def character(mask):
    return sum(((mask & basis).bit_count() & 1) << j
               for j, basis in enumerate(SHIFT_BASIS))


def syndrome(word):
    value = 0
    for j in range(M):
        if word >> j & 1:
            value ^= j + 1
    return value


def selector_groups():
    groups = {}
    for missing in range(M):
        pairs = [
            (1 << a) | (1 << b)
            for a in range(M) for b in range(a + 1, M)
            if (a + 1) ^ (b + 1) == missing + 1
        ]
        six = 127 ^ (1 << missing)
        c = character(six)
        check(c != 0 and c not in groups, "selector characters are not distinct")
        check(len(pairs) == 3 and all(character(v) == c for v in pairs),
              "incorrect Hamming character class")
        groups[c] = [(v, 1) for v in pairs] + [(six, -1)]
    check(set(groups) == set(range(1, 8)), "incomplete selector characters")
    return groups


GROUPS = selector_groups()


class Ledger:
    """Counts executed field operations and logical field-array accesses.

    Reads/writes count explicit candidate array accesses, including arithmetic,
    copy, zero-fill and permutation passes; these are not process RSS or Python
    byte traffic. Arithmetic counters are mutually exclusive.
    """

    def __init__(self):
        self.axis_calls = 0
        self.axis_additions = 0
        self.other_additions = 0
        self.constant_multiplications = 0
        self.negations = 0
        self.array_reads = 0
        self.array_writes = 0
        self.zero_filled_entries = 0
        self.permutation_writes = 0
        self.pair_calls = 0
        self.permutation_kernel_calls = 0
        self.live_entries = 0
        self.peak_live_entries = 0
        self.allocated_entries = 0

    def snapshot(self):
        return {k: v for k, v in vars(self).items()
                if k not in ("live_entries", "peak_live_entries", "allocated_entries")}

    def delta(self, before):
        return {k: v - before[k] for k, v in self.snapshot().items()}

    def arithmetic(self):
        return (self.axis_additions + self.other_additions
                + self.constant_multiplications + self.negations)


class Arena:
    def __init__(self, ledger, n, inputs):
        self.ledger = ledger
        self.n = n
        self.live = {}
        for row in inputs:
            self.register(row, allocated=False)

    def register(self, row, allocated=True):
        check(id(row) not in self.live, "buffer already live")
        self.live[id(row)] = row
        self.ledger.live_entries += len(row)
        self.ledger.peak_live_entries = max(
            self.ledger.peak_live_entries, self.ledger.live_entries)
        if allocated:
            self.ledger.allocated_entries += len(row)
        return row

    def new(self):
        row = self.register([0] * self.n)
        self.ledger.zero_filled_entries += self.n
        self.ledger.array_writes += self.n
        return row

    def release(self, row):
        check(self.live.pop(id(row), None) is row, "releasing a nonlive buffer")
        self.ledger.live_entries -= len(row)


class Operators:
    def __init__(self, arena, width, pairs=M, selected=()):
        self.arena = arena
        self.log = arena.ledger
        self.n = arena.n
        self.f = width
        self.m = pairs
        self.half = pairs * width
        self.mask = (1 << width) - 1
        self.half_mask = (1 << self.half) - 1
        self.selected = frozenset(selected)
        self.setup_multiplications = 0
        self.inv_width = self.field_power(INV2, width)
        self.output_scale = self.field_power(2, (pairs - len(self.selected)) * width)
        self.negative_inv_width = -self.inv_width % P
        self.negative_output_scale = -self.output_scale % P
        self.setup_negations = 2

    def field_power(self, base, exponent):
        if exponent == 0:
            return 1
        value = base
        for bit in bin(exponent)[3:]:
            value = value * value % P
            self.setup_multiplications += 1
            if bit == "1":
                value = value * base % P
                self.setup_multiplications += 1
        return value

    def axis(self, row, axis):
        self.log.axis_calls += 1
        for bit in range(axis * self.f, (axis + 1) * self.f):
            step = 1 << bit
            for base in range(0, self.n, 2 * step):
                for offset in range(step):
                    i, j = base + offset, base + offset + step
                    x, y = row[i], row[j]
                    row[i], row[j] = (x + y) % P, (x - y) % P
        self.log.axis_additions += self.n * self.f
        self.log.array_reads += self.n * self.f
        self.log.array_writes += self.n * self.f

    def permutation_index(self, i, subset):
        xmask = 0
        for j in range(self.m):
            if subset >> j & 1:
                xmask |= self.mask << (j * self.f)
        return i ^ ((i & xmask) << self.half)

    def pair(self, source, j):
        out = self.arena.new()
        if j in self.selected:
            for i in range(self.n):
                out[i] = source[self.permutation_index(i, 1 << j)]
            self.log.array_reads += self.n
            self.log.array_writes += self.n
            self.log.permutation_writes += self.n
            self.log.permutation_kernel_calls += 1
            return out
        self.log.pair_calls += 1
        xshift, zshift = j * self.f, (self.m + j) * self.f
        negative = 0
        for i in range(self.n):
            x, z = (i >> xshift) & self.mask, (i >> zshift) & self.mask
            sign = (x & z).bit_count() & 1
            out[i] = (-source[i]) % P if sign else source[i]
            negative += sign
        self.log.negations += negative
        self.log.array_reads += self.n
        self.log.array_writes += self.n
        self.axis(out, j)
        self.axis(out, self.m + j)
        for i in range(self.n):
            x, z = (i >> xshift) & self.mask, (i >> zshift) & self.mask
            other = i ^ ((x ^ z) << xshift) ^ ((x ^ z) << zshift)
            if i > other:
                continue
            scale = self.negative_inv_width if (x & z).bit_count() & 1 else self.inv_width
            if i == other:
                out[i] = scale * out[i] % P
            else:
                a, b = out[i], out[other]
                out[i], out[other] = scale * b % P, scale * a % P
        self.log.constant_multiplications += self.n
        self.log.array_reads += self.n
        self.log.array_writes += self.n
        self.log.permutation_writes += self.n
        return out

    def add(self, target, source, sign=1):
        for i in range(self.n):
            target[i] = (target[i] + sign * source[i]) % P
        self.log.other_additions += self.n
        self.log.array_reads += 2 * self.n
        self.log.array_writes += self.n

    def copy(self, target, source):
        target[:] = source
        self.log.array_reads += self.n
        self.log.array_writes += self.n

    def twice_plus(self, x, y=None, sign=1):
        out = self.arena.new()
        for i in range(self.n):
            value = (x[i] + x[i]) % P
            if y is not None:
                value = (value + sign * y[i]) % P
            out[i] = value
        self.log.other_additions += self.n * (2 if y is not None else 1)
        self.log.array_reads += self.n * (3 if y is not None else 2)
        self.log.array_writes += self.n
        return out

    def negate(self, row):
        for i in range(self.n):
            row[i] = -row[i] % P
        self.log.negations += self.n
        self.log.array_reads += self.n
        self.log.array_writes += self.n

    def input_wrapper(self, source):
        out = self.arena.new()
        negations = 0
        for i in range(self.n):
            sign = ((i & self.half_mask) & (i >> self.half)).bit_count() & 1
            out[i] = -source[i] % P if sign else source[i]
            negations += sign
        self.log.negations += negations
        self.log.array_reads += self.n
        self.log.array_writes += self.n
        for j in sorted(self.selected):
            self.axis(out, j)
        return out

    def output_wrapper(self, row):
        for j in sorted(self.selected):
            self.axis(row, j)
        scale = self.output_scale
        for i in range(self.n):
            x, z = i & self.half_mask, i >> self.half
            other = (x << self.half) | z
            if i > other:
                continue
            s = self.negative_output_scale if (x & z).bit_count() & 1 else scale
            if i == other:
                row[i] = s * row[i] % P
            else:
                a, b = row[i], row[other]
                row[i], row[other] = s * b % P, s * a % P
        self.log.constant_multiplications += self.n
        self.log.array_reads += self.n
        self.log.array_writes += self.n
        self.log.permutation_writes += self.n


def predictor(ops, source, beta):
    """P_beta = t_beta (2 e_1 + e_3), with fifteen kernel uses."""
    signs = [-1 if beta >> j & 1 else 1 for j in range(M)]
    alpha, gamma = signs[0], signs[0] * signs[1]
    a = ops.pair(source, 0)
    b = ops.pair(a, 1)
    tmp = ops.pair(source, 1)
    ops.add(a, tmp, gamma)
    ops.arena.release(tmp)
    c = ops.twice_plus(a)
    for j in range(2, M):
        tmp = ops.twice_plus(source, b, gamma)
        q = ops.pair(tmp, j)
        ops.arena.release(tmp)
        ops.add(c, q, alpha * signs[j])
        ops.arena.release(q)
        if j < M - 1:
            q = ops.pair(a, j)
            ops.add(b, q, signs[1] * signs[j])
            ops.arena.release(q)
        if j < M - 2:
            q = ops.pair(source, j)
            ops.add(a, q, alpha * signs[j])
            ops.arena.release(q)
    t = -1 if beta.bit_count() & 1 else 1
    if t * alpha == -1:
        ops.negate(c)
    ops.arena.release(a)
    ops.arena.release(b)
    return c


def ordinary_monomials(ops, residual):
    """A declared 38-edge tree; no minimality claim."""
    cache = {0: residual}
    for j in range(6):
        cache[1 << j] = ops.pair(residual, j)
    for a in range(M):
        for b in range(a + 1, M):
            cache[(1 << a) | (1 << b)] = ops.pair(cache[1 << a], b)
    for j in range(6):
        ops.arena.release(cache.pop(1 << j))
    old = 3
    for j in range(2, M):
        new = old | (1 << j)
        cache[new] = ops.pair(cache[old], j)
        if old.bit_count() in (3, 4, 5):
            ops.arena.release(cache.pop(old))
        old = new
    for j in range(6):
        cache[127 ^ (1 << j)] = ops.pair(cache[127], j)
    ops.arena.release(cache.pop(127))
    return cache


def correction(ops, residual, outputs):
    if ops.selected:
        cache = {0: residual}
        cache[1] = ops.pair(residual, 0)
        cache[64] = ops.pair(residual, 6)
        cache[65] = ops.pair(cache[1], 6)
    else:
        cache = ordinary_monomials(ops, residual)
    coefficients = [None] * 8
    coefficients[0] = ops.twice_plus(residual)
    converted_mask = sum(1 << j for j in ops.selected)
    for c in range(1, 8):
        out = ops.arena.new()
        for term, (mask, sign) in enumerate(GROUPS[c]):
            source = cache[mask & ~converted_mask]
            perm = mask & converted_mask
            for i in range(ops.n):
                v = source[ops.permutation_index(i, perm)]
                out[i] = v if term == 0 else (out[i] + sign * v) % P
            ops.log.array_reads += ops.n * (1 if term == 0 else 2)
            ops.log.array_writes += ops.n
            ops.log.permutation_writes += ops.n if perm else 0
            ops.log.other_additions += ops.n if term else 0
        coefficients[c] = out
    for mask, row in cache.items():
        if mask:
            ops.arena.release(row)
    for bit in range(3):
        step = 1 << bit
        for base in range(0, 8, 2 * step):
            for offset in range(step):
                a, b = coefficients[base + offset], coefficients[base + offset + step]
                for i in range(ops.n):
                    x, y = a[i], b[i]
                    a[i], b[i] = (x + y) % P, (x - y) % P
        ops.log.other_additions += 8 * ops.n
        ops.log.array_reads += 8 * ops.n
        ops.log.array_writes += 8 * ops.n
    for output, row in zip(outputs, coefficients):
        for i in range(ops.n):
            output[i] = (output[i] + INV16 * row[i]) % P
        ops.log.constant_multiplications += ops.n
        ops.log.other_additions += ops.n
        ops.log.array_reads += 2 * ops.n
        ops.log.array_writes += ops.n
        ops.arena.release(row)


def run_candidate(inputs, width, strategy):
    n = 1 << (A * width)
    log = Ledger()
    arena = Arena(log, n, inputs)
    selected = tuple(range(1, 6)) if strategy == "partial" else ()
    ops = Operators(arena, width, selected=selected)
    hx, hp = arena.new(), arena.new()
    stages = {}
    wrappers = {k: 0 for k in log.snapshot()}
    outputs = []
    prediction_start = log.snapshot()
    for b, original in enumerate(inputs):
        before = log.snapshot()
        work = ops.input_wrapper(original)
        for k, v in log.delta(before).items():
            wrappers[k] += v
        if b:
            ops.add(hx, work)
        else:
            ops.copy(hx, work)
        out = predictor(ops, work, SHIFTS[b])
        arena.release(work)
        if b:
            ops.add(hp, out)
        else:
            ops.copy(hp, out)
        outputs.append(out)
    stages["prediction_and_check_sums"] = {
        k: v - wrappers[k] for k, v in log.delta(prediction_start).items()
    }
    before = log.snapshot()
    for j in range(M):
        nxt = ops.pair(hx, j)
        arena.release(hx)
        hx = nxt
    ops.add(hx, hp, -1)
    arena.release(hp)
    stages["one_full_F_check_and_residual"] = log.delta(before)
    before = log.snapshot()
    correction(ops, hx, outputs)
    arena.release(hx)
    stages["grouped_selector_and_repair"] = log.delta(before)
    for out in outputs:
        before = log.snapshot()
        ops.output_wrapper(out)
        for k, v in log.delta(before).items():
            wrappers[k] += v
    stages["wrappers_and_basis_boundaries"] = wrappers
    # Two zero-filled check buffers are allocated before the staged intervals.
    stages["check_buffer_initialization"] = {
        k: (2 * n if k in ("array_writes", "zero_filled_entries") else 0)
        for k in log.snapshot()
    }
    totals = log.snapshot()
    for name, value in totals.items():
        check(sum(stage[name] for stage in stages.values()) == value,
              "stage ledger does not sum: " + name)
    check(log.axis_calls == (122 if strategy == "partial" else 330),
          "unexpected executed child-axis count")
    check(log.live_entries == 16 * n, "candidate leaked an array")
    totals["field_operations"] = log.arithmetic()
    totals["peak_live_field_entries_including_input_and_output"] = log.peak_live_entries
    totals["peak_live_field_payload_bytes"] = 4 * log.peak_live_entries
    totals["allocated_field_entries"] = log.allocated_entries
    totals["retained_input_and_output_field_entries"] = log.live_entries
    return outputs, {
        "strategy": strategy,
        "stages": stages,
        "totals": totals,
        "setup_field_multiplications": ops.setup_multiplications,
        "setup_field_negations": ops.setup_negations,
        "application_and_setup_field_operations": (
            log.arithmetic() + ops.setup_multiplications + ops.setup_negations
        ),
    }


def walsh_oracle(source):
    """Independent ordinary in-place Walsh butterfly, used only after candidate."""
    out = list(source)
    step = 1
    while step < len(out):
        for base in range(0, len(out), 2 * step):
            for i in range(base, base + step):
                a, b = out[i], out[i + step]
                out[i], out[i + step] = (a + b) % P, (a - b) % P
        step *= 2
    return out


def spectral_checks():
    check(all(syndrome(b) == 0 for b in SHIFTS), "invalid Hamming code")
    check(len(set(SHIFTS)) == 8, "duplicate Hamming representative")
    exceptional_histogram = {"49": 0, "-15": 0}
    for k in range(128):
        z = -1 if k.bit_count() & 1 else 1
        bad = 0
        for beta in SHIFTS:
            s = 7 - 2 * (k ^ beta).bit_count()
            t = -1 if beta.bit_count() & 1 else 1
            p = t * (s**3 - 7 * s) // 6
            numerator = p * p - 34 * z * p + 33
            check(numerator % 768 == 0, "nonintegral selector")
            delta = numerator // 768
            check(delta == int(p != z), "polynomial selector fails")
            explicit = 2
            for degree, sign in ((2, 1), (6, -1)):
                for subset in itertools.combinations(range(M), degree):
                    mask = sum(1 << j for j in subset)
                    explicit += sign * (-1 if ((k ^ beta) & mask).bit_count() & 1 else 1)
            check(explicit == 16 * delta, "grouped selector identity fails")
            bad += delta
            if delta:
                exceptional_histogram[str(z * p)] += 1
        check(bad == 1, "compressed shifts do not partition the exceptions")
    return {
        "sign_patterns": 128,
        "representatives_per_pattern": 8,
        "selector_entries_checked": 1024,
        "exceptional_multiplier_ratios": exceptional_histogram,
        "maximum_bad_rows": 1,
        "exact_bad_rows_at_every_pattern": 1,
        "proof_of_optimal_one_error_batch": "Each representative is bad on 16 of 128 patterns; disjoint bad sets imply R<=8, attained here.",
    }


def pair_checks():
    # The full candidate's cap admits f=1. These small independent primitive
    # checks also exercise f=2 without allocating a 28-bit seven-pair array.
    cases = 0
    for f in (1, 2):
        n = 1 << (2 * f)
        for index in range(n):
            source = [int(i == index) for i in range(n)]
            ledger = Ledger()
            arena = Arena(ledger, n, [source])
            ops = Operators(arena, f, pairs=1)
            actual = ops.pair(source, 0)
            spectrum = walsh_oracle(source)
            for i in range(n):
                if ((i & ((1 << f) - 1)) & (i >> f)).bit_count() & 1:
                    spectrum[i] = -spectrum[i] % P
            expected = [v * pow(n, -1, P) % P for v in walsh_oracle(spectrum)]
            check(actual == expected, "pair kernel disagrees with spectral oracle")
            b = list(source)
            arena.register(b)
            ops.axis(b, 0)
            changed = ops.pair(b, 0)
            ops.axis(changed, 0)
            changed = [x * pow(1 << f, -1, P) % P for x in changed]
            permutation = [source[i ^ ((i & ((1 << f) - 1)) << f)] for i in range(n)]
            check(changed == permutation, "common-basis conjugation fails")
            cases += 1
    return {"child_widths": [1, 2], "basis_vector_cases": cases,
            "pair_and_conjugation_checks_passed": True}


def synthetic_inputs(n, seed):
    state = seed & ((1 << 64) - 1)
    rows = []
    for _ in SHIFTS:
        row = []
        for _ in range(n):
            state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            row.append(state % P)
        rows.append(row)
    return rows


def digest(rows):
    h = hashlib.sha256()
    for row in rows:
        for value in row:
            h.update(value.to_bytes(4, "little"))
    return h.hexdigest()


def main():
    require(not sys.flags.optimize, "Run without Python's assertion-disabling -O option")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=20261204)
    parser.add_argument("--child-width", type=int, default=1)
    parser.add_argument("--strategy", choices=("partial", "ordinary", "both"), default="both")
    args = parser.parse_args()
    require(1 <= args.child_width <= 64, "child width must be between 1 and 64")
    exponent = A * args.child_width
    require(exponent <= 20 and 8 * (1 << exponent) <= INPUT_LIMIT,
            "complete candidate exceeds the explicit 2^20 input-entry cap")
    n = 1 << exponent
    scalar = spectral_checks()
    primitives = pair_checks()
    inputs = synthetic_inputs(n, args.seed)
    expected = [walsh_oracle(row) for row in inputs]
    input_digest = digest(inputs)
    reports = []
    for strategy in (("partial", "ordinary") if args.strategy == "both" else (args.strategy,)):
        outputs, report = run_candidate(inputs, args.child_width, strategy)
        check(outputs == expected, "complete candidate disagrees with independent Walsh oracle")
        check(digest(inputs) == input_digest, "candidate changed an original input")
        report["verified_output_entries"] = 8 * n
        report["output_sha256_le_u32"] = digest(outputs)
        report["direct_axis_calls"] = A * 8
        report["strict_call_saving"] = report["totals"]["axis_calls"] < A * 8
        reports.append(report)
    here = Path(__file__).resolve()
    head = subprocess.check_output(
        ["git", "-C", str(here.parent.parent), "rev-parse", "HEAD"], text=True
    ).strip()
    result = {
        "schema": "finite-fourier-hamming-repair/v1",
        "paper_revision": REVISION,
        "paper_repair_source": SOURCE,
        "script_sha256": hashlib.sha256(here.read_bytes()).hexdigest(),
        "repository_head_at_generation": head,
        "provenance_note": "HEAD records generation context; the script hash identifies the executed bytes, including before their commit.",
        "field_modulus": P,
        "seed": args.seed,
        "arity_A": A,
        "queries_m": M,
        "child_width_f": args.child_width,
        "row_length": n,
        "independent_input_rows": 8,
        "independent_input_field_entries": 8 * n,
        "shift_representatives": SHIFTS,
        "shift_basis": SHIFT_BASIS,
        "scalar_checks": scalar,
        "primitive_checks": primitives,
        "results": reports,
        "setup": {
            "fixed_integer_control": "Seven Hamming character classes and two length-7 basis selections; no spectral array or dense matrix is stored.",
            "runtime_field_constants": "Width normalization and final scaling use an explicitly counted binary powering program once per plan; their negative constants cost two additional setup negations. Fixed inverses of two and sixteen are exact precomputed integer constants.",
            "integer_control_excluded_from_field_arithmetic": "Hamming-class construction, address bit operations, allocation bookkeeping, loop control and integer-to-field constants are not field operations; no wall-time equivalence is assumed.",
        },
        "scope": {
            "complete_ordinary_coordinate_execution": True,
            "spectral_oracle_inside_candidate": False,
            "width_parametric_identity": True,
            "full_candidate_widths_executed": [args.child_width],
            "paper_shared_rectangle_program": False,
            "saving_recursion": False,
            "cyclic_ntt": False,
            "proof_timing": False,
            "claimed_proof_speedup": False,
            "input_batch_reduction_vs_all_complementary_shifts": 8,
            "peak_memory_reduction_claim": False,
            "wall_time_reduction_claim": False,
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
