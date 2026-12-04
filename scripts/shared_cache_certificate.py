#!/usr/bin/env python3
"""Exact finite certificate for a restricted paper-routing cache model.

Uses public BabyBear arithmetic only; no timings, network or large arrays.
"""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

P = 2013265921
BASE = "06821999714c6d3ea58698b7f2e1de95001b08c1e9068056e0b330666f07c745"
PAPER = "3344da59991ed94f9ba711217b29c1d760badfa6"
V = [v for v in range(64) if v.bit_count() % 2]
N = len(V)
assert __debug__, "Run without Python -O"


def multiply(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def rank(a):
    a = [[x % P for x in row] for row in a]
    r = 0
    for j in range(len(a[0])):
        t = next((i for i in range(r, len(a)) if a[i][j]), None)
        if t is None:
            continue
        a[r], a[t] = a[t], a[r]
        inv = pow(a[r][j], -1, P)
        a[r] = [(x * inv) % P for x in a[r]]
        for i in range(r + 1, len(a)):
            c = a[i][j]
            a[i] = [(x - c * y) % P for x, y in zip(a[i], a[r])]
        r += 1
    return r


def cut_sign(v):
    x = [(v >> i) & 1 for i in range(5)]
    f = x[0] ^ x[1] ^ x[2] ^ (x[0] & x[1]) ^ (x[0] & x[2])
    f ^= (x[0] & x[3]) ^ (x[0] & x[4]) ^ (x[1] & x[3]) ^ (x[2] & x[4])
    return 1 if f == 0 else -1


def main():
    assert N == 32
    I = [[int(i == j) for j in range(N)] for i in range(N)]
    J = [[1] * N for _ in range(N)]
    Q = [[int(v ^ w == 63) for w in V] for v in V]
    A = [[int((v & w).bit_count() % 2 == 0) for w in V] for v in V]
    K = [[2 * A[i][j] - 1 for j in range(N)] for i in range(N)]
    assert all(sum(row) == 16 for row in A)
    assert all(A[i][i] == 0 for i in range(N))
    assert multiply(Q, Q) == I
    assert multiply(K, Q) == [[-x for x in row] for row in K]
    assert multiply(K, J) == [[0] * N for _ in range(N)]
    assert multiply(K, K) == [[32 * (I[i][j] - Q[i][j])
                              for j in range(N)] for i in range(N)]
    # 2B is integral; its BabyBear rank equals rank(B).
    two_b = [[2 * I[i][j] - 2 * Q[i][j] + A[i][j]
              for j in range(N)] for i in range(N)]
    assert rank(two_b) == 7
    assert all(two_b[i][i] == 2 for i in range(N))
    assert all(two_b[i][j] == 0 for i in range(N) for j in range(N)
               if i != j and not A[i][j])
    assert all(two_b[i][j] != 0 for i in range(N) for j in range(N)
               if A[i][j])
    s = [cut_sign(v) for v in V]
    assert all(sum(A[i][j] * s[j] for j in range(N)) == -4 * s[i]
               for i in range(N))
    edges = sum(sum(row) for row in A) // 2
    crossing = sum(A[i][j] for i in range(N) for j in range(i + 1, N)
                   if s[i] != s[j])
    # From A=(J+K)/2, K^2=32(I-Q), KQ=-K, KJ=0:
    # eigen(A) is 16, 0, +4, -4. Hence min eigen(A)=-4.
    # Rayleigh yields maxcut <= N*(16+4)/4=160; s attains it.
    assert edges == 256 and crossing == N * (16 + 4) // 4 == 160

    # The opposite-direction assumption matters: directed 3-cycles
    # can satisfy a one-cache identity without a bipartite support.
    nxt = [1, 2, 0]
    C = [[int(i == j) - int(i == nxt[j]) for j in range(3)]
         for i in range(3)]
    assert rank(C) == 2
    src_cache = {}
    dst_cache = {}
    for v in range(3):
        w = nxt[v]
        src_cache[v] = [[int(i == w == j) for j in range(3)]
                        for i in range(3)]
        dst_cache[w] = [[int(i == j) - int(i == w == j)
                         for j in range(3)] for i in range(3)]
    assert len(src_cache) == len(dst_cache) == 3
    assert all(src_cache[v][v] == [0] * 3 and
               all(dst_cache[v][i][v] == 0 for i in range(3))
               for v in range(3))
    assert all(src_cache[v][i][j] + dst_cache[nxt[v]][i][j] == int(i == j)
               for v in range(3) for i in range(3) for j in range(3))
    assert Fraction(2 * 3 * 3 * rank(C), 3) == 12 > 2 * (3 + 3 - 1)

    # Reciprocal edges + one source/destination cache + monomial middle
    # imply bipartite off-diagonal support. A bipartition U,V forces
    # B[U,U]=I_U, B[V,V]=I_V, hence rank(B)>=max(|U|,|V|)>=N/2.
    rank_floor = N // 2
    charged_floor = Fraction(2 * 6 * 3 * rank_floor, N)
    assert rank_floor == 16 and charged_floor == 18 > 16
    report = {
        "schema": "paper-shared-cache-certificate/v1",
        "status": "restricted_no_go_not_a_saving_template",
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "public_base_commit": BASE,
        "pinned_paper_revision": PAPER,
        "field_modulus": P,
        "reciprocal_geometry": {
            "labels": N, "directions": 6, "query_count": 3,
            "charged_rank_of_I_minus_P_plus_A_over_two": rank(two_b),
            "free_edges_undirected": edges,
            "minimum_adjacency_eigenvalue": -4,
            "maximum_bipartite_subgraph_edges_exact": crossing,
            "minimum_edges_outside_one_bipartite_cache": edges - crossing,
            "maximum_cut_witness_positive_labels": [v for v in V if cut_sign(v) == 1],
            "quadratic_cut_witness": "x0+x1+x2+x0x1+x0x2+x0x3+x0x4+x1x3+x2x4 mod 2",
            "one_cache_full_support_rank_lower_bound": rank_floor,
            "charged_axis_calls_per_input_lower_bound": str(charged_floor),
            "direct_axis_calls_per_input": 16,
        },
        "directed_three_cycle_counterexample": {
            "labels": 3, "directions": 3,
            "directed_edges": [[i, nxt[i]] for i in range(3)],
            "charged_rank": rank(C), "one_cache_equalities_checked": 3,
            "charged_axis_calls_per_input": "12",
            "direct_axis_calls_per_input": 10,
            "strict_saving": False,
        },
        "scope": [
            "The bipartite necessity requires reciprocal supported edges.",
            "The rank-half bound assumes all supported off-diagonal transfers satisfy the one-cache monomial model.",
            "The maxcut bound applies to symmetric both-direction cheap-edge subsets of the explicit rank-seven geometry.",
            "Different directed routing, multiple caches, fused intermediates, and nonmonomial middle circuits are not excluded.",
            "Edge counts are not field-operation or timing lower bounds for arbitrary joint computations.",
            "No saving recursion, fast convolution, prover execution or proof-time improvement is claimed.",
        ],
    }
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
