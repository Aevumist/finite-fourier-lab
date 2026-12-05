#!/usr/bin/env python3
"""Lower bounds for the declared independent-role two-stage frame schedule."""
import itertools
import json
import math

P = 2013265921


def rank(rows, width):
    basis = {}
    for row in rows:
        a = [x % P for x in row]
        for k in range(width):
            if not a[k]:
                continue
            if k in basis:
                c = a[k]
                a = [(x - c * y) % P for x, y in zip(a, basis[k])]
            else:
                inv = pow(a[k], -1, P)
                basis[k] = [x * inv % P for x in a]
                break
    return len(basis)


def family(h):
    labels = []
    for subset in itertools.combinations(range(h), 3):
        mask = sum(1 << i for i in subset)
        labels.append((mask, tuple(int(i in subset) for i in range(h))))
    if h != 9:
        for j in range(h):
            labels.append((1 << j, tuple((9 - h) * int(i == j) - 2 for i in range(h))))
    for j, k in itertools.combinations(range(h), 2):
        mask = ((1 << h) - 1) ^ (1 << j) ^ (1 << k)
        labels.append((mask, tuple(int(i == j) - int(i == k) for i in range(h))))
    v = len(labels)
    assert len({m for m, _ in labels}) == v
    assert rank([x for _, x in labels], h) == h
    r = rank([[9 * int(i == j) - 1 for j in range(h)] for i in range(h)], h)
    sides = 0
    for i, (mi, x) in enumerate(labels):
        sx = sum(x)
        for j, (mj, y) in enumerate(labels):
            g = (9 * sum(a * b for a, b in zip(x, y)) - sx * sum(y)) % P
            if i == j:
                assert g
            elif g:
                assert (mi & mj).bit_count() % 2 == 0
                sides += 1
    return {"h": h, "labels": v, "rank": r, "ordered_side_roles": sides}


def main():
    fs = [family(h) for h in (7, 9, 11, 13, 15)]
    profiles = []
    for a, b in itertools.combinations_with_replacement(fs, 2):
        va, vb = a["labels"], b["labels"]
        n = math.lcm(va, vb)
        ia, ib = n // va, n // vb
        m = a["h"] + b["h"] - 1
        s = ia * a["ordered_side_roles"] + ib * b["ordered_side_roles"]
        centers = ia * a["rank"] + ib * b["rank"]
        rows = 2 * n + s + centers
        delta = n - ia * a["h"] * a["rank"] - ib * b["h"] * b["rank"]
        item = {"h": [a["h"], b["h"]], "axes": m, "ports": n, "invocations": [ia, ib],
                "side_roles": s, "center_roles": centers, "rows": rows,
                "conditional_saved_calls": delta, "entries_f1": rows * (1 << m)}
        if delta > 0:
            # Compare against direct C butterflies with one multiply and
            # three add/sub per pair. Ignore every other overhead, including
            # all center traffic, negations and data movement.
            # Each side has four explicit updates and each endpoint has at
            # least one correction update in this particular word.
            toll = 4 * s + n
            f = toll // (2 * delta) + 1
            item.update({"scalar_add_toll_per_address": toll,
                         "necessary_width_for_strict_saving": f,
                         "address_bits_at_necessary_width": m * f})
        profiles.append(item)
    print(json.dumps({"scope": "conditional budget; lower bounds for the specified fixed-degree independent-side-role schedule only", "field": P, "families": fs, "profiles": profiles}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
