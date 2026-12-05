#!/usr/bin/env python3
"""Recompute the finite cost certificate and paired timings from raw results."""
import hashlib
import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def inverse_range_cost(length, lo, take):
    # Each needed output projects to one residue at each DIT stage.
    # Count one twiddle multiplication for a live pair except j=0.
    total = 0
    s = 2
    while s <= length:
        h = s // 2
        pairs = 0
        for j in range(h):
            a = ((j - lo) % s) < take
            b = ((j + h - lo) % s) < take
            pairs += int(a) + int(b) + int((a or b) and j != 0)
        total += pairs * (length // s)
        s *= 2
    return total


def summarize(path):
    records = [json.loads(line) for line in path.read_text().splitlines()]
    counts = {}
    times = {}
    for row in records:
        if 'seconds' in row:
            times.setdefault((row['seed'], row['rep']), {})[row['method']] = row['seconds']
        else:
            counts.setdefault(row['seed'], {})[row['method']] = row
    n = 1 << records[0]['nlog']
    q = records[0]['queries']
    L = 1 << (4*q-1).bit_length()
    B = L-q+1
    t = 1 << (q-1).bit_length()
    full_inverse = 0
    pruned_inverse = 0
    windows = 0
    calls = 0
    while t < n:
        F = 5 + int(2*t < n)
        for b in range(0, t, B):
            take = min(B, t-b)
            pruned_inverse += F * inverse_range_cost(L, q-1, take)
            full_inverse += F * inverse_range_cost(L, 0, L)
            windows += 1
            calls += F
        t *= 2
    forward = 3*L*(L.bit_length()-1)//2-L+1
    assert full_inverse == calls*forward
    gates = []
    for seed, rows in sorted(counts.items()):
        def ops(name):
            return sum(rows[name][x] for x in ('add_sub','mul','neg'))
        # The cache-free comparison differs only in the input-window DFTs.
        assert ops('joint_uncached')-ops('joint') == rows['joint']['reused']*forward
        # Pruning changes only the output inverse DFTs.
        assert ops('joint')-ops('joint_pruned') == full_inverse-pruned_inverse
        assert rows['joint']['built']+rows['joint']['reused'] == windows
        candidate = ops('joint_pruned')
        other = candidate-pruned_inverse
        budget = min(ops('sparse'),ops('compressed_phase'))
        gates.append(dict(seed=seed, sparse=ops('sparse'), compressed_phase=ops('compressed_phase'),
                          joint_pruned=candidate, other_ops=other,
                          free_all_window_ffts=candidate-rows['joint']['built']*forward,
                          max_inverse_ops_for_strict_win=budget-other-1,
                          required_inverse_saving_fraction=max(0., (candidate-budget+1)/pruned_inverse)))
    pairs = {}
    for x,y in [('joint','short_newton'),('joint','saved_newton'),('joint','joint_uncached'),
                ('joint_pruned','joint'),('compressed_phase','sparse'),('joint','sparse'),
                ('joint_pruned','sparse'),('sparse_aa','sparse'),('joint_aa','joint'),
                ('pruned_aa','joint_pruned')]:
        r = [v[x]/v[y] for v in times.values()]
        pairs[x+'/'+y] = dict(median=statistics.median(r),min=min(r),max=max(r))
    return dict(n=n,q=q,fft_length=L,valid_window=B,window_visits=windows,
                inverse_calls=calls, full_inverse_ops=full_inverse, pruned_inverse_ops=pruned_inverse,
                forward_ops_per_window=forward, finite_gates=gates,
                timed_calls=sum(len(t) for t in times.values()),count_records=sum(len(r) for r in counts.values()),
                median_ms={k:1000*statistics.median([v[k] for v in times.values()]) for k in next(iter(times.values()))},
                paired_ratios=pairs, raw_sha256=hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == '__main__':
    print(json.dumps({s:summarize(ROOT/f'persistent-{s}.jsonl') for s in ('core','compress')},indent=2,sort_keys=True))
