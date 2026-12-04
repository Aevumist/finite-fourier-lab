#!/usr/bin/env python3
"""Finite checks for the directed one-cache rank and incidence arguments.

The rank lower bound for arbitrary coefficients follows from the accompanying
mathematical proof; this program checks its combinatorial premises, not all
possible field-valued matrices.
"""
from itertools import permutations, product
from collections import Counter
from fractions import Fraction
from pathlib import Path
import hashlib
import json

P = 2013265921
BASE = '19a8c33498f73c2f08de3b164fed5377c85ccd2be6c1f00dee4c9cd20456e0ab'
PAPER = '3344da59991ed94f9ba711217b29c1d760badfa6'


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def dot(x, y):
    return (x & y).bit_count() % 2


def label_transform(v, c, t):
    odd = v.bit_count() % 2
    s = (v & 1) ^ odd
    x = v ^ odd ^ (63 if s else 0)
    return x ^ (1 ^ c if odd else 0) ^ (63 if s ^ (t if odd else 0) ^ dot(c, x) else 0)


def directed_type_check():
    types = tuple((s,t) for s in range(3) for t in range(3) if s != t)
    orders = [{t:i for i,t in enumerate(order)} for order in permutations(range(3))]
    histogram = Counter()
    for pairs in product(types, repeat=5):
        sizes = []
        for order in orders:
            chosen = [i for i,(s,t) in enumerate(pairs) if order[t] < order[s]]
            # For every allowed edge u->v inside the selected set, the source
            # class strictly increases. This gives triangularity for ANY weights.
            require(all(order[pairs[u][0]] < order[pairs[v][0]]
                        for u in chosen for v in chosen
                        if pairs[u][0] == pairs[v][1]), 'directed order')
            sizes.append(len(chosen))
        require(sum(sizes)==15 and max(sizes)>=3, 'half-rank witness')
        histogram[max(sizes)]+=1
    return {'types':3,'labels_per_assignment':5,'assignments':6**5,
            'orders_per_assignment':6,'maximum_selected_size_histogram':dict(histogram),
            'minimum_best_selected':min(histogram)}


def rectangle_check():
    labels = [v for v in range(64) if v.bit_count()%2]
    even = [v for v in range(64) if not v.bit_count()%2 and not v&1]
    a,b = (0,6,12,10),(0,48,30,46)
    edges=Counter(); source=Counter(); destination=Counter()
    source_planes={v:set() for v in labels};destination_planes={v:set() for v in labels}
    for c in even:
        for t in (0,1):
            require(all(dot(label_transform(x,c,t), label_transform(y,c,t))==dot(x,y)
                        for x in range(64) for y in range(64)), 'isometry')
            I=[label_transform(1^x,c,t) for x in a]
            J=[label_transform(62^y,c,t) for y in b]
            plane_b=tuple(label_transform(v,c,t) for v in (48,30))
            plane_a=tuple(label_transform(v,c,t) for v in (6,12))
            for v in I:
                source[v]+=1;source_planes[v].add(plane_b)
            for w in J:
                destination[w]+=1;destination_planes[w].add(plane_a)
            edges.update(product(I,J))
    require(set(edges)=={(v,w) for v in labels for w in labels if dot(v,w)==0}, 'exact cover')
    require(set(edges.values())=={1} and len(edges)==512,'cover multiplicity')
    require(set(source.values())==set(destination.values())=={4},'incidences')
    require(all(len(s)==1 for s in list(source_planes.values())+list(destination_planes.values())), 'common planes')
    efficiencies=[]
    for h in range(1,6):
        m,n=2**(5-h),2**(h-1)
        efficiencies.append(Fraction(m*n,m+n))
    require(max(efficiencies)==2,'incidence bound')
    return {'directed_edges':512,'rectangles':32,'incidences':sum(source.values())+sum(destination.values()),
            'max_edges_per_incidence':str(max(efficiencies)),
            'minimum_total_incidences':256,'source_and_destination_types_per_label':4,
            'isometry_pair_checks':32*64*64,'one_common_plane_per_side':True}


if __name__=='__main__':
    print(json.dumps({'schema':'finite-fourier-directed-cache-bound/v1','field':P,
                      'public_base':BASE,'paper_revision':PAPER,
                      'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                      'directed_type_check':directed_type_check(),'rectangle_check':rectangle_check(),
                      'scope':'Exact combinatorial premises; rank theorem is mathematical, not exhaustive matrix search.'},indent=2,sort_keys=True))
