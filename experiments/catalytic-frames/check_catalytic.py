#!/usr/bin/env python3
"""Exact finite-field certificates for a two-stage catalytic frame network."""
import hashlib
import itertools as it
import json
import math
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

P = 2013265921
BASE = '1f39b28bdfd2d3f3230639dc0edf4975bfda9270314b1dee31d6b6a59fd4afb4'
PAPER = '231fff3d84657fd4e36282e32c099d048bbe6b68'
COMMUNITY = '80ed882d2a2352529f5be06672459cedf856c1eb'
I = pow(137, 1 << 25, P)
A = (1 + I) * pow(2, -1, P) % P
B = (1 - I) * pow(2, -1, P) % P
assert I * I % P == P - 1


def dot(x, y):
    return (x & y).bit_count() % 2


def mask(indices):
    return sum(1 << i for i in indices)


def family(h):
    assert h >= 7 and h % 2
    labels, features = [], []
    for s in it.combinations(range(h), 3):
        labels.append(mask(s))
        features.append([int(j in s) for j in range(h)])
    if h != 9:
        for i in range(h):
            labels.append(1 << i)
            features.append([(9 - h) * int(j == i) - 2 for j in range(h)])
    for i, j in it.combinations(range(h), 2):
        labels.append(((1 << h) - 1) ^ (1 << i) ^ (1 << j))
        features.append([int(k == i) - int(k == j) for k in range(h)])
    assert len(set(labels)) == len(labels)
    return labels, np.asarray(features, dtype=np.int64)


def rank(a):
    a = np.array(a, dtype=np.int64) % P
    nr, nc = a.shape
    r = 0
    for j in range(nc):
        nz = np.flatnonzero(a[r:, j])
        if not len(nz):
            continue
        k = r + int(nz[0])
        a[[r, k]] = a[[k, r]]
        a[r, j:] = a[r, j:] * pow(int(a[r, j]), -1, P) % P
        a[r+1:, j:] = (a[r+1:, j:] - a[r+1:, j:j+1] * a[r, j:]) % P
        r += 1
        if r == nr:
            break
    return r


def matmul(a, b):
    # Reduce each outer-product term before summing; no int64 overflow.
    out = np.zeros((a.shape[0], b.shape[1]), dtype=np.int64)
    for i in range(a.shape[1]):
        out = (out + a[:, i:i+1] * b[i:i+1, :]) % P
    return out


def invmat(a):
    a = np.array(a, dtype=np.int64) % P
    n = len(a)
    a = np.concatenate([a, np.eye(n, dtype=np.int64)], axis=1)
    for j in range(n):
        nz = np.flatnonzero(a[j:, j]); assert len(nz)
        k = j + int(nz[0]); a[[j, k]] = a[[k, j]]
        a[j] = a[j] * pow(int(a[j, j]), -1, P) % P
        c = a[:, j].copy(); c[j] = 0
        a = (a - c[:, None] * a[j]) % P
    assert np.array_equal(a[:, :n], np.eye(n, dtype=np.int64))
    return a[:, n:]


def fitting(h):
    labels, x = family(h)
    # A symmetric rational Gram form, with only the nonzero diagonal scaled.
    numerator = 9 * (x @ x.T) - x.sum(1)[:, None] * x.sum(1)[None, :]
    diag = np.diag(numerator)
    assert np.all(diag % P != 0)
    fitting = (numerator % P) * np.array([pow(int(d), -1, P) for d in diag])[:, None] % P
    assert np.all(np.diag(fitting) == 1)
    # Factor without a large field matrix rank calculation.
    gram = (9 * np.eye(h, dtype=np.int64) - 1) % P
    r = rank(gram)
    assert rank(x) == h
    # Select independent columns of Gram then factor it through that basis.
    pivots = []
    for j in range(h):
        if rank(gram[:, pivots + [j]]) > len(pivots):
            pivots.append(j)
    assert len(pivots) == r
    left = gram[:, pivots]
    rows = []
    for j in range(h):
        if rank(left[rows + [j], :]) > len(rows):
            rows.append(j)
    right = matmul(invmat(left[rows, :]), gram[rows, :])
    assert np.array_equal(matmul(left, right), gram)
    scatter = matmul(x % P, left)
    scatter = scatter * np.array([pow(int(d), -1, P) for d in diag])[:, None] % P
    gather = matmul(right, x.T % P)
    assert np.array_equal(matmul(scatter, gather), fitting)
    for w, v in it.product(range(len(labels)), repeat=2):
        if w != v and dot(labels[w], labels[v]):
            assert fitting[w, v] == 0
    sides = [(w, v, int(-fitting[w, v]) % P) for w, v in zip(*np.nonzero(fitting)) if w != v]
    return labels, scatter, gather, sides, r, fitting, x


@lru_cache(None)
def ortho_basis(space):
    if len(space) == 1:
        return ()
    for v in sorted(space):
        if v.bit_count() % 2:
            rest = frozenset(x for x in space if not dot(x, v))
            try:
                return (v,) + ortho_basis(rest)
            except ValueError:
                pass
    raise ValueError('no orthonormal basis')


def coord_space(indices):
    return frozenset(mask(s) for k in range(len(indices)+1) for s in it.combinations(indices,k))


def complement(space, ambient):
    return frozenset(x for x in ambient if all(not dot(x,y) for y in space))


def sum_spaces(u, v):
    return frozenset(x ^ y for x in u for y in v)


@lru_cache(None)
def pairs(n, v):
    idx = np.arange(n, dtype=np.int64)
    lo = idx[(idx & (v & -v)) == 0]
    return lo, lo ^ v


class Machine:
    def __init__(self, data, m, f):
        self.data = data.copy()
        self.m, self.f = m, f
        self.n = 1 << (m*f)
        self.frames = [frozenset({0})] * len(data)
        self.cost = Counter()

    def direction(self, row, v, inverse):
        # C_z = a I + b R_z; use one multiplication per pair.
        # On an odd weight-three-mod-four direction use C_z^-1 instead.
        for j in range(self.f):
            lo, hi = pairs(self.n, v << (j*self.m))
            x, y = row[lo], row[hi]
            d = ((y - x) % P) * B % P
            out0 = (x + d) % P
            out1 = (y - d) % P
            if inverse ^ (v.bit_count() % 4 == 3):
                row[lo], row[hi] = out1, out0
            else:
                row[lo], row[hi] = out0, out1
        self.cost['child_calls'] += 1
        self.cost['add_sub'] += 3 * self.f * self.n // 2
        self.cost['mul'] += self.f * self.n // 2

    def convert(self, row, u, v):
        if u == v:
            return
        assert u <= v or v <= u
        small, large = (u,v) if u <= v else (v,u)
        residual = complement(small, large)
        b = ortho_basis(residual)
        assert len(b) == (len(large)//len(small)).bit_length()-1
        for d in b:
            self.direction(row, d, v < u)

    def move(self, i, frame):
        self.convert(self.data[i], self.frames[i], frame)
        self.frames[i] = frame

    def add(self, dst, src, c):
        c %= P
        if not c:
            return
        if c == 1:
            self.data[dst] = (self.data[dst]+src) % P
        elif c == P-1:
            self.data[dst] = (self.data[dst]-src) % P
        else:
            self.data[dst] = (self.data[dst]+c*src % P) % P
            self.cost['mul'] += self.n
        self.cost['add_sub'] += self.n

    def read(self, dst, src, c, df, sf):
        self.move(dst, df)
        self.move(src, sf)
        if df != sf:
            work = self.data[src].copy()
            self.cost['copied_entries'] += self.n
            self.convert(work, sf, df)
            self.add(dst, work, c)
        else:
            self.add(dst, self.data[src], c)


def oracle(row, space, m, f):
    # Independent spectral formula; the candidate never uses this path.
    n = len(row)
    if len(space) == 1:
        return row.copy()
    basis = tuple(ortho_basis(space))
    q = np.arange(n, dtype=np.int64)
    phase = np.zeros(n, dtype=np.int64)
    for j in range(f):
        for u in basis:
            sign = np.zeros(n, dtype=np.int64)
            for k in range(m):
                if u >> k & 1:
                    sign ^= (q >> (j*m+k)) & 1
            phase += (u.bit_count() % 4) * sign
    def wht(x):
        x = x.copy()
        for k in range(m*f):
            lo, hi = pairs(n, 1 << k)
            a,b = x[lo],x[hi]
            x[lo],x[hi] = (a+b)%P,(a-b)%P
        return x
    factors = np.array([1,I,P-1,P-I],dtype=np.int64)
    return wht(wht(row)*factors[phase%4]%P)*pow(n,-1,P)%P


def direct(data,m,f):
    x=data.copy()
    for k in range(m*f):
        lo,hi=pairs(x.shape[1],1<<k)
        u,v=x[:,lo],x[:,hi]
        x[:,lo]=(A*u+B*v)%P
        x[:,hi]=(B*u+A*v)%P
    return x


def local_events(labels, scatter, gather, sides, active):
    """Generate whole transparent forward word; source and target roles local."""
    v,r=len(labels),scatter.shape[1]
    zero=frozenset({0})
    lines=[frozenset({0,t}) for t in labels]
    perp=[complement(t,active) for t in lines]
    centers=list(range(2*v+len(sides),2*v+len(sides)+r))
    events=[]
    # Each tuple is (dst,src,coefficient,destination frame,source frame).
    for i,(w,t,c) in enumerate(sides):
        events.append((v+w,2*v+i,-c,zero,zero))
    for w,j in zip(*np.nonzero(scatter)):
        events.append((v+w,centers[j],-int(scatter[w,j]),zero,zero))
    for i,(w,t,c) in enumerate(sides):
        events.append((2*v+i,t,1,lines[t],lines[t]))
    for j,t in zip(*np.nonzero(gather)):
        events.append((centers[j],t,int(gather[j,t]),active,active))
    # This is a paid copy: original center stays at the full active frame.
    for j in range(r):
        # All reads of one center use the same copy. Represent as one group.
        terms=[(v+w,int(scatter[w,j])) for w in range(v) if scatter[w,j]]
        events.append(('copy',centers[j],terms,zero,active))
    for i,(w,t,c) in enumerate(sides):
        events.append((v+w,2*v+i,c,perp[w],perp[w]))
    for j,t in zip(*np.nonzero(gather)):
        events.append((centers[j],t,-int(gather[j,t]),active,active))
    for i,(w,t,c) in enumerate(sides):
        events.append((2*v+i,t,-1,active,active))
    initial=lines+[zero]*(v+len(sides)+r)
    final=[active]*v+perp+[active]*(len(sides)+r)
    return events,initial,final


def run_invocation(machine, roles, labels, scatter, gather, sides, active, offset, reverse):
    events,initial,final=local_events(labels,scatter,gather,sides,active)
    if reverse:
        # Reverse scalar word and complement each exact local frame. The
        # caller interchanges the data banks. A read-only copy is still paid.
        def comp(s): return complement(s,active)
        initial,final=[comp(s) for s in final],[comp(s) for s in initial]
        ev=[]
        for dst,src,c,df,sf in reversed(events):
            if dst=='copy':
                c=[(w,-a) for w,a in c]
            else:
                c=-c
            ev.append((dst,src,c,comp(df),comp(sf)))
        events=ev
    def ext(s): return sum_spaces(s,offset)
    for i,frame in zip(roles,initial):
        machine.move(i,ext(frame))
    for dst,src,c,df,sf in events:
        if dst=='copy':
            machine.move(roles[src],ext(sf))
            work=machine.data[roles[src]].copy()
            machine.cost['copied_entries']+=machine.n
            machine.convert(work,ext(sf),ext(df))
            for w,a in c:
                machine.move(roles[w],ext(df))
                machine.add(roles[w],work,a)
        else:
            machine.read(roles[dst],roles[src],c,ext(df),ext(sf))
    for i,frame in zip(roles,final): machine.move(i,ext(frame))


def fixture(nrows,m,f,seed):
    return np.random.default_rng(seed).integers(0,P,size=(nrows,1<<(m*f)),dtype=np.int64)


def local_test(h,f,seed,reverse):
    labels,r,g,sides,rank_,_,_=fitting(h)
    v=len(labels); w=2*v+len(sides)+rank_
    active=coord_space(tuple(range(h))); zero=frozenset({0})
    _,initial,final=local_events(labels,r,g,sides,active)
    if reverse: initial,final=[complement(s,active) for s in final],[complement(s,active) for s in initial]
    logical=fixture(w,h,f,seed)
    physical=np.stack([oracle(row,space,h,f) for row,space in zip(logical,initial)])
    machine=Machine(physical,h,f); machine.frames=initial.copy()
    run_invocation(machine,list(range(w)),labels,r,g,sides,active,zero,reverse)
    expected=logical.copy()
    expected[v:2*v]=(expected[v:2*v]+(-1 if reverse else 1)*expected[:v])%P
    expected=np.stack([oracle(row,space,h,f) for row,space in zip(expected,final)])
    assert np.array_equal(machine.data,expected)
    assert machine.cost['child_calls']==w*h-2*v+rank_*h
    return {'h':h,'f':f,'reverse':reverse,'seed':seed,'rows':w,'entries':w*(1<<(h*f)),**machine.cost}


def cover_test(f,seed):
    # A small, complete, two-stage coordinate cover. Every invocation is
    # the same algorithm with rank-one all-ones fitting; each side cancels
    # one cross term. All auxiliary roles are independent dirty inputs.
    h,m=3,5
    sets=list(it.combinations(range(m),h))
    ports=[(s,i) for s in sets for i in s]
    lookup={v:i for i,v in enumerate(ports)}
    n=len(ports)
    rank_=1; e=h*(h-1); per=e+rank_
    w=2*n+2*len(sets)*per
    orig=fixture(w,m,f,seed)
    machine=Machine(orig,m,f)
    zero=frozenset({0}); full=coord_space(tuple(range(m)))
    sc=np.ones((h,1),dtype=np.int64); ga=np.ones((1,h),dtype=np.int64)
    sides=[(i,j,P-1) for i in range(h) for j in range(h) if i!=j]
    for k,(s,i) in enumerate(ports): machine.frames[k]=frozenset({0,1<<i})
    for si,s in enumerate(sets):
        ids=[lookup[s,i] for i in s]
        aux=list(range(2*n+si*per,2*n+(si+1)*per))
        run_invocation(machine,ids+[n+i for i in ids]+aux,[1<<i for i in s],sc,ga,sides,coord_space(s),zero,False)
        for a in aux: machine.move(a,full)
    for si,s in enumerate(sets):
        rest=tuple(i for i in range(m) if i not in s)
        ids=[lookup[tuple(sorted(rest+(i,))),i] for i in s]
        aux=list(range(2*n+(len(sets)+si)*per,2*n+(len(sets)+si+1)*per))
        run_invocation(machine,[n+i for i in ids]+ids+aux,[1<<i for i in s],sc,ga,sides,coord_space(s),coord_space(rest),True)
        for a in aux: machine.move(a,full)
    # (A,B)=(-F y, F Phi_t^-2 x+F Phi_t^-1 y).
    # Add a paid inverse-line copy of A to B, then translate B and negate A.
    for k,(s,i) in enumerate(ports):
        work=machine.data[k].copy(); machine.cost['copied_entries']+=machine.n
        machine.direction(work,1<<i,True)
        machine.add(n+k,work,1)
        perm=np.arange(machine.n,dtype=np.int64)
        for j in range(f): perm ^= 1<<(i+j*m)
        b=machine.data[n+k,perm].copy()
        machine.data[n+k]=(-machine.data[k])%P
        machine.cost['neg']+=machine.n
        machine.data[k]=b
    assert np.array_equal(machine.data,direct(orig,m,f))
    loss=2*len(sets)*rank_*h
    assert machine.cost['child_calls']==w*m-n+loss
    return {'f':f,'seed':seed,'rows':w,'entries':orig.size,'direct_calls':w*m,'loss':loss,'ports':n,**machine.cost}


def order_odd_orthogonal(m):
    assert m%2
    k=(m-1)//2
    return (1<<(k*k))*math.prod((1<<(2*i))-1 for i in range(1,k+1))


def certificates():
    fs={}
    for h in (7,9,11,13,15):
        labels,sc,ga,sides,r,b,x=fitting(h)
        v=len(labels); assert v==math.comb(h,3)+math.comb(h,2)+(0 if h==9 else h)
        assert r==h-(h==9)
        # All labels admit orthonormal complements; orthogonal pairs
        # never span the characteristic vector in odd dimension.
        omega=(1<<h)-1
        assert all(t!=omega and dot(t,t) for t in labels)
        for w,t,_ in sides: assert labels[w]^labels[t]!=omega
        fs[h]={'labels':v,'rank':r,'sides':len(sides),'center_copy_loss':h*r,'pairs_checked':v*v}
    profiles=[]
    for a,b in it.combinations_with_replacement(fs,2):
        d,e=fs[a],fs[b]; va,vb=d['labels'],e['labels']; m=a+b-1
        # Multiplicity-balanced two-stage O(m,2) cover: va*vb edges per
        # group element, vb and va invocations of the two types.
        N=va*vb
        loss=vb*d['center_copy_loss']+va*e['center_copy_loss']
        W=2*N+vb*(d['rank']+d['sides'])+va*(e['rank']+e['sides'])
        delta=N-loss
        G=order_odd_orthogonal(m)
        profiles.append({'h':[a,b],'arity':m,'ports_per_group':N,'rows_per_group':W,'center_loss_per_group':loss,'saved_calls_per_group':delta,'group_order':str(G),'full_rows_bits':(G*W).bit_length(),'full_input_entries_at_f1':str(G*W*(1<<m)),'relative_saving':str(Fraction(delta,W*m))})
    assert min(p['arity'] for p in profiles if p['saved_calls_per_group']>0)==23
    return {'families':fs,'profiles':profiles}


def main():
    report={'scope':'exact arithmetic, finite child-call certificates; no wall time or proof performance','base':BASE,'paper':PAPER,'community':COMMUNITY,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'field':P,'certificates':certificates()}
    report['local']=[local_test(7,1,s,rev) for s in (20261205,20261206) for rev in (False,True)]
    report['cover']=[cover_test(f,s) for f,s in ((1,20261205),(2,20261205),(2,20261206))]
    print(json.dumps(report,indent=2,sort_keys=True))

if __name__=='__main__': main()
