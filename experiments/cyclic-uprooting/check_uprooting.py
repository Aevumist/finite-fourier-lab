"""Exact finite-field split-radix Walsh uprooting; no performance timings."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import json
import random

P = 2013265921
TOP = 137
BASE = '47065eb93b3321ed49f626c1e47c8862d013a0bb3d30505785079637db60829d'
PAPER = '3344da59991ed94f9ba711217b29c1d760badfa6'


def root(m, inverse=False):
    assert m > 0 and m & (m - 1) == 0 and m <= 1 << 27
    return pow(TOP, (1 << 27) // m * (-1 if inverse else 1), P)


class Count:
    def __init__(self):
        self.add = self.mul = self.neg = 0

    def plus(self, a, b):
        if a is None:
            return b
        if b is None:
            return a
        self.add += 1
        return (a + b) % P

    def minus(self, a, b):
        if b is None:
            return a
        if a is None:
            self.neg += 1
            return -b % P
        self.add += 1
        return (a - b) % P

    def scale(self, a, c):
        if a is None or c == 0:
            return None
        if c == 1:
            return a
        if c == P - 1:
            self.neg += 1
            return -a % P
        self.mul += 1
        return a * c % P

    def report(self):
        return dict(add_sub=self.add, scalar_mul=self.mul, neg=self.neg,
                    total=self.add + self.mul + self.neg)


@lru_cache(None)
def groups(m):
    # Each pair is an ordered list of source addresses and tree destinations.
    if m <= 2:
        return tuple(((j,), (j,)) for j in range(m))
    q = m // 4
    out = [(tuple(2*j for j in src), dst) for src, dst in groups(m//2)]
    for src, dst in groups(q):
        out.append((tuple(4*j+1 for j in src) + tuple((4*j-1) % m for j in src),
                    tuple(m//2+j for j in dst) + tuple(3*q+j for j in dst)))
    return tuple(out)


def walsh(a, count):
    h = 1
    while h < len(a):
        for j in range(0, len(a), 2*h):
            for k in range(j, j+h):
                x, y = a[k], a[k+h]
                a[k] = count.plus(x, y)
                a[k+h] = count.minus(x, y)
        h *= 2
    return a


@lru_cache(None)
def constants(m, inverse):
    q = m//4
    w = root(m, inverse)
    i = pow(w, q, P)
    half = (P+1)//2
    return i, tuple(((pow(w,j,P)+pow(w,-j,P))*half % P,
                     (pow(w,j,P)-pow(w,-j,P))*half % P) for j in range(q))


def twiddle(z, inverse, count):
    m = len(z)
    if m == 1:
        return z
    if m == 2:
        return [count.plus(*z), count.minus(*z)]
    q = m//4
    a = twiddle(z[:2*q], inverse, count)
    b = twiddle(z[2*q:3*q], inverse, count)
    c = twiddle(z[3*q:], inverse, count)
    i, rs = constants(m, inverse)
    out = [None]*m
    for j, (r, s) in enumerate(rs):
        if j == 0:
            assert (r, s) == (1, 0)
            u, v = b[j], count.scale(c[j], i)
        elif 2*j == q:
            assert s == i*r % P
            e, f = count.scale(b[j], r), count.scale(c[j], s)
            u, v = count.plus(e, f), count.minus(f, e)
        else:
            u = count.plus(count.scale(b[j], r), count.scale(c[j], s))
            v = count.plus(count.scale(b[j], i*s % P), count.scale(c[j], i*r % P))
        out[j] = count.plus(a[j], u)
        out[j+2*q] = count.minus(a[j], u)
        out[j+q] = count.plus(a[j+q], v)
        out[j+3*q] = count.minus(a[j+q], v)
    return out


def apply(x, m, inverse=False):
    n = len(x)
    assert n <= m and (not inverse or n == m)
    z = [None]*m
    wh, tw = Count(), Count()
    sizes, live = Counter(), Counter()
    for src, dst in groups(m):
        sizes[len(src)] += 1
        a = [x[j] if j < n else None for j in src]
        live[(len(src), sum(v is not None for v in a))] += 1
        for j, v in zip(dst, walsh(a, wh)):
            z[j] = v
    y = twiddle(z, inverse, tw)
    if inverse and m > 1:
        y = [tw.scale(v, pow(m,-1,P)) for v in y]
    return [0 if v is None else v for v in y], dict(
        walsh=wh.report(), twiddle=tw.report(),
        groups=sorted(sizes.items()),
        support=sorted((a,b,c) for (a,b),c in live.items()))


def native(x, m, inverse=False):
    # Cached-twiddle DIT reference: bit-reverse n inputs, duplicate by m/n.
    n = len(x)
    k = n.bit_length()-1
    assert n == 1 << k and n <= m and (not inverse or n == m)
    a = [x[int(f'{j:0{k}b}'[::-1],2)] for j in range(n)] if k else x[:]
    a = [v for v in a for _ in range(m//n)]
    size = 2*m//n
    count = Count()
    while size <= m:
        half = size//2
        ws = [pow(root(size,inverse), j, P) for j in range(half)]
        for off in range(0,m,size):
            for j,w in enumerate(ws):
                u,v = a[off+j], a[off+j+half]
                # This comparator skips unit twiddles, exactly as its ledger.
                if w != 1:
                    count.mul += 1
                    v = v*w % P
                a[off+j],a[off+j+half] = (u+v)%P,(u-v)%P
                count.add += 2
        size *= 2
    if inverse and m > 1:
        inv = pow(m,-1,P)
        a = [v*inv%P for v in a]
        count.mul += m
    assert count.add == k*m
    assert count.mul == k*m//2-n+1+(m if inverse and m>1 else 0)
    return a,count.report()


def dense(x, m, inverse=False):
    w = root(m,inverse)
    scale = pow(m,-1,P) if inverse else 1
    return [scale*sum(v*pow(w,j*k,P) for k,v in enumerate(x))%P for j in range(m)]


def full_screen():
    # No generic nonzero coefficients are +/-1 in the 2-power subgroup.
    t = root(8)
    sqrt2 = (t+pow(t,-1,P)) % P
    assert sqrt2*sqrt2%P == 2
    # s(t)=+/-1 implies t=+/-1 +/-sqrt(2); r(t)=+/-1 implies t=+/-1.
    # Multiplication by a fourth root of unity exchanges r and s up to i.
    assert all(pow(v%P,1<<27,P) != 1
               for v in (1+sqrt2,1-sqrt2,-1+sqrt2,-1-sqrt2))
    adds, muls, wh = [0,2], [0,0], [0,0]
    screen = []
    for k in range(2,28):
        q = 1<<(k-2)
        n = 4*q
        adds.append(adds[k-1]+2*adds[k-2]+6*q-2)
        muls.append(muls[k-1]+2*muls[k-2]+4*q-3-2*(q>=2))
        wh.append(wh[k-1]+2*wh[k-2]+2*q)
        ref = k*n+k*n//2-n+1
        budget = ref-adds[k]-muls[k]
        assert (budget<0) == (k>=9)
        screen.append(dict(k=k,n=n,native=ref,twiddle_add=adds[k],
                           twiddle_mul=muls[k],walsh=wh[k],free_walsh_budget=budget))
    return screen


def main():
    assert pow(TOP,1<<27,P)==1 and pow(TOP,1<<26,P)==P-1
    basis = 0
    for k in range(6):
        n = 1<<k
        for e in (0,1,2):
            m = n<<e
            g = groups(m)
            assert sorted(j for src,_ in g for j in src) == list(range(m))
            assert sorted(j for _,dst in g for j in dst) == list(range(m))
            for inv in ((False,True) if e==0 else (False,)):
                for j in range(n):
                    x=[int(i==j) for i in range(n)]
                    assert apply(x,m,inv)[0] == dense(x,m,inv) == native(x,m,inv)[0]
                    basis += 1
    cases=[]
    for n,m,inv in ((8192,8192,False),(8192,32768,False),
                    (65536,65536,False),(65536,262144,False),
                    (65536,65536,True)):
        seed=20261204
        rng=random.Random(seed)
        x=[rng.randrange(P) for _ in range(n)]
        y,stats=apply(x,m,inv)
        want,control=native(x,m,inv)
        assert y==want
        cases.append(dict(n=n,m=m,inverse=inv,seed=seed,exact=True,
                          native=control,**stats,
                          hypothetical_free_walsh_budget=control['total']-stats['twiddle']['total']))
    screen=full_screen()
    for c in cases:
        if c['n'] == c['m'] and not c['inverse']:
            row = screen[c['n'].bit_length()-3]
            assert row['twiddle_add']==c['twiddle']['add_sub']
            assert row['twiddle_mul']==c['twiddle']['scalar_mul']
            assert row['walsh']==c['walsh']['total']
    report=dict(schema=1,full_screen=screen,base=BASE,paper=PAPER,script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                basis_cases=basis,field=P,root_2_27=TOP,cases=cases,
                scope='Exact synthetic arithmetic; no timings or proof measurements. Setup, indexing and memory movement excluded.')
    print(json.dumps(report,separators=(',',':'),sort_keys=True))


if __name__=='__main__':
    main()
