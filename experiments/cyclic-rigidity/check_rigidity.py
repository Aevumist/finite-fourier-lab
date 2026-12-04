#!/usr/bin/env python3
"""Exact cyclic phase-rank, hub and shared-subspace certificates; synthetic only."""
import hashlib
import json
import math
import random
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path

import numpy as np

P = 2013265921
TOP = 137
BASE = '741fbc755246df63f0eee37627492e6e71d17592588ad7381bb23f83aa25ed2b'
PAPER = '3344da59991ed94f9ba711217b29c1d760badfa6'
SCALED_WHT = 'bbb7f830d8c5612465a9922ace566750ce6d09d2'


def root(n):
    assert n > 0 and n & (n-1) == 0 and n <= 1 << 27
    return pow(TOP, (1 << 27)//n, P)


def rank(matrix):
    a = np.array(matrix, dtype=np.int64, copy=True) % P
    assert a.ndim == 2
    r = 0
    for c in range(a.shape[1]):
        piv = np.flatnonzero(a[r:, c])
        if not piv.size:
            continue
        j = r + int(piv[0])
        a[[r,j]] = a[[j,r]]
        a[r,c:] = a[r,c:] * pow(int(a[r,c]),-1,P) % P
        a[r+1:,c:] = (a[r+1:,c:] - a[r+1:,c:c+1] * a[r,c:]) % P
        r += 1
        if r == a.shape[0]:
            break
    return r


def v2(x):
    return (abs(x) & -abs(x)).bit_length()-1


def rev(x,k):
    return int(f'{x:0{k}b}'[::-1],2) if k else 0


def kernels(m,n):
    k=m.bit_length()-1
    r=np.arange(m,dtype=np.int64)
    c=np.arange(n,dtype=np.int64)
    pw=np.array([pow(root(m),j,P) for j in range(m)],dtype=np.int64)
    f=pw[(r[:,None]*c[None,:])%m]
    signs=np.array([[1 if (rev(j,k)&x).bit_count()%2==0 else -1
                     for x in range(n)] for j in range(m)],dtype=np.int64)
    return f, signs, f*signs%P


def min_rank_from_square(r):
    return (math.isqrt(1+8*r)-1)//2 + int(((math.isqrt(1+8*r)-1)//2)*((math.isqrt(1+8*r)-1)//2+1)//2<r)


def cyclic_phase_certificate():
    # Exhaust all row and column subsets (size >=2) at 4 and 8 points.
    checked=compatible=0
    for m in (4,8):
        subsets=[s for k in range(2,m+1) for s in combinations(range(m),k)]
        powers=[pow(root(m),i,P) for i in range(m)]
        vals=[min(v2(a-b) for a,b in combinations(s,2)) for s in subsets]
        for u,a in zip(subsets,vals):
            for v,b in zip(subsets,vals):
                # Ratios relative to one row and column suffice for all cross ratios.
                rows=[tuple(powers[((x-u[0])*(y-v[0]))%m] for y in v) for x in u]
                ok=all(x in (1,P-1) for row in rows for x in row)
                assert ok == (a+b >= m.bit_length()-2)
                if ok:
                    assert len(set(rows)) <= 2
                    compatible+=1
                checked+=1
    ranks=[]
    rng=random.Random(20261204)
    random_sign_cases=0
    for k in range(1,10):
        m=1<<k
        f,sg,c=kernels(m,m)
        h=m//2
        assert np.array_equal(c[h:],c[:h]) and np.array_equal(c[:,h:],c[:,:h])
        # Reduced phase kernel recursion after grouping rows by their low bit.
        if k>=2:
            z=kernels(h,h)[2][:h//2,:h//2]
            d=np.array([pow(root(m),j,P) for j in range(h//2)],dtype=np.int64)
            zd=z*d%P
            expected=np.block([[z,z],[zd,zd*pow(root(m),m//4,P)%P]])
            order=list(range(0,h,2))+list(range(1,h,2))
            assert np.array_equal(c[:h,:h][order,:],expected)
        for n in sorted(set([m,max(1,m//2),max(1,m//4)])):
            r=rank(c[:h,:min(n,h)])
            assert r==min(n,h)
            sq=f[:,:n]*f[:,:n]%P
            assert rank(sq)==min(n,h)
            assert r*(r+1)//2>=rank(sq)
            if m<=64:
                for _ in range(3):
                    s=np.array([[rng.choice((1,-1)) for _ in range(n)] for _ in range(m)],dtype=np.int64)
                    a=f[:,:n]*s%P
                    rr=rank(a)
                    assert np.array_equal(a*a%P,sq)
                    assert rr*(rr+1)//2>=min(n,h)
                    random_sign_cases+=1
            ranks.append(dict(m=m,n=n,natural_phase_rank=r,arbitrary_sign_min_rank=min_rank_from_square(min(n,h))))
    chirps=[]
    for k in range(2,10):
        m=1<<k;w=root(m)
        for b in range(1,k):
            lo=1<<b;hi=m//lo
            hs=np.array([[pow(w,-(a+lo*j)*(a+lo*j-1)//2,P)
                          for j in range(hi)] for a in range(lo)],dtype=np.int64)
            ar=np.array([pow(w,-a*(a-1)//2,P) for a in range(lo)],dtype=np.int64)
            br=np.array([pow(w,-(lo*j)*(lo*j-1)//2,P) for j in range(hi)],dtype=np.int64)
            v=np.array([[pow(w,-lo*a*j,P) for j in range(hi)] for a in range(lo)],dtype=np.int64)
            assert np.array_equal(hs,ar[:,None]*v%P*br[None,:]%P)
            rr=rank(hs);assert rr==min(lo,hi)
            chirps.append(dict(m=m,low_bits=b,rank=rr))
    budgets=[]
    for n,m in ((8192,8192),(8192,32768),(65536,65536),(65536,262144),(262144,1048576),(1<<27,1<<27)):
        r=min(n,m//2)
        budgets.append(dict(n=n,m=m,natural_phase_rank=r,
                            arbitrary_sign_min_rank=min_rank_from_square(r),
                            balanced_chirp_rank=1<<((m.bit_length()-1)//2)))
    return dict(subset_pairs_checked=checked,sign_compatible_pairs=compatible,
                random_sign_cases=random_sign_cases,exact_phase_ranks=ranks,
                exact_chirp_ranks=chirps,large_formula_only=budgets)


def hub_max(n,walsh=False):
    """Maximize exact entry agreement with a field-valued rank-one matrix."""
    q=2 if walsh else n
    # a0=0 by global gauge. For the full cyclic grid, a1=0 by column translation.
    first=1 if walsh else 2
    size=q**(n-first)
    exponent=np.array([[(j*k)%n if not walsh else (j&k).bit_count()%2
                       for j in range(n)] for k in range(n)],dtype=np.int16)
    best=-1;witness=None;num_opt=0
    for start in range(0,size,16384):
        seq=np.arange(start,min(start+16384,size),dtype=np.int64)
        a=np.zeros((len(seq),n),dtype=np.int16)
        for j in range(first,n):
            a[:,j]=(seq//q**(j-first))%q
        totals=np.zeros(len(seq),dtype=np.int16)
        cols=[]
        for k in range(n):
            x=(exponent[k][None,:]-a)%q
            ct=np.stack([(x==b).sum(axis=1) for b in range(q)],axis=1)
            totals+=ct.max(axis=1);cols.append(ct.argmax(axis=1))
        b=int(totals.max());i=int(totals.argmax())
        if b>best:
            best=b;num_opt=0
            witness=(a[i].tolist(),[int(z[i]) for z in cols])
        if b==best:
            num_opt+=int((totals==b).sum())
    ar,br=witness
    w=P-1 if walsh else root(n)
    matches=sum(pow(w,(ar[j]+br[k])%q,P)==pow(w,int(exponent[k,j]),P)
                for j in range(n) for k in range(n))
    assert matches==best
    return dict(n=n,kind='walsh' if walsh else 'cyclic',row_assignments=size,
                max_matches=best,optimal_row_assignments=num_opt,row_exponents=ar,col_exponents=br,
                residual_entries=n*n-best)


class Count:
    def __init__(self):self.a=self.m=self.neg=0
    def plus(self,x,y):
        if x is None:return y
        if y is None:return x
        self.a+=1;return (x+y)%P
    def minus(self,x,y):
        if y is None:return x
        if x is None:self.neg+=1;return -y%P
        self.a+=1;return (x-y)%P
    def scale(self,x,c):
        if x is None or c==0:return None
        if c==1:return x
        if c==P-1:self.neg+=1;return -x%P
        self.m+=1;return x*c%P
    def report(self):return dict(add_sub=self.a,scalar_mul=self.m,neg=self.neg,total=self.a+self.m+self.neg)


@lru_cache(None)
def inv(x):return pow(x,-1,P)


def nonunit(c):return int(c not in (1,P-1))


def shared_forms(mat):
    """Deterministic projective pair CSE, not a global circuit optimizer."""
    n=len(mat[0]);rows=[{j:int(v) for j,v in enumerate(row) if v} for row in mat]
    gates=[]
    while True:
        ct=Counter()
        for row in rows:
            for a,b in combinations(sorted(row),2):ct[a,b,row[b]*inv(row[a])%P]+=1
        cand=[((v-1)*(1+nonunit(c)),v,-nonunit(c),-a,-b,c,a,b)
              for (a,b,c),v in ct.items() if v>1]
        if not cand:break
        *_,c,a,b=max(cand)
        k=n+len(gates);gates.append((a,b,c))
        for row in rows:
            if a in row and b in row and row[b]==row[a]*c%P:
                row[k]=row.pop(a);row.pop(b)
    return gates,rows


def execute_forms(x,plan,c):
    z=x[:];cache={}
    def scaled(i,a):
        if (i,a) not in cache:cache[i,a]=c.scale(z[i],a)
        return cache[i,a]
    def sumterms(terms):
        s=None
        for i,a in terms:
            if a==P-1:s=c.minus(s,z[i])
            else:s=c.plus(s,scaled(i,a))
        return s
    gates,rows=plan
    for a,b,d in gates:z.append(sumterms([(a,1),(b,d)]))
    return [sumterms(row.items()) for row in rows]


def hub_circuit_certificate():
    matches=[hub_max(n,w) for n in (2,4,8) for w in (False,True)]
    assert [x['max_matches'] for x in matches]==[3,3,10,12,30,42]
    results=[];rng=random.Random(20261204)
    for s in matches:
        if s['kind']!='cyclic' or s['n']==2:continue
        n=s['n'];w=root(n)
        F=[[pow(w,j*k,P) for k in range(n)] for j in range(n)]
        u=[pow(w,j,P) for j in s['row_exponents']]
        v=[pow(w,j,P) for j in s['col_exponents']]
        residual=[[(F[j][k]*inv(u[j])-v[k])%P for k in range(n)] for j in range(n)]
        plans=[shared_forms(F),shared_forms([v]+residual)]
        ledgers=[]
        for idx,plan in enumerate(plans):
            counts=None
            for x in [[int(i==j) for i in range(n)] for j in range(n)]+[[rng.randrange(P) for _ in range(n)] for _ in range(4)]:
                c=Count();y=execute_forms(x,plan,c)
                if idx:y=[c.scale(c.plus(y[0],b),a) for a,b in zip(u,y[1:])]
                want=[sum(a*b for a,b in zip(row,x))%P for row in F]
                assert y==want
                if counts is None:counts=c.report()
                assert counts==c.report()
            ledgers.append(dict(mode=['direct_pair_cse','rank_one_hub_shared_cse'][idx],
                                shared_pair_gates=len(plan[0]),counts=counts,exact_cases=n+4))
        # Pair-overlap bound for full cyclic grid, including arbitrary field scales.
        k=n.bit_length()-1
        assert sum(math.gcd(a-b,n) for a,b in combinations(range(n),2))==k*n*n//4
        max_upper=(n+math.isqrt(n*n+2*k*n*n*n))//2
        assert s['max_matches']<=max_upper
        results.append(dict(n=n,cached_native=(3*k*n)//2-n+1,
                            independent_correction_add_floor=(n-1)+s['residual_entries'],
                            pair_overlap_agreement_upper=max_upper,candidates=ledgers))
    return dict(exact_agreement=matches,shared_circuits=results)


def half8(x):
    """A 19-add/subtract, one-halving circuit for H_8/2.

    See the pinned community scaled-WHT construction cited in README.
    All operations on NumPy vectors here represent independent field gates.
    """
    x0,x1,x2,x3,x4,x5,x6,x7=x
    a=(x0+x7)%P
    b=(x1+x6)%P
    c=(x2-x5)%P
    d=(x3-x4)%P
    p=(a-b)%P
    q=(c+d)%P
    h=(p-q)%P*inv(2)%P
    r=(h-x7)%P
    s=(h-x5)%P
    u=(r+x6)%P
    v=(s-x4)%P
    w=(s+x3)%P
    t=(r+x1)%P
    return np.stack([(a-v)%P,(u+c)%P,t,w,(t+q)%P,(p-w)%P,(v+b)%P,(u+d)%P])


def butterfly(x):
    x=x.copy()
    n=x.shape[-1]
    h=1
    while h<n:
        a=x.reshape(-1,2,h)
        u=a[:,0,:].copy();v=a[:,1,:].copy()
        a[:,0,:]=(u+v)%P;a[:,1,:]=(u-v)%P
        h*=2
    return x


def scaled_tensor_wht(x,normalized):
    n=x.shape[-1];f=n.bit_length()-1;assert n==1<<f
    x=x.copy();g,r=divmod(f,3);h=1
    for _ in range(g):
        a=x.reshape(-1,8,h)
        z=half8(a.transpose(1,0,2))
        a[:]=z.transpose(1,0,2)
        h*=8
    for _ in range(r):
        a=x.reshape(-1,2,h)
        u=a[:,0,:].copy();v=a[:,1,:].copy()
        a[:,0,:]=(u+v)%P;a[:,1,:]=(u-v)%P
        h*=2
    rho=(pow(root(8),1,P)+pow(root(8),-1,P))%P
    assert rho*rho%P==2
    scale=pow(2,g,P)
    if normalized:scale=scale*pow(rho,-f,P)%P
    if scale!=1:x=x*scale%P
    return x,dict(add_sub=(x.size//8)*19*g+x.size*r,
                  scalar_mul=(x.size//8)*g+x.size*int(scale!=1),neg=0)


def scaled_wht_certificate():
    # Full basis verification of the local circuit, then full independent
    # transform comparisons for two synthetic rows at each larger size.
    eye=np.eye(8,dtype=np.int64)
    H=np.array([[(-1)**((j&k).bit_count()%2) for k in range(8)] for j in range(8)],dtype=np.int64)%P
    assert np.array_equal(half8(eye)*2%P,H)
    rng=np.random.default_rng(20261204)
    rho=(root(8)+pow(root(8),-1,P))%P
    out=[]
    for f in (1,2,3,4,5,6,9,12,13,16,18):
        n=1<<f;x=rng.integers(0,P,size=(2,n),dtype=np.int64)
        native=butterfly(x)
        for norm in (False,True):
            a,c=scaled_tensor_wht(x,norm)
            want=native*pow(rho,-f,P)%P if norm else native
            assert np.array_equal(a,want)
            c={k:v//2 for k,v in c.items()};c['total']=sum(c.values())
            ref=n*f+(n if norm and pow(rho,-f,P)!=1 else 0)
            out.append(dict(bits=f,n=n,normalized=norm,rows=2,reference_ops=ref,
                            candidate=c,saving=ref-c['total']))
    return dict(local_basis_cases=8,full_tensor_cases=out)



def parity_dot(a,b):return (a&b).bit_count()%2


def canonical_planes(D):
    # Orthogonal to e_0 and the all-ones vector. Split into hyperbolic pairs.
    basis=[(1<<i)^(1<<(D-1)) for i in range(1,D-1)]
    pairs=[]
    while basis:
        u=basis[0];j=next(j for j in range(1,len(basis)) if parity_dot(u,basis[j]));v=basis[j]
        pairs.append((u,v))
        basis=[w^(u if parity_dot(w,v) else 0)^(v if parity_dot(w,u) else 0)
               for i,w in enumerate(basis) if i not in (0,j)]
    return pairs


def grouped_rank_certificate():
    """Only a common-subspace charged ledger; no executed route or free-cost saving."""
    profiles=[]
    for D in range(6,19,2):
        pairs=canonical_planes(D)
        triples=list(combinations(range(D),3))
        labels=[sum(1<<i for i in c) for c in triples]
        M=np.array([[int(i in c) for i in range(D)] for c in triples],dtype=np.int64)
        N=len(M);assert rank(M)==D and D!=9
        # B=M (I-J/9) M^T /2. Its middle factor is invertible here,
        # so every restricted row/column rank equals the incidence-row rank.
        inter=M@M.T
        B=(inter-1)*inv(2)%P
        assert np.all(np.diag(B)==1)
        forbidden=(inter%2==1)&~np.eye(N,dtype=bool)
        assert not np.any(B[forbidden])
        coord=[sum((parity_dot(v,y)<<(2*j))+(parity_dot(v,x)<<(2*j+1))
                   for j,(x,y) in enumerate(pairs)) for v in labels]
        mask=(1<<(D-2))-1
        def quadratic(z):return (z&(z>>1)&sum(1<<(2*j) for j in range(len(pairs)))).bit_count()%2
        signs=np.array([(-1)**((1^(v&1))^quadratic(c)) for v,c in zip(labels,coord)],dtype=np.int64)
        for v,c in zip(labels,coord):
            z=1^(((1<<D)-1) if 1^(v&1) else 0)
            for j,(x,y) in enumerate(pairs):
                if (c>>(2*j))&1:z^=x
                if (c>>(2*j+1))&1:z^=y
            assert z==v and not (c&~mask)
        def side(start,d):
            z=[(c>>start)&((1<<d)-1) for c in coord];p=[]
            for h in range(d+1):
                groups={}
                for i,x in enumerate(z):groups.setdefault(x>>h,[]).append(i)
                R=sum(rank(M[idx]) for idx in groups.values())
                p.append((h,R,len(groups)))
            return z,p
        best=None;best_cache=None;count=0;checked=0
        for a in range(2,D-2,2):
            b=D-2-a
            aa,pa=side(0,a);bb,pb=side(a,b)
            ka=np.array([(-1)**quadratic(i) for i in range(1<<a)],dtype=np.int64)
            kb=np.array([(-1)**quadratic(i) for i in range(1<<b)],dtype=np.int64)
            av=np.array(aa,dtype=np.int64);bv=np.array(bb,dtype=np.int64)
            left=ka[np.bitwise_xor(av[:,None],av[None,:])]*B%P
            right=kb[np.bitwise_xor(bv[:,None],bv[None,:])]*B%P
            right=right*signs[:,None]%P*signs[None,:]%P
            assert np.array_equal((left+right)%P,2*np.eye(N,dtype=np.int64))
            for ha,ra,ga in pa:
                for hb,rb,gb in pb:
                    weighted=(1<<ha)*ra+(1<<hb)*rb
                    assert weighted>=N
                    charge=(ha+1)*ra+(hb+1)*rb
                    cache=a+b-ha-hb
                    if ha<=1 and hb<=1:assert charge>=N
                    t=(charge,-cache,a,b,ha,hb,ra,rb,ga,gb)
                    if best is None or t<best:best=t
                    if cache and (best_cache is None or t<best_cache):best_cache=t
                    count+=charge<N and cache>0;checked+=1
        def describe(t):
            c,nc,a,b,ha,hb,ra,rb,ga,gb=t
            return dict(charged_calls_per_query_lane=c,cache_axes_per_label=-nc,
                        a=a,b=b,ha=ha,hb=hb,rank_sum_a=ra,rank_sum_b=rb,
                        groups_a=ga,groups_b=gb)
        profiles.append(dict(D=D,N=N,rank_B=D,profiles_checked=checked,
                             minimum=describe(best),minimum_with_cache=describe(best_cache),
                             charged_only_savings_with_cache=count))
    return profiles


def main():
    data=dict(schema=1,base_commit=BASE,paper_commit=PAPER,scaled_wht_commit=SCALED_WHT,
              field=P,root_2_27=TOP,
              phase=cyclic_phase_certificate(),hub=hub_circuit_certificate(),
              scaled_wht=scaled_wht_certificate(),
              grouped_rank=grouped_rank_certificate())
    data['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    print(json.dumps(data,sort_keys=True,indent=2))


if __name__=='__main__':main()
