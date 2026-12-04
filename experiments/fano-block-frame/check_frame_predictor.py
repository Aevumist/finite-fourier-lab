#!/usr/bin/env python3
"""Unbalanced character-frame cubic: exact joint rare-query predictor and repair."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from itertools import combinations, product
from functools import lru_cache
import json
import numpy as np

P=2013265921
BASE='352ab2904e7114c7fb2e7d4f932081e258c6a2c28202e3285a4806293f41fcac'
PAPER='3344da59991ed94f9ba711217b29c1d760badfa6'
M,W=7,4
MASKS=(0,1,2,4)
CODES=tuple(sum(1<<(j-1) for j in range(1,8) if (a&j).bit_count()%2) for a in MASKS)
r8=pow(137,1<<24,P);SQRT2=(r8+pow(r8,-1,P))%P
assert SQRT2*SQRT2%P==2

def sg(a):return -1 if a.bit_count()%2 else 1

def axes(mask,A):return tuple(j for j in range(A) if mask>>j&1)

class Ledger:
    def __init__(self,f):self.f=f;self.rho=pow(SQRT2,f,P);self.c=Counter()
    def add(self,a,b):self.c['add_sub']+=a.size;return (a+b)%P
    def sub(self,a,b):self.c['add_sub']+=a.size;return (a-b)%P
    def neg(self,a):self.c['neg']+=a.size;return -a%P
    def scale(self,a,c):
        if c==1:return a
        if c==P-1:return self.neg(a)
        self.c['mul']+=a.size;return a*c%P
    def h(self,a,j):
        self.c['child_calls']+=a.size//a.shape[-1];o=a.copy()
        for k in range(self.f):
            s=1<<(j*self.f+k);z=o.reshape(-1,2,s);u,v=z[:,0,:].copy(),z[:,1,:].copy()
            z[:,0,:]=(u+v)%P;z[:,1,:]=(u-v)%P;self.c['add_sub']+=o.size
        return o
    def hs(self,a,js):
        for j in js:a=self.h(a,j)
        return a
    def ks(self,a,js):return self.scale(self.hs(a,js),pow(self.rho,-len(js),P))
    def report(self):return dict(self.c,total=sum(self.c[k] for k in ('add_sub','mul','neg')))

def ref_h(x,js,f):
    # Independent bit-partner implementation.
    a=x.copy();ix=np.arange(a.shape[-1],dtype=np.int64)
    for j in js:
        for k in range(f):
            b=1<<(j*f+k);l=ix[(ix&b)==0];r=l|b;u,v=a[...,l].copy(),a[...,r].copy()
            a[...,l]=(u+v)%P;a[...,r]=(u-v)%P
    return a

def oracle_pred(x,A,f):
    rho=pow(SQRT2,f,P);y=np.zeros_like(x)
    for a in range(W):
        for b in range(W):
            if a==b:continue
            c=CODES[a]^CODES[b];js=axes(((1<<A)-1)^c,A)
            y[a]=(y[a]-ref_h(x[b],js,f)*pow(rho,c.bit_count(),P))%P
    return y

def two_rare(t,led,j0,j1,r0,r1):
    """Rank-optimal two-query central map. No calls to a full row oracle."""
    rem=[a for a in range(W) if a not in (r0,r1)]
    order=(r0,r1,*rem);x0,x1,x2,x3=t[list(order)]
    u=led.add(x2,x3)
    a=led.ks(u,(j1,));b=led.ks(x0,(j1,));c=led.ks(x3,(j1,))
    d=led.ks(u,(j0,));e=led.ks(led.add(x1,c),(j0,));g=led.ks(led.sub(led.add(x1,a),c),(j0,))
    y=np.empty_like(t)
    for i,v in zip(order,(led.neg(led.add(x1,a)),led.neg(led.add(x0,d)),
                          led.neg(led.add(b,e)),led.neg(led.add(b,g)))):y[i]=v
    return y

def two_rare_raw(t,led,j0,j1,r0,r1):
    """Input singleton rows scaled by rho; output singleton rows by rho,
    other rows by rho^2, with the common minus sign deferred. Six raw H calls.
    """
    order=(r0,r1,*[a for a in range(W) if a not in (r0,r1)])
    x0,x1,x2,x3=t[list(order)];u=led.add(x2,x3)
    a=led.h(u,j1);b=led.h(x0,j1);c=led.h(x3,j1)
    d=led.h(u,j0);e=led.h(led.add(x1,c),j0);g=led.h(led.sub(led.add(x1,a),c),j0)
    y=np.empty_like(t)
    for i,v in zip(order,(led.add(x1,a),led.add(x0,d),led.add(b,e),led.add(b,g))):y[i]=v
    return y

def singleton(j):
    s=[a for a,c in enumerate(CODES) if c>>j&1]
    assert len(s) in (1,3)
    return s[0] if len(s)==1 else next(a for a in range(W) if a not in s)

def predictor(x,A,f,mode):
    led=Ledger(f);sel=(0,1) if mode!='ordinary' else ();sm=sum(1<<j for j in sel);full=(1<<A)-1
    rare={singleton(j) for j in sel}
    raw=mode=='fused_raw'
    t=[]
    for a,c in enumerate(CODES):
        js=axes(c&~sm,A);exponent=(1 if raw and a in rare else 0)-len(js)
        t.append(led.scale(led.hs(x[a],js),pow(led.rho,exponent,P)))
    t=np.stack(t)
    if mode=='fused_raw':y=two_rare_raw(t,led,*sel,*(singleton(j) for j in sel))
    elif mode=='fused_normalized':y=two_rare(t,led,*sel,*(singleton(j) for j in sel))
    else:
        g=t[0].copy()
        for a in t[1:]:g=led.add(g,a)
        y=np.stack([led.sub(t[a],g) for a in range(W)])
    out=[]
    for a,c in enumerate(CODES):
        js=axes((full^c)&~sm,A);exponent=A-len(js)-(1 if a in rare else 2) if raw else A-len(js)
        factor=pow(led.rho,exponent,P)*(-1 if raw else 1)%P
        out.append(led.scale(led.hs(y[a],js),factor))
    return np.stack(out),led.report()

def repair(x,pred,A,f):
    # Rank-one error v v^T, with v_0=1. The one retained check is row 0.
    led=Ledger(f);res=led.sub(led.hs(x[0],range(A)),pred[0])
    # C1,C2,C4 share bit 6; C1 and C2 additionally share bit 2.
    h=led.h(res,6);p=led.h(h,2)
    a=led.scale(led.hs(p,axes(CODES[1]&~((1<<6)|(1<<2)),A)),pow(led.rho,-4,P))
    b=led.scale(led.hs(p,axes(CODES[2]&~((1<<6)|(1<<2)),A)),pow(led.rho,-4,P))
    c=led.scale(led.hs(h,axes(CODES[3]&~(1<<6),A)),pow(led.rho,-4,P))
    y=led.add(pred,np.stack((res,a,b,c)))
    return y,led.report()

def rank(a):
    a=np.array(a,dtype=np.int64,copy=True)%P;i=0
    for j in range(a.shape[1]):
        ix=np.flatnonzero(a[i:,j])
        if not len(ix):continue
        k=i+int(ix[0]);a[[i,k]]=a[[k,i]];a[i]=a[i]*pow(int(a[i,j]),-1,P)%P
        if i+1<len(a):a[i+1:]=(a[i+1:]-a[i+1:,j,None]*a[i,None,:])%P
        i+=1
        if i==len(a):break
    return i

def cert():
    # Spectrum: rank-one error, exact cubic entries and sign differences.
    mat=[];ranks=Counter();traces=[]
    for q in range(1<<M):
        z=sg(q);v=np.array([sg(c&q) for c in CODES],dtype=np.int64)
        p=z*(np.eye(W,dtype=np.int64)-v[:,None]*v[None,:]);e=z*np.eye(W,dtype=np.int64)-p
        assert rank(e)==1 and np.array_equal(p,np.array([[0 if a==b else -sg(q&(((1<<M)-1)^CODES[a]^CODES[b])) for b in range(W)] for a in range(W)]))
        mat.append(p);traces.append(int(np.trace(e)*z));
    assert set(traces)=={W}
    for q in range(1<<M):
        for j in range(M):
            if q>>j&1:continue
            r=rank(mat[q]-mat[q^(1<<j)]);g=sum(c>>j&1 for c in CODES)
            assert r==(3 if g in (1,3) else 4);ranks[(j+1,r)]+=1
    # Test two-rare formula on every row-basis vector and sign combination,
    # for all six unordered pairs of the four rare queries. Use exact scalars.
    n=0;rare=[j for j in range(M) if sum(c>>j&1 for c in CODES) in (1,3)]
    for j,k in combinations(rare,2):
        r0,r1=singleton(j),singleton(k);assert r0!=r1
        for q0,q1 in ((1,1),(1,-1),(-1,1),(-1,-1)):
            class ScalarLedger(Ledger):
                def ks(self,a,js):
                    assert len(js)==1 and js[0] in (j,k)
                    self.c['child_calls']+=1;return a*(q0 if js[0]==j else q1)%P
            for b in range(W):
                x=np.eye(W,dtype=np.int64)[:,b,None];led=ScalarLedger(1)
                y=two_rare(x,led,j,k,r0,r1)[:,0];want=[]
                for a in range(W):
                    v=0 if a==b else -((q0 if (a==r0)==(b==r0) else 1)*(q1 if (a==r1)==(b==r1) else 1))
                    want.append(v%P)
                assert y.tolist()==want and led.c['child_calls']==6
                # Use a valid rho at f=1, model raw H eigenvalues rho*q.
                class RawScalarLedger(ScalarLedger):
                    def h(self,a,jj):
                        self.c['child_calls']+=1
                        return a*(SQRT2*(q0 if jj==j else q1)%P)%P
                u=x.copy();u[[r0,r1]]=u[[r0,r1]]*SQRT2%P
                rl=RawScalarLedger(1);z=two_rare_raw(u,rl,j,k,r0,r1)[:,0]
                z=[-int(z[a])*pow(SQRT2,-(1 if a in (r0,r1) else 2),P)%P for a in range(W)]
                assert z==want and rl.c['child_calls']==6;n+=1
    return dict(sign_edge_rank_by_query=[[j,r,count] for (j,r),count in sorted(ranks.items())],
                sum_minimum_query_ranks=sum(3 if j in rare else 4 for j in range(M)),
                error_rank=1,distinct_cubic_monomials=len(set(CODES[a]^CODES[b] for a,b in combinations(range(W),2))),
                scalar_two_query_basis_cases=n)

def ordered_screen():
    # Lower bound for a central subset evaluated in contiguous query stages.
    # Every other axis retains the original complementary row boundaries (W calls).
    full=(1<<M)-1
    terms=[(a,b,full^CODES[a]^CODES[b]) for a,b in product(range(W),repeat=2) if a!=b]
    def inds(s):return [j for j in range(M) if s>>j&1]
    def pack(c,js):return sum(((c>>j)&1)<<k for k,j in enumerate(js))
    @lru_cache(None)
    def edge_rank(past,j,future):
        s,t=inds(past),inds(future)
        a=np.zeros((W<<len(t),W<<len(s)),dtype=np.int64)
        for o,i,c in terms:
            if c>>j&1:a[(o<<len(t))+pack(c,t),(i<<len(s))+pack(c,s)]-=1
        return rank(a)
    profiles=[]
    for chosen in range(1<<M):
        dp={0:(0,())}
        for s in range(1,chosen+1):
            if s&chosen!=s:continue
            dp[s]=min((dp[s^(1<<j)][0]+edge_rank(s^(1<<j),j,chosen^s),
                       dp[s^(1<<j)][1]+(j,)) for j in inds(s))
        middle,order=dp[chosen];profiles.append(dict(mask=chosen,middle=middle,
            total_floor=middle+W*(M-chosen.bit_count()),order=[j+1 for j in order]))
    minima=[min(r['total_floor'] for r in profiles if r['mask'].bit_count()==i) for i in range(M+1)]
    assert minima==[28,27,26,26,26,26,27,28]
    assert profiles[3]['middle']==6
    return dict(scope='Fixed complementary boundary gates on unselected axes; each selected query in one contiguous central stage; arbitrary constant row maps/work rows.',
                exact_derivative_flattening_ranks=edge_rank.cache_info().currsize,
                min_total_by_central_size=minima,profiles=profiles)

def main():
    assert __debug__;c=cert();out=[]
    for A,f,seed in ((7,1,20261205),(7,2,20261205),(9,2,20261205),(9,2,20261206),(7,3,20261206)):
        n=1<<(A*f);x=np.random.default_rng(seed).integers(0,P,size=(W,n),dtype=np.int64)
        pred=oracle_pred(x,A,f);want=ref_h(x,range(A),f);r=dict(A=A,f=f,seed=seed,entries=x.size,direct_calls=W*A,direct_ops=x.size*A*f,paths={})
        for mode in ('ordinary','fused_normalized','fused_raw'):
            p,pl=predictor(x,A,f,mode);assert np.array_equal(p,pred)
            y,rl=repair(x,p,A,f);assert np.array_equal(y,want)
            r['paths'][mode]=dict(predictor=pl,repair=rl,
                total_calls=pl['child_calls']+rl['child_calls'],total_ops=pl['total']+rl['total'],exact=True)
        out.append(r)
    print(json.dumps(dict(schema=1,base=BASE,paper=PAPER,source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),numpy=np.__version__,
                          field=P,mask_indices=MASKS,codes=CODES,certificate=c,ordered_screen=ordered_screen(),results=out,
                          scope='Full synthetic frame predictor and one-check repair. No timing, RSS, or proof results.'),sort_keys=True,indent=2))

if __name__=='__main__':main()
