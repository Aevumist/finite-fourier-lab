#!/usr/bin/env python3
"""Exact correlated Fourier-image synthesis, public synthetic data only."""
from collections import Counter, defaultdict, deque
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import numpy as np

P=2013265921
BASE='b501d4f33e9fc71d0f79e64725ceac64171fe4cc1c2552824ee85aa8e0600f9e'
PAPER='3344da59991ed94f9ba711217b29c1d760badfa6'
M=7
C=tuple(sum(1<<(j-1) for j in range(1,8) if (a&j).bit_count()%2) for a in range(8))
FRAME=tuple(C[a] for a in (0,1,2,4))
r8=pow(137,1<<24,P);SQRT2=(r8+pow(r8,-1,P))%P
assert SQRT2*SQRT2%P==2

def axes(mask):return tuple(j for j in range(M) if mask>>j&1)
def sign(a):return -1 if a.bit_count()%2 else 1

class Ledger:
    def __init__(self,f):self.f=f;self.w=1<<f;self.rho=pow(SQRT2,f,P);self.c=Counter()
    def add(self,a,b):self.c['add_sub']+=a.size;return (a+b)%P
    def sub(self,a,b):self.c['add_sub']+=a.size;return (a-b)%P
    def scale(self,a,c):
        c%=P
        if c==1:return a
        self.c['neg' if c==P-1 else 'mul']+=a.size
        return a*c%P
    def h(self,a,j):
        self.c['child_calls']+=a.size//a.shape[-1];o=a.copy()
        for k in range(self.f):
            s=1<<(j*self.f+k);z=o.reshape(-1,2,s);u,v=z[:,0,:].copy(),z[:,1,:].copy()
            z[:,0,:]=(u+v)%P;z[:,1,:]=(u-v)%P;self.c['add_sub']+=o.size
        return o
    def hs(self,a,js):
        for j in js:a=self.h(a,j)
        return a
    def row_h(self,x):
        o=x.copy()
        for s in (1,2,4):
            for a in range(0,8,2*s):
                u,v=o[a:a+s].copy(),o[a+s:a+2*s].copy()
                o[a:a+s]=self.add(u,v);o[a+s:a+2*s]=self.sub(u,v)
        return o
    def report(self):return dict(self.c,total=sum(self.c[k] for k in ('add_sub','mul','neg')))

def reference_h(x,js,f):
    a=x.copy();ix=np.arange(a.shape[-1],dtype=np.int64)
    for j in js:
        for k in range(f):
            b=1<<(j*f+k);l=ix[(ix&b)==0];r=l|b;u,v=a[...,l].copy(),a[...,r].copy()
            a[...,l]=(u+v)%P;a[...,r]=(u-v)%P
    return a

def steiner(m,terminals):
    n=1<<m;k=len(terminals)
    dist=np.array([[(a^b).bit_count() for b in range(n)] for a in range(n)],dtype=np.int16)
    dp=np.full((1<<k,n),1000,dtype=np.int16);meet=np.zeros_like(dp);split=np.zeros_like(dp)
    for i,t in enumerate(terminals):dp[1<<i]=dist[t];meet[1<<i]=t
    for s in range(1,1<<k):
        if s&(s-1)==0:continue
        a=(s-1)&s
        while a:
            b=s^a
            if a<b:
                val=dp[a]+dp[b];better=val<dp[s];dp[s,better]=val[better];split[s,better]=a
            a=(a-1)&s
        val=dp[s,:,None]+dist;dp[s]=val.min(axis=0);meet[s]=val.argmin(axis=0)
    edges=set()
    def path(u,v):
        for j in range(m):
            if (u^v)>>j&1:
                x=u^(1<<j);edges.add(tuple(sorted((u,x))));u=x
    def trace(s,v):
        u=int(meet[s,v]);path(v,u)
        if s&(s-1):
            a=int(split[s,u]);assert a and a!=s;trace(a,u);trace(s^a,u)
    trace((1<<k)-1,0)
    todo=deque([0]);seen={0};tree=[]
    while todo:
        v=todo.popleft()
        for a,b in sorted(edges):
            if v not in (a,b):continue
            w=b if v==a else a
            if w not in seen:seen.add(w);tree.append((w,v));todo.append(w)
    assert set(terminals)<=seen and len(tree)==int(dp[-1,0]);return tuple(tree)

LEGACY=((1,0),(2,0),(8,0),(3,1),(5,1),(6,2),(24,8),(14,6),(30,14),(13,5),(45,13),
        (19,3),(51,19),(11,3),(75,11),(21,5),(85,21),(38,6),(102,38),(56,24),(120,56))

def brute_steiner3(ts):
    best=8
    for s in range(1<<8):
        if any(not(s>>t&1) for t in ts) or s.bit_count()-1>=best:continue
        seen={0};todo=[0]
        while todo:
            u=todo.pop()
            for j in range(3):
                v=u^(1<<j)
                if s>>v&1 and v not in seen:seen.add(v);todo.append(v)
        if len(seen)==s.bit_count():best=len(seen)-1
    return best

def tree_images(g,led,tree):
    rows={0:g};depth={0:0}
    for v,u in tree:
        assert v not in rows and u in rows and (v^u).bit_count()==1
        rows[v]=led.h(rows[u],(v^u).bit_length()-1);depth[v]=depth[u]+1
    return np.stack([led.scale(rows[c],pow(led.rho,4-depth[c],P)) for c in C])

# All returned images have common raw scale rho^4=w^2. Two mixed even
# rows are rescaled once, rather than normalizing each child transform.
def coded_images(g,led):
    o0=led.h(g,0)                                 # 1
    e=led.h(o0,1)                                 # 2
    assert C[7]==1^2^8^64 and C[3]==1^2^16^32
    o3=led.h(e,6);o4a=led.h(e,5)                  # 3,4
    t7=led.h(o3,3);t3=led.h(o4a,4)                # 5,6
    e=led.h(o0,2)                                 # 7
    assert C[5]==1^4^8^32 and C[1]==1^4^16^64
    o5a=led.h(e,3);o4b=led.h(e,6)                 # 8,9
    t5=led.h(o5a,5);t1=led.h(o4b,4)               # 10,11
    e=led.scale(led.h(led.add(o4a,o4b),0),pow(led.w,-1,P)) # 12
    assert C[3]==16^1^32^2
    o5b=led.h(e,1);a=led.h(o5b,5)                 # 13,14: t0+t2
    e=led.scale(led.h(led.add(o5a,o5b),4),pow(led.w,-1,P)) # 15
    assert C[3]==32^16^1^2 and C[4]==32^16^8^64
    o0b=led.h(e,1);o3b=led.h(e,6)                 # 16,17
    b=led.h(o0b,0);c=led.h(o3b,3)                 # 18,19
    t0=led.scale(g,pow(led.rho,4,P))
    t2=led.sub(a,t0);t6=led.sub(led.sub(b,t1),t3);t4=led.sub(led.sub(c,t1),t6)
    return np.stack((t0,t1,t2,t3,t4,t5,t6,t7))

def compositions(total,k):
    if k==1:
        if total>=1:yield (total,)
    else:
        for a in range(1,total-k+2):
            for rest in compositions(total-a,k-1):yield (a,)+rest

def projection_bound(ts):
    constraints=[]
    for s in range(1,1<<M):
        r=len({s&t for t in ts})-1
        if r:constraints.append((axes(s),r))
    checked=0;constraints.sort(key=lambda z:(-z[1],len(z[0]),z[0]))
    for total in range(M,22):
        feasible=[]
        for g in compositions(total,M):
            checked+=1
            if all(sum(g[i] for i in js)>=r for js,r in constraints):feasible.append(g)
        if feasible:return dict(minimum=total,multiplicities=feasible,checked=checked,projection_constraints=len(constraints))
    raise AssertionError('unexpected bound')

def rref(xs):
    b={}
    for x in xs:
        for i,v in sorted(b.items()):
            if x>>i&1:x^=v
        if x:
            i=(x&-x).bit_length()-1
            for j,v in tuple(b.items()):
                if v>>i&1:b[j]=v^x
            b[i]=x
    return tuple(v for i,v in sorted(b.items()))

def span(b):
    x=[0]
    for u in b:x += [v^u for v in x]
    return x

def symp(a,b,m):return sum(((a>>i)&1)*((b>>(2*m-1-i))&1) for i in range(2*m))%2

def piv(b):return {(x&-x).bit_length()-1 for x in b}

def apartment(b,m):
    p=piv(b);assert len(p)==m and all((i in p)!=((2*m-1-i) in p) for i in range(m))
    return sum(1<<i for i in range(m) if i in p)

def lagrangian_certificate():
    records=[]
    for m in range(1,5):
        L={()}
        for d in range(m):
            nxt=set()
            for b in L:
                S=set(span(b))
                for v in range(1,1<<(2*m)):
                    if v not in S and not any(symp(v,u,m) for u in b):nxt.add(rref((*b,v)))
            L=nxt
        assert len(L)==int(np.prod([1+(1<<i) for i in range(1,m+1)]))
        values={b:apartment(b,m) for b in L};facets=defaultdict(list)
        for b in sorted(L):
            points=span(b)
            for h in range(1,1<<m):
                F=rref(points[i] for i in range(1<<m) if (i&h).bit_count()%2==0)
                assert len(F)==m-1 and piv(F)<=piv(b);facets[F].append(b)
        pairs=0
        for group in facets.values():
            assert len(group)==3
            for a,b in combinations(group,2):
                assert (values[a]^values[b]).bit_count()<=1;pairs+=1
        for mask in range(1<<m):
            b=rref(1<<(i if mask>>i&1 else 2*m-1-i) for i in range(m));assert values[b]==mask
        records.append(dict(m=m,lagrangians=len(L),adjacent_pairs=pairs))
    rng=np.random.default_rng(20261205);checks=0
    for m in (7,14,21):
        b=rref(1<<(2*m-1-i) for i in range(m));seq=[b]
        for _ in range(160):
            j=int(rng.integers(m));k=int(rng.integers(m));mode=int(rng.integers(3));rj=2*m-1-j;rk=2*m-1-k
            def move(x):
                if mode==0:
                    v=((x>>j)^(x>>rj))&1;return x^((v<<j)|(v<<rj))
                if mode==1:return x^(((x>>j)&1)<<rj)
                if j==k:return x
                return x^(((x>>j)&1)<<k)^(((x>>rk)&1)<<rj)
            b=rref(move(x) for x in b);apartment(b,m)
            assert not any(symp(u,v,m) for u,v in combinations(b,2))
            for a in seq[-8:]:
                d=len(rref((*a,*b)))-m
                assert (apartment(a,m)^apartment(b,m)).bit_count()<=d;checks+=1
            seq.append(b)
    return dict(enumeration=records,larger_exact_pair_checks=checks)

def quotient_certificate():
    def coset(x):return min(x^c for c in C)
    groups=defaultdict(list)
    for x in range(1<<M):groups[coset(x)].append(x)
    assert len(groups)==16 and all(len(g)==8 for g in groups.values())
    neighbors={coset(1<<j):j for j in range(M)};assert len(neighbors)==7
    even=[s for s in groups if s.bit_count()%2==0];odd=[s for s in groups if s.bit_count()%2]
    assert len(even)==len(odd)==8 and len(set(odd)-neighbors.keys())==1
    pair_counts=[]
    for s in sorted(even):
        if s==0:continue
        pairs=[(j,k) for j,k in combinations(range(M),2) if coset((1<<j)|(1<<k))==s]
        assert len(pairs)==3 and len({j for p in pairs for j in p})==6
        pair_counts.append([s,pairs])
    infeasible=[]
    for b in range(4):
        for d in range(4-b):
            cap=(2 if d==0 else 3)*b;assert cap<7;infeasible.append([b,d,cap])
    return dict(classes=16,root_neighbors=7,nonroot_even_pair_representatives=pair_counts,
                homogeneous_floor=19,optimistic_18_call_cases=infeasible)

class ScalarLedger(Ledger):
    def __init__(self,f,q):super().__init__(f);self.q=q
    def h(self,a,j):self.c['child_calls']+=1;return a*(self.rho*sign(self.q&(1<<j))%P)%P

def scalar_certificate():
    count=0
    for f in range(1,8):
        for q in range(1<<M):
            led=ScalarLedger(f,q);out=coded_images(np.array([1],dtype=np.int64),led)[:,0]
            want=[pow(led.rho,4,P)*sign(q&c)%P for c in C]
            assert out.tolist()==want and led.c['child_calls']==19;count+=1
    return count

def predictor(x,A,f):
    # Previous strong ordinary factorization, common input to both repairs.
    led=Ledger(f);t=led.row_h(x)
    for a,c in enumerate(C):t[a]=led.scale(led.hs(t[a],axes(c)),pow(led.rho,-c.bit_count(),P))
    g=t[0].copy()
    for a in t[1:]:g=led.add(g,a)
    y=[]
    for a,c in enumerate(C):
        js=tuple(j for j in range(A) if not(c>>j&1))
        y.append(led.scale(led.hs(led.sub(t[a],g),js),pow(led.rho,A-len(js),P)))
    return led.scale(led.row_h(np.stack(y)),pow(8,-1,P)),led.report()

def reference_predictor(x,A,f):
    rho=pow(SQRT2,f,P);out=np.zeros_like(x)
    for a,c in enumerate(C[1:],1):
        js=tuple(j for j in range(A) if not(c>>j&1))
        signs=np.array([-sign(a&b)*pow(rho,4,P)%P for b in range(8)],dtype=np.int64)
        out=(out+reference_h(x,js,f)*signs[:,None])%P
    return out

def repair(x,pred,A,f,mode,tree):
    led=Ledger(f);sx=x[0].copy();sp=pred[0].copy()
    for a in range(1,8):sx=led.add(sx,x[a]);sp=led.add(sp,pred[a])
    g=led.sub(led.hs(sx,range(A)),sp)
    coeff=coded_images(g,led) if mode=='coded' else tree_images(g,led,tree)
    corr=led.scale(led.row_h(coeff),pow(8*pow(led.rho,4,P)%P,-1,P))
    return led.add(pred,corr),led.report()

def main():
    assert __debug__ and np.__version__=='2.3.5'
    t=steiner(7,C);small=steiner(7,FRAME);assert len(t)==20 and len(small)==9
    for s in range(1<<7):
        ts=(0,)+tuple(i+1 for i in range(7) if s>>i&1)
        assert len(steiner(3,ts))==brute_steiner3(ts)
    bp=projection_bound(C);sp=projection_bound(FRAME);assert bp['minimum']==18 and sp['minimum']==9
    cert=dict(steiner_balanced=t,steiner_unbalanced=small,small_cube_brute_cases=128,
              projection_balanced=bp,projection_unbalanced=sp,clifford_retraction=lagrangian_certificate(),
              quotient=quotient_certificate(),scalar_sign_checks=scalar_certificate())
    rng=np.random.default_rng(20261206);primitive=[];full=[]
    for A,f in ((7,1),(7,2),(8,2),(7,3)):
        g=rng.integers(0,P,size=1<<(A*f),dtype=np.int64);led=Ledger(f)
        want=np.stack([reference_h(g,axes(c),f)*pow(led.rho,4-c.bit_count(),P)%P for c in C]);modes={}
        for mode,tree in (('legacy',LEGACY),('tree',t),('coded',None)):
            led=Ledger(f);out=coded_images(g,led) if mode=='coded' else tree_images(g,led,tree)
            assert np.array_equal(want,out);modes[mode]=led.report();del out
        assert [modes[k]['child_calls'] for k in ('legacy','tree','coded')]==[21,20,19]
        primitive.append(dict(A=A,f=f,entries=want.size,exact=True,modes=modes));del want,g
    for A,f,seed in ((7,1,20261206),(7,2,20261206),(7,2,20261207),(9,2,20261206)):
        rng=np.random.default_rng(seed);x=rng.integers(0,P,size=(8,1<<(A*f)),dtype=np.int64)
        pred,pc=predictor(x,A,f);assert np.array_equal(pred,reference_predictor(x,A,f))
        want=reference_h(x,range(A),f);modes={}
        for mode,tree in (('tree',t),('coded',None)):
            out,rc=repair(x,pred,A,f,mode,tree);assert np.array_equal(out,want)
            modes[mode]=dict(repair=rc,total_calls=pc['child_calls']+rc['child_calls'],total_field_ops=pc['total']+rc['total']);del out
        full.append(dict(A=A,f=f,seed=seed,entries=x.size,predictor=pc,modes=modes,direct_calls=8*A,direct_additions=A*f*x.size,exact=True))
    report=dict(schema=1,base=BASE,paper=PAPER,field=P,source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),numpy=np.__version__,certificate=cert,primitive=primitive,full=full,
                scope='Exact synthetic correlated-image and full predictor/repair arithmetic; no timing, saving recursion, cyclic NTT, or cryptographic security claims.')
    print(json.dumps(report,sort_keys=True,indent=2))

if __name__=='__main__':main()
