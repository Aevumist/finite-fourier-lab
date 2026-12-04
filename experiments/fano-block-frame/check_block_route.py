#!/usr/bin/env python3
"""Exact Fano whole-predictor/repair using cross-line block fitting.
Public synthetic arithmetic only; no timing or prover claims.
"""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import json
import numpy as np

P = 2013265921
BASE = '352ab2904e7114c7fb2e7d4f932081e258c6a2c28202e3285a4806293f41fcac'
PAPER = '3344da59991ed94f9ba711217b29c1d760badfa6'
D, M, N, R = 8, 7, 5, 8
A = M + D - 3
SUB = ((0,1,2),(3,4,5),(0,1,6),(2,3,4),(5,6,7))
LINES = tuple(tuple(j-1 for j in range(1,8) if (a&j).bit_count()%2==0) for a in range(1,8))
CODES = (0,) + tuple(sum(1<<j for j in range(M) if j not in L) for L in LINES)
r8 = pow(137,1<<24,P)
SQRT2 = (r8+pow(r8,-1,P))%P
assert SQRT2*SQRT2%P == 2


def sg(a): return -1 if a.bit_count()%2 else 1

def outside(n,s): return tuple(i for i in range(n) if i not in s)

def edge(v,w): return (v-w)%N in (1,N-1)

def rank(a):
    a=np.array(a,dtype=np.int64,copy=True)%P
    i=0
    for j in range(a.shape[1]):
        piv=np.flatnonzero(a[i:,j])
        if not len(piv):continue
        h=i+int(piv[0]);a[[i,h]]=a[[h,i]]
        a[i]=a[i]*pow(int(a[i,j]),-1,P)%P
        if i+1<len(a):a[i+1:]=(a[i+1:]-a[i+1:,j,None]*a[i,None,:])%P
        i+=1
        if i==len(a):break
    return i


def groups(mode,d=7):
    out=[]
    if mode=='scalar':
        for l in range(d):
            s=l%5
            for g in ((s,(s+1)%5),((s+2)%5,(s+3)%5),((s+4)%5,)):
                out.append(tuple((v,l) for v in g))
    elif mode=='block':
        for l in range(0,d-d%2,2):
            for v in range(N):out.append(((v,l+1),((v+1)%N,l)))
        if d%2:
            for g in ((0,1),(2,3),(4,)):out.append(tuple((v,d-1) for v in g))
    else:raise ValueError(mode)
    assert sorted(p for g in out for p in g)==list(product(range(N),range(d)))
    for g in out:assert all(edge(v,w) for (v,_),(w,_) in combinations(g,2))
    return tuple(out)


def coeff_matrix(mode,d=7):
    g=groups(mode,d);u=np.zeros((N*d,len(g)),dtype=np.int64)
    for c,items in enumerate(g):
        for v,l in items:u[d*v+l,c]=1
    b=u@u.T
    for v,w in product(range(N),repeat=2):
        block=b[d*v:d*v+d,d*w:d*w+d]
        if v==w:assert np.array_equal(block,np.eye(d,dtype=np.int64))
        elif not edge(v,w):assert not np.any(block)
    return rank(b)


class Ledger:
    def __init__(self):self.c=Counter()
    def add(self,a,b):self.c['add_sub']+=a.size;return (a+b)%P
    def sub(self,a,b):self.c['add_sub']+=a.size;return (a-b)%P
    def scale(self,a,c):
        if c==1:return a
        self.c['neg' if c==P-1 else 'mul']+=a.size
        return a*c%P
    def signed_rows(self,a,l):
        out=a.copy();mask=[b for b in range(R) if sg((l+1)&b)==1]
        self.c['neg']+=len(mask)*a.shape[-1]
        out[mask]=(-out[mask])%P;return out
    def h(self,a,axis,f):
        n=a.shape[-1];self.c['child_calls']+=a.size//n
        out=a.copy()
        for k in range(f):
            s=1<<(axis*f+k);z=out.reshape(-1,2,s)
            x,y=z[:,0,:].copy(),z[:,1,:].copy()
            z[:,0,:]=(x+y)%P;z[:,1,:]=(x-y)%P
            self.c['add_sub']+=a.size
        return out
    def hs(self,a,axes,f):
        for j in axes:a=self.h(a,j,f)
        return a
    def row_h(self,a):
        out=a.copy()
        for s in (1,2,4):
            for i in range(0,R,2*s):
                u,v=out[:,i:i+s].copy(),out[:,i+s:i+2*s].copy()
                out[:,i:i+s]=self.add(u,v);out[:,i+s:i+2*s]=self.sub(u,v)
        return out
    def report(self):return dict(self.c,total=sum(self.c[k] for k in ('add_sub','mul','neg')))


@lru_cache(None)
def idx(v,l,f):
    axes=[None]*A
    for j,p in zip(LINES[l],SUB[v]):axes[j]=p
    for j,p in zip(range(M,A),outside(D,SUB[v])):axes[j]=p
    for j,p in zip(outside(M,LINES[l]),range(D,A)):axes[j]=p
    assert sorted(axes)==list(range(A))
    x=np.arange(1<<(A*f),dtype=np.int64);y=np.zeros_like(x)
    for j,p in enumerate(axes):y|=((x>>(j*f))&((1<<f)-1))<<(p*f)
    return y


def gather(x,v,l,f):
    out=np.empty_like(x);out[...,idx(v,l,f)]=x;return out

def scatter(x,v,l,f):return x[...,idx(v,l,f)]

def aux_axes(v,s):return tuple(M+outside(D,SUB[v]).index(p) for p in s)


def sum_rows(a,led):
    out=a[:,0].copy()
    for j in range(1,R):out=led.add(out,a[:,j])
    return out


def accumulate(acc,key,value,led):
    if key in acc:acc[key]=led.add(acc[key],value)
    else:acc[key]=value.copy()


def reference_h(x,axes,f):
    # Independent strided butterfly with explicit bit partners.
    out=x.copy();ids=np.arange(out.shape[-1],dtype=np.int64)
    for j in axes:
        for k in range(f):
            bit=1<<(j*f+k);lo=ids[(ids&bit)==0];hi=lo|bit
            a,b=out[...,lo].copy(),out[...,hi].copy()
            out[...,lo]=(a+b)%P;out[...,hi]=(a-b)%P
    return out


def reference_predictor(x,f):
    out=np.zeros_like(x)
    for l,L in enumerate(LINES):
        y=reference_h(x,L,f)
        signs=np.array([-sg((l+1)&b)%P for b in range(R)],dtype=np.int64)
        out=(out+y*signs[None,:,None])%P
    return reference_h(out,range(M,A),f)


def ordinary_predictor(x,f):
    # Strong row-frequency factorization, not seven separate line transforms.
    # Return in full-target raw normalization rho^A P.
    led=Ledger();rho=pow(SQRT2,f,P);t=led.row_h(x)
    for a,c in enumerate(CODES):
        axes=tuple(j for j in range(M) if c>>j&1)
        t[:,a]=led.scale(led.hs(t[:,a],axes,f),pow(rho,-len(axes),P))
    g=sum_rows(t,led);y=np.empty_like(x)
    for a,c in enumerate(CODES):
        axes=tuple(j for j in range(A) if not(c>>j&1))
        y[:,a]=led.scale(led.hs(led.sub(t[:,a],g),axes,f),pow(rho,A-len(axes),P))
    return led.scale(led.row_h(y),pow(R,-1,P)),led.report()


def routed(x,f,mode):
    """Raw cubic: all charged cross-line terms and actual free cancellations."""
    gs=groups(mode);charged=Ledger();free=Ledger();ca={};fa={}
    edges=sorted({(v,w) for g in gs for (v,l),(w,k) in product(g,repeat=2) if v!=w})
    caches={}
    for v in range(N):
        ws=[w for i,w in edges if i==v];ss=[set(SUB[w]) for w in ws]
        if not ss:continue
        common=tuple(sorted(set.intersection(*ss)))
        base=free.hs(x[v],aux_axes(v,common),f)
        for w in ws:
            more=tuple(p for p in SUB[w] if p not in common)
            caches[v,w]=free.hs(base,aux_axes(v,more),f)
    for g in gs:
        v,l=g[0];z=gather(x[v],v,l,f)
        for v,l in g[1:]:z=charged.add(z,gather(x[v],v,l,f))
        z=charged.hs(z,range(D),f)
        for w,k in g:
            accumulate(ca,w,charged.signed_rows(scatter(z,w,k,f),k),charged)
            for v,l in g:
                if v==w:continue
                u=scatter(gather(caches[v,w],v,l,f),w,k,f)
                accumulate(fa,w,free.signed_rows(u,k),free)
    out=np.stack([charged.sub(ca[v],free.hs(fa[v],range(M,A),f)) if v in fa else ca[v] for v in range(N)])
    return out,dict(charged=charged.report(),free=free.report(),channels=len(gs),free_edges=len(edges),
                    mixed_directed_slots=sum(2 for g in gs if len(g)==2 and g[0][1]!=g[1][1]))



def pooled_rows(x,f):
    """Cross-line AND cross-shift packing: d=7R independent slots/label.
    Every slot occurs once; all off-diagonal blocks use free edges.
    """
    gs=groups('block',7*R);charged=Ledger();free=Ledger();ca={};fa={};caches={}
    for v in range(N):
        ws=((v-1)%N,(v+1)%N)
        common=tuple(sorted(set(SUB[ws[0]])&set(SUB[ws[1]])))
        base=free.hs(x[v],aux_axes(v,common),f)
        for w in ws:
            caches[v,w]=free.hs(base,aux_axes(v,tuple(p for p in SUB[w] if p not in common)),f)
    # A slot is (shift,line); its map and destination coefficient are explicit.
    for g in gs:
        v,bslot=g[0];b,l=divmod(bslot,7);z=gather(x[v,b],v,l,f)
        for v,bslot in g[1:]:
            b,l=divmod(bslot,7);z=charged.add(z,gather(x[v,b],v,l,f))
        z=charged.hs(z,range(D),f)
        for w,kslot in g:
            a,k=divmod(kslot,7);sign=-sg((k+1)&a)%P
            accumulate(ca,(w,a),charged.scale(scatter(z,w,k,f),sign),charged)
            for v,lslot in g:
                if v==w:continue
                b,l=divmod(lslot,7)
                u=scatter(gather(caches[v,w][b],v,l,f),w,k,f)
                accumulate(fa,(w,a),free.scale(u,sign),free)
    out=np.stack([np.stack([charged.sub(ca[v,b],free.hs(fa[v,b],range(M,A),f)) for b in range(R)]) for v in range(N)])
    return out,dict(charged=charged.report(),free=free.report(),channels=len(gs),free_edges=10,
                    mixed_directed_slots=sum(2 for g in gs if g[0][1]%7!=g[1][1]%7),
                    mixed_shift_directed_slots=sum(2 for g in gs if g[0][1]//7!=g[1][1]//7))

def prefix_tree():
    # Construct a shared monotone prefix forest for the seven weight-four
    # code masks. Greedy pair cover, then common singleton cover. No optimum claim.
    targets=set(CODES[1:]);pairs=[sum(1<<j for j in c) for c in combinations(range(M),2)]
    assignments={};left=targets.copy()
    while left:
        p=max(pairs,key=lambda q:(sum(q&m==q for m in left),-q))
        for m in sorted(left.copy()):
            if p&m==p:assignments[m]=p;left.remove(m)
    ps=set(assignments.values());singles=None
    for k in range(1,M+1):
        for inds in combinations(range(M),k):
            s={1<<j for j in inds}
            if all(any(q&p==q for q in s) for p in ps):singles=s;break
        if singles is not None:break
    tree=[(s,0) for s in sorted(singles)]
    tree += [(p,min(s for s in singles if s&p==s)) for p in sorted(ps)]
    for m in sorted(targets):
        p=assignments[m];j=min(j for j in range(M) if m>>j&1 and not p>>j&1)
        q=p|(1<<j);tree.extend(((q,p),(m,q)))
    return tree


def repair(x,pred,f):
    # Input pred already in full-target raw normalization rho^A P.
    # Fano selector: E_beta=(1/8) sum_a (-1)^(a dot beta) K_Ca.
    led=Ledger();rho=pow(SQRT2,f,P)
    res=led.sub(led.hs(sum_rows(x,led),range(A),f),sum_rows(pred,led))
    cache={0:res}
    for mask,parent in prefix_tree():
        if mask not in cache:cache[mask]=led.h(cache[parent],(mask^parent).bit_length()-1,f)
    coeff=np.stack([led.scale(res,pow(rho,4,P))]+[cache[c] for c in CODES[1:]],axis=1)
    corr=led.scale(led.row_h(coeff),pow(R*pow(rho,4,P)%P,-1,P))
    return led.add(pred,corr),led.report()


def certificates():
    assert all((not(set(SUB[v])&set(SUB[w])))==edge(v,w) for v,w in combinations(range(N),2))
    ranks=[]
    for d in range(1,17):
        rs,rb=coeff_matrix('scalar',d),coeff_matrix('block',d)
        assert rs==3*d and rb==(5*d+1)//2
        ranks.append((d,rs,rb))
    assert coeff_matrix('block',7*R)==(5*7*R+1)//2
    # Unique support witness for every ordered line pair at width f>=4.
    # Source query words 0..6; the matched destination spectators copy four
    # source values; the three destination active words are new (7,8,9).
    witnesses=0
    for l,k in product(range(7),repeat=2):
        x=list(range(M));y=[None]*M
        for i,j in zip(outside(M,LINES[l]),outside(M,LINES[k])):y[j]=x[i]
        for j,z in zip(LINES[k],range(7,10)):y[j]=z
        matched=[(i,j) for i,j in product(range(7),repeat=2)
                 if tuple(x[t] for t in outside(M,LINES[i]))==tuple(y[t] for t in outside(M,LINES[j]))]
        assert matched==[(l,k)];witnesses+=1
    # Predictor has full sign-edge rank even though degree three. Check all
    # 448 undirected edges of the seven-dimensional sign cube, exact field.
    values=[];syndromes=[]
    for q in range(1<<M):
        z=sg(q);s=0
        for j in range(M):
            if q>>j&1:s^=j+1
        v=[-sum(sg(a&b)*sg(q&sum(1<<j for j in LINES[a-1])) for a in range(1,8)) for b in range(R)]
        assert v==[z*(1-8*(b==s)) for b in range(R)]
        values.append(v);syndromes.append(s)
    edge_ranks=Counter()
    for q in range(1<<M):
        for j in range(M):
            if q>>j&1:continue
            diff=(np.array(values[q])-np.array(values[q^(1<<j)]))%P
            edge_ranks[int(np.count_nonzero(diff))]+=1
    assert edge_ranks=={8:448}
    return dict(block_ranks=ranks,pooled_shift_line_rank=5*7*R//2,unique_mixed_line_support_witnesses=witnesses,all_f_ge_4=True,
                sign_edge_ranks=dict(edge_ranks),subset_tree=prefix_tree())


def main():
    assert __debug__
    cert=certificates();results=[];f=1;n=1<<(A*f);rho=pow(SQRT2,f,P)
    for seed in (20261205,20261206):
        rng=np.random.default_rng(seed);x=rng.integers(0,P,size=(N,R,n),dtype=np.int64)
        oracle=reference_predictor(x,f)*pow(rho,A-D,P)%P;want=reference_h(x,range(A),f)
        y,oc=ordinary_predictor(x,f);assert np.array_equal(y,oracle)
        out,rc=repair(x,y,f);assert np.array_equal(out,want)
        row=dict(seed=seed,f=f,entries=x.size,direct_full_calls=N*R*A,direct_full_additions=x.size*A*f,
                 ordinary=dict(predictor=oc,repair=rc,total_calls=oc['child_calls']+rc['child_calls'],total_field_ops=oc['total']+rc['total']),paths={})
        for mode in ('scalar','block','pooled'):
            y,c=pooled_rows(x,f) if mode=='pooled' else routed(x,f,mode)
            norm=Ledger();y=norm.scale(y,pow(rho,A-D,P));assert np.array_equal(y,oracle)
            out,rc=repair(x,y,f);assert np.array_equal(out,want)
            ledgers=(c['charged'],c['free'],norm.report(),rc)
            row['paths'][mode]=dict(**c,normalization=norm.report(),repair=rc,
                pencil_calls=sum(c[k].get('child_calls',0) for k in ('charged','free')),
                total_calls=sum(t.get('child_calls',0) for t in ledgers),
                total_field_ops=sum(t['total'] for t in ledgers),exact=True)
        results.append(row)
    print(json.dumps(dict(schema=1,base=BASE,paper=PAPER,source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                          numpy=np.__version__,field=P,geometry=SUB,arity=A,labels=N,shifts=R,lines=LINES,
                          certificate=cert,results=results,scope='Full width-one synthetic predictor and repair; no elapsed times, proof or RSS measurements.'),sort_keys=True,indent=2))

if __name__=='__main__':main()
