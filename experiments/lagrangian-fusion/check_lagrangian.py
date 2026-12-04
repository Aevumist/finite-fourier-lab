#!/usr/bin/env python3
"""Joint Lagrangian free routing and charged/free rank bound; synthetic only."""
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import numpy as np

P = 2013265921
BASE = 'e9559f4e9416898c91a38e33c3960c27fc7472c3ddbb70a130de36833a7c8cd5'
PAPER = '3344da59991ed94f9ba711217b29c1d760badfa6'


def dot(a,b):return (a&b).bit_count()&1


def symplectic(D):
    b=[(1<<i)^(1<<(D-1)) for i in range(1,D-1)];pairs=[]
    while b:
        u=b[0];j=next(j for j in range(1,len(b)) if dot(u,b[j]));v=b[j]
        pairs.append((u,v));b=[w^(u if dot(w,v) else 0)^(v if dot(w,u) else 0)
                                for i,w in enumerate(b) if i not in (0,j)]
    assert all(dot(u,v)==int(i==j) for i,(u,_) in enumerate(pairs) for j,(_,v) in enumerate(pairs))
    assert all(not dot(u,v) for u,_ in pairs for v,_ in pairs)
    assert all(not dot(u,v) for _,u in pairs for _,v in pairs)
    return pairs


class Ledger:
    def __init__(self):self.c=Counter()
    def add(self,x,y):
        if x is None:return y.copy()
        self.c['add_sub']+=x.size;return (x+y)%P
    def sub(self,x,y):
        if x is None:self.c['neg']+=y.size;return -y%P
        self.c['add_sub']+=x.size;return (x-y)%P
    def scale(self,x,c):
        c%=P
        if c==1:return x
        if c==P-1:self.c['neg']+=x.size;return -x%P
        self.c['scalar_mul']+=x.size;return x*c%P
    def sign(self,x,s):
        self.c['neg']+=int(np.count_nonzero(s));y=x.copy();y[s]=-y[s]%P;return y
    def gather(self,x,idx):self.c['gather_entries']+=idx.size;return x[idx]
    def walsh(self,x,axis,f):
        y=x.copy();self.c['calls']+=1;self.c['copy_entries']+=x.size
        for b in range(axis*f,(axis+1)*f):
            z=y.reshape(-1,2,1<<b);a=z[:,0,:].copy();c=z[:,1,:].copy()
            z[:,0,:]=(a+c)%P;z[:,1,:]=(a-c)%P;self.c['add_sub']+=x.size
        return y
    def report(self):
        r={k:int(self.c[k]) for k in ('calls','add_sub','scalar_mul','neg','gather_entries','copy_entries')}
        r['field_ops']=r['add_sub']+r['scalar_mul']+r['neg'];return r


def xor_dot(mask,words):
    out=np.zeros_like(words[0])
    for i,x in enumerate(words):
        if mask>>i&1:out^=x
    return out


def expand_basis(basis,i):
    z=0
    for j,b in enumerate(basis):
        if i>>j&1:z^=b
    return z


class Route:
    def __init__(self,D,m,f,restriction=0):
        self.D,self.m,self.f=D,m,f;self.r=(D-2)//2;self.A=m+D-1;self.n=1<<(self.A*f)
        self.aux=tuple(range(m,self.A));self.sa=m
        self.aa=tuple(range(m+1,m+1+self.r));self.ba=tuple(range(m+1+self.r,self.A))
        self.mask=(1<<f)-1;self.addr=np.arange(self.n,dtype=np.int64)
        self.words=[(self.addr>>(f*j))&self.mask for j in range(self.A)]
        self.parity=np.array([i.bit_count()&1 for i in range(1<<f)],dtype=np.int8)
        pairs=symplectic(D);self.labels=tuple(sum(1<<i for i in c) for c in combinations(range(D),3))
        self.labels=tuple(v for v in self.labels if not (sum(dot(v,y)<<i for i,(_,y) in enumerate(pairs))&restriction))
        self.N=len(self.labels);self.params=[];self.bases=[];self.aux_dual_perms=[];z=(1<<D)-1
        for v in self.labels:
            av=sum(dot(v,y)<<i for i,(x,y) in enumerate(pairs));bv=sum(dot(v,x)<<i for i,(x,y) in enumerate(pairs));t=1^(v&1)
            self.params.append((t,av,bv))
            E=tuple(x^((bv>>i&1)*z) for i,(x,y) in enumerate(pairs));F=tuple(y^((av>>i&1)*z) for i,(x,y) in enumerate(pairs))
            basis=(v,1^((1^t)*z))+E+F
            mp={expand_basis(basis,i):i for i in range(1<<D)}
            assert len(mp)==1<<D and all(not dot(v,a) for a in basis[1:])
            dual=tuple(next(x for x in range(1<<D) if all(dot(x,y)==int(j==k) for k,y in enumerate(basis))) for j in range(D))
            assert dual[0]==v
            dc=tuple(mp[x] for x in dual[1:]);assert all(x&1==0 for x in dc)
            self.aux_dual_perms.append(self.index_map(self.aux,tuple(x>>1 for x in dc)));self.bases.append(basis)
        self.M=np.array([[(v>>i)&1 for i in range(D)] for v in self.labels],dtype=np.int64)
        self.B=(self.M@self.M.T-1)*pow(2,-1,P)%P
        self.edges=[[] for v in self.labels];self.incoming=[defaultdict(list) for v in self.labels]
        for i,v in enumerate(self.labels):
            t,a,b=self.params[i];assert self.B[i,i]==1
            for k,w in enumerate(self.labels):
                t2,a2,b2=self.params[k];g=1^t^t2^dot(a,b2)^dot(b,a2);assert g==dot(v,w)
                if i!=k and self.B[k,i]!=0:
                    assert not g;sign=1 if (v&w).bit_count()==0 else -1
                    self.edges[i].append((k,sign));self.incoming[k][b].append((i,sign))
        self.slopes=[tuple(sorted({self.params[k][2] for k,_ in e})) for e in self.edges]

    def index_map(self,axes,basis):
        ix=self.addr & ~sum(self.mask<<(self.f*a) for a in axes)
        for i,b in enumerate(basis):
            for j,a in enumerate(axes):
                if b>>j&1:ix^=self.words[axes[i]]<<(self.f*a)
        return ix

    def axes(self,j):return (j,)+self.aux

    def shear(self,b):
        ix=self.addr.copy()
        for i,a in enumerate(self.ba):
            if b>>i&1:ix^=self.words[self.sa]<<(self.f*a)
        return ix

    def middle_map(self,v,w,j):
        # Destination mixed coordinates (mu,eta,beta,E); source (lambda,nu,alpha,B).
        _,av,bv=self.params[v];_,aw,bw=self.params[w];da=av^aw;db=bv^bw
        mu=self.words[j];eta=self.words[self.sa];beta=[self.words[a] for a in self.aa];E=[self.words[a] for a in self.ba]
        lam=eta^xor_dot(av,beta);alpha=[e^(mu if db>>i&1 else 0) for i,e in enumerate(E)]
        nu=mu^xor_dot(aw,alpha);B=[b^(lam if db>>i&1 else 0) for i,b in enumerate(beta)]
        phase=self.parity[lam&xor_dot(da,alpha)]^self.parity[mu&xor_dot(da,beta)]
        ix=self.addr.copy()
        for a,x in zip((j,self.sa)+self.aa+self.ba,[lam,nu]+alpha+B):ix^=(self.words[a]^x)<<(self.f*a)
        return ix,phase.astype(bool)

    def free_pair(self,x,v,w,j,ld):
        assert dot(self.labels[v],self.labels[w])==0
        _,_,bv=self.params[v];_,_,bw=self.params[w];u=x
        for a in self.aa:u=ld.walsh(u,a,self.f)
        u=ld.walsh(ld.gather(u,self.shear(bw)),self.sa,self.f)
        ix,phase=self.middle_map(v,w,j);u=ld.sign(ld.gather(u,ix),phase)
        u=ld.gather(ld.walsh(u,self.sa,self.f),self.shear(bv))
        for a in self.aa:u=ld.walsh(u,a,self.f)
        return u

    def reference_pair(self,x,v,w,j):
        axes=self.axes(j);ix=self.index_map(axes,self.bases[v]);g=np.empty_like(x);g[ix]=x
        for a in axes:g=reference_axis(g,a,self.f)
        return g[self.index_map(axes,self.bases[w])]

    def charged(self,x,signs,ld):
        # B=M(I-J/9)M^T/2. D complete common kernels per query.
        total=[None]*self.N;half=pow(2,-1,P);third=pow(3,-1,P)
        for j,c in enumerate(signs):
            axes=self.axes(j);ch=[None]*self.D;maps=[self.index_map(axes,b) for b in self.bases]
            for v in range(self.N):
                g=np.empty_like(x[v]);g[maps[v]]=x[v];ld.c['gather_entries']+=self.n
                for i in np.flatnonzero(self.M[v]):ch[i]=ld.add(ch[i],g)
            for i in range(self.D):
                for a in axes:ch[i]=ld.walsh(ch[i],a,self.f)
            s=None
            for u in ch:s=ld.add(s,u)
            s=ld.scale(s,third)
            for v in range(self.N):
                y=None
                for i in np.flatnonzero(self.M[v]):y=ld.add(y,ch[i])
                g=ld.gather(ld.scale(ld.sub(y,s),half),maps[v])
                total[v]=ld.add(total[v],g) if c==1 else ld.sub(total[v],g)
        return np.stack(total)

    def free(self,x,signs,ld):
        # Each source slope once, independent of j. Each destination slope
        # aggregates all its incoming source and query contributions before FT.
        caches=[];shears={b:self.shear(b) for _,_,b in self.params}
        for v in range(self.N):
            u=x[v]
            for a in self.aa:u=ld.walsh(u,a,self.f)
            caches.append({b:ld.walsh(ld.gather(u,shears[b]),self.sa,self.f) for b in self.slopes[v]})
        outputs=[]
        for w in range(self.N):
            _,_,bw=self.params[w];dest=None
            for bv,edges in sorted(self.incoming[w].items()):
                acc=None
                for v,sign in edges:
                    for j,c in enumerate(signs):
                        ix,phase=self.middle_map(v,w,j);u=ld.gather(caches[v][bw],ix)
                        acc=ld.add(acc,ld.sign(u,phase^(sign*c==-1)))
                dest=ld.add(dest,ld.gather(ld.walsh(acc,self.sa,self.f),shears[bv]))
            for a in self.aa:dest=ld.walsh(dest,a,self.f)
            outputs.append(ld.scale(dest,pow(2,-1,P)))
        return np.stack(outputs)

    def fused_map(self,v,w,j,I):
        # The destination's low A coordinates are now physical K, not beta.
        _,av,bv=self.params[v];_,aw,bw=self.params[w];da=av^aw;db=bv^bw
        mu=self.words[j];eta=self.words[self.sa]
        beta=[self.words[a] for a in self.aa];E=[self.words[a] for a in self.ba]
        lam=eta^xor_dot(av&~I,beta)
        alpha=[e^(mu if db>>i&1 else 0) for i,e in enumerate(E)]
        kappa=[b^(mu if da>>i&1 else 0) for i,b in enumerate(beta)]
        nu=mu^xor_dot(aw,alpha)^xor_dot(bw&I,kappa)
        B=[kappa[i] if I>>i&1 else b^(lam if db>>i&1 else 0) for i,b in enumerate(beta)]
        phase=self.parity[lam&(xor_dot(da,alpha)^xor_dot(db&I,kappa))]^self.parity[mu&xor_dot(da&~I,beta)]
        ix=self.addr.copy()
        for a,x in zip((j,self.sa)+self.aa+self.ba,[lam,nu]+alpha+B):ix^=(self.words[a]^x)<<(self.f*a)
        return ix,phase.astype(bool)

    def fused_shear(self,bv,av,I):
        ix=self.shear(bv)
        for i,a in enumerate(self.aa):
            if (av&I)>>i&1:ix^=self.words[self.sa]<<(self.f*a)
        return ix

    def free_fused(self,x,signs,I,ld):
        # H_B on I synthesizes all slope variants inside a coarse source group.
        # Its inverse is not executed: it cancels H_A on I at the destination.
        caches=[];src_count=dst_count=0
        for v in range(self.N):
            u=x[v]
            for a in self.aa:u=ld.walsh(u,a,self.f)
            for i,a in enumerate(self.ba):
                if I>>i&1:u=ld.walsh(u,a,self.f)
            groups=sorted({b&~I for b in self.slopes[v]});src_count+=len(groups)
            caches.append({b:ld.walsh(ld.gather(u,self.shear(b)),self.sa,self.f) for b in groups})
        outputs=[]
        for w in range(self.N):
            _,_,bw=self.params[w];dest=None;groups=defaultdict(list)
            for bv,edges in self.incoming[w].items():
                for v,sign in edges:groups[bv,self.params[v][1]&I].append((v,sign))
            dst_count+=len(groups)
            for (bv,av),edges in sorted(groups.items()):
                acc=None
                for v,sign in edges:
                    for j,c in enumerate(signs):
                        ix,phase=self.fused_map(v,w,j,I);u=ld.gather(caches[v][bw&~I],ix)
                        acc=ld.add(acc,ld.sign(u,phase^(sign*c==-1)))
                dest=ld.add(dest,ld.gather(ld.walsh(acc,self.sa,self.f),self.fused_shear(bv,av,I)))
            for i,a in enumerate(self.aa):
                if not (I>>i&1):dest=ld.walsh(dest,a,self.f)
            outputs.append(ld.scale(dest,pow(2,-1,P)))
        assert ld.c['calls']==2*self.r*self.N+src_count+dst_count
        return np.stack(outputs),src_count,dst_count

    def full(self,x,signs,I=0):
        ch=Ledger();fr=Ledger();end=Ledger();a=self.charged(x,signs,ch)
        if I:b,src,dst=self.free_fused(x,signs,I,fr)
        else:
            b=self.free(x,signs,fr);src=sum(map(len,self.slopes));dst=sum(map(len,self.incoming))
        y=np.stack([end.gather(end.add(a[i],b[i]),self.aux_dual_perms[i]) for i in range(self.N)])
        assert fr.c['calls']==self.N*2*self.r+src+dst and ch.c['calls']==len(signs)*self.D**2
        return y,dict(charged=ch.report(),free=fr.report(),combine_and_dual=end.report(),
                      source_slopes=src,destination_slopes=dst)


def reference_axis(x,a,f):
    y=x.copy();ind=np.arange(y.shape[-1])
    for b in range(a*f,(a+1)*f):
        lo=ind[(ind&(1<<b))==0];hi=lo|(1<<b);z=y[...,lo].copy();w=y[...,hi].copy()
        y[...,lo]=(z+w)%P;y[...,hi]=(z-w)%P
    return y


def direct_pencil(x,D,m,f,signs):
    y=None
    for j,c in enumerate(signs):
        z=reference_axis(x,j,f)
        if y is None:y=z if c==1 else -z%P
        else:y=(y+z)%P if c==1 else (y-z)%P
    for a in range(m,m+D-1):y=reference_axis(y,a,f)
    return y


def rank(a):
    a=np.array(a,dtype=np.int64,copy=True)%P;r=0
    for k in range(a.shape[1]):
        p=np.flatnonzero(a[r:,k])
        if not p.size:continue
        i=r+int(p[0]);a[[r,i]]=a[[i,r]];a[r,k:]=a[r,k:]*pow(int(a[r,k]),-1,P)%P
        a[r+1:,k:]=(a[r+1:,k:]-a[r+1:,k:k+1]*a[r,k:])%P;r+=1
        if r==a.shape[0]:break
    return r


def signed_classes_bound(B,params,h):
    coarse=defaultdict(list)
    for i,(t,a,b) in enumerate(params):coarse[b>>h].append(i)
    sums=[];lower=Fraction(0);degrees=[]
    for g in coarse.values():
        R=rank(B[g,:]);sums.append(R);q=Fraction(0)
        s={i:(params[i][2],params[i][0]^dot(params[i][1],params[i][2])) for i in g}
        for i in g:
            edges=[j for j in g if i!=j and B[i,j]!=0];assert all(s[j]!=s[i] for j in edges)
            l=len({params[j][2] for j in range(len(B)) if j!=i and B[i,j]!=0})
            d=len({s[j] for j in edges});assert d<=min(2*l,(1<<(h+1))-1)
            q+=Fraction(1,1+d);degrees.append((d,l))
        assert q<=R;lower+=q
    return sum(sums),lower,degrees


def proof_screen():
    small=0
    for m in range(1,28):
        for h in range(3):
            for l in range((1<<h)+1):
                c=2*l+Fraction(2*m*(h+1),1+min(2*l,(1<<(h+1))-1))
                assert c>=m+1 and (m==1 or c>m+1);small+=1
        assert 32*m>(m+2)**2
    screen=[]
    for D in range(2,28,2):
        r=(D-2)//2
        for m in range(2,29-D):
            value,h,l=min((2*l+Fraction(2*m*(h+1),1+min(2*l,(1<<(h+1))-1)),h,l)
                          for h in range(r+1) for l in range((1<<h)+1))
            assert value>m+1
            screen.append(dict(D=D,m=m,arity=m+D-1,one_stage_floor=str(Fraction(D-2)+value),minimum_h=h,minimum_l=l))
    return dict(small_h_cases=small,amgm_cases=27,native_scale_cases=len(screen),minimum_excess=str(min(Fraction(x['one_stage_floor'])-x['arity'] for x in screen)))


def rank_checks():
    rng=np.random.default_rng(20261204);out=[]
    for D in (4,6,8,10,12):
        # The rank certificate needs only the label coordinates, not a large route.
        pairs=symplectic(D);labels=tuple(sum(1<<i for i in c) for c in combinations(range(D),3));n=len(labels)
        params=[(1^(v&1),sum(dot(v,y)<<i for i,(x,y) in enumerate(pairs)),sum(dot(v,x)<<i for i,(x,y) in enumerate(pairs))) for v in labels]
        M=np.array([[(v>>i)&1 for i in range(D)] for v in labels],dtype=np.int64);inter=M@M.T;free=(inter%2==0);np.fill_diagonal(free,False)
        for typ in ('incidence','directed_random','sparse_random'):
            if typ=='incidence':B=(inter-1)*pow(2,-1,P)%P
            else:
                B=rng.integers(1,P,size=(n,n),dtype=np.int64)*free
                if typ=='sparse_random':B*=rng.integers(0,3,size=(n,n),dtype=np.int64)==0
                np.fill_diagonal(B,1)
            assert not np.any(B[~free&~np.eye(n,dtype=bool)])
            for side,Z in (('row',B),('column',B.T)):
                for h in range(D//2):
                    R,L,degs=signed_classes_bound(Z,params,h)
                    lbound=sum((Fraction(1,1+min(2*l,(1<<(h+1))-1)) for d,l in degs),Fraction(0))
                    assert lbound<=L<=R
                    out.append(dict(D=D,N=n,kind=typ,side=side,h=h,rank_sum=R,signed_bound=str(L),slope_bound=str(lbound)))
    return out


def asymmetric_rank_checks():
    rng=np.random.default_rng(20261205);checks=0
    for D in (6,8):
        t=Route(D,1,1);inter=t.M@t.M.T;allow=inter%2==0;np.fill_diagonal(allow,False)
        for B in (t.B, (rng.integers(1,P,size=(t.N,t.N),dtype=np.int64)*allow+np.eye(t.N,dtype=np.int64))%P,
                  (rng.integers(1,P,size=(t.N,t.N),dtype=np.int64)*allow*(rng.integers(0,3,size=(t.N,t.N))==0)+np.eye(t.N,dtype=np.int64))%P):
            for I in range(1,1<<t.r):
                h=I.bit_count();J=((1<<t.r)-1)^I
                def compress(x,mask):return sum(((x>>i)&1)<<j for j,i in enumerate(i for i in range(t.r) if mask>>i&1))
                src=[b|(compress(a,I)<<t.r) for _,a,b in t.params]
                dst=[compress(b,J) for _,a,b in t.params]
                signed=[(src[i],a_s^dot(a,b)) for i,(a_s,a,b) in enumerate(t.params)]
                for side,Z,classes,opposite,dim in (('source',B.T,src,dst,t.r+h),('destination',B,dst,src,t.r-h)):
                    for u in range(dim+1):
                        groups=defaultdict(list)
                        for i,c in enumerate(classes):groups[c>>u].append(i)
                        for g in groups.values():
                            lower=Fraction(0)
                            for i in g:
                                es=[j for j in g if i!=j and Z[i,j]!=0]
                                assert all(signed[i]!=signed[j] for j in es)
                                degree=len({signed[j] for j in es})
                                l=len({opposite[j] for j in range(t.N) if i!=j and Z[i,j]!=0})
                                upper=min((1<<(2*h+1))*l,(1<<(u+1))-1) if side=='source' else min(2*l,(1<<(u+2*h+1))-1)
                                assert degree<=upper;lower+=Fraction(1,1+degree)
                            assert lower<=rank(Z[g,:]);checks+=1
    return checks


def asymmetric_bound():
    # Allow a different coarsening dimension on each side. Give basis
    # incompatibility changes and repair for free. For l>m+1 the endpoint
    # cost alone exceeds the target residual budget m+1.
    screen=[]
    for D in range(4,28,2):
        r=(D-2)//2
        for m in range(2,29-D):
            for h in range(1,r+1):
                src=min((l+Fraction(m*(u+1),1+min((1<<(2*h+1))*l,(1<<(u+1))-1)),u,l)
                        for u in range(r+h+1) for l in range(min(1<<(r-h),m+1)+1))
                dst=min((l+Fraction(m*(v+1),1+min(2*l,(1<<(v+2*h+1))-1)),v,l)
                        for v in range(r-h+1) for l in range(min(1<<(r+h),m+1)+1))
                bound=src[0]+dst[0]
                assert 3*bound>m+1
                screen.append(dict(D=D,m=m,h=h,stage_floor=str(bound),source=(str(src[0]),src[1],src[2]),
                                   destination=(str(dst[0]),dst[1],dst[2]),
                                   one_stage_not_excluded=bound<m+1,two_stage_not_excluded=2*bound<m+1))
    worst=min(screen,key=lambda x:3*Fraction(x['stage_floor'])-(x['m']+1))
    return dict(cases=len(screen),one_stage_not_excluded=sum(x['one_stage_not_excluded'] for x in screen),
                two_stage_not_excluded=sum(x['two_stage_not_excluded'] for x in screen),
                three_stage_not_excluded=0,minimum_three_stage_excess=str(3*Fraction(worst['stage_floor'])-(worst['m']+1)),
                minimum_excess_profile=worst,rank_restrictions_checked=asymmetric_rank_checks())


def fused_runs():
    out=[]
    # Dense control and three deliberately restricted label sets. The latter
    # make some fused A coordinates constant across labels, reducing slope
    # multiplicity without treating independently varying input rows as equal.
    for D,m,f,I,restriction,seed in ((6,3,1,1,0,20261204),(6,3,2,1,1,20261204),
                                     (8,3,1,3,3,20261204),(8,3,1,7,7,20261205),
                                     (6,3,2,1,1,20261205)):
        t=Route(D,m,f,restriction);rng=np.random.default_rng(seed);x=rng.integers(0,P,size=(t.N,t.n),dtype=np.int64)
        signs=tuple(1 if (j+seed)%3 else -1 for j in range(m));want=direct_pencil(x,D,m,f,signs)
        results=[]
        for mask in (0,I):
            y,c=t.full(x,signs,mask);assert np.array_equal(y,want)
            total={k:sum(c[p][k] for p in ('charged','free','combine_and_dual')) for k in c['charged']}
            results.append(dict(I=mask,counts=c,total=total))
        ref=t.N*(m+D-1)
        out.append(dict(D=D,m=m,f=f,N=t.N,entries=t.N*t.n,restriction=restriction,seed=seed,
                        rank_B=rank(t.B),exact=True,reference_calls=ref,
                        reference_field_ops=ref*t.n*f+(m-1+int(signs[0]==-1))*t.N*t.n,
                        routes=results))
    return out


def main():
    if not __debug__:raise RuntimeError('assertions must remain enabled')
    t=Route(4,1,1);basis=0
    for v in range(t.N):
        for w,_ in t.edges[v]:
            for k in range(t.n):
                x=np.zeros(t.n,dtype=np.int64);x[k]=1
                assert np.array_equal(t.free_pair(x,v,w,0,Ledger()),t.reference_pair(x,v,w,0));basis+=1
    rng=np.random.default_rng(20261204);primitives=[]
    for D,m,f in ((6,2,1),(6,2,2),(4,2,3),(4,1,4)):
        t=Route(D,m,f);x=rng.integers(0,P,size=t.n,dtype=np.int64);cases=0
        for v in range(min(4,t.N)):
            for w,_ in t.edges[v][:3]:
                for j in range(m):
                    assert np.array_equal(t.free_pair(x,v,w,j,Ledger()),t.reference_pair(x,v,w,j));cases+=1
        primitives.append(dict(D=D,m=m,f=f,n=t.n,cases=cases))
    runs=[]
    for D,m,f,seed in ((6,3,1,20261204),(6,3,2,20261204),(8,3,1,20261204),(6,7,1,20261204),(6,3,1,20261205)):
        t=Route(D,m,f);rng=np.random.default_rng(seed);x=rng.integers(0,P,size=(t.N,t.n),dtype=np.int64)
        before=hashlib.sha256(x.astype('<u4').tobytes()).hexdigest();signs=tuple(1 if (j+seed)%3 else -1 for j in range(m))
        y,counts=t.full(x,signs);assert np.array_equal(y,direct_pencil(x,D,m,f,signs))
        assert before==hashlib.sha256(x.astype('<u4').tobytes()).hexdigest()
        ref_calls=t.N*(m+D-1);ref_ops=ref_calls*t.n*f+(m-1+int(signs[0]==-1))*t.N*t.n
        total={k:sum(counts[p][k] for p in ('charged','free','combine_and_dual')) for k in counts['charged']}
        runs.append(dict(D=D,m=m,f=f,seed=seed,N=t.N,arity=t.A,entries=t.N*t.n,signs=signs,
                         exact=True,counts=counts,total=total,reference_calls=ref_calls,reference_field_ops=ref_ops))
    report=dict(schema=1,base=BASE,paper=PAPER,field=P,basis_cases=basis,free_primitives=primitives,
                full_pencils=runs,fused_pencils=fused_runs(),rank_certificates=rank_checks(),bound=proof_screen(),
                asymmetric_bound=asymmetric_bound(),
                script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                scope='Exact synthetic pencil arithmetic and restricted joint-cost bound; no timing, saving recursion, cyclic NTT, or proof claim.')
    print(json.dumps(report,sort_keys=True,indent=2))


if __name__=='__main__':main()
