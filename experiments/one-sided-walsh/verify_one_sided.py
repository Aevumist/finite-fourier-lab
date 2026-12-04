#!/usr/bin/env python3
"""Exact one-sided Walsh routing and half-volume eigenbasis experiments.
Public synthetic BabyBear inputs; no timings or proving claims.
"""
from collections import Counter, defaultdict
from itertools import product
import argparse, hashlib, json
from pathlib import Path
import numpy as np

P=2013265921
BASE='060c682299b614b30ed3e3b670b558b2bd83ca7da21db64e9d598fb885084983'
PAPER='3344da59991ed94f9ba711217b29c1d760badfa6'
ROOT8=pow(31,(P-1)//8,P)
SQRT2=(ROOT8+pow(ROOT8,-1,P))%P
INV2=pow(2,-1,P)
LABELS=[v for v in range(64) if v.bit_count()&1]
E=[v for v in range(64) if not v.bit_count()&1 and not v&1]
A,D,M=8,6,3

def need(ok,msg):
    if not ok:raise RuntimeError(msg)

def dot(x,y):return (x&y).bit_count()&1

def sign(x):return 1-2*(x.bit_count()&1)

def span(basis):
    out=[0]
    for v in basis:out += [x^v for x in out]
    return out

def extend(basis,space,dim):
    b=list(basis);s=set(span(b))
    need(len(s)==1<<len(b),'dependent basis')
    for v in space:
        if len(b)==dim:break
        if v not in s:b.append(v);s|={x^v for x in s}
    need(len(b)==dim,'basis extension')
    return tuple(b)

def dual(basis,space):
    return tuple(next(x for x in space if all(dot(x,v)==int(j==i) for j,v in enumerate(basis))) for i in range(len(basis)))

def isometry(v,c,t):
    odd=v.bit_count()&1;s=(v&1)^odd;x=v^odd^(63 if s else 0)
    return x^((1^c) if odd else 0)^(63 if s^(t if odd else 0)^dot(c,x) else 0)

def geometry():
    rect=[]
    for c in E:
        for t in (0,1):
            src=tuple(isometry(1^a,c,t) for a in span((6,12)))
            dst=tuple(isometry(62^a,c,t) for a in span((48,30)))
            h=tuple(isometry(a,c,t) for a in (48,30,62))
            k=tuple(isometry(a,c,t) for a in (6,12,1))
            need(all(dot(v,w)==0 for v in src for w in dst),'free edge')
            need(all(dot(v,w)==0 for v in h for w in k),'orthogonal split')
            for u,v,d in (h,k):need(dot(u,v)==dot(d,d)==1 and dot(u,u)==dot(v,v)==dot(u,d)==dot(v,d)==0,'plane line')
            rect.append((src,dst,h,k))
    edges=[(v,w) for src,dst,_,_ in rect for v in src for w in dst]
    need(len(edges)==len(set(edges))==512 and set(edges)=={(v,w) for v in LABELS for w in LABELS if dot(v,w)==0},'partition')
    for v in LABELS:
        for side,end in ((0,2),(1,3)):
            types=[x[end] for x in rect if v in x[side]]
            need(len(types)==4 and len({x[:2] for x in types})==1 and all(not dot(v,u) for x in types for u in x),'plane sharing')
    return rect

def index_map(columns,f):
    """Columnwise binary linear map on f-bit coordinate blocks."""
    d=len(columns);n=1<<(d*f);addr=np.arange(n,dtype=np.int64);out=np.zeros(n,dtype=np.int64);mask=(1<<f)-1
    for j,c in enumerate(columns):
        x=(addr>>(j*f))&mask
        for i in range(d):
            if c>>i&1:out^=x<<(i*f)
    need(len(np.unique(out))==n,'permutation')
    return out

def bit_swap_axes(order,f):
    return index_map(tuple(1<<j for j in order),f)

def walsh_raw(a,bit,f):
    a=a.copy()
    for b in range(bit,bit+f):
        v=a.reshape(-1,2,1<<b);l,r=v[:,0,:].copy(),v[:,1,:].copy();v[:,0,:]=(l+r)%P;v[:,1,:]=(l-r)%P
    return a

def direct(a):return walsh_raw(a,0,a.shape[-1].bit_length()-1)

def digest(a):return hashlib.sha256(a.astype('<u4').tobytes()).hexdigest()

class Ledger:
    def __init__(self):self.phase='setup';self.led=defaultdict(Counter)
    def tick(self,**kw):self.led[self.phase].update(kw)
    def add(self,a,b):self.tick(additions=a.size);return (a+b)%P
    def sub(self,a,b):self.tick(additions=a.size);return (a-b)%P
    def neg(self,a):self.tick(negations=a.size);return (-a)%P
    def scale(self,a,c):
        if isinstance(c,int) and c==1:return a
        self.tick(multiplications=a.size);return a*c%P
    def walsh(self,a,bit,f,n):
        need(a.size%n==0,'whole work row');self.tick(child_calls=a.size//n,additions=a.size*f,axis_fibers=a.size//(1<<f))
        return walsh_raw(a,bit,f)
    def move(self,a):self.tick(permuted_entries=a.size);return a
    def zero(self,shape):a=np.zeros(shape,dtype=np.int64);self.tick(zero_filled_entries=a.size);return a
    def total(self):
        c=Counter()
        for name,v in self.led.items():
            if name!='setup':c.update(v)
        return dict(c)
    def report(self):
        t=self.total();return {'stages':{k:dict(v) for k,v in self.led.items() if k!='setup'},'total':t,'field_operations':sum(t.get(k,0) for k in ('additions','multiplications','negations'))}

class Route(Ledger):
    def __init__(self,f,mode='plain'):
        super().__init__();self.mode=mode;self.joint=mode!='plain';self.f=f;self.w=1<<f;self.n=1<<(A*f);self.rect=geometry()
        self.label_order=[]
        for i in range(32):
            x=span((6,12,48,30))[i&15];q=((i&1)*((i>>1)&1))^(((i>>2)&1)*((i>>3)&1));self.label_order.append(1^x^(63 if (i>>4)^q else 0))
        need(set(self.label_order)==set(LABELS),'label order')
        self.idx={v:i for i,v in enumerate(self.label_order)}
        if mode in ('complement','complement_pair'):
            self.free=[((v,),(v^63,),h,k) for src,dst,h,k in self.rect for v in src if v^63 in dst]
            need(len(self.free)==32 and all(h[2]==src[0]^63 and k[2]==src[0] for src,_,h,k in self.free),'complement cover')
        elif mode=='identity':self.free=[]
        else:self.free=self.rect
        def B(w,v):
            if mode in ('complement','complement_pair'):return int(v==w)+int(v^w==63)
            if mode=='identity':return int(v==w)
            return (int(v==w)-int(v^w==63)+(INV2 if not dot(v,w) else 0))%P
        self.kernel=[B(v,self.label_order[0]) for v in self.label_order]
        need(all(B(v,w)==self.kernel[i^j] for i,v in enumerate(self.label_order) for j,w in enumerate(self.label_order)),'XOR mixing')
        self.eigen={k:sum(x*sign(k&i) for i,x in enumerate(self.kernel))%P for k in range(32)}
        self.eigen={k:v for k,v in self.eigen.items() if v};need(sorted(self.eigen.values())==({'complement':[2]*16,'complement_pair':[2]*16,'identity':[1]*32}.get(mode,[4]*6+[8])),'charged spectrum')
        self.wanted=[set() for _ in range(6)];self.wanted[5]=set(self.eigen)
        for k in range(4,-1,-1):self.wanted[k]={j for i in self.wanted[k+1] for j in (i&~(1<<k),i|(1<<k))}
        self.bases={};self.maps={};self.partial={}
        for v in LABELS:
            b=extend((v,),[a for a in range(1,64) if not dot(v,a)],6);d=dual(b,range(64));self.bases[v]=(b,d)
            need(b[0]==d[0]==v,'same distinguished direction')
            for j in range(3):
                spectator=[i for i in range(3) if i!=j]
                for side,bb in enumerate((b,d)):
                    cols=[0]*A;cols[j]=bb[0]
                    for k in range(5):cols[3+k]=bb[k+1]
                    for k,s in enumerate(spectator):cols[s]=1<<(D+k)
                    self.maps[v,j,side]=index_map(cols,f)
        for src,dst,h,k in self.rect:
            for side,labels,b in ((0,src,h),(1,dst,k)):
                for v in labels:
                    for u in (b[:2],b[2:]):
                        key=(v,side,u)
                        if key in self.partial:continue
                        aux=self.bases[v][side][1:];space=span(aux)
                        c=extend(u,[x for x in space if all(not dot(x,y) for y in u)],5)[len(u):]
                        ud=dual(u,span(u));coords={x:i for i,x in enumerate(space)}
                        mi=index_map(tuple(coords[x] for x in u+c),f);mo=index_map(tuple(coords[x] for x in ud+c),f)
                        self.partial[key]=(mi,mo)
        # Global coordinates e,z,A1,A2,B1,B2,spectators. Every source plane
        # is a shear of B0 into z; every destination plane a shear of A0.
        self.global_map=index_map((1,63,6,12,48,30,64,128),f)
        self.groups=[];self.alignments={};mask=self.w-1
        addr=np.arange(self.n,dtype=np.int64);ss=addr&mask;tt=(addr>>f)&mask
        for side in (0,1):
            fixed=(2,3) if side==0 else (0,1);vary=tuple(i for i in range(5) if i not in fixed)
            fixedmask=sum(1<<i for i in fixed);part=[]
            for cc in range(4):
                fixedindex=sum(((cc>>j)&1)<<b for j,b in enumerate(fixed));indices=[fixedindex|sum(((i>>j)&1)<<b for j,b in enumerate(vary)) for i in range(8)]
                mapping={k:(sum(((k>>b)&1)<<j for j,b in enumerate(vary)),sign(k&fixedmask&fixedindex)) for k in self.eigen}
                needed=[set() for _ in range(4)];needed[3]={q for q,_ in mapping.values()};need(len(needed[3])==({'complement':4,'complement_pair':4,'identity':8}.get(mode,5)),'class channels')
                for k in range(2,-1,-1):needed[k]={j for i in needed[k+1] for j in (i&~(1<<k),i|(1<<k))}
                need(needed[0]==set(range(8)),'class input coverage')
                # The group classification must agree with actual shared planes.
                b0=(48,30) if side==0 else (6,12);plane=(b0[0]^(63 if cc&2 else 0),b0[1]^(63 if cc&1 else 0))
                for i in indices:
                    v=self.label_order[i];actual=next(rec[2+side][:2] for rec in self.rect if v in rec[side]);need(actual==plane,'class plane')
                part.append((indices,mapping,needed))
                # H_t conjugates the plane shear to a sign and a translation.
                j=4 if side==0 else 2;b1=(addr>>(j*f))&mask;b2=(addr>>((j+1)*f))&mask
                diff=ss^tt;c1=cc&1;c2=(cc>>1)&1;per=addr^((diff*c1)<<(j*f))^((diff*c2)<<((j+1)*f))
                neg=np.array([bool(int(x).bit_count()&1) for x in diff&((b2*c1)^(b1*c2))]);need(np.array_equal(per[per],addr) and np.array_equal(neg[per],neg),'self-transpose alignment')
                self.alignments[side,cc]=(per,neg)
            self.groups.append(part)
        self.pair_maps={}
        if mode=='complement_pair':
            for src,dst,h,k in self.free:
                v=src[0];w=dst[0]
                if v>w:continue
                need(not dot(v,w) and dot(v,v)==dot(w,w)==1,'orthonormal residual')
                need(all(not dot(x,y) for x in (v,w) for y in h[:2]+k[:2]),'residual complement')
                self.pair_maps[v,w]=index_map((v,w)+k[:2]+h[:2]+(64,128),f)
            need(len(self.pair_maps)==16,'residual pairs')
        self.middle_perm=(addr&~((1<<(2*f))-1))|(ss<<f)|tt
        self.middle_neg=np.array([bool(int(x).bit_count()&1) for x in ss&tt])
        need(all(not dot(a,b) for rec in self.rect for other in self.rect for a in rec[2][:2] for b in other[3][:2]),'all endpoint planes orthogonal')
    def global_in(self,x):return self.move(x[...,self.global_map])
    def global_out(self,x):
        out=np.empty_like(x);out[...,self.global_map]=x;return self.move(out)
    def signed_gather(self,x,perm,neg):
        y=self.move(x[...,perm]);y[...,neg]=(-y[...,neg])%P;self.tick(negations=y[...,neg].size);return y
    def align(self,x,side,cc):return self.signed_gather(x,*self.alignments[side,cc])
    def group_forward(self,x,needed):
        work=dict(enumerate(x))
        for k in range(3):
            bit=1<<k;work={i:(self.sub if i&bit else self.add)(work[i&~bit],work[i|bit]) for i in sorted(needed[k+1])}
        return work
    def group_transpose(self,work,needed):
        for k in range(2,-1,-1):
            bit=1<<k;new={}
            for i in sorted(needed[k]):
                a,b=work.get(i&~bit),work.get(i|bit)
                if a is None:new[i]=self.neg(b) if i&bit else b
                elif b is None:new[i]=a
                else:new[i]=(self.sub if i&bit else self.add)(a,b)
            work=new
        return work
    def joint_charged(self,planes,dest):
        # H_D = D0^T M S0, S0=H_B H_t, D0=H_A H_t.
        # Source H_Bv and destination H_Aw are already paid by free routes.
        # Within a plane class the five restricted Walsh characters are enough.
        self.phase='joint_charged'
        for j in range(1,4):
            lanes=[b for b in range(1,4) if b!=j];srcs=[b-1 for b in lanes];dests=[(b^j)-1 for b in lanes];freq={}
            for cc,(indices,mapping,needed) in enumerate(self.groups[0]):
                common=[self.global_in(self.gather(planes[self.label_order[i]][srcs],self.label_order[i],j-1)) for i in indices]
                work=self.group_forward(common,needed)
                work={q:self.align(self.walsh(z,self.f,self.f,self.n),0,cc) for q,z in work.items()}
                for k,(q,sgn) in mapping.items():
                    v=work[q]
                    if k not in freq:freq[k]=self.neg(v) if sgn<0 else v
                    else:freq[k]=(self.sub if sgn<0 else self.add)(freq[k],v)
            for k,z in freq.items():freq[k]=self.scale(self.signed_gather(z,self.middle_perm,self.middle_neg),(-self.eigen[k]*pow(32,-1,P))%P)
            for cc,(indices,mapping,needed) in enumerate(self.groups[1]):
                work={}
                for k,(q,sgn) in mapping.items():
                    v=freq[k]
                    if q not in work:work[q]=self.neg(v) if sgn<0 else v
                    else:work[q]=(self.sub if sgn<0 else self.add)(work[q],v)
                work={q:self.walsh(self.align(z,1,cc),self.f,self.f,self.n) for q,z in work.items()}
                output=self.group_transpose(work,needed)
                for i,ix in enumerate(indices):
                    v=self.label_order[ix];dest[ix,dests]=self.add(dest[ix,dests],self.scatter(self.global_out(output[i]),v,j-1))
    def pair_charged(self,planes,dest):
        # B=I+Pc is a direct sum of 16 rank-one pair matrices. The source
        # and destination planes coincide within each pair; no global label
        # Walsh is needed. Apply only the two-dimensional residual Fourier.
        self.phase='joint_charged'
        for j in range(1,4):
            lanes=[b for b in range(1,4) if b!=j];srcs=[b-1 for b in lanes];dests=[(b^j)-1 for b in lanes]
            for (v,w),perm in self.pair_maps.items():
                common=self.add(self.gather(planes[v][srcs],v,j-1),self.gather(planes[w][srcs],w,j-1))
                z=self.move(common[...,perm]);z=self.walsh(z,0,self.f,self.n);z=self.walsh(z,self.f,self.f,self.n)
                common=np.empty_like(z);common[...,perm]=z;self.tick(permuted_entries=z.size)
                for a in (v,w):
                    i=self.idx[a];dest[i,dests]=self.sub(dest[i,dests],self.scatter(common,a,j-1))
    def local(self,x,v,side,u):
        mi,mo=self.partial[v,side,u];s=1<<(3*self.f)
        shape=x.shape;z=self.move(x.reshape(-1,len(mi),s)[:,mi,:]).reshape(shape)
        for j in range(len(u)):z=self.walsh(z,(3+j)*self.f,self.f,self.n)
        out=np.empty_like(x);out.reshape(-1,len(mi),s)[:,mo,:]=z.reshape(-1,len(mi),s);self.tick(permuted_entries=x.size)
        return out
    def gather(self,x,v,j):
        out=np.empty_like(x);out[...,self.maps[v,j,0]]=x;return self.move(out)
    def scatter(self,x,v,j):return self.move(x[...,self.maps[v,j,1]])
    def forward_pruned(self,x):
        work=dict(enumerate(x))
        for k in range(5):
            bit=1<<k;work={i:(self.sub if i&bit else self.add)(work[i&~bit],work[i|bit]) for i in sorted(self.wanted[k+1])}
        return work
    def transpose_pruned(self,work):
        for k in range(4,-1,-1):
            bit=1<<k;new={}
            for i in sorted(self.wanted[k]):
                a,b=work.get(i&~bit),work.get(i|bit)
                if a is None:new[i]=self.neg(b) if i&bit else b
                elif b is None:new[i]=a
                else:new[i]=(self.sub if i&bit else self.add)(a,b)
            work=new
        return work
    def cross(self,x):
        # x: 32 labels, 3 nonzero row-frequency modes, n entries.
        # Output c_a=-sum_{b!=a} Q'_(a xor b) x_b, Q' unnormalized.
        out=self.zero(x.shape)
        self.phase='free_source';planes={}
        for src,_,h,_ in self.rect:
            for v in src:
                if v not in planes:planes[v]=self.local(x[self.idx[v]],v,0,h[:2])
        dest=self.zero(x.shape)
        if self.mode=='complement_pair':self.pair_charged(planes,dest)
        elif self.joint:self.joint_charged(planes,dest)
        else:
            for j in range(1,4):
                self.phase='charged';lanes=[b for b in range(1,4) if b!=j];dests=[(b^j)-1 for b in lanes];srcs=[b-1 for b in lanes]
                common=[self.gather(x[i,srcs],v,j-1) for i,v in enumerate(self.label_order)]
                work=self.forward_pruned(common)
                for k in sorted(work):
                    z=work[k]
                    for i in range(D):z=self.walsh(z,i*self.f,self.f,self.n)
                    work[k]=self.scale(z,(-self.eigen[k]*pow(32,-1,P))%P)
                w=self.transpose_pruned(work)
                for i,v in enumerate(self.label_order):out[i,dests]=self.add(out[i,dests],self.scatter(w[i],v,j-1))
        for src,dst,h,k in self.free:
            self.phase='free_source';s={v:self.local(planes[v],v,0,h[2:]) for v in src}
            self.phase='free_middle';inter={v:self.zero((3,self.n)) for v in dst}
            for j in range(1,4):
                lanes=[b for b in range(1,4) if b!=j];srcs=[b-1 for b in lanes];dests=[(b^j)-1 for b in lanes]
                common={v:self.gather(z[srcs],v,j-1) for v,z in s.items()};xs=list(common.values());total=xs[0]
                for z in xs[1:]:total=self.add(total,z)
                # -Q' times the free weights. For I+Pc the remainder
                # is -Pc, so no row addition or scaling is needed.
                if self.mode not in ('complement','complement_pair'):total=self.scale(total,INV2)
                for v in dst:
                    term=total if self.mode in ('complement','complement_pair') else (self.sub(total,common[v^63]) if v^63 in common else total)
                    inter[v][dests]=self.add(inter[v][dests],self.scatter(term,v,j-1))
            self.phase='free_destination'
            for v in dst:
                i=self.idx[v];dest[i]=self.add(dest[i],self.local(inter[v],v,1,k[2:]))
        self.phase='free_destination';seen=set()
        for _,dst,_,k in self.rect:
            for v in dst:
                if v in seen:continue
                seen.add(v);i=self.idx[v];out[i]=self.add(out[i],self.local(dest[i],v,1,k[:2]))
        return out
    def row_mix(self,x):
        # H4 on row index, independent of addresses.
        a,b,c,d=[x[:,i] for i in range(4)];s,t=self.add(a,b),self.sub(a,b);u,v=self.add(c,d),self.sub(c,d)
        return np.stack((self.add(s,u),self.add(t,v),self.sub(s,u),self.sub(t,v)),axis=1)
    def run(self,x):
        self.phase='row_entry';b=self.row_mix(x);self.phase='free_middle'
        if self.mode=='ordinary':
            # Strong comparator: factor the common auxiliary Walsh out of
            # the entire cross pencil and pay each of its axes once/lane.
            self.phase='ordinary_cross';u=b[:,1:]
            for i in range(3,A):u=self.walsh(u,i*self.f,self.f,self.n)
            c=self.zero(u.shape)
            for a in range(1,4):
                for j in range(1,4):
                    if j!=a:c[:,a-1]=self.sub(c[:,a-1],self.walsh(u[:,(a^j)-1],(j-1)*self.f,self.f,self.n))
        else:c=self.cross(b[:,1:])
        self.phase='inverse_repair' 
        # Direct *unnormalized* target output. D+2=A, so normalize neither
        # the routed kernels nor K: y'_a=w*c'_a - H_a sum H_b c'_b/2.
        parts=[self.walsh(c[:,i],i*self.f,self.f,self.n) for i in range(3)];u=self.add(self.add(parts[0],parts[1]),parts[2]);y=self.zero(b.shape)
        for i in range(3):y[:,i+1]=self.sub(self.scale(c[:,i],self.w),self.scale(self.walsh(u,i*self.f,self.f,self.n),INV2))
        self.phase='anchor';anchor=b[:,0]
        for i in range(A):anchor=self.walsh(anchor,i*self.f,self.f,self.n)
        y[:,0]=anchor;self.phase='row_exit';y=self.scale(self.row_mix(y),pow(4,-1,P));return y,b,c

def route_run(f,seed,mode):
    p=Route(f,mode);x=np.random.default_rng(seed).integers(0,P,(32,4,p.n),dtype=np.int64);before=digest(x)
    y,b,c=p.run(x);out=p.report();need(np.array_equal(y,direct(x)),'full independent Walsh oracle')
    need(digest(x)==before,'input modified');checked=0
    for a in range(1,4):
        expect=np.zeros_like(c[:,a-1])
        for j in range(1,4):
            if j==a:continue
            z=b[:,a^j]
            for i in [j-1]+list(range(3,A)):z=walsh_raw(z,i*f,f)
            expect=(expect-z)%P
        need(np.array_equal(expect,c[:,a-1]),'independent cross oracle');checked+=expect.size
    need(out['total']['child_calls']=={'plain':1852,'joint':1840,'complement':1216,'complement_pair':1216,'identity':1216,'ordinary':1120}[mode],'route calls')
    return {'f':f,'seed':seed,'mode':mode,'charged_rank':len(p.eigen) if mode!='ordinary' else None,'source_destination_restricted_ranks':[len(g[0][2][3]) for g in p.groups] if mode!='ordinary' else None,'rows':128,'arity':A,'entries':x.size,'direct_child_calls':128*A,'direct_additions':x.size*A*f,'exact_cross_entries':checked,'exact_output_entries':y.size,'output_sha256':digest(y),**out}

# H_f eigenbasis: L=[e0,T e0] where T=H_1/sqrt(2). L^-1 T L swaps.
# E=H_1 diag(I,H_(f-1)/sqrt(2^(f-1))) L^-1. For first-bit blocks
# a,b: E(a,b)=(a-b +/- (2/sqrt(w))*H_(f-1)b).
# Inverse: b=H_(f-1)(p-m)/(2*sqrt(w)), a=(p+m)/2+b.
class HalfBasis(Ledger):
    def __init__(self,m,f):
        super().__init__();self.m=m;self.f=f;self.w=1<<f;self.n=1<<(m*f);self.rho=pow(SQRT2,f,P)
        addr=np.arange(self.n,dtype=np.int64);self.lo=[];self.hi=[]
        for j in range(m):
            bit=1<<(j*f+f-1);self.lo.append(addr[(addr&bit)==0]);self.hi.append(self.lo[-1]|bit)
    def half_h(self,a,j):
        # Move the actual f-1 bit axis to the last dimension before packing.
        # Adjacent physical elements are not necessarily in the same fiber.
        shape=a.shape;stride=1<<(j*self.f);h=self.w//2
        v=self.move(a.reshape(a.shape[0],-1,h,stride).transpose(0,1,3,2).copy())
        z=v.reshape(-1,self.w)
        need(z.size%self.n==0,'exact half packing')
        z=self.walsh(z.reshape(-1,self.n),0,self.f,self.n).reshape(-1,self.w)
        l,r=z[:,:h],z[:,h:]
        # Leave the extra factor 2 unnormalized; absorb it in the caller.
        u=self.add(l,r);v2=self.sub(l,r)
        v=np.concatenate((u,v2),axis=1).reshape(v.shape)
        return self.move(v.transpose(0,1,3,2).copy().reshape(shape))
    def enter(self,x,j):
        lo,hi=self.lo[j],self.hi[j];a,b=self.move(x[:,lo]),self.move(x[:,hi]);u=self.sub(a,b);v=self.scale(self.half_h(b,j),pow(self.rho,-1,P))
        out=np.empty_like(x);out[:,lo]=self.add(u,v);out[:,hi]=self.sub(u,v);self.tick(permuted_entries=x.size);return out
    def leave(self,x,j):
        lo,hi=self.lo[j],self.hi[j];a,b=self.move(x[:,lo]),self.move(x[:,hi]);u=self.scale(self.add(a,b),INV2);v=self.scale(self.half_h(self.sub(a,b),j),pow(4*self.rho,-1,P))
        out=np.empty_like(x);out[:,lo]=self.add(u,v);out[:,hi]=v;self.tick(permuted_entries=x.size);return out
    def sign_pattern(self):
        addr=np.arange(self.n,dtype=np.int64);out=np.zeros(self.n,dtype=np.int64)
        for j in range(self.m):out|=((addr>>(j*self.f+self.f-1))&1)<<j
        return out
    def normalized_axis(self,x,j):return self.scale(self.walsh(x,j*self.f,self.f,self.n),pow(self.rho,-1,P))

def half_primitive():
    need(SQRT2*SQRT2%P==2,'sqrt2')
    out={}
    for f in range(1,7):
        p=HalfBasis(1,f);x=np.eye(p.n,dtype=np.int64);p.phase='primitive';e=p.enter(x,0);h=walsh_raw(x,0,f)*pow(p.rho,-1,P)%P
        need(np.array_equal(p.enter(h,0),e*np.where(p.sign_pattern(),P-1,1)[None,:]%P),'eigenbasis')
        need(np.array_equal(p.leave(e,0),x),'inverse')
        out[str(f)]={'basis_vectors':p.n,'balanced_negative':int(np.count_nonzero(p.sign_pattern()))}
    return out

def conditional_run(f,seed):
    m=7;R=8;p=HalfBasis(m,f);x=np.random.default_rng(seed).integers(0,P,(R,p.n),dtype=np.int64);before=digest(x);p.phase='selected_entry';b=x
    for j in range(6):b=p.enter(b,j)
    # Spectator pattern is constant over the last f-bit axis.
    q=p.sign_pattern()[:p.n//p.w];syndrome=np.zeros(len(q),dtype=np.int64);t=np.ones(len(q),dtype=np.int64)
    for j in range(6):
        bit=(q>>j)&1;syndrome^=bit*(j+1);t=np.where(bit,(P-t)%P,t)
    pos=syndrome;neg=pos^7;cols=np.arange(len(q));rows=np.stack([np.flatnonzero((np.arange(R)!=a)&(np.arange(R)!=c)) for a,c in zip(pos,neg)],axis=1)
    z=b.reshape(R,p.w,-1);p.phase='predictor';packed=p.move(z[rows[:,None,:],np.arange(p.w)[None,:,None],cols[None,None,:]]).reshape(6,p.n)
    pred=p.normalized_axis(packed,6).reshape(6,p.w,-1);pred=p.scale(pred,t[None,None,:]);out=np.empty_like(z);out[rows[:,None,:],np.arange(p.w)[None,:,None],cols[None,None,:]]=pred;p.tick(permuted_entries=pred.size)
    p.phase='fused_checks';xb=p.move(z[pos[None,:],np.arange(p.w)[:,None],cols[None,:]]);xc=p.move(z[neg[None,:],np.arange(p.w)[:,None],cols[None,:]])
    hx=p.add(xb,xc);hp=p.scale(p.sub(xc,xb),t[None,:]);check=p.normalized_axis(np.stack((hx,hp)).reshape(2,p.n),6).reshape(2,p.w,-1)
    a=p.scale(check[0],t[None,:]);out[pos[None,:],np.arange(p.w)[:,None],cols[None,:]]=p.scale(p.sub(a,check[1]),INV2);out[neg[None,:],np.arange(p.w)[:,None],cols[None,:]]=p.scale(p.add(a,check[1]),INV2);p.tick(permuted_entries=2*xb.size)
    p.phase='selected_exit';y=out.reshape(R,p.n)
    for j in reversed(range(6)):y=p.leave(y,j)
    y=p.scale(y,pow(p.rho,m,P));r=p.report();need(np.array_equal(y,direct(x)),'full conditional oracle');need(digest(x)==before,'input modified');need(r['total']['child_calls']==56,'conditional calls')
    return {'f':f,'seed':seed,'rows':R,'arity':m,'entries':x.size,'exact_output_entries':y.size,'direct_child_calls':m*R,'direct_additions':x.size*m*f,'output_sha256':digest(y),**r}

def sparse_bound_checks():
    # For a diagonal predictor, exact sign differences and support unions
    # give an independent rank check, with genuine deficits in two controls.
    cases=[]
    for name,m,shifts in (('fano',7,list(range(8))),('hamming',9,span((167,98,202,54))),('constant',3,list(range(8))),('monomial',3,list(range(8)))):
        W=len(shifts);errors=[];pred=[]
        for q in range(1<<m):
            if name=='fano':
                syndrome=0
                for j in range(m):
                    if q>>j&1:syndrome^=j+1
                row=[sign(q)*(1-8*int(b==syndrome)) for b in shifts]
            elif name=='hamming':
                row=[]
                for b in shifts:
                    h=m-2*(q^b).bit_count();row.append(-sign(b)*(h**3-7*h)//6)
            elif name=='constant':row=[sign(b) for b in shifts]
            else:row=[sign(q&b) for b in shifts]
            pred.append(row);errors.append({b for b,v in enumerate(row) if v%P!=sign(q)%P})
        s=max(map(len,errors));maxdef=[];minunion=[];gates=[]
        for j in range(m):
            deficits=[];unions=[];ranks=[]
            for q in range(1<<m):
                if q>>j&1:continue
                t=q^(1<<j);r=sum((a-b)%P!=0 for a,b in zip(pred[q],pred[t]));e=errors[q]|errors[t]
                need(len(e)>=W-r and 2*s>=W-r,'sparse union rank')
                deficits.append(W-r);unions.append(len(e));ranks.append(r)
            maxdef.append(max(deficits));minunion.append(min(unions));gates.append(max(ranks))
        # Each successive inverse takes a structural union over undone signs.
        # With g_j=max rank difference as an optimistic ordinary-query count,
        # two full check batches plus sparse inverse cannot save calls.
        unions=errors;budget=[]
        for j in reversed(range(m)):
            unions=[unions[q]|unions[q+(1<<j)] for q in range(1<<j)]
            need(min(map(len,unions))>=W-gates[j],'support-union inverse rank')
            # balanced sign probabilities in one-sided eigencoordinates
            numerator=sum(map(len,unions));denominator=2*(1<<j)
            calls=(numerator+denominator-1)//denominator
            need(gates[j]+s+calls>=W,'one-sided sparse rank budget')
            budget.append({'axis':j,'rank_difference_max':gates[j],'check_calls':s,'inverse_calls':calls,'minimum_target_calls':W})
        cases.append({'name':name,'m':m,'W':W,'s':s,'max_pointwise_rank_deficit':maxdef,'min_error_union':minunion,'all_sign_edges_checked':m*(1<<(m-1)),'inverse_budget':budget})
    return cases

def geometry_budget():
    # In XOR label coordinates, an allowed nonzero difference is specified
    # uniquely by its A,B coordinates: t=1+q(A,B). This exact support fact
    # is the basis of the grouped-rank optimum proof in the report.
    allowed=[i for i in range(1,32) if ((i>>4)^((i&1)*((i>>1)&1))^(((i>>2)&1)*((i>>3)&1)))==1]
    need(len(allowed)==16 and len({i&15 for i in allowed})==16,'unique free difference')
    # Exact +/- one-displacement matrices. Other coefficients have full
    # Fourier support; the singleton with A=B=0 is optimal.
    records=[]
    for d in allowed:
        for coefficient in (1,-1,2):
            freqs=[k for k in range(32) if (1+coefficient*sign(k&d))%P]
            rs=len({k&19 for k in freqs});rd=len({k&28 for k in freqs})
            # p_A=p_B=1 for a singleton displacement.
            cost=832+192+24*(rs+rd)
            need(cost>=1216,'singleton optimum')
            records.append({'difference':d,'coefficient':coefficient,'rank':len(freqs),'projection_ranks':[rs,rd],'complete_calls':cost})
    need(min(r['complete_calls'] for r in records)==1216,'singleton attained')
    # p_A+p_B=3 forces |T|<=2. Rank >= ceil(32/3)=11 and
    # projection rank sum >= 7. p_A+p_B>=4 costs >= 1264.
    return {'allowed_differences':allowed,'singleton_cases':records,'empty_support_calls':1216,'two_projection_sum_three_lower_bound':1288,'projection_sum_at_least_four_lower_bound':1264,'minimum_complete_calls_declared_model':1216,'direct_calls':1024}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--part',choices=('all','small','wide-plain','wide-joint','wide-pair','wide-ordinary','wide-pair-second'),default='all');args=ap.parse_args();need(np.__version__=='2.3.5','pinned numpy')
    small=[(1,20261204,m) for m in ('plain','joint','complement','complement_pair','identity','ordinary')]
    wide={'wide-plain':(2,20261204,'plain'),'wide-joint':(2,20261204,'joint'),'wide-pair':(2,20261204,'complement_pair'),'wide-ordinary':(2,20261204,'ordinary'),'wide-pair-second':(2,20261205,'complement_pair')}
    common={'schema':'finite-fourier-lab/one-sided-walsh-v1','base':BASE,'paper':PAPER,'modulus':P,'sqrt2':SQRT2,'numpy':np.__version__,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'scope':'Full width-one and width-two synthetic Walsh arrays, no timing, cyclic NTT, recursion or proving claim. Field operations are exact logical application counts; named movement excludes physical traffic and peak RSS. Setup/index metadata and independent reference work excluded.'}
    report=dict(common)
    if args.part in ('small','all'):
        report.update(half_basis_primitives=half_primitive(),sparse_bound_checks=sparse_bound_checks(),geometry_budget=geometry_budget(),routes=[route_run(*c) for c in small],conditional=[conditional_run(*c) for c in ((1,20261204),(2,20261204),(2,20261205))])
    else:report['routes']=[route_run(*wide[args.part])]
    if args.part=='all':report['routes'] += [route_run(*c) for c in wide.values()]
    print(json.dumps(report,indent=2,sort_keys=True))
if __name__=='__main__':main()
