#!/usr/bin/env python3
"""Bounded exact three-query repair with shared auxiliary planes.

Public synthetic BabyBear inputs only. NumPy 2.3.5, int64 field storage.
No timing claim. Full array execution is restricted to child width one.
"""
import argparse
import hashlib
import json
from pathlib import Path
from collections import Counter
import numpy as np

P = 2013265921
INV2 = (P + 1) // 2
D, M, R, A = 6, 3, 4, 16
N = 1 << A
LABELS = tuple(v for v in range(64) if v.bit_count() % 2)
INDEX = {v: i for i, v in enumerate(LABELS)}
E = tuple(v for v in range(64) if not v.bit_count() % 2 and not v & 1)
PLANE_A, PLANE_B = (0, 6, 12, 10), (0, 48, 30, 46)
BASE = "19a8c33498f73c2f08de3b164fed5377c85ccd2be6c1f00dee4c9cd20456e0ab"
PAPER = "3344da59991ed94f9ba711217b29c1d760badfa6"
SHIFTS = ((1, 1, 1), (1, -1, 1), (-1, 1, 1), (-1, -1, 1))


def require(cond, message):
    if not cond:
        raise RuntimeError(message)


def dot(x, y):
    return (x & y).bit_count() % 2


def transform(v, c, t):
    # In e + E + s*z (odd) or E + s*z (even), e=1, z=63.
    odd = v.bit_count() % 2
    s = (v & 1) ^ odd
    x = v ^ odd ^ (63 if s else 0)
    return x ^ (1 ^ c if odd else 0) ^ (63 if s ^ (t if odd else 0) ^ dot(c, x) else 0)


def projector_terms(triple):
    u, v, d = triple
    return ((u, v), (v, u), (d, d))


def matrix_terms(terms):
    return [[sum(((u >> i) & 1) * ((v >> j) & 1) for u, v in terms) % 2
             for j in range(D)] for i in range(D)]


def geometry():
    rect = []
    for c in E:
        for t in range(2):
            src = tuple(transform(1 ^ a, c, t) for a in PLANE_A)
            dst = tuple(transform(62 ^ b, c, t) for b in PLANE_B)
            h = tuple(transform(v, c, t) for v in (48, 30, 62))
            k = tuple(transform(v, c, t) for v in (6, 12, 1))
            require(all(dot(x, y) == 0 for x in src for y in dst), "nonfree edge")
            require(all(dot(x, y) == 0 for x in h for y in k), "not orthogonal")
            for u, v, d in (h, k):
                require(dot(u,u)==dot(v,v)==dot(u,d)==dot(v,d)==0
                        and dot(u,v)==dot(d,d)==1, "bad plane/line")
            ph, pk = matrix_terms(projector_terms(h)), matrix_terms(projector_terms(k))
            require(all((ph[i][j]^pk[i][j]) == int(i==j) for i in range(D) for j in range(D)), "projector identity")
            rect.append((src, dst, h, k))
    edges = [(v,w) for src,dst,_,_ in rect for v in src for w in dst]
    require(len(rect)==32 and len(edges)==len(set(edges))==512, "rectangle cover overlap")
    require(set(edges)=={(v,w) for v in LABELS for w in LABELS if dot(v,w)==0}, "incomplete cover")
    for v in LABELS:
        for side, end in ((0,2),(1,3)):
            types = [r[end] for r in rect if v in r[side]]
            require(len(types)==4 and len({h[:2] for h in types})==1, "no common plane")
            require(all(dot(v,u)==0 for h in types for u in h), "not auxiliary-only")
    return rect


def rank_factor(B):
    # Row-reduce [B|I], retaining the first rank rows of the left transform.
    size = len(B)
    work = [[int(x) for x in row] + [int(i==j) for j in range(size)] for i,row in enumerate(B)]
    pivots = []
    for col in range(size):
        r = len(pivots)
        pos = next((i for i in range(r,size) if work[i][col]), None)
        if pos is None:
            continue
        work[r],work[pos]=work[pos],work[r]
        inv = pow(work[r][col],-1,P)
        work[r]=[(x*inv)%P for x in work[r]]
        for i in range(size):
            if i != r and work[i][col]:
                a=work[i][col]
                work[i]=[(x-a*y)%P for x,y in zip(work[i],work[r])]
        pivots.append(col)
    U = [row[:size] for row in work[:len(pivots)]]
    V = [[int(row[j]) for j in pivots] for row in B]
    require(len(pivots)==7, "charged rank")
    require(all(sum(V[i][c]*U[c][j] for c in range(7))%P==B[i][j]
                for i in range(size) for j in range(size)), "rank factorization")
    return V,U


def local_bases():
    # Each auxiliary basis lies in label^perp; paired coordinates use the dual.
    result = {}
    for v in LABELS:
        basis = [v]
        span = {0,v}
        for a in range(1,64):
            if not dot(v,a) and a not in span:
                basis.append(a)
                span |= {x^a for x in span}
        require(len(basis)==6, "basis")
        back = {0:0}
        for j,a in enumerate(basis):
            back.update({x^a:b|(1<<j) for x,b in list(back.items())})
        dual = {a:sum(dot(b,a)<<j for j,b in enumerate(basis)) for a in range(64)}
        result[v] = back,dual
    return result


def local_slot(k,j):
    return ((k>>1)<<3) | ((k&1)<<j)


class Program:
    def __init__(self, rect):
        self.rect = rect
        self.bases = local_bases()
        self.address = np.arange(N,dtype=np.int64)
        self.perm = {}
        for v in LABELS:
            for j in range(M):
                others = [k for k in range(M) if k!=j]
                back,dual=self.bases[v]
                def half(mapper):
                    return np.array([local_slot(mapper[i&63],j)|(((i>>6)&1)<<others[0])|(((i>>7)&1)<<others[1]) for i in range(256)],dtype=np.int64)
                x,z=half(back),half(dual)
                perm=x[self.address&255]|(z[self.address>>8]<<8)
                require(len(np.unique(perm))==N, "nonbijective address map")
                self.perm[v,j]=perm
        self.B = [[(int(v==w)-int(v^w==63)+(INV2 if dot(v,w)==0 else 0))%P for v in LABELS] for w in LABELS]
        self.V,self.U=rank_factor(self.B)
        # Exact weight at each free edge, including the complement correction.
        for i,w in enumerate(LABELS):
            for j,v in enumerate(LABELS):
                free=(int(v^w==63)-INV2)%P if not dot(v,w) else 0
                require((self.B[i][j]+free)%P==int(v==w),"route weights")
        self.ledger = {}
        self.phase = "setup"
        self.sign = np.array([-1 if dot(int(i)&255,int(i)>>8) else 1 for i in self.address],dtype=np.int64)
        self.swap = (self.address>>8)|((self.address&255)<<8)

    def count(self,**kw):
        c=self.ledger.setdefault(self.phase,Counter())
        c.update(kw)

    def pair(self,x,u,v):
        # u and v are nonzero translation directions in the x/z half.
        # Execute both Walsh axes on each orbit, absorbing chirp signs into
        # additions and normalization. No direct spectral oracle is used.
        v <<= 8
        base=self.address[((self.address&(u&-u))==0)&((self.address&(v&-v))==0)]
        a,b,c,d=(x[base],x[base^u],x[base^v],x[base^u^v])
        s,t,r,h=(a+b)%P,(a-b)%P,(c-d)%P,(c+d)%P
        out=np.empty_like(x)
        out[base]=((s+r)%P)*INV2%P
        out[base^u]=((s-r)%P)*INV2%P
        out[base^v]=((t+h)%P)*INV2%P
        out[base^u^v]=((t-h)%P)*(P-INV2)%P
        self.count(axis_calls=2,axis_additions=2*N,scalar_multiplications=N,
                   pair_input_entries=N,pair_output_entries=N)
        return out

    def local_terms(self,x,v,terms):
        back,dual=self.bases[v]
        for u,w in terms:
            require(back[u]&1==dual[w]&1==0,"not auxiliary-only local mask")
            x=self.pair(x,local_slot(back[u],0),local_slot(dual[w],0))
        return x

    def add(self,out,x,c=1):
        c%=P
        if not c:
            return
        if c==1: out[:] = (out+x)%P
        elif c==P-1: out[:] = (out-x)%P
        else:
            out[:] = (out+(x*c)%P)%P
            self.count(scalar_multiplications=N)
        self.count(other_additions=N,accumulated_entries=N)

    def gather(self,x,v,j):
        self.count(gathered_entries=N)
        return x[self.perm[v,j]]

    def scatter_add(self,out,x,v,j,c):
        self.count(gathered_entries=N,scattered_entries=N)
        a=out[self.perm[v,j]]
        self.add(a,x,c)
        out[self.perm[v,j]]=a

    def zero(self):
        self.count(zero_filled_entries=N)
        return np.zeros(N,dtype=np.int64)

    def pencil(self,X,signs,fused):
        weights=[-signs[0]*signs[1]*s for s in signs]
        self.phase="charged"
        output=[self.zero() for _ in LABELS]
        for j in range(M):
            common=[self.gather(x,v,j) for x,v in zip(X,LABELS)]
            for k in range(7):
                h=self.zero()
                for x,c in zip(common,self.U[k]): self.add(h,x,c)
                for a in range(D): h=self.pair(h,1<<a,1<<a)
                for i,v in enumerate(LABELS):
                    if self.V[i][k]: self.scatter_add(output[i],h,v,j,weights[j]*self.V[i][k])
        self.phase="free_source"
        planes={}
        if fused:
            for src,_,h,_ in self.rect:
                for v in src:
                    if v not in planes:
                        planes[v]=self.local_terms(X[INDEX[v]],v,projector_terms(h)[:2])
        dest=[self.zero() for _ in LABELS]
        for src,dst,h,k in self.rect:
            self.phase="free_source"
            sources={v:self.local_terms(planes[v] if fused else X[INDEX[v]],v,
                                        projector_terms(h)[2:] if fused else projector_terms(h)) for v in src}
            self.phase="free_middle"
            inter={v:self.zero() for v in dst}
            for j in range(M):
                common={v:self.gather(x,v,j) for v,x in sources.items()}
                total=self.zero()
                for x in common.values(): self.add(total,x,-INV2*weights[j])
                for v in dst:
                    self.scatter_add(inter[v],total,v,j,1)
                    if v^63 in common: self.scatter_add(inter[v],common[v^63],v,j,weights[j])
            self.phase="free_destination"
            for v in dst:
                x=self.local_terms(inter[v],v,projector_terms(k)[2:] if fused else projector_terms(k))
                self.add(dest[INDEX[v]],x)
        self.phase="free_destination"
        seen=set()
        for _,dst,_,k in self.rect:
            for v in dst:
                if v in seen: continue
                seen.add(v)
                i=INDEX[v]
                x=self.local_terms(dest[i],v,projector_terms(k)[:2]) if fused else dest[i]
                self.add(output[i],x)
        return np.array(output)

    def run(self,inputs,fused):
        self.ledger={}
        self.phase="wrappers"
        X=inputs*self.sign%P
        self.count(scalar_multiplications=int(X.size),wrapper_entries=int(X.size))
        Y=np.array([self.pencil(x,s,fused) for x,s in zip(X,SHIFTS)])
        self.phase="check_and_repair"
        for i in range(len(LABELS)):
            hx,hp=self.zero(),self.zero()
            for r in range(R):
                self.add(hx,X[r,i]);self.add(hp,Y[r,i])
            for j in range(8): hx=self.pair(hx,1<<j,1<<j)
            fa=(hx-hp)%P*pow(4,-1,P)%P
            self.count(other_additions=N,scalar_multiplications=N)
            k0=self.pair(fa,1,1)
            k01=self.pair(k0,2,2);k02=self.pair(k0,4,4)
            k1=self.pair(fa,2,2);k12=self.pair(k1,4,4)
            for r,(s0,s1,_) in enumerate(SHIFTS):
                self.add(Y[r,i],fa);self.add(Y[r,i],k02,s0)
                self.add(Y[r,i],k12,s1);self.add(Y[r,i],k01,s0*s1)
        self.phase="wrappers"
        Y=Y[:,:,self.swap]*self.sign%P*256%P
        self.count(scalar_multiplications=2*int(Y.size),wrapper_entries=int(Y.size),gathered_entries=int(Y.size))
        return Y


def walsh(x):
    # Independent conventional in-place butterflies on all sixteen bits.
    y=x.copy()
    for k in range(A):
        a=y.reshape(-1,2,1<<k)
        u,v=a[:,0,:].copy(),a[:,1,:].copy()
        a[:,0,:]=(u+v)%P;a[:,1,:]=(u-v)%P
    return y


def digest(x):
    return hashlib.sha256(x.astype('<u4',copy=False).tobytes()).hexdigest()


def main():
    require(np.__version__=='2.3.5','Use the pinned NumPy 2.3.5')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode',choices=('fused','literal','both'),default='both')
    args=parser.parse_args()
    rect=geometry();p=Program(rect)
    # Check rank-one operator independently on all four orbit basis vectors,
    # and each coordinate map and weight identity above before full execution.
    p.phase='test'
    for i in (0,1,256,257):
        x=np.zeros(N,dtype=np.int64);x[i]=1
        q=p.pair(x,1,1)
        expected=np.zeros(N,dtype=np.int64)
        for j in (0,1,256,257): expected[j]=(P-INV2 if i^j==257 else INV2)
        require(np.array_equal(q,expected),'pair oracle')
    inp=np.random.default_rng(20261204).integers(0,P,size=(R,len(LABELS),N),dtype=np.int64)
    before=digest(inp)
    expected=np.array([[walsh(x) for x in group] for group in inp])
    out=[]
    for mode in (('literal','fused') if args.mode=='both' else (args.mode,)):
        y=p.run(inp,mode=='fused')
        require(np.array_equal(y,expected),'complete Walsh mismatch: '+mode)
        require(digest(inp)==before,'input changed')
        total=Counter()
        for v in p.ledger.values():total.update(v)
        require(total['axis_calls']==(4912 if mode=='fused' else 7984),'axis calls: '+str(total['axis_calls']))
        out.append({'mode':mode,'output_sha256_le_u32':digest(y),'verified_entries':int(y.size),
                    'stages':{k:dict(v) for k,v in p.ledger.items()},'total':dict(total),
                    'field_operations':sum(total[k] for k in ('axis_additions','other_additions','scalar_multiplications'))})
        del y
    result={'schema':'finite-fourier-balanced-multicache/v1','status':'exact_complete_template_no_strict_saving',
            'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'public_base':BASE,'paper_revision':PAPER,'field':P,'numpy':np.__version__,
            'seed':20261204,'labels':32,'queries':3,'arity':16,'shift_rows':4,'child_width':1,
            'input_rows':128,'input_entries':128*N,'rectangles':len(rect),'directed_edges':512,
            'source_types_per_label':4,'destination_types_per_label':4,'charged_rank':7,
            'direct_axis_calls':2048,'direct_axis_additions':2048*N,'results':out,
            'scope':'Logical field arithmetic and named movement counts only; no complete memory-traffic or peak RSS ledger, no timing, no saving recursion, no cyclic NTT or prover integration.'}
    print(json.dumps(result,indent=2,sort_keys=True))

if __name__=='__main__': main()
