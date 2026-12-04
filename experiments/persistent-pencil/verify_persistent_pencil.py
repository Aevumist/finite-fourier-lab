#!/usr/bin/env python3
"""Public synthetic experiments: persistent mixed-basis multi-query pencils.

One-sided BabyBear Walsh. Full arrays at width one; complete bounded width-two
pencil test. No timing, cyclic transform, saving-recursion, or prover claims.
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path
import hashlib
import importlib.util
import json
import numpy as np

P = 2013265921
BASE = 'd820e5f81f98b80a63459a3a2df7283a82deb0f2988747b926c0176bf619f63d'
PAPER = '3344da59991ed94f9ba711217b29c1d760badfa6'
COMPANION = Path(__file__).resolve().parent.parent / 'one-sided-walsh' / 'verify_one_sided.py'
COMPANION_SHA = '2afa80674c2f3e2f83c70bfc66d9ba278e0503b69b806ef518b3a54ba8f95cae'
if hashlib.sha256(COMPANION.read_bytes()).hexdigest() != COMPANION_SHA:
    raise RuntimeError('companion SHA-256 mismatch')
spec = importlib.util.spec_from_file_location('public_one_sided', COMPANION)
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)

need, span, dot, sign = old.need, old.span, old.dot, old.sign
D, N = 6, 32


def modulo(a):
    return a.numerator * pow(a.denominator, -1, P) % P


def hash_array(a):
    return hashlib.sha256(a.astype('<u4').tobytes()).hexdigest()


class Pencil(old.Ledger):
    """Retain P_v / Q_v coordinate bases between alternating transpose stages."""
    def __init__(self, m, f, shifts):
        super().__init__()
        self.m, self.f, self.w = m, f, 1 << f
        self.A = m + D - 1
        self.n = 1 << (self.A*f)
        self.rho = pow(old.SQRT2, f, P)
        self.shifts = shifts
        self.R = len(shifts)
        self.labels = tuple(old.LABELS)
        self.idx = {v:i for i,v in enumerate(self.labels)}
        rect = old.geometry()
        # Only complementary edges are used by B=I+Pc.
        self.endpoints = {}
        for src,dst,h,k in rect:
            for v in src:
                if v ^ 63 in dst:
                    self.endpoints[v,0] = h
                    self.endpoints[v^63,1] = k
        self.maps = {}
        self.partial = {}
        self.pairs = []
        for v in self.labels:
            b = old.extend((v,), [a for a in range(1,64) if not dot(v,a)], D)
            d = old.dual(b, range(64))
            need(b[0]==d[0]==v, 'distinguished basis')
            for side,basis in enumerate((b,d)):
                endpoint = self.endpoints[v,side]
                need(endpoint[2] == v^63, 'complement line')
                aux = span(basis[1:]); coords = {x:i for i,x in enumerate(aux)}
                for which,subspace in enumerate((endpoint[:2],endpoint[2:])):
                    # Fourier in a nondegenerate plane or norm-one line.
                    rest = old.extend(subspace,[a for a in aux if all(not dot(a,h) for h in subspace)],D-1)[len(subspace):]
                    dual = old.dual(subspace,span(subspace))
                    self.partial[v,side,which] = (old.index_map(tuple(coords[a] for a in subspace+rest),f),old.index_map(tuple(coords[a] for a in dual+rest),f),len(subspace))
                for j in range(m):
                    # Canonical common coordinates: one distinguished + five auxiliary
                    # coordinates, followed by the other distinguished axes.
                    cols = [0]*self.A
                    cols[j] = basis[0]
                    cols[m:] = basis[1:]
                    for i,k in enumerate(i for i in range(m) if i!=j):cols[k] = 1 << (D+i)
                    self.maps[v,side,j] = old.index_map(tuple(cols),f)
            if v < v^63:
                w=v^63
                a=self.endpoints[v,1][:2]; b=self.endpoints[v,0][:2]
                need(self.endpoints[w,1][:2]==a and self.endpoints[w,0][:2]==b,'pair plane equality')
                need(not dot(v,w) and all(not dot(x,y) for x in (v,w) for y in a+b),'residual complement')
                self.pairs.append((v,w,old.index_map((v,w)+a+b+tuple(1<<i for i in range(D,self.A)),f)))
        self.coeff=np.array([[1 if not (b>>j&1) else P-1 for j in range(m)] for b in shifts],dtype=np.int64)
        self.t=np.array([sign(b)%P for b in shifts],dtype=np.int64)

    def local(self,x,v,side,which):
        mi,mo,h=self.partial[v,side,which]
        s=1<<(self.m*self.f)
        z=self.move(x.reshape(-1,len(mi),s)[:,mi,:]).reshape(x.shape)
        for j in range(h):z=self.walsh(z,(self.m+j)*self.f,self.f,self.n)
        out=np.empty_like(x);out.reshape(-1,len(mi),s)[:,mo,:]=z.reshape(-1,len(mi),s)
        self.tick(permuted_entries=x.size)
        return out

    def gather(self,x,v,side,j):
        out=np.empty_like(x);out[...,self.maps[v,side,j]]=x
        return self.move(out)

    def scatter(self,x,v,side,j):
        return self.move(x[...,self.maps[v,side,j]])

    def plane(self,x,side):
        out=np.empty_like(x)
        for i,v in enumerate(self.labels):out[i]=self.local(x[i],v,side,0)
        return self.scale(out,pow(self.w,-1,P))

    def middle(self,x,side):
        """M or M^T, already in normalized source-plane basis.

        Uses only the two residual charged axes and two free line endpoints.
        Reversing source/destination bases is the actual transpose schedule.
        """
        other=1-side
        main=self.zero(x.shape)
        self.phase += '/charged'
        for j in range(self.m):
            for v,w,perm in self.pairs:
                z=self.add(self.gather(x[self.idx[v]],v,side,j),self.gather(x[self.idx[w]],w,side,j))
                z=self.move(z[...,perm]);z=self.walsh(z,0,self.f,self.n);z=self.walsh(z,self.f,self.f,self.n)
                common=np.empty_like(z);common[...,perm]=z;self.tick(permuted_entries=z.size)
                # Signed per-shift coefficients commute with all address maps.
                common=self.scale(common,self.coeff[:,j,None])
                for a in (v,w):
                    i=self.idx[a];main[i]=self.add(main[i],self.scatter(common,a,other,j))
        self.phase=self.phase.rsplit('/',1)[0]+'/free'
        for v in self.labels:
            w=v^63
            u=self.local(x[self.idx[v]],v,side,1)
            acc=self.zero(u.shape)
            for j in range(self.m):
                g=self.gather(u,v,side,j)
                term=self.scale(self.scatter(g,w,other,j),self.coeff[:,j,None])
                acc=self.add(acc,term)
            i=self.idx[w];main[i]=self.sub(main[i],self.local(acc,w,other,1))
        self.phase=self.phase.rsplit('/',1)[0]+'/normalization'
        # H_D (unnormalized) = H_plane(dst) * M_raw * H_plane(src).
        # Each normalized plane is H_plane/w; Q_j normalized by rho^D.
        return self.scale(main,pow(self.w,2,P)*pow(pow(self.rho,D,P),-1,P)%P)

    def ordinary_axis(self,x,j):
        return self.scale(self.walsh(x,j*self.f,self.f,self.n),pow(self.rho,-1,P))

    def ordinary_pencil(self,x):
        # Strong ordinary control factors the common auxiliary product once.
        out=self.zero(x.shape)
        for j in range(self.m):out=self.add(out,self.scale(self.ordinary_axis(x,j),self.coeff[None,:,j,None]))
        for j in range(self.m,self.A):out=self.ordinary_axis(out,j)
        return out

    def reference_pencil(self,x):
        # Independent literal unnormalized query kernels and one global scaling.
        out=np.zeros_like(x)
        for j in range(self.m):
            z=old.walsh_raw(x,j*self.f,self.f)
            for a in range(self.m,self.A):z=old.walsh_raw(z,a*self.f,self.f)
            out=(out+z*self.coeff[None,:,j,None])%P
        return out*pow(pow(self.rho,D,P),-1,P)%P

    def predict(self,x,mode):
        if mode=='persistent':
            self.phase='basis_entry';z=self.plane(x,0)
            self.phase='pencil_1';a=self.middle(z,0)
            self.phase='pencil_2';b=self.middle(a,1)
            self.phase='pencil_3';c=self.middle(b,0)
            self.phase='predictor_combine';p=self.scale(self.sub(c,self.scale(a,7)),self.t[None,:,None]*pow(6,-1,P)%P)
            self.phase='basis_exit';return self.plane(p,1)
        if mode=='closed':
            y=x
            for i in range(3):
                self.phase=f'pencil_{i+1}/entry';z=self.plane(y,0)
                self.phase=f'pencil_{i+1}/middle';z=self.middle(z,0)
                self.phase=f'pencil_{i+1}/exit';y=self.plane(z,1)
                if i==0:a=y
            self.phase='predictor_combine';return self.scale(self.sub(y,self.scale(a,7)),self.t[None,:,None]*pow(6,-1,P)%P)
        need(mode=='ordinary','mode')
        # Seven-query odd cubic P=t U(2 e1+e3); apply auxiliary product once.
        self.phase='ordinary_predictor'
        signed=lambda z,j:self.scale(self.ordinary_axis(z,j),self.coeff[None,:,j,None])
        a=signed(x,0);b=signed(a,1);a=self.add(a,signed(x,1));c=self.scale(a,2)
        for j in range(2,self.m):
            c=self.add(c,signed(self.add(self.scale(x,2),b),j))
            if j<self.m-1:b=self.add(b,signed(a,j))
            if j<self.m-2:a=self.add(a,signed(x,j))
        for j in range(self.m,self.A):c=self.ordinary_axis(c,j)
        return self.scale(c,self.t[None,:,None])

    def repair(self,x,pred):
        # A single ordinary F check on the derived sum, then a spectral
        # selector on the seven distinguished signs. U's common sign flips
        # all seven query signs together and does not change exceptions.
        self.phase='check';hx=x[:,0].copy();hp=pred[:,0].copy()
        for j in range(1,self.R):hx=self.add(hx,x[:,j]);hp=self.add(hp,pred[:,j])
        for j in range(self.A):hx=self.ordinary_axis(hx,j)
        residual=self.sub(hx,hp)
        basis=old.HalfBasis(self.A,self.f)
        basis.phase='selector_entry'
        for j in range(self.m):residual=basis.enter(residual,j)
        pat=basis.sign_pattern()&((1<<self.m)-1)
        J=[]
        for q in range(1<<self.m):
            err=[]
            for i,b in enumerate(self.shifts):
                h=self.m-2*(q^b).bit_count();pr=sign(b)*(h**3-7*h)//6
                if (pr-sign(q))%P:err.append(i)
            need(len(err)==1,'unique error')
            J.append(err[0])
        select=np.array(J)[pat];corr=basis.zero(x.shape);live=np.zeros(x.shape,dtype=bool)
        for i in range(self.R):
            idx=np.flatnonzero(select==i);corr[:,i,idx]=residual[:,idx];live[:,i,idx]=True
            basis.tick(permuted_entries=N*len(idx))
        # Sparse half-volume inverse on the structurally live full axis slices.
        budget=[]
        sets=[1<<i for i in J]
        for j in reversed(range(self.m)):
            basis.phase=f'selector_exit_{j}';corr,live,calls=leave_packed(basis,corr,live,j)
            sets=[sets[k]|sets[k+(1<<j)] for k in range(1<<j)]
            # Both signs of a one-sided involution have equal multiplicity.
            num=N*sum(q.bit_count() for q in sets);den=2*(1<<j)
            need(calls==(num+den-1)//den,'uniform inverse support formula')
            budget.append({'axis':j,'row_equivalents_numerator':num,'denominator':den,'child_calls':calls})
        for name,counts in basis.led.items():self.led[name].update(counts)
        self.phase='output';return self.scale(self.add(pred,corr),pow(self.rho,self.A,P)),budget



def leave_packed(basis,a,live,j):
    w=basis.w;h=w//2;stride=1<<(j*basis.f);sh=a.shape
    # move true axis to last position; process complete slices
    v=a.reshape(-1,w,stride).transpose(0,2,1).copy().reshape(-1,w)
    mask=live.reshape(-1,w,stride).transpose(0,2,1).copy().reshape(-1,w)
    basis.tick(permuted_entries=a.size)
    ii=np.flatnonzero(mask.any(axis=1));pairs_per_call=basis.n//h
    calls=(len(ii)+pairs_per_call-1)//pairs_per_call
    for start in range(0,len(ii),pairs_per_call):
        ids=ii[start:start+pairs_per_call]
        z=v[ids];u=basis.scale(basis.add(z[:,:h],z[:,h:]),pow(2,-1,P))
        dif=basis.sub(z[:,:h],z[:,h:]);pad=basis.zero((pairs_per_call,h));pad[:len(ids)]=dif
        full=basis.walsh(pad.reshape(-1,basis.n),0,basis.f,basis.n).reshape(-1,w)
        aa,bb=full[:,:h],full[:,h:]
        g=np.concatenate((basis.add(aa,bb),basis.sub(aa,bb)),axis=1).reshape(-1,h)[:len(ids)]
        g=basis.scale(g,pow(4*basis.rho,-1,P))
        v[ids,:h]=basis.add(u,g);v[ids,h:]=g;mask[ids]=True
        basis.tick(packed_fibers=len(ids),padding_half_fibers=pairs_per_call-len(ids),packed_gather_scatter_entries=2*len(ids)*w)
    basis.tick(permuted_entries=a.size)
    return v.reshape(-1,stride,w).transpose(0,2,1).copy().reshape(sh),mask.reshape(-1,stride,w).transpose(0,2,1).copy().reshape(sh),calls

def sparse_primitives():
    # Noncontiguous active slices, both signs, entirely zero slices and padding.
    # Independent dense inverse is applied to the same spectral inputs.
    out=[]
    for f in (1,2,3,4):
        m=3;R=6;b=old.HalfBasis(m,f)
        rng=np.random.default_rng(20261204+f)
        x=rng.integers(0,P,(R,b.n),dtype=np.int64)
        live=rng.integers(0,7,x.shape,dtype=np.int64)==0
        live[0]=False;x[~live]=0
        for axis in (0,1,2):
            b.phase='dense';expected=b.leave(x.copy(),axis)
            b.phase='packed';got,mask,calls=leave_packed(b,x.copy(),live.copy(),axis)
            need(np.array_equal(got,expected),'independent sparse half inverse')
            need(not np.any(got[~mask]),'outside structural support')
            stride=1<<(axis*f);slices=live.reshape(-1,b.w,stride).transpose(0,2,1).reshape(-1,b.w)
            live_count=int(np.count_nonzero(slices.any(axis=1)))
            cap=2*b.n//b.w;need(calls==(live_count+cap-1)//cap,'primitive packed ceiling')
            out.append({'f':f,'axis':axis,'entries':x.size,'live_slices':live_count,'child_calls':calls,'output_sha256':hash_array(got)})
    return out

def full_run(seed,mode):
    m=7;shifts=span((7,25,42));p=Pencil(m,1,shifts)
    x=np.random.default_rng(seed).integers(0,P,(N,p.R,p.n),dtype=np.int64);original=hash_array(x)
    pred=p.predict(x,mode)
    ref=p.reference_pencil(x);ref3=p.reference_pencil(p.reference_pencil(ref))
    expected=(ref3-7*ref)%P * (p.t[None,:,None]*pow(6,-1,P)%P)%P
    need(np.array_equal(pred,expected),'complete predictor oracle')
    y,budget=p.repair(x,pred)
    need(np.array_equal(y,old.direct(x)),'complete Walsh oracle')
    need(hash_array(x)==original,'input mutation')
    report=p.report()
    # Independently count stage calls from formula. This includes all boundary,
    # predictor, full-check, and sparse selector calls.
    W=N*p.R
    pr={'persistent':(4+3*(m+2))*W,'closed':3*(m+6)*W,'ordinary':(15+D-1)*W}[mode]
    check=N*p.A+N*m//2+sum(b['child_calls'] for b in budget)
    need(report['total']['child_calls']==pr+check,'full call formula')
    return {'mode':mode,'m':m,'f':1,'seed':seed,'rows':W,'arity':p.A,'exact_predictor_entries':pred.size,'exact_output_entries':y.size,'output_sha256':hash_array(y),'direct_child_calls':W*p.A,'direct_additions':x.size*p.A,'predicted_child_calls':pr,'repair_child_calls':check,'uniform_sparse_inverse':budget,**report}


def primitive_run(f,seed):
    # A three-pencilled product at small arity checks actual reverse maps and
    # normalization on nontrivial width-two fibers, without claiming a full
    # width-two seven-query array. It does not use an error-repair oracle.
    p=Pencil(2,f,[0,1]);x=np.random.default_rng(seed).integers(0,P,(N,p.R,p.n),dtype=np.int64)
    p.phase='entry';z=p.plane(x,0)
    p.phase='forward';a=p.middle(z,0)
    p.phase='reverse';b=p.middle(a,1)
    p.phase='forward_again';c=p.middle(b,0)
    p.phase='exit';y=p.plane(c,1)
    expect=x
    for i in range(3):expect=p.reference_pencil(expect)
    need(np.array_equal(y,expect),'three-stage transpose oracle')
    return {'m':p.m,'f':f,'seed':seed,'entries':x.size,'exact_output_entries':y.size,'sha256':hash_array(y),**p.report()}


def binary_rank(vectors):
    pivots={}
    for a in vectors:
        while a:
            j=a.bit_length()-1
            if j in pivots:a^=pivots[j]
            else:pivots[j]=a;break
    return len(pivots)


def matrix_rank(a):
    a=np.array(a,dtype=np.int64,copy=True)%P;r=0
    for j in range(a.shape[1]):
        ids=np.flatnonzero(a[r:,j])
        if not len(ids):continue
        i=r+int(ids[0]);a[[r,i]]=a[[i,r]];a[r]=a[r]*pow(int(a[r,j]),-1,P)%P
        if r+1<len(a):a[r+1:]=(a[r+1:]-a[r+1:,j,None]*a[r])%P
        r+=1
        if r==len(a):break
    return r


def subset_certificate():
    # B_{wv}=(|v∩w|-1)/2 for triples. Rank is D except for the
    # cancelled constant channel at D=9. Free overlap-two edges alone
    # span each label's orthogonal complement. Exact dense checks at small D.
    records=[]
    for d in range(4,13):
        labels=[sum(1<<j for j in s) for s in combinations(range(d),3)]
        b=[[(v&w).bit_count()-1 for w in labels] for v in labels]
        rank=matrix_rank(b);need(rank==d-int(d==9),'triple rank')
        need(all(binary_rank([w for w in labels if (v&w).bit_count()==2])==d-1 for v in labels),'free span')
        need(all((b[i][j]==0) or i==j or not dot(v,w) for i,v in enumerate(labels) for j,w in enumerate(labels)),'fitting support')
        records.append({'D':d,'labels':len(labels),'charged_rank':rank,'all_overlap_two_neighbor_span':d-1,'diagonal_before_division':2})
    # General constant odd-weight family. On harmonic level i the j-subset
    # incidence product has eigenvalue C(k-i,j-i) C(D-j-i,k-j).
    C=lambda a,b:comb(a,b) if 0<=b<=a else 0
    screen=[]
    for d in range(6,28):
        for k in range(3,d//2+1,2):
            t=(k-1)//2
            vals=[]
            for s in range(t+1):
                x=Fraction(1)
                for j in range(1,k,2):x*=Fraction(s-j,k-j)
                vals.append(x)
            coeff=[sum((-1)**(j-i)*C(j,i)*vals[i] for i in range(j+1)) for j in range(t+1)]
            ev=[sum(coeff[j]*C(k-i,j-i)*C(d-j-i,k-j) for j in range(i,t+1)) for i in range(t+1)]
            rank=sum(C(d,i)-C(d,i-1) for i,e in enumerate(ev) if modulo(e))
            labels=C(d,k);ratio=Fraction(d*rank,labels);m=28-d
            # Restrict to one-sided arity m+D-1<=27, not an unconditional
            # restriction on Walsh research or batches of independent arrays.
            margin=min(Fraction(d-1)+j*(ratio-1) for j in range(1,m+1))
            need(margin>0,'separate full-span endpoints not saving')
            screen.append({'D':d,'weight':k,'labels':labels,'charged_rank':rank,'charged_axis_ratio':str(ratio),'eigenvalues':[str(e) for e in ev],'max_queries_at_arity_27':m,'minimum_excess_calls_per_input':str(margin)})
    # Independently verify exact rank formula against dense fitting matrices
    # for all bounded small odd-weight cases in the screen.
    for row in screen:
        d,k=row['D'],row['weight']
        if row['labels']>300:continue
        masks=[sum(1<<j for j in s) for s in combinations(range(d),k)]
        by_intersection=[]
        for s in range(k+1):
            x=1
            for j in range(1,k,2):x=x*(s-j)%P
            by_intersection.append(x)
        rank=matrix_rank([[by_intersection[(a&b).bit_count()] for b in masks] for a in masks])
        need(rank==row['charged_rank'],'Johnson-level rank oracle')
    return {'triples_dense_rank_checks':records,'constant_weight_screen':screen,'scope':'literal separate directional endpoint model; each paid axis enlarges available direction span by at most one, no alignment, persistence or cross-row transforms; arity ceiling chosen for native-scale binary benchmark only'}



def projection_rank_certificate():
    """The grouped charged cost is at least N, even with free boundaries.

    B(a,b,t)=delta_0+g(a,b)[t=1+q(a)+q(b)]. Let M_s be its two
    Fourier slices. Then M_1=2J-T_A M_0 T_B^T. T's preserve ones.
    If M_1 has a zero row, M_0 cannot have a zero column, and vice
    versa under transposition and inversion. The weighted total of row
    and column supports is at least 2*|A|*|B|=N.
    """
    def q(x,d):return sum(((x>>i)&1)*((x>>(i+1))&1) for i in range(0,d,2))&1
    def tmat(d):
        n=1<<d;H=np.array([[sign(x&y) for y in range(n)] for x in range(n)],dtype=np.int64)
        a=np.array([sign(q(x,d)) for x in range(n)],dtype=np.int64)
        # Signed small-integer product, then exact normalization.
        T=((H*a[None,:])@H)*pow(n,-1,P)%P
        need(np.array_equal(T @ np.ones(n,dtype=np.int64)%P,np.ones(n,dtype=np.int64)),'T preserves ones')
        # Use signed numerators for the independent T^2 check; no int64 overflow.
        U=(H*a[None,:])@H;need(np.array_equal(U@U,n*n*np.eye(n,dtype=np.int64)),'T involution')
        return T
    cases=[]
    for da,db in ((2,2),(2,4),(4,2),(4,4),(2,6)):
        na,nb=1<<da,1<<db;ta,tb=tmat(da),tmat(db)
        # Verify the entire affine identity on g=0 and every unit coefficient.
        # Outer products of characters keep all modular sums within int64.
        checked=0
        for a in range(na):
            x=np.array([sign(a&u) for u in range(na)],dtype=np.int64)
            tx=ta@x%P;need(np.array_equal(tx,x*sign(q(a,da))%P),'T_A character')
            for b in range(nb):
                y=np.array([sign(b&v) for v in range(nb)],dtype=np.int64)
                ty=tb@y%P;need(np.array_equal(ty,y*sign(q(b,db))%P),'T_B character')
                m0=(1+x[:,None]*y[None,:])%P
                m1=(1-sign(q(a,da)^q(b,db))*x[:,None]*y[None,:])%P
                need(np.array_equal(m1,(1-tx[:,None]*ty[None,:])%P),'affine slice identity')
                # Complement singleton g(0,0)=1 is the equality case.
                if a==b==0:need(np.all(m0==2) and not np.any(m1),'complement equality')
                checked+=1
        cases.append({'D':2+da+db,'plane_dimensions':[da,db],'labels':2*na*nb,
                      'affine_unit_coefficients_checked':checked,'minimum_residual_charged_calls_per_query_lane':2*na*nb})
    # Exhaust support masks, not field coefficients. Every support of a
    # fitting kernel must satisfy both full-support disjunctions.
    examined=admissible=0;minimum=10**9;below=0
    for r0 in range(16):
        for c0 in range(16):
            for r1 in range(16):
                for c1 in range(16):
                    cost=4*sum(x.bit_count() for x in (r0,c0,r1,c1));examined+=1
                    valid=(r1==15 or c0==15) and (c1==15 or r0==15)
                    if valid:admissible+=1;minimum=min(minimum,cost)
                    if cost<32:
                        below+=1;need(not valid,'support below N')
    need(minimum==32,'minimum residual')
    # Non-XOR partition into rank-one charged cliques: no clique may contain
    # a three-edge L in the (a,b) incidence graph; a complement pair cannot
    # share a clique with any third label. Exhaust all 32-label cliques.
    labels=list(range(32));cliques=[]
    def orth(x,y):
        d=x^y
        return d!=0 and ((d>>4)^q(d&3,2)^q((d>>2)&3,2))==1
    def visit(s,remaining):
        if s:
            a={x&3 for x in s};b={(x>>2)&3 for x in s}
            need(len(a)+len(b)>=len(s),'clique incidence bound');cliques.append(len(s))
        for i,x in enumerate(remaining):visit(s+[x],[y for y in remaining[i+1:] if orth(x,y)])
    visit([],labels)
    return {'split_cases':cases,'support_masks_examined':examined,'support_masks_passing_necessary_conditions':admissible,
            'support_masks_below_direct_all_rejected':below,'minimum_weighted_projection_cost_D6':minimum,
            'rank_one_partition_cliques_checked_D6':len(cliques),'clique_sizes':dict(sorted(Counter(cliques).items())),
            'scope':'all fitting XOR-convolution matrices and the declared canonical plane-alignment/group-channel circuit; separate orthogonal-clique partition result only, not arbitrary non-XOR matrices or general Fourier circuits'}


def general_group_rank_certificate():
    """No translation invariance or symmetry needed for the class-channel floor.

    For free edges t+t'=1+q_A(a+a')+q_B(b+b'). Define K_A,K_B by
    the corresponding signs, and T=diag((-1)^t). Every fitting B satisfies
      (K_A * B) + T (K_B * B) T = 2 I,
    where * means entrywise product. Within a destination a-class K_A is
    a single column scaling; within a source b-class K_B is a single row
    scaling. Rank subadditivity gives the full grouped-rank lower bound.
    """
    def q(x,d):return sum(((x>>i)&1)*((x>>(i+1))&1) for i in range(0,d,2))&1
    cases=[];matrices=[]
    for da,db in ((2,2),(2,4),(4,2),(4,4),(2,6)):
        na,nb=1<<da,1<<db;n=2*na*nb
        a=np.arange(n)&(na-1);b=(np.arange(n)>>da)&(nb-1);t=np.arange(n)>>(da+db)
        sa=np.array([sign(q(i,da)) for i in range(na)],dtype=np.int64)
        sb=np.array([sign(q(i,db)) for i in range(nb)],dtype=np.int64)
        ka=sa[a[:,None]^a[None,:]];kb=sb[b[:,None]^b[None,:]]
        st=1-2*(t[:,None]^t[None,:]);phase=ka+st*kb
        # The fitting support is exactly the diagonal and the orthogonal
        # off-diagonal edges. Verify the identity on every allowed entry,
        # including the diagonal constant, over integers before field descent.
        allowed=(phase==0)|np.eye(n,dtype=bool)
        need(np.all(phase[allowed & ~np.eye(n,dtype=bool)]==0),'free sign cancellation')
        need(np.all(phase.diagonal()==2),'diagonal coefficient')
        # Independently build actual norm-one directions and dot products in
        # the global form <(s,t,a,b),(S,T,A,B)>=sS+sT+tS+<a,A>+<b,B>.
        # Label t above is the XOR coordinate, so ordinary t=t+q_A+q_B.
        tt=t^np.array([q(int(x),da) for x in a])^np.array([q(int(x),db) for x in b])
        polar=lambda x,y,d:sum(((x>>i)&1)*((y>>(i+1))&1)+((x>>(i+1))&1)*((y>>i)&1) for i in range(0,d,2))&1
        aa=np.array([[polar(i,j,da) for j in range(na)] for i in range(na)],dtype=np.int64)
        bb=np.array([[polar(i,j,db) for j in range(nb)] for i in range(nb)],dtype=np.int64)
        gram=(1+tt[:,None]+tt[None,:]+aa[a[:,None],a[None,:]]+bb[b[:,None],b[None,:]])%2
        need(np.array_equal(allowed,(gram==0)|np.eye(n,dtype=bool)),'independent binary Gram')
        cases.append({'D':da+db+2,'plane_dimensions':[da,db],'labels':n,'all_pair_coefficients_checked':n*n,
                      'allowed_off_diagonal_entries':int(np.count_nonzero(gram==0)),'group_rank_sum_lower_bound':n})
        if da!=2 or db!=2:continue
        eye=np.eye(n,dtype=np.int64);pc=eye[:,np.arange(n)^(na*nb)];G=(gram==0).astype(np.int64)
        examples={'identity':eye,'dense_rank_seven':(eye-pc+old.INV2*G)%P,'complement_pairs':eye+pc}
        # Arbitrary directed sparse coefficients, non-XOR and asymmetric.
        rng=np.random.default_rng(20261204)
        for i in range(6):
            r=rng.integers(0,P,(n,n),dtype=np.int64);r[(gram!=0)|(rng.integers(0,4,(n,n))>i)]=0
            r[np.diag_indices(n)]=1;examples[f'directed_{i}']=r
        for name,B in examples.items():
            C=(ka*B)%P;E=(st*kb*B)%P
            need(np.array_equal((C+E)%P,2*eye),'general rank identity')
            sr=sum(matrix_rank(B[:,b==c]) for c in range(nb));dr=sum(matrix_rank(B[a==c,:]) for c in range(na))
            rc,re=matrix_rank(C),matrix_rank(E)
            need(rc<=dr and re<=sr and rc+re>=n,'general rank subadditivity')
            matrices.append({'name':name,'rank_B':matrix_rank(B),'source_class_rank_sum':sr,'destination_class_rank_sum':dr,
                             'signed_matrix_ranks':[rc,re],'class_rank_sum':sr+dr})
    need(next(x for x in matrices if x['name']=='complement_pairs')['class_rank_sum']==32,'bound attained')
    return {'general_split_checks':cases,'explicit_D6_matrices':matrices,
            'theorem':'sum_b rank(B[:,class_b]) + sum_a rank(B[class_a,:]) >= N',
            'scope':'arbitrary fitting matrices, including directed or non-XOR, in the existing odd-direction geometry and canonical grouped-channel charged factorization. Not a bound on arbitrary residual address circuits.'}

def main():
    need(np.__version__=='2.3.5','pinned NumPy')
    ap=argparse.ArgumentParser();ap.add_argument('--part',choices=('all','geometry','primitive','persistent','closed','ordinary','second'),default='all');arg=ap.parse_args()
    report={'schema':'finite-fourier-lab/persistent-pencil-v1','base':BASE,'paper':PAPER,'modulus':P,'numpy':np.__version__,'companion_sha256':COMPANION_SHA,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'scope':'Exact synthetic width-one complete arrays and bounded width-two pencil composition; no timing or prover, saving recursion, or cyclic transform. Named movements exclude complete physical traffic. Setup and independent reference work excluded from application ledger.'}
    if arg.part in ('all','geometry'):
        report['geometry']=subset_certificate()
        report['projection_rank_certificate']=projection_rank_certificate()
        report['general_group_rank_certificate']=general_group_rank_certificate()
    if arg.part in ('all','primitive'):
        report['primitive']=[primitive_run(f,20261204) for f in (1,2)]
        report['sparse_primitives']=sparse_primitives()
    cases={'persistent':(20261204,'persistent'),'closed':(20261204,'closed'),'ordinary':(20261204,'ordinary'),'second':(20261205,'persistent')}
    if arg.part=='all':report['runs']=[full_run(*c) for c in cases.values()]
    elif arg.part in cases:report['runs']=[full_run(*cases[arg.part])]
    print(json.dumps(report,indent=2,sort_keys=True))

if __name__=='__main__':main()
