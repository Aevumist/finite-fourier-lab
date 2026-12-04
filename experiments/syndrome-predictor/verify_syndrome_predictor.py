#!/usr/bin/env python3
"""Fano/simplex predictor, row-frequency factorization and conditional packing.

Public BabyBear synthetic inputs. Full arrays f=1; packed pair checks f=1..4.
No wall-clock or proving-time claim.
"""
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
import numpy as np

P=2013265921
M,W=7,8
FULL=(1<<M)-1
BASE='e7ed3e0fe8d47df2cb0a26a364ed5b0c619eee8d604b8a6ffcb958fc373547c0'
PAPER='3344da59991ed94f9ba711217b29c1d760badfa6'
COMPANION_SHA='9cb9544b29b11fa2754876fa3efbb5458f775627baf8e0e033adcd7c096794a9'

def need(ok,msg):
    if not ok: raise RuntimeError(msg)

def load_companion():
    path=Path(__file__).resolve().parent.parent/'packed-repair'/'verify_packed_repair.py'
    need(hashlib.sha256(path.read_bytes()).hexdigest()==COMPANION_SHA,'companion mismatch')
    spec=importlib.util.spec_from_file_location('packed_repair',path)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod

old=load_companion()

def sign(x):return 1-2*(int(x).bit_count()&1)

def syndrome(q):
    t=0
    for j in range(M):
        if q>>j&1:t^=j+1
    return t

C=tuple(sum((1<<j) for j in range(M) if (a&(j+1)).bit_count()&1) for a in range(W))
L=tuple(FULL^c for c in C)

def predictor(q,b):return -sum(sign(a&b)*sign(q&L[a]) for a in range(1,W))

def certificates():
    need(C[0]==0 and len(set(C))==W,'simplex code')
    need(all(c.bit_count()==4 for c in C[1:]),'simplex weight')
    need(all(C[a^b]==C[a]^C[b] for a in range(W) for b in range(W)),'linearity')
    need(all(x.bit_count()==3 for x in L[1:]),'Fano lines')
    need(all((L[a]&L[b]).bit_count()==1 for a in range(1,W) for b in range(a+1,W)),'Fano intersections')
    need(all(sum(bool(l&(1<<j)) for l in L[1:])==3 for j in range(M)),'Fano incidence')
    h=np.array([[sign(a&b) for b in range(W)] for a in range(W)],dtype=np.int64)
    need(np.array_equal(h@h,W*np.eye(W,dtype=np.int64)),'row Walsh')
    hist=Counter(); checks=0
    for q in range(1<<M):
        z=sign(q); b=syndrome(q);v=np.array([sign(q&c) for c in C],dtype=np.int64)
        p=np.array([predictor(q,i) for i in range(W)],dtype=np.int64)
        need(all(int(p[i])==z*(1-W*int(i==b)) for i in range(W)),'constant-defect predictor')
        need(np.array_equal(h @ np.diag(p) @ h,W*z*(np.eye(W,dtype=np.int64)-np.outer(v,v))),'row-frequency factor')
        need(np.array_equal(np.diag(z*v)@(np.eye(W,dtype=np.int64)-np.ones((W,W),dtype=np.int64))@np.diag(v),z*(np.eye(W,dtype=np.int64)-np.outer(v,v))),'diagonal product factorization')
        for i in range(W):
            # All independent row basis inputs, exact predictor and rank-one repair.
            x=np.eye(W,dtype=np.int64)[:,i];u=v*(h@x);g=u.sum();c=z*v*(u-g);cor=z*v*g
            need(np.array_equal(h@(c+cor),W*z*x),'factorized repair basis')
            checks+=1
        hist.update(predictor(q,i)*z for i in range(W))
    # Plotkin's pairwise-distance argument applies even to nonlinear
    # sets of distinct character masks. Each column contributes at most
    # floor(W^2/4) to the sum of pairwise Hamming distances.
    distances=[(a^b).bit_count() for i,a in enumerate(C) for b in C[i+1:]]
    need(sum(distances)==M*(W*W//4),'character-code distance bound equality')
    need(min(distances)==4,'minimum distance')
    # Any character-code rank-one construction with R modes has R-1
    # distinct nonconstant characters; each is a predictor monomial after F.
    return {'simplex_masks':C,'Fano_line_masks':L[1:],'predictor_monomials':7,
            'previous_symmetric_cubic_monomials':42,'exception_ratio_histogram':dict(sorted(hist.items())),
            'pattern_row_basis_checks':checks,'character_code_degree_lower_bound':3,
            'pairwise_distance_sum':sum(distances),'degree_bound_scope':'distinct binary character masks, constant diagonal-one rank-one error; choose(R,2)*(m-d) <= m*floor(R^2/4)' }

class Program(old.Program):
    def signed(self,a,s):
        """Apply a public sign array, count only performed negations."""
        b=np.broadcast_to(np.asarray(s),a.shape)
        need(np.all((b==1)|(b==-1)),'sign')
        out=a.copy();mask=b==-1;out[mask]=(-out[mask])%P
        self.tick(negations=int(mask.sum()));return out
    def pair_shear(self,a,j):
        # K_j = w^-1 H_X P_j H_X, P_j is the controlled XOR permutation.
        v=a.copy();self.walsh_axis(v,2*self.f*j)
        sh=2*self.f*j;x=(self.addr>>sh)&self.mask
        v=v[:,self.addr^(x<<(sh+self.f))].copy(order="C");self.tick(permuted_entries=v.size)
        self.walsh_axis(v,sh);return self.scale(v,self.invw)
    def product(self,a,mask):
        for j in range(self.m):
            if mask>>j&1:a=self.pair_shear(a,j)
        return a
    def row_walsh(self,a):
        a=a.copy()
        for k in (1,2,4):
            for b in range(0,W,2*k):
                u=a[b:b+k].copy();v=a[b+k:b+2*k].copy()
                a[b:b+k]=self.add(u,v);a[b+k:b+2*k]=self.sub(u,v)
        return a
    def row_sum(self,a):
        acc=a[0:1].copy()
        for j in range(1,len(a)):acc=self.add(acc,a[j:j+1])
        return acc

# A fixed shared tree for the seven Fano lines and full mask. The three
# points of one line meet every line. Compute three singleton prefixes;
# use two further steps per line, sharing duplicate prefixes if present.
# Extend one line by the remaining four points to obtain the full mask.
def repair_tree():
    targets=set(L);done={0};edges=[]
    def ensure(start,end):
        need(start in done and start&end==start,'tree start')
        for j in range(M):
            if end>>j&1 and not start>>j&1:
                dst=start^(1<<j)
                if dst not in done:edges.append((start,j,dst));done.add(dst)
                start=dst
    hit=L[1]
    for j in range(M):
        if hit>>j&1:ensure(0,1<<j)
    for target in L[1:]:
        common=target&hit;need(common,'hitting line')
        ensure(common&-common,target)
    ensure(L[1],FULL)
    need(targets<=done,'repair tree cover')
    return edges


def digest(a):return hashlib.sha256(a.astype('<u4').tobytes()).hexdigest()

def report(p,x,out,seed,kind,extra,expected_calls):
    ref=old.direct(x);need(np.array_equal(out,ref),'independent full Walsh oracle')
    need(extra.pop('original_digest')==digest(x),'input mutation')
    total=Counter();stages={}
    for phase,c in p.ledger.items():
        if phase.startswith('oracle') or phase=='setup':continue
        stages[phase]=dict(c);total.update(c)
    need(total['child_calls']==expected_calls,'complete call budget')
    return {'strategy':kind,'seed':seed,'rows':W,'row_entries':p.n,'exact_output_entries':out.size,
            'output_sha256':digest(out),'child_calls':total['child_calls'],'direct_child_calls':2*M*W,
            'field_operations':sum(total[k] for k in ('additions','multiplications','negations')),
            'direct_field_additions':2*M*x.size,'stage_counts':stages,'application_counts':dict(total),
            'strict_saving':total['child_calls']<2*M*W,**extra}


def factorized(seed):
    p=Program(M);x=np.random.default_rng(seed).integers(0,P,(W,p.n),dtype=np.int64);orig=digest(x)
    p.phase='wrapper';a=p.wrap(x.copy());p.phase='row_frequency_entry';h=p.row_walsh(a)
    p.phase='factorized_predictor';t=np.vstack([p.product(h[j:j+1],C[j]) for j in range(W)])
    g=p.row_sum(t);pred=np.vstack([p.product(p.sub(t[j:j+1],g),L[j]) for j in range(W)])
    # Independent full eigenbasis oracle for the *prediction*, not only F.
    p.phase='oracle_predictor';pa=p.scale(p.row_walsh(pred),pow(W,-1,P));ae=a.copy()
    for j in range(M):p.enter(ae,j);p.enter(pa,j)
    table=np.array([[predictor(q,b)%P for q in range(1<<M)] for b in range(W)],dtype=np.int64)
    need(np.array_equal(pa,ae*table[:,p.pattern()]%P),'independent spectral predictor oracle')
    del pa,ae,table
    p.phase='shared_repair_tree';nodes={0:g};edges=repair_tree()
    for src,j,dst in edges:nodes[dst]=p.pair_shear(nodes[src],j)
    out=p.add(pred,np.vstack([nodes[l] for l in L]));p.phase='row_frequency_exit';out=p.scale(p.row_walsh(out),pow(W,-1,P))
    p.phase='wrapper';out=p.unwrap(out,0)
    return report(p,x,out,seed,'Fano_cubic_factorized',{'original_digest':orig,'predictor_oracle_entries':x.size,'repair_tree_edges':edges,
            'repair_tree_pair_calls':len(edges),'predictor_pair_calls':M*W,'repair_is_not_independent_original_transform':True,
            'named_field_payload_upper_bound_entries':(6*W+1+len(edges))*p.n,
            'setup_field_inversions':3,'setup_normalization_power_multiplications':4},2*M*W+2*len(edges))


def conditional_core(p,a,q_known,j):
    """One unresolved pair, each spectator has exactly two possible errors.

    a: W rows in the selected eigenbasis. q_known is the public sign pattern
    on every spectator coordinate. The unresolved pair is the last pair.
    """
    need(j==p.m-1,'last pair layout'); w=p.w; s=p.n//(w*w)
    # Last pair occupies the high address bits. The same spectator signs
    # hold at every coordinate of this pair.
    known=np.asarray(q_known,dtype=np.int64);need(known.shape==(s,),'known shape')
    plus=np.array([syndrome(int(q)) for q in known],dtype=np.int64)
    minus=plus^(j+1);t=np.array([sign(int(q)) for q in known],dtype=np.int64)
    need(np.all(plus!=minus),'two distinct exceptional rows')
    aa=a.reshape(W,w*w,s).transpose(0,2,1)
    ii=np.arange(s);active=np.zeros((W,s),dtype=bool);active[plus,ii]=True;active[minus,ii]=True
    rr,ss=np.nonzero(~active);need(len(rr)==(W-2)*s,'packing volume')
    # Pack exactly six full rows, using all spectator fibers; no padding.
    packed=aa[rr,ss].reshape(W-2,s,w*w).transpose(0,2,1).copy().reshape(W-2,p.n)
    p.phase='packed_predictor';p.tick(packed_gather_scatter_entries=2*packed.size)
    good=p.pair_shear(packed,j).reshape(W-2,w*w,s).transpose(0,2,1).reshape(-1,w*w)
    pred=np.empty_like(aa);pred[rr,ss]=p.signed(good,t[ss,None]);
    pred[plus,ii]=p.signed(aa[plus,ii],-t[:,None]);pred[minus,ii]=p.signed(aa[minus,ii],t[:,None])
    # Active rows get constant predictors: + branch's exception predicts
    # the - branch's correct value, and conversely. Exactly one error
    # with ratio -1 at every spectral coordinate. Inactive rows are exact.
    p.phase='joint_check_repair';hp=p.add(pred[plus,ii],pred[minus,ii]);hx=p.add(aa[plus,ii],aa[minus,ii]);
    # Compute K hx and K hp together (two pair applications). K R follows
    # without another kernel because K^2=I. No independent original row
    # is transformed by this aggregate check.
    packed_checks=np.stack([hx.T,hp.T]).copy().reshape(2,p.n)
    check=p.pair_shear(packed_checks,j).reshape(2,w*w,s).transpose(0,2,1)
    residual=p.sub(p.signed(check[0],t[:,None]),hp)
    k_residual=p.sub(p.signed(hx,t[:,None]),check[1])
    pred[plus,ii]=p.add(pred[plus,ii],p.scale(p.add(residual,k_residual),p.inv2))
    pred[minus,ii]=p.add(pred[minus,ii],p.scale(p.sub(residual,k_residual),p.inv2))
    return pred.transpose(0,2,1).copy().reshape(W,p.n)


def conditional(seed):
    p=Program(M);x=np.random.default_rng(seed).integers(0,P,(W,p.n),dtype=np.int64);orig=digest(x)
    p.phase='selected_basis_entry';a=p.wrap(x.copy())
    for j in range(M-1):p.enter(a,j)
    s=p.n//(p.w*p.w);q=p.pattern()[:s];need(np.all(q<64),'spectator signs')
    out=conditional_core(p,a,q,M-1)
    # Independent ordinary target on the same partially converted input.
    p.phase='oracle_conditional';expect=p.pair(a,M-1);expect=p.signed(expect,np.array([sign(v) for v in p.pattern()&63])[None,:]);need(np.array_equal(out,expect),'conditional target oracle')
    p.phase='selected_basis_exit'
    for j in reversed(range(M-1)):p.leave_dense(out,j)
    out=p.unwrap(out,M-1)
    return report(p,x,out,seed,'conditional_rank_deficit_fused_check',{'original_digest':orig,'conditional_oracle_entries':x.size,
            'possible_exception_rows_per_spectator':2,'predictor_child_calls':2*(W-2),'check_and_repair_child_calls':4,
            'no_padding':True,'packed_predictor_input_entries':(W-2)*p.n,'packed_check_input_entries':2*p.n,
            'setup_field_inversions':2,'setup_normalization_power_multiplications':0,'predictor_note':'Conditional defect -2, not the global cubic coefficient -8; requires selected spectator eigenbasis.'},2*M*W)


def pair_width_checks():
    out={}
    # Test the shear identity on every basis vector at widths 1..3, then
    # test full active/inactive packed core on 2-pair arrays at widths 1..4.
    # Spectator signs here are arbitrary public patterns; no full m=7 large
    # array is allocated. The uniform proof uses only the slice counts.
    for f in (1,2,3,4):
        p=Program(1,f);n=p.n
        if f<=3:
            x=np.eye(n,dtype=np.int64);need(np.array_equal(p.pair_shear(x,0),p.pair(x,0)),'shear pair basis')
        p=Program(2,f);s=p.n//(p.w*p.w);rng=np.random.default_rng(20261204+f);a=rng.integers(0,P,(W,p.n),dtype=np.int64)
        # conditional_core flips syndrome by j+1 for the local unresolved
        # pair. This arbitrary known pattern is restricted to other columns.
        q=rng.integers(0,128,s,dtype=np.int64)&~(1<<1)
        got=conditional_core(p,a,q,1);p.phase='oracle_core';expect=p.pair(a,1);sg=np.tile(np.array([sign(v) for v in q]),p.w*p.w)
        need(np.array_equal(got,p.signed(expect,sg[None,:])),'packed core width oracle')
        need(p.ledger['packed_predictor']['child_calls']==12 and p.ledger['joint_check_repair']['child_calls']==4,'width budget')
        out[str(f)]={'pair_basis_vectors':n if f<=3 else 0,'packed_core_exact_entries':got.size,'predictor_child_calls':12,'check_repair_child_calls':4}
    return out


def rank(a):
    a=[[int(x)%P for x in row] for row in a];r=0
    for j in range(len(a[0])):
        k=next((i for i in range(r,len(a)) if a[i][j]),None)
        if k is None:continue
        a[r],a[k]=a[k],a[r];inv=pow(a[r][j],-1,P)
        a[r]=[x*inv%P for x in a[r]]
        for i in range(r+1,len(a)):
            v=a[i][j];a[i]=[(x-v*y)%P for x,y in zip(a[i],a[r])]
        r+=1
        if r==len(a):break
    return r


def conditional_rank_certificate():
    # Exact saturation of the unresolved-query sign-difference bound.
    # Independently check the entire 64-pattern spectator table and both
    # unresolved signs, using full W-by-W transfer matrices.
    I=np.eye(W,dtype=np.int64);hist=Counter()
    for known in range(64):
        t=sign(known);b=syndrome(known);c=b^7
        A=np.zeros((W,W),dtype=np.int64);A[b,b]=-t;A[c,c]=t
        B=t*I.copy();B[b,b]=B[c,c]=0
        H=np.vstack([I[b]+I[c],t*(I[c]-I[b])]);L=I[:,[b,c]]
        errs=[]
        for i,k in enumerate((1,-1)):
            E=t*k*I-A-k*B
            T=np.zeros((2,2),dtype=np.int64);T[i]=[t*k,-1]
            need(np.array_equal(E,L@T@H),'exact conditional rank repair')
            need(rank(E)==1,'one exceptional mode')
            errs.append(E)
        need(rank(B)==W-2 and rank(H)==rank(L)==2,'rank-deficit channel dimensions')
        need(rank(errs[0]-errs[1])==W-rank(B),'saturated sign difference')
        hist.update([(rank(B),rank(errs[0]),rank(errs[1]),rank(errs[0]-errs[1]))])
    return {'spectator_patterns':64,'full_transfer_matrices':128,
            'rank_tuple_order':['predictor_K_coefficient','error_plus','error_minus','error_difference'],
            'rank_tuple_histogram':{','.join(map(str,k)):v for k,v in hist.items()},
            'forward_check_rank':2,'inverse_check_rank':2,'unresolved_child_calls':16,
            'scope':'exact saturation for this one-unresolved-pair conditional predictor; general closed-visit bound is the rank telescoping proof in README'}


def main():
    need(__debug__,'run without -O')
    result={'schema':'finite-fourier-lab/syndrome-predictor-v1','base':BASE,'paper':PAPER,'modulus':P,'numpy':np.__version__,
      'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'companion_sha256':COMPANION_SHA,
      'spectral_certificates':certificates(),'conditional_rank_certificate':conditional_rank_certificate(),'width_checks':pair_width_checks(),
      'scope':'Full independent Walsh arrays at width one; small packed core widths 1..4; exact logical application operations and named movements; no timing, RSS, cyclic NTT, saving recursion or prover qualification.',
      'runs':[fn(seed) for fn in (factorized,conditional) for seed in (20261204,20261205)]}
    print(json.dumps(result,sort_keys=True,indent=2))
if __name__=='__main__':main()
