#!/usr/bin/env python3
"""Exact, synthetic BabyBear multi-check repair with spectator-dependent packing.

The executed complete arrays use f=1. The axis/orbit identities are also
checked on every basis vector for widths 1, 2, and 3. No timing claims.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from math import comb
import hashlib
import json
from pathlib import Path
import numpy as np

P = 2013265921
BASE = "f2c1e3095cf7a879971729a9980bc97e6f1d165aadd6bbdf3523cf9832f7c190"
PAPER = "3344da59991ed94f9ba711217b29c1d760badfa6"
CODES = {7: (7, 25, 42), 9: (167, 98, 202, 54)}


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def sign(x):
    return 1 - 2 * (x.bit_count() & 1)


def code(m):
    out = [0]
    for b in CODES[m]:
        out += [x ^ b for x in out]
    need(len(set(out)) == len(out) and max(out) < (1 << m) - 1, "shift code")
    need(not any(x ^ ((1 << m) - 1) in out for x in out), "complement collision")
    return out


def predictor(m, beta, q):
    h = m - 2 * (beta ^ q).bit_count()
    numerator = h**3 - 7*h
    need(numerator % 6 == 0, "integral cubic")
    return sign(beta) * (numerator // 6) * (1 if m == 7 else -1)


def invert(a, setup):
    n = len(a)
    a = [[int(v) % P for v in row] + [int(i == j) for j in range(n)] for i, row in enumerate(a)]
    for j in range(n):
        k = next(i for i in range(j, n) if a[i][j])
        a[j], a[k] = a[k], a[j]
        u = pow(a[j][j], -1, P)
        setup.update(inversions=1,multiplications=2*n)
        a[j] = [x*u % P for x in a[j]]
        for i in range(n):
            if i != j:
                u = a[i][j]
                setup.update(multiplications=2*n,additions=2*n)
                a[i] = [(x-u*y) % P for x,y in zip(a[i], a[j])]
    return [row[n:] for row in a]


def plan(m, r):
    k = m-r
    shifts = code(m)
    R = len(shifts)
    pp = [[predictor(m,b,q) for b in shifts] for q in range(1 << m)]
    J = [tuple(j for j,p in enumerate(row) if (p-sign(q)) % P) for q,row in enumerate(pp)]
    s = max(map(len,J))
    need(s == (1 if m == 7 else 3), "exception count")
    h = [[1]*R]
    setup = Counter()
    for i in range(1,s):
        h.append([v*(b+1)%P for b,v in enumerate(h[-1])]);setup.update(multiplications=R)
    decoder = []; cache = {}
    for q,jj in enumerate(J):
        t = len(jj)
        if jj not in cache:cache[jj] = invert([[h[i][j] for j in jj] for i in range(t)],setup)
        a = cache[jj]
        # Independent basis-column test on every original row, including good rows.
        for b in range(R):
            delta = (sign(q)-pp[q][b]) % P
            residual = [h[i][b]*delta % P for i in range(t)]
            got = {j:sum(a[l][i]*residual[i] for i in range(t)) % P for l,j in enumerate(jj)}
            need(all(got.get(j,0) == (delta if j == b else 0) for j in range(R)), "decoder basis")
        decoder.append(a)
    coeff = np.empty((1 << k,R,1 << r), dtype=np.int64)
    for tau in range(1 << k):
        for b in range(R):
            vals = [pp[tau | (rho << k)][b] for rho in range(1 << r)]
            for t in range(1 << r):
                u = sum(sign(t & rho)*x for rho,x in enumerate(vals))
                need(u % (1 << r) == 0, "integer Walsh coefficients")
                coeff[tau,b,t] = (u // (1 << r)) % P
            need(all(sum(int(coeff[tau,b,t])*sign(t & rho) for t in range(1 << r)) % P == vals[rho] % P
                     for rho in range(1 << r)), "conditional predictor coefficients")
    return shifts,J,h,decoder,coeff,{"vandermonde_setup":dict(setup),"distinct_exception_sets":len(cache),"integer_control_tables_excluded":True,"independent_basis_checks_excluded":True}


class Program:
    def __init__(self,m,f=1):
        self.m,self.f,self.w = m,f,1<<f
        self.n = 1 << (2*m*f)
        self.addr = np.arange(self.n,dtype=np.int64)
        self.mask = self.w-1
        self.ledger = defaultdict(Counter)
        self.phase = "setup"
        self.lo,self.hi,self.neg,self.swap,self.xfib = [],[],[],[],[]
        for j in range(m):
            sh = 2*f*j
            x,z = (self.addr >> sh)&self.mask,(self.addr >> (sh+f))&self.mask
            dest = self.addr ^ (x << (sh+f))
            lo = self.addr[self.addr < dest]
            self.lo.append(lo); self.hi.append(dest[lo])
            self.neg.append(np.array([bool((int(a)&int(b)).bit_count()&1) for a,b in zip(x,z)]))
            self.swap.append(self.addr ^ ((x^z)<<sh) ^ ((x^z)<<(sh+f)))
            self.xfib.append(self.addr[x==0,None] | (np.arange(self.w,dtype=np.int64)<<sh)[None,:])
        self.inv2,self.invw = pow(2,-1,P),pow(self.w,-1,P)

    def tick(self,**kw):
        self.ledger[self.phase].update(kw)

    def add(self,a,b):
        need(a.shape==b.shape,"add shape")
        self.tick(additions=a.size)
        return (a+b)%P

    def sub(self,a,b):
        need(a.shape==b.shape,"sub shape")
        self.tick(additions=a.size)
        return (a-b)%P

    def scale(self,a,c):
        self.tick(multiplications=a.size)
        return a*c%P

    def flip(self,a,neg):
        self.tick(negations=a.shape[0]*int(np.count_nonzero(neg)))
        a[:,neg]=(-a[:,neg])%P

    def walsh_axis(self,a,bit):
        # One width-f call per row, on all its fibers.
        self.tick(child_calls=a.shape[0],axis_fibers=a.size//self.w)
        for b in range(bit,bit+self.f):
            v=a.reshape(-1,2,1<<b)
            l,vv=v[:,0,:].copy(),v[:,1,:].copy()
            v[:,0,:]=(l+vv)%P; v[:,1,:]=(l-vv)%P
            self.tick(additions=a.size)

    def orbit(self,a,j,inverse=False,live=None):
        lo,hi=self.lo[j],self.hi[j]
        if live is None:
            u,v=a[:,lo].copy(),a[:,hi].copy()
            n=u.size
            a[:,lo]=(u+v)%P; a[:,hi]=(u-v)%P
            self.tick(additions=2*n,orbit_butterflies=n)
            if inverse:
                a[:,lo]=a[:,lo]*self.inv2%P; a[:,hi]=a[:,hi]*self.inv2%P
                self.tick(multiplications=2*n)
        else:
            need(inverse,"sparse inverse only")
            rows,ii=np.nonzero(live[:,lo]|live[:,hi])
            u,v=a[rows,lo[ii]].copy(),a[rows,hi[ii]].copy()
            a[rows,lo[ii]]=((u+v)%P)*self.inv2%P
            a[rows,hi[ii]]=((u-v)%P)*self.inv2%P
            live[rows,lo[ii]]=True; live[rows,hi[ii]]=True
            self.tick(additions=2*len(ii),multiplications=2*len(ii),orbit_butterflies=len(ii))

    def enter(self,a,j):
        self.walsh_axis(a,2*self.f*j)
        self.orbit(a,j)

    def leave_dense(self,a,j):
        self.orbit(a,j,True)
        self.walsh_axis(a,2*self.f*j)

    def leave_packed(self,a,live,j):
        # Structural support, independent of all field values. Inactive fibers
        # are known zero. Pack live X-axis fibers into full child-call rows.
        self.orbit(a,j,True,live)
        idx=self.xfib[j]
        rows,fib=np.nonzero(live[:,idx].any(axis=2))
        capacity=self.n//self.w
        calls=(len(fib)+capacity-1)//capacity
        for start in range(0,len(fib),capacity):
            end=min(start+capacity,len(fib)); rr,ff=rows[start:end],fib[start:end]
            v=np.zeros((capacity,self.w),dtype=np.int64)
            v[:end-start]=a[rr[:,None],idx[ff]]
            # Explicit padding is transformed too, with the same charged size.
            self.walsh_axis(v.reshape(1,self.n),0)
            a[rr[:,None],idx[ff]]=v[:end-start]
            live[rr[:,None],idx[ff]]=True
            self.tick(packed_fibers=end-start,padding_fibers=capacity-(end-start),
                      packed_gather_scatter_entries=2*(end-start)*self.w,zero_filled_entries=self.n)
        return {"axis":j,"active_fibers":len(fib),"capacity":capacity,"child_calls":calls}

    def pair(self,a,j):
        v=a.copy()
        self.flip(v,self.neg[j]); self.walsh_axis(v,2*self.f*j); self.walsh_axis(v,2*self.f*j+self.f)
        v=v[:,self.swap[j]]; self.tick(permuted_entries=v.size)
        self.flip(v,self.neg[j]); return self.scale(v,self.invw)

    def pattern(self):
        # The negative eigenspace is the upper member of a size-two orbit.
        q=np.zeros(self.n,dtype=np.int64)
        for j,hi in enumerate(self.hi): q[hi]|=1<<j
        return q

    def wrap(self,a):
        neg=np.logical_xor.reduce(self.neg)
        self.flip(a,neg)
        return a

    def unwrap(self,a,k):
        # Exchange each pair, recover unnormalized Walsh. Dense selected
        # inverse leaves H_X unnormalized; absorb its scale here.
        perm=self.addr.copy()
        for j in range(self.m): perm ^= self.swap[j]^self.addr
        a=a[:,perm]; self.tick(permuted_entries=a.size)
        self.wrap(a)
        return self.scale(a,pow(self.w,self.m-k,P))


def direct(a):
    a=a.copy()
    for b in range(a.shape[1].bit_length()-1):
        v=a.reshape(-1,2,1<<b); l,r=v[:,0,:].copy(),v[:,1,:].copy()
        v[:,0,:]=(l+r)%P;v[:,1,:]=(l-r)%P
    return a


def primitive_tests():
    counts={}
    for f in (1,2,3):
        p=Program(1,f); w=p.w; n=p.n
        a=np.eye(n,dtype=np.int64)
        # Dense independent convolution formula, input rows are basis vectors.
        expect=np.empty((n,n),dtype=np.int64)
        for i in range(n):
            x,z=i&(w-1),i>>f
            for j in range(n):
                s,t=j&(w-1),j>>f
                expect[i,j]=sign((x^s)&(t^z))*p.invw%P
        need(np.array_equal(p.pair(a,0),expect),"pair dense oracle")
        b=a.copy();p.enter(b,0)
        c=expect.copy();p.enter(c,0)
        need(np.array_equal(c,b*np.where(p.pattern()==0,1,P-1)[None,:]%P),"conditional eigenspace")
        p.leave_dense(b,0);need(np.array_equal(b,a*w%P),"dense inverse")
        # Test arbitrary structurally sparse spectral rows including a zero row.
        sparse=np.zeros((n+1,n),dtype=np.int64);sparse[:n]=a
        live=sparse!=0; dense=sparse.copy();p.leave_dense(dense,0)
        p.leave_packed(sparse,live,0)
        need(np.array_equal(dense,sparse),"packed inverse")
        counts[str(f)]=n
    return counts


def support_budget(m,r,J,f):
    w=1<<f; plus=(w*w+w)//2;minus=(w*w-w)//2
    sets=[sum(1<<b for b in q) for q in J]
    rows=[]
    for j in range(m-1,m-r-1,-1):
        sets=[sets[i]|sets[i+(1<<j)] for i in range(1<<j)]
        # Undoing the orbit then X Walsh expands each possibly live sign
        # to every output pair coordinate. Earlier undone axes are spectators.
        v=sum(plus**(j-i.bit_count())*minus**i.bit_count()*q.bit_count() for i,q in enumerate(sets))
        d=w**(2*j)
        rows.append({"axis":j,"active_row_equivalents_numerator":str(v),"denominator":str(d),"child_calls":(v+d-1)//d})
    return rows


def uniform_budget(m,r,J):
    """Power-basis expansion in u=1/w, with exact interval certificates.

    u is in (0,1/2]. This establishes constant packed ceilings for ALL
    positive child widths, not just the sampled widths in the raw report.
    """
    sets=[sum(1<<b for b in q) for q in J];out=[]
    for j in range(m-1,m-r-1,-1):
        sets=[sets[i]|sets[i+(1<<j)] for i in range(1<<j)]
        by_weight=Counter()
        for i,mask in enumerate(sets):by_weight[i.bit_count()]+=mask.bit_count()
        c=[Fraction(0) for _ in range(j+1)]
        for h,v in by_weight.items():
            for a in range(j-h+1):
                for b in range(h+1):
                    c[a+b]+=Fraction(v*comb(j-h,a)*comb(h,b)*(-1)**b,1<<j)
        lower=c[0]+sum(x*Fraction(1,2)**i for i,x in enumerate(c) if i and x<0)
        upper=c[0]+sum(x*Fraction(1,2)**i for i,x in enumerate(c) if i and x>0)
        ceiling=-(-upper.numerator//upper.denominator)
        # Strictness at a limiting integer lower bound: u is never zero.
        strict=lower>ceiling-1 or (lower==ceiling-1 and all(x>=0 for x in c[1:]) and any(c[1:]))
        need(strict and upper<=ceiling,"uniform ceiling certificate")
        need(ceiling==support_budget(m,r,J,1)[len(out)]["child_calls"],"uniform versus executed")
        out.append({"axis":j,"power_coefficients":[str(x) for x in c],"lower":str(lower),"upper":str(upper),"ceiling":ceiling})
    return out


def cubic_rank_certificate():
    # Quotient complement by fixing the last sign positive. Seven characters
    # (1, q0*q1, ..., q0*q6) have distinct pairwise products of degree two.
    # For E=I-zP, the Fourier support excludes every nonconstant degree-two
    # character when P is odd of degree <=3. Hence the moment is I_7 tensor I_W.
    # The odd seven-term inner products cannot vanish in BabyBear. Equality
    # in the moment rank bound would force disjoint images in W dimensions.
    masks=[0]+[1|(1<<j) for j in range(1,7)]
    need(len(set(masks))==7,"moment character count")
    need(all((a^b).bit_count()==2 for a in masks for b in masks if a!=b),"moment degrees")
    h=[[sign(q&a) for a in masks] for q in range(64)]
    need(len(set(map(tuple,h)))==64,"quotient characters")
    dots={sum(a*b for a,b in zip(x,y)) for x in h for y in h}
    need(all(v%P for v in dots),"nonorthogonal character vectors")
    need(all(sum(row[i]*row[j] for row in h)==64*int(i==j) for i in range(7) for j in range(7)),"orthogonal columns")
    # Explicit moment for every allowed odd monomial of the predictor.
    for term in range(128):
        if term.bit_count() not in (1,3):continue
        for a in masks:
            for b in masks:
                need(sum(sign(q&(127^term^a^b)) for q in range(64))==0,"vanishing moment")
    return {"quotient_patterns":64,"characters":masks,"row_dot_values":sorted(dots),
            "matrix_error_rank_sum_strictly_greater_than":"7*W",
            "max_rank_lower_bound_for_batch":{str(W):7*W//64+1 for W in range(8,65,8)},
            "scalar_exception_pairs_lower_bound":8,"scope":"odd total-degree-at-most-three matrix predictors in seven independent signs; no address-dependent coefficient or spectral-table gates"}


def run(m,r,seed):
    shifts,J,H,D,coef,setup=plan(m,r)
    p=Program(m);k=m-r;R=len(shifts);s=len(H);n=p.n
    x=np.random.default_rng(seed).integers(0,P,(R,n),dtype=np.int64)
    original=hashlib.sha256(x.astype('<u4').tobytes()).hexdigest()
    a=x.copy();q=p.pattern();tau=q&((1<<k)-1)
    p.phase="selected_basis_entry";p.wrap(a)
    for j in range(k):p.enter(a,j)
    # Conditional polynomial in the r unresolved pair signs. Cache subsets
    # of the first r-1 operators, then apply the last operator once to a
    # linear combination. This uses 2**(r-1) ordinary pair calls per row.
    p.phase="predictor";mon=[a]
    for j in range(r-1):mon += [p.pair(t,k+j) for t in mon]
    v=[]
    for part in range(2):
        acc=np.zeros_like(a);p.tick(zero_filled_entries=acc.size)
        for t,z0 in enumerate(mon):
            c=coef[tau,:,t+(part<<(r-1))].T
            acc=p.add(acc,p.scale(z0,c))
        v.append(acc)
    pred=p.add(v[0],p.pair(v[1],m-1));del mon,v
    p.phase="check_rows";checks=[]
    for src in (a,pred):
        w=np.zeros((s,n),dtype=np.int64);p.tick(zero_filled_entries=w.size)
        for i in range(s):
            for b in range(R):w[i:i+1]=p.add(w[i:i+1],p.scale(src[b:b+1],H[i][b]))
        checks.append(w)
    p.phase="check_spectral_entry"
    for c in checks:
        for j in range(k,m):p.enter(c,j)
    p.phase="spectral_decoder"
    residual=p.sub(p.scale(checks[0],np.where(np.array([sign(i) for i in range(1<<m)])[q]==1,1,P-1)[None,:]),checks[1]);del checks
    correction=np.zeros_like(a);live=np.zeros_like(a,dtype=bool);p.tick(zero_filled_entries=correction.size)
    for pattern,jj in enumerate(J):
        if not jj:continue
        inds=np.flatnonzero(q==pattern)
        t=len(jj)
        for l,b in enumerate(jj):
            acc=np.zeros((1,len(inds)),dtype=np.int64);p.tick(zero_filled_entries=acc.size)
            for i in range(t):acc=p.add(acc,p.scale(residual[i:i+1,inds],D[pattern][l][i]))
            correction[b,inds]=acc[0];live[b,inds]=True
    del residual
    # The dense inverse is an independently executed same-input comparator.
    dense=correction.copy();p.phase="dense_decoder_inverse_control"
    for j in reversed(range(k,m)):p.leave_dense(dense,j)
    dense=p.scale(dense,pow(p.invw,r,P))
    p.phase="packed_decoder_inverse";packed=[]
    for j in reversed(range(k,m)):packed.append(p.leave_packed(correction,live,j))
    # Both inverse schemes normalize only once after all remaining H_X calls.
    correction[live]=p.scale(correction[live],pow(p.invw,r,P))
    need(np.array_equal(correction,dense),"packed versus dense correction");del dense,live
    theoretical=support_budget(m,r,J,1)
    need([z["child_calls"] for z in packed]==[z["child_calls"] for z in theoretical],"packing ceiling")
    p.phase="final_output";out=p.add(pred,correction);del pred,correction,a
    for j in reversed(range(k)):p.leave_dense(out,j)
    out=p.unwrap(out,k)
    ref=direct(x);need(np.array_equal(out,ref),"full direct Walsh oracle")
    need(original==hashlib.sha256(x.astype('<u4').tobytes()).hexdigest(),"input mutation")
    led={name:dict(cnt) for name,cnt in p.ledger.items() if name!="setup"}
    total=Counter()
    for name,cnt in led.items():
        if name!="dense_decoder_inverse_control":total.update(cnt)
    dense_total=total.copy();dense_total.subtract(led["packed_decoder_inverse"]);dense_total.update(led["dense_decoder_inverse_control"])
    direct_calls=2*m*R
    # Count logical field arithmetic, including padding; controls are separate.
    ops=lambda d:sum(d.get(t,0) for t in ("additions","multiplications","negations"))
    need(total["child_calls"]==2*k*R+2*(1<<(r-1))*R+2*s*r+sum(z["child_calls"] for z in packed),"total calls")
    return {"m":m,"unresolved_pairs":r,"selected_pairs":k,"shift_basis":CODES[m],"rows":R,"checks":s,
            "exceptions_histogram":dict(sorted(Counter(map(len,J)).items())),"seed":seed,"row_entries":n,"exact_output_entries":R*n,
            "output_sha256":hashlib.sha256(out.astype('<u4').tobytes()).hexdigest(),"dense_correction_exact":True,
            "packed_inverse":packed,"uniform_support_budget":uniform_budget(m,r,J),"plan_setup":setup,"support_budget_widths":{str(f):support_budget(m,r,J,f) for f in (1,2,3,8,16)},
            "stage_counts":led,"packed_application_counts":dict(total),"dense_application_counts":dict(dense_total),
            "packed_field_ops":ops(total),"dense_field_ops":ops(dense_total),"direct_child_calls":direct_calls,
            "direct_field_additions":R*n*2*m,"strict_saving":total["child_calls"]<direct_calls}


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--quick',action='store_true');args=ap.parse_args()
    need(__debug__,"run without -O")
    cases=[(7,1,20261204),(7,2,20261204),(7,3,20261204),(9,1,20261204),(9,2,20261204),(9,3,20261204),(9,3,20261205)]
    if args.quick:cases=cases[:1]
    report={"schema":"finite-fourier-lab/packed-repair-v1","base":BASE,"paper":PAPER,"modulus":P,"numpy":np.__version__,
            "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),"primitive_basis_vectors_per_width":primitive_tests(),"cubic_rank_certificate":cubic_rank_certificate(),
            "scope":"Complete synthetic Walsh arrays at width one; primitive oracles at widths one through three; no timing, recursion, cyclic NTT or prover claim. Vandermonde setup arithmetic is recorded separately; integer planning and independent verification are excluded from application arithmetic. Movement counters are named packing/permutation/zero-fill only, not complete traffic or peak RSS.",
            "runs":[run(*c) for c in cases]}
    print(json.dumps(report,indent=2,sort_keys=True))


if __name__=='__main__':main()
