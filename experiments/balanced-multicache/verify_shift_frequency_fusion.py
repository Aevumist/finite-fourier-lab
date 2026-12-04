#!/usr/bin/env python3
"""Three-query shift-frequency block fusion, exact public synthetic experiment.

Use the unchanged balanced multicache geometry. The row Walsh transform
separates the zero character from the three nonzero characters. Only the
cross terms between nonzero characters use the routed pencil. A rank-one
inverse repairs those outputs without a separate aggregate or full check.
No timing claim.
"""
from collections import Counter
import hashlib
import json
from pathlib import Path
import numpy as np
from verify_multicache import P, INV2, M, R, D, A, N, LABELS, INDEX, PAPER, geometry, projector_terms, require, walsh, digest
from verify_multicache_structured import StructuredProgram

BASE = '65d8e5c7978c4e31f0af0806fbbf65073e9b6396a0323d548e969a914ab7dc11'
ACTIVE = (1, 2, 3)


def shift_truth_table():
    # For any sign pattern, test the full linear map on all four independent
    # character inputs. F=Q0*Q1*Q2 and Q_j^2=1.
    for bits in range(8):
        q = tuple(-1 if bits >> j & 1 else 1 for j in range(3))
        f = q[0]*q[1]*q[2]
        for i in range(4):
            x = [int(i == a) for a in range(4)]
            aggregate = sum(q[j]*x[j+1] for j in range(3))
            cross = [-sum(q[j]*x[a^(j+1)] for j in range(3) if a != j+1) for a in ACTIVE]
            y = [f*x[0]] + [cross[a-1]+f*q[a-1]*aggregate for a in ACTIVE]
            require(y == [f*t for t in x], 'shift-frequency aggregate identity')
            # C = F(I-vv^T), where v=(q_0,q_1,q_2) and v^T v=3.
            # Inversion uses I-vv^T/2. The factor U common to q_j
            # cancels in vv^T, so distinguished kernels alone suffice.
            u=sum(q[j]*cross[j] for j in range(3))
            y2=[f*x[0]]+[(cross[a-1]-q[a-1]*u*INV2)%P for a in ACTIVE]
            require([t%P for t in y2]==[f*t%P for t in x], 'rank-one inverse identity')
    return 32


def independent_cross_oracle(X):
    """Independent chirp / partial-Walsh / exchange evaluation of Q_j.

    Oracle work is deliberately outside the candidate ledger. No routed
    operators or Program.pair calls enter this reference.
    """
    addresses=np.arange(N,dtype=np.int64)
    out=np.zeros((3,len(LABELS),N),dtype=np.int64)
    for j in range(M):
        active=(1<<j)|sum(1<<k for k in range(3,8))
        phase=np.array([(-1 if ((int(i)&active)&((int(i)>>8)&active)).bit_count()%2 else 1)
                        for i in addresses],dtype=np.int64)
        x=addresses&255; z=addresses>>8
        exchange=(x^(active&(x^z)))|((z^(active&(x^z)))<<8)
        for a in ACTIVE:
            if a==j+1:continue
            y=X[a]*phase%P
            for bit in [k for k in range(16) if active>>(k%8)&1]:
                h=y.reshape(len(LABELS),-1,2,1<<bit)
                u,v=h[:,:,0,:].copy(),h[:,:,1,:].copy()
                h[:,:,0,:]=(u+v)%P;h[:,:,1,:]=(u-v)%P
            y=y[:,exchange]*phase%P*pow(1<<D,-1,P)%P
            b=a^(j+1)
            out[b-1]=(out[b-1]-y)%P
    return out


def literal_endpoint_floor():
    # The old aggregate-based variant fixed repair at 1344 calls; the
    # rank-one inverse changes that assumption and its rejection no longer
    # applies. Keep ordinary charged kernels and literal paired endpoints.
    table=[]
    for rank in range(5,33):
        active=32 if rank==5 else 32-rank
        table.append({'rank':rank,'aggregate_floor':1344+72*rank+12*active,
                      'inverse_floor':896+72*rank+12*active})
    require(min(row['aggregate_floor'] for row in table)==2088,'aggregate literal endpoint bound')
    require(min(row['inverse_floor'] for row in table)==1640,'inverse literal endpoint bound')
    return {'old_aggregate_minimum':2088,'old_aggregate_explicit_rank_seven':2232,
            'inverse_minimum':1640,'inverse_explicit_rank_seven':1784,
            'inverse_rank_seven_endpoint_budget_for_strict_saving':647,
            'inverse_rank_seven_literal_endpoint_floor':384,
            'ranks_checked':len(table),
            'scope':'Fixed respective repair and ordinary charged kernels; separate literal paired endpoints. Uses prior rank-five and deletion-surviving certificates. A floor below direct is not an executable schedule or sufficiency proof.'}


def matching_cover(adjacency):
    """Kuhn augmenting paths and the alternating-path vertex cover."""
    n=len(adjacency)
    right=[-1]*n
    def visit(v, seen):
        for w in adjacency[v]:
            if w in seen:continue
            seen.add(w)
            if right[w]<0 or visit(right[w],seen):
                right[w]=v
                return True
        return False
    for v in range(n):visit(v,set())
    left={v:w for w,v in enumerate(right) if v>=0}
    reached_left=set(range(n))-set(left)
    reached_right=set()
    queue=list(reached_left)
    while queue:
        v=queue.pop()
        for w in adjacency[v]:
            if left.get(v)==w or w in reached_right:continue
            reached_right.add(w)
            if right[w]>=0 and right[w] not in reached_left:
                reached_left.add(right[w]);queue.append(right[w])
    cover_left=set(range(n))-reached_left
    cover_right=reached_right
    require(len(cover_left)+len(cover_right)==len(left),'matching/cover cardinality')
    require(all(v in cover_left or w in cover_right for v in range(n) for w in adjacency[v]),'not a cover')
    uncovered=set(range(n))-cover_left-cover_right
    require(len(uncovered)>=n-len(left),'uncovered principal size')
    require(all(not (set(adjacency[v])&uncovered) for v in uncovered),'not identity principal support')
    return left,uncovered


def matching_endpoint_bound(B):
    # Validate the matching/cover reduction over every directed off-diagonal
    # support on four labels. This checks combinatorial premises, not all
    # possible finite-field matrices. The proof uses identity principal minors.
    edges=[(v,w) for v in range(4) for w in range(4) if v!=w]
    for mask in range(1<<len(edges)):
        adj=[[] for _ in range(4)]
        for k,(v,w) in enumerate(edges):
            if mask>>k&1:adj[v].append(w)
        matching_cover(adj)
    adj=[[w for w in range(len(B)) if v!=w and B[w][v]] for v in range(len(B))]
    matched,_=matching_cover(adj)
    require(len(matched)==32,'explicit charged matrix matching')
    # Choose a fixed-point-free permutation of the three active lanes;
    # its three XOR differences are the three query indices.
    require({a^b for a,b in zip(ACTIVE,(2,3,1))}==set(ACTIVE),'lane cycle')
    endpoints=3*2*D*len(matched)
    total=896+504+endpoints
    require(endpoints==1152 and total==2552,'explicit matching floor')
    # General proof: s >= N-r from a cover of size s, then
    # 12 D r + 6 D (N-r) + N(A+12) = A*(4 N) + 6 D r.
    for dim in range(1,17):
        for labels in range(1,33):
            for rank in range(1,labels+1):
                arity=2*(dim+2)
                require(12*dim*rank+6*dim*(labels-rank)+labels*(arity+12)
                        ==4*labels*arity+6*dim*rank,'general matching cost identity')
    return {'directed_four_label_supports_checked':1<<len(edges),
            'explicit_matching_size':len(matched),'explicit_endpoint_call_floor':endpoints,
            'explicit_complete_call_floor':total,
            'general_complete_call_floor':'4*N*A + 6*D*r, A=2*(D+2)',
            'scope':'Three-query compressed inverse schedule, common charged matrix B of rank r, ordinary charged kernels per active lane, separate literal paired endpoint costs. A matching uses distinct source and destination labels; a three-cycle uses distinct active lanes. Sharing within a row is allowed if that row still pays at least the literal cost of each individual endpoint. No arbitrary joint address/row circuit lower bound.'}


def hamming_inverse_certificate():
    # Seven-query perfect-code predictor from the existing Hamming note.
    # This is a spectral identity test only, not a routed seven-query array run.
    from itertools import combinations
    basis=(7,25,42)
    shifts=[(7 if i&1 else 0)^(25 if i&2 else 0)^(42 if i&4 else 0) for i in range(8)]
    char=lambda a,i: -1 if (a&i).bit_count()%2 else 1
    def shift_character(mask):
        return sum(((mask&b).bit_count()%2)<<k for k,b in enumerate(basis))
    def masks(weight):
        return [sum(1<<j for j in c) for c in combinations(range(7),weight)]
    pairs,sixes,fives=masks(2),masks(6),masks(5)
    for a in range(1,8):
        require(sum(shift_character(s)==a for s in pairs)==3,'Hamming pair character grouping')
        require(sum(shift_character(s)==a for s in sixes)==1,'Hamming six character grouping')
    observed=Counter()
    for q in range(128):
        z=char(127,q)
        exceptional=[i for i,b in enumerate(shifts) if (q^b).bit_count() in (0,1,6,7)]
        require(len(exceptional)==1,'Hamming unique exception')
        i0=exceptional[0]
        # Original cubic predictor. The ratio p/z is 1, -15 or 49.
        p=[]
        p_const=[]
        for i,b in enumerate(shifts):
            ss=sum(char(1<<j,q^b) for j in range(7))
            t=char(127,b)
            require((ss**3-7*ss)%6==0,'cubic predictor integrality')
            p.append(t*(ss**3-7*ss)//6)
            # Alternative exact constant-defect predictor, degree five.
            val=t*(ss-sum(char(s,q^b) for s in fives))
            require(val%2==0,'degree-five predictor integrality')
            p_const.append(val//2)
        lam=p[i0]*z
        require(lam in (-15,49),'Hamming exceptional ratio')
        observed[lam]+=1
        require(all(p[i]==z for i in range(8) if i!=i0),'Hamming correct positions')
        require(all(p_const[i]==z*(-7 if i==i0 else 1) for i in range(8)),'constant defect identity')
        v=[char(a,i0) for a in range(8)]
        for a in range(1,8):
            value=sum(char(s,q) for s in pairs if shift_character(s)==a)-sum(char(s,q) for s in sixes if shift_character(s)==a)
            require(value==2*v[a],'Hamming decoder character polynomial')
        # Check the actual Walsh-conjugated predictor, not just its stated
        # factorization. Both full and seven-mode principal blocks invert.
        for values,ratio in ((p,lam),(p_const,-7)):
            c=(ratio-1)//8
            require(8*c==ratio-1,'constant integral rank-one coefficient')
            full=[[sum(char(a,i)*values[i]*char(b,i) for i in range(8))*pow(8,-1,P)%P for b in range(8)] for a in range(8)]
            require(all(full[a][b]==z*(int(a==b)+c*v[a]*v[b])%P for a in range(8) for b in range(8)),'Hamming conjugated block')
            for size in (range(1,9) if c!=-1 else range(2,9)):
                require((1+size*c)%P!=0,'compressed inverse denominator')
            for active in (tuple(range(8)),tuple(range(1,8))):
                tau=c*pow((1+len(active)*c)%P,-1,P)%P
                for b in active:
                    col=[full[a][b] for a in active]
                    agg=sum(v[a]*entry for a,entry in zip(active,col))%P
                    y=[(entry-tau*v[a]*agg)%P for a,entry in zip(active,col)]
                    require(y==[z*int(a==b)%P for a in active],'Hamming rank-one inverse')
    require(observed==Counter({-15:112,49:16}),'Hamming syndrome counts')
    return {'sign_patterns':128,'original_exceptional_ratios':{'-15':112,'49':16},
            'cubic_principal_block_coefficients':[-2,6],
            'cubic_seven_mode_inverse_coefficients':['2/13','6/43'],
            'constant_defect_predictor_degree':5,'constant_defect_ratio':-7,
            'constant_defect_seven_mode_inverse_coefficient':'1/6',
            'decoder_character_monomials_per_nonzero_character':{'weight_two':3,'weight_six':1},
            'scope':'Exact spectral truth tables and all basis columns for full and seven-mode principal blocks of two predictors. General width identity from commuting involutions. No executed seven-query array route, call ledger or saving claim.'}


class ShiftFrequencyProgram(StructuredProgram):
    def shift_walsh(self, x):
        # Two pointwise row butterfly stages, no address-axis calls.
        a,b,c,d = x
        e,f,g,h = (a+b)%P,(a-b)%P,(c+d)%P,(c-d)%P
        y = np.array([(e+g)%P,(f+h)%P,(e-g)%P,(f-h)%P])
        self.count(other_additions=8*int(a.size), shift_row_entries=12*int(a.size))
        return y

    def cross_pencil(self, X):
        # X has four shift-frequency rows, each with 32 labels. Only 1,2,3
        # are used. Query j sends lane a to lane a xor (j+1), except zero.
        self.phase='charged_cross'
        out={a:[self.zero() for _ in LABELS] for a in ACTIVE}
        for j in range(M):
            c=j+1
            for a in ACTIVE:
                if a==c: continue
                b=a^c
                common=[self.gather(X[a,INDEX[v]],v,j) for v in self.labels]
                transformed=self.forward_pruned(common)
                for k in self.active:
                    h=transformed[k]
                    for d in range(D): h=self.pair(h,1<<d,1<<d)
                    h=h*(-self.eigen[k]*pow(32,-1,P)%P)%P
                    self.count(scalar_multiplications=N)
                    transformed[k]=h
                result=self.transpose_pruned(transformed)
                for i,v in enumerate(self.labels): self.scatter_add(out[b][INDEX[v]],result[i],v,j,1)
        self.phase='free_source'
        planes={}
        for src,_,h,_ in self.rect:
            for v in src:
                for a in ACTIVE:
                    if (a,v) not in planes:
                        planes[a,v]=self.local_terms(X[a,INDEX[v]],v,projector_terms(h)[:2])
        dest={a:[self.zero() for _ in LABELS] for a in ACTIVE}
        for src,dst,h,k in self.rect:
            self.phase='free_source'
            sources={(a,v):self.local_terms(planes[a,v],v,projector_terms(h)[2:]) for a in ACTIVE for v in src}
            self.phase='free_middle'
            inter={(a,v):self.zero() for a in ACTIVE for v in dst}
            for j in range(M):
                c=j+1
                for a in ACTIVE:
                    if a==c: continue
                    b=a^c
                    common={v:self.gather(sources[a,v],v,j) for v in src}
                    xs=list(common.values())
                    total=(xs[0]+xs[1])%P
                    for x in xs[2:]:self.add(total,x)
                    self.count(other_additions=N)
                    # Predictor coefficient -1, free weight -1/2 plus
                    # one on complement edge => +1/2 minus complement.
                    total=total*INV2%P
                    self.count(scalar_multiplications=N)
                    for v in dst:
                        if v^63 in common:
                            term=(total-common[v^63])%P
                            self.count(other_additions=N)
                        else: term=total
                        self.scatter_add(inter[b,v],term,v,j,1)
            self.phase='free_destination'
            for a in ACTIVE:
                for v in dst:
                    x=self.local_terms(inter[a,v],v,projector_terms(k)[2:])
                    self.add(dest[a][INDEX[v]],x)
        self.phase='free_destination'
        seen=set()
        for _,dst,_,k in self.rect:
            for v in dst:
                if v in seen: continue
                seen.add(v)
                i=INDEX[v]
                for a in ACTIVE:
                    x=self.local_terms(dest[a][i],v,projector_terms(k)[:2])
                    self.add(out[a][i],x)
        return out

    def run_fused(self, inputs, inverse):
        self.ledger={}
        self.phase='wrappers'
        X=inputs*self.sign%P
        self.count(scalar_multiplications=int(X.size),wrapper_entries=int(X.size))
        self.phase='shift_basis'
        X=self.shift_walsh(X)
        cross=self.cross_pencil(X)
        oracle=independent_cross_oracle(X)
        require(all(np.array_equal(np.array(cross[a]),oracle[a-1]) for a in ACTIVE),'independent cross oracle mismatch')
        del oracle
        self.phase='anchor_and_repair'
        Y=np.empty_like(X)
        for i in range(len(LABELS)):
            # Only the independent zero character receives a full product.
            # The three active characters are repaired from routed outputs.
            h=X[0,i]
            for j in range(8):h=self.pair(h,1<<j,1<<j)
            Y[0,i]=h
            if inverse:
                # C=F(I-kk^T), k_j=K_j. Compute (I-kk^T/2)C=F I.
                # Six distinguished pair kernels, no separate U, t or F
                # check on the active character rows.
                u=self.pair(cross[1][i],1,1)
                self.add(u,self.pair(cross[2][i],2,2))
                self.add(u,self.pair(cross[3][i],4,4))
                for a in ACTIVE:
                    k=self.pair(u,1<<(a-1),1<<(a-1))
                    self.add(cross[a][i],k,-INV2)
                    Y[a,i]=cross[a][i]
            else:
                # Independent aggregate-based control: t=U sum_j K_j x_j.
                t=self.pair(X[1,i],1,1)
                self.add(t,self.pair(X[2,i],2,2))
                self.add(t,self.pair(X[3,i],4,4))
                for j in range(3,8): t=self.pair(t,1<<j,1<<j)
                k0=self.pair(t,1,1)
                k01=self.pair(k0,2,2)
                k02=self.pair(k0,4,4)
                k1=self.pair(t,2,2)
                k12=self.pair(k1,4,4)
                for a,k in zip(ACTIVE,(k12,k02,k01)):
                    self.add(cross[a][i],k)
                    Y[a,i]=cross[a][i]
        self.phase='shift_basis'
        Y=self.shift_walsh(Y)
        # H4^-1 is H4/4; absorb 1/4 into the existing final wrapper.
        self.phase='wrappers'
        Y=Y[:,:,self.swap]*self.sign%P*64%P
        self.count(scalar_multiplications=2*int(Y.size),wrapper_entries=int(Y.size),gathered_entries=int(Y.size))
        return Y


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    require(np.__version__=='2.3.5','Use pinned NumPy 2.3.5')
    checks=shift_truth_table()
    root=Path(__file__).parent
    ref=json.loads((root/'structured_result.json').read_text())
    require(sha(root/'verify_multicache.py')==ref['companion_sha256'],'companion binding')
    require(sha(root/'verify_multicache_structured.py')==ref['script_sha256'],'structured source binding')
    p=ShiftFrequencyProgram(geometry())
    results=[]
    for seed in (20261204,20261205):
        inp=np.random.default_rng(seed).integers(0,P,size=(R,len(LABELS),N),dtype=np.int64)
        before=digest(inp)
        expected=np.array([[walsh(x) for x in group] for group in inp])
        for inverse in ((False,True) if seed==20261204 else (True,)):
            y=p.run_fused(inp,inverse)
            require(np.array_equal(y,expected),'complete Walsh mismatch')
            require(digest(inp)==before,'input changed')
            if seed==20261204:require(digest(y)==ref['output_sha256_le_u32'],'reference digest mismatch')
            total=Counter()
            for counts in p.ledger.values():total.update(counts)
            counts={k:p.ledger[k]['axis_calls'] for k in ('charged_cross','free_source','free_destination','anchor_and_repair')}
            require(counts=={'charged_cross':504,'free_source':1152,'free_destination':1152,'anchor_and_repair':896 if inverse else 1344},'stage call budget')
            require(total['axis_calls']==(3704 if inverse else 4152),'complete call budget')
            results.append({'mode':'rank_one_inverse' if inverse else 'aggregate_control','seed':seed,
                            'verified_entries':int(y.size),'independent_cross_oracle_entries':3*len(LABELS)*N,
                            'output_sha256_le_u32':digest(y),'stages':{k:dict(v) for k,v in p.ledger.items()},'total':dict(total),
                            'field_operations':sum(total[k] for k in ('axis_additions','other_additions','scalar_multiplications','negations'))})
            del y
        del inp,expected
    require(results[1]['stages']==results[2]['stages'],'second-seed ledger mismatch')
    report={'schema':'finite-fourier-shift-frequency-fusion/v2','status':'exact_complete_template_no_strict_saving',
            'public_base':BASE,'paper_revision':PAPER,'script_sha256':sha(Path(__file__)),
            'structured_source_sha256':sha(root/'verify_multicache_structured.py'),'structured_result_sha256':sha(root/'structured_result.json'),
            'field':P,'numpy':np.__version__,'arity':A,'queries':M,'shift_rows':R,'child_width':1,
            'input_rows':128,'input_entries':128*N,'sign_basis_checks':checks,'literal_endpoint_floor':literal_endpoint_floor(),
            'matching_endpoint_bound':matching_endpoint_bound(p.B),
            'hamming_inverse_certificate':hamming_inverse_certificate(),
            'direct_axis_calls':2048,'direct_axis_additions':2048*N,
            'reference_axis_calls':ref['total']['axis_calls'],'reference_field_operations':ref['field_operations'],
            'results':results,
            'scope':'Logical arithmetic and selected movement counters; not timing, complete traffic, allocator or RSS. Full execution at child width one; identities and call formulas are width-parametric. No saving recursion, cyclic NTT or proof integration.'}
    print(json.dumps(report,indent=2,sort_keys=True))

if __name__=='__main__': main()
