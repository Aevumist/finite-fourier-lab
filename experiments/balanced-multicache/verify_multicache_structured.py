#!/usr/bin/env python3
"""Exact structured row mixing for the balanced multicache experiment.

Uses the companion experiment and its pinned NumPy. No timing claim.
"""
from collections import Counter
import hashlib
import json
from pathlib import Path
import numpy as np
from verify_multicache import (
    P, INV2, M, R, D, A, N, LABELS, INDEX, BASE, PAPER, Program,
    geometry, projector_terms, require, walsh, digest,
)


def label_coordinates():
    basis = (6, 12, 48, 30)
    labels = []
    for index in range(32):
        x = 0
        for j, b in enumerate(basis):
            if index >> j & 1:
                x ^= b
        q = ((index & 1) * ((index >> 1) & 1)) ^ (((index >> 2) & 1) * ((index >> 3) & 1))
        t = (index >> 4) ^ q
        labels.append(1 ^ x ^ (63 if t else 0))
    require(set(labels) == set(LABELS), "label coordinates")
    return labels


class StructuredProgram(Program):
    def __init__(self, rect):
        super().__init__(rect)
        self.labels = label_coordinates()
        self.kernel = [self.B[INDEX[v]][INDEX[self.labels[0]]] for v in self.labels]
        require(all(self.B[INDEX[v]][INDEX[w]] == self.kernel[i ^ j]
                    for i, v in enumerate(self.labels) for j, w in enumerate(self.labels)), "not XOR convolution")
        eigen = [sum(a * (-1 if (k & i).bit_count() % 2 else 1)
                     for i, a in enumerate(self.kernel)) % P for k in range(32)]
        self.active = [i for i, x in enumerate(eigen) if x]
        require(len(self.active) == 7 and sorted(eigen[i] for i in self.active) == [4]*6+[8], "charged spectrum")
        self.eigen = {i: eigen[i] for i in self.active}
        self.wanted = [set() for _ in range(6)]
        self.wanted[5] = set(self.active)
        for k in range(4, -1, -1):
            bit = 1 << k
            self.wanted[k] = {j for i in self.wanted[k+1] for j in (i & ~bit, i | bit)}
        require(self.wanted[0] == set(range(32)), "input coverage")

    def forward_pruned(self, x):
        work = dict(enumerate(x))
        for k in range(5):
            bit = 1 << k
            new = {}
            for i in sorted(self.wanted[k+1]):
                a, b = work[i & ~bit], work[i | bit]
                new[i] = ((a-b) if i & bit else (a+b)) % P
                self.count(row_walsh_additions=N, other_additions=N)
            work = new
        return work

    def transpose_pruned(self, work):
        for k in range(4,-1,-1):
            bit = 1 << k
            new = {}
            for i in sorted(self.wanted[k]):
                a, b = work.get(i & ~bit), work.get(i | bit)
                require(a is not None or b is not None, "transpose missing inputs")
                if a is None:
                    if i & bit:
                        new[i] = (-b) % P
                        self.count(row_walsh_negations=N, negations=N)
                    else:
                        new[i] = b
                elif b is None:
                    new[i] = a
                else:
                    new[i] = ((a-b) if i & bit else (a+b)) % P
                    self.count(row_walsh_additions=N, other_additions=N)
            work = new
        return work

    def pencil(self,X,signs,fused):
        require(fused,"structured path requires shared planes")
        weights=[-signs[0]*signs[1]*s for s in signs]
        self.phase="charged"
        output=[self.zero() for _ in LABELS]
        for j in range(M):
            common=[self.gather(X[INDEX[v]],v,j) for v in self.labels]
            transformed=self.forward_pruned(common)
            for k in self.active:
                h=transformed[k]
                for a in range(D): h=self.pair(h,1<<a,1<<a)
                h=h*(weights[j]*self.eigen[k]*pow(32,-1,P)%P)%P
                self.count(scalar_multiplications=N)
                transformed[k]=h
            result=self.transpose_pruned(transformed)
            for i,v in enumerate(self.labels): self.scatter_add(output[INDEX[v]],result[i],v,j,1)
        self.phase="free_source"
        planes={}
        for src,_,h,_ in self.rect:
            for v in src:
                if v not in planes: planes[v]=self.local_terms(X[INDEX[v]],v,projector_terms(h)[:2])
        dest=[self.zero() for _ in LABELS]
        for src,dst,h,k in self.rect:
            self.phase="free_source"
            sources={v:self.local_terms(planes[v],v,projector_terms(h)[2:]) for v in src}
            self.phase="free_middle"
            inter={v:self.zero() for v in dst}
            for j in range(M):
                common={v:self.gather(x,v,j) for v,x in sources.items()}
                xs=list(common.values())
                total=(xs[0]+xs[1])%P
                for x in xs[2:]:self.add(total,x)
                self.count(other_additions=N)
                total=total*(-INV2*weights[j]%P)%P
                self.count(scalar_multiplications=N)
                for v in dst:
                    if v^63 in common:
                        term=(total+weights[j]*common[v^63])%P
                        self.count(other_additions=N)
                    else:
                        term=total
                    self.scatter_add(inter[v],term,v,j,1)
            self.phase="free_destination"
            for v in dst:
                x=self.local_terms(inter[v],v,projector_terms(k)[2:])
                self.add(dest[INDEX[v]],x)
        self.phase="free_destination"
        seen=set()
        for _,dst,_,k in self.rect:
            for v in dst:
                if v in seen:continue
                seen.add(v)
                i=INDEX[v]
                x=self.local_terms(dest[i],v,projector_terms(k)[:2])
                self.add(output[i],x)
        return np.array(output)


def main():
    require(np.__version__=='2.3.5','Use the pinned NumPy 2.3.5')
    p=StructuredProgram(geometry())
    # Test row mixing on each of the 32 basis vectors independently.
    for i in range(32):
        work=[np.array([int(j==i)],dtype=np.int64) for j in range(32)]
        f=p.forward_pruned(work)
        require(all(int(f[k][0]) == (-1 if (k&i).bit_count()%2 else 1)%P for k in p.active),'forward projection oracle')
        f={k:v*(p.eigen[k]*pow(32,-1,P)%P)%P for k,v in f.items()}
        out=p.transpose_pruned(f)
        require(all(int(out[j][0])==p.kernel[i^j] for j in range(32)),'transpose factorization oracle')
    inp=np.random.default_rng(20261204).integers(0,P,size=(R,len(LABELS),N),dtype=np.int64)
    before=digest(inp)
    expected=np.array([[walsh(x) for x in group] for group in inp])
    y=p.run(inp,True)
    require(np.array_equal(y,expected),'complete Walsh mismatch')
    require(digest(inp)==before,'input changed')
    total=Counter()
    for v in p.ledger.values():total.update(v)
    require(total['axis_calls']==4912,'axis calls')
    root=Path(__file__).parent
    reference=json.loads((root/'multicache_result.json').read_text())
    require(reference['script_sha256']==hashlib.sha256((root/'verify_multicache.py').read_bytes()).hexdigest(),'source binding')
    ref=next(r for r in reference['results'] if r['mode']=='fused')
    require(digest(y)==ref['output_sha256_le_u32'],'same fixture output')
    report={
        'schema':'finite-fourier-balanced-multicache-structured/v1',
        'status':'exact_complete_template_no_strict_saving',
        'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'companion_sha256':reference['script_sha256'],
        'reference_result_sha256':hashlib.sha256((root/'multicache_result.json').read_bytes()).hexdigest(),
        'public_base':BASE,'paper_revision':PAPER,'field':P,'numpy':np.__version__,
        'seed':20261204,'arity':A,'queries':M,'shift_rows':R,'child_width':1,
        'input_rows':128,'input_entries':128*N,'verified_entries':int(y.size),
        'output_sha256_le_u32':digest(y),'active_label_frequencies':p.active,
        'label_eigenvalues':[p.eigen[i] for i in p.active],
        'forward_row_nodes_by_stage':[len(x) for x in p.wanted],
        'direct_axis_calls':2048,'direct_axis_additions':2048*N,
        'stages':{k:dict(v) for k,v in p.ledger.items()},'total':dict(total),
        'field_operations':sum(total[k] for k in ('axis_additions','other_additions','scalar_multiplications','negations')),
        'reference_fused_axis_calls':ref['total']['axis_calls'],
        'reference_fused_field_operations':ref['field_operations'],
        'scope':'Exact field arithmetic and named logical movement counts; not complete memory traffic, RSS, setup cost, or timings. No saving recursion, fast cyclic NTT or prover integration.'}
    print(json.dumps(report,indent=2,sort_keys=True))

if __name__=='__main__':main()
