"""Summarize retained paired C timing records, including same-source controls."""
import json
from pathlib import Path
from statistics import median


def summarize(rows, keys):
    return {key: dict(median_ms=median(x[key] for x in rows),
                      paired_ratio_median=median(x[key]/x['a_ms'] for x in rows),
                      paired_ratio_min=min(x[key]/x['a_ms'] for x in rows),
                      paired_ratio_max=max(x[key]/x['a_ms'] for x in rows))
            for key in keys}


def main():
    output = {}
    for name in ('rank4','rank3','overlap-1','overlap-2'):
        rows = [json.loads(x) for x in Path(__file__).with_name(name+'.jsonl').read_text().splitlines()]
        keys = [k for k in rows[0] if k.endswith('_ms') and rows[0][k]>0]
        assert len(rows)==27 and len({(x['seed'],x['coset'],x['repeat']) for x in rows})==27
        assert all(all(x[k]>0 for k in keys) for x in rows)
        output[name] = dict(records=len(rows), all=summarize(rows,keys), cosets={
            str(c): summarize([x for x in rows if x['coset']==c],keys)
            for c in sorted({x['coset'] for x in rows})})
    print(json.dumps(output,indent=2))


if __name__=='__main__':
    main()
