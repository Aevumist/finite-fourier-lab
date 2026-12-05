"""Summarize the committed final timing and exact-operation records."""
import json
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
SINGLE_PAIRS = [("row_fold", "sparse_dense"), ("row_fold", "phase_dense"),
                ("row_fold", "joint_dense"), ("sparse_aa", "sparse_dense"),
                ("row_aa", "row_fold")]
CHAIN_PAIRS = [("all_rows", "dense"), ("rows_then_dense", "dense"),
               ("rows_then_dense", "all_rows"), ("dense_aa", "dense"),
               ("all_rows_aa", "all_rows"), ("hybrid_aa", "rows_then_dense")]


def summary(name):
    rows = [json.loads(x) for x in (HERE / (name + ".jsonl")).read_text().splitlines()]
    times = [r for r in rows if "seconds" in r]
    counts = [r for r in rows if "add_sub" in r]
    assert len(times) == 54
    assert len(counts) == (9 if name.startswith("chain") else 12)
    for seed in {r["seed"] for r in times}:
        assert len({r["digest"] for r in times if r["seed"] == seed}) == 1
    groups = {}
    for r in times:
        groups.setdefault(r["method"], []).append(r)
    medians = {}
    for key, g in sorted(groups.items()):
        assert len(g) == 9
        medians[key] = {"seconds": statistics.median(r["seconds"] for r in g)}
        if "stages" in g[0]:
            medians[key]["stage_seconds"] = [statistics.median(r["stages"][i] for r in g) for i in range(len(g[0]["stages"]))]
    pairs = {}
    for a, b in CHAIN_PAIRS if name.startswith("chain") else SINGLE_PAIRS:
        index = {(r["seed"], r["rep"]): r["seconds"] for r in groups[b]}
        values = [r["seconds"] / index[r["seed"], r["rep"]] for r in groups[a]]
        pairs[a + "/" + b] = {"median": statistics.median(values), "min": min(values), "max": max(values)}
    ledgers = {}
    for r in counts:
        total = r["add_sub"] + r["mul"] + r["neg"]
        if "stage_ops" in r:
            assert sum(r["stage_ops"]) == total
        else:
            assert r["absorb_ops"] + r["fold_ops"] == total
        ledgers.setdefault(str(r["seed"]), {})[r["method"]] = {"total": total, **{k: r[k] for k in ("stage_ops", "absorb_ops", "fold_ops") if k in r}}
    return {"timed_records": len(times), "count_records": len(counts),
            "medians": medians, "paired_ratios": pairs, "counts": ledgers}


if __name__ == "__main__":
    print(json.dumps({name: summary(name) for name in ("codeword-core", "codeword-compress", "chain-core", "chain-compress")}, indent=2, sort_keys=True))
