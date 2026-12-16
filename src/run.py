"""Full analysis: python src/run.py  ->  results/ and docs/data.json"""
from itertools import combinations
from pathlib import Path
import json
import os
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold, LeaveOneGroupOut
from data import download, load, LAYERS, MUT_GENES, CNA_GENES
from model import LayerModel, out_of_fold, fuse, bootstrap_ci
from cox import cindex

OUT = Path(__file__).resolve().parents[1] / "results"
REPEATS = 10


def one_repeat(seed):
    c, L = load()
    return out_of_fold(c, L, list(StratifiedKFold(5, shuffle=True, random_state=seed).split(c, c.event)), seed)


def by_site(_):
    c, L = load()
    g = c.TISSUE_SOURCE_SITE
    g = g.where(g.map(g.value_counts()) >= 20, "small sites pooled")
    return out_of_fold(c, L, list(LeaveOneGroupOut().split(c, c.event, g)))


def score(c, oof, use, mask=None, ci=True):
    r = fuse(oof, use)
    k = r.notna() if mask is None else r.notna() & mask
    t, e, r = c.time[k].to_numpy(), c.event[k].to_numpy(), r[k].to_numpy()
    return {"n": int(k.sum()), "deaths": int(e.sum()), "c": cindex(t, e, r), **({"ci": bootstrap_ci(t, e, r)} if ci else {})}


def gain(c, oof):
    """Paired bootstrap: all layers minus clinical alone, in the same patients (those with clinical data)."""
    k = oof.clinical.notna()
    t, e = c.time[k].to_numpy(), c.event[k].to_numpy()
    a, b = fuse(oof, LAYERS)[k].to_numpy(), oof.clinical[k].to_numpy()
    rng = np.random.default_rng(0)
    d = [cindex(t[i], e[i], a[i]) - cindex(t[i], e[i], b[i]) for i in (rng.integers(0, len(t), len(t)) for _ in range(1000))]
    return {"n": int(k.sum()), "clinical": cindex(t, e, b), "all": cindex(t, e, a),
            "delta": cindex(t, e, a) - cindex(t, e, b), "ci": [float(x) for x in np.percentile(d, [2.5, 97.5])]}


def export_site(c, L, oof, res):
    """Everything the web page needs, in one file. Patient rows hold out-of-fold predictions only."""
    num = lambda x, d=3: None if pd.isna(x) else round(float(x), d)
    rows = []
    for p in c.index:
        mut = [g for g in MUT_GENES if p in L["mutation"].index and L["mutation"].at[p, g]]
        cn = {g: int(L["cna"].at[p, g]) for g in CNA_GENES if p in L["cna"].index and abs(L["cna"].at[p, g]) == 2}
        rows.append({"id": p, "t": num(c.time[p], 2), "e": int(c.event[p]), "age": num(c.age[p], 0),
                     "grade": c.GRADE[p] if isinstance(c.GRADE[p], str) else None, "site": c.TISSUE_SOURCE_SITE[p],
                     "mut": mut, "cn": cn, "r": [num(oof.at[p, k]) for k in LAYERS]})
    learned = {}
    for k in ["clinical", "mutation", "cna", "protein"]:  # final fit on everyone, for description only
        X = L[k]
        w = LayerModel(k).fit(X, c.time[X.index].to_numpy(), c.event[X.index].to_numpy()).weights()
        learned[k] = [[f, round(float(np.exp(v)), 3)] for f, v in w.reindex(w.abs().sort_values(ascending=False).index)[:10].items()]
    (OUT.parent / "docs" / "data.json").write_text(
        json.dumps({"layers": LAYERS, "patients": rows, "results": res, "learned": learned}, separators=(",", ":")))


if __name__ == "__main__":
    download()
    OUT.mkdir(exist_ok=True)
    c, L = load()
    print("patients", len(c), "deaths", int(c.event.sum()), {k: v.shape for k, v in L.items()})
    with ProcessPoolExecutor(5) as ex:
        site = ex.submit(by_site, 0)
        reps = list(ex.map(one_repeat, range(REPEATS)))
        site = site.result()
    oof = sum(reps) / REPEATS
    full = oof.notna().all(axis=1)
    res = {"cohort": {"n": len(c), "deaths": int(c.event.sum()), "complete": int(full.sum()),
                      "layers": {k: len(v) for k, v in L.items()}}, "combos": {}}
    for n in range(1, 6):
        for use in combinations(LAYERS, n):
            res["combos"]["+".join(use)] = {"all": score(c, oof, use), "complete": score(c, oof, use, full),
                                            "site": score(c, site, use)}
    res["repeat_c_all_layers"] = [score(c, r, LAYERS, ci=False)["c"] for r in reps]
    res["gain_over_clinical"] = {"cv": gain(c, oof), "site": gain(c, site)}
    site.to_csv(OUT / "oof_unseen_hospital.csv", float_format="%.5f")
    oof.to_csv(OUT / "oof.csv", float_format="%.5f")
    (OUT / "results.json").write_text(json.dumps(res, indent=1))
    export_site(c, L, oof, res)
    for name in LAYERS + ["+".join(LAYERS)]:
        x = res["combos"][name]
        print(f"{name:42s}", *(f"{v}: {x[v]['c']:.3f} [{x[v]['ci'][0]:.3f},{x[v]['ci'][1]:.3f}] n={x[v]['n']}  " for v in x))
    print("gain", res["gain_over_clinical"], "repeats", np.round(res["repeat_c_all_layers"], 3))
