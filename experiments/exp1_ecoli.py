"""Deney 1: E. coli K-12 ile kontrollü mutasyonlu kopyaları (küresel küme Jaccard'ı).

    python -m experiments.exp1_ecoli [--quick]

sub  : yalnızca baz değişimi
indel: aynı olay sayısı, yarısı indel (bilerek ağır bir sınama)
Strobemer yalnızca k=21, w=10'da ve kendi doğru cevabına göre ölçülür.
"""
import argparse

import numpy as np

from experiments.common import PARAMS, RATES, compare, load, run_parallel, write_csv
from src.mutate import mutate
from src.schemes import SCHEMES, Params, sketch, strobemer_sketch

INDEL_FRAC = {"sub": 0.0, "indel": 0.5}
STROBE_PARAMS = (21, 10)


def all_sketches(codes, p, seed):
    sets, dens = sketch(codes, p, seed)
    if (p.k, p.w) == STROBE_PARAMS:
        sets["strobe_all"], sets["strobemer"] = strobemer_sketch(codes, p, seed)
        dens["strobemer"] = len(sets["strobemer"]) / len(sets["strobe_all"])
    return sets, dens


def task(args):
    mode, k, w, seed = args
    base, p, rows = load("ecoli_k12"), Params(k, w), []
    a, dens = all_sketches(base, p, seed)
    for i, rate in enumerate(RATES):
        rng = np.random.default_rng([seed, i, int(mode == "indel")])
        b, _ = all_sketches(mutate(base, rate, rng, INDEL_FRAC[mode]), p, seed)
        found = list(compare(a, b, SCHEMES))
        if "strobemer" in dens:
            found += compare(a, b, ["strobemer"], truth="strobe_all")
        rows += [dict(mode=mode, k=k, w=w, seed=seed, rate=rate, density=dens[r["scheme"]], **r) for r in found]
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="tek tohum, yalnızca k=21 w=10")
    ap.add_argument("--seeds", type=int, default=5)
    a = ap.parse_args()
    params, seeds = ([(21, 10)], 1) if a.quick else (PARAMS, a.seeds)
    tasks = [(m, k, w, s) for m in INDEL_FRAC for k, w in params for s in range(1, seeds + 1)]
    rows = run_parallel(task, tasks)
    write_csv("exp1_ecoli_quick.csv" if a.quick else "exp1_ecoli.csv", rows)
    return rows


if __name__ == "__main__":
    main()
