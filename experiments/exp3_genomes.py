"""Deney 3: Gerçek genom çiftleri.

    python -m experiments.exp3_genomes mito bacteria chr21

mito    : 5 primat mitokondrisi, 10 çift, 100 hash tohumu (genom küçük, varyans büyük)
bacteria: 8 Enterobacteriaceae genomu, 28 çift, 3 tohum
chr21   : insan hg38 ile şempanze panTro6, 3 tohum
Burada mutasyon yok; tohum yalnızca hash sırasını değiştirir.
"""
import argparse
from itertools import combinations

from experiments.common import compare, load, run_parallel, write_csv
from src.schemes import SCHEMES, Params, sketch

LAYERS = {
    "mito": dict(names=("human", "chimp", "gorilla", "orangutan", "gibbon"),
                 params=((11, 5), (15, 5), (15, 10), (21, 10)), seeds=100, workers=8),
    "bacteria": dict(names=("ecoli_k12", "ecoli_o157", "ecoli_cft073", "shigella", "e_fergusonii",
                            "salmonella", "citrobacter", "klebsiella"),
                     params=((15, 5), (21, 10), (31, 20)), seeds=3, workers=4),
    "chr21": dict(names=("hg38_chr21", "panTro6_chr21"),
                  params=((21, 10), (31, 20)), seeds=3, workers=3),
}


def task(args):
    layer, k, w, seeds = args
    names, p, rows = LAYERS[layer]["names"], Params(k, w), []
    genomes = {n: load(n) for n in names}
    for seed in seeds:
        sk = {n: sketch(g, p, seed) for n, g in genomes.items()}
        for a, b in combinations(names, 2):
            for r in compare(sk[a][0], sk[b][0], SCHEMES):
                rows.append(dict(a=a, b=b, k=k, w=w, seed=seed, density_a=sk[a][1][r["scheme"]],
                                 density_b=sk[b][1][r["scheme"]], **r))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("layers", nargs="*", help="mito, bacteria, chr21 (boş: hepsi)")
    for layer in ap.parse_args().layers or LAYERS:
        cfg = LAYERS[layer]
        step = 25 if layer == "mito" else 1
        tasks = [(layer, k, w, range(s, s + step)) for k, w in cfg["params"]
                 for s in range(1, cfg["seeds"] + 1, step)]
        print(layer, flush=True)
        write_csv(f"exp3_{layer}.csv", run_parallel(task, tasks, cfg["workers"]))


if __name__ == "__main__":
    main()
