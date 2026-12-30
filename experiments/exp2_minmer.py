"""Deney 2: Minmer sapmayı ne zaman azaltıyor?

    python -m experiments.exp2_minmer

(a) Yerel: Kille ve ark.'nın iddiası pencere içi (yerel) Jaccard içindir. E. coli'den
    1000 k-mer'lik pencereler alınır; mutasyonlu kopyada (yalnızca baz değişimi) aynı
    konumdaki pencereyle karşılaştırılır. Üç kestirici, aynı yoğunlukta:
      minimizer / syncmer : penceredeki seçilmiş k-mer kümelerinin Jaccard'ı
      minmer_set          : penceredeki minmer kümelerinin Jaccard'ı
      minmer_minhash      : pencerenin en küçük s hash'i ile MinHash kestiricisi
(b) Küresel: yoğunluk sabitken s büyüdükçe minmer kümesinin Jaccard sapması.
"""
import numpy as np

from experiments.common import compare, load, run_parallel, write_csv
from src import kmers
from src.jaccard import jaccard, minhash_jaccard
from src.minmer import minmer_positions
from src.mutate import mutate
from src.schemes import Params, positions, sketch

K, W = 21, 10
RATES = (0.005, 0.01, 0.02, 0.05, 0.10, 0.15)
LOCAL_W = 1000      # yerel pencere (k-mer)
LOCAL_LEN = 1_000_000
S_VALUES = (1, 2, 5, 10, 20, 40)
SEEDS = range(1, 6)


def local_s(density, n=30_000):
    """Penceresi LOCAL_W olan minmer'i istenen yoğunluğa getiren s (ikili arama)."""
    order = np.random.default_rng(12345).random(n)
    lo, hi = 1, LOCAL_W
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if len(minmer_positions(order, LOCAL_W, mid)) / n > density:
            hi = mid
        else:
            lo = mid
    return lo


def local_task(args):
    seed, s = args
    genome, p, rows = load("ecoli_k12"), Params(K, W), []
    # her tohum genomun başka bir 1 Mb'lik bölgesine bakar
    start = np.random.default_rng(seed).integers(0, len(genome) - LOCAL_LEN)
    base = genome[start:start + LOCAL_LEN]

    def prepare(codes):
        canon = kmers.canonical_kmers(codes, K)
        order = kmers.hash64(canon, seed)
        pos = {name: positions(codes, canon, p, name, seed) for name in ("minimizer", "syncmer")}
        pos["minmer_set"] = minmer_positions(order, LOCAL_W, s)
        return order, pos

    ha, pa = prepare(base)
    n_win = len(ha) // LOCAL_W
    for i, rate in enumerate(RATES):
        hb, pb = prepare(mutate(base, rate, np.random.default_rng([seed, 100 + i])))
        est = {name: [] for name in (*pa, "minmer_minhash")}
        true = []
        edges = np.arange(n_win + 1) * LOCAL_W
        cuts = {name: (np.searchsorted(pa[name], edges), np.searchsorted(pb[name], edges)) for name in pa}
        for t in range(n_win):
            a = kmers.unique(ha[edges[t]:edges[t + 1]])
            b = kmers.unique(hb[edges[t]:edges[t + 1]])
            true.append(jaccard(a, b))
            est["minmer_minhash"].append(minhash_jaccard(a, b, s))
            for name, (ca, cb) in cuts.items():
                est[name].append(jaccard(kmers.unique(ha[pa[name][ca[t]:ca[t + 1]]]),
                                         kmers.unique(hb[pb[name][cb[t]:cb[t + 1]]])))
        true = np.array(true)
        for name, v in est.items():
            err = np.array(v) - true
            src = "minmer_set" if name == "minmer_minhash" else name
            rows.append(dict(seed=seed, rate=rate, estimator=name, minmer_s=s, windows=n_win,
                             density=len(pa[src]) / len(ha), j_true=true.mean(), bias=err.mean(),
                             mae=np.abs(err).mean(), rmse=np.sqrt((err ** 2).mean())))
    return rows


def global_task(args):
    seed, s = args
    base, p, rows = load("ecoli_k12")[:LOCAL_LEN], Params(K, W, minmer_s=s), []
    a, dens = sketch(base, p, seed, ("minmer",))
    for i, rate in enumerate(RATES):
        b, _ = sketch(mutate(base, rate, np.random.default_rng([seed, 200 + i])), p, seed, ("minmer",))
        rows += [dict(seed=seed, rate=rate, minmer_s=s, minmer_w=p.minmer_w, density=dens["minmer"], **r)
                 for r in compare(a, b, ["minmer"])]
    return rows


def main():
    s = local_s(Params(K, W).density)
    print(f"yerel pencere {LOCAL_W}, yoğunluğu eşitleyen s = {s}", flush=True)
    write_csv("exp2_local.csv", run_parallel(local_task, [(seed, s) for seed in SEEDS]))
    write_csv("exp2_minmer_s.csv", run_parallel(global_task, [(seed, s) for seed in SEEDS for s in S_VALUES]))


if __name__ == "__main__":
    main()
