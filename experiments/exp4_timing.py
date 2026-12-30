"""Deney 4: E. coli K-12 genomunu her şemayla örneklemenin süresi (tek süreç).

    python -m experiments.exp4_timing

Başka iş çalışmazken koşturun. Süreler bu numpy uygulamasına aittir; şemaların
optimize edilmiş C/C++ sürümleri arasındaki sıralama farklı olabilir.
"""
import statistics
import time

from experiments.common import load, write_csv
from src import kmers
from src.schemes import SCHEMES, Params, positions, strobemer_sketch

REPEATS = 5


def timed(func):
    out = []
    for _ in range(REPEATS):
        t0 = time.perf_counter()
        func()
        out.append(time.perf_counter() - t0)
    return dict(median_s=statistics.median(out), min_s=min(out), max_s=max(out))


def main():
    codes, rows = load("ecoli_k12"), []
    for k, w in ((21, 10), (31, 20)):
        p = Params(k, w)
        p.minmer_w  # pencere araması süreye karışmasın
        canon = kmers.canonical_kmers(codes, k)
        rows.append(dict(k=k, w=w, step="kanonik k-mer", **timed(lambda: kmers.canonical_kmers(codes, k))))
        for scheme in SCHEMES:
            rows.append(dict(k=k, w=w, step=scheme, **timed(lambda: positions(codes, canon, p, scheme, 1))))
        rows.append(dict(k=k, w=w, step="strobemer", **timed(lambda: strobemer_sketch(codes, p, 1))))
    write_csv("exp4_timing.csv", rows)


if __name__ == "__main__":
    main()
