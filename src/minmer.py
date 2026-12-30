"""Minmer (Kille ve ark. 2023): her pencerenin en küçük s k-mer'i; s=1 minimizer'dır."""
from functools import lru_cache

import numpy as np

from .kmers import iter_windows, sliding


def _ranks(order):
    """Değerleri 0..n-1 sıralarına çevirir; eşitlikte soldaki k-mer küçük sayılır."""
    ranks = np.empty(len(order), dtype=np.int32)
    ranks[np.argsort(order, kind="stable")] = np.arange(len(order), dtype=np.int32)
    return ranks


def minmer_positions(order, w, s):
    """Uzunluğu w olan en az bir pencerede en küçük s değer arasına giren konumlar.

    Her pencerenin s. en küçük değeri eşik olur. Bir konum, onu içeren pencerelerin
    en yüksek eşiğini aşmıyorsa seçilmiştir.
    """
    n = len(order)
    if n == 0:
        return np.empty(0, dtype=np.int64)
    w = min(w, n)
    if s >= w:
        return np.arange(n)
    ranks = _ranks(order)
    cut = np.empty(n - w + 1, dtype=np.int32)
    for start, block in iter_windows(ranks, w):
        cut[start:start + len(block)] = np.partition(block, s - 1, axis=1)[:, s - 1]
    pad = np.full(w - 1, -1, dtype=np.int32)
    best = sliding(np.maximum, np.concatenate((pad, cut, pad)), w)
    return np.flatnonzero(ranks <= best)


@lru_cache(maxsize=None)
def matching_window(density, s, n=200_000, seed=12345):
    """Verilen s için istenen yoğunluğa en yakın pencere boyu (rastgele dizide ikili arama)."""
    order = np.random.default_rng(seed).random(n)

    def dens(w):
        return len(minmer_positions(order, w, s)) / n

    lo, hi = s, s + 1
    while dens(hi) > density:
        lo, hi = hi, hi * 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (mid, hi) if dens(mid) > density else (lo, mid)
    return min((lo, hi), key=lambda w: abs(dens(w) - density))
