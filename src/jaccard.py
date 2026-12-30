"""Küme karşılaştırmaları ve hata ölçütleri. Kümeler sıralı ve tekrarsız dizilerdir."""
import numpy as np


def shared(a, b):
    return len(np.intersect1d(a, b, assume_unique=True))


def jaccard(a, b):
    """|A ∩ B| / |A ∪ B|."""
    inter = shared(a, b)
    union = len(a) + len(b) - inter
    return inter / union if union else float("nan")


def minhash_jaccard(a, b, s):
    """MinHash: birleşimin en küçük s hash'inden iki kümede de bulunanların oranı.

    a ve b, sıralı benzersiz hash dizileridir; yalnızca ilk s elemanları kullanılır.
    """
    a, b = a[:s], b[:s]
    union = np.union1d(a, b)[:s]
    both = np.intersect1d(a, b, assume_unique=True)
    return np.isin(union, both, assume_unique=True).sum() / len(union)


def mae(err):
    return float(np.mean(np.abs(err)))


def rmse(err):
    return float(np.sqrt(np.mean(np.square(err))))


def _avg_ranks(x):
    _, inv, cnt = np.unique(x, return_inverse=True, return_counts=True)
    end = np.cumsum(cnt)
    return (end - (cnt - 1) / 2)[inv]


def spearman(x, y):
    """Spearman sıra korelasyonu (eşitliklerde ortalama sıra)."""
    rx, ry = _avg_ranks(np.asarray(x)), _avg_ranks(np.asarray(y))
    if np.ptp(rx) == 0 or np.ptp(ry) == 0:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])
