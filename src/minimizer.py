"""Klasik (w,k)-minimizer: art arda gelen w k-mer'in her penceresinden en küçüğü."""
import numpy as np

from .kmers import iter_windows


def minimizer_positions(order, w):
    """order[i] = i. k-mer'in sıralama değeri. Eşitlikte en soldaki seçilir.

    Dizide w'den az k-mer varsa pencere, simülatördeki gibi dizi boyuna kısalır.
    """
    n = len(order)
    if n == 0:
        return np.empty(0, dtype=np.int64)
    w = min(w, n)
    picked = np.zeros(n, dtype=bool)
    for start, block in iter_windows(order, w):
        picked[block.argmin(axis=1) + np.arange(start, start + len(block))] = True
    return np.flatnonzero(picked)


def expected_density(w):
    """Rastgele sıralamada beklenen yoğunluk."""
    return 2 / (w + 1)
