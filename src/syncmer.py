"""Closed syncmer (Edgar 2021): en küçük s-mer'i ilk ya da son konumda olan k-mer."""
import numpy as np

from .kmers import sliding


def syncmer_positions(smer_order, k, s):
    """smer_order[i] = i. s-mer'in sıralama değeri (kanonik s-mer hash'i ya da alfabetik).

    Karar yalnızca k-mer'in kendi içeriğine bağlıdır; komşu bazlar etkilemez.
    """
    span = k - s  # ilk s-mer ile son s-mer arasındaki uzaklık
    if span < 1:
        raise ValueError("s < k olmalı")
    if len(smer_order) <= span:
        return np.empty(0, dtype=np.int64)
    low = sliding(np.minimum, smer_order, span + 1)
    return np.flatnonzero((smer_order[:-span] == low) | (smer_order[span:] == low))


def expected_density(k, s):
    return 2 / (k - s + 1)


def matching_s(k, w):
    """2/(k-s+1) = 2/(w+1) olması için s = k - w."""
    s = k - w
    if s < 1:
        raise ValueError(f"k={k} için w={w} yoğunluğuna closed syncmer ile inilemez")
    return s
