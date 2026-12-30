"""Randstrobe, derece 2 (Sahlin 2021): aralarındaki uzaklık değişken iki kısa strobe.

DİKKAT: strobemer bir k-mer değildir. Strobemer kümelerinin Jaccard'ı, k-mer
Jaccard'ından farklı bir niceliktir; ikisinin farkı "tahmin hatası" sayılmaz.
Bu yüzden örneklenmiş strobemer'lerin hatası, tüm strobemer'lerin Jaccard'ına
göre ölçülür. Uygulama yalnızca ileri ipliği kullanır (randstrobe ters tümleyene
göre simetrik değildir).
"""
import numpy as np

from .kmers import forward_kmers, hash64, iter_windows


def strobe_lengths(k):
    """Toplam uzunluğu k olan iki strobe; böylece k-mer ile aynı sayıda baz kullanılır."""
    return k - k // 2, k // 2


def randstrobes(codes, k, gap=20, seed=0):
    """Her başlangıç konumu için bir strobemer değeri (uint64) ve ikinci strobe'un konumu.

    İkinci strobe, ilkinin bitişinden sonraki `gap` aday konumdan hash'e göre seçilir.
    """
    l1, l2 = strobe_lengths(k)
    first = hash64(forward_kmers(codes, l1), seed)
    second = hash64(forward_kmers(codes, l2), seed + 1)
    n = len(second) - l1 - gap + 1
    if n <= 0:
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=np.int64)
    first = first[:n]
    pos2 = np.empty(n, dtype=np.int64)
    for start, block in iter_windows(second[l1:], gap):
        stop = start + len(block)
        pos2[start:stop] = (block ^ first[start:stop, None]).argmin(axis=1)
    pos2 += np.arange(n) + l1
    return hash64(first ^ hash64(second[pos2], seed + 2), seed + 3), pos2


def subsample(values, density, seed=0):
    """Hash eşiğiyle bağlamdan bağımsız örnekleme (yoğunluğu diğer şemalara eşitlemek için)."""
    return values[hash64(values, seed + 4) < np.uint64(int(density * 2**64))]
