"""Mutasyon simülatörü: baz değişimi ve isteğe bağlı kısa indel."""
import numpy as np


def mutate(codes, rate, rng, indel_frac=0.0, mean_len=2.0):
    """Her bazda `rate` olasılıkla bir mutasyon olayı.

    Olayların indel_frac kadarı indeldir (yarısı ekleme, yarısı silme), kalanı baz
    değişimidir. Indel boyu, ortalaması mean_len olan geometrik dağılımdan gelir.
    indel_frac=0 iken dizi boyu ve konumlar korunur.
    """
    n = len(codes)
    out = codes.copy()
    event = np.flatnonzero(rng.random(n) < rate)
    kind = rng.random(len(event))

    subs = event[kind >= indel_frac]
    out[subs] = (out[subs] + rng.integers(1, 4, len(subs), dtype=np.uint8)) % 4
    if indel_frac == 0:
        return out

    ins = event[kind < indel_frac / 2]
    dele = event[(kind >= indel_frac / 2) & (kind < indel_frac)]
    depth = np.zeros(n + 1, dtype=np.int64)
    np.add.at(depth, dele, 1)
    np.add.at(depth, np.minimum(dele + rng.geometric(1 / mean_len, len(dele)), n), -1)
    keep = np.cumsum(depth[:-1]) == 0

    extra = np.zeros(n, dtype=np.int64)
    extra[ins] = rng.geometric(1 / mean_len, len(ins))
    count = keep + extra
    start = np.cumsum(count) - count
    result = np.repeat(out, count)
    original = np.zeros(len(result), dtype=bool)
    original[start[keep]] = True
    result[~original] = rng.integers(0, 4, int((~original).sum()), dtype=np.uint8)
    return result
