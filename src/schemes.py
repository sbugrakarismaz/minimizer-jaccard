"""Bir diziyi, aynı yoğunluğa getirilmiş her şemanın k-mer kümesine çevirir."""
from dataclasses import dataclass

import numpy as np

from . import kmers
from .minimizer import expected_density, minimizer_positions
from .minmer import matching_window, minmer_positions
from .strobemer import randstrobes, subsample
from .syncmer import matching_s, syncmer_positions

SCHEMES = ("minimizer", "syncmer", "minmer")
MINMER_S = 10


@dataclass(frozen=True)
class Params:
    """k ve w minimizer'ı tanımlar; ötekiler 2/(w+1) yoğunluğuna göre ayarlanır."""
    k: int
    w: int
    minmer_s: int = MINMER_S

    @property
    def density(self):
        return expected_density(self.w)

    @property
    def syncmer_s(self):
        return matching_s(self.k, self.w)

    @property
    def minmer_w(self):
        return matching_window(self.density, self.minmer_s)


def positions(codes, canon, p, scheme, seed):
    """N içermeyen tek bir parçada seçilen k-mer konumları."""
    if scheme == "syncmer":
        s = p.syncmer_s
        smers = kmers.canonical_kmers(codes, s)
        return syncmer_positions(kmers.hash64(smers, seed), p.k, s)
    order = kmers.hash64(canon, seed)
    if scheme == "minimizer":
        return minimizer_positions(order, p.w)
    if scheme == "minmer":
        return minmer_positions(order, p.minmer_w, p.minmer_s)
    raise ValueError(scheme)


def sketch(codes, p, seed, schemes=SCHEMES):
    """{'all': tüm kanonik k-mer kümesi, şema: seçilen küme} ve {şema: konum yoğunluğu}."""
    total, parts, count = 0, {name: [] for name in ("all", *schemes)}, dict.fromkeys(schemes, 0)
    for seg in kmers.segments(codes, p.k):
        canon = kmers.canonical_kmers(seg, p.k)
        total += len(canon)
        parts["all"].append(canon)
        for name in schemes:
            pos = positions(seg, canon, p, name, seed)
            count[name] += len(pos)
            parts[name].append(canon[pos])
    sets = {name: kmers.unique(np.concatenate(v)) for name, v in parts.items()}
    return sets, {name: c / total for name, c in count.items()}


def strobemer_sketch(codes, p, seed):
    """(tüm strobemer kümesi, minimizer yoğunluğuna örneklenmiş küme)."""
    vals = [randstrobes(seg, p.k, seed=seed)[0] for seg in kmers.segments(codes, p.k)]
    full = kmers.unique(np.concatenate(vals))
    return full, subsample(full, p.density, seed)
