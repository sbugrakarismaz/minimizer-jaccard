"""Ortak yapı taşları: 2 bit kodlama, (kanonik) k-mer'ler, hash, kayan min/maks, FASTA.

Baz kodları A=0, C=1, G=2, T=3; bunların dışındaki her harf (N vb.) 4 olur.
K-mer'ler uint64 içinde tutulduğu için k en fazla 32'dir.
"""
import gzip

import numpy as np

INVALID = 4
_LUT = np.full(256, INVALID, dtype=np.uint8)
for _i, _c in enumerate("ACGT"):
    _LUT[ord(_c)] = _LUT[ord(_c.lower())] = _i


def encode(seq):
    """str/bytes diziyi 0-3 kodlarına çevirir (ACGT dışı = 4)."""
    if isinstance(seq, str):
        seq = seq.encode("ascii")
    return _LUT[np.frombuffer(seq, dtype=np.uint8)]


def decode(codes):
    return np.frombuffer(b"ACGTN", dtype=np.uint8)[codes].tobytes().decode("ascii")


def read_fasta(path):
    """Tek ya da çok kayıtlı FASTA -> [(başlık, kod dizisi), ...]; .gz desteklenir."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rb") as fh:
        data = fh.read()
    out = []
    for rec in data.split(b">")[1:]:
        head, _, body = rec.partition(b"\n")
        body = body.replace(b"\n", b"").replace(b"\r", b"")
        out.append((head.decode("ascii").strip(), encode(body)))
    return out


def segments(codes, min_len=1):
    """N içermeyen, en az min_len uzunluktaki parçaları döndürür."""
    ok = np.concatenate(([False], codes < 4, [False]))
    edge = np.flatnonzero(ok[1:] != ok[:-1])
    return [codes[a:b] for a, b in zip(edge[::2], edge[1::2]) if b - a >= min_len]


def _pack(codes, k, reverse):
    """k-mer kodlarını ikiye katlayarak (log2 k adımda) kurar."""
    base = codes.astype(np.uint64)
    if reverse:
        base = np.uint64(3) - base
    acc, acc_len = None, 0
    block, block_len, rest = base, 1, k
    while True:
        if rest & 1:
            if acc is None:
                acc, acc_len = block, block_len
            else:
                acc = _join(acc, acc_len, block, block_len, reverse)
                acc_len += block_len
        rest >>= 1
        if not rest:
            return acc
        block = _join(block, block_len, block, block_len, reverse)
        block_len *= 2


def _join(x, nx, y, ny, reverse):
    """Soldaki nx-mer x ile hemen ardından gelen ny-mer y'yi birleştirir."""
    n = len(x) - ny if len(x) - ny < len(y) - nx else len(y) - nx
    left, right = x[:n], y[nx:nx + n]
    if reverse:  # ters tümleyende sağdaki parça başa geçer
        return (right << np.uint64(2 * nx)) | left
    return (left << np.uint64(2 * ny)) | right


def forward_kmers(codes, k):
    """Her konumdaki k-mer'in 2 bitlik kodu (alfabetik sıra = sayısal sıra)."""
    if not 1 <= k <= 32:
        raise ValueError("k 1 ile 32 arasında olmalı")
    if len(codes) < k:
        return np.empty(0, dtype=np.uint64)
    return _pack(codes, k, False)


def canonical_kmers(codes, k):
    """min(k-mer, ters tümleyeni): iki DNA ipliği aynı kümeyi verir."""
    fwd = forward_kmers(codes, k)
    if len(fwd) == 0:
        return fwd
    return np.minimum(fwd, _pack(codes, k, True))


def hash64(x, seed=0):
    """Tohumlu splitmix64: uint64 üzerinde birebir ve örten, hızlı karıştırıcı."""
    mask = (1 << 64) - 1
    z = x + np.uint64((0x9E3779B97F4A7C15 * (seed + 1)) & mask)
    z ^= z >> np.uint64(30)
    z *= np.uint64(0xBF58476D1CE4E5B9)
    z ^= z >> np.uint64(27)
    z *= np.uint64(0x94D049BB133111EB)
    z ^= z >> np.uint64(31)
    return z


def unique(x):
    """np.unique ile aynı sonuç; milyonlarca uint64'te sıralayıp ayıklamak çok daha hızlı."""
    if len(x) == 0:
        return x
    x = np.sort(x)
    return x[np.concatenate(([True], x[1:] != x[:-1]))]


def sim_hash(x, k):
    """Sunumdaki simülatörün (index.html) hash'i: mix(v + k*1000003) % 997.

    Yalnızca testlerde ve küçük örneklerde kullanılır; deneyler hash64 kullanır.
    """
    m32 = np.uint64(0xFFFFFFFF)
    c = np.uint64(0x45D9F3B)
    u = (np.asarray(x, dtype=np.uint64) + np.uint64(k * 1000003)) & m32
    for _ in range(2):
        u = ((u ^ (u >> np.uint64(16))) * c) & m32
    return (u ^ (u >> np.uint64(16))) % np.uint64(997)


def sliding(op, x, w):
    """Uzunluğu w olan her pencerede op (np.minimum / np.maximum); O(n log w)."""
    out, size = x, 1
    while size * 2 <= w:
        out = op(out[:-size], out[size:])
        size *= 2
    if size < w:
        shift = w - size
        out = op(out[:-shift], out[shift:])
    return out


def iter_windows(x, w, max_cells=1 << 16):
    """sliding_window_view'i işlemci önbelleğine sığan satır bloklarına böler."""
    view = np.lib.stride_tricks.sliding_window_view(x, w)
    rows = max(1, max_cells // w)
    for start in range(0, len(view), rows):
        yield start, view[start:start + rows]
