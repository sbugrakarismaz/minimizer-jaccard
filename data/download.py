"""Deneylerde kullanılan genomları indirir ve doğrular. Dosyalar depoya girmez.

    python data/download.py                 # hepsi (yaklaşık 60 MB)
    python data/download.py ecoli mito      # yalnızca seçilen gruplar

Doğrulama: NCBI kayıtlarında başlıktaki erişim numarası ve dizi boyu, hg38 chr21'de
UCSC'nin yayımladığı MD5, panTro6 chr21'de dizi boyu denetlenir.
"""
import argparse
import gzip
import hashlib
import ssl
import struct
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import certifi
import numpy as np

RAW = Path(__file__).resolve().parent / "raw"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath/"

# grup -> {kısa ad: (erişim numarası, beklenen uzunluk)}
NCBI = {
    "ecoli": {"ecoli_k12": ("NC_000913.3", 4641652)},
    "mito": {
        "human": ("NC_012920.1", 16569),
        "chimp": ("NC_001643.1", 16554),
        "gorilla": ("NC_001645.1", 16364),
        "orangutan": ("NC_002083.1", 16499),  # Pongo abelii
        "gibbon": ("NC_002082.1", 16472),     # Hylobates lar
    },
    "bacteria": {
        "ecoli_o157": ("NC_002695.2", 5498578),
        "ecoli_cft073": ("NC_004431.1", 5231428),
        "shigella": ("NC_004337.2", 4607202),
        "e_fergusonii": ("NC_011740.1", 4588711),
        "salmonella": ("NC_003197.2", 4857450),
        "citrobacter": ("NC_009792.1", 4720462),
        "klebsiella": ("NC_016845.1", 5333942),
    },
}
# Windows'ta Python'ın gördüğü sertifika deposu eksik olabildiği için certifi kullanılır.
TLS = ssl.create_default_context(cafile=certifi.where())


def fetch(url, byte_range=None):
    req = urllib.request.Request(url, headers={"User-Agent": "minimizer-jaccard/1.0"})
    if byte_range:
        req.add_header("Range", "bytes={}-{}".format(*byte_range))
    with urllib.request.urlopen(req, timeout=300, context=TLS) as r:
        if byte_range and r.status != 206:
            raise RuntimeError("Sunucu kısmi indirmeyi desteklemiyor: " + url)
        return r.read()


def save(path, data):
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_bytes(data)
    tmp.replace(path)
    print(f"  {path.name}: {len(data) / 1e6:.2f} MB, sha256 {hashlib.sha256(data).hexdigest()[:16]}")


def get_ncbi(name, acc, length):
    path = RAW / f"{name}.fa"
    if path.exists():
        return print(f"  {path.name}: zaten var")
    query = dict(db="nuccore", id=acc, rettype="fasta", retmode="text")
    data = fetch(EFETCH + urllib.parse.urlencode(query))
    head, _, body = data.partition(b"\n")
    got = len(b"".join(body.split()))
    if not head.startswith(b">" + acc.encode()) or got != length:
        raise RuntimeError(f"{acc}: beklenmeyen içerik ({head[:60]!r}, {got} baz)")
    save(path, data)


def get_hg38_chr21():
    path = RAW / "hg38_chr21.fa.gz"
    if path.exists():
        return print(f"  {path.name}: zaten var")
    sums = fetch(UCSC + "hg38/chromosomes/md5sum.txt").decode().split("\n")
    want = next(line.split()[0] for line in sums if line.endswith(" chr21.fa.gz"))
    data = fetch(UCSC + "hg38/chromosomes/chr21.fa.gz")
    if hashlib.md5(data).hexdigest() != want:
        raise RuntimeError("hg38 chr21: MD5 uyuşmuyor")
    save(path, data)


def get_2bit_sequence(url, chrom):
    """UCSC .2bit dosyasından yalnızca tek kromozomu kısmi HTTP istekleriyle okur.

    panTro6 kromozomları ayrı FASTA olarak yayımlanmıyor; tüm 2bit 795 MB.
    Biçim: https://genome.ucsc.edu/FAQ/FAQformat.html#format7
    """
    head = fetch(url, (0, 1 << 20))
    magic, version, count, _ = struct.unpack("<4I", head[:16])
    if magic != 0x1A412743 or version != 0:
        raise RuntimeError("Tanınmayan 2bit dosyası")
    pos, index = 16, {}
    for _ in range(count):
        n = head[pos]
        name = head[pos + 1:pos + 1 + n].decode()
        index[name] = struct.unpack("<I", head[pos + 1 + n:pos + 5 + n])[0]
        pos += 5 + n
    start = index[chrom]
    later = [o for o in index.values() if o > start]
    rec = fetch(url, (start, (min(later) if later else start + (1 << 28)) - 1))

    size, n_blocks = struct.unpack("<2I", rec[:8])
    p = 8
    n_start = np.frombuffer(rec, "<u4", n_blocks, p)
    n_len = np.frombuffer(rec, "<u4", n_blocks, p + 4 * n_blocks)
    p += 8 * n_blocks
    m_blocks = struct.unpack("<I", rec[p:p + 4])[0]
    p += 4 + 8 * m_blocks + 4
    packed = np.frombuffer(rec, np.uint8, (size + 3) // 4, p)
    codes = np.stack([(packed >> s) & 3 for s in (6, 4, 2, 0)], axis=1).ravel()[:size]
    seq = np.frombuffer(b"TCAG", np.uint8)[codes].copy()  # 2bit sırası T, C, A, G
    for a, n in zip(n_start, n_len):
        seq[a:a + n] = ord("N")
    return seq


def get_pantro6_chr21():
    path = RAW / "panTro6_chr21.fa.gz"
    if path.exists():
        return print(f"  {path.name}: zaten var")
    seq = get_2bit_sequence(UCSC + "panTro6/bigZips/panTro6.2bit", "chr21")
    save(path, gzip.compress(b">panTro6 chr21\n" + seq.tobytes() + b"\n", 6, mtime=0))
    print(f"  panTro6 chr21: {len(seq)} baz, {(seq == ord('N')).sum()} N")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("groups", nargs="*", help="ecoli, mito, bacteria, chr21 (boş: hepsi)")
    groups = ap.parse_args().groups or [*NCBI, "chr21"]
    unknown = set(groups) - {*NCBI, "chr21"}
    if unknown:
        ap.error(f"bilinmeyen grup: {', '.join(sorted(unknown))}")
    RAW.mkdir(exist_ok=True)
    for g in groups:
        print(g)
        if g == "chr21":
            get_hg38_chr21()
            get_pantro6_chr21()
        else:
            for name, (acc, length) in NCBI[g].items():
                get_ncbi(name, acc, length)


if __name__ == "__main__":
    sys.exit(main())
