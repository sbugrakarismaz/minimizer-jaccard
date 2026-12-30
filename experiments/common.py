"""Deneylerin ortak yardımcıları: veri okuma, karşılaştırma satırı, CSV, paralel çalıştırma."""
import csv
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from src.jaccard import shared
from src.kmers import read_fasta

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
RESULTS = ROOT / "results"

RATES = (0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20)
PARAMS = ((15, 5), (21, 5), (21, 10), (31, 10), (31, 20))


def load(name):
    for path in (RAW / f"{name}.fa", RAW / f"{name}.fa.gz"):
        if path.exists():
            return read_fasta(path)[0][1]
    raise SystemExit(f"{name} yok. Önce çalıştırın: python data/download.py")


def compare(sets_a, sets_b, schemes, truth="all"):
    """Her şemanın tahminini doğru cevapla karşılaştıran satırları üretir.

    retention       : A'da seçilenlerin B'de de seçilme oranı
    retention_all   : aynı oran, tüm k-mer'lerle (mutasyonun kaçınılmaz etkisi)
    retention_intact: B'de hâlâ var olan k-mer'ler içinde seçimini koruyanların oranı
                      (bağlamdan bağımsız bir şemada tam 1)
    """
    full_a, full_b = sets_a[truth], sets_b[truth]
    both_full = shared(full_a, full_b)
    j_true = both_full / (len(full_a) + len(full_b) - both_full)
    for scheme in schemes:
        a, b = sets_a[scheme], sets_b[scheme]
        both, intact = shared(a, b), shared(a, full_b)
        j_est = both / (len(a) + len(b) - both)
        yield dict(scheme=scheme, j_true=j_true, j_est=j_est, error=j_est - j_true,
                   kept_a=len(a), kept_b=len(b), total_a=len(full_a), total_b=len(full_b),
                   retention=both / len(a), retention_all=both_full / len(full_a),
                   retention_intact=both / intact if intact else float("nan"))


def write_csv(name, rows):
    RESULTS.mkdir(exist_ok=True)
    path = RESULTS / name
    with open(path, "w", newline="", encoding="utf-8") as fh:
        out = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        for r in rows:
            out.writerow({k: f"{v:.8g}" if isinstance(v, float) else v for k, v in r.items()})
    print(f"yazıldı: results/{name} ({len(rows)} satır)", flush=True)


def run_parallel(func, tasks, workers=None):
    """Görevleri süreçlere dağıtır; sonuç sırası görev sırasıdır (yeniden üretilebilir)."""
    workers = min(workers or max(1, min(8, (os.cpu_count() or 2) - 2)), len(tasks))
    t0, rows = time.time(), []
    with ProcessPoolExecutor(workers) as pool:
        for i, part in enumerate(pool.map(func, tasks), 1):
            rows += part
            print(f"  {i}/{len(tasks)} görev, {time.time() - t0:.0f} sn", flush=True)
    return rows
