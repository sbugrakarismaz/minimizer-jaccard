"""Bütün deneyleri sırayla çalıştırır, ardından grafik ve tabloları üretir.

    python -m experiments.run_all
"""
import subprocess
import sys

from experiments.common import ROOT

STEPS = ("exp1_ecoli", "exp2_minmer", "exp3_genomes", "exp4_timing", "report")

if __name__ == "__main__":
    for step in STEPS:
        print(f"== {step}", flush=True)
        subprocess.run([sys.executable, "-m", f"experiments.{step}"], cwd=ROOT, check=True)
