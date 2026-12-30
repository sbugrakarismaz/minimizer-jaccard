"""results/*.csv dosyalarından grafikleri (PNG) ve özet tabloyu (results/tables.md) üretir.

    python -m experiments.report
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter

from experiments.common import RESULTS
from src.jaccard import mae, rmse, spearman

INK, MUTED, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
STYLE = {  # renk şemaya aittir, grafikten grafiğe değişmez
    "minimizer": ("Minimizer", "#257de0", "o"),
    "syncmer": ("Closed syncmer", "#f47230", "s"),
    "minmer": ("Minmer (s=10), küme", "#00b894", "^"),
    "strobemer": ("Strobemer (kendi doğrusuna göre)", "#f2a600", "D"),
}
MAIN = (21, 10)
plt.rcParams.update({
    "font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 11, "text.color": INK,
    "axes.edgecolor": AXIS, "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.8, "axes.axisbelow": True, "axes.titlesize": 12, "axes.titlelocation": "left",
    "lines.linewidth": 2, "lines.markersize": 7, "legend.frameon": False, "savefig.dpi": 170,
})
tr = lambda x, d=2: f"{x:.{d}f}".replace(".", ",")


def comma(d):
    return FuncFormatter(lambda v, _: tr(v, d).replace("-", "−"))


def read(name):
    return pd.read_csv(RESULTS / f"{name}.csv")


def line(ax, x, g, key, label=None, **kw):
    """Tohum ortalaması; bant tohumlar arası en küçük–en büyük değer."""
    name, color, marker = STYLE[key]
    ax.plot(x, g.mean(), color=color, marker=marker, mec="white", mew=1, label=label or name, **kw)
    ax.fill_between(x, g.min(), g.max(), color=color, alpha=0.15, lw=0)


def finish(fig, name, title, legend_from=None):
    """Başlık ve ortak lejant için üstte inç cinsinden sabit yer bırakır."""
    h = fig.get_figheight()
    fig.text(0.012, 1 - 0.12 / h, title, ha="left", va="top", fontsize=14, fontweight="semibold")
    if legend_from is not None:
        fig.legend(*legend_from.get_legend_handles_labels(), loc="upper left",
                   bbox_to_anchor=(0.005, 1 - 0.42 / h), ncol=4, fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 1 - (0.45 if legend_from is None else 0.85) / h))
    fig.savefig(RESULTS / name)
    plt.close(fig)
    print("yazıldı: results/" + name)


def fig_error(e):
    d = e[(e["mode"] == "sub") & (e.k == MAIN[0]) & (e.w == MAIN[1])].copy()
    d["rel"] = 100 * d.error / d.j_true
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.4))
    for ax, col in zip(axes, ("error", "rel")):
        ax.axhline(0, color=AXIS, lw=1.2)
        for s in STYLE:
            g = d[d.scheme == s].groupby("rate")
            line(ax, g.j_true.mean(), g[col], s)
        ax.set_xlabel("Gerçek Jaccard")
    axes[0].set(title="Mutlak hata", ylabel="Tahmin − gerçek")
    axes[0].yaxis.set_major_formatter(comma(2))
    axes[1].set(title="Göreli hata (yatay eksen logaritmik)", ylabel="Gerçek Jaccard'ın yüzdesi", xscale="log")
    axes[1].yaxis.set_major_formatter(comma(0))
    axes[0].xaxis.set_major_formatter(comma(1))
    axes[1].xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",")))
    finish(fig, "fig1_error.png", "Aynı yoğunlukta yalnızca bağlama bağımlı şemalar düşük tahmin ediyor "
           "(E. coli, k=21, w=10)", axes[0])


def fig_params(e):
    combos = list(dict.fromkeys(zip(e.k, e.w)))
    fig, axes = plt.subplots(1, len(combos), figsize=(15, 4.4), sharey=True)
    for ax, (k, w) in zip(axes, combos):
        ax.axhline(0, color=AXIS, lw=1.2)
        for s in ("minimizer", "syncmer", "minmer"):
            g = e[(e["mode"] == "sub") & (e.k == k) & (e.w == w) & (e.scheme == s)].groupby("rate")
            line(ax, g.j_true.mean(), g.error, s, markersize=5)
        ax.set(title=f"k={k}, w={w}", xlabel="Gerçek Jaccard")
        ax.xaxis.set_major_formatter(comma(1))
    axes[0].set_ylabel("Tahmin − gerçek")
    axes[0].yaxis.set_major_formatter(comma(2))
    finish(fig, "fig2_params.png", "Sapmanın yönü parametreden bağımsız; pencere büyüdükçe artıyor", axes[0])


def fig_retention(e):
    d = e[(e["mode"] == "sub") & (e.k == MAIN[0]) & (e.w == MAIN[1])]
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.4))
    for ax, col in zip(axes, ("retention", "retention_intact")):
        for s in ("minimizer", "syncmer", "minmer"):
            g = d[d.scheme == s].groupby("rate")
            line(ax, g.rate.mean() * 100, g[col], s)
        ax.set(xlabel="Mutasyon oranı (%)", xticks=range(0, 21, 5))
        ax.yaxis.set_major_formatter(comma(1))
    g = d[d.scheme == "syncmer"].groupby("rate").retention_all.mean()
    axes[0].plot(g.index * 100, g, color=INK, lw=1.2, ls=(0, (4, 3)), label="Tüm k-mer'ler")
    axes[0].set(title="Seçilen k-mer'lerin öteki dizide de seçilme oranı", ylabel="Oran", ylim=(0, 1.03))
    axes[1].set(title="Bozulmamış k-mer'ler içinde seçimini koruyanlar", ylabel="Oran", ylim=(0.7, 1.03))
    axes[1].yaxis.set_major_formatter(comma(2))
    finish(fig, "fig3_retention.png", "Kayıp, mutasyonun dokunmadığı k-mer'lerin de seçimini yitirmesinden geliyor "
           "(E. coli, k=21, w=10)", axes[0])


def fig_minmer(local, sweep):
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.6))
    ax = axes[0]
    ax.axhline(0, color=AXIS, lw=1.2)
    for key, style, label, ls in (("minimizer", "minimizer", "Minimizer, küme", "-"),
                                  ("syncmer", "syncmer", "Closed syncmer, küme", "-"),
                                  ("minmer_set", "minmer", "Minmer, küme", "-"),
                                  ("minmer_minhash", "minmer", "Minmer, MinHash kestiricisi", "--")):
        g = local[local.estimator == key].groupby("rate")
        line(ax, g.j_true.mean(), g.bias, style, label, ls=ls)
    ax.set(title="Yerel: 1000 k-mer'lik pencereler", xlabel="Gerçek yerel Jaccard (ortalama)",
           ylabel="Ortalama hata (tahmin − gerçek)")
    ax.yaxis.set_major_formatter(comma(3))
    ax.xaxis.set_major_formatter(comma(1))
    ax.legend(fontsize=10, loc="best")
    ax = axes[1]
    ax.axhline(0, color=AXIS, lw=1.2)
    s_vals = sorted(sweep.minmer_s.unique())
    ramp = dict(zip((0.01, 0.05, 0.10), ("#84b9f3", "#257de0", "#0e3d7e")))
    for rate, color in ramp.items():
        g = sweep[np.isclose(sweep.rate, rate)].groupby("minmer_s")
        y = 100 * g.error.mean() / g.j_true.mean()
        ax.plot(range(len(s_vals)), y, color=color, marker="^", mec="white", mew=1,
                label=f"Mutasyon %{rate * 100:g}")
    ax.set_xticks(range(len(s_vals)), [str(s) for s in s_vals])
    ax.set(title="Küresel: yoğunluk sabit, s büyüyor (s=1 minimizer)", xlabel="Pencere başına seçilen k-mer, s",
           ylabel="Göreli hata (%)")
    ax.yaxis.set_major_formatter(comma(0))
    ax.legend(fontsize=10)
    finish(fig, "fig4_minmer.png", "Minmer'i yansız yapan şey, kümesi değil MinHash kestiricisi")


def fig_real(layers):
    titles = {"mito": "Primat mitokondrileri (k=15, w=10)", "bacteria": "Enterobacteriaceae (k=21, w=10)",
              "chr21": "İnsan–şempanze chr21"}
    pick = {"mito": (15, 10), "bacteria": (21, 10)}
    fig, axes = plt.subplots(1, len(layers), figsize=(5 * len(layers), 6.2), squeeze=False)
    for ax, (name, d) in zip(axes[0], layers.items()):
        if name in pick:
            d = d[(d.k == pick[name][0]) & (d.w == pick[name][1])]
        g = d.groupby(["scheme", "k", "w", "a", "b"])[["j_true", "j_est"]].mean().reset_index()
        lo, hi = g[["j_true", "j_est"]].min().min(), g[["j_true", "j_est"]].max().max()
        pad = 0.08 * (hi - lo)
        lim = (max(0, lo - pad), hi + pad)
        ax.plot(lim, lim, color=MUTED, lw=1, ls=(0, (4, 3)), label="Tam isabet")
        for s in ("minimizer", "syncmer", "minmer"):
            label, color, marker = STYLE[s]
            p = g[g.scheme == s]
            ax.scatter(p.j_true, p.j_est, s=60, color=color, marker=marker, ec="white", lw=1, label=label, zorder=3)
        if name == "chr21":
            for _, r in g[g.scheme == "syncmer"].iterrows():
                ax.annotate(f"k={r.k}, w={r.w}", (r.j_true, r.j_est), xytext=(-10, 6),
                            textcoords="offset points", ha="right", color=MUTED, fontsize=10)
        ax.set(title=titles[name], xlabel="Gerçek Jaccard", xlim=lim, ylim=lim, aspect="equal")
        ax.xaxis.set_major_formatter(comma(2))
        ax.yaxis.set_major_formatter(comma(2))
    axes[0][0].set_ylabel("Tahmin (tohum ortalaması)")
    finish(fig, "fig5_real.png", "Gerçek genomlarda da syncmer köşegende, ötekiler altında", axes[0][0])


def md_table(df):
    out = ["| " + " | ".join(df.columns) + " |", "|" + "|".join("---" for _ in df.columns) + "|"]
    return "\n".join(out + ["| " + " | ".join(map(str, r)) + " |" for r in df.itertuples(index=False)])


def summarize(d, by, corr_within):
    """Her grup için sapma, MAE, RMSE, Spearman. Spearman, corr_within grupları içinde hesaplanıp ortalanır."""
    rows = []
    for key, g in d.groupby(by, sort=False):
        rho = np.mean([spearman(x.j_true, x.j_est) for _, x in g.groupby(corr_within)])
        rows.append((*key, tr(g.error.mean(), 4), tr(mae(g.error), 4), tr(rmse(g.error), 4),
                     tr(100 * (g.error / g.j_true).mean(), 1), tr(rho, 4)))
    return pd.DataFrame(rows, columns=[*by, "ort. sapma", "MAE", "RMSE", "göreli hata (%)", "Spearman"])


def order_kept(d):
    """Tohumların yüzde kaçında, her türün ötekilere yakınlık sırası gerçek Jaccard'dakiyle aynı."""
    rows = []
    names = sorted({*d.a, *d.b})
    for (k, w, scheme), g in d.groupby(["k", "w", "scheme"], sort=False):
        human, every = [], []
        for _, x in g.groupby("seed"):
            same = {}
            for n in names:
                y = x[(x.a == n) | (x.b == n)]
                same[n] = y.j_true.rank().tolist() == y.j_est.rank().tolist()
            human.append(same["human"])
            every.append(all(same.values()))
        rows.append((k, w, scheme, f"{100 * np.mean(human):.0f}", f"{100 * np.mean(every):.0f}"))
    return pd.DataFrame(rows, columns=["k", "w", "scheme", "insana göre sıra doğru (%)", "beş türde de doğru (%)"])


def tables(e, local, sweep, layers, timing):
    order = [s for s in STYLE if s in set(e.scheme)]
    e = e.assign(scheme=pd.Categorical(e.scheme, order)).sort_values(["mode", "k", "w", "scheme"], ascending=[False, True, True, True])
    e["scheme"] = e.scheme.astype(str)
    parts = ["# Özet tablolar", "`python -m experiments.report` tarafından üretilir; elle değiştirmeyin.",
             "Sapma = tahmin − gerçek. Strobemer'in gerçeği, tüm strobemer'lerin Jaccard'ıdır."]
    parts += ["## Deney 1: E. coli, %0,5–20 mutasyon, 5 tohum",
              md_table(summarize(e, ["mode", "k", "w", "scheme"], "seed"))]
    m = e[(e["mode"] == "sub") & (e.k == MAIN[0]) & (e.w == MAIN[1])]
    pv = m.groupby(["rate", "scheme"]).agg(j_true=("j_true", "mean"), error=("error", "mean"), sd=("error", "std"),
                                         intact=("retention_intact", "mean")).reset_index()
    pv = pd.DataFrame(dict(mutasyon=[f"%{100 * r:g}".replace(".", ",") for r in pv.rate], scheme=pv.scheme,
                           gerçek=[tr(x, 4) for x in pv.j_true], sapma=[tr(x, 4) for x in pv.error],
                           std=[tr(x, 5) for x in pv.sd], korunma=[tr(x, 3) for x in pv.intact]))
    parts += ["### k=21, w=10, yalnızca baz değişimi", md_table(pv)]
    dn = e[e["mode"] == "sub"].groupby(["k", "w", "scheme"], sort=False).agg(d=("density", "mean"), n=("kept_a", "mean")).reset_index()
    dn = pd.DataFrame(dict(k=dn.k, w=dn.w, scheme=dn.scheme, yoğunluk=[tr(x, 4) for x in dn.d],
                           beklenen=[tr(2 / (w + 1), 4) for w in dn.w], saklanan=[f"{x:.0f}" for x in dn.n]))
    parts += ["### Yoğunluk ve saklanan farklı k-mer sayısı (özgün genom)", md_table(dn)]
    lc = local.groupby(["rate", "estimator"], sort=False)[["density", "j_true", "bias", "mae", "rmse"]].mean().reset_index()
    for c in ("density", "j_true", "bias", "mae", "rmse"):
        lc[c] = [tr(x, 4) for x in lc[c]]
    parts += [f"## Deney 2a: Yerel Jaccard (1000 k-mer'lik pencereler, minmer s={local.minmer_s.iloc[0]})", md_table(lc)]
    sw = sweep.assign(rel=100 * sweep.error / sweep.j_true).pivot_table(index=["minmer_s", "minmer_w"], columns="rate", values="rel").reset_index()
    sw.columns = [c if isinstance(c, str) else f"%{100 * c:g}" for c in sw.columns]
    for c in sw.columns[2:]:
        sw[c] = [tr(x, 1) for x in sw[c]]
    parts += ["## Deney 2b: Minmer kümesinin göreli hatası (%), sütunlar mutasyon oranı", md_table(sw)]
    for name, d in layers.items():
        if name == "chr21":
            t = d.groupby(["k", "w", "scheme"], sort=False)[["j_true", "j_est", "error", "density_a", "retention_intact"]].mean().reset_index()
            for c in t.columns[3:]:
                t[c] = [tr(x, 4) for x in t[c]]
            parts += ["## Deney 3: İnsan–şempanze chr21, 3 tohum", md_table(t)]
        else:
            parts += [f"## Deney 3: {name}", md_table(summarize(d, ["k", "w", "scheme"], "seed"))]
            if name == "mito":
                parts += ["### Akrabalık sırası", md_table(order_kept(d))]
    t = timing.copy()
    for c in ("median_s", "min_s", "max_s"):
        t[c] = [tr(x, 2) for x in t[c]]
    parts += ["## Deney 4: Süre (E. coli, tek süreç, 5 tekrar, saniye)", md_table(t)]
    (RESULTS / "tables.md").write_text("\n\n".join(parts) + "\n", encoding="utf-8", newline="\n")
    print("yazıldı: results/tables.md")


def main():
    e, local, sweep, timing = map(read, ("exp1_ecoli", "exp2_local", "exp2_minmer_s", "exp4_timing"))
    layers = {n: read(f"exp3_{n}") for n in ("mito", "bacteria", "chr21")}
    fig_error(e)
    fig_params(e)
    fig_retention(e)
    fig_minmer(local, sweep)
    fig_real(layers)
    tables(e, local, sweep, layers, timing)


if __name__ == "__main__":
    main()
