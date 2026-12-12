"""Plots the benchmark results of test_harness/benchmark.py as PNGs.

Reads results/benchmark/<genome>/{schemes,gaps,burden,divergence}.tsv for every
genome found there and writes, in
results/benchmark/plots/:

  accuracy_vs_burden.png          fraction of reads mapped correctly vs mutation burden,
                                  one line per scheme, one panel per genome, first panel
                                  the mean over all bacteria
  accuracy_vs_burden_mean.png     just the mean panel, larger
  conservation_vs_burden.png      seed conservation vs burden, with the ideal (seeds with
                                  no mutation inside) as a dashed ceiling
  conservation_vs_burden_mean.png
  fig1_conservation_narrow.png    the paper's Figure 1: the conservation mean panel at 4.6 x 3 in,
                                  bacteria only, no title, legend inside the plot
  density_tradeoff.png            accuracy and conservation at burden TRADEOFF_BURDEN vs
                                  measured density over the whole WINDOWS sweep (mean)
  density_tradeoff_accuracy.png   the same per genome
  density_tradeoff_conservation.png
  gaps.png                        distribution of gaps between consecutive seeds at w = W
  cost.png                        index size, reference build time and per-read time at
                                  w = W, mean over bacteria (dots = single genomes)
  cost.tsv                        the same numbers per genome, as a table
  accuracy_vs_read_divergence.png accuracy vs each read's own divergence (divergence.tsv)
  accuracy_vs_read_divergence_mean.png

Genomes in HUMAN (chr21) get their own panel at the end of each per-genome figure
(and their own row in cost.png) but are left out of the "All bacteria" mean.

Burden and divergence plots use w = W. Real-world divergence ranges are shaded:
0.1-1% Illumina error, 1-3% strain variation, 5% species boundary (95% ANI),
5-15% long-read error.

Rows with matched = no (the scheme missed the target density by more than 10%)
are drawn hollow and dashed and marked "density not matched" in the legend.
In the mean panels a point counts as not matched if it is not matched in any genome.

Usage, from the repo root (needs matplotlib: python3 -m pip install matplotlib):
  python3 test_harness/images.py

AI Disclosure: Claude was used to convert raw data from .tsv files into graphs. Not all graphs were used in the final report, but we prompted it for all the ones we were interested in just to see what the data showed. The graphs of interest were then selected and reported in the results.
Later, also asked it to redo figure 1 so that it was narrower so it could fit into the page limit.

"""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results" / "benchmark"
OUT = RESULTS / "plots"

HUMAN = {"chr21"}          # drawn as extra panels, kept out of the bacterial mean
W = 10                     # window for the burden, gap, cost and divergence plots (density 0.18)
TRADEOFF_BURDEN = 0.05     # burden for the density trade-off plot
MIN_BUCKET_READS = 50      # divergence buckets with fewer reads are not plotted
NCOLS = 4                  # panels per row in the per-genome figures

SCHEMES = ["minimizer", "syncmer", "freqmin", "bpe"]
LABELS = {"minimizer": "Random minimizer", "syncmer": "Closed syncmer",
          "freqmin": "Frequency minimizer", "bpe": "BPE"}
COLORS = {"minimizer": "#257de0", "syncmer": "#f47230", "freqmin": "#00b894", "bpe": "#f2a600"}
MARKERS = {"minimizer": "o", "syncmer": "s", "freqmin": "^", "bpe": "D"}
INK, INK2, GRID = "#222222", "#666666", "#e6e6e6"

# (lo %, hi %, label, grey); drawn as background bands. 5% is the species line.
RANGES = [(0.1, 1, "Illumina\nerror", "#f0f0f0"),
          (1, 3, "strain\nvariation", "#e2e2e2"),
          (5, 15, "long-read\nerror", "#ececec")]
SPECIES_LINE = 5

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "legend.frameon": False, "savefig.dpi": 160, "savefig.bbox": "tight",
})


# ------------------------------------------------------------------ reading

def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_genomes():
    genomes = {}
    for d in sorted(RESULTS.iterdir()):
        if d.name.startswith(".") or not d.is_dir():
            continue  # also skips macOS ._* files and the plots folder (no TSVs)
        if not (d / "burden.tsv").is_file():
            continue
        genomes[d.name] = {name: read_tsv(d / f"{name}.tsv")
                           for name in ("schemes", "gaps", "burden", "divergence")}
    return genomes


def human_label(name):
    return f"{name} (human, not in mean)"


def num(x):
    return float("nan") if x in ("", "NA") else float(x)


def matched_map(genome):
    """(scheme, w) -> True if the density was matched."""
    return {(r["scheme"], int(r["w"])): r["matched"] == "yes" for r in genome["schemes"]}


def mean(xs):
    xs = [x for x in xs if x == x]
    return sum(xs) / len(xs) if xs else float("nan")


# ----------------------------------------------------------------- drawing

def shade_ranges(ax, top_labels=True):
    ax.set_xscale("symlog", linthresh=0.1, linscale=0.5)
    ax.set_xlim(0, 15)
    ax.set_xticks([0, 0.1, 0.5, 1, 2, 5, 10, 15])
    ax.set_xticklabels(["0", "0.1", "0.5", "1", "2", "5", "10", "15"])
    for lo, hi, label, grey in RANGES:
        ax.axvspan(lo, hi, color=grey, zorder=0, lw=0)
        if top_labels:
            ax.text((lo * hi) ** 0.5, 1.0, label, transform=ax.get_xaxis_transform(),
                    ha="center", va="top", fontsize=6.5, color=INK2)
    ax.axvline(SPECIES_LINE, color=INK2, lw=0.8, ls=":", zorder=1)
    if top_labels:
        ax.text(SPECIES_LINE, 0.02, " 95% ANI", transform=ax.get_xaxis_transform(),
                ha="left", va="bottom", fontsize=6.5, color=INK2, rotation=90)


def draw_series(ax, scheme, xs, ys, matched):
    """One scheme's line; unmatched points hollow, unmatched segments dashed."""
    c, m = COLORS[scheme], MARKERS[scheme]
    pts = sorted(zip(xs, ys, matched))
    for (x0, y0, m0), (x1, y1, m1) in zip(pts, pts[1:]):
        ax.plot([x0, x1], [y0, y1], color=c, lw=2, ls="-" if (m0 and m1) else "--", zorder=3)
    for x, y, ok in pts:
        ax.plot([x], [y], marker=m, ms=5.5, color=c, mfc=c if ok else "white",
                mec="white" if ok else c, mew=0.8 if ok else 1.4, zorder=4, ls="none")


def legend_handles(any_unmatched, ideal=False):
    h = [Line2D([], [], color=COLORS[s], marker=MARKERS[s], lw=2, ms=5.5, mec="white",
                label=LABELS[s]) for s in SCHEMES]
    if ideal:
        h.append(Line2D([], [], color=INK, ls="--", lw=1.2, label="Ideal (seeds with no mutation)"))
    if any_unmatched:
        h.append(Line2D([], [], color=INK2, marker="o", mfc="white", ls="--", lw=1.5,
                        label="Density not matched"))
    return h


def panel_grid(n, w=3.4, h=2.8):
    nrows = (n + NCOLS - 1) // NCOLS
    ncols = min(n, NCOLS)
    fig, axes = plt.subplots(nrows, ncols, figsize=(w * ncols, h * nrows), squeeze=False)
    axes = axes.ravel()
    for ax in axes[n:]:
        ax.set_visible(False)
    return fig, axes[:n]


def finish(fig, axes, title, handles, path):
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.4 / fig.get_figheight()))
    # legend below the panels; bbox_inches="tight" grows the canvas to fit it
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0),
               ncol=min(len(handles), 3 if fig.get_figwidth() < 8 else 6), fontsize=8)
    fig.savefig(path)
    plt.close(fig)
    print(f"  wrote {path.relative_to(ROOT)}")


# ------------------------------------------------------- per-genome series

def burden_series(genome, metric, w=W):
    """scheme -> (burden %, value, matched) points at window w."""
    ok = matched_map(genome)
    out = defaultdict(list)
    for r in genome["burden"]:
        if int(r["w"]) == w:
            out[r["scheme"]].append((100 * num(r["burden"]), num(r[metric]),
                                     ok.get((r["scheme"], w), True)))
    return out


def divergence_series(genome, w=W, with_bucket=False):
    ok = matched_map(genome)
    out = defaultdict(list)
    for r in genome["divergence"]:
        if int(r["w"]) == w and int(r["reads"]) >= MIN_BUCKET_READS:
            pt = (100 * num(r["mean_divergence"]), num(r["correct"]), ok.get((r["scheme"], w), True))
            out[r["scheme"]].append(pt + (r["read_divergence"],) if with_bucket else pt)
    return out


def mean_divergence_series(genomes):
    """Mean over genomes per scheme and divergence bucket (buckets have a different
    mean divergence in each genome, so they are matched by label, not by x)."""
    acc = defaultdict(lambda: defaultdict(list))
    for g in genomes.values():
        for scheme, pts in divergence_series(g, with_bucket=True).items():
            for x, y, ok, bucket in pts:
                acc[scheme][bucket].append((x, y, ok))
    return {s: [(mean([p[0] for p in v]), mean([p[1] for p in v]), all(p[2] for p in v))
                for v in by_b.values()] for s, by_b in acc.items()}


def tradeoff_series(genome, metric):
    """scheme -> (measured density, value, matched) at TRADEOFF_BURDEN over all w."""
    ok = matched_map(genome)
    out = defaultdict(list)
    for r in genome["burden"]:
        if abs(num(r["burden"]) - TRADEOFF_BURDEN) < 1e-9:
            out[r["scheme"]].append((num(r["density"]), num(r[metric]),
                                     ok.get((r["scheme"], int(r["w"])), True)))
    return out


def mean_series(per_genome):
    """Average several genomes' series point by point (same x, i.e. same burden)."""
    acc = defaultdict(lambda: defaultdict(list))
    for series in per_genome:
        for scheme, pts in series.items():
            for x, y, ok in pts:
                acc[scheme][x].append((x, y, ok))
    out = {}
    for scheme, by_x in acc.items():
        out[scheme] = [(mean([p[0] for p in v]), mean([p[1] for p in v]), all(p[2] for p in v))
                       for v in by_x.values()]
    return out


def mean_tradeoff(genomes, metric):
    """Mean over genomes per (scheme, w), x = mean measured density."""
    acc = defaultdict(list)
    for g in genomes.values():
        ok = matched_map(g)
        for r in g["burden"]:
            if abs(num(r["burden"]) - TRADEOFF_BURDEN) < 1e-9:
                acc[(r["scheme"], int(r["w"]))].append(
                    (num(r["density"]), num(r[metric]), ok.get((r["scheme"], int(r["w"])), True)))
    out = defaultdict(list)
    for (scheme, _w), v in acc.items():
        out[scheme].append((mean([p[0] for p in v]), mean([p[1] for p in v]), all(p[2] for p in v)))
    return out


def plot_series(ax, series):
    unmatched = False
    for s in SCHEMES:
        pts = series.get(s)
        if pts:
            xs, ys, ok = zip(*pts)
            draw_series(ax, s, xs, ys, ok)
            unmatched |= not all(ok)
    return unmatched


# ------------------------------------------------------------------ figures

def divergence_figure(genomes, human, series_fn, ylabel, title, stem, ideal_fn=None, mean_fn=None):
    names = list(genomes)
    panels = [("All bacteria (mean of %d)" % len(names), mean_fn())] + \
             [(n, series_fn(genomes[n])) for n in names] + \
             [(human_label(n), series_fn(human[n])) for n in human]
    ideals = None
    if ideal_fn:
        ideals = [mean_series([ideal_fn(genomes[n]) for n in names])] + \
                 [ideal_fn(genomes[n]) for n in names] + [ideal_fn(human[n]) for n in human]

    def draw(ax, i, label, series, big=False):
        shade_ranges(ax, top_labels=(i == 0 or big))
        unmatched = plot_series(ax, series)
        if ideals:
            pts = sorted((x, y) for v in ideals[i].values() for x, y, _ in v)
            by_x = defaultdict(list)
            for x, y in pts:
                by_x[x].append(y)
            xs = sorted(by_x)
            ax.plot(xs, [mean(by_x[x]) for x in xs], color=INK, ls="--", lw=1.2, zorder=5)
        ax.set_title(label, loc="left", fontsize=9, color=INK)
        ax.set_xlabel("divergence (% of bases changed)")
        ax.set_ylabel(ylabel)
        return unmatched

    fig, axes = panel_grid(len(panels))
    unmatched = False
    for i, (ax, (label, series)) in enumerate(zip(axes, panels)):
        unmatched |= draw(ax, i, label, series)
    finish(fig, axes, f"{title} (w = {W})", legend_handles(unmatched, bool(ideal_fn)),
           OUT / f"{stem}.png")

    fig, ax = plt.subplots(figsize=(7, 4.2))
    unmatched = draw(ax, 0, panels[0][0], panels[0][1], big=True)
    finish(fig, [ax], f"{title} (w = {W})", legend_handles(unmatched, bool(ideal_fn)),
           OUT / f"{stem}_mean.png")


def tradeoff_figure(genomes, human):
    names = list(genomes)
    rows = [("correct", "accuracy (fraction correct)", "accuracy"),
            ("conservation", "seed conservation", "conservation")]
    title = f"at {100 * TRADEOFF_BURDEN:g}% divergence"
    # mean only: accuracy and conservation side by side
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    unmatched = False
    for ax, (metric, ylabel, _) in zip(axes, rows):
        unmatched |= plot_series(ax, mean_tradeoff(genomes, metric))
        ax.set_xlabel("density (seeds per k-mer)")
        ax.set_ylabel(ylabel)
    axes[0].set_title(f"All bacteria (mean of {len(names)})", loc="left", fontsize=9, color=INK)
    finish(fig, axes, f"Density trade-off {title}", legend_handles(unmatched),
           OUT / "density_tradeoff.png")
    # one grid per metric, panel per genome
    for metric, ylabel, word in rows:
        panels = [(f"All bacteria (mean of {len(names)})", mean_tradeoff(genomes, metric))] + \
                 [(g, tradeoff_series(genomes[g], metric)) for g in names] + \
                 [(human_label(g), tradeoff_series(human[g], metric)) for g in human]
        fig, axes = panel_grid(len(panels))
        unmatched = False
        for ax, (label, series) in zip(axes, panels):
            unmatched |= plot_series(ax, series)
            ax.set_title(label, loc="left", fontsize=9, color=INK)
            ax.set_xlabel("density (seeds per k-mer)")
            ax.set_ylabel(ylabel)
        finish(fig, axes, f"Density trade-off: {word} {title}", legend_handles(unmatched),
               OUT / f"density_tradeoff_{word}.png")


def gaps_figure(genomes, human):
    names = list(genomes)

    def fractions(g):
        out = defaultdict(dict)
        for r in g["gaps"]:
            if int(r["w"]) == W:
                out[r["scheme"]][int(r["gap"])] = num(r["count"])
        for s, h in out.items():
            total = sum(h.values()) or 1
            out[s] = {k: v / total for k, v in h.items()}
        return out

    per = {n: fractions(genomes[n]) for n in names}
    mean_h = defaultdict(lambda: defaultdict(float))
    for h in per.values():
        for s, d in h.items():
            for k, v in d.items():
                mean_h[s][k] += v / len(per)
    panels = [("All bacteria (mean)", mean_h)] + [(n, per[n]) for n in names] + \
             [(human_label(n), fractions(human[n])) for n in human]
    ok_any = defaultdict(lambda: True)
    for g in list(genomes.values()) + list(human.values()):
        for (s, w), ok in matched_map(g).items():
            if w == W:
                ok_any[s] &= ok

    fig, axes = panel_grid(len(panels))
    for ax, (label, h) in zip(axes, panels):
        for s in SCHEMES:
            if s not in h:
                continue
            ks = sorted(h[s])
            ax.step(ks, [h[s][k] for k in ks], where="mid", color=COLORS[s], lw=2,
                    ls="-" if ok_any[s] else "--")
        ax.set_title(label, loc="left", fontsize=9, color=INK)
        ax.set_xlabel("gap between consecutive seeds (bp)")
        ax.set_ylabel("fraction of gaps")
        seen = [k for d in h.values() for k, v in d.items() if v >= 0.001]
        ax.set_xlim(0, max(seen, default=W) + 1)  # cut the long, near-empty tail
    unmatched = not all(ok_any[s] for s in SCHEMES)
    handles = [Line2D([], [], color=COLORS[s], lw=2, label=LABELS[s]) for s in SCHEMES]
    if unmatched:
        handles.append(Line2D([], [], color=INK2, ls="--", lw=1.5, label="Density not matched"))
    finish(fig, axes, f"Gap distribution (w = {W}, target density {2 / (W + 1):.2f})",
           handles, OUT / "gaps.png")


def cost_figure(genomes, human):
    names = list(genomes)
    rows = []
    for n, g in list(genomes.items()) + list(human.items()):
        per_read = {}
        for r in g["burden"]:
            if int(r["w"]) == W and num(r["burden"]) == 0:
                per_read[r["scheme"]] = num(r["read_sample_us"]) + num(r["map_us"])
        for r in g["schemes"]:
            if int(r["w"]) != W:
                continue
            s = r["scheme"]
            rows.append({"genome": n, "scheme": s, "params": r["params"],
                         "density": r["density"], "matched": r["matched"],
                         "index_mb": num(r["index_bytes_compact"]) / 1e6,
                         "fit_s": num(r["fit_s"]), "ref_sample_s": num(r["ref_sample_s"]),
                         "index_build_s": num(r["index_build_s"]),
                         "build_s": num(r["fit_s"]) + num(r["ref_sample_s"]) + num(r["index_build_s"]),
                         "per_read_us": per_read.get(s, float("nan"))})

    cols = ["genome", "scheme", "params", "density", "matched", "index_mb", "fit_s",
            "ref_sample_s", "index_build_s", "build_s", "per_read_us"]
    with open(OUT / "cost.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(f"{r[c]:.3f}" if isinstance(r[c], float) else str(r[c])
                              for c in cols) + "\n")
    print(f"  wrote {(OUT / 'cost.tsv').relative_to(ROOT)}")

    metrics = [("index_mb", "index size (MB, packed)"),
               ("build_s", "reference build time (s)\nfit + sample + index"),
               ("per_read_us", "per-read time (µs)\nsample + map")]
    # one row of panels for the bacterial mean, one per human genome (much larger)
    groups = [(f"Bacteria, mean of {len(names)} (dots = single genomes)",
               [r for r in rows if r["genome"] in genomes])] + \
             [(human_label(n).replace(", not in mean", ""), [r for r in rows if r["genome"] == n])
              for n in human]
    fig, axes2 = plt.subplots(len(groups), 3, figsize=(11, 3.0 * len(groups)), squeeze=False)
    present = [s for s in SCHEMES if any(r["scheme"] == s for r in rows)]
    for gi, (glabel, grows) in enumerate(groups):
      axes = axes2[gi]
      axes[0].set_title(glabel, loc="left", fontsize=9, color=INK)
      for ax, (key, xlabel) in zip(axes, metrics):
        for i, s in enumerate(present):
            vals = [r[key] for r in grows if r["scheme"] == s]
            ok = all(r["matched"] == "yes" for r in grows if r["scheme"] == s)
            m = mean(vals)
            ax.barh(i, m, height=0.6, color=COLORS[s] if ok else "white",
                    edgecolor=COLORS[s], hatch=None if ok else "//", lw=1.5)
            ax.plot(vals, [i] * len(vals), "o", ms=3.5, color=INK, alpha=0.6, zorder=3)
            label = f"{m:,.0f}" if m >= 100 else f"{m:.3g}"
            ax.text(max(vals + [m]), i, "  " + label, va="center", ha="left", fontsize=8, color=INK)
        ax.set_yticks(range(len(present)))
        ax.set_yticklabels([LABELS[s] for s in present] if ax is axes[0] else [])
        ax.invert_yaxis()
        ax.set_xlabel(xlabel)
        ax.grid(axis="y", visible=False)
        ax.margins(x=0.25)
    axes = axes2.ravel()
    handles = [Line2D([], [], color=INK, marker="o", ls="none", ms=3.5, alpha=0.6,
                      label="single genome")]
    if any(r["matched"] != "yes" for r in rows):
        handles.append(plt.Rectangle((0, 0), 1, 1, fc="white", ec=INK2, hatch="//",
                                     label="Density not matched"))
    finish(fig, axes, f"Cost per scheme (w = {W})",
           handles, OUT / "cost.png")


def paper_fig1(genomes):
    """The paper's Figure 1: conservation_vs_burden_mean.png made compact
    (4.6 x 3.0 in, 300 dpi). No title or panel label (the caption says it) and the
    legend sits in the empty lower-left corner. Mean over the bacteria only, so
    chr21 is left out even if it is in genomes."""
    bacteria = [g for n, g in genomes.items() if n != "chr21"]
    series = mean_series([burden_series(g, "conservation") for g in bacteria])
    ideal = mean_series([burden_series(g, "ideal_conservation") for g in bacteria])

    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    shade_ranges(ax, top_labels=True)
    unmatched = plot_series(ax, series)
    by_x = defaultdict(list)   # ideal ceiling, the same for every scheme
    for pts in ideal.values():
        for x, y, _ in pts:
            by_x[x].append(y)
    xs = sorted(by_x)
    ax.plot(xs, [mean(by_x[x]) for x in xs], color=INK, ls="--", lw=1.2, zorder=5)
    ax.set_xlabel("divergence (% of bases changed)")
    ax.set_ylabel("seed conservation")
    ax.set_ylim(0.15, 1.05)
    handles = legend_handles(unmatched, ideal=True)
    for h in handles:
        if h.get_label().startswith("Ideal"):
            h.set_label("Ideal (no mutation in seed)")
    ax.legend(handles=handles, loc="lower left", fontsize=7, frameon=True, framealpha=0.9,
              edgecolor="none", borderpad=0.4, handlelength=2.2)
    fig.tight_layout(pad=0.3)
    path = OUT / "fig1_conservation_narrow.png"
    fig.savefig(path, dpi=300)
    plt.close(fig)
    print(f"  wrote {path.relative_to(ROOT)}")


# --------------------------------------------------------------------- main

def main():
    genomes = load_genomes()
    human = {n: genomes.pop(n) for n in list(genomes) if n in HUMAN}
    if not genomes:
        sys.exit(f"no results found in {RESULTS}")
    OUT.mkdir(parents=True, exist_ok=True)
    print(f"plotting {len(genomes)} bacteria: {', '.join(genomes)}"
          + (f"; human: {', '.join(human)}" if human else ""))
    names = list(genomes)

    divergence_figure(
        genomes, human, lambda g: burden_series(g, "correct"), "accuracy (fraction correct)",
        "Accuracy vs divergence", "accuracy_vs_burden",
        mean_fn=lambda: mean_series([burden_series(genomes[n], "correct") for n in names]))
    divergence_figure(
        genomes, human, lambda g: burden_series(g, "conservation"), "seed conservation",
        "Seed conservation vs divergence", "conservation_vs_burden",
        ideal_fn=lambda g: burden_series(g, "ideal_conservation"),
        mean_fn=lambda: mean_series([burden_series(genomes[n], "conservation") for n in names]))
    paper_fig1(genomes)
    tradeoff_figure(genomes, human)
    gaps_figure(genomes, human)
    cost_figure(genomes, human)
    divergence_figure(
        genomes, human, divergence_series, "accuracy (fraction correct)",
        "Accuracy vs per-read divergence", "accuracy_vs_read_divergence",
        mean_fn=lambda: mean_divergence_series(genomes))


if __name__ == "__main__":
    main()
