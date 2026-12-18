#!/usr/bin/env python3
"""Figure 4 - CARINA v0.4.0 external-memory scaling to the full 3.1-Gb diploid human genome (GIAB HG002).

Every plotted number is read from benchmarks/hg002_wgs_3gb_scaling.json; nothing is typed by hand.
Usage:  python figures/make_fig4_wgs3gb.py        (writes PNG + PDF beside this file)
"""
import json, os, re
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(os.path.dirname(HERE), "benchmarks", "hg002_wgs_3gb_scaling.json")))

# ---------------------------------------------------------------- style (matches make_figures.py)
NAVY, GOLD, TEAL = "#2E3B8E", "#D98E00", "#2A9D8F"
GREY, LIGHT, BAND, INK = "#8C8C8C", "#D9D9D9", "#F5F6FA", "#222222"
GOLD_TXT = "#9A6500"   # darker gold for text on white (contrast)
HALO = [pe.withStroke(linewidth=2.0, foreground="white")]
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": 7,
    "axes.labelsize": 7.6, "xtick.labelsize": 6.8, "ytick.labelsize": 6.8,
    "axes.linewidth": 0.75, "axes.edgecolor": "#2A2A2A", "axes.grid": False,
    "xtick.major.size": 3, "ytick.major.size": 3, "xtick.major.width": 0.75,
    "ytick.major.width": 0.75, "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False, "figure.facecolor": "white", "savefig.facecolor": "white",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
W, H = 7.8, 8.75
fig = plt.figure(figsize=(W, H))


def axes_in(x, y, w, h, **kw):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H], **kw)


def despine(ax, left=False):
    for s in ("top", "right") + (("left",) if left else ()):
        ax.spines[s].set_visible(False)


def panel(x, y, letter, title):
    fig.text(x / W, 1 - y / H, letter, fontsize=11.5, fontweight="bold", color="#111111", va="baseline")
    fig.text((x + 0.19) / W, 1 - y / H, title, fontsize=8.3, color=INK, va="baseline")


# ---------------------------------------------------------------- data
def pick(runs, prefix):
    return next(r for r in runs if r["label"].startswith(prefix))


def read_gb(key):
    """Sequenced read bases (Gb) parsed from the dataset provenance string."""
    return float(re.search(r"([\d.]+) Gb [\d.]+x", D["dataset_provenance"][key]).group(1))


SCALES = [  # (name, read Gb, CARINA trio run, hifiasm trio run)
    ("chr20", read_gb("rung2_chr20"),
     pick(D["rung2_hg002_chr20"]["carina_v040"], "CARINA_v0.4.0_Trio"),
     pick(D["rung2_hg002_chr20"]["hifiasm_trio"], "hifiasm_0.25.0_Trio")),
    ("chr1", read_gb("rung3_chr1"),
     pick(D["rung3_hg002_chr1"], "CARINA_v0.4.0_Trio"), pick(D["rung3_hg002_chr1"], "hifiasm_0.25.0_Trio")),
    ("whole genome", read_gb("rung4_wgs_3gb"),
     pick(D["rung4_hg002_wgs_3gb"], "CARINA_v0.4.0_Trio"), pick(D["rung4_hg002_wgs_3gb"], "hifiasm_0.25.0_Trio")),
]
WGS_C, WGS_H = SCALES[2][2], SCALES[2][3]
ST = D["carina_wgs_3gb_stage_timing_s"]
n_reads = int(re.search(r"([\d,]+) reads", D["dataset_provenance"]["rung4_wgs_3gb"]).group(1).replace(",", ""))
gb = np.array([s[1] for s in SCALES])


def scaling_axis(ax, ylabel):
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(gb[0] / 3.6, gb[-1] * 5.5)
    ax.set_xticks(gb)
    ax.set_xticklabels([f"{n}\n{g:.2f} Gb" for n, g, *_ in SCALES])
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.set_xlabel("HG002 HiFi read set (sequenced bases, log scale)")
    ax.set_ylabel(ylabel)
    ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    despine(ax)


def two_series(ax, yc, yh, fmt):
    ax.plot(gb, yh, color=GOLD, lw=1.3, marker="s", ms=5.5, mec="white", mew=0.6, zorder=3)
    ax.plot(gb, yc, color=NAVY, lw=1.6, marker="o", ms=6, mec="white", mew=0.6, zorder=4)
    for g, c, h in zip(gb, yc, yh):
        up_c = c > h   # label the higher series above its mark, the lower one below
        ax.annotate(fmt(c), (g, c), xytext=(-6, 6) if up_c else (7, -5), textcoords="offset points",
                    ha="right" if up_c else "left", va="bottom" if up_c else "top", color=NAVY, fontsize=6.8, fontweight="bold",
                    path_effects=HALO, zorder=6)
        ax.annotate(fmt(h), (g, h), xytext=(7, -5) if up_c else (-6, 6), textcoords="offset points",
                    ha="left" if up_c else "right", va="top" if up_c else "bottom", color=GOLD_TXT, fontsize=6.8,
                    path_effects=HALO, zorder=6)


def series_key(ax, x=0.03, y=0.97):
    ax.plot([], [], color=NAVY, lw=1.6, marker="o", ms=6, mec="white", mew=0.6, label="CARINA ext-mem (trio)")
    ax.plot([], [], color=GOLD, lw=1.3, marker="s", ms=5.5, mec="white", mew=0.6, label="hifiasm 0.25.0 (trio)")


# ---------------------------------------------------------------- A  runtime
LX, RX, AW, AH = 0.62, 4.52, 3.0, 2.05
TOP = 0.62
panel(LX - 0.5, 0.3, "A", "End-to-end wall-clock time, 32 cores")
axA = axes_in(LX, TOP, AW, AH)
tc = np.array([s[2]["wall_s"] / 60 for s in SCALES]); th = np.array([s[3]["wall_s"] / 60 for s in SCALES])
two_series(axA, tc, th, lambda v: f"{v:.1f} min" if v < 100 else f"{v:.0f} min")
scaling_axis(axA, "Wall-clock time (min, log scale)")
axA.set_ylim(tc.min() / 2.6, th.max() * 28)
for g, c, h in zip(gb, tc, th):
    r = h / c
    txt = f"{r:.2f}\u00d7\nfaster" if r >= 1 else f"{1 / r:.2f}\u00d7\nslower"
    axA.text(g, 0.84, txt, transform=axA.get_xaxis_transform(), ha="center", va="center",
                 fontsize=7.2, color=NAVY, fontweight="bold" if r >= 1 else "normal",
                 bbox=dict(boxstyle="round,pad=0.25", fc=BAND, ec="none"))
series_key(axA)
axA.legend(loc="lower right", fontsize=6.8, handlelength=2.0, borderaxespad=0.2)
axA.text(0.02, 0.97, "CARINA relative to hifiasm:", transform=axA.transAxes, fontsize=6.6, color="#555555", va="top")

# ---------------------------------------------------------------- B  memory
panel(RX - 0.5, 0.3, "B", "Peak memory (resident set size, wait4)")
axB = axes_in(RX, TOP, AW, AH)
mc = np.array([s[2]["peak_rss_gb"] for s in SCALES]); mh = np.array([s[3]["peak_rss_gb"] for s in SCALES])
two_series(axB, mc, mh, lambda v: f"{v:.1f} GB" if v < 100 else f"{v:.0f} GB")
scaling_axis(axB, "Peak RSS (GB, log scale)")
axB.set_ylim(mc.min() / 4.2, mh.max() * 9)
axB.set_yticks([10, 20, 50, 100])
ecovl = ST["peak_rss_ec_ovl_gb"]
axB.plot([gb[-1]], [ecovl], marker="o", ms=6, mfc="white", mec=NAVY, mew=1.2, ls="none", zorder=4)
axB.plot([gb[-1], gb[-1]], [ecovl, mc[-1]], color=NAVY, lw=0.8, ls=(0, (2, 2)), zorder=2)
axB.annotate(f"{ecovl:.1f} GB peak during\nerror correction +\noverlap (open circle)", (gb[-1], ecovl),
             xytext=(-14, -8), textcoords="offset points", ha="left", va="top", fontsize=6.4, color=NAVY,
             linespacing=1.15)
for g, c, h in zip(gb, mc, mh):
    axB.text(g, 0.84, f"{(1 - c / h) * 100:.0f}%\nless", transform=axB.get_xaxis_transform(),
                 ha="center", va="center", fontsize=7.2, color=NAVY, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.25", fc=BAND, ec="none"))
series_key(axB)
axB.legend(loc="lower right", fontsize=6.8, handlelength=2.0, borderaxespad=0.2)
axB.text(0.02, 0.97, "CARINA total peak relative to hifiasm:", transform=axB.transAxes, fontsize=6.6,
         color="#555555", va="top")

# ---------------------------------------------------------------- C  accuracy / contiguity
CY = 3.85
panel(LX - 0.5, CY, "C", "Whole-genome assembly quality, hap1 and hap2")
METRICS = [  # (title, sense, getter, formatter, log?)
    ("Switch error (%)", "lower is better", lambda a: a["switch_err_pct"], lambda v: f"{v:.2f}", False),
    ("Hamming error (%)", "lower is better", lambda a: a["hamming_err_pct"], lambda v: f"{v:.2f}", False),
    ("Base quality (yak QV)", "higher is better", lambda a: a["qv_adj"], lambda v: f"{v:.1f}", False),
    ("Contig N50 (Mb, log scale)", "higher is better", lambda a: a["n50"] / 1e6,
     lambda v: f"{v:.2f}" if v < 10 else f"{v:.1f}", True),
    ("Longest contig (Mb, log scale)", "higher is better", lambda a: a["max_ctg"] / 1e6,
     lambda v: f"{v:.2f}" if v < 10 else f"{v:.1f}", True),
]
RH, RG = 0.36, 0.46   # row height and gap (inches)
CX, CW = LX + 0.32, AW - 0.42
y0 = CY + 0.66
for i, (name, sense, get, fmt, log) in enumerate(METRICS):
    ax = axes_in(CX, y0 + i * (RH + RG), CW, RH)
    vals = []
    for j, hap in enumerate(("hap1", "hap2")):
        c, h = get(WGS_C["assemblies"][hap]), get(WGS_H["assemblies"][hap])
        vals += [c, h]
        ax.plot([c, h], [j, j], color=LIGHT, lw=2.2, zorder=1, solid_capstyle="round")
        ax.plot([h], [j], marker="s", ms=5.5, color=GOLD, mec="white", mew=0.6, ls="none", zorder=3)
        ax.plot([c], [j], marker="o", ms=6, color=NAVY, mec="white", mew=0.6, ls="none", zorder=4)
        c_left = c <= h
        ax.annotate(fmt(c), (c, j), xytext=(-6 if c_left else 6, 0), textcoords="offset points",
                    ha="right" if c_left else "left", va="center", color=NAVY, fontsize=6.6, fontweight="bold")
        ax.annotate(fmt(h), (h, j), xytext=(6 if c_left else -6, 0), textcoords="offset points",
                    ha="left" if c_left else "right", va="center", color=GOLD_TXT, fontsize=6.6)
    lo, hi = min(vals), max(vals)
    if log:
        ax.set_xscale("log"); ax.set_xlim(lo / 2.4, hi * 2.4)
        ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    elif name.startswith("Base"):
        pad = (hi - lo) * 0.22; ax.set_xlim(lo - pad, hi + pad)
    else:
        ax.set_xlim(0, hi * 1.3)
    ax.set_ylim(1.6, -0.6); ax.set_yticks([0, 1]); ax.set_yticklabels(["hap1", "hap2"])
    ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", labelsize=6.2, pad=1.5, length=2.2)
    despine(ax, left=True)
    ax.text(0, 1.04, name, transform=ax.transAxes, fontsize=6.9, color=INK, va="bottom", ha="left")
    ax.text(1, 1.04, sense, transform=ax.transAxes, fontsize=6.2, color="#666666", va="bottom", ha="right",
            style="italic")
ky = 1 - (CY + 0.24) / H
fig.lines.append(mpl.lines.Line2D([CX / W], [ky], marker="o", ms=6, color=NAVY, mec="white", mew=0.6,
                                  transform=fig.transFigure))
fig.text((CX + 0.09) / W, ky, "CARINA ext-mem (trio)", color=NAVY, fontsize=6.8, fontweight="bold", va="center")
fig.lines.append(mpl.lines.Line2D([(CX + 1.38) / W], [ky], marker="s", ms=5.5, color=GOLD, mec="white", mew=0.6,
                                  transform=fig.transFigure))
fig.text((CX + 1.47) / W, ky, "hifiasm 0.25.0 (trio)", color=GOLD_TXT, fontsize=6.8, va="center")

# ---------------------------------------------------------------- D  stage breakdown
total = ST["total_wall_s"]
panel(RX - 0.5, CY, "D", f"CARINA whole-genome run by stage ({total:,.0f} s = {total / 3600:.2f} h)")
STAGES = [  # (json key, plain label, is index/graph stage) - pipeline order
    ("load_2bit_mmap", "Load reads (2-bit, mmap)", False),
    ("trio_yak_label", "Trio k-mer read labelling", False),
    ("ec_index_64shard", "Correction index (64 shards)", True),
    ("ec_round1_haplotype", "Error correction, round 1", False),
    ("ovl_index_64shard", "Overlap index (64 shards)", True),
    ("ovl_discovery_phasing", "Overlap discovery + phasing", False),
    ("string_graph_tr_unzip", "String graph construction", True),
    ("chunked_polishing", "Chunked polishing", False),
]
assert set(k for k, *_ in STAGES) == set(k for k in ST if not k.startswith(("total", "peak")))
axD = axes_in(RX + 1.02, CY + 0.52, AW - 1.02, 2.95)
mins = np.array([ST[k] / 60 for k, *_ in STAGES])
cols = [TEAL if hl else NAVY for *_, hl in STAGES]
ypos = np.arange(len(STAGES))
axD.barh(ypos, mins, height=0.62, color=cols, lw=0, zorder=3)
for y, (k, lab, hl), m in zip(ypos, STAGES, mins):
    axD.text(m + mins.max() * 0.025, y, f"{m:.1f} min \u00b7 {ST[k] / total * 100:.1f}%", va="center", ha="left",
             fontsize=6.5, color="#1B7A6E" if hl else INK, fontweight="bold" if hl else "normal")
axD.set_yticks(ypos); axD.set_yticklabels([s[1] for s in STAGES])
for t, (*_, hl) in zip(axD.get_yticklabels(), STAGES):
    t.set_color("#1B7A6E" if hl else INK)
axD.set_ylim(len(STAGES) - 0.5, -0.5); axD.set_xlim(0, mins.max() * 1.62)
axD.tick_params(axis="y", length=0)
axD.set_xlabel("Wall-clock time (min); % of total run")
despine(axD)
small = sum(ST[k] for k, _, hl in STAGES if hl)
ssum = sum(ST[k] for k, *_ in STAGES)
fig.text((RX - 0.31) / W, 1 - (CY + 0.52 + 2.95 + 0.52) / H,
         f"Both sharded indexes and the string graph together:\n{small / 60:.1f} min, "
         f"{small / total * 100:.1f}% of the run.",
         fontsize=6.9, color="#1B7A6E", fontweight="bold", va="top")
fig.text((RX - 0.31) / W, 1 - (CY + 0.52 + 2.95 + 0.86) / H,
         f"Stage timers sum to {ssum:,.0f} s, {(ssum / total - 1) * 100:.1f}% above the measured wall time.",
         fontsize=6.2, color="#666666", va="top")

fig.text(0.12 / W, 1 - (H - 0.16) / H,
         f"GIAB HG002, trio-binned assembly. Whole genome: {SCALES[2][1]:.2f} Gb of HiFi reads "
         f"({n_reads / 1e6:.2f} M reads). One run per point; all on the same 32-core machine.",
         fontsize=6.2, color="#666666", va="bottom")

fig.savefig(os.path.join(HERE, "fig4_hg002_wgs_3gb.png"), dpi=300)
fig.savefig(os.path.join(HERE, "fig4_hg002_wgs_3gb.pdf"))
