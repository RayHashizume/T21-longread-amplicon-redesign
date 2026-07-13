#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_haplotype_ratios_all.py

各座位のハプロタイプ（アレル）頻度を、WGS ONT と アンプリコン NGS の 2 系で可視化する。
2 種類の図を 1 回の実行で出力する。

  (A) grouped 版  haplotype_ratios_grouped.png / .pdf
      ハプロタイプごとに棒を分け、Wilson 95% 信頼区間を付す。
      呼び出しリード数が座位間で 38-138 とばらつくため、頻度の確度を示せる唯一の版。
      → Supplementary 向き（統計的な確度を問われたときに答えられる）。

  (B) stacked 版  haplotype_ratios_stacked.png / .pdf
      座位ごとに WGS / Amplicon を各 1 本の積み上げ棒として並置し、構成比を示す。
      33.3% / 66.7% の破線は trisomy 1:1:1 の三等分境界。理想的なら色の境目が破線と重なる。
      信頼区間は表現できないため、セグメントに支持リード数を併記して補う。
      → 本図（Figure）向き（3 コピーの構成比と増幅バイアスが直感的に読める）。

両版ともハプロタイプの色は共通（WGS 頻度の降順で固定）。WGS と Amplicon で同じ色が
同じハプロタイプを指すため、両系でハプロタイプが一致していることが視覚的に伝わる。

入力
----
wgs_vs_amplicon_haplotypes_v2.tsv  (compare_wgs_vs_amplicon_v2.py の出力)
  列: locus, haplotype, wgs_reads, wgs_frac, amp_reads, amp_frac, in_both

使い方
------
  conda activate amplicon
  pip install matplotlib          # 未導入なら
  python plot_haplotype_ratios_all.py
  python plot_haplotype_ratios_all.py --per-locus     # 座位ごとの個別図も出力
  python plot_haplotype_ratios_all.py --only stacked  # 片方だけ出す
  python plot_haplotype_ratios_all.py --no-counts     # stacked のリード数併記を省く
"""

import argparse
import csv
import math
import sys
from collections import OrderedDict

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
except ImportError:
    sys.exit("matplotlib が必要です:  pip install matplotlib")


DEFAULT_TSV = "wgs_vs_amplicon_haplotypes_v2.tsv"

# Okabe-Ito パレット（色覚多様性に配慮）
HAP_COLORS = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9"]
EXPECTED_PCT = 100.0 / 3.0   # trisomy 1:1:1


# ============================================================
# 入力
# ============================================================
def load(tsv):
    data = OrderedDict()
    try:
        fh = open(tsv, newline="")
    except FileNotFoundError:
        sys.exit(f"入力が見つかりません: {tsv}\n"
                 f"先に compare_wgs_vs_amplicon_v2.py を実行してください。")
    with fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            data.setdefault(row["locus"], []).append({
                "hap": row["haplotype"],
                "wgs_reads": int(row["wgs_reads"]),
                "wgs_frac": float(row["wgs_frac"]),
                "amp_reads": int(row["amp_reads"]),
                "amp_frac": float(row["amp_frac"]),
            })
    # 表示順・色順を WGS 頻度の降順で固定（両版・両系で共通）
    for loc in data:
        data[loc].sort(key=lambda h: -h["wgs_frac"])
    return data


def totals(haps):
    return (sum(h["wgs_reads"] for h in haps),
            sum(h["amp_reads"] for h in haps))


def wilson_ci(k, n, z=1.96):
    """Wilson score interval。二項比率の信頼区間（少数リードでも破綻しない）。"""
    if n == 0:
        return 0.0, 0.0
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = (z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))) / d
    return max(0.0, centre - half), min(1.0, centre + half)


def legend_for(ax, haps, below=True):
    handles = [Patch(facecolor=HAP_COLORS[i % len(HAP_COLORS)], label=h["hap"])
               for i, h in enumerate(haps)]
    ax.legend(handles=handles, fontsize=6, loc="upper center", frameon=False,
              bbox_to_anchor=(0.5, -0.14 if below else 1.0),
              title="haplotype", title_fontsize=6.5)


# ============================================================
# (A) grouped 版
# ============================================================
def draw_grouped(ax, locus, haps):
    n_hap = len(haps)
    w_tot, a_tot = totals(haps)
    bar_w = 0.34
    labels = []

    for gi, (sysname, fk, rk, tot) in enumerate(
            [("WGS", "wgs_frac", "wgs_reads", w_tot),
             ("Amplicon", "amp_frac", "amp_reads", a_tot)]):
        base = gi * (n_hap * bar_w + 0.42)
        for hi, h in enumerate(haps):
            x = base + hi * bar_w
            frac = h[fk]
            lo, up = wilson_ci(h[rk], tot)
            ax.bar(x, frac * 100, width=bar_w * 0.92,
                   color=HAP_COLORS[hi % len(HAP_COLORS)],
                   edgecolor="white", linewidth=0.6, zorder=3)
            ax.errorbar(x, frac * 100,
                        yerr=[[(frac - lo) * 100], [(up - frac) * 100]],
                        fmt="none", ecolor="#333333", elinewidth=0.9,
                        capsize=2.5, zorder=4)
            ax.text(x, frac * 100 + 1.6, f"{frac*100:.1f}", ha="center",
                    va="bottom", fontsize=6.3, color="#222222", zorder=5)
        labels.append((base + (n_hap - 1) * bar_w / 2,
                       f"{sysname}\n(n={tot})"))

    ax.axhline(EXPECTED_PCT, ls="--", lw=0.9, color="#888888", zorder=2)
    ax.set_xticks([c for c, _ in labels])
    ax.set_xticklabels([l for _, l in labels], fontsize=8)
    ax.set_ylim(0, 64)
    ax.set_title(locus, fontsize=11, fontweight="bold", pad=6)
    ax.tick_params(axis="y", labelsize=7.5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", ls=":", lw=0.5, color="#CCCCCC", zorder=0)
    ax.set_axisbelow(True)
    legend_for(ax, haps)


# ============================================================
# (B) stacked 版
# ============================================================
def draw_stacked(ax, locus, haps, show_counts=True):
    w_tot, a_tot = totals(haps)
    bar_w = 0.62
    systems = [("WGS", "wgs_frac", "wgs_reads", w_tot),
               ("Amplicon", "amp_frac", "amp_reads", a_tot)]

    for xi, (sysname, fk, rk, tot) in zip([0, 1], systems):
        bottom = 0.0
        s = sum(h[fk] for h in haps) or 1.0   # 丸め誤差を吸収して 100% に正規化
        for hi, h in enumerate(haps):
            val = h[fk] / s * 100.0
            ax.bar(xi, val, bottom=bottom, width=bar_w,
                   color=HAP_COLORS[hi % len(HAP_COLORS)],
                   edgecolor="white", linewidth=1.0, zorder=3)
            if val >= 7:
                txt = f"{val:.1f}%" + (f"\n({h[rk]})" if show_counts else "")
                ax.text(xi, bottom + val / 2, txt, ha="center", va="center",
                        fontsize=6.8, color="white", fontweight="bold",
                        zorder=5, linespacing=1.15)
            else:
                txt = f"{val:.1f}%" + (f" ({h[rk]})" if show_counts else "")
                ax.annotate(txt, xy=(xi + bar_w / 2, bottom + val / 2),
                            xytext=(xi + bar_w / 2 + 0.12, bottom + val / 2),
                            fontsize=6.5, color="#333333", va="center",
                            ha="left", zorder=6,
                            arrowprops=dict(arrowstyle="-", lw=0.6,
                                            color="#777777"))
            bottom += val

    for y in (EXPECTED_PCT, 2 * EXPECTED_PCT):   # 1:1:1 の三等分境界
        ax.axhline(y, ls="--", lw=0.9, color="#555555", zorder=4, alpha=0.75)

    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"WGS\n(n={w_tot})", f"Amplicon\n(n={a_tot})"],
                       fontsize=8)
    ax.set_xlim(-0.55, 1.75)
    ax.set_ylim(0, 100)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_title(locus, fontsize=11, fontweight="bold", pad=6)
    ax.tick_params(axis="y", labelsize=7.5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)
    legend_for(ax, haps)


# ============================================================
# 図の組み立て
# ============================================================
FIGSPEC = {
    "grouped": {
        "draw": lambda ax, loc, haps, o: draw_grouped(ax, loc, haps),
        "w": 3.0, "h": 4.1,
        "title": "Chromosome 21 haplotype frequencies: whole-genome ONT vs amplicon NGS",
        "sub": ("dashed line = 1:1:1 expectation for trisomy (33.3%);  "
                "error bars = Wilson 95% CI;  n = fully called reads"),
        "ylab": "Haplotype frequency (%)",
    },
    "stacked": {
        "draw": lambda ax, loc, haps, o: draw_stacked(ax, loc, haps, o["counts"]),
        "w": 2.5, "h": 4.4,
        "title": "Chromosome 21 haplotype composition: whole-genome ONT vs amplicon NGS",
        "sub": ("dashed lines = 1:1:1 expectation for trisomy (33.3% / 66.7%);  "
                "n = fully called reads;  values in parentheses = supporting reads"),
        "ylab": "Haplotype frequency (%)",
    },
}


def build(kind, data, out_prefix, opts):
    spec = FIGSPEC[kind]
    n = len(data)
    fig, axes = plt.subplots(1, n, figsize=(spec["w"] * n, spec["h"]), dpi=300)
    if n == 1:
        axes = [axes]
    for ax, (locus, haps) in zip(axes, data.items()):
        spec["draw"](ax, locus, haps, opts)
    axes[0].set_ylabel(spec["ylab"], fontsize=9)
    fig.suptitle(spec["title"], fontsize=11, fontweight="bold", y=1.0)
    fig.text(0.5, 0.95, spec["sub"], ha="center", fontsize=7, color="#555555")
    fig.tight_layout(rect=[0, 0, 1, 0.925])
    out = f"{out_prefix}_{kind}"
    fig.savefig(f"{out}.png", bbox_inches="tight")
    fig.savefig(f"{out}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"[done] {out}.png / {out}.pdf")


def build_per_locus(kind, data, out_prefix, opts):
    spec = FIGSPEC[kind]
    for locus, haps in data.items():
        fig, ax = plt.subplots(figsize=(spec["w"] + 0.5, spec["h"]), dpi=300)
        spec["draw"](ax, locus, haps, opts)
        ax.set_ylabel(spec["ylab"], fontsize=9)
        fig.tight_layout()
        out = f"{out_prefix}_{kind}_{locus}"
        fig.savefig(f"{out}.png", bbox_inches="tight")
        plt.close(fig)
        print(f"[done] {out}.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsv", default=DEFAULT_TSV)
    ap.add_argument("--out", default="haplotype_ratios")
    ap.add_argument("--only", choices=["grouped", "stacked"],
                    help="片方だけ出力（既定は両方）")
    ap.add_argument("--per-locus", action="store_true",
                    help="座位ごとの個別図も出力")
    ap.add_argument("--no-counts", action="store_true",
                    help="stacked 版でセグメント内のリード数併記を省く")
    a = ap.parse_args()

    data = load(a.tsv)
    if not data:
        sys.exit(f"データがありません: {a.tsv}")
    print(f"[info] {len(data)} 座位を読み込み: {', '.join(data)}")

    kinds = [a.only] if a.only else ["grouped", "stacked"]
    opts = {"counts": not a.no_counts}

    for kind in kinds:
        build(kind, data, a.out, opts)
        if a.per_locus:
            build_per_locus(kind, data, a.out, opts)


if __name__ == "__main__":
    main()
