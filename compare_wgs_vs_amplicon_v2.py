#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
compare_wgs_vs_amplicon_v2.py

アンプリコン NGS で採用した「同一の het site 集合」を WGS ONT データ上で再計算し、
両実験系のハプロタイプ割合を直接比較する。

v1 からの変更点
---------------
1. ハプロタイプ採用閾値をアンプリコン側(v2)と完全に同一化:
     v1: >= 3 reads かつ >= 5%   （WGS の被覆が薄いため緩めていた）
     v2: >= 5 reads かつ >= 10%  （アンプリコン側と同一）
   両実験系に同一基準を課すことで、hap 数の差が「閾値の違い」ではなく
   「実験系の違い」に由来すると言い切れる。
   v1 では L04 で major hap が 5 本立ったが、うち GTCC / GTTT は既存 hap の
   1 塩基エラー版であり、緩い閾値による artifact と考えられる。

2. 閾値未満のハプロタイプも「参考」として表示し、major との最小ハミング距離を併記。
   1 塩基エラー由来（距離 1）かどうかを出力上で判断できる。

3. 閾値を CLI から上書き可能（--hap-min-reads / --hap-min-frac / --min-baseq）。
   実行時に使用閾値を冒頭に表示する。

目的
----
アンプリコン NGS で観察された不均衡（特に L08 の第3 hap が 11.3%、L04 の第1 hap が
50.4%）が、
  (a) PCR/シーケンスの増幅バイアス（＝座位の識別能自体は健全）
  (b) 被覆不足によるノイズ、あるいは座位固有の問題
のどちらに由来するかを切り分ける。

WGS は PCR を経ていない（ligation library）ため、WGS 側で同一 site 集合が
均等（~1:1:1）に立てば (a) と結論できる。site 集合を揃えることが要点で、
これにより「site 集合の違い」という交絡を排除する。

使い方
------
  conda activate amplicon
  python compare_wgs_vs_amplicon_v2.py
  # 閾値を変えて感度を見る:
  python compare_wgs_vs_amplicon_v2.py --hap-min-frac 0.05
"""

import csv
import sys
from collections import Counter, defaultdict

try:
    import pysam
except ImportError:
    sys.exit("pysam が見つかりません。`conda activate amplicon` を確認してください。")


# ============================================================
# CONFIG
# ============================================================
WGS_BAM = "/path/to/wgs_ont.chm13v2.bam"   # ★ 要設定: CHM13v2 にアライン済みの WGS ONT BAM (索引あり)
CHROM   = "chr21"

# アンプリコン NGS(v2)で採用された site 集合（1-based）と、そのときの hap 割合
# locus -> {"sites": [...], "amp": [(hap, reads, frac), ...]}
ADOPTED = {
    "L01": {
        "sites": [12203128, 12203154, 12203170, 12203173, 12203257],
        "amp": [("AGACC", 32, 0.360), ("ACGTC", 27, 0.303), ("TGACT", 26, 0.292)],
        "amp_called": 89,
    },
    "L02": {
        "sites": [12587141, 12587163, 12587418, 12587568, 12587569,
                  12587608, 12587633, 12587665, 12587673, 12587697],
        "amp": [("TTGCGTGTAC", 14, 0.359), ("ACCTACAGAT", 12, 0.308),
                ("ACCTACGTGC", 12, 0.308)],
        "amp_called": 39,
    },
    "L04": {
        "sites": [12684400, 12684408, 12684481, 12684581],
        "amp": [("GGCC", 65, 0.504), ("TTCC", 25, 0.194), ("TTTT", 24, 0.186)],
        "amp_called": 129,
    },
    "L08": {
        "sites": [40746009, 40746208, 40746217, 40746302, 40746485],
        "amp": [("GACAA", 30, 0.484), ("GGTGT", 21, 0.339), ("TACAA", 7, 0.113)],
        "amp_called": 62,
    },
    "L09": {
        "sites": [42205494, 42205540, 42205582, 42205584, 42205680, 42205884],
        "amp": [("AAAATT", 54, 0.365), ("AGGGTT", 43, 0.291), ("GGGGAC", 41, 0.277)],
        "amp_called": 148,
    },
}

# 閾値はアンプリコン側(v2)と完全に同一にする。
# 両実験系に同一基準を適用することで、hap 数の差が「閾値の違い」ではなく
# 「実験系の違い」に由来すると言い切れる。
CFG = {
    "MIN_MAPQ": 20,
    "MIN_BASEQ": 12,      # WGS は mean Q23.8。アンプリコン側は Q14 なので 10 を使用
    "HAP_MIN_READS": 5,   # アンプリコン側と同一
    "HAP_MIN_FRAC": 0.10, # アンプリコン側と同一
}

BASES = ("A", "C", "G", "T")


def read_alleles_at(bam, chrom, sites0, cfg):
    """指定 site 集合（0-based）を全て高品質で読めたリードのハプロタイプを集計。"""
    lo, hi = min(sites0), max(sites0) + 1
    hap = Counter()
    n_called = 0
    n_reads = 0
    # site ごとの許容アレル（WGS 側でも観測アレル上位から決める）
    counts = defaultdict(Counter)
    reads_cache = []

    for read in bam.fetch(chrom, lo, hi):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.mapping_quality < cfg["MIN_MAPQ"]:
            continue
        seq, quals = read.query_sequence, read.query_qualities
        if seq is None:
            continue
        pm = {}
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos is None or qpos is None or rpos not in sites0:
                continue
            b = seq[qpos].upper()
            if b not in BASES:
                continue
            q = quals[qpos] if quals is not None else 40
            pm[rpos] = (b, q)
            if q >= cfg["MIN_BASEQ"]:
                counts[rpos][b] += 1
        reads_cache.append(pm)
        n_reads += 1

    # 許容アレル: 各 site の上位3アレルまで（頻度 >= 15%）
    allowed = {}
    for p in sites0:
        c = counts.get(p, Counter())
        cov = sum(c.values())
        s = set()
        for b, n in c.most_common(3):
            if cov and (n / cov) >= 0.15:
                s.add(b)
        allowed[p] = s if s else set(BASES)

    ordered = sorted(sites0)
    for pm in reads_cache:
        alle, ok = [], True
        for p in ordered:
            v = pm.get(p)
            if v is None:
                ok = False; break
            b, q = v
            if q < cfg["MIN_BASEQ"] or b not in allowed[p]:
                ok = False; break
            alle.append(b)
        if ok:
            n_called += 1
            hap[tuple(alle)] += 1

    majors, minors = [], []
    for h, c in hap.most_common():
        f = c / n_called if n_called else 0.0
        if c >= cfg["HAP_MIN_READS"] and f >= cfg["HAP_MIN_FRAC"]:
            majors.append(("".join(h), c, f))
        elif c >= 2:
            minors.append(("".join(h), c, f))
    return majors, minors, n_called, n_reads


def main():
    import os, argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", help="WGS BAM パスを上書き")
    ap.add_argument("--hap-min-reads", type=int)
    ap.add_argument("--hap-min-frac", type=float)
    ap.add_argument("--min-baseq", type=int)
    a = ap.parse_args()
    global WGS_BAM
    if a.bam:                     WGS_BAM = a.bam
    if a.hap_min_reads is not None: CFG["HAP_MIN_READS"] = a.hap_min_reads
    if a.hap_min_frac is not None:  CFG["HAP_MIN_FRAC"] = a.hap_min_frac
    if a.min_baseq is not None:     CFG["MIN_BASEQ"] = a.min_baseq

    print(f"[thresholds] hap >= {CFG['HAP_MIN_READS']} reads "
          f"and >= {CFG['HAP_MIN_FRAC']:.0%} of called reads; "
          f"baseQ >= {CFG['MIN_BASEQ']}, mapQ >= {CFG['MIN_MAPQ']}")
    print("[note] これらの閾値はアンプリコン側(v2)と同一です\n")

    if not os.path.exists(WGS_BAM):
        sys.exit(f"WGS BAM が見つかりません: {WGS_BAM}\n"
                 f"スクリプト冒頭の WGS_BAM を修正してください。")

    bam = pysam.AlignmentFile(WGS_BAM, "rb")
    rows = []

    for locus, d in ADOPTED.items():
        sites0 = sorted(p - 1 for p in d["sites"])
        majors, minors, n_called, n_reads = read_alleles_at(bam, CHROM, sites0, CFG)

        print("=" * 74)
        print(f"{locus}  ({len(sites0)} sites: "
              f"{d['sites'][0]:,}-{d['sites'][-1]:,})")
        print(f"  WGS: 窓のリード {n_reads}, 全site呼び出し {n_called} reads, "
              f"major hap {len(majors)}")

        amp = {h: (c, f) for h, c, f in d["amp"]}
        wgs = {h: (c, f) for h, c, f in majors}
        all_haps = list(dict.fromkeys([h for h, _, _ in majors] +
                                      [h for h, _, _ in d["amp"]]))

        print(f"  {'haplotype':<14} {'WGS reads':>10} {'WGS %':>8}   "
              f"{'AMP reads':>10} {'AMP %':>8}")
        for h in all_haps:
            wc, wf = wgs.get(h, (0, 0.0))
            ac, af = amp.get(h, (0, 0.0))
            mark = "" if (h in wgs and h in amp) else "   <-- 片方のみ"
            print(f"  {h:<14} {wc:>10} {wf*100:>7.1f}%   "
                  f"{ac:>10} {af*100:>7.1f}%{mark}")
            rows.append({"locus": locus, "haplotype": h,
                         "wgs_reads": wc, "wgs_frac": f"{wf:.4f}",
                         "amp_reads": ac, "amp_frac": f"{af:.4f}",
                         "in_both": "yes" if (h in wgs and h in amp) else "no"})

        if minors:
            print("  --- 閾値未満（参考。ONT 1塩基エラー由来が多い）---")
            for h, c, f in minors[:6]:
                # 既存 major との最小ハミング距離
                dmin = min((sum(1 for x, y in zip(h, m) if x != y)
                            for m, _, _ in majors), default=-1)
                tag = f"  [major との最小ハミング距離 {dmin}]" if dmin >= 0 else ""
                print(f"  {h:<14} {c:>10} {f*100:>7.1f}%{tag}")

        # 判定
        shared = [h for h in all_haps if h in wgs and h in amp]
        if len(majors) == 3 and len(shared) == 3:
            wf = [wgs[h][1] for h in shared]
            balanced = (min(wf) >= 0.20 and max(wf) <= 0.50)
            if balanced:
                print("  => WGS は均等。アンプリコン側の偏りは増幅バイアスと解釈できる。")
            else:
                print("  => WGS でも不均衡。座位固有の要因（マッピング等）を要検討。")
        elif len(majors) < 3:
            print(f"  => WGS で {len(majors)} hap のみ（被覆 {n_called} reads）。"
                  f"WGS の被覆不足の可能性。")
        else:
            print("  => hap 集合が一致せず。要確認。")

    bam.close()

    with open("wgs_vs_amplicon_haplotypes_v2.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["locus", "haplotype", "wgs_reads",
                                           "wgs_frac", "amp_reads", "amp_frac",
                                           "in_both"], delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print("=" * 74)
    print("[done] wgs_vs_amplicon_haplotypes_v2.tsv")


if __name__ == "__main__":
    main()
