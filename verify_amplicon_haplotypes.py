#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_amplicon_haplotypes.py

確定した chr21 アレル識別アンプリコン(L01/L02/L04/L08/L09, ~750 bp)が、
ONT リード上で trisomy 21 の 3 コピー(P / M1 / M2)を復元・分離できるかを再検証する。

考え方
------
ONT ロングリードは ~750 bp のアンプリコン全長を 1 本で横断するので、
窓内の全 het SNV site のアレルを 1 リードから直接読める。
  1) アンプリコン窓に完全にまたがるリードのみ採用
  2) 窓内の het SNV site を de novo 検出(リードのアレル頻度から)
  3) 各リードの全 het site アレルを連結 → ハプロタイプ文字列
  4) ハプロタイプを集計。trisomy なら 3 つの major hap が ~1:1:1
  5) major hap 数(=分離できたコピー数)と割合をそのまま報告
位相情報には依存しない(新窓で実際に識別SNPが入っているかを経験的に再確認するため)。
オプションで位相済み site 表を渡すと、各 hap を P/M1/M2 にラベル付けする。

前提
----
- T21_BAM は chm13v2.0 にアライン済み・索引(.bai)あり、chrom 名 chr21
- 実行環境: conda env `amplicon` (pysam 入り), Python 3.10+
- リファレンスは任意(REF allele 注釈のみに使用。なくても核心ロジックは動く)

使い方
------
  conda activate amplicon
  python verify_amplicon_haplotypes.py
  # 位相ラベル付き:
  python verify_amplicon_haplotypes.py --phased-sites phased_sites.tsv
  # パラメータ上書き例:
  python verify_amplicon_haplotypes.py --min-baseq 10 --het-min-frac 0.15
"""

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

try:
    import pysam
except ImportError:
    sys.exit("pysam が見つかりません。`conda activate amplicon` を確認してください。")


# ============================================================
# CONFIG  (Ray が編集して使う既定値)
# ============================================================
CONFIG = {
    # --- 入力 ---
    "REF":     "/path/to/chm13v2.0.fa",           # ★ 要設定 (任意。無ければ REF 注釈を省略)
    "T21_BAM": "/path/to/wgs_ont.chm13v2.bam",    # ★ 要設定: CHM13v2 アライン済み BAM (索引あり)
    "CHROM":   "chr21",

    # --- 確定アンプリコンパネル(CHM13v2, 1-based inclusive。UCSC In-Silico PCR 座標) ---
    # name: (chrom, start, end)
    "AMPLICONS": {
        "L01": ("chr21", 12203022, 12203772),  # 751 bp
        "L02": ("chr21", 12587069, 12587816),  # 748 bp
        "L04": ("chr21", 12684225, 12684968),  # 744 bp
        "L08": ("chr21", 40745792, 40746545),  # 754 bp
        "L09": ("chr21", 42205208, 42205967),  # 760 bp
    },

    # --- パラメータ ---
    "MIN_MAPQ":     20,    # 一次アライメント想定。ONT primary
    "MIN_BASEQ":    12,    # het 判定・アレル呼び出しの base quality 下限(古い ONT なら下げる)
    "MIN_COV":      10,    # het site とみなす最小被覆(有効塩基数)
    "HET_MIN_FRAC": 0.20,  # 第2アレル頻度の下限(trisomy の識別 SNP は minor≈1/3。ONT エラーは除外)
    "HET_MIN_CNT":  3,     # 第2アレルの最小実数(低被覆での偽陽性抑制)
    "HAP_MIN_READS": 5,    # major haplotype とみなす最小支持リード数
    "HAP_MIN_FRAC":  0.10, # major haplotype とみなす最小割合(全件呼び出し済みリード中)

    # --- 出力 ---
    "OUT_SUMMARY": "amplicon_haplotype_summary.tsv",
    "OUT_HAPS":    "amplicon_haplotype_detail.tsv",
}

BASES = ("A", "C", "G", "T")


# ============================================================
# データ読み込み
# ============================================================
def fetch_read_maps(bam, chrom, start0, end0, min_mapq):
    """
    アンプリコン窓 [start0, end0)(0-based half-open)に重なるリードを取得し、
    窓内の各リードについて ref_pos(0-based) -> (base, qual) のマップを返す。
    SNV 利用可能な aligned 位置(M)のみ。indel/clip は除外。
    """
    read_maps = []  # list of dict: {qname, rstart, rend, posmap}
    for read in bam.fetch(chrom, start0, end0):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.mapping_quality < min_mapq:
            continue
        seq = read.query_sequence
        quals = read.query_qualities
        if seq is None:
            continue
        posmap = {}
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos is None or qpos is None:
                continue
            if rpos < start0 or rpos >= end0:
                continue
            base = seq[qpos].upper()
            if base not in BASES:
                continue
            q = quals[qpos] if quals is not None else 40
            posmap[rpos] = (base, q)
        read_maps.append({
            "qname": read.query_name,
            "rstart": read.reference_start,   # 0-based
            "rend": read.reference_end,       # 0-based exclusive
            "posmap": posmap,
        })
    return read_maps


# ============================================================
# het SNV site の de novo 検出
# ============================================================
def detect_het_sites(read_maps, start0, end0, cfg):
    """
    各 ref 位置でアレル頻度を集計し、biallelic het SNV site を検出。
    返り値: list of dict {pos0, alleles=(majorA, majorB), counts, cov, minor_frac, triallelic_flag}
    """
    counts_by_pos = defaultdict(Counter)  # pos0 -> Counter(base)
    for rm in read_maps:
        for pos0, (base, q) in rm["posmap"].items():
            if q < cfg["MIN_BASEQ"]:
                continue
            counts_by_pos[pos0][base] += 1

    het_sites = []
    for pos0 in range(start0, end0):
        c = counts_by_pos.get(pos0)
        if not c:
            continue
        cov = sum(c.values())
        if cov < cfg["MIN_COV"]:
            continue
        ranked = c.most_common()
        if len(ranked) < 2:
            continue
        (a1, n1), (a2, n2) = ranked[0], ranked[1]
        minor_frac = n2 / cov
        if minor_frac < cfg["HET_MIN_FRAC"] or n2 < cfg["HET_MIN_CNT"]:
            continue
        triallelic = False
        if len(ranked) >= 3:
            n3 = ranked[2][1]
            if (n3 / cov) >= cfg["HET_MIN_FRAC"] and n3 >= cfg["HET_MIN_CNT"]:
                triallelic = True  # 3 アレル site(trisomy で各コピー異アレルの可能性)
        het_sites.append({
            "pos0": pos0,
            "alleles": (a1, a2),
            "counts": dict(c),
            "cov": cov,
            "minor_frac": minor_frac,
            "triallelic": triallelic,
        })
    het_sites.sort(key=lambda x: x["pos0"])
    return het_sites


# ============================================================
# ハプロタイプ構築・集計
# ============================================================
def build_haplotypes(read_maps, het_sites, cfg):
    """
    全 het site を高品質で呼び出せた(=完全横断)リードのみからハプロタイプ文字列を作り集計。
    biallelic 前提: 各 site で許容アレルは検出した上位2つ。triallelic site では上位3つを許容。
    返り値: (hap_counter, n_full_called, n_dropped)
    """
    # site ごとの許容アレル集合
    allowed = {}
    for hs in het_sites:
        s = set(hs["alleles"])
        if hs["triallelic"]:
            # 上位3アレルを許容
            top3 = sorted(hs["counts"].items(), key=lambda kv: -kv[1])[:3]
            s |= {b for b, _ in top3}
        allowed[hs["pos0"]] = s

    het_pos = [hs["pos0"] for hs in het_sites]
    hap_counter = Counter()
    n_full_called = 0
    n_dropped = 0

    for rm in read_maps:
        pm = rm["posmap"]
        alleles = []
        ok = True
        for pos0 in het_pos:
            v = pm.get(pos0)
            if v is None:
                ok = False
                break
            base, q = v
            if q < cfg["MIN_BASEQ"] or base not in allowed[pos0]:
                ok = False
                break
            alleles.append(base)
        if not ok:
            n_dropped += 1
            continue
        n_full_called += 1
        hap_counter[tuple(alleles)] += 1

    return hap_counter, n_full_called, n_dropped


def call_major_haplotypes(hap_counter, n_full_called, cfg):
    """major haplotype(支持リード数・割合の二重閾値)を抽出して割合付きで返す。"""
    majors = []
    for hap, cnt in hap_counter.most_common():
        frac = cnt / n_full_called if n_full_called else 0.0
        if cnt >= cfg["HAP_MIN_READS"] and frac >= cfg["HAP_MIN_FRAC"]:
            majors.append((hap, cnt, frac))
    return majors


# ============================================================
# 位相ラベル(オプション)
# ============================================================
def load_phased_sites(path, chrom):
    """
    位相済み site 表(TSV, ヘッダ必須)を読み込む。
    必要列: chrom, pos(1-based), P, M1, M2  (アレルは A/C/G/T)
    返り値: dict pos0 -> {"P":a, "M1":a, "M2":a}
    """
    table = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        need = {"chrom", "pos", "P", "M1", "M2"}
        if not need.issubset(set(reader.fieldnames or [])):
            sys.exit(f"位相 site 表に必要列が不足: {need}(実際: {reader.fieldnames})")
        for row in reader:
            if row["chrom"] != chrom:
                continue
            pos0 = int(row["pos"]) - 1
            table[pos0] = {"P": row["P"].upper(),
                           "M1": row["M1"].upper(),
                           "M2": row["M2"].upper()}
    return table


def label_haplotypes(majors, het_sites, phased):
    """
    各 major hap を P/M1/M2 に対応づける(共有 site 上の Hamming 距離が最小のコピー)。
    返り値: dict hap_tuple -> (best_copy, dist, n_shared)、および復元コピー集合
    """
    het_pos = [hs["pos0"] for hs in het_sites]
    shared = [p for p in het_pos if p in phased]
    labels = {}
    recovered = set()
    if not shared:
        return labels, recovered, 0
    for hap, cnt, frac in majors:
        hap_by_pos = dict(zip(het_pos, hap))
        best_copy, best_dist = None, None
        for copy in ("P", "M1", "M2"):
            d = sum(1 for p in shared if hap_by_pos[p] != phased[p][copy])
            if best_dist is None or d < best_dist:
                best_dist, best_copy = d, copy
        labels[hap] = (best_copy, best_dist, len(shared))
        recovered.add(best_copy)
    return labels, recovered, len(shared)


# ============================================================
# 判定
# ============================================================
def verdict(n_major, majors):
    if n_major >= 3:
        fr = [f for _, _, f in majors[:3]]
        balanced = (min(fr) >= 0.20 and max(fr) <= 0.50)
        bal = "（ほぼ均等, trisomy 1:1:1 と整合）" if balanced else "（不均衡: 増幅バイアス/被覆要確認）"
        base = "P/M1/M2 の3ハプロタイプを復元 ✓" if n_major == 3 else \
               f"{n_major} 個の major haplotype（ノイズ/パラログ/閾値要調整の可能性）"
        return base + (bal if n_major == 3 else "")
    if n_major == 2:
        return "2ハプロタイプのみ（3コピー中2つを識別。M1/M2 等が本窓で未分離の可能性）"
    if n_major == 1:
        return "単一ハプロタイプ（本窓に識別SNPが立たず復元不可）"
    return "major haplotype なし（被覆不足/閾値要調整）"


# ============================================================
# メイン
# ============================================================
def run(cfg, phased_path=None):
    bam_path = cfg["T21_BAM"]
    if not os.path.exists(bam_path):
        sys.exit(f"BAM が見つかりません: {bam_path}\nCONFIG['T21_BAM'] を設定してください。")
    if not (os.path.exists(bam_path + ".bai") or os.path.exists(bam_path[:-4] + ".bai")):
        sys.exit(f"BAM 索引(.bai)が見つかりません: {bam_path}\n`samtools index {bam_path}` を実行してください。")

    ref = None
    if cfg["REF"] and os.path.exists(cfg["REF"]) and os.path.exists(cfg["REF"] + ".fai"):
        ref = pysam.FastaFile(cfg["REF"])

    phased = None
    if phased_path:
        phased = load_phased_sites(phased_path, cfg["CHROM"])
        print(f"[info] 位相 site 表を読み込み: {len(phased)} sites on {cfg['CHROM']}\n")

    bam = pysam.AlignmentFile(bam_path, "rb")

    summary_rows = []
    hap_rows = []

    for name, (chrom, start1, end1) in cfg["AMPLICONS"].items():
        start0, end0 = start1 - 1, end1  # 1-based inclusive -> 0-based half-open
        amp_len = end1 - start1 + 1

        read_maps = fetch_read_maps(bam, chrom, start0, end0, cfg["MIN_MAPQ"])
        het_sites = detect_het_sites(read_maps, start0, end0, cfg)

        # 完全横断リード数(全 het site を被覆)
        het_pos = [hs["pos0"] for hs in het_sites]
        n_spanning_full = sum(1 for rm in read_maps
                              if all(p in rm["posmap"] for p in het_pos)) if het_pos else 0

        hap_counter, n_full_called, n_dropped = build_haplotypes(read_maps, het_sites, cfg)
        majors = call_major_haplotypes(hap_counter, n_full_called, cfg)
        n_major = len(majors)

        # 位相ラベル
        labels, recovered, n_shared = ({}, set(), 0)
        if phased:
            labels, recovered, n_shared = label_haplotypes(majors, het_sites, phased)

        vd = verdict(n_major, majors)

        # --- コンソール出力 ---
        print("=" * 64)
        print(f"{name}  {chrom}:{start1:,}-{end1:,}  ({amp_len} bp)")
        het_str = ",".join(str(hs['pos0'] + 1) for hs in het_sites) or "なし"
        tri = sum(1 for hs in het_sites if hs["triallelic"])
        print(f"  het SNV sites(de novo): {len(het_sites)}"
              + (f"  [うち triallelic {tri}]" if tri else "")
              + f"   1-based pos: {het_str}")
        print(f"  完全横断リード: {n_spanning_full}   全site呼び出し済み: {n_full_called}"
              f"   除外(欠損/off-allele): {n_dropped}")
        if het_sites:
            print(f"  major haplotype: {n_major}")
            ref_str_cache = {}
            for i, (hap, cnt, frac) in enumerate(majors):
                hapstr = "".join(hap)
                line = f"    [{i}] {hapstr}  reads={cnt}  frac={frac:.1%}"
                if phased and hap in labels:
                    cp, dist, ns = labels[hap]
                    line += f"  -> {cp}(Hamming {dist}/{ns})"
                print(line)
        print(f"  判定: {vd}")
        if phased and het_sites:
            miss = {"P", "M1", "M2"} - recovered
            if miss:
                print(f"  位相照合: 復元 {sorted(recovered)} / 未検出 {sorted(miss)}"
                      f"（共有 site {n_shared}）")
            else:
                print(f"  位相照合: P/M1/M2 すべて復元 ✓（共有 site {n_shared}）")

        # --- 行データ ---
        summary_rows.append({
            "locus": name, "chrom": chrom, "start": start1, "end": end1,
            "amp_len": amp_len,
            "n_het_sites": len(het_sites),
            "het_pos_1based": ";".join(str(hs['pos0'] + 1) for hs in het_sites),
            "n_spanning_full": n_spanning_full,
            "n_full_called": n_full_called,
            "n_dropped": n_dropped,
            "n_major_hap": n_major,
            "major_hap_fracs": ";".join(f"{f:.3f}" for _, _, f in majors),
            "recovered_copies": ";".join(sorted(recovered)) if phased else "",
            "verdict": vd,
        })
        for i, (hap, cnt, frac) in enumerate(majors):
            row = {
                "locus": name,
                "rank": i,
                "haplotype": "".join(hap),
                "het_pos_1based": ";".join(str(hs['pos0'] + 1) for hs in het_sites),
                "reads": cnt,
                "fraction": f"{frac:.4f}",
                "assigned_copy": labels[hap][0] if (phased and hap in labels) else "",
                "hamming": labels[hap][1] if (phased and hap in labels) else "",
            }
            hap_rows.append(row)

    bam.close()
    if ref:
        ref.close()

    # --- TSV 書き出し ---
    sfields = ["locus", "chrom", "start", "end", "amp_len", "n_het_sites",
               "het_pos_1based", "n_spanning_full", "n_full_called", "n_dropped",
               "n_major_hap", "major_hap_fracs", "recovered_copies", "verdict"]
    with open(cfg["OUT_SUMMARY"], "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sfields, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    hfields = ["locus", "rank", "haplotype", "het_pos_1based", "reads",
               "fraction", "assigned_copy", "hamming"]
    with open(cfg["OUT_HAPS"], "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=hfields, delimiter="\t")
        w.writeheader()
        w.writerows(hap_rows)

    print("=" * 64)
    print(f"[done] サマリ: {cfg['OUT_SUMMARY']}")
    print(f"[done] ハプロタイプ詳細: {cfg['OUT_HAPS']}")


def parse_args():
    p = argparse.ArgumentParser(description="ONT amplicon haplotype (P/M1/M2) recovery verification")
    p.add_argument("--bam", help="T21 BAM (chm13v2 aligned, indexed) を上書き")
    p.add_argument("--ref", help="reference fasta を上書き")
    p.add_argument("--phased-sites", help="位相済み site 表 TSV(chrom,pos,P,M1,M2)")
    p.add_argument("--min-mapq", type=int)
    p.add_argument("--min-baseq", type=int)
    p.add_argument("--min-cov", type=int)
    p.add_argument("--het-min-frac", type=float)
    return p.parse_args()


def main():
    cfg = dict(CONFIG)
    a = parse_args()
    if a.bam:           cfg["T21_BAM"] = a.bam
    if a.ref:           cfg["REF"] = a.ref
    if a.min_mapq is not None:     cfg["MIN_MAPQ"] = a.min_mapq
    if a.min_baseq is not None:    cfg["MIN_BASEQ"] = a.min_baseq
    if a.min_cov is not None:      cfg["MIN_COV"] = a.min_cov
    if a.het_min_frac is not None: cfg["HET_MIN_FRAC"] = a.het_min_frac
    run(cfg, phased_path=a.phased_sites)


if __name__ == "__main__":
    main()
