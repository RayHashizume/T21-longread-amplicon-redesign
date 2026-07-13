#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_amplicon_reads_haplotypes_v2.py

アンプリコン NGS 生リードから P/M1/M2 の3ハプロタイプ復元を検証する（改訂版）。

v1 からの変更点
---------------
1. 全座位に同一の探索基準を適用する（L08 だけ特別扱いしない）。
   Tier 1（全 het site）と最良 site 集合の両方を必ず評価・表示し、比較できるようにする。

2. site 集合の選定基準を変更:
     旧: 3 hap が立つ窓のうち「呼び出しリード数が最大」
         → site 数が最小の窓に引っ張られる（L08 が 2 site になった原因）
     新: 3 hap が立つ集合のうち「site 数が最大」、同数なら呼び出しリード数が多い方。
         ただし呼び出しリード数の下限（MIN_CALLED_READS, 既定 30）を課す。
   識別部位は多いほど 3 コピー分離のマージンが厚くなるため、site 数を最大化する。

3. 連続部分集合だけでなく、site の任意の部分集合も探索する
   （site 数が少ないので全組合せが現実的。飛び飛びの組合せが有効な場合に対応）。
   組合せ爆発を避けるため MAX_SUBSET_SITES を超える場合は連続窓のみに退避。

使い方
------
  conda activate amplicon
  python verify_amplicon_reads_haplotypes_v2.py --skip-map   # v1 の BAM を再利用
  python verify_amplicon_reads_haplotypes_v2.py --min-called 20   # 下限を緩める
"""

import argparse
import csv
import itertools
import os
import subprocess
import sys
from collections import Counter, defaultdict

try:
    import pysam
except ImportError:
    sys.exit("pysam が見つかりません。`conda activate amplicon` を確認してください。")


FASTQ_DIR = "/path/to/raw_fastq"           # ★ 要設定: アンプリコン NGS の生 FASTQ ディレクトリ
REF       = "/path/to/chm13v2.0.fa"        # ★ 要設定: T2T-CHM13v2.0 リファレンス (.fai 済み)
WORK_DIR  = "./amplicon_hap_check"
THREADS   = 8

LOCI = {
    "L01": ("L-01.fastq.gz", "chr21", 12203022, 12203772),
    "L02": ("L-02.fastq.gz", "chr21", 12587069, 12587816),
    "L04": ("L-04.fastq.gz", "chr21", 12684225, 12684968),
    "L08": ("L-08.fastq.gz", "chr21", 40745792, 40746545),
    "L09": ("L-09.fastq.gz", "chr21", 42205208, 42205967),
}

CFG = {
    "MIN_MAPQ":      20,
    "MIN_BASEQ":     10,
    "MIN_COV":       20,
    "HET_MIN_FRAC":  0.20,
    "HET_MIN_CNT":   10,
    "HAP_MIN_READS": 5,
    "HAP_MIN_FRAC":  0.10,
    "MIN_SITES":     2,     # 集合に必要な最小 site 数
    "MIN_CALLED_READS": 30, # 最良集合に要求する呼び出しリード数の下限
    "MAX_SUBSET_SITES": 14, # これを超えたら全組合せ探索をやめ連続窓のみ
}

BASES = ("A", "C", "G", "T")


def map_fastq(fastq, ref, out_bam, threads):
    cmd = (f'minimap2 -ax map-ont -t {threads} "{ref}" "{fastq}" '
           f'| samtools sort -@ {threads} -o "{out_bam}" -')
    subprocess.run(cmd, shell=True, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    subprocess.run(f'samtools index "{out_bam}"', shell=True, check=True)


def fetch_read_maps(bam, chrom, start0, end0, min_mapq):
    rms = []
    for read in bam.fetch(chrom, start0, end0):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.mapping_quality < min_mapq:
            continue
        seq, quals = read.query_sequence, read.query_qualities
        if seq is None:
            continue
        pm = {}
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos is None or qpos is None or rpos < start0 or rpos >= end0:
                continue
            b = seq[qpos].upper()
            if b in BASES:
                pm[rpos] = (b, quals[qpos] if quals is not None else 40)
        rms.append({"rstart": read.reference_start, "rend": read.reference_end,
                    "aln_len": read.reference_end - read.reference_start,
                    "posmap": pm})
    return rms


def detect_het_sites(rms, start0, end0, cfg):
    counts = defaultdict(Counter)
    for rm in rms:
        for p, (b, q) in rm["posmap"].items():
            if q >= cfg["MIN_BASEQ"]:
                counts[p][b] += 1
    sites = []
    for p in range(start0, end0):
        c = counts.get(p)
        if not c:
            continue
        cov = sum(c.values())
        if cov < cfg["MIN_COV"]:
            continue
        r = c.most_common()
        if len(r) < 2:
            continue
        (a1, n1), (a2, n2) = r[0], r[1]
        if (n2 / cov) < cfg["HET_MIN_FRAC"] or n2 < cfg["HET_MIN_CNT"]:
            continue
        allowed = {a1, a2}
        tri = False
        if len(r) >= 3:
            a3, n3 = r[2]
            if (n3 / cov) >= cfg["HET_MIN_FRAC"] and n3 >= cfg["HET_MIN_CNT"]:
                tri = True
                allowed.add(a3)
        sites.append({"pos0": p, "cov": cov, "allowed": allowed,
                      "triallelic": tri, "minor_frac": n2 / cov})
    sites.sort(key=lambda x: x["pos0"])
    return sites


def haplotypes_for_sites(rms, sites, cfg):
    hap, n = Counter(), 0
    for rm in rms:
        pm = rm["posmap"]
        alle, ok = [], True
        for s in sites:
            v = pm.get(s["pos0"])
            if v is None:
                ok = False; break
            b, q = v
            if q < cfg["MIN_BASEQ"] or b not in s["allowed"]:
                ok = False; break
            alle.append(b)
        if ok:
            n += 1
            hap[tuple(alle)] += 1
    return hap, n


def majors_of(hap, n, cfg):
    out = []
    for h, c in hap.most_common():
        f = c / n if n else 0.0
        if c >= cfg["HAP_MIN_READS"] and f >= cfg["HAP_MIN_FRAC"]:
            out.append((h, c, f))
    return out


def iter_subsets(sites, cfg):
    """任意の部分集合（site 数が多すぎる場合は連続窓のみ）。site 数の多い順に返す。"""
    n = len(sites)
    if n <= cfg["MAX_SUBSET_SITES"]:
        idxs = range(n)
        for k in range(n, cfg["MIN_SITES"] - 1, -1):
            for combo in itertools.combinations(idxs, k):
                yield [sites[i] for i in combo]
    else:
        for k in range(n, cfg["MIN_SITES"] - 1, -1):
            for i in range(0, n - k + 1):
                yield sites[i:i + k]


def find_best_set(rms, sites, cfg):
    """
    3 major hap が立つ集合のうち site 数最大（同数ならリード数最大）を返す。
    呼び出しリード数 >= MIN_CALLED_READS を条件とする。
    """
    best = None
    for sub in iter_subsets(sites, cfg):
        if best is not None and len(sub) < len(best["sites"]):
            break  # site 数降順なので、これ以上は改善しない
        hap, ncall = haplotypes_for_sites(rms, sub, cfg)
        if ncall < cfg["MIN_CALLED_READS"]:
            continue
        mj = majors_of(hap, ncall, cfg)
        if len(mj) != 3:
            continue
        if best is None or len(sub) > len(best["sites"]) or \
           (len(sub) == len(best["sites"]) and ncall > best["n_called"]):
            best = {"sites": sub, "majors": mj, "n_called": ncall}
    return best


def show(tag, sites, majors, ncall):
    ps = [s["pos0"] + 1 for s in sites]
    span = ps[-1] - ps[0] + 1 if ps else 0
    print(f"  [{tag}] {len(sites)} sites, span {span} bp, 呼び出し {ncall} reads, "
          f"major hap {len(majors)}")
    print(f"      pos: {','.join(str(p) for p in ps)}")
    for i, (h, c, f) in enumerate(majors):
        print(f"      [{i}] {''.join(h)}  reads={c}  frac={f:.1%}")


def run(cfg, skip_map):
    os.makedirs(WORK_DIR, exist_ok=True)
    summary, detail = [], []

    for name, (fq, chrom, s1, e1) in LOCI.items():
        bam = os.path.join(WORK_DIR, f"{name}.chm13v2.bam")
        if not skip_map:
            map_fastq(os.path.join(FASTQ_DIR, fq), REF, bam, THREADS)
        if not os.path.exists(bam):
            print(f"[warn] BAM なし: {bam}"); continue

        start0, end0 = s1 - 1, e1
        bf = pysam.AlignmentFile(bam, "rb")
        rms = fetch_read_maps(bf, chrom, start0, end0, cfg["MIN_MAPQ"])
        bf.close()

        sites = detect_het_sites(rms, start0, end0, cfg)
        alns = sorted(r["aln_len"] for r in rms)
        med = alns[len(alns) // 2] if alns else 0

        print("=" * 72)
        print(f"{name}  {chrom}:{s1:,}-{e1:,}  ({e1 - s1 + 1} bp)")
        print(f"  リード {len(rms)}   アラインメント長 中央値 {med} bp   "
              f"het sites {len(sites)}")
        if not sites:
            print("  het site なし"); continue

        # Tier 1: 全 site
        hap1, n1 = haplotypes_for_sites(rms, sites, cfg)
        mj1 = majors_of(hap1, n1, cfg)
        show("Tier 1: 全site", sites, mj1, n1)

        # 最良集合（全座位に同一基準で適用）
        best = find_best_set(rms, sites, cfg)
        if best:
            same = (len(best["sites"]) == len(sites))
            show("最良集合" + ("（= Tier 1）" if same else ""),
                 best["sites"], best["majors"], best["n_called"])
            used = best
        else:
            print("  [最良集合] 条件を満たす集合なし")
            used = {"sites": sites, "majors": mj1, "n_called": n1}

        mj = used["majors"]
        if len(mj) == 3:
            fr = [f for _, _, f in mj]
            bal = "均等" if (min(fr) >= 0.20 and max(fr) <= 0.50) else "不均衡"
            vd = f"P/M1/M2 復元 ✓ ({len(used['sites'])} sites, {bal})"
        else:
            vd = f"{len(mj)} hap のみ"
        print(f"  判定: {vd}")

        summary.append({
            "locus": name, "n_reads": len(rms), "med_aln": med,
            "n_het_total": len(sites), "n_sites_used": len(used["sites"]),
            "sites_used_1based": ";".join(str(s["pos0"] + 1) for s in used["sites"]),
            "n_called": used["n_called"], "n_major": len(mj),
            "fracs": ";".join(f"{f:.3f}" for _, _, f in mj), "verdict": vd,
        })
        for i, (h, c, f) in enumerate(mj):
            detail.append({"locus": name, "rank": i, "haplotype": "".join(h),
                           "sites_1based": ";".join(str(s["pos0"] + 1)
                                                    for s in used["sites"]),
                           "reads": c, "fraction": f"{f:.4f}"})

    sf = ["locus", "n_reads", "med_aln", "n_het_total", "n_sites_used",
          "sites_used_1based", "n_called", "n_major", "fracs", "verdict"]
    with open("amplicon_reads_hap_summary_v2.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sf, delimiter="\t"); w.writeheader()
        w.writerows(summary)
    df = ["locus", "rank", "haplotype", "sites_1based", "reads", "fraction"]
    with open("amplicon_reads_hap_detail_v2.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=df, delimiter="\t"); w.writeheader()
        w.writerows(detail)

    print("=" * 72)
    print("[done] amplicon_reads_hap_summary_v2.tsv / amplicon_reads_hap_detail_v2.tsv")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--skip-map", action="store_true")
    p.add_argument("--min-called", type=int, help="最良集合に要求する呼び出しリード数下限")
    p.add_argument("--min-baseq", type=int)
    p.add_argument("--het-min-frac", type=float)
    a = p.parse_args()
    cfg = dict(CFG)
    if a.min_called is not None:   cfg["MIN_CALLED_READS"] = a.min_called
    if a.min_baseq is not None:    cfg["MIN_BASEQ"] = a.min_baseq
    if a.het_min_frac is not None: cfg["HET_MIN_FRAC"] = a.het_min_frac
    run(cfg, a.skip_map)


if __name__ == "__main__":
    main()
