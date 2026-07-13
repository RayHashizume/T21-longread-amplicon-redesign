#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
redesign_long_amplicon_primers.py

Redesign Fwd/Rev primers for allele-discriminating chr21 amplicons so that the
PCR product is ~750 bp (>=500 bp), for long-read amplicon NGS (ONT / PacBio).
Set the target loci in LOCI below.

Strategy
--------
For each locus, the CURRENT primers are located on the CHM13v2 chr21 reference
to define the current amplicon. The whole current amplicon (which contains all
the allele-discriminating SNPs that were validated earlier) is forced to stay
INSIDE the new product via primer3 SEQUENCE_TARGET, and new primers are placed
in the flanks so the product is ~750 bp.

Two correctness guarantees:
  (1) All originally captured discriminating SNPs remain inside the amplicon
      (SEQUENCE_TARGET = current amplicon span).
  (2) New primers sit on sequence that is (a) identical to the actual cell line
      (the primer3 template is a T21-read CONSENSUS, not the bare reference, so
      homozygous ref-divergent bases are baked in and primers match), and
      (b) free of any heterozygous position (allele-discriminating or not), so
      there is no allele-specific amplification bias / dropout
      (SEQUENCE_EXCLUDED_REGION = het positions in the T21 BAM), and
      (c) unique on chr21 (exact-match hit count == 1).

Only the T21 short-read BAM is needed (it carries all three homologs, so its
heterozygous sites are exactly the positions primers must avoid). The disomy
BAMs are NOT needed here -- homolog assignment was already done upstream.

IMPORTANT -- whole-genome specificity must be confirmed separately
-----------------------------------------------------------------
The specificity checks in this script are restricted to chr21 and to EXACT
matches. They cannot see off-target products on other chromosomes, nor products
formed by mismatch-tolerant primer binding. Every candidate pair MUST therefore
be validated with whole-genome in silico PCR (UCSC In-Silico PCR, hs1 assembly),
accepting only pairs that give exactly one product, on chr21, at the intended
locus, of the expected size.

This is not a formality. In this study one candidate locus passed the
chr21-restricted check here, yet whole-genome in silico PCR showed its only
product was an off-target 705 bp amplicon on chrX, formed by mismatch-tolerant
binding of both primers, with no product at the intended chr21 locus. It was
discarded.

Requires: pysam, primer3-py   (conda env: amplicon)
Run:      python redesign_long_amplicon_primers.py
"""

import sys
import pysam
import primer3

# ============================== CONFIG ==============================
REF   = "/path/to/chm13v2.0.fa"    # ★ 要設定: T2T-CHM13v2.0 FASTA (.fai 済み)
CHROM = "chr21"                                # confirm with: cut -f1 ${REF}.fai | grep -i 21
T21_BAM = "/path/to/t21_illumina.chm13v2.bam"   # ★ 要設定: T21 short-read BAM (CHM13v2, 索引あり)
ONT_BAM = "/path/to/t21_ont.chm13v2.bam"       # 任意: T21 ONT BAM (spanning-read の確認用)。不要なら "" 

# ★ 要設定: 再設計したい座位の「現行プライマー」(5'->3')。
# ここに書いた座位だけが処理される。実行ごとに対象を絞って書き換えて使う。
# 下は本研究で用いた元プライマー(短鎖アンプリコン版)の例。
LOCI = {
    "L01": ("GGCCGAGAGAATTTTGAGCAC",   "TATGGTTTGGCTGTGAGTCCC"),
    "L04": ("TGTTTCCATAAGTAAGGTGAGCC", "GCATTTTCAGCTTCAGTTCTCCA"),
}

# Product / primer targets
PROD_MIN, PROD_OPT, PROD_MAX = 500, 750, 1000   # long read tolerates long products
FLANK_PAD     = 900      # bp of template added outside the current amplicon on each side
N_RETURN      = 30       # primer pairs primer3 returns per locus

# Consensus / het calling from the T21 BAM
MIN_BQ        = 20
MIN_MAPQ      = 20
CONS_MIN_DP   = 8        # min depth to call a consensus base (else fall back to ref)
HET_MIN_DP    = 10       # min depth to evaluate a site as heterozygous
HET_MIN_AF    = 0.15     # minor-allele fraction at/above which a site is "het" -> primers avoid it

# primer3 global settings (tuned to your hotter, longer primers)
P3_GLOBAL = {
    "PRIMER_TASK": "generic",
    "PRIMER_PICK_LEFT_PRIMER": 1,
    "PRIMER_PICK_RIGHT_PRIMER": 1,
    "PRIMER_PICK_INTERNAL_OLIGO": 0,
    "PRIMER_OPT_SIZE": 25,
    "PRIMER_MIN_SIZE": 22,
    "PRIMER_MAX_SIZE": 30,
    "PRIMER_OPT_TM": 64.0,
    "PRIMER_MIN_TM": 62.0,
    "PRIMER_MAX_TM": 75.0,
    "PRIMER_MIN_GC": 35.0,
    "PRIMER_MAX_GC": 65.0,
    "PRIMER_MAX_POLY_X": 4,
    "PRIMER_MAX_SELF_ANY_TH": 45.0,
    "PRIMER_MAX_SELF_END_TH": 35.0,
    "PRIMER_MAX_HAIRPIN_TH": 40.0,
    "PRIMER_PAIR_MAX_COMPL_ANY_TH": 45.0,
    "PRIMER_PAIR_MAX_COMPL_END_TH": 35.0,
    "PRIMER_PRODUCT_SIZE_RANGE": [[PROD_MIN, PROD_MAX]],
    "PRIMER_PRODUCT_OPT_SIZE": PROD_OPT,
    "PRIMER_PAIR_WT_PRODUCT_SIZE_GT": 0.1,
    "PRIMER_PAIR_WT_PRODUCT_SIZE_LT": 0.1,
    "PRIMER_NUM_RETURN": N_RETURN,
}
# ====================================================================

_COMP = str.maketrans("ACGTN", "TGCAN")
def rc(s):
    return s.upper().translate(_COMP)[::-1]


def design_primers_compat(seq_args, global_args):
    """Work across primer3-py API versions."""
    b = primer3.bindings
    if hasattr(b, "design_primers"):
        return b.design_primers(seq_args, global_args)
    return b.designPrimers(seq_args, global_args)   # older camelCase


def locate_amplicon(refseq, fwd, rev):
    """Return (amp_start, amp_end) 0-based half-open on + strand, or None."""
    F = fwd.upper()
    Rrc = rc(rev)            # plus-strand footprint of the reverse primer
    fpos = refseq.find(F)
    rpos = refseq.find(Rrc)
    if fpos < 0 or rpos < 0:
        return None, (fpos, rpos)
    return (fpos, rpos + len(Rrc)), (fpos, rpos)


def scan_t21(bam, chrom, w0, w1, refseq):
    """Over [w0,w1): build consensus base list and the set of het positions (0-based)."""
    n = w1 - w0
    cons = list(refseq[w0:w1])           # default to reference
    het = set()
    for col in bam.pileup(chrom, w0, w1, truncate=True,
                          min_base_quality=MIN_BQ, stepper="samtools"):
        pos = col.reference_pos
        if pos < w0 or pos >= w1:
            continue
        c = {"A": 0, "C": 0, "G": 0, "T": 0}
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            if pr.alignment.mapping_quality < MIN_MAPQ:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = pr.alignment.query_sequence[qpos].upper()
            if base in c:
                c[base] += 1
        dp = sum(c.values())
        if dp == 0:
            continue
        ranked = sorted(c.items(), key=lambda kv: kv[1], reverse=True)
        major, major_n = ranked[0]
        minor_n = ranked[1][1]
        if dp >= CONS_MIN_DP:
            cons[pos - w0] = major
        if dp >= HET_MIN_DP and (minor_n / dp) >= HET_MIN_AF:
            het.add(pos)                 # heterozygous -> primers must avoid
    return "".join(cons), het


def count_chr21_hits(refseq, primer):
    p = primer.upper()
    return refseq.count(p) + refseq.count(rc(p))


def _starts(seq, sub):
    out, i = [], seq.find(sub)
    while i != -1:
        out.append(i)
        i = seq.find(sub, i + 1)
    return out


def insilico_products(refseq, F, R, lo, hi):
    """Count predicted PCR products of size in [lo,hi] anywhere on chr21,
    treating both primers as able to prime in either direction (true e-PCR)."""
    F, R = F.upper(), R.upper()
    # right-extending (sense) anchors: product left bound = site start
    sense = _starts(refseq, F) + _starts(refseq, R)
    # left-extending (antisense) anchors: product right bound = site end
    anti = [i + len(F) for i in _starts(refseq, rc(F))] + \
           [i + len(R) for i in _starts(refseq, rc(R))]
    sense.sort(); anti.sort()
    n = 0
    for s in sense:
        for a in anti:
            d = a - s
            if d < lo:
                continue
            if d > hi:
                break
            n += 1
    return n


def main():
    fa = pysam.FastaFile(REF)
    if CHROM not in fa.references:
        sys.exit(f"[ERROR] chrom '{CHROM}' not in {REF}. Available e.g.: "
                 f"{[r for r in fa.references if '21' in r][:5]}")
    refseq = fa.fetch(CHROM).upper()
    clen = len(refseq)
    print(f"[ref] {CHROM} length = {clen:,}")

    t21 = pysam.AlignmentFile(T21_BAM, "rb")
    ont = pysam.AlignmentFile(ONT_BAM, "rb") if ONT_BAM else None

    rows = []
    for name, (fwd, rev) in LOCI.items():
        print(f"\n===== {name} =====")
        amp, raw = locate_amplicon(refseq, fwd, rev)
        if amp is None:
            print(f"  [skip] primer not found on {CHROM} (F idx={raw[0]}, Rrc idx={raw[1]}). "
                  f"Check CHROM / that the lowercase bases are genomic.")
            continue
        amp_s, amp_e = amp
        print(f"  current amplicon: {CHROM}:{amp_s+1:,}-{amp_e:,}  ({amp_e-amp_s} bp)")

        w0 = max(0, amp_s - FLANK_PAD)
        w1 = min(clen, amp_e + FLANK_PAD)
        cons, het = scan_t21(t21, CHROM, w0, w1, refseq)
        het_in = sum(1 for p in het if amp_s <= p < amp_e)
        het_flank = [p for p in het if p < amp_s or p >= amp_e]
        print(f"  het sites: {het_in} inside current amplicon (kept), "
              f"{len(het_flank)} in flanks (primer-excluded)")

        tgt_start = amp_s - w0
        tgt_len   = amp_e - amp_s
        seq_args = {
            "SEQUENCE_ID": name,
            "SEQUENCE_TEMPLATE": cons,
            "SEQUENCE_TARGET": [tgt_start, tgt_len],
            "SEQUENCE_EXCLUDED_REGION": [[p - w0, 1] for p in sorted(het)
                                         if w0 <= p < w1],
        }
        res = design_primers_compat(seq_args, P3_GLOBAL)
        npairs = res.get("PRIMER_PAIR_NUM_RETURNED", 0)
        if not npairs:
            print(f"  [fail] primer3 returned 0 pairs. "
                  f"explain={res.get('PRIMER_PAIR_EXPLAIN','')}")
            continue

        strict = None      # both primers exact-unique on chr21 (best)
        fallback = None    # single in-silico product within size range (acceptable)
        print(f"  {'rank':>4} {'prod':>5} {'L_hit':>5} {'R_hit':>5} {'isPCR':>5} "
              f"{'TmL':>5} {'TmR':>5}  Fwd / Rev")
        for i in range(npairs):
            Fp = res[f"PRIMER_LEFT_{i}_SEQUENCE"]
            Rp = res[f"PRIMER_RIGHT_{i}_SEQUENCE"]
            prod = res[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"]
            tmL = res[f"PRIMER_LEFT_{i}_TM"]
            tmR = res[f"PRIMER_RIGHT_{i}_TM"]
            hL = count_chr21_hits(refseq, Fp)
            hR = count_chr21_hits(refseq, Rp)
            nprod = insilico_products(refseq, Fp, Rp, PROD_MIN, PROD_MAX)
            lstart_rel = res[f"PRIMER_LEFT_{i}"][0]
            rstart_rel = res[f"PRIMER_RIGHT_{i}"][0]
            rec = dict(locus=name, Fwd=Fp, Rev=Rp, prod=prod, tmL=tmL, tmR=tmR,
                       gcL=res[f"PRIMER_LEFT_{i}_GC_PERCENT"],
                       gcR=res[f"PRIMER_RIGHT_{i}_GC_PERCENT"],
                       hL=hL, hR=hR, npcr=nprod,
                       g_s=w0 + lstart_rel, g_e=w0 + rstart_rel + 1, het_in=het_in)
            if strict is None and hL == 1 and hR == 1:
                strict = rec
            if fallback is None and nprod == 1:
                fallback = rec
            tag = ""
            if rec is strict:
                tag = "  <== exact-unique"
            elif rec is fallback and strict is None:
                tag = "  <== single isPCR product"
            print(f"  {i:>4} {prod:>5} {hL:>5} {hR:>5} {nprod:>5} {tmL:>5.1f} {tmR:>5.1f}  "
                  f"{Fp} / {Rp}{tag}")
        chosen = strict or fallback
        if chosen is None:
            print(f"  [warn] no specific pair for {name}: no exact-unique pair and no pair "
                  f"with a single in-silico product. Widen FLANK_PAD / raise PROD_MAX, "
                  f"or swap to a cleaner locus.")
            continue
        if strict is None:
            print(f"  [note] {name}: no exact-unique pair, but chosen pair yields a SINGLE "
                  f"in-silico product on chr21 (Fwd chr21 hits={chosen['hL']}, "
                  f"Rev chr21 hits={chosen['hR']}). Confirm with Primer-BLAST.")

        # optional ONT spanning check
        span = "n/a"
        if ont is not None:
            cnt = 0
            for r in ont.fetch(CHROM, chosen["g_s"], chosen["g_e"]):
                if r.reference_start is not None and r.reference_end is not None:
                    if r.reference_start <= chosen["g_s"] and r.reference_end >= chosen["g_e"]:
                        cnt += 1
            span = cnt
            chosen["ont_spanning"] = cnt
        print(f"  [chosen] {CHROM}:{chosen['g_s']+1:,}-{chosen['g_e']:,}  "
              f"product={chosen['prod']} bp  ONT spanning reads={span}")
        rows.append(chosen)

    # summary table
    print("\n\n===================== REDESIGNED PRIMERS =====================")
    print(f"{'locus':<6}{'product':>8}{'TmF':>6}{'TmR':>6}{'SNPs_in':>8}  Fwd_primer  /  Rev_primer")
    for r in rows:
        print(f"{r['locus']:<6}{r['prod']:>8}{r['tmL']:>6.1f}{r['tmR']:>6.1f}"
              f"{r['het_in']:>8}  {r['Fwd']}  /  {r['Rev']}")
    print("\n[!] These checks are chr21-only and exact-match-only. Before ordering, confirm "
          "whole-genome specificity with UCSC In-Silico PCR (hs1): accept only 1 product, "
          "on chr21, at the intended locus, of the expected size.")


if __name__ == "__main__":
    main()
