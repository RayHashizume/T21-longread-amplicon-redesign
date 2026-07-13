# T21-longread-amplicon-redesign
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21341395.svg)](https://doi.org/10.5281/zenodo.21341395)

T2T-guided redesign of allele-discriminating amplicons on chromosome 21 for **long-read amplicon
sequencing** in trisomy 21, with verification that each amplicon resolves all three chromosome 21
copies (P, M1, M2) of the hiPSC line HPS4270 (RIKEN BioResource Research Center Cell Bank).

Amplicons originally designed for short-read sequencing (230–280 bp) were incompatible with a
long-read amplicon platform requiring a minimum insert of 500 bp. Each locus was redesigned to
~750 bp on the **T2T-CHM13v2.0** assembly while keeping all discriminating heterozygous sites
internal to the product.

All coordinates in this module refer to **T2T-CHM13v2.0 (chr21)**.

---

## Final amplicon panel

| Locus | Amplicon (CHM13v2) | Size (bp) | Het sites |
|-------|--------------------|-----------|-----------|
| L01 | chr21:12,203,022–12,203,772 | 751 | 5 |
| L02 | chr21:12,587,069–12,587,816 | 748 | 11 |
| L04 | chr21:12,684,225–12,684,968 | 744 | 4 |
| L08 | chr21:40,745,792–40,746,545 | 754 | 8 |
| L09 | chr21:42,205,208–42,205,967 | 760 | 6 |

Primer sequences: [`primers_chr21_long_amplicons.tsv`](primers_chr21_long_amplicons.tsv)

A sixth candidate locus (**L05**) was **discarded**. It satisfied a chr21-restricted specificity
check but whole-genome in silico PCR showed its only product was an off-target 705 bp amplicon on
**chrX** (chrX:25,383,436–25,384,140), arising from mismatch-tolerant binding of both primers,
with no product at the intended chr21 locus. This is why every candidate pair must be validated
by **whole-genome** in silico PCR (UCSC In-Silico PCR, hs1 assembly) — a chr21-only, exact-match
check is not sufficient.

---

## Scripts

| Script | Purpose |
|--------|---------|
| `remap_to_chm13_simple.sh` | Realign ONT WGS reads from hg38 to T2T-CHM13v2.0, preserving MM/ML base-modification tags |
| `redesign_long_amplicon_primers.py` | Redesign primers to ~750 bp with primer3; keeps existing amplicon inside `SEQUENCE_TARGET`, excludes heterozygous positions via `SEQUENCE_EXCLUDED_REGION` |
| `verify_amplicon_haplotypes.py` | Verify three-haplotype recovery **in silico** on WGS ONT reads (before amplification) |
| `verify_amplicon_reads_haplotypes_v2.py` | Verify three-haplotype recovery from **amplicon NGS reads** |
| `compare_wgs_vs_amplicon_v2.py` | Re-analyse identical site sets in both datasets under identical thresholds |
| `plot_haplotype_ratios_all.py` | Plot haplotype frequencies (grouped with 95% CI, and stacked composition) |

### Requirements

- Python 3.10+ with `pysam`, `primer3-py`, `matplotlib`
- `minimap2` (≥2.26), `samtools` (≥1.18)
- T2T-CHM13v2.0 reference FASTA (indexed)

```bash
conda create -n amplicon python=3.10
conda activate amplicon
pip install pysam primer3-py matplotlib
```

Each script has a `CONFIG` block at the top — set reference and BAM/FASTQ paths there before
running.

---

## Workflow

```bash
conda activate amplicon

# 1. Realign WGS ONT reads (hg38 -> CHM13v2.0), keeping MM/ML tags
bash remap_to_chm13_simple.sh

# 2. Redesign primers to ~750 bp
python redesign_long_amplicon_primers.py
#    -> then validate EVERY pair with whole-genome UCSC In-Silico PCR (hs1).
#       Accept only: exactly one product, on chr21, at the intended locus, expected size.

# 3. Verify haplotype recovery in silico on WGS reads (before ordering primers)
python verify_amplicon_haplotypes.py

# --- PCR and long-read amplicon sequencing performed here ---

# 4. Verify haplotype recovery from amplicon reads
python verify_amplicon_reads_haplotypes_v2.py

# 5. Compare both datasets on identical site sets and thresholds
python compare_wgs_vs_amplicon_v2.py

# 6. Plot
python plot_haplotype_ratios_all.py
```

---

## How haplotypes are called

A long read spanning a cluster of heterozygous sites reads those alleles **in cis** from a single
molecule, so each read can be assigned to one of the three chromosome copies **without external
phasing information**.

Heterozygous sites are called de novo from the read pileup; reads confidently called at every
site in the selected set are converted to haplotype strings; haplotypes supported by ≥5 reads and
≥10% of fully called reads are designated major. **Identical thresholds are applied to the
whole-genome and amplicon datasets.**

### Site-set selection

Amplicon reads (median aligned length 369–519 bp) were **shorter than the amplicons themselves**
(744–760 bp) — no read spanned a full product. Haplotypes are therefore built from reads spanning
the heterozygous-site *cluster*, not the full amplicon.

`verify_amplicon_reads_haplotypes_v2.py` selects the site set by exhaustive search under a single
criterion applied **uniformly to all loci**: among site sets yielding exactly three major
haplotypes from ≥30 fully called reads, choose the set with the **largest number of sites**
(more sites = larger Hamming distances between haplotypes = greater error tolerance).

For L01, L04 and L09 the complete site set was selected. For L02 and L08 a subset was selected
(10 of 11 and 5 of 8) because the full site span (578 and 640 bp) exceeded available read lengths.

---

## Result

Three major haplotypes were recovered at **all five loci in both datasets**, and the haplotype
sequences were **identical between the PCR-free whole-genome data and the amplicon data** at every
locus — reproducibility across two independent experimental systems.

| Locus | Sites used / total | Amplicon (n) | Amplicon freq. (%) | WGS (n) | WGS freq. (%) |
|-------|--------------------|--------------|--------------------|---------|---------------|
| L01 | 5 / 5 | 89 | 36.0 / 30.3 / 29.2 | 47 | 36.2 / 31.9 / 29.8 |
| L02 | 10 / 11 | 39 | 35.9 / 30.8 / 30.8 | 51 | 37.3 / 35.3 / 27.5 |
| L04 | 4 / 4 | 129 | 50.4 / 19.4 / 18.6 | 51 | 41.2 / 23.5 / 17.6 |
| L08 | 5 / 8 | 62 | 48.4 / 33.9 / 11.3 | 54 | 40.7 / 29.6 / 29.6 |
| L09 | 6 / 6 | 148 | 36.5 / 29.1 / 27.7 | 54 | 37.0 / 37.0 / 25.9 |

Frequencies are listed in descending order within each dataset and do not correspond positionally
between columns; per-haplotype correspondence is in `wgs_vs_amplicon_haplotypes_v2.tsv`.

**Interpretation.** Whole-genome abundances approximate the 1:1:1 ratio expected for trisomy at all
five loci. Where amplicon abundances deviate, the deviation reflects **amplification bias**, not a
failure of locus discrimination: at L08 the third haplotype is 11.3% of amplicon reads but 29.6% of
whole-genome reads at the same sites.

**Caveat — L04.** L04 carries the fewest discriminating sites (n = 4) and therefore the smallest
Hamming distances between haplotypes. In the whole-genome data, two sub-threshold haplotypes were
observed (9.8% and 7.8%); both differ from a major haplotype by a **single base** and are
consistent with the basecalling error rate. L04 resolves all three copies but has the **lowest
error tolerance** of the panel.

---

## Data

- **WGS**: ONT PromethION (1D Ligation Sequencing Kit), 120.9 Gb / 5,947,728 reads, read N50 28,693 bp.
  Basecalled with Dorado v1.1.1; realigned to CHM13v2.0 with minimap2.
- **Amplicon NGS**: PrimeSTAR Max (30 cycles, 10 s extension), gel-purified (QIAquick), Nanopore-based
  long-read amplicon sequencing. 448–1,040 reads per locus; mean coverage 242–582×.

## Related repositories

- [`T21-allele-specific-expression`](https://github.com/RayHashizume/T21-allele-specific-expression)
  — allele-specific expression analysis on chromosome 21 (DOI: 10.5281/zenodo.20772770)
- [`Allele-specific-Cas9TargetExtract`](https://github.com/RayHashizume/Allele-specific-Cas9TargetExtract)
  — extraction of allele-specific SpCas9 target sites on chromosome 21 (DOI: 10.5281/zenodo.20782535)

## License

MIT — see `LICENSE`.

## Citation

See `CITATION.cff`, or cite the archived release via its Zenodo DOI.
