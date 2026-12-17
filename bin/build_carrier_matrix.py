#!/usr/bin/env python3
"""Build the per-person carrier matrix (long TSV; optional wide pivot).

Inputs:
  --gt        bcftools query TSV: chr\tpos\tref\talt\tsample\tGT (one row per sample-variant carrying alt)
  --clinvar   classify_clinvar output TSV
  --acmg      fastVEP ACMG output TSV (acmg_variants.tsv from fastvep_pick, or acmg_plp.tsv)
  --am        classify_alphamissense output TSV
  --keep      sample keep-list, one ID per line (optional)
  --out-long  long-format output TSV (chr,pos,ref,alt,gene,person_id,GT,zygosity,
              is_clinvar_PLP,is_acmg_PLP,is_AM_PLP)
  --out-wide  optional wide pivot (variant_key rows × person columns, cell = OR of the three flags)
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict

VariantKey = tuple[str, str, str, str]


def _key(chrom: str, pos: str, ref: str, alt: str) -> VariantKey:
    return (chrom, pos, ref, alt)


def zygosity(gt: str, chrom: str) -> str:
    """Classify a genotype: het / hom_alt / hemizygous / hom_ref / missing.

    Contigs are Ensembl-style here ('X'/'Y', no 'chr'). A haploid call (single
    allele token) is hemizygous; a diploid call on X/Y with only one allele
    present is also inferred hemizygous.
    """
    norm = (gt or "").replace("|", "/").strip()
    if norm in ("", ".", "./.", "./", "/."):
        return "missing"
    toks = norm.split("/")
    called = [t for t in toks if t not in (".", "")]
    if len(toks) == 1:
        return "hemizygous"
    if len(called) == 1 and str(chrom) in ("X", "Y", "chrX", "chrY"):
        return "hemizygous"
    if len(called) < 2:
        return "het" if any(a != "0" for a in called) else "missing"
    a, b = called[0], called[1]
    if a == "0" and b == "0":
        return "hom_ref"
    if a != "0" and b != "0":
        return "hom_alt" if a == b else "het"
    return "het"


def _load_classification(
    path: str, flag_col: str
) -> tuple[dict[VariantKey, dict[str, int]], dict[VariantKey, list[str]]]:
    """Return ({variant_key: {gene: 0/1 flag}}, {variant_key: [ordered non-empty genes]}).

    Multi-gene tables (such as fastvep_pick's acmg_variants.tsv at overlapping loci)
    have one row per (variant, gene); keeping flags per (variant, gene) and combining
    duplicates with max() ensures a non-P/LP row on an overlapping gene never erases
    a P/LP call on another gene.
    """
    by_gene: dict[VariantKey, dict[str, int]] = defaultdict(dict)
    seen_genes: dict[VariantKey, list[str]] = defaultdict(list)
    with open(path, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            k = _key(row["chr"], row["pos"], row["ref"], row["alt"])
            flag = 1 if int(row[flag_col]) else 0
            g = (row.get("gene") or "").strip()
            prev = by_gene[k].get(g, 0)
            by_gene[k][g] = max(prev, flag)
            if g and g not in seen_genes[k]:
                seen_genes[k].append(g)
    return by_gene, seen_genes


def _qualifying_gene_calls(
    k: VariantKey,
    cv_by_gene: dict[VariantKey, dict[str, int]],
    ac_by_gene: dict[VariantKey, dict[str, int]],
    am_by_gene: dict[VariantKey, dict[str, int]],
    fallback_genes: dict[VariantKey, list[str]],
) -> list[tuple[str, int, int, int]]:
    """Return [(gene, cv_flag, ac_flag, am_flag), ...] for all qualifying genes at variant k."""
    cv_map = dict(cv_by_gene.get(k, {}))
    ac_map = dict(ac_by_gene.get(k, {}))
    am_map = dict(am_by_gene.get(k, {}))

    fb_list = fallback_genes.get(k, [])
    fallback = fb_list[0] if fb_list else ""
    if fallback:
        for m in (cv_map, ac_map, am_map):
            if m.get("", 0) == 1:
                m[fallback] = 1
                del m[""]

    ordered_genes: list[str] = []
    for m in (cv_map, ac_map, am_map):
        for g, val in m.items():
            if val == 1 and g and g not in ordered_genes:
                ordered_genes.append(g)

    if not ordered_genes and (
        cv_map.get("", 0) == 1 or ac_map.get("", 0) == 1 or am_map.get("", 0) == 1
    ):
        ordered_genes.append("")

    return [
        (g, cv_map.get(g, 0), ac_map.get(g, 0), am_map.get(g, 0))
        for g in ordered_genes
    ]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gt", required=True)
    ap.add_argument("--clinvar", default="")
    ap.add_argument("--acmg", default="")
    ap.add_argument("--am", default="")
    ap.add_argument("--keep", default="")
    ap.add_argument("--out-long", required=True)
    ap.add_argument("--out-wide", default="")
    args = ap.parse_args()

    cv_by_gene, cv_genes = (_load_classification(args.clinvar, "is_clinvar_PLP") if args.clinvar else ({}, {}))
    ac_by_gene, ac_genes = (_load_classification(args.acmg, "is_acmg_PLP") if args.acmg else ({}, {}))
    am_by_gene, am_genes = (_load_classification(args.am, "is_AM_PLP") if args.am else ({}, {}))

    keep: set[str] | None = None
    if args.keep:
        try:
            with open(args.keep, "r", encoding="utf-8") as fh:
                lines = [ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")]
            # Ignore obviously-non-ID single-line "placeholder"/"none" markers.
            if lines and lines != ["none"] and lines != ["all"]:
                keep = set(lines)
        except OSError:
            keep = None

    all_keys = set(cv_by_gene) | set(ac_by_gene) | set(am_by_gene)
    fallback_genes: dict[VariantKey, list[str]] = {}
    for k in all_keys:
        merged: list[str] = []
        for glist in (cv_genes.get(k, []), ac_genes.get(k, []), am_genes.get(k, [])):
            for g in glist:
                if g and g not in merged:
                    merged.append(g)
        if merged:
            fallback_genes[k] = merged

    qual_calls: dict[VariantKey, list[tuple[str, int, int, int]]] = {}
    for k in all_keys:
        calls = _qualifying_gene_calls(k, cv_by_gene, ac_by_gene, am_by_gene, fallback_genes)
        if calls:
            qual_calls[k] = calls

    long_rows: list[list[str]] = []
    wide_cells: dict = defaultdict(dict)
    seen_sample_gt: dict[tuple[VariantKey, str], str] = {}

    with open(args.gt, "r", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        for row in reader:
            if len(row) < 6:
                continue
            chrom, pos, ref, alt, sample, gt = row[:6]
            if keep is not None and sample not in keep:
                continue
            gt_norm = gt.replace("|", "/").strip()
            if gt_norm in ("./.", ".", "0/0", ""):
                continue
            has_alt = any(a not in ("0", ".", "") for a in gt_norm.split("/"))
            if not has_alt:
                continue
            k = _key(chrom, pos, ref, alt)
            calls = qual_calls.get(k)
            if not calls:
                continue
            prev_gt = seen_sample_gt.get((k, sample))
            if prev_gt is not None:
                if prev_gt != gt_norm:
                    print(
                        f"ERROR: conflicting GT for sample {sample} at {chrom}:{pos} {ref}>{alt}: "
                        f"{prev_gt!r} vs {gt_norm!r}",
                        file=sys.stderr,
                    )
                    return 2
                continue
            seen_sample_gt[(k, sample)] = gt_norm
            zyg = zygosity(gt, chrom)
            any_plp = False
            for gene, cv, ac, am in calls:
                long_rows.append([chrom, pos, ref, alt, gene, sample, gt, zyg, str(cv), str(ac), str(am)])
                if cv or ac or am:
                    any_plp = True
            if args.out_wide:
                vk = f"{chrom}:{pos}:{ref}:{alt}"
                wide_cells[vk][sample] = 1 if any_plp else wide_cells[vk].get(sample, 0)

    with open(args.out_long, "w", encoding="utf-8") as out:
        out.write("chr\tpos\tref\talt\tgene\tperson_id\tGT\tzygosity\tis_clinvar_PLP\tis_acmg_PLP\tis_AM_PLP\n")
        out.writelines("\t".join(r) + "\n" for r in long_rows)

    if args.out_wide:
        samples = sorted({s for cells in wide_cells.values() for s in cells})
        with open(args.out_wide, "w", encoding="utf-8") as out:
            out.write("variant_key\t" + "\t".join(samples) + "\n")
            for vk in sorted(wide_cells):
                cells = wide_cells[vk]
                out.write(vk + "\t" + "\t".join(str(cells.get(s, 0)) for s in samples) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
