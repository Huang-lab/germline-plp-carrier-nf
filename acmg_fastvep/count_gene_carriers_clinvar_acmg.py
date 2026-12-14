"""Count MSM carriers per gene by classification method (unique persons, never rows).

Pure standard-library Python 3 (no pandas: compute nodes have no internet).

EVERY count is restricted to people in the final phenotype cohort (--cohort, required):
cohort column sample_name must equal the genotype person_id. Columns: carriers in cohort,
then Cancer / FamHx / Control (a person in several groups counts once; Cancer wins).

Rows produced (fixed table, in this order):
  ClinVar 2+            BRCA1 BRCA2 MYBPC3 APOE KCNH2 BRCA TPM1   carrier matrix, is_clinvar_PLP == 1
  APOE4 het (e3/e4)     APOE                           rs429358/rs7412 genotypes
  APOE4 hom (e4/e4)     APOE                           rs429358/rs7412 genotypes
  ACMG/AMP (fastVEP)    BRCA1 BRCA2 MYBPC3 APOE KCNH2 BRCA TPM1
                        carrier matrix, is_acmg_PLP == 1 (BRCA = BRCA1 or BRCA2, person once).
                        ACMG P/LP variants that ClinVar calls Benign / Likely_benign
                        (any review-star level; any benign token in clnsig, the same rule
                        plp_rules.clinvar.is_plp uses) are REMOVED before counting
                        (--clinvar-variants-glob; removed variants are listed in
                        acmg_removed_clinvar_blb.tsv, aggregate counts only).

APOE4 diplotype from unphased genotypes (GRCh38):
  rs429358 chr19:44908684 T>C  (C = e4-defining)   c4 = # of C alleles
  rs7412   chr19:44908822 C>T  (T = e2)            t2 = # of T alleles
  e3/e4 : c4 == 1 and t2 == 0      e4/e4 : c4 == 2 and t2 == 0
  c4 == 1 and t2 == 1 is ambiguous (e2/e4 vs e1/e3): reported, in neither row.
  A missing/no-call genotype at either site -> person not classifiable (reported).

A gene with no row at all in the input is reported "NOT IN INPUT", not 0, because a
carrier matrix only lists carriers: it cannot tell "no P/LP carriers" from "gene not covered".
The .lsf prints per-gene variant-level P/LP counts so you can tell which it is.

Output (aggregate; cells <11 shown as "<11"; --show-raw prints raw counts to stdout):
  <out>/gene_carrier_counts.tsv
  <out>/apoe_diplotype_counts.tsv, apoe_allele_counts.tsv   (every diplotype + allele counts/freqs)
  <out>/acmg_removed_clinvar_blb.tsv
"""
import argparse
import csv
import glob
import sys
from collections import defaultdict
from pathlib import Path

MIN_CELL = 11
GENES = ["BRCA1", "BRCA2", "MYBPC3", "APOE", "KCNH2", "BRCA", "TPM1"]  # BRCA = BRCA1 or BRCA2
CLINVAR_GENES = ACMG_GENES = GENES  # both tracks report all genes
SITES = {44908684: ("T", "C"), 44908822: ("C", "T")}  # pos -> (ref, alt), GRCh38 chr19
NOCALL = {".", "./.", ".|.", ""}
BLB_TOKENS = {"benign", "likely_benign"}
HOM = {"hom", "homozygous", "hom_alt"}
AMBIG_LABEL = "e2/e4 (or e1/e3)"
# (C alleles at rs429358, T alleles at rs7412) -> diplotype
DIPLOTYPE = {(0, 0): "e3/e3", (0, 1): "e2/e3", (0, 2): "e2/e2", (1, 0): "e3/e4", (1, 1): AMBIG_LABEL,
             (2, 0): "e4/e4", (1, 2): "e1/e2", (2, 1): "e1/e4", (2, 2): "e1/e1"}
DIPLO_ORDER = ["e2/e2", "e2/e3", AMBIG_LABEL, "e3/e3", "e3/e4", "e4/e4", "e1/e2", "e1/e4", "e1/e1"]

csv.field_size_limit(sys.maxsize)


def suppress(n):
    return str(n) if n >= MIN_CELL else f"<{MIN_CELL}"


def norm_chr(c):
    c = str(c)
    return c[3:] if c.lower().startswith("chr") else c


def is_blb(clnsig):
    """True if any ClinVar significance token is Benign or Likely_benign."""
    toks = [t.strip().lower() for t in str(clnsig).replace("|", "/").replace(",", "/").split("/")]
    return any(t in BLB_TOKENS for t in toks)


def tsv_rows(path):
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        yield rd.fieldnames
        for r in rd:
            yield r


def load_blb_keys(patterns):
    """(chr,pos,ref,alt) -> clnsig for ClinVar Benign/Likely_benign variants."""
    files = sorted({f for pat in patterns for f in glob.glob(pat)})
    if not files:
        sys.exit(f"ERROR: no files match {patterns} (--clinvar-variants-glob)")
    keys, n_rows = {}, 0
    need = ["chr", "pos", "ref", "alt", "clnsig"]
    for f in files:
        it = tsv_rows(f)
        hdr = next(it)
        miss = [c for c in need if not hdr or c not in hdr]
        if miss:
            sys.exit(f"ERROR: {f} lacks columns {miss}")
        for r in it:
            n_rows += 1
            if is_blb(r["clnsig"]):
                keys[(norm_chr(r["chr"]), r["pos"], r["ref"], r["alt"])] = r["clnsig"]
    print(f"  ClinVar variant tables: {len(files)} files, {n_rows} rows, {len(keys)} Benign/Likely_benign variants")
    if n_rows == 0:
        sys.exit("ERROR: ClinVar variant tables are empty")
    return keys


def read_flagged(pattern, flag):
    """Rows of carrier matrices with flag == '1', as dicts of the needed columns."""
    files = sorted(glob.glob(pattern))
    if not files:
        sys.exit(f"ERROR: no files match {pattern}")
    need = ["chr", "pos", "ref", "alt", "gene", "person_id", flag]
    rows, genes, n_rows = [], set(), 0
    for f in files:
        it = tsv_rows(f)
        hdr = next(it)
        miss = [c for c in need if not hdr or c not in hdr]
        if miss:
            sys.exit(f"ERROR: {f} lacks columns {miss}; has {list(hdr or [])[:20]}")
        for r in it:
            n_rows += 1
            genes.add(r["gene"])
            if r[flag] == "1":
                rows.append({"chr": r["chr"], "pos": r["pos"], "ref": r["ref"], "alt": r["alt"],
                             "gene": r["gene"], "person_id": r["person_id"],
                             "zygosity": r.get("zygosity", "")})
    print(f"  read {len(files)} files, {n_rows} rows, {len(rows)} with {flag}==1")
    return rows, genes


def gt_alt_count(gt):
    """Alt-allele count from a diploid GT string; None if no-call/unparseable."""
    gt = gt.strip()
    if gt in NOCALL:
        return None
    alleles = gt.replace("|", "/").split("/")
    if len(alleles) != 2 or any(x not in ("0", "1") for x in alleles):
        return None
    return sum(x == "1" for x in alleles)


def apoe_sets(path, keep):
    """Return (diplotype->persons, no-call persons, info), cohort members only from a headerless TSV chr,pos,ref,alt,person_id,GT."""
    seen = defaultdict(dict)  # pos -> {person: GT}, only records with the expected REF>ALT
    other_rows = defaultdict(int)  # records at the site with different alleles (ignored)
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 6:
                continue
            _c, pos, ref, alt, person, gt = row[:6]
            pos = int(pos)
            if pos not in SITES:
                continue
            if (ref, alt) == SITES[pos]:
                seen[pos][person] = gt
            else:
                other_rows[pos] += 1
    for pos, (ref, alt) in SITES.items():
        if not seen[pos]:
            sys.exit(f"ERROR: no chr19:{pos} {ref}>{alt} records in {path} (site absent, site-filtered "
                     f"VCFs, or a build/strand problem); APOE4 cannot be derived.")
    p429, p7412 = seen[44908684], seen[44908822]
    diplo = defaultdict(set)   # label -> persons
    nocall = set()
    genotyped = set(p429) | set(p7412)
    everyone = genotyped & keep           # restrict to the cohort
    for p in everyone:
        c4 = gt_alt_count(p429.get(p, "."))   # C alleles at rs429358 (e4)
        t2 = gt_alt_count(p7412.get(p, "."))  # T alleles at rs7412 (e2)
        if c4 is None or t2 is None:
            nocall.add(p)
        else:
            diplo[DIPLOTYPE[(c4, t2)]].add(p)
    info = (f"  APOE: {len(genotyped)} genotyped persons, {len(everyone)} in cohort "
            f"({len(keep - genotyped)} of {len(keep)} cohort members have no genotype row at these sites); "
            f"no-call at a site (in cohort): {len(nocall)}; "
            f"ambiguous (e2/e4 or e1/e3): {len(diplo[AMBIG_LABEL])}; rows with other alleles ignored: "
            f"{sum(other_rows.values())}")
    return diplo, nocall, info


def write_apoe_tables(diplo, nocall, out):
    """Full diplotype table and allele counts (cells <MIN_CELL suppressed; freqs from raw counts)."""
    called = sum(len(v) for v in diplo.values())
    lines = ["APOE_DIPLOTYPE\tN\tPCT_OF_CALLED"]
    for lab in DIPLO_ORDER:
        n = len(diplo.get(lab, ()))
        if n == 0 and "e1" in lab:
            continue
        lines.append(f"{lab}\t{suppress(n)}\t{100 * n / called:.3f}" if called else f"{lab}\t{suppress(n)}\t0")
    lines.append(f"NA (no-call at a site)\t{suppress(len(nocall))}\t-")
    lines.append(f"TOTAL\t{called + len(nocall)}\t-")
    (out / "apoe_diplotype_counts.tsv").write_text("\n".join(lines) + "\n")

    cnt = defaultdict(int)
    for lab, ppl in diplo.items():
        if lab == AMBIG_LABEL:
            cnt["e2"] += len(ppl); cnt["e4"] += len(ppl)       # called e2/e4 by convention (as in the reference script)
            continue
        for h in lab.split("/"):
            cnt[h] += len(ppl)
    tot = 2 * called
    al = ["ALLELE\tN_ALLELES\tFREQ"]
    for h in ("e2", "e3", "e4", "e1"):
        if h == "e1" and cnt[h] == 0:
            continue
        al.append(f"{h}\t{suppress(cnt[h])}\t{cnt[h] / tot:.4f}" if tot else f"{h}\t{suppress(cnt[h])}\t0")
    al.append(f"TOTAL\t{tot}\t-")
    (out / "apoe_allele_counts.tsv").write_text("\n".join(al) + "\n")
    print("\n".join(lines)); print("\n".join(al))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--acmg-glob", required=True,
                    help="carrier matrix TSVs (cols chr,pos,ref,alt,gene,person_id,is_acmg_PLP)")
    ap.add_argument("--clinvar-glob", required=True,
                    help="carrier matrix TSVs (cols gene, person_id, is_clinvar_PLP)")
    ap.add_argument("--clinvar-variants-glob", required=True, nargs="+",
                    help="results-chrN/variants/*.clinvar_plp.tsv (chr,pos,ref,alt,clnsig); used to remove "
                         "ACMG P/LP variants that are Benign/Likely_benign in ClinVar")
    ap.add_argument("--apoe-genotypes", default="",
                    help="long TSV chr,pos,ref,alt,person_id,GT at rs429358/rs7412 (no header)")
    ap.add_argument("--cohort", required=True,
                    help="final phenotype cohort TSV (sample_name, group); all counts are restricted to these people")
    ap.add_argument("--out", default="results/gene_carrier_counts")
    ap.add_argument("--show-raw", action="store_true")
    a = ap.parse_args()

    def load(name, pat, flag, genes):
        print(f"[{name}] {pat}")
        rows, present = read_flagged(pat, flag)
        for g in genes:
            if g != "BRCA" and g not in present:
                print(f"  WARNING: {g}: NO CARRIER ROWS for this gene in the input (true 0, or gene not "
                      f"covered: see the [variant-level] lines in the log)")
        return rows, present

    group = {}
    for r in list(tsv_rows(a.cohort))[1:]:
        lab = "Cancer" if r["group"].startswith("Cancer") else r["group"]
        if group.get(r["sample_name"]) != "Cancer":
            group[r["sample_name"]] = lab
    gc = defaultdict(int)
    for lab in group.values():
        gc[lab] += 1
    print(f"[cohort] {a.cohort}: {len(group)} people {dict(gc)}")

    cv, cv_present = load("ClinVar 2+", a.clinvar_glob, "is_clinvar_PLP", CLINVAR_GENES)
    ac, ac_present = load("ACMG/AMP fastVEP", a.acmg_glob, "is_acmg_PLP", ACMG_GENES)
    for name, rows in (("ClinVar 2+", cv), ("ACMG", ac)):
        everyone = {r["person_id"] for r in rows}
        print(f"  {name}: {len(everyone)} P/LP carriers (all genes on the loaded chromosomes), "
              f"{len(everyone & set(group))} in cohort")
    cv = [r for r in cv if r["person_id"] in group]
    ac = [r for r in ac if r["person_id"] in group]

    # ---- remove ACMG P/LP variants that are Benign/Likely_benign in ClinVar ----
    print(f"[ClinVar B/LB filter] {a.clinvar_variants_glob}")
    blb = load_blb_keys(a.clinvar_variants_glob)
    kept, removed = [], defaultdict(set)  # removed: (gene,chr,pos,ref,alt) -> persons
    for r in ac:
        k = (norm_chr(r["chr"]), r["pos"], r["ref"], r["alt"])
        if k in blb:
            removed[(r["gene"], r["chr"], r["pos"], r["ref"], r["alt"])].add(r["person_id"])
        else:
            kept.append(r)
    ac = kept
    affected = set().union(*removed.values()) if removed else set()
    print(f"  removed {len(removed)} ACMG P/LP variants ({len(affected)} carriers affected) "
          f"as Benign/Likely_benign in ClinVar")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rem_lines = ["gene\tchr\tpos\tref\talt\tclinvar_clnsig\tn_carriers"]
    for (gene, ch, pos, ref, alt), ppl in sorted(removed.items()):
        rem_lines.append("\t".join([gene, ch, pos, ref, alt, blb[(norm_chr(ch), pos, ref, alt)],
                                    suppress(len(ppl))]))
    (out / "acmg_removed_clinvar_blb.tsv").write_text("\n".join(rem_lines) + "\n")

    def people(rows, genes):
        return {r["person_id"] for r in rows if r["gene"] in genes}

    # entries: (method, gene label, set of persons or None = unavailable, set of hom persons)
    entries = []
    for g in CLINVAR_GENES:
        gs = {"BRCA1", "BRCA2"} if g == "BRCA" else {g}
        ok = bool(gs & cv_present)
        entries.append(("ClinVar 2+", g, people(cv, gs) if ok else None, set()))
    if a.apoe_genotypes:
        print(f"[APOE4] {a.apoe_genotypes}")
        diplo, nocall, info = apoe_sets(a.apoe_genotypes, set(group))
        print(info)
        write_apoe_tables(diplo, nocall, out)
        entries.append(("APOE4 (heterozygote, diplotype e3/e4)", "APOE", diplo.get("e3/e4", set()), set()))
        entries.append(("APOE4 (homozygote, diplotype e4/e4)", "APOE", diplo.get("e4/e4", set()), set()))
    else:
        print("[APOE4] no --apoe-genotypes given: APOE4 rows will read NOT RUN")
        entries.append(("APOE4 (heterozygote, diplotype e3/e4)", "APOE", None, set()))
        entries.append(("APOE4 (homozygote, diplotype e4/e4)", "APOE", None, set()))
    for g in ACMG_GENES:
        gs = {"BRCA1", "BRCA2"} if g == "BRCA" else {g}
        ok = bool(gs & ac_present)
        entries.append(("ACMG/AMP (ClinVar 2 star/fastVEP)", g,
                        people(ac, gs) if ok else None,
                        {r["person_id"] for r in ac if r["gene"] in gs and r["zygosity"].lower() in HOM}))

    cols = ["carriers_in_cohort", "Cancer", "FamHx", "Control"]
    lines = ["\t".join(["Classification Method", "Gene"] + cols)]
    raw = []
    for method, gene, ppl, _hom in entries:
        if ppl is None:
            lines.append("\t".join([method, gene] + ["NOT IN INPUT / NOT RUN"] * len(cols)))
            continue
        t = defaultdict(int)
        for p in ppl:
            t[group[p]] += 1
        vals = [len(ppl), t["Cancer"], t["FamHx"], t["Control"]]
        lines.append("\t".join([method, gene] + [suppress(v) for v in vals]))
        raw.append((method, gene, vals))

    (out / "gene_carrier_counts.tsv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    if a.show_raw:
        for r in raw:
            print("RAW", *r, sep="\t")
    print(f"wrote {out / 'gene_carrier_counts.tsv'}")


if __name__ == "__main__":
    main()
