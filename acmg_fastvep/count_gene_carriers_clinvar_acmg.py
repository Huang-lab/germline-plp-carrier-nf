"""Count MSM carriers per gene by classification method (unique persons, never rows).

Rows produced (fixed table, in this order):
  ClinVar 2+            BRCA1 BRCA2 MYBPC3 KCNH2        carrier matrix, is_clinvar_PLP == 1
  APOE4 het (e3/e4)     APOE                           rs429358/rs7412 genotypes
  APOE4 hom (e4/e4)     APOE                           rs429358/rs7412 genotypes
  ACMG/AMP (fastVEP)    BRCA1 BRCA2 MYBPC3 APOE KCNH2 BRCA TPM1
                        ACMG P/LP variants that ClinVar calls Benign / Likely_benign
                        (any review-star level; any benign token in clnsig, the same rule
                        plp_rules.clinvar.is_plp uses) are REMOVED before counting
                        (--clinvar-variants-glob; the removed variants are listed in
                        acmg_removed_clinvar_blb.tsv, aggregate counts only).
                        fastVEP v0.5.0 carrier tables, is_acmg_PLP == 1
                        (BRCA = BRCA1 or BRCA2, person counted once)

APOE4 diplotype from unphased genotypes (GRCh38):
  rs429358 chr19:44908684 T>C  (C = e4-defining)   c4 = # of C alleles
  rs429358 + rs7412 chr19:44908822 C>T (T = e2)    t2 = # of T alleles
  e3/e4 : c4 == 1 and t2 == 0      e4/e4 : c4 == 2 and t2 == 0
  c4 == 1 and t2 == 1 is ambiguous (e2/e4 vs e1/e3): reported, in neither row.
  A missing/no-call genotype at either site -> person not classifiable (reported).

A gene with no row at all in the input is reported "NOT IN INPUT", not 0, because a
carrier matrix only lists carriers: it cannot tell "no P/LP carriers" from "gene not covered".
The .lsf prints per-gene variant-level P/LP counts so you can tell which it is.

Output (aggregate; cells <11 shown as "<11"; --show-raw prints raw counts to stdout):
  <out>/gene_carrier_counts.tsv
"""
import argparse
import glob
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

MIN_CELL = 11
CLINVAR_GENES = ["BRCA1", "BRCA2", "MYBPC3", "KCNH2"]
ACMG_GENES = ["BRCA1", "BRCA2", "MYBPC3", "APOE", "KCNH2", "BRCA", "TPM1"]
SITES = {44908684: ("T", "C"), 44908822: ("C", "T")}  # pos -> (ref, alt), GRCh38 chr19
NOCALL = {".", "./.", ".|.", ""}
BLB_TOKENS = {"benign", "likely_benign"}


def suppress(n):
    return str(n) if n >= MIN_CELL else f"<{MIN_CELL}"


def norm_chr(c):
    c = str(c)
    return c[3:] if c.lower().startswith("chr") else c


def is_blb(clnsig):
    """True if any ClinVar significance token is Benign or Likely_benign."""
    toks = [t.strip().lower() for t in str(clnsig).replace("|", "/").replace(",", "/").split("/")]
    return any(t in BLB_TOKENS for t in toks)


def load_blb_keys(patterns):
    """(chr,pos,ref,alt) -> clnsig for ClinVar Benign/Likely_benign variants, from clinvar_plp.tsv chunks."""
    files = sorted({f for pat in patterns for f in glob.glob(pat)})
    if not files:
        sys.exit(f"ERROR: no files match {patterns} (--clinvar-variants-glob)")
    keys, n_rows = {}, 0
    for f in files:
        for ch in pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False, low_memory=False,
                              usecols=["chr", "pos", "ref", "alt", "clnsig"], chunksize=500_000):
            n_rows += len(ch)
            for c, p, r, a_, sig in zip(ch["chr"], ch["pos"], ch["ref"], ch["alt"], ch["clnsig"]):
                if is_blb(sig):
                    keys[(norm_chr(c), p, r, a_)] = sig
    print(f"  ClinVar variant tables: {len(files)} files, {n_rows} rows, {len(keys)} Benign/Likely_benign variants")
    if n_rows == 0:
        sys.exit("ERROR: ClinVar variant tables are empty")
    return keys


def read_all(pattern, need):
    files = sorted(glob.glob(pattern))
    if not files:
        sys.exit(f"ERROR: no files match {pattern}")
    frames = []
    for f in files:
        # dtype=str: avoids the chr str-vs-int and blank-gene traps
        df = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False, low_memory=False)
        miss = [c for c in need if c not in df.columns]
        if miss:
            sys.exit(f"ERROR: {f} lacks columns {miss}; has {list(df.columns)[:20]}")
        frames.append(df)
    print(f"  read {len(files)} files, {sum(len(x) for x in frames)} rows")
    return pd.concat(frames, ignore_index=True)


def gt_alt_count(gt):
    """Alt-allele count from a diploid GT string; None if no-call/unparseable."""
    gt = gt.strip()
    if gt in NOCALL:
        return None
    alleles = gt.replace("|", "/").split("/")
    if len(alleles) != 2 or any(x not in ("0", "1") for x in alleles):
        return None
    return sum(x == "1" for x in alleles)


def apoe_sets(path):
    """Return (het_e3e4, hom_e4e4, info) from a long table chr,pos,ref,alt,person_id,GT."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                     names=["chr", "pos", "ref", "alt", "person_id", "GT"], header=None)
    df["pos"] = df["pos"].astype(int)
    for pos, (ref, alt) in SITES.items():
        d = df[df["pos"] == pos]
        if d.empty:
            sys.exit(f"ERROR: APOE site chr19:{pos} absent from {path}. The source VCFs may be "
                     f"site-filtered; APOE4 cannot be derived from them.")
        bad = d[(d["ref"] != ref) | (d["alt"] != alt)]
        if len(bad):
            sys.exit(f"ERROR: chr19:{pos} alleles {bad[['ref','alt']].drop_duplicates().values.tolist()} "
                     f"!= expected {ref}>{alt} (build or strand problem)")
    g = {pos: dict(zip(d["person_id"], d["GT"])) for pos, d in df.groupby("pos")}
    p429, p7412 = g[44908684], g[44908822]
    het, hom, ambig, nocall = set(), set(), set(), set()
    for p in set(p429) | set(p7412):
        c4 = gt_alt_count(p429.get(p, "."))
        t2 = gt_alt_count(p7412.get(p, "."))
        if c4 is None or t2 is None:
            nocall.add(p)
        elif t2 == 0 and c4 == 1:
            het.add(p)
        elif t2 == 0 and c4 == 2:
            hom.add(p)
        elif c4 == 1 and t2 == 1:
            ambig.add(p)
    info = (f"  APOE: {len(set(p429) | set(p7412))} persons; no-call at a site: {len(nocall)}; "
            f"ambiguous c4=1/t2=1: {len(ambig)}")
    return het, hom, info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--acmg-glob", required=True,
                    help="fastVEP 0.5.0 carrier TSVs (cols gene, person_id, is_acmg_PLP)")
    ap.add_argument("--clinvar-glob", required=True,
                    help="carrier matrix TSVs (cols gene, person_id, is_clinvar_PLP)")
    ap.add_argument("--clinvar-variants-glob", required=True, nargs="+",
                    help="results-chrN/variants/*.clinvar_plp.tsv (chr,pos,ref,alt,clnsig); used to remove "
                         "ACMG P/LP variants that are Benign/Likely_benign in ClinVar")
    ap.add_argument("--apoe-genotypes", default="",
                    help="long TSV chr,pos,ref,alt,person_id,GT at rs429358/rs7412 (no header)")
    ap.add_argument("--cohort", default="",
                    help="optional final_cohort_long.tsv (sample_name, group) for a group breakdown")
    ap.add_argument("--out", default="results/gene_carrier_counts")
    ap.add_argument("--show-raw", action="store_true")
    a = ap.parse_args()

    def load(name, pat, flag, genes):
        print(f"[{name}] {pat}")
        df = read_all(pat, ["gene", "person_id", flag])
        present = set(df["gene"])
        for g in genes:
            if g in ("BRCA",):
                continue
            if g not in present:
                print(f"  WARNING: {g}: NO CARRIER ROWS for this gene in the input (true 0, or gene not covered: see the [variant-level] lines in the log)")
        return df[df[flag] == "1"], present

    cv, cv_present = load("ClinVar 2+", a.clinvar_glob, "is_clinvar_PLP", CLINVAR_GENES)
    ac, ac_present = load("ACMG/AMP fastVEP", a.acmg_glob, "is_acmg_PLP", ACMG_GENES)

    # ---- remove ACMG P/LP variants that are Benign/Likely_benign in ClinVar ----
    print(f"[ClinVar B/LB filter] {a.clinvar_variants_glob}")
    blb = load_blb_keys(a.clinvar_variants_glob)
    ac = ac.copy()
    ac["_key"] = list(zip(ac["chr"].map(norm_chr), ac["pos"], ac["ref"], ac["alt"]))
    drop = ac["_key"].isin(blb)
    removed = ac[drop]
    ac = ac[~drop].drop(columns="_key")
    rem_lines = ["gene\tchr\tpos\tref\talt\tclinvar_clnsig\tn_carriers"]
    for (gene, ch, pos, ref, alt), grp in removed.groupby(["gene", "chr", "pos", "ref", "alt"]):
        rem_lines.append("\t".join([gene, ch, pos, ref, alt, blb[(norm_chr(ch), pos, ref, alt)],
                                    suppress(grp["person_id"].nunique())]))
    print(f"  removed {removed[['chr','pos','ref','alt']].drop_duplicates().shape[0]} ACMG P/LP variants "
          f"({removed['person_id'].nunique()} carriers affected) as Benign/Likely_benign in ClinVar")
    Path(a.out).mkdir(parents=True, exist_ok=True)
    (Path(a.out) / "acmg_removed_clinvar_blb.tsv").write_text("\n".join(rem_lines) + "\n")

    # (classification method, gene label, set of people or None = unavailable reason)
    entries = []
    for g in CLINVAR_GENES:
        entries.append(("ClinVar 2+", g, set(cv.loc[cv["gene"] == g, "person_id"]) if g in cv_present else None))
    if a.apoe_genotypes:
        print(f"[APOE4] {a.apoe_genotypes}")
        het, hom, info = apoe_sets(a.apoe_genotypes)
        print(info)
        entries.append(("APOE4 (heterozygote, diplotype e3/e4)", "APOE", het))
        entries.append(("APOE4 (homozygote, diplotype e4/e4)", "APOE", hom))
    else:
        print("[APOE4] no --apoe-genotypes given: APOE4 rows will read NOT RUN")
        entries.append(("APOE4 (heterozygote, diplotype e3/e4)", "APOE", None))
        entries.append(("APOE4 (homozygote, diplotype e4/e4)", "APOE", None))
    for g in ACMG_GENES:
        if g == "BRCA":
            ppl = set(ac.loc[ac["gene"].isin(["BRCA1", "BRCA2"]), "person_id"])
            ok = bool({"BRCA1", "BRCA2"} & ac_present)
        else:
            ppl = set(ac.loc[ac["gene"] == g, "person_id"])
            ok = g in ac_present
        entries.append(("ACMG/AMP (ClinVar 2 star/fastVEP)", g, ppl if ok else None))

    group = {}
    if a.cohort:
        c = pd.read_csv(a.cohort, sep="\t", dtype=str, keep_default_na=False)
        for s, gname in zip(c["sample_name"], c["group"]):
            lab = "Cancer" if gname.startswith("Cancer") else gname
            if group.get(s) != "Cancer":
                group[s] = lab

    cols = ["carriers"] + (["in_cohort", "Cancer", "FamHx", "Control"] if group else [])

    def sup(n):
        return str(n) if n >= MIN_CELL else f"<{MIN_CELL}"

    lines = ["\t".join(["Classification Method", "Gene"] + cols)]
    raw = []
    for method, gene, people in entries:
        if people is None:
            lines.append("\t".join([method, gene] + ["NOT IN INPUT / NOT RUN"] * len(cols)))
            continue
        vals = [len(people)]
        if group:
            t = defaultdict(int)
            for p in people:
                if p in group:
                    t["in"] += 1
                    t[group[p]] += 1
            vals += [t["in"], t["Cancer"], t["FamHx"], t["Control"]]
        lines.append("\t".join([method, gene] + [sup(v) for v in vals]))
        raw.append((method, gene, vals))

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "gene_carrier_counts.tsv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    if a.show_raw:
        for r in raw:
            print("RAW", *r, sep="\t")
    print(f"wrote {out / 'gene_carrier_counts.tsv'}")


if __name__ == "__main__":
    main()
