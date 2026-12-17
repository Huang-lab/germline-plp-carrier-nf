import csv
import subprocess
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parent.parent / "bin" / "build_carrier_matrix.py"
FIXTURE_GT = Path(__file__).resolve().parent.parent / "bin" / "fixture_gt_extract.py"


def _write(p, text):
    p.write_text(text, encoding="utf-8")


def test_gt_and_zygosity_roundtrip(tmp_path):
    # One qualifying ClinVar P/LP variant on chr10, and one on chrX for hemizygous.
    clinvar = tmp_path / "c.clinvar_plp.tsv"
    _write(clinvar,
        "chr\tpos\tref\talt\tgene\tclnsig\tclnrevstat\tcondition\tclnsigconf\tstars\tis_clinvar_PLP\n"
        "10\t100\tA\tG\tGENE1\tPathogenic\treviewed_by_expert_panel\tcond\t\t3\t1\n"
        "X\t200\tC\tT\tGENE2\tPathogenic\treviewed_by_expert_panel\tcond\t\t3\t1\n")

    gt = tmp_path / "gt.tsv"
    _write(gt,
        "10\t100\tA\tG\tS_HET\t0/1\n"
        "10\t100\tA\tG\tS_HOM\t1/1\n"
        "10\t100\tA\tG\tS_REF\t0/0\n"        # dropped (not a carrier)
        "X\t200\tC\tT\tS_HEMI\t1\n")          # haploid → hemizygous

    out = tmp_path / "carrier_matrix.tsv"
    subprocess.run(
        [sys.executable, str(BIN), "--gt", str(gt), "--clinvar", str(clinvar),
         "--out-long", str(out)],
        check=True,
    )

    rows = list(csv.DictReader(out.open(), delimiter="\t"))
    by = {(r["person_id"]): r for r in rows}
    assert "S_REF" not in by                       # hom-ref dropped
    assert by["S_HET"]["GT"] == "0/1" and by["S_HET"]["zygosity"] == "het"
    assert by["S_HOM"]["GT"] == "1/1" and by["S_HOM"]["zygosity"] == "hom_alt"
    assert by["S_HEMI"]["GT"] == "1" and by["S_HEMI"]["zygosity"] == "hemizygous"
    # header contract
    assert list(rows[0].keys())[:8] == [
        "chr", "pos", "ref", "alt", "gene", "person_id", "GT", "zygosity"]


def test_zygosity_helper():
    sys.path.insert(0, str(BIN.parent))
    import build_carrier_matrix as bcm
    assert bcm.zygosity("0/1", "10") == "het"
    assert bcm.zygosity("1|1", "10") == "hom_alt"
    assert bcm.zygosity("1", "X") == "hemizygous"
    assert bcm.zygosity("1/.", "X") == "hemizygous"
    assert bcm.zygosity("./.", "10") == "missing"


def test_clinvar_non_plp_gene_does_not_hijack_acmg_plp_gene(tmp_path):
    clinvar = tmp_path / "c.clinvar_plp.tsv"
    _write(clinvar,
        "chr\tpos\tref\talt\tgene\tclnsig\tclnrevstat\tcondition\tclnsigconf\tstars\tis_clinvar_PLP\n"
        "17\t43125300\tG\tA\tNBR2\tUncertain_significance\tsingle\t\t\t1\t0\n")
    acmg = tmp_path / "a.acmg_plp.tsv"
    _write(acmg,
        "chr\tpos\tref\talt\tgene\tacmg_label\tacmg_criteria\tn_pathogenic_criteria\tn_benign_criteria\tis_acmg_PLP\n"
        "17\t43125300\tG\tA\tBRCA1\tPathogenic\tPVS1;PM2_Supporting\t2\t0\t1\n")
    gt = tmp_path / "gt.tsv"
    _write(gt, "17\t43125300\tG\tA\tS1\t0/1\n")
    out = tmp_path / "out.tsv"
    subprocess.run(
        [sys.executable, str(BIN), "--gt", str(gt), "--clinvar", str(clinvar),
         "--acmg", str(acmg), "--out-long", str(out)],
        check=True,
    )
    rows = list(csv.DictReader(out.open(), delimiter="\t"))
    assert len(rows) == 1
    assert rows[0]["gene"] == "BRCA1"
    assert rows[0]["is_clinvar_PLP"] == "0"
    assert rows[0]["is_acmg_PLP"] == "1"


def test_multigene_table_zero_row_does_not_overwrite_plp_row(tmp_path):
    acmg = tmp_path / "acmg_variants.tsv"
    _write(acmg,
        "chr\tpos\tref\talt\tgene\tacmg_label\tacmg_criteria\tn_pathogenic_criteria\tn_benign_criteria\tis_acmg_PLP\n"
        "17\t43125400\tC\tT\tBRCA1\tPathogenic\tPVS1;PM2_Supporting\t2\t0\t1\n"
        "17\t43125400\tC\tT\tNBR2\tUncertain_significance\t\t0\t0\t0\n"
        "17\t43125400\tC\tT\tBRCA1\tUncertain_significance\t\t0\t0\t0\n")
    gt = tmp_path / "gt.tsv"
    _write(gt, "17\t43125400\tC\tT\tS1\t0/1\n")
    out = tmp_path / "out.tsv"
    subprocess.run(
        [sys.executable, str(BIN), "--gt", str(gt), "--acmg", str(acmg), "--out-long", str(out)],
        check=True,
    )
    rows = list(csv.DictReader(out.open(), delimiter="\t"))
    assert len(rows) == 1
    assert rows[0]["gene"] == "BRCA1"
    assert rows[0]["is_acmg_PLP"] == "1"


def test_overlapping_two_plp_genes_emit_one_row_per_qualifying_gene(tmp_path):
    clinvar = tmp_path / "c.tsv"
    _write(clinvar,
        "chr\tpos\tref\talt\tgene\tis_clinvar_PLP\n"
        "17\t100\tA\tG\tGENE1\t1\n"
        "17\t200\tC\tT\tGENE3\t1\n")
    acmg = tmp_path / "a.tsv"
    _write(acmg,
        "chr\tpos\tref\talt\tgene\tis_acmg_PLP\n"
        "17\t100\tA\tG\tGENE2\t1\n"
        "17\t200\tC\tT\tGENE3\t1\n")
    gt = tmp_path / "gt.tsv"
    _write(gt,
        "17\t100\tA\tG\tS1\t0/1\n"
        "17\t200\tC\tT\tS1\t1/1\n")
    out = tmp_path / "out.tsv"
    subprocess.run(
        [sys.executable, str(BIN), "--gt", str(gt), "--clinvar", str(clinvar),
         "--acmg", str(acmg), "--out-long", str(out)],
        check=True,
    )
    rows = list(csv.DictReader(out.open(), delimiter="\t"))
    by_pos_gene = {(r["pos"], r["gene"]): r for r in rows}
    assert set(by_pos_gene) == {("100", "GENE1"), ("100", "GENE2"), ("200", "GENE3")}
    assert by_pos_gene[("100", "GENE1")]["is_clinvar_PLP"] == "1"
    assert by_pos_gene[("100", "GENE1")]["is_acmg_PLP"] == "0"
    assert by_pos_gene[("100", "GENE2")]["is_clinvar_PLP"] == "0"
    assert by_pos_gene[("100", "GENE2")]["is_acmg_PLP"] == "1"
    assert by_pos_gene[("200", "GENE3")]["is_clinvar_PLP"] == "1"
    assert by_pos_gene[("200", "GENE3")]["is_acmg_PLP"] == "1"


def test_blank_gene_on_qualifying_row_falls_back_to_annotated_gene(tmp_path):
    clinvar = tmp_path / "c.tsv"
    _write(clinvar,
        "chr\tpos\tref\talt\tgene\tis_clinvar_PLP\n"
        "17\t500\tA\tT\t\t1\n"
        "17\t600\tC\tG\tWRONG_NONPLP\t0\n")
    am = tmp_path / "am.tsv"
    _write(am,
        "chr\tpos\tref\talt\tgene\tis_AM_PLP\n"
        "17\t500\tA\tT\tTP53\t0\n"
        "17\t600\tC\tG\tRIGHT_PLP\t1\n")
    gt = tmp_path / "gt.tsv"
    _write(gt,
        "17\t500\tA\tT\tS1\t0/1\n"
        "17\t600\tC\tG\tS1\t0/1\n")
    out = tmp_path / "out.tsv"
    subprocess.run(
        [sys.executable, str(BIN), "--gt", str(gt), "--clinvar", str(clinvar),
         "--am", str(am), "--out-long", str(out)],
        check=True,
    )
    rows = {r["pos"]: r for r in csv.DictReader(out.open(), delimiter="\t")}
    assert rows["500"]["gene"] == "TP53" and rows["500"]["is_clinvar_PLP"] == "1"
    assert rows["600"]["gene"] == "RIGHT_PLP" and rows["600"]["is_AM_PLP"] == "1"


def test_duplicate_gt_rows_deduplicated_and_conflicting_gt_refused(tmp_path):
    clinvar = tmp_path / "c.tsv"
    _write(clinvar,
        "chr\tpos\tref\talt\tgene\tis_clinvar_PLP\n"
        "17\t100\tA\tG\tBRCA1\t1\n")
    gt_dup = tmp_path / "gt_dup.tsv"
    _write(gt_dup,
        "17\t100\tA\tG\tS1\t0/1\n"
        "17\t100\tA\tG\tS1\t0/1\n")
    out = tmp_path / "out.tsv"
    subprocess.run(
        [sys.executable, str(BIN), "--gt", str(gt_dup), "--clinvar", str(clinvar), "--out-long", str(out)],
        check=True,
    )
    rows = list(csv.DictReader(out.open(), delimiter="\t"))
    assert len(rows) == 1

    gt_conflict = tmp_path / "gt_conflict.tsv"
    _write(gt_conflict,
        "17\t100\tA\tG\tS1\t0/1\n"
        "17\t100\tA\tG\tS1\t1/1\n")
    r = subprocess.run(
        [sys.executable, str(BIN), "--gt", str(gt_conflict), "--clinvar", str(clinvar), "--out-long", str(out)],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode == 2
    assert "conflicting GT" in r.stderr


def test_fixture_gt_extract_refuses_truncated_sample_columns_and_missing_header(tmp_path):
    pos = tmp_path / "pos.txt"
    _write(pos, "1\t100\n")
    bad_trunc = tmp_path / "trunc.vcf"
    _write(bad_trunc,
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        "1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0\n")
    r1 = subprocess.run(
        [sys.executable, str(FIXTURE_GT), "--vcf", str(bad_trunc), "--positions", str(pos), "--out", str(tmp_path / "o1.gt")],
        capture_output=True, text=True, check=False,
    )
    assert r1.returncode == 2
    assert "sample column" in r1.stderr.lower()

    bad_nohdr = tmp_path / "nohdr.vcf"
    _write(bad_nohdr, "1\t100\t.\tA\tG\t.\tPASS\t.\tGT\n")
    r2 = subprocess.run(
        [sys.executable, str(FIXTURE_GT), "--vcf", str(bad_nohdr), "--positions", str(pos), "--out", str(tmp_path / "o2.gt")],
        capture_output=True, text=True, check=False,
    )
    assert r2.returncode == 2
    assert "no #CHROM header" in r2.stderr
