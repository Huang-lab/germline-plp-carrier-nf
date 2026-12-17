"""Functional tests for build_carrier_matrix.sh (standalone carrier assembly)."""
from __future__ import annotations

import csv
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPT = HERE.parent / "build_carrier_matrix.sh"

VCF = """##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3
1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/1\t0/0\t1/1
1\t200\t.\tC\tT\t.\t.\t.\tGT\t0/0\t0/1\t0/0
1\t300\t.\tG\tA\t.\t.\t.\tGT\t0/0\t0/0\t0/0
"""

# ClinVar P/LP at pos 100; ACMG P/LP at a DIFFERENT variant, pos 200.
CLINVAR = (
    "chr\tpos\tref\talt\tgene\tclnsig\tclnrevstat\tcondition\tclnsigconf\tstars\tis_clinvar_PLP\n"
    "1\t100\tA\tG\tGENEA\tPathogenic\treviewed\t\t\t3\t1\n"
    "1\t200\tC\tT\tGENEB\t\t\t\t\t0\t0\n"
)
ACMG = (
    "chr\tpos\tref\talt\tgene\tacmg_label\tacmg_criteria\tn_pathogenic_criteria\tn_benign_criteria\tis_acmg_PLP\n"
    "1\t200\tC\tT\tGENEB\tLikely_pathogenic\tPVS1;PM2_Supporting\t2\t0\t1\n"
    "1\t100\tA\tG\tGENEA\tUncertain_significance\t\t0\t0\t0\n"
)


def test_combined_carrier_matrix(tmp_path):
    norm = tmp_path / "norm_qc"; norm.mkdir()
    cvd = tmp_path / "variants"; cvd.mkdir()
    acd = tmp_path / "fastvep"; acd.mkdir()
    (norm / "chunk.norm.vcf").write_text(VCF)          # uncompressed → python fallback
    (cvd / "chunk.clinvar_plp.tsv").write_text(CLINVAR)
    (acd / "chunk.acmg_plp.tsv").write_text(ACMG)
    out = tmp_path / "carrier_matrix.tsv"

    r = subprocess.run(
        ["bash", str(SCRIPT), "--norm-dir", str(norm), "--clinvar-dir", str(cvd),
         "--acmg-dir", str(acd), "-o", str(out), "--bcftools", "definitely_not_bcftools"],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode == 0, f"script failed:\n{r.stdout}\n{r.stderr}"
    assert "CARRIER_TABLE_OF_RECORD" in r.stderr
    rows = [ln.split("\t") for ln in out.read_text().splitlines()]
    hdr = rows[0]
    assert hdr[:6] == ["chr", "pos", "ref", "alt", "gene", "person_id"]
    ci = {name: i for i, name in enumerate(hdr)}
    data = rows[1:]

    # pos 100 (ClinVar P/LP): carriers S1 (0/1) and S3 (1/1), flagged clinvar not acmg
    p100 = [r for r in data if r[1] == "100"]
    assert {r[ci["person_id"]] for r in p100} == {"S1", "S3"}
    assert all(r[ci["is_clinvar_PLP"]] == "1" and r[ci["is_acmg_PLP"]] == "0" for r in p100)

    # pos 200 (ACMG-ONLY P/LP): carrier S2 (0/1), flagged acmg not clinvar — the key case
    p200 = [r for r in data if r[1] == "200"]
    assert {r[ci["person_id"]] for r in p200} == {"S2"}
    assert all(r[ci["is_acmg_PLP"]] == "1" and r[ci["is_clinvar_PLP"]] == "0" for r in p200)

    # pos 300 (no P/LP, all hom-ref): no rows
    assert not [r for r in data if r[1] == "300"]


def test_acmg_carriers_dir_table_of_record_and_failed_marker_guard(tmp_path):
    norm = tmp_path / "norm_qc"; norm.mkdir()
    cvd = tmp_path / "variants"; cvd.mkdir()
    pickd = tmp_path / "results-carriers-fastvep_pick-chr17_fv050"; pickd.mkdir()
    (norm / "chunk1.norm.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "17\t100\t.\tA\tG\t.\t.\t.\tGT\t0/1\t0/0\n"
        "17\t200\t.\tC\tT\t.\t.\t.\tGT\t0/0\t0/1\n"
    )
    (cvd / "chunk1.clinvar_plp.tsv").write_text(
        "chr\tpos\tref\talt\tgene\tclnsig\tclnrevstat\tcondition\tclnsigconf\tstars\tis_clinvar_PLP\n"
        "17\t100\tA\tG\tBRCA1\tPathogenic\treviewed\t\t\t3\t1\n"
        "17\t200\tC\tT\tNBR2\tUncertain_significance\tsingle\t\t\t1\t0\n"
    )
    # Multi-gene fastvep_pick acmg_variants.tsv: pos 200 overlaps BRCA1 (P/LP=1) and NBR2 (P/LP=0)
    (pickd / "acmg_variants.tsv").write_text(
        "chr\tpos\tref\talt\tgene\tacmg_label\tacmg_criteria\tn_pathogenic_criteria\tn_benign_criteria\tis_acmg_PLP\tpick_tier\n"
        "17\t200\tC\tT\tBRCA1\tPathogenic\tPVS1;PM2_Supporting\t2\t0\t1\tfastvep_pick\n"
        "17\t200\tC\tT\tNBR2\tUncertain_significance\t\t0\t0\t0\tfastvep_pick\n"
    )

    # 1. Refuses both --acmg-dir and --acmg-carriers-dir together
    r_both = subprocess.run(
        ["bash", str(SCRIPT), "--norm-dir", str(norm), "--acmg-dir", str(cvd),
         "--acmg-carriers-dir", str(pickd), "-o", str(tmp_path / "both.tsv")],
        capture_output=True, text=True, check=False,
    )
    assert r_both.returncode == 2

    # 2. Refuses FAILED marker directory by default (exit 4)
    (pickd / "FAILED").write_text("utc\t2026-12-16T00:00:00Z\nexit_code\t5\nreason\tPICK anomaly\n")
    r_fail = subprocess.run(
        ["bash", str(SCRIPT), "--norm-dir", str(norm), "--clinvar-dir", str(cvd),
         "--acmg-carriers-dir", str(pickd), "-o", str(tmp_path / "fail.tsv"),
         "--bcftools", "definitely_not_bcftools"],
        capture_output=True, text=True, check=False,
    )
    assert r_fail.returncode == 4
    assert "FAILED" in r_fail.stderr

    # 3. Succeeds cleanly with DONE marker and attributes pos 200 carrier S2 to BRCA1 (not NBR2)
    (pickd / "FAILED").unlink()
    (pickd / "DONE").write_text("utc\t2026-12-16T00:00:00Z\ndetail\tmode=fastvep_pick\n")
    out = tmp_path / "ok.tsv"
    r_ok = subprocess.run(
        ["bash", str(SCRIPT), "--norm-dir", str(norm), "--clinvar-dir", str(cvd),
         "--acmg-carriers-dir", str(pickd), "-o", str(out),
         "--bcftools", "definitely_not_bcftools"],
        capture_output=True, text=True, check=False,
    )
    assert r_ok.returncode == 0, r_ok.stderr
    rows = list(csv.DictReader(out.open(), delimiter="\t"))
    by_person = {r["person_id"]: r for r in rows}
    assert by_person["S1"]["gene"] == "BRCA1" and by_person["S1"]["is_clinvar_PLP"] == "1"
    assert by_person["S2"]["gene"] == "BRCA1" and by_person["S2"]["is_acmg_PLP"] == "1" and by_person["S2"]["is_clinvar_PLP"] == "0"


def test_refuses_mismatched_chunk_stems_even_when_counts_match(tmp_path):
    norm = tmp_path / "norm_qc"; norm.mkdir()
    acd = tmp_path / "fastvep"; acd.mkdir()
    (norm / "chunk1.norm.vcf").write_text(VCF)
    (norm / "chunk2.norm.vcf").write_text(VCF.replace("1\t200", "1\t250"))
    (acd / "chunk1.acmg_plp.tsv").write_text(ACMG)
    # Same file count (2 == 2), wrong stem (chunk2 missing, stale_other present)
    (acd / "stale_other.acmg_plp.tsv").write_text(
        "chr\tpos\tref\talt\tgene\tacmg_label\tacmg_criteria\tn_pathogenic_criteria\tn_benign_criteria\tis_acmg_PLP\n"
        "1\t100\tA\tG\tSTALEGENE\tPathogenic\tPVS1\t1\t0\t1\n"
    )
    out = tmp_path / "out.tsv"
    r = subprocess.run(
        ["bash", str(SCRIPT), "--norm-dir", str(norm), "--acmg-dir", str(acd),
         "-o", str(out), "--bcftools", "definitely_not_bcftools"],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode == 4
    assert "chunk2" in r.stderr and "stale_other" in r.stderr

    # With --allow-partial, warns and ignores stale_other rather than contaminating output with STALEGENE
    r_part = subprocess.run(
        ["bash", str(SCRIPT), "--norm-dir", str(norm), "--acmg-dir", str(acd),
         "--allow-partial", "-o", str(out), "--bcftools", "definitely_not_bcftools"],
        capture_output=True, text=True, check=False,
    )
    assert r_part.returncode == 0, r_part.stderr
    assert "WARNING" in r_part.stderr
    assert "STALEGENE" not in out.read_text()

    # Even when ALL expected chunk TSVs exist (missing is empty), an unexpected stale TSV is refused by default
    (acd / "chunk2.acmg_plp.tsv").write_text(ACMG.replace("1\t200", "1\t250"))
    r_extra_only = subprocess.run(
        ["bash", str(SCRIPT), "--norm-dir", str(norm), "--acmg-dir", str(acd),
         "-o", str(out), "--bcftools", "definitely_not_bcftools"],
        capture_output=True, text=True, check=False,
    )
    assert r_extra_only.returncode == 4
    assert "stale_other" in r_extra_only.stderr


def test_refuses_mismatched_sample_sets_and_allows_permuted_sample_order(tmp_path):
    norm = tmp_path / "norm_qc"; norm.mkdir()
    acd = tmp_path / "fastvep"; acd.mkdir()
    (norm / "chunk1.norm.vcf").write_text(
        "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        "1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/1\t0/0\t0/0\n"
    )
    # Chunk 2 drops S3 -> must fail exit 4
    (norm / "chunk2.norm.vcf").write_text(
        "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "1\t200\t.\tC\tT\t.\t.\t.\tGT\t0/0\t0/1\n"
    )
    (acd / "chunk1.acmg_plp.tsv").write_text(
        "chr\tpos\tref\talt\tgene\tacmg_label\tacmg_criteria\tn_pathogenic_criteria\tn_benign_criteria\tis_acmg_PLP\n"
        "1\t100\tA\tG\tGENEA\tPathogenic\tPVS1\t1\t0\t1\n"
    )
    (acd / "chunk2.acmg_plp.tsv").write_text(
        "chr\tpos\tref\talt\tgene\tacmg_label\tacmg_criteria\tn_pathogenic_criteria\tn_benign_criteria\tis_acmg_PLP\n"
        "1\t200\tC\tT\tGENEB\tPathogenic\tPVS1\t1\t0\t1\n"
    )
    r_mismatch = subprocess.run(
        ["bash", str(SCRIPT), "--norm-dir", str(norm), "--acmg-dir", str(acd),
         "-o", str(tmp_path / "bad.tsv"), "--bcftools", "definitely_not_bcftools"],
        capture_output=True, text=True, check=False,
    )
    assert r_mismatch.returncode == 4
    assert "sample" in r_mismatch.stderr.lower()

    # Duplicate sample ID in #CHROM -> must fail exit 4
    (norm / "chunk2.norm.vcf").write_text(
        "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS2\n"
        "1\t200\t.\tC\tT\t.\t.\t.\tGT\t0/0\t0/1\t0/0\n"
    )
    r_dup = subprocess.run(
        ["bash", str(SCRIPT), "--norm-dir", str(norm), "--acmg-dir", str(acd),
         "-o", str(tmp_path / "dup.tsv"), "--bcftools", "definitely_not_bcftools"],
        capture_output=True, text=True, check=False,
    )
    assert r_dup.returncode == 4
    assert "duplicate" in r_dup.stderr.lower()

    # Same sample set in permuted column order (S3, S1, S2) -> succeeds and maps S3 accurately!
    (norm / "chunk2.norm.vcf").write_text(
        "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3\tS1\tS2\n"
        "1\t200\t.\tC\tT\t.\t.\t.\tGT\t0/1\t0/0\t0/0\n"
    )
    out_perm = tmp_path / "perm.tsv"
    r_perm = subprocess.run(
        ["bash", str(SCRIPT), "--norm-dir", str(norm), "--acmg-dir", str(acd),
         "-o", str(out_perm), "--bcftools", "definitely_not_bcftools"],
        capture_output=True, text=True, check=False,
    )
    assert r_perm.returncode == 0, r_perm.stderr
    rows = list(csv.DictReader(out_perm.open(), delimiter="\t"))
    by_pos = {r["pos"]: r["person_id"] for r in rows}
    assert by_pos == {"100": "S1", "200": "S3"}
