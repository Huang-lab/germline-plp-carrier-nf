"""Regression tests for POSIX/macOS path resolution and scheduler-log git hygiene."""
from __future__ import annotations

import gzip
import os
import shutil
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DRIVER = REPO / "acmg_fastvep" / "run_acmg_carriers_chr.sh"
SUBMIT = REPO / "acmg_fastvep" / "submit_acmg_carriers.sh"
GITIGNORE = REPO / ".gitignore"
PRECOMMIT = REPO / "hooks" / "pre-commit"


def _minimal_fastvep_vcf(path: Path) -> None:
    content = (
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations. '
        'Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature|BIOTYPE|EXON|INTRON|HGVSc|HGVSp|'
        'MANE_SELECT|MANE_PLUS_CLINICAL|CANONICAL|APPRIS|TSL|CCDS|FLAGS|PICK|ACMG|ACMG_CRITERIA|ACMG_DISORDERS">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "21\t100\t.\tA\tG\t.\tPASS\t"
        "CSQ=G|stop_gained|HIGH|G1|ENSG1|ENST1|protein_coding|1/2||c.1A>G|p.Lys1*|"
        "NM_1.1||YES|||CCDS1||1|P|PVS1|\tGT\t0/1\n"
    )
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write(content)


def test_driver_resolves_symlinks_and_guards_outdir_inside_indir_portably(tmp_path):
    indir = tmp_path / "results-fastvep-chr21_fv050"
    indir.mkdir()
    _minimal_fastvep_vcf(indir / "c1.fastvep.vcf.gz")

    # 1. Direct outdir inside indir is refused with exit 3
    r_inside = subprocess.run(
        ["bash", str(DRIVER), "--in-dir", str(indir), "-o", str(indir / "nested"), "-j", "1"],
        capture_output=True, text=True, check=False,
    )
    assert r_inside.returncode == 3
    assert "inside --in-dir" in r_inside.stderr

    # 2. Symlink pointing inside indir is also refused with exit 3 (requires realpath resolution)
    target_parent = indir / "sub"
    target_parent.mkdir()
    sym_parent = tmp_path / "sym_into_indir"
    os.symlink(target_parent, sym_parent)
    r_sym = subprocess.run(
        ["bash", str(DRIVER), "--in-dir", str(indir), "-o", str(sym_parent / "out"), "-j", "1"],
        capture_output=True, text=True, check=False,
    )
    assert r_sym.returncode == 3
    assert "inside --in-dir" in r_sym.stderr

    # 3. Valid sibling outdir succeeds portably on Linux and macOS (exit 0, DONE written)
    valid_out = tmp_path / "results-carriers-fastvep_pick-chr21_fv050"
    r_ok = subprocess.run(
        ["bash", str(DRIVER), "--in-dir", str(indir), "-o", str(valid_out), "-j", "1"],
        capture_output=True, text=True, check=False,
    )
    assert r_ok.returncode == 0, r_ok.stderr
    assert (valid_out / "DONE").is_file()


def test_submit_resolves_symlinks_and_guards_batch_and_protected_dirs_portably(tmp_path):
    batch = tmp_path / "batch"
    chr_dir = batch / "results-fastvep-chr21_fv050"
    chr_dir.mkdir(parents=True)
    _minimal_fastvep_vcf(chr_dir / "c1.fastvep.vcf.gz")

    # 1. Symlink to batch root passed as --out-root is refused with exit 3
    sym_batch = tmp_path / "batch_link"
    os.symlink(batch, sym_batch)
    r_same = subprocess.run(
        ["bash", str(SUBMIT), "--batch-root", str(batch), "--out-root", str(sym_batch),
         "--mode", "fastvep_pick", "--dir-suffix", "_fv050", "-P", "acc_test"],
        capture_output=True, text=True, check=False,
    )
    assert r_same.returncode == 3
    assert "--batch-root itself" in r_same.stderr

    # 2. --out-root inside protected results-fastvep-* (even via symlink) is refused with exit 3
    sym_prot = tmp_path / "prot_link"
    os.symlink(chr_dir, sym_prot)
    r_prot = subprocess.run(
        ["bash", str(SUBMIT), "--batch-root", str(batch), "--out-root", str(sym_prot / "sub"),
         "--mode", "fastvep_pick", "--dir-suffix", "_fv050", "-P", "acc_test"],
        capture_output=True, text=True, check=False,
    )
    assert r_prot.returncode == 3
    assert "is inside" in r_prot.stderr


def test_gitignore_ignores_both_out_and_err_scheduler_logs(tmp_path):
    repo = tmp_path / "g"
    repo.mkdir()
    subprocess.run(["git", "init", "-q"], cwd=repo, check=True)
    shutil.copy2(GITIGNORE, repo / ".gitignore")
    for rel in ("job.12345.out", "job.12345.err", "sub/run.99.out", "sub/run.99.err", "logs/x.txt"):
        r = subprocess.run(["git", "check-ignore", "-q", rel], cwd=repo, check=False)
        assert r.returncode == 0, f".gitignore failed to ignore scheduler log {rel}"


def test_precommit_blocks_staged_scheduler_logs_outside_synthetic_fixtures(tmp_path):
    repo = tmp_path / "g"
    repo.mkdir()
    subprocess.run(["git", "init", "-q"], cwd=repo, check=True)
    hook = repo / "pre-commit"
    shutil.copy2(PRECOMMIT, hook)
    hook.chmod(0o755)

    # Normal code file and tests/synthetic/ fixture pass
    (repo / "script.py").write_text("x = 1\n", encoding="utf-8")
    (repo / "tests" / "synthetic").mkdir(parents=True)
    (repo / "tests" / "synthetic" / "fixture.out").write_text("ok\n", encoding="utf-8")
    subprocess.run(["git", "add", "-f", "script.py", "tests/synthetic/fixture.out"], cwd=repo, check=True)
    r_clean = subprocess.run(["bash", str(hook)], cwd=repo, capture_output=True, text=True, check=False)
    assert r_clean.returncode == 0, r_clean.stderr

    # Staging a .err scheduler log outside tests/synthetic/ is blocked
    (repo / "chr19.257000.err").write_text("LSF stderr\n", encoding="utf-8")
    subprocess.run(["git", "add", "-f", "chr19.257000.err"], cwd=repo, check=True)
    r_err = subprocess.run(["bash", str(hook)], cwd=repo, capture_output=True, text=True, check=False)
    assert r_err.returncode != 0
    assert "scheduler log" in r_err.stderr.lower()
