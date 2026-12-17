#!/usr/bin/env bash
# Standalone carrier-matrix assembly (no VEP/fastVEP recompute).
#
# Combines, for ONE chromosome/run, the ClinVar + fastVEP-ACMG per-variant
# classifications with genotypes from the QC'd VCFs into a single per-person
# carrier matrix - reusing the pipeline's bin/build_carrier_matrix.py.
#
# Inputs (per chromosome):
#   --norm-dir           results-chrN/norm_qc                           (*.norm.vcf.gz -> genotypes)
#   --clinvar-dir        results-chrN/variants                          (*.clinvar_plp.tsv)
#   --acmg-carriers-dir  results-carriers-fastvep_pick-chrN_fv050       (acmg_variants.tsv + DONE marker; table of record)
#   --acmg-dir           results-fastvep-chrN                           (legacy *.acmg_plp.tsv; max over all transcripts)
#
# Output: one carrier_matrix.tsv (long): chr,pos,ref,alt,gene,person_id,GT,
#   zygosity,is_clinvar_PLP,is_acmg_PLP,is_AM_PLP - carriers of any P/LP variant
#   under either framework.
set -euo pipefail

usage() {
    cat >&2 <<'U'
Usage: build_carrier_matrix.sh --norm-dir <norm_qc/> -o <out.tsv> [options]

Required:
  --norm-dir <dir>           dir of QC'd *.norm.vcf.gz (genotype source)
  -o, --out <file>           output combined carrier_matrix.tsv
  (and at least one of:)
  --clinvar-dir <dir>        dir of *.clinvar_plp.tsv (e.g. results-chrN/variants)
  --acmg-carriers-dir <dir>  dir holding acmg_variants.tsv + DONE marker from
                             run_acmg_carriers_chr.sh --mode fastvep_pick
                             (the ACMG table of record; CARRIER_TABLE_OF_RECORD.md)
  --acmg-dir <dir>           legacy dir of *.acmg_plp.tsv (max over all transcripts;
                             NOT the table of record)

Options:
  --keep <file>              sample keep-list (one ID per line)
  --bcftools <bin>           bcftools binary (default: bcftools on PATH; else python fallback)
  --out-wide <file>          also write a wide pivot
  -j, --jobs <N>             parallel per-chunk GT extractions (default 4)
  --allow-partial            proceed even when a chunk has no classifier TSV or when
                             --acmg-carriers-dir holds a FAILED marker (default: refuse)
U
    exit 2
}

HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/.." && pwd)"
NORM=""; OUT=""; CVDIR=""; ACDIR=""; ACPICKDIR=""; KEEP=""; BCF="bcftools"; WIDE=""; JOBS="${JOBS:-4}"
ALLOW_PARTIAL=0
while [ $# -gt 0 ]; do
    case "$1" in
        --norm-dir)          NORM="$2"; shift 2 ;;
        -o|--out)            OUT="$2"; shift 2 ;;
        --clinvar-dir)       CVDIR="$2"; shift 2 ;;
        --acmg-dir)          ACDIR="$2"; shift 2 ;;
        --acmg-carriers-dir) ACPICKDIR="$2"; shift 2 ;;
        --keep)              KEEP="$2"; shift 2 ;;
        --bcftools)          BCF="$2"; shift 2 ;;
        --out-wide)          WIDE="$2"; shift 2 ;;
        -j|--jobs)           JOBS="$2"; shift 2 ;;
        --allow-partial)     ALLOW_PARTIAL=1; shift ;;
        -h|--help)           usage ;;
        *) echo "Unknown arg: $1" >&2; usage ;;
    esac
done
[ -n "$NORM" ] && [ -n "$OUT" ] || usage
if [ -n "$ACDIR" ] && [ -n "$ACPICKDIR" ]; then
    echo "ERROR: pass either --acmg-carriers-dir (table of record) or --acmg-dir, not both" >&2
    exit 2
fi
[ -d "$NORM" ] || { echo "ERROR: --norm-dir not a directory: $NORM" >&2; exit 3; }
[ -n "$CVDIR$ACDIR$ACPICKDIR" ] || {
    echo "ERROR: need --clinvar-dir, --acmg-carriers-dir, and/or --acmg-dir" >&2
    exit 3
}

WORK="$(mktemp -d)"; trap 'rm -rf "$WORK"' EXIT
mkdir -p "$(dirname "$OUT")"

# Chunk inventory first: the QC'd VCFs define the chromosome's exact chunk stems
# and sample universe.
shopt -s nullglob
vcfs=("$NORM"/*.norm.vcf.gz)
[ ${#vcfs[@]} -eq 0 ] && vcfs=("$NORM"/*.vcf.gz)
[ ${#vcfs[@]} -eq 0 ] && vcfs=("$NORM"/*.norm.vcf)
[ ${#vcfs[@]} -eq 0 ] && vcfs=("$NORM"/*.vcf)
shopt -u nullglob
[ ${#vcfs[@]} -gt 0 ] || { echo "ERROR: no VCFs in $NORM" >&2; exit 3; }
n_chunks=${#vcfs[@]}
echo "[carrier] $n_chunks chunk VCF(s) in $NORM" >&2

# Verify every chunk VCF has a valid #CHROM header, no duplicate sample IDs, and
# the exact same sample set across chunks (preventing silent partial-cohort joins).
python3 - "${vcfs[@]}" <<'PY'
import gzip, io, sys

def read_samples(path: str) -> list[str]:
    with open(path, "rb") as raw:
        magic = raw.read(2)
    fh = io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8") if magic == b"\x1f\x8b" else open(path, "r", encoding="utf-8")
    with fh:
        for line in fh:
            if line.startswith("#CHROM"):
                cols = line.rstrip("\n").split("\t")
                return cols[9:] if len(cols) > 9 else []
            if not line.startswith("#") and line.strip():
                break
    print(f"ERROR: chunk VCF lacks a #CHROM header: {path}", file=sys.stderr)
    sys.exit(4)

ref_path = ""
ref_set = None
for p in sys.argv[1:]:
    cur = read_samples(p)
    if len(cur) != len(set(cur)):
        print(f"ERROR: duplicate sample IDs in #CHROM header of {p}", file=sys.stderr)
        sys.exit(4)
    cur_set = set(cur)
    if ref_set is None:
        ref_path = p
        ref_set = cur_set
    elif cur_set != ref_set:
        only_ref = sorted(ref_set - cur_set)[:5]
        only_cur = sorted(cur_set - ref_set)[:5]
        print(
            f"ERROR: sample set mismatch across chunk VCFs: {ref_path} has {len(ref_set)} sample(s) "
            f"while {p} has {len(cur_set)} sample(s) (missing={only_ref}, extra={only_cur}).",
            file=sys.stderr,
        )
        sys.exit(4)
PY

vcf_stem() {
    local n
    n="$(basename "$1")"
    n="${n%.gz}"
    n="${n%.vcf}"
    n="${n%.norm}"
    printf '%s' "$n"
}

EXPECTED_STEMS=()
for v in "${vcfs[@]}"; do
    EXPECTED_STEMS+=("$(vcf_stem "$v")")
done

# Concatenate per-chunk classifier TSVs matched by exact chunk stem, verifying
# identical headers across chunks and refusing missing or unexpected stems unless
# --allow-partial is requested.
concat_checked() {   # label  dir  suffix  out
    local label="$1" dir="$2" suf="$3" out="$4"
    [ -d "$dir" ] || { echo "ERROR: $label not a directory: $dir" >&2; exit 3; }
    local first=1 hdr="" this_hdr="" found=0
    local missing=() extra=() matched_files=()
    : > "$out"

    for stem in "${EXPECTED_STEMS[@]}"; do
        local candidate="$dir/${stem}${suf}"
        if [ -s "$candidate" ]; then
            matched_files+=("$candidate")
        else
            missing+=("$stem")
        fi
    done

    shopt -s nullglob
    for f in "$dir"/*"$suf"; do
        [ -s "$f" ] || continue
        local base stem_f ok=0
        base="$(basename "$f")"
        stem_f="${base%"$suf"}"
        for stem in "${EXPECTED_STEMS[@]}"; do
            if [ "$stem" = "$stem_f" ]; then
                ok=1
                break
            fi
        done
        [ "$ok" = 1 ] || extra+=("$stem_f")
    done
    shopt -u nullglob

    found=${#matched_files[@]}
    if [ ${#missing[@]} -gt 0 ] || [ ${#extra[@]} -gt 0 ]; then
        if [ "$ALLOW_PARTIAL" = 1 ]; then
            echo "[carrier] WARNING: $label has $found matching chunk table(s) for $n_chunks chunk VCF(s) in $dir" \
                 "(missing: ${missing[*]:-none}; extra ignored: ${extra[*]:-none})." >&2
            echo "          --allow-partial given, continuing with matched chunks only." >&2
        else
            echo "ERROR: $label has $found matching chunk table(s) but --norm-dir holds $n_chunks chunk VCF(s) in $dir." >&2
            [ ${#missing[@]} -gt 0 ] && echo "       Missing chunk table(s): ${missing[*]}" >&2
            [ ${#extra[@]} -gt 0 ]   && echo "       Unexpected chunk table(s) with no matching VCF: ${extra[*]}" >&2
            echo "       Finish or re-run the missing chunks in $dir, or pass --allow-partial if a subset is intended." >&2
            exit 4
        fi
    fi

    for f in ${matched_files[@]+"${matched_files[@]}"}; do
        this_hdr="$(head -1 "$f")"
        if [ "$first" = 1 ]; then
            hdr="$this_hdr"; cat "$f" >> "$out"; first=0
        else
            if [ "$this_hdr" != "$hdr" ]; then
                echo "ERROR: header mismatch in $f" >&2
                echo "  expected: $hdr" >&2
                echo "  found:    $this_hdr" >&2
                exit 4
            fi
            tail -n +2 "$f" >> "$out"
        fi
    done
    [ -s "$out" ]
}

CV=""; AC=""
if [ -n "$CVDIR" ]; then
    concat_checked "--clinvar-dir" "$CVDIR" ".clinvar_plp.tsv" "$WORK/clinvar.tsv" && CV="$WORK/clinvar.tsv" || true
fi
if [ -n "$ACPICKDIR" ]; then
    [ -d "$ACPICKDIR" ] || { echo "ERROR: --acmg-carriers-dir not a directory: $ACPICKDIR" >&2; exit 3; }
    python3 "$HERE/carrier_markers.py" check "$ACPICKDIR" "$ALLOW_PARTIAL" "build_carrier_matrix.sh"
    [ -s "$ACPICKDIR/acmg_variants.tsv" ] || {
        echo "ERROR: missing or empty $ACPICKDIR/acmg_variants.tsv" >&2
        exit 3
    }
    AC="$ACPICKDIR/acmg_variants.tsv"
elif [ -n "$ACDIR" ]; then
    echo "[carrier] WARNING: --acmg-dir reads *.acmg_plp.tsv (most-severe call over all transcripts;" \
         "NOT the table of record in CARRIER_TABLE_OF_RECORD.md). Prefer --acmg-carriers-dir." >&2
    concat_checked "--acmg-dir" "$ACDIR" ".acmg_plp.tsv" "$WORK/acmg.tsv" && AC="$WORK/acmg.tsv" || true
fi
[ -n "$CV$AC" ] || { echo "ERROR: no classifier TSVs found under the given dirs" >&2; exit 3; }

# qualifying positions = union of is_clinvar_PLP==1 and is_acmg_PLP==1 (header-located columns)
: > "$WORK/qual.txt"
for spec in ${CV:+"$CV:is_clinvar_PLP"} ${AC:+"$AC:is_acmg_PLP"}; do
    f="${spec%%:*}"; flag="${spec##*:}"
    awk -F'\t' -v flag="$flag" '
        NR==1 { for (i=1;i<=NF;i++) c[$i]=i; next }
        (c[flag] && $(c[flag])==1) { print $(c["chr"])"\t"$(c["pos"]) }
    ' "$f" >> "$WORK/qual.txt"
done
sort -u "$WORK/qual.txt" > "$WORK/qual.pos.txt"
echo "[carrier] $(wc -l < "$WORK/qual.pos.txt") qualifying positions" >&2

# genotypes at qualifying positions from every norm VCF -> gt.tsv (chr pos ref alt sample GT)
: > "$WORK/gt.tsv"

if [ -s "$WORK/qual.pos.txt" ]; then
    have_bcf=0; command -v "$BCF" >/dev/null 2>&1 && have_bcf=1
    if [ "$have_bcf" = 1 ]; then
        echo "[carrier] GT extraction via bcftools (C speed): ${#vcfs[@]} VCF(s)" >&2
    else
        echo "[carrier] WARNING: '$BCF' not found - using the pure-Python fallback," >&2
        echo "          which is 10-50x slower. Load bcftools (ml bcftools) for real data." >&2
    fi
    mkdir -p "$WORK/parts"
    cat > "$WORK/extract_one.sh" <<EXTRACT
#!/usr/bin/env bash
set -euo pipefail
vcf="\$1"
part="$WORK/parts/\$(basename "\$vcf").gt"
if [ "$have_bcf" = 1 ]; then
    "$BCF" query -T "$WORK/qual.pos.txt" \\
        -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%SAMPLE=%GT]\\n' "\$vcf" \\
      | awk -F'\\t' 'BEGIN{OFS="\\t"}{for(i=5;i<=NF;i++){eq=index(\$i,"=");print \$1,\$2,\$3,\$4,substr(\$i,1,eq-1),substr(\$i,eq+1)}}' \\
      > "\$part"
else
    python3 "$REPO/bin/fixture_gt_extract.py" --vcf "\$vcf" --positions "$WORK/qual.pos.txt" --out "\$part"
fi
echo "[gt] done \$(basename "\$vcf")" >&2
EXTRACT
    chmod +x "$WORK/extract_one.sh"

    echo "[carrier] extracting ${#vcfs[@]} chunk(s) with ${JOBS} parallel worker(s)" >&2
    printf '%s\n' "${vcfs[@]}" | xargs -r -P "$JOBS" -I{} "$WORK/extract_one.sh" {}
    shopt -s nullglob
    parts=("$WORK"/parts/*.gt)
    shopt -u nullglob
    if [ ${#parts[@]} -ne "$n_chunks" ]; then
        echo "ERROR: GT extraction produced ${#parts[@]} part file(s) for $n_chunks chunk(s)." >&2
        exit 4
    fi
    cat "${parts[@]}" >> "$WORK/gt.tsv"
fi

python3 "$REPO/bin/build_carrier_matrix.py" \
    --gt "$WORK/gt.tsv" \
    ${CV:+--clinvar "$CV"} ${AC:+--acmg "$AC"} \
    ${KEEP:+--keep "$KEEP"} \
    --out-long "$OUT" ${WIDE:+--out-wide "$WIDE"}

echo "[done] $OUT  ($(( $(wc -l < "$OUT") - 1 )) carrier rows)" >&2
