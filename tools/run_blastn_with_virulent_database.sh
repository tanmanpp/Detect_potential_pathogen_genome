#!/bin/bash
# ===================================================
# Usage:
#   bash run_blastn_with_virulent_database.sh \
#     -i <input_fasta> \
#     --prefix <output_prefix> \
#     [--outdir <output_dir>] \
#     [-db <database_path>]
#
# Example:
#   bash run_blastn_with_virulent_database.sh \
#     -i barcode07_trimmed.fasta \
#     --prefix barcode07_vfdb \
#     --outdir 06_blast_vfdb
#
# Output files (in outdir):
#   <prefix>.blast.tsv
#   <prefix>.best.tsv
#   <prefix>.sseqid_counts.tsv   (columns: sseqid, n_qseqid_detected, RPM)
#   <prefix>.species_counts.tsv  (columns: species, n_qseqid_detected, RPM)
#   RPM = n_qseqid_detected / total_reads_in_input_fasta * 1,000,000
# ===================================================

set -euo pipefail

# ==== 1️⃣ Default parameters ====
DB_DEFAULT="/mnt/d/YiLun/ncbi_db/virulent_database_from_paper_vfdb/virulent_database_from_paper_vfdb.fasta"
THREADS=10
EVALUE=1e-50
IDENTITY=95
SCOVS_MIN=0
MAX_TARGET=5
REVERSE_QUERY_DB=0

# ==== 2️⃣ Parse arguments ====
while [[ $# -gt 0 ]]; do
  case "$1" in
    -i|--input)
      QUERY="$2"; shift 2 ;;
    --prefix)
      PREFIX="$2"; shift 2 ;;
    --outdir)
      OUTDIR="$2"; shift 2 ;;
    -db|--database)
      DB="$2"; shift 2 ;;
    --identity)
      IDENTITY="$2"; shift 2 ;;
    --scovs_min|--scovs-min)
      SCOVS_MIN="$2"; shift 2 ;;
    --reverse_query_db|--reverse-query-db)
      REVERSE_QUERY_DB=1; shift ;;
    -h|--help)
      echo "Usage: $0 -i <input_fasta> --prefix <output_prefix> [--outdir <dir>] [-db <database_path>] [--identity <percent>] [--scovs_min <percent>] [--reverse_query_db]"
      exit 0 ;;
    *)
      echo "[ERROR] Unknown parameter: $1"
      echo "Usage: $0 -i <input_fasta> --prefix <output_prefix> [--outdir <dir>] [-db <database_path>] [--identity <percent>] [--scovs_min <percent>] [--reverse_query_db]"
      exit 1 ;;
  esac
done

# ==== 3️⃣ Check required arguments ====
if [[ -z "${QUERY:-}" || -z "${PREFIX:-}" ]]; then
  echo "[ERROR] -i and --prefix are required"
  echo "Usage: $0 -i <input_fasta> --prefix <output_prefix> [--outdir <dir>] [-db <database_path>] [--identity <percent>] [--scovs_min <percent>] [--reverse_query_db]"
  exit 1
fi

DB="${DB:-$DB_DEFAULT}"
DB_EXPANDED=$(eval echo "$DB")

OUTDIR="${OUTDIR:-.}"
mkdir -p "$OUTDIR"

# ==== 4️⃣ Count total reads in input FASTA (for RPM) ====

# ==== 5️⃣ Output filenames from prefix ====
OUT="${OUTDIR}/${PREFIX}.blast.tsv"
OUT_BEST="${OUTDIR}/${PREFIX}.best.tsv"
OUT_SSEQID_SUM="${OUTDIR}/${PREFIX}.sseqid_counts.tsv"
OUT_SPECIES_SUM="${OUTDIR}/${PREFIX}.species_counts.tsv"

# ==== 6️⃣ Temp files (avoid collision in parallel runs) ====
TMP_BLAST="$(mktemp "${OUTDIR}/tmp_blast.XXXXXX.tsv")"
TMP_WITH_HEADER="$(mktemp "${OUTDIR}/tmp_with_header.XXXXXX.tsv")"
BLAST_QUERY="$QUERY"
BLAST_DB="$DB_EXPANDED"

cleanup() {
  rm -f "$TMP_BLAST" "$TMP_WITH_HEADER"
}
trap cleanup EXIT

if [[ "$REVERSE_QUERY_DB" == "1" ]]; then
  CONTIG_DB_PREFIX="${OUTDIR}/${PREFIX}.contigs_blastdb"
  echo "[INFO] Reverse mode: building local BLAST database from input FASTA..."
  makeblastdb -in "$QUERY" -dbtype nucl -out "$CONTIG_DB_PREFIX"
  BLAST_QUERY="$DB_EXPANDED"
  BLAST_DB="$CONTIG_DB_PREFIX"
fi

echo "[INFO] Counting total query sequences..."
TOTAL_READS=$(grep -c '^>' "$BLAST_QUERY")
echo "[INFO] Total query sequences: ${TOTAL_READS}"

# ==== 6️⃣ Run blastn ====

echo "[INFO] Running blastn..."
blastn -task megablast \
  -query "$BLAST_QUERY" \
  -db "$BLAST_DB" \
  -evalue $EVALUE \
  -outfmt "6 qseqid sseqid pident length qlen slen qcovs evalue bitscore" \
  -perc_identity $IDENTITY \
  -max_target_seqs $MAX_TARGET \
  -num_threads $THREADS \
  > "$TMP_BLAST"

# ==== 7️⃣ Calculate scovs + filter + sort ====
if [[ "$REVERSE_QUERY_DB" == "1" ]]; then
  echo "[INFO] Reverse mode: filtering VFDB gene query coverage qcovs >= ${SCOVS_MIN}% and sorting..."
else
  echo "[INFO] Filtering subject coverage scovs >= ${SCOVS_MIN}% and sorting..."
fi

awk -v min_cov="$SCOVS_MIN" -v reverse="$REVERSE_QUERY_DB" 'BEGIN{
  OFS="\t";
  print "qseqid","sseqid","pident","length","qlen","slen","qcovs","evalue","bitscore","scovs","filter_coverage","filter_coverage_type"
}
{
  scovs=($4/$6)*100;
  filter_cov = (reverse == "1") ? $7 : scovs;
  filter_type = (reverse == "1") ? "qcovs" : "scovs";
  if (filter_cov >= min_cov) {
    printf "%s\t%s\t%.2f\t%d\t%d\t%d\t%.2f\t%s\t%s\t%.2f\t%.2f\t%s\n",
           $1,$2,$3,$4,$5,$6,$7,$8,$9,scovs,filter_cov,filter_type
  }
}' "$TMP_BLAST" > "$TMP_WITH_HEADER"

{
  head -n 1 "$TMP_WITH_HEADER"
  tail -n +2 "$TMP_WITH_HEADER" \
    | LC_ALL=C sort -t $'\t' -k11,11nr -k3,3nr
} > "$OUT"


# ==== 8️⃣ Best hit per qseqid (cap scovs > 100 => 100, then pident) ====
echo "[INFO] Selecting best hit per qseqid..."
awk -F'\t' 'BEGIN{OFS="\t"}
NR==1{print $0,"\tscovs_capped"; next}
{
  sc=$10+0; if(sc>100) sc=100;
  print $0, sprintf("%.2f", sc)
}' "$OUT" \
| {
    read -r header
    echo -e "$header"
    LC_ALL=C sort -t $'\t' -k1,1 -k11,11nr -k3,3nr \
    | awk -F'\t' 'BEGIN{OFS="\t"} !seen[$1]++'
  } > "$OUT_BEST"

# ==== 9️⃣ sseqid summary (sort first, then add header) ====
echo "[INFO] Summarizing by sseqid..."
awk -F'\t' -v total="$TOTAL_READS" 'NR>1{cnt[$2]++}
END{
  for(k in cnt) printf "%s\t%d\t%.4f\n", k, cnt[k], (cnt[k]/total)*1e6
}' "$OUT_BEST" \
| LC_ALL=C sort -t $'\t' -k2,2nr -k1,1 \
| {
    echo -e "sseqid\tn_qseqid_detected\tRPM"
    cat
  } > "$OUT_SSEQID_SUM"

# ==== 🔟 Species (Genus_species) summary (sort first, then add header) ====
echo "[INFO] Summarizing by species..."
awk -F'\t' -v total="$TOTAL_READS" -v reverse="$REVERSE_QUERY_DB" 'NR>1{
  source_id = (reverse == "1") ? $1 : $2;
  split(source_id,a,"_");
  sp=a[1]"_"a[2];
  cnt[sp]++
}
END{
  for(k in cnt) printf "%s\t%d\t%.4f\n", k, cnt[k], (cnt[k]/total)*1e6
}' "$OUT_BEST" \
| LC_ALL=C sort -t $'\t' -k2,2nr -k1,1 \
| {
    echo -e "species\tn_qseqid_detected\tRPM"
    cat
  } > "$OUT_SPECIES_SUM"

echo "[DONE]"
echo "  - $OUT"
echo "  - $OUT_BEST"
echo "  - $OUT_SSEQID_SUM"
echo "  - $OUT_SPECIES_SUM"
