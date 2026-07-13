#!/bin/bash
#BSUB -W 180:00
#BSUB -n 24
#BSUB -J ibs45_biobakery 
#BSUB -R span[hosts=1]
#BSUB -o %J.stdout
#BSUB -e %J.stderr

# Programmed by: Kairi Tanaka
# Programmed on: 12-10-2025
# Programmed to: Compile the Lyu Lab workflow into a single script
# Last modified by: Kairi Tanaka
# Last modified on: 12-12-2025
# Last modified to: Add FastQC and MultiQC steps to compile read stats


# -----------------------------#
# [0] Set up project paths     #
# -----------------------------#

PROJ_DIR="/share/methanomics/ktanaka2/ibs45" # CHANGE DIRECTORY PER PROJECT

RAW_DIR="${PROJ_DIR}/raw_data/raw_fastq"
RAW_QC_DIR="${PROJ_DIR}/intermediate_data/fastqc_raw"
MUL_QC_DIR="${PROJ_DIR}/intermediate_data/multiqc_raw"

FP_OUT="${PROJ_DIR}/intermediate_data/clean_fastq"
KNEAD_OUT="${PROJ_DIR}/intermediate_data/kneaded_fastq"
SCRATCH="/rs1/researchers/z/zlyu3/kneaded_scratch"
KNEAD_LOG="${PROJ_DIR}/intermediate_data/kneaddata"

CONCAT_DIR="${PROJ_DIR}/intermediate_data/concat_fastq"

BB_OUT="${PROJ_DIR}/intermediate_data/biobakery"
SAMS_OUT="${BB_OUT}/sams"
BT2_OUT="${BB_OUT}/bowtie2"
MPA_OUT="${BB_OUT}/profiles"
BIOM_OUT="${BB_OUT}/biom_files"
HUMANN_OUT="${BB_OUT}/humann_out"

mkdir -p \
  "$RAW_QC_DIR" "$RAW_QC_DIR" "$FP_OUT" "$KNEAD_OUT" "$SCRATCH" "$KNEAD_LOG" \
  "$CONCAT_DIR" "$SAMS_OUT" "$BT2_OUT" "$MPA_OUT" "$BIOM_OUT" "$HUMANN_OUT"

# Databases
DB_MPA="/rs1/researchers/z/zlyu3/biobakery_databases/metaphlan_databases"
DB_MPA_INDEX="mpa_vJun23_CHOCOPhlAnSGB_202307"

DB_CHOCOPHLAN="/rs1/researchers/z/zlyu3/biobakery_databases/humann_databases/data/chocophlan"
DB_UNIREF="/rs1/researchers/z/zlyu3/biobakery_databases/humann_databases/data/uniref"

source ~/.bashrc

# =================================================#
# [1/5] FastQC on raw FASTQ files and then MultiQC  #
# =================================================#

echo "[1a/5] Running FastQC on raw FASTQ files..."

conda activate /usr/local/usrapps/methanomics/ktanaka2/bioinfo

fastqc \
  --threads 24 \
  --outdir "$RAW_QC_DIR" \
  "${RAW_DIR}"/*.fq.gz

echo "[1a/5] FastQC completed!"

echo "[1b/5] Running MultiQC on raw FASTQ files..."

multiqc \
  "$RAW_QC_DIR" \
  --outdir "$MUL_QC_DIR" \
  --data-format tsv \
  --export

echo "[1b/5] MultiQC completed!"

echo

# ========================================#
# [2/5] fastp: quality trimming            #
# ========================================#

echo "[2/5] Running fastp on raw reads..."

fwd_ext="_1.fq.gz"
rev_ext="_2.fq.gz"

for fwd_file in "${RAW_DIR}"/*"${fwd_ext}"; do
  [[ -e "$fwd_file" ]] || break

  base="$(basename "$fwd_file")"
  sample="${base%${fwd_ext}}"
  rev_file="${RAW_DIR}/${sample}${rev_ext}"

  echo "  - fastp on sample: ${sample}"

  [[ -f "$rev_file" ]] || { echo "    Missing reverse read, skipping"; continue; }

  fastp \
    -i "$fwd_file" -I "$rev_file" \
    -o "${FP_OUT}/${sample}_clean_1.fq.gz" \
    -O "${FP_OUT}/${sample}_clean_2.fq.gz" \
    --detect_adapter_for_pe \
    --trim_poly_g --poly_g_min_len 5 \
    --trim_poly_x --poly_x_min_len 5 \
    --overrepresentation_analysis \
    -R "${sample}_fastp_report" \
    -h "${sample}_fastp_report.html" \
    -j "${sample}_fastp_report.json" \
    -w 24
done

conda deactivate
echo "[2/5] fastp completed!"
echo

# ========================================#
# [3/5] kneaddata                          #
# ========================================#

echo "[3/5] Running kneaddata..."

conda activate kneaddata

for fwd in "${FP_OUT}"/*_clean_1.fq.gz; do
  [[ -e "$fwd" ]] || break

  sample="$(basename "$fwd" _clean_1.fq.gz)"
  rev="${FP_OUT}/${sample}_clean_2.fq.gz"

  echo "  - kneaddata on ${sample}"

  [[ -f "$rev" ]] || continue

  kneaddata \
    --input1 "$fwd" \
    --input2 "$rev" \
    --output "$KNEAD_OUT" \
    --output-prefix "${sample}_kneaded" \
    --reference-db /rs1/researchers/z/zlyu3/biobakery_databases/kneaddata_db_human_genome \
    --threads 24 \
    --run-fastqc-start \
    --run-fastqc-end \
    --scratch "$SCRATCH" \
    --log "${KNEAD_LOG}/${sample}.log" \
    --sequencer-source NexteraPE \
    --decontaminate-pairs strict
done

echo "Compiling read stats..."
kneaddata_read_count_table --input "${KNEAD_LOG}/" --output "${KNEAD_LOG}/kneaddata_readstats.tsv"
echo "Read stats from kneaddata can be found in ${KNEAD_LOG}/kneaddata_readstats.tsv"

conda deactivate
echo "[3/5] kneaddata completed!"
echo

# ========================================#
# [4/5] Merge paired reads                 #
# ========================================#

echo "[4/5] Merging kneaddata paired reads..."

for fwd in "${KNEAD_OUT}"/*_paired_1.fastq; do
  sample="$(basename "$fwd" _kneaded_paired_1.fastq)"
  rev="${KNEAD_OUT}/${sample}_kneaded_paired_2.fastq"
  fwd_o="${KNEAD_OUT}/${sample}_kneaded_unmatched_1.fastq"
  rev_o="${KNEAD_OUT}/${sample}_kneaded_unmatched_2.fastq"

  [[ -f "$rev" ]] || continue

  cat "$fwd" "$rev" "$fwd_o" "$rev_o" | pigz -c > "${CONCAT_DIR}/${sample}_merged.fq.gz"
done

echo "[4/5] Merging completed!"
echo

# ========================================#
# [5/5] MetaPhlAn + HUMAnN                 #
# ========================================#

echo "[5/5] Running MetaPhlAn and HUMAnN..."

conda activate /usr/local/usrapps/methanomics/ktanaka2/humann
# ---- MetaPhlAn ----
echo "  [5a] MetaPhlAn..."

for f in "${CONCAT_DIR}"/*_merged.fq.gz; do
  [[ -e "$f" ]] || { echo "Error: No merged fastq file found in ${CONCAT_DIR}"; exit 1; }

  sample="$(basename "$f")"
  sample="${sample%_merged.fq.gz}"

  echo "    - MetaPhlAn on ${sample}"

  metaphlan "$f" --input_type fastq \
    -s "${SAMS_OUT}/${sample}.sam.bz2" \
    --bowtie2out "${BT2_OUT}/${sample}.bowtie2.bz2" \
    -o "${MPA_OUT}/${sample}_profiled.tsv" \
    --offline \
    --bowtie2db "${DB_MPA}" \
    --index "${DB_MPA_INDEX}" \
    --biom "${BIOM_OUT}/${sample}_profile.biom" \
    -t rel_ab_w_read_stats \
    --nproc 24
done

echo ""

READSTATS_OUT="${BB_OUT}/metaphlan_readstats.tsv"
echo -e "file\treads_processed\test_reads_mapped_to_known_clades" > "$READSTATS_OUT"

shopt -s nullglob
for IN in "${MPA_OUT}"/*_profiled.tsv; do

  reads_processed="$(
    awk '
      /^#[0-9]+[[:space:]]+reads processed$/ {
        gsub(/^#/,"",$1); print $1; exit
      }' "$IN"
  )"

  reads_mapped="$(
    awk -F':' '
      /^#estimated_reads_mapped_to_known_clades:/ {
        gsub(/[^0-9]/,"",$2); print $2; exit
      }' "$IN"
  )"

  printf "%s\t%s\t%s\n" \
    "$(basename "$IN")" \
    "${reads_processed:-NA}" \
    "${reads_mapped:-NA}" >> "$READSTATS_OUT"

done

echo "  Wrote: ${READSTATS_OUT}"
echo

echo ""

# ---- HUMAnN ----
echo "  [5b] HUMAnN..."

for f in "${CONCAT_DIR}"/*_merged.fq.gz; do
  sample="$(basename "$f")"
  sample="${sample%_merged.fq.gz}"
  profile_path="${MPA_OUT}/${sample}_profiled.tsv"

  if [[ ! -s "$profile_path" ]]; then
    echo "    - WARNING: Skipping HUMAnN for ${sample}; MetaPhlAn profile missing: ${profile_path}"
    continue
  fi

  outdir="${HUMANN_OUT}/${sample}"
  mkdir -p "$outdir"

  echo "    - HUMAnN on ${sample}"

  humann \
    --input "$f" \
    --output "$outdir" \
    --threads 24 \
    --memory-use maximum \
    --taxonomic-profile "$profile_path" \
    --nucleotide-database "$DB_CHOCOPHLAN" \
    --protein-database "$DB_UNIREF" \
    --verbose
done

conda deactivate

echo "[4/4] MetaPhlAn + HUMAnN completed!"
echo "Pipeline finished successfully."
