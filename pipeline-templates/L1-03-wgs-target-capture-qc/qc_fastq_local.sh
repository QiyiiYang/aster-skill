#!/bin/bash
# ============================================================
# QC Template: FASTQ → Local  (WGS & Target Capture)
# 3-step: Raw FastQC → fastp trim → Post-trim FastQC
# Uses GNU parallel for multi-sample throughput
# Placeholders: search for {{...}} and replace before use
# ============================================================
set -euo pipefail

# ---- Placeholders (fill in before running) ----
READS_DIR="{{READS_DIR}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
SAMPLES=({{SAMPLE_LIST}})
JOBS={{JOBS}}                      # parallel jobs (e.g. 4)
THREADS_PER_JOB={{THREADS_PER_JOB}} # threads per job (e.g. 4)
CONDA_ENV="{{CONDA_ENV}}"
MINLEN={{MINLEN}}                  # 36 (target capture) or 50 (WGS)
# -----------------------------------------------

# Resolve bundled resources independently of the working/job directory.
if [[ -z "${ASTER_SKILL_ROOT:-}" ]]; then
    # ASTER_SKILL_ROOT_DEFAULT
    ASTER_SKILL_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd -P)"
fi
if [[ ! -r "$ASTER_SKILL_ROOT/SKILL.md" || ! -r "$ASTER_SKILL_ROOT/pipeline-templates/env/conda_init.sh" ]]; then
    echo "ERROR: invalid ASTER_SKILL_ROOT: $ASTER_SKILL_ROOT; set it to the Skill installation on this execution host" >&2
    exit 1
fi
export ASTER_SKILL_ROOT
source "$ASTER_SKILL_ROOT/pipeline-templates/env/conda_init.sh"
conda activate "$CONDA_ENV" 2>/dev/null

for tool in falco fastp multiqc parallel; do
    command -v "$tool" &>/dev/null || { echo "ERROR: $tool not found"; exit 1; }
done

for s in "${SAMPLES[@]}"; do
    [ -f "${READS_DIR}/${s}_R1.fastq.gz" ] && [ -f "${READS_DIR}/${s}_R2.fastq.gz" ] || \
        { echo "ERROR: missing reads for $s"; exit 1; }
done

QC_DIR="${OUTPUT_DIR}/01_falco_raw"
TRIM_DIR="${OUTPUT_DIR}/02_trimmed"
QC_TRIM_DIR="${OUTPUT_DIR}/03_falco_trimmed"
mkdir -p "$QC_DIR" "$TRIM_DIR" "$QC_TRIM_DIR"
python "$ASTER_SKILL_ROOT/pipeline-templates/L1-03-wgs-target-capture-qc/publish_qc_manifest.py" invalidate --output-dir "$OUTPUT_DIR"

echo "========================================="
echo " FASTQ QC — ${#SAMPLES[@]} Samples"
echo " Jobs: $JOBS x $THREADS_PER_JOB cores, MINLEN=$MINLEN"
echo " Input:  $READS_DIR"
echo " Output: $OUTPUT_DIR"
echo "========================================="

echo ""
echo "[1/3] Raw FastQC..."
parallel -j $JOBS "falco -o $QC_DIR ${READS_DIR}/{}_R1.fastq.gz ${READS_DIR}/{}_R2.fastq.gz" \
    ::: "${SAMPLES[@]}"
multiqc "$QC_DIR" -o "$QC_DIR" -f -q 2>/dev/null

echo "[2/3] fastp trimming..."
parallel -j $JOBS "fastp -i ${READS_DIR}/{}_R1.fastq.gz -I ${READS_DIR}/{}_R2.fastq.gz \
    -o ${TRIM_DIR}/{}_R1.trimmed.fastq.gz -O ${TRIM_DIR}/{}_R2.trimmed.fastq.gz \
    --detect_adapter_for_pe --qualified_quality_phred 15 --unqualified_percent_limit 40 \
    --length_required $MINLEN --thread $THREADS_PER_JOB \
    -j ${TRIM_DIR}/{}_fastp.json -h ${TRIM_DIR}/{}_fastp.html" \
    ::: "${SAMPLES[@]}" 2>/dev/null

echo "[3/3] Post-trim FastQC..."
parallel -j $JOBS "falco -o $QC_TRIM_DIR ${TRIM_DIR}/{}_R1.trimmed.fastq.gz ${TRIM_DIR}/{}_R2.trimmed.fastq.gz" \
    ::: "${SAMPLES[@]}"
multiqc "$QC_TRIM_DIR" -o "$QC_TRIM_DIR" -f -q 2>/dev/null

echo ""
echo "DONE. Reports:"
echo "  Raw:     $QC_DIR/multiqc_report.html"
echo "  Trimmed: $QC_TRIM_DIR/multiqc_report.html"

python "$ASTER_SKILL_ROOT/pipeline-templates/L1-03-wgs-target-capture-qc/publish_qc_manifest.py" publish --output-dir "$OUTPUT_DIR" --samples "${SAMPLES[@]}" --data-type "${DATA_TYPE:-unspecified}"
