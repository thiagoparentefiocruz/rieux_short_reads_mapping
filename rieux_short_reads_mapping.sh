#!/bin/bash
# =====================================================================
# RIEUX SHORT READS MAPPING PIPELINE
# CLI wrapper for mapping short paired-end NGS reads to a reference
# sequence on SLURM clusters. Designed for the Fiocruz Rieux HPC,
# but adaptable to other clusters by editing the CONFIG block below.
#
# USAGE (direct execution — recommended):
#   chmod +x rieux_short_reads_mapping.sh
#   ./rieux_short_reads_mapping.sh -i <fastq_dir> -r <target.fasta> -g <target.gff3> [options]
#
# USAGE (sourced — function-style):
#   source rieux_short_reads_mapping.sh
#   rieux_short_reads_mapping -i <fastq_dir> -r <target.fasta> -g <target.gff3> [options]
#
# Run with no arguments to see the full help.
# =====================================================================

RIEUX_VERSION="2.0"

# =====================================================================
# CONFIG BLOCK — EDIT THESE FOR YOUR CLUSTER
# ---------------------------------------------------------------------
# If you are not running on the Fiocruz Rieux HPC, adjust the module
# names, partition names, and scratch base path to match your cluster.
# Everything below this block is cluster-agnostic and should not need
# editing.
# =====================================================================

# --- Software modules (must be loadable via `module load X`) ---
MOD_FASTP="fastp/0.23.4"
MOD_FASTQC="fastqc/0.12.1"
MOD_BWA="bwa-mem2/2.3"
MOD_SAMTOOLS="samtools"
MOD_BCFTOOLS="bcftools"
MOD_BEDTOOLS="bedtools"
MOD_MULTIQC="multiqc"

# --- SLURM partitions ---
DEFAULT_PARTITION_NORMAL="cpu"        # used by default
DEFAULT_PARTITION_FAT="fat"           # used automatically when calculated mem > threshold

# --- Auto-resource-scaling thresholds ---
FAT_PARTITION_MEM_THRESHOLD_GB=250    # if calc mem exceeds this, switch to fat partition
MAX_MEM_CAP_GB=4000                   # hard ceiling on memory requested
MAX_CONCURRENT_ARRAY=15               # max simultaneous array tasks (the %N in --array=1-X%N)

# --- Scratch / temporary workspace ---
SCRATCH_BASE="/scratch/$USER"         # per-task scratch directories created under here

# =====================================================================
# END OF CONFIG BLOCK
# =====================================================================

rieux_short_reads_mapping() {
    # =====================================================================
    # 3-STAGE PIPELINE:
    # Stage 0 : Reference indexing (builds bwa-mem2 index; optional
    #           competitive reference = target + control)
    # Stage 1 : Per-sample array job — QC, trimming, host depletion,
    #           competitive mapping, target purification, coverage stats,
    #           variant calling, per-sample counts.tsv
    # Stage 2 : Consolidation — MultiQC report, feature aggregation,
    #           single sample_metrics.tsv in final_reports/
    # =====================================================================

    # --- Defaults ---
    local MAPQ=30
    local WINDOW_SIZE=500
    local MIN_DEPTH=5
    local MIN_QUAL=30
    local PLOIDY=1            # haploid by default (bacteria/viruses/fungi)
    local EMAIL=""
    local HOST_EXCLUDE=""
    local CONTROL_REF=""
    local INPUT_DIR=""
    local REF_MAP=""
    local GFF_FILE=""
    local OUT_DIR="$PWD/resultados_pipeline"
    local PARTITION=""
    local THREADS=""
    local MEM=""
    local RESUME=0
    local DRY_RUN=0
    local SHOW_VERSION=0

    # Long-option pre-pass (getopts only handles short opts)
    local _filtered_args=()
    local a
    for a in "$@"; do
        case "$a" in
            --version)  SHOW_VERSION=1 ;;
            --help|-\?) set -- "-?" ;;  # forwarded; ? case below handles it
            *) _filtered_args+=( "$a" ) ;;
        esac
    done
    set -- "${_filtered_args[@]}"

    if [ "$SHOW_VERSION" -eq 1 ]; then
        echo "rieux_short_reads_mapping v$RIEUX_VERSION"
        return 0
    fi

    local OPTIND opt
    while getopts "i:r:g:h:c:m:o:p:t:M:w:d:e:Rn" opt; do
        case $opt in
            i) INPUT_DIR=$(realpath "$OPTARG") ;;
            r) REF_MAP=$(realpath "$OPTARG") ;;
            g) GFF_FILE=$(realpath "$OPTARG") ;;
            h) HOST_EXCLUDE=$(realpath "$OPTARG") ;;
            c) CONTROL_REF=$(realpath "$OPTARG") ;;
            m) MAPQ="$OPTARG" ;;
            o) OUT_DIR=$(realpath "$OPTARG") ;;
            p) PARTITION="$OPTARG" ;;
            t) THREADS="$OPTARG" ;;
            M) MEM="$OPTARG" ;;
            w) WINDOW_SIZE="$OPTARG" ;;
            d) MIN_DEPTH="$OPTARG" ;;
            e) EMAIL="$OPTARG" ;;
            R) RESUME=1 ;;
            n) DRY_RUN=1 ;;
            *) echo "Invalid usage. Run with no arguments to see help."; return 1 ;;
        esac
    done

    if [ -z "$INPUT_DIR" ] || [ -z "$REF_MAP" ] || [ -z "$GFF_FILE" ]; then
        echo -e "\n❌ ERROR: Missing required arguments."
        cat <<USAGE
Usage: rieux_short_reads_mapping -i <fastq_dir> -r <target.fasta> -g <target.gff3> [options]

Maps short paired-end NGS reads (.fastq.gz) to a reference genome on a SLURM cluster.
Performs QC, adapter trimming, optional host depletion, optional competitive mapping
against a control genome, target-purified BAM generation, coverage analysis, and
variant calling. All metrics are consolidated into one TSV table per run.

REQUIRED:
  -i  Input directory containing paired-end FASTQ files (*.fastq.gz)
  -r  Target reference genome (FASTA)
  -g  Target reference annotation (GFF3)

OPTIONAL:
  -h  Host genome for read depletion (bwa-mem2 index prefix; the FASTA
      itself does not need to be present at the prefix path, only the
      index files <prefix>.bwt.2bit.64, .0123, .amb, .ann, .pac).
  -c  Control reference for competitive mapping (FASTA).
  -m  Minimum MAPQ for target read counting       [default: $MAPQ]
  -w  Coverage window size in bp                  [default: $WINDOW_SIZE]
  -d  Minimum depth for variant calling           [default: $MIN_DEPTH]
  -e  Email address for SLURM job notifications.
  -o  Output directory                            [default: \$PWD/resultados_pipeline]
  -p  SLURM partition                             [auto: $DEFAULT_PARTITION_NORMAL or $DEFAULT_PARTITION_FAT]
  -t  CPUs per task                               [auto, scales with node]
  -M  Memory per task (e.g. 32G)                  [auto, scales with reference size]
  -R  Resume mode: skip samples with a valid BAM + counts.tsv already on disk.
  -n  Dry run: build the output directory and write SBATCH scripts to
      <out>/logs/ for inspection, but do NOT submit any jobs to SLURM.

INFO:
  --version  Print pipeline version and exit.
  --help     Print this help.

OUTPUT (under -o directory):
  final_reports/sample_metrics.tsv         Main consolidated metrics table
  final_reports/multiqc_report.html        MultiQC quality report
  final_reports/failed_samples.tsv         Samples skipped due to bad FASTQ
  final_reports/SUMMARY.txt                Human-readable run summary
  final_reports/run_command.sh             Exact command used to launch the run
  final_reports/run_config.json            Machine-readable run config
  05_mapping_target/*.bam                  Per-sample target-purified BAMs
  06_variants/*.vcf.gz                     Per-sample variant calls
  07_multiqc_report/                       Full MultiQC output tree
USAGE
        return 1
    fi

    # --- Sanity checks: required files exist ---
    [ ! -s "$REF_MAP" ]   && { echo "❌ ERROR: Target reference not found or empty: $REF_MAP"; return 1; }
    [ ! -s "$GFF_FILE" ]  && { echo "❌ ERROR: GFF3 file not found or empty: $GFF_FILE"; return 1; }
    [ ! -d "$INPUT_DIR" ] && { echo "❌ ERROR: FASTQ input directory does not exist: $INPUT_DIR"; return 1; }
    [ -n "$CONTROL_REF" ]  && [ ! -s "$CONTROL_REF" ]  && { echo "❌ ERROR: Control reference invalid: $CONTROL_REF"; return 1; }

    # --- Host validation: HOST_EXCLUDE is a bwa-mem2 index PREFIX,        ---
    # --- not necessarily a FASTA file. On iGenomes-style mirrors the      ---
    # --- index lives separately (e.g. BWAmem2Index/) from the FASTA       ---
    # --- (WholeGenomeFasta/). We only need the index files at the prefix. ---
    if [ -n "$HOST_EXCLUDE" ]; then
        if [ ! -s "${HOST_EXCLUDE}.bwt.2bit.64" ]; then
            echo "❌ ERROR: Host index not found at ${HOST_EXCLUDE}.bwt.2bit.64"
            echo "    If the FASTA is not indexed yet:  bwa-mem2 index $HOST_EXCLUDE"
            echo "    If you only have index files (no FASTA), pass the index prefix as -h."
            return 1
        fi
    fi

    local LOG_DIR="$OUT_DIR/logs"
    mkdir -p "$LOG_DIR" "$OUT_DIR"/{01_qc_pre,02_trimmed,03_qc_post,04_host_depletion,05_mapping_target,06_variants,07_multiqc_report,ref_index,final_reports}

    echo -e "\n🔍 Scanning FASTQ directory..."
    find "$INPUT_DIR" -type f \( -name "*_R1_*.fastq.gz" -o -name "*_1.fastq.gz" \) | sort > "$LOG_DIR/lista_r1.txt"
    local NUM_SAMPLES=$(wc -l < "$LOG_DIR/lista_r1.txt")

    if [ "$NUM_SAMPLES" -eq 0 ]; then
        echo "❌ ERROR: No R1 FASTQ files detected in $INPUT_DIR"
        echo "    Expected file names matching either '*_R1_*.fastq.gz' or '*_1.fastq.gz'."
        return 1
    fi

    # ---------------------------------------------------------
    # Resource inference
    # ---------------------------------------------------------
    echo -e "🧠 Estimating resources (array architecture)..."

    local HOST_MB=0
    if [ -n "$HOST_EXCLUDE" ]; then
        # Size from FASTA if it exists, otherwise from the .bwt.2bit.64 index file
        if [ -s "$HOST_EXCLUDE" ]; then
            HOST_MB=$(du -mL "$HOST_EXCLUDE" 2>/dev/null | cut -f1)
        elif [ -s "${HOST_EXCLUDE}.bwt.2bit.64" ]; then
            HOST_MB=$(du -mL "${HOST_EXCLUDE}.bwt.2bit.64" 2>/dev/null | cut -f1)
        fi
        [ -z "$HOST_MB" ] && HOST_MB=0
    fi
    local TARGET_MB=$(du -mL "$REF_MAP" 2>/dev/null | cut -f1)
    local CONTROL_MB=$([ -n "$CONTROL_REF" ] && du -mL "$CONTROL_REF" 2>/dev/null | cut -f1 || echo 0)
    [ -z "$TARGET_MB" ]  && TARGET_MB=0
    [ -z "$CONTROL_MB" ] && CONTROL_MB=0

    local PEAK_FASTA_MB=$HOST_MB
    local COMPETITIVE_MB=$(( TARGET_MB + CONTROL_MB ))
    [ "$COMPETITIVE_MB" -gt "$PEAK_FASTA_MB" ] && PEAK_FASTA_MB=$COMPETITIVE_MB

    local CALC_MEM_GB
    local CALC_THREADS
    local AUTO_PARTITION="$DEFAULT_PARTITION_NORMAL"

    # Threads: scale with node capacity, leave room for system
    local NPROC=$(nproc 2>/dev/null || echo 8)
    CALC_THREADS=$(( NPROC / 2 ))
    [ $CALC_THREADS -lt 4 ]  && CALC_THREADS=4
    [ $CALC_THREADS -gt 16 ] && CALC_THREADS=16

    if [ -z "$PEAK_FASTA_MB" ] || [ "$PEAK_FASTA_MB" -eq 0 ]; then
        echo "⚠️  WARNING: Could not read genome sizes. Falling back to SAFETY LOCK defaults."
        CALC_MEM_GB=40
    else
        CALC_MEM_GB=$(( (PEAK_FASTA_MB * 15 / 1024) + 8 ))
        [ $CALC_MEM_GB -lt 16 ] && CALC_MEM_GB=16

        if [ $CALC_MEM_GB -gt $FAT_PARTITION_MEM_THRESHOLD_GB ]; then
            AUTO_PARTITION="$DEFAULT_PARTITION_FAT"
            [ $CALC_MEM_GB -gt $MAX_MEM_CAP_GB ] && CALC_MEM_GB=$MAX_MEM_CAP_GB
        fi
    fi

    PARTITION=${PARTITION:-$AUTO_PARTITION}
    THREADS=${THREADS:-$CALC_THREADS}
    MEM=${MEM:-${CALC_MEM_GB}G}

    # ---------------------------------------------------------
    # Estimate FASTQ size, runtime, peak disk usage
    # ---------------------------------------------------------
    # Rough heuristics for friendly user feedback. These are estimates
    # only and can vary significantly with read length and coverage.
    local TOTAL_FASTQ_MB=0
    if [ -d "$INPUT_DIR" ]; then
        TOTAL_FASTQ_MB=$(du -smL "$INPUT_DIR" 2>/dev/null | cut -f1)
        [ -z "$TOTAL_FASTQ_MB" ] && TOTAL_FASTQ_MB=0
    fi
    local AVG_FASTQ_MB=$(( NUM_SAMPLES > 0 ? TOTAL_FASTQ_MB / NUM_SAMPLES : 0 ))

    # Per-sample wall-time estimate: 2 min baseline + 1 min per 100 MB
    local PER_SAMPLE_MIN=$(( 2 + AVG_FASTQ_MB / 100 ))
    local CONCURRENT_BATCHES=$(( (NUM_SAMPLES + MAX_CONCURRENT_ARRAY - 1) / MAX_CONCURRENT_ARRAY ))
    local EST_WALLTIME_MIN=$(( CONCURRENT_BATCHES * PER_SAMPLE_MIN + 5 ))  # +5 for index+merge
    # Peak scratch: ~5x sum of FASTQ sizes (decompressed FASTQs + intermediate BAMs)
    local EST_PEAK_DISK_GB=$(( (TOTAL_FASTQ_MB * 5) / 1024 ))
    [ $EST_PEAK_DISK_GB -lt 1 ] && EST_PEAK_DISK_GB=1

    # ---------------------------------------------------------
    # Export run_config.json (machine-readable provenance)
    # ---------------------------------------------------------
    local CONFIG_FILE="$OUT_DIR/final_reports/run_config.json"
    cat > "$CONFIG_FILE" <<EOC
{
  "pipeline": "rieux_short_reads_mapping",
  "version": "$RIEUX_VERSION",
  "timestamp": "$(date -Iseconds)",
  "user": "$USER",
  "host": "$(hostname)",
  "inputs": {
    "input_dir": "$INPUT_DIR",
    "ref_target": "$REF_MAP",
    "gff": "$GFF_FILE",
    "host_exclude": "$HOST_EXCLUDE",
    "control_ref": "$CONTROL_REF",
    "n_samples": $NUM_SAMPLES,
    "total_fastq_mb": $TOTAL_FASTQ_MB
  },
  "parameters": {
    "mapq_min": $MAPQ,
    "window_size": $WINDOW_SIZE,
    "min_depth_variant": $MIN_DEPTH,
    "min_qual_variant": $MIN_QUAL,
    "ploidy": $PLOIDY,
    "resume_mode": $RESUME,
    "dry_run": $DRY_RUN
  },
  "resources": {
    "partition": "$PARTITION",
    "threads": $THREADS,
    "memory": "$MEM",
    "max_concurrent_array": $MAX_CONCURRENT_ARRAY
  },
  "output_dir": "$OUT_DIR"
}
EOC

    # ---------------------------------------------------------
    # Save exact invocation command for reproducibility
    # ---------------------------------------------------------
    local RUN_CMD_FILE="$OUT_DIR/final_reports/run_command.sh"
    {
        echo "#!/bin/bash"
        echo "# Exact command used to launch this run."
        echo "# Generated by rieux_short_reads_mapping v$RIEUX_VERSION on $(date -Iseconds)"
        echo "# Re-run with: bash $(basename "$RUN_CMD_FILE")"
        echo ""
        # Reconstruct the command line, preserving quoting on each arg
        printf '%q ' "$0"
        local arg
        for arg in "${BASH_ARGV[@]:0}"; do
            : # placeholder; bash arrays for original args are in $@-style at top-level only
        done
        # The simplest reliable approach: print the resolved arguments we parsed.
        printf -- '-i %q -r %q -g %q' "$INPUT_DIR" "$REF_MAP" "$GFF_FILE"
        [ -n "$HOST_EXCLUDE" ] && printf -- ' -h %q' "$HOST_EXCLUDE"
        [ -n "$CONTROL_REF" ]  && printf -- ' -c %q' "$CONTROL_REF"
        printf -- ' -m %q -w %q -d %q' "$MAPQ" "$WINDOW_SIZE" "$MIN_DEPTH"
        [ -n "$EMAIL" ]        && printf -- ' -e %q' "$EMAIL"
        printf -- ' -o %q -p %q -t %q -M %q' "$OUT_DIR" "$PARTITION" "$THREADS" "$MEM"
        [ $RESUME -eq 1 ]      && printf -- ' -R'
        printf '\n'
    } > "$RUN_CMD_FILE"
    chmod +x "$RUN_CMD_FILE"

    # ---------------------------------------------------------
    # Print run summary to the console
    # ---------------------------------------------------------
    echo "=========================================================="
    echo "🚀 RIEUX SHORT READS MAPPING v$RIEUX_VERSION"
    echo "=========================================================="
    echo "⚙️  Strategy        : Index -> Array ($NUM_SAMPLES tasks) -> Merge"
    echo "⚙️  Resources/task  : Partition=[$PARTITION] | Threads=[$THREADS] | Mem=[$MEM]"
    echo "⚙️  MAPQ min        : $MAPQ | Window: ${WINDOW_SIZE}bp | Var DP>=${MIN_DEPTH} QUAL>=${MIN_QUAL}"
    [ -n "$CONTROL_REF" ] && echo "⚖️  Control ref     : $CONTROL_REF (competitive mapping)"
    [ -n "$EMAIL" ]       && echo "✉️  Notifications   : $EMAIL"
    [ $RESUME -eq 1 ]     && echo "🔄 Resume mode     : ACTIVE"
    [ $DRY_RUN -eq 1 ]    && echo "🧪 DRY RUN          : SBATCH scripts written but NOT submitted"
    echo "📂 Output dir      : $OUT_DIR"
    echo "📋 Run config      : $CONFIG_FILE"
    echo "📜 Run command     : $RUN_CMD_FILE"
    echo "----------------------------------------------------------"
    echo "📊 Input FASTQs    : $NUM_SAMPLES samples, ~${TOTAL_FASTQ_MB} MB total"
    echo "⏱️  Est. walltime   : ~${EST_WALLTIME_MIN} min (rough estimate)"
    echo "💾 Est. peak disk  : ~${EST_PEAK_DISK_GB} GB on $SCRATCH_BASE"
    echo "=========================================================="

    # ---------------------------------------------------------
    # JOB 0: Indexação (sempre executa)
    # ---------------------------------------------------------
    local INDEX_SCRIPT="${LOG_DIR}/00_index_ref.sbatch"
    local TARGET_INDEX
    if [ -n "$CONTROL_REF" ]; then
        TARGET_INDEX="$OUT_DIR/ref_index/combined_target.fasta"
    else
        TARGET_INDEX="$OUT_DIR/ref_index/target.fasta"
    fi

    cat << 'EOF' > "$INDEX_SCRIPT"
#!/bin/bash
#SBATCH --job-name=rx_index
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G

# Args: $1=REF_MAP $2=CONTROL_REF $3=OUT_DIR
REF_MAP=$1
CONTROL_REF=$2
OUT_DIR=$3

set -euo pipefail

module load __MOD_BWA__
module load __MOD_SAMTOOLS__

cd "$OUT_DIR/ref_index"

if [ -n "$CONTROL_REF" ]; then
    echo "Building competitive reference (target + control)..."
    cat "$REF_MAP" "$CONTROL_REF" > combined_target.fasta
    TARGET="combined_target.fasta"
else
    cp "$REF_MAP" target.fasta
    TARGET="target.fasta"
fi

# Build bwa-mem2 index (only if absent)
if [ ! -s "${TARGET}.bwt.2bit.64" ]; then
    echo "Indexing $TARGET with bwa-mem2..."
    bwa-mem2 index "$TARGET"
fi

# FASTA index for bcftools mpileup
if [ ! -s "${TARGET}.fai" ]; then
    samtools faidx "$TARGET"
fi

echo "Index ready: $TARGET"
EOF
    # Substitute config-block placeholders into the just-written sbatch script
    sed -i \
        -e "s|__MOD_BWA__|$MOD_BWA|g" \
        -e "s|__MOD_SAMTOOLS__|$MOD_SAMTOOLS|g" \
        "$INDEX_SCRIPT"

    # ---------------------------------------------------------
    # JOB 1: Array Processing (per-sample)
    # ---------------------------------------------------------
    local ARRAY_SCRIPT="${LOG_DIR}/01_array_process.sbatch"
    cat << 'EOF' > "$ARRAY_SCRIPT"
#!/bin/bash
#SBATCH --job-name=rx_array
#SBATCH --time=12:00:00

# Positional arguments:
#   $1 INPUT_DIR        $5 OUT_DIR
#   $2 TARGET_INDEX     $6 REF_MAP
#   $3 HOST_EXCLUDE     $7 MIN_DEPTH
#   $4 MAPQ             $8 MIN_QUAL
#                       $9 PLOIDY
#                      $10 RESUME

INPUT_DIR=$1
TARGET_INDEX=$2
HOST_EXCLUDE=$3
MAPQ=$4
OUT_DIR=$5
REF_MAP=$6
MIN_DEPTH=$7
MIN_QUAL=$8
PLOIDY=$9
RESUME=${10}

set -euo pipefail

module load __MOD_FASTQC__
module load __MOD_FASTP__
module load __MOD_BWA__
module load __MOD_SAMTOOLS__
module load __MOD_BCFTOOLS__

R1=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$OUT_DIR/logs/lista_r1.txt")

if [[ "$R1" == *"_R1_"* ]]; then
    R2="${R1/_R1_/_R2_}"
    SAMPLE=$(basename "$R1" | sed -E 's/_S[0-9]+_L[0-9]+_R1_001.fastq.gz//' | sed 's/_R1_001.fastq.gz//')
elif [[ "$R1" == *"_1.fastq.gz" ]]; then
    R2="${R1/_1.fastq.gz/_2.fastq.gz}"
    SAMPLE=$(basename "$R1" | sed 's/_1.fastq.gz//')
fi

# ----- GRACEFUL FASTQ VALIDATION -----
# Verify R1/R2 exist, are non-empty, are valid gzip streams, AND contain
# decompressible data. A 20-byte file can be a structurally valid but empty
# gzip stream (header + empty body + footer) -- gzip -t passes on those,
# so we additionally check that at least one byte decompresses.
# If anything is wrong, log to OUT_DIR/logs/failed_${SAMPLE}.tsv and exit 0
# so the SLURM afterok dependency chain isn't broken.
FAIL_REASON=""
if [ ! -s "$R1" ]; then
    FAIL_REASON="R1 missing or empty: $R1"
elif [ ! -s "$R2" ]; then
    FAIL_REASON="R2 missing or empty: $R2"
elif ! gzip -t "$R1" 2>/dev/null; then
    FAIL_REASON="R1 is not a valid gzip stream (corrupted or truncated): $R1"
elif ! gzip -t "$R2" 2>/dev/null; then
    FAIL_REASON="R2 is not a valid gzip stream (corrupted or truncated): $R2"
elif [ -z "$(zcat "$R1" 2>/dev/null | head -c 1)" ]; then
    FAIL_REASON="R1 is a valid gzip but contains no data: $R1"
elif [ -z "$(zcat "$R2" 2>/dev/null | head -c 1)" ]; then
    FAIL_REASON="R2 is a valid gzip but contains no data: $R2"
fi

if [ -n "$FAIL_REASON" ]; then
    echo "WARNING: sample $SAMPLE will be skipped — $FAIL_REASON"
    printf "%s\t%s\n" "$SAMPLE" "$FAIL_REASON" > "$OUT_DIR/logs/failed_${SAMPLE}.tsv"
    exit 0
fi

# ----- RESUME MODE CHECK -----
FINAL_BAM="$OUT_DIR/05_mapping_target/${SAMPLE}_target_mapped_sorted.bam"
COUNTS_FILE="$OUT_DIR/05_mapping_target/${SAMPLE}.counts.tsv"
if [ "$RESUME" -eq 1 ] && [ -s "$FINAL_BAM" ] && [ -s "${FINAL_BAM}.bai" ] && [ -s "$COUNTS_FILE" ]; then
    if samtools quickcheck "$FINAL_BAM" 2>/dev/null; then
        echo "Sample $SAMPLE already processed with valid BAM — skipping (resume mode)."
        exit 0
    else
        echo "WARNING: existing BAM for $SAMPLE is corrupted — reprocessing."
    fi
fi

echo "Starting sample: $SAMPLE"
TASK_SCRATCH="__SCRATCH_BASE__/rx_array_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$TASK_SCRATCH"
cd "$TASK_SCRATCH"

# ----- TRIMMING -----
fastp -w "$SLURM_CPUS_PER_TASK" \
      -i "$R1" -I "$R2" \
      -o "${SAMPLE}_R1_trim.fq.gz" -O "${SAMPLE}_R2_trim.fq.gz" \
      -j "${SAMPLE}_fastp.json" \
      -h "${SAMPLE}_fastp.html" \
      2> fastp.log

# ----- QC POST-TRIM -----
fastqc -t "$SLURM_CPUS_PER_TASK" -q "${SAMPLE}_R1_trim.fq.gz" "${SAMPLE}_R2_trim.fq.gz" 2> fastqc.log

# ----- HOST DEPLETION -----
if [ -n "$HOST_EXCLUDE" ]; then
    bwa-mem2 mem -t "$SLURM_CPUS_PER_TASK" "$HOST_EXCLUDE" \
        "${SAMPLE}_R1_trim.fq.gz" "${SAMPLE}_R2_trim.fq.gz" 2> bwa_host.log | \
        samtools view -@ 4 -b -f 12 - > unmapped.bam
    samtools fastq -@ 4 -1 "${SAMPLE}_R1_clean.fq.gz" -2 "${SAMPLE}_R2_clean.fq.gz" \
        -0 /dev/null -s /dev/null -n unmapped.bam 2> /dev/null
else
    mv "${SAMPLE}_R1_trim.fq.gz" "${SAMPLE}_R1_clean.fq.gz"
    mv "${SAMPLE}_R2_trim.fq.gz" "${SAMPLE}_R2_clean.fq.gz"
fi

# ----- TARGET CONTIG WHITELIST (purifies competitive mapping) -----
grep "^>" "$REF_MAP" | sed 's/>//' | awk '{print $1}' > target_contigs.txt

# ----- TARGET MAPPING -----
bwa-mem2 mem -t "$SLURM_CPUS_PER_TASK" "$TARGET_INDEX" \
    "${SAMPLE}_R1_clean.fq.gz" "${SAMPLE}_R2_clean.fq.gz" 2> bwa_target.log | \
    samtools view -@ 4 -h -q "$MAPQ" - | \
    awk 'NR==FNR{a[$1]; next} /^@/{print; next} $3 in a' target_contigs.txt - | \
    samtools view -@ 4 -b - | \
    samtools sort -@ 4 -o "${SAMPLE}_target_mapped_sorted.bam" -

samtools index "${SAMPLE}_target_mapped_sorted.bam"

# ----- READ COUNTS -----
# Total mapped reads (primary, mapped), excludes unmapped + secondary
N_TARGET=$(samtools view -c -F 260 "${SAMPLE}_target_mapped_sorted.bam")
# Properly paired reads only (primary, mapped, proper pair)
N_PP=$(samtools view -c -f 2 -F 256 "${SAMPLE}_target_mapped_sorted.bam")

# ----- COVERAGE STATS (properly paired only, aggregated across all contigs) -----
# samtools coverage columns: 1=rname 2=startpos 3=endpos 4=numreads 5=covbases 6=coverage% 7=meandepth 8=meanbaseq 9=meanmapq
# Length = endpos - startpos + 1; weight MAPQ by numreads, weight depth by length
COV_STATS=$(samtools view -f 2 -F 256 -u "${SAMPLE}_target_mapped_sorted.bam" | \
            samtools coverage - | grep -v "^#rname" | \
            awk 'BEGIN{OFS="\t"; cb=0; ls=0; ds=0; rs=0; mq=0}
                 { len=$3-$2+1; cb+=$5; ls+=len; ds+=$7*len; rs+=$4; mq+=$9*$4 }
                 END{
                   eff_depth = (cb>0) ? (ds/cb) : 0
                   mean_mapq = (rs>0) ? (mq/rs) : 0
                   printf "%d\t%d\t%.2f\t%.1f", cb, ls, eff_depth, mean_mapq
                 }')

COV_BASES=$(echo "$COV_STATS" | cut -f1)
GENOME_LEN=$(echo "$COV_STATS" | cut -f2)
EFF_DEPTH=$(echo "$COV_STATS" | cut -f3)
MEAN_MAPQ=$(echo "$COV_STATS" | cut -f4)
[ -z "$COV_BASES" ] && COV_BASES=0
[ -z "$EFF_DEPTH" ] && EFF_DEPTH="0.00"
[ -z "$MEAN_MAPQ" ] && MEAN_MAPQ="0.0"

# ----- READ COUNTS FROM FASTP JSON (no zcat) -----
# fastp's JSON has predictable formatting: each numeric leaf appears on its own
# line as e.g. `        "total_reads": 12345,`. A single awk pattern reliably
# extracts the value of "total_reads" inside the section we just entered.
# This avoids dependence on python3 being available on every compute node,
# which previously caused these fields to silently fall through to 0.
parse_fastp_count() {
    local json="$1"; local section="$2"
    awk -v sect="\"$section\"" '
        $0 ~ sect { in_sect=1; next }
        in_sect && /"total_reads"/ {
            # Line looks like:  "total_reads": 12345,
            gsub(/[",]/, "", $0)
            for (i=1; i<=NF; i++) if ($i == "total_reads:") { print $(i+1); exit }
            # Fallback parse: split on colon
            n = split($0, a, ":")
            gsub(/[[:space:]]/, "", a[n])
            print a[n]
            exit
        }
    ' "$json" 2>/dev/null
}
RAW_READS=$(parse_fastp_count "${SAMPLE}_fastp.json" "before_filtering")
TRIMMED_READS=$(parse_fastp_count "${SAMPLE}_fastp.json" "after_filtering")
[ -z "$RAW_READS" ]     && RAW_READS=0
[ -z "$TRIMMED_READS" ] && TRIMMED_READS=0

# Non-host reads: read pairs surviving host depletion (R1 lines / 4 * 2)
if [ -n "$HOST_EXCLUDE" ]; then
    NON_HOST_R1=$(zcat "${SAMPLE}_R1_clean.fq.gz" | wc -l | awk '{print int($1/4)}')
    NON_HOST_READS=$(( NON_HOST_R1 * 2 ))
else
    NON_HOST_READS=$TRIMMED_READS
fi

# ----- VARIANT CALLING (properly paired only, per user request) -----
# Filter BAM to properly paired and call variants on it
samtools view -f 2 -F 256 -b "${SAMPLE}_target_mapped_sorted.bam" > "${SAMPLE}_pp.bam"
samtools index "${SAMPLE}_pp.bam"

bcftools mpileup -f "$TARGET_INDEX" -d 8000 -q "$MAPQ" -Q 20 "${SAMPLE}_pp.bam" 2> mpileup.log | \
    bcftools call --consensus-caller --ploidy "$PLOIDY" -v 2> bcftools_call.log | \
    bcftools filter -e "QUAL<${MIN_QUAL} || DP<${MIN_DEPTH}" -Oz -o "${SAMPLE}.vcf.gz" 2> bcftools_filter.log

bcftools index --tbi "${SAMPLE}.vcf.gz"
bcftools stats "${SAMPLE}.vcf.gz" > "${SAMPLE}.bcftools_stats.txt"

# Cleanup the properly-paired intermediate BAM (not a deliverable)
rm -f "${SAMPLE}_pp.bam" "${SAMPLE}_pp.bam.bai"

# Count SNPs and Indels from VCF.
# Note: `bcftools view ... | grep -vc "^#" || echo 0` is buggy — when there are
# zero matching lines, grep returns exit code 1, triggering `|| echo 0` to
# APPEND a second "0\n", producing a multi-line value that corrupts the TSV row.
# Using `bcftools view -H` (no header) + wc -l is robust: wc always exits 0
# and always emits exactly one number, even for zero-record VCFs.
N_SNPS=$(bcftools view -H -v snps "${SAMPLE}.vcf.gz" 2>/dev/null | wc -l)
N_INDELS=$(bcftools view -H -v indels "${SAMPLE}.vcf.gz" 2>/dev/null | wc -l)
# Defensive trim of any trailing whitespace
N_SNPS=$(echo "$N_SNPS" | tr -d '[:space:]')
N_INDELS=$(echo "$N_INDELS" | tr -d '[:space:]')
[ -z "$N_SNPS" ]   && N_SNPS=0
[ -z "$N_INDELS" ] && N_INDELS=0

# % properly paired (relative to non-host reads, per user spec)
PCT_PP=$(awk -v p="$N_PP" -v t="$NON_HOST_READS" \
    'BEGIN{ if(t>0) printf "%.4f", (p/t)*100; else print "0.0000" }')

# Spread_Index = Covered_bases / Properly_paired_target_reads
# Average unique reference bases contributed per properly-paired read.
# Maximum theoretical value is the read length; near-maximum means reads
# are spread genome-wide. Values much smaller than read length mean reads
# are stacking on a small fraction of the genome (suspicious for low-PP%
# samples — likely cross-mapping artifacts rather than real positives).
SPREAD_INDEX=$(awk -v cb="$COV_BASES" -v pp="$N_PP" \
    'BEGIN{ if(pp>0) printf "%.1f", cb/pp; else print "0.0" }')

# ----- PER-SAMPLE COUNTS TABLE -----
# Columns (17):
#   Sample, Input_reads, Trimmed_reads, Not_host_reads, Target_reads,
#   Mean_MAPQ, Properly_paired_target_reads, Pct_properly_paired_target_reads,
#   Covered_bases, Effective_depth, Spread_Index, SNPs, Indels
#   (CDS, rRNA, tRNA, other are added later by the merge job)
{
  printf "Sample\tInput_reads\tTrimmed_reads\tNot_host_reads\tTarget_reads\t"
  printf "Mean_MAPQ\tProperly_paired_target_reads\tPct_properly_paired_target_reads\t"
  printf "Covered_bases\tEffective_depth\tSpread_Index\tSNPs\tIndels\n"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$SAMPLE" "$RAW_READS" "$TRIMMED_READS" "$NON_HOST_READS" \
    "$N_TARGET" "$MEAN_MAPQ" "$N_PP" "$PCT_PP" \
    "$COV_BASES" "$EFF_DEPTH" "$SPREAD_INDEX" "$N_SNPS" "$N_INDELS"
} > "${SAMPLE}.counts.tsv"

# ----- COPY DELIVERABLES TO OUT_DIR -----
cp -a "${SAMPLE}_fastp.json"            "$OUT_DIR/02_trimmed/"
cp -a "${SAMPLE}_fastp.html"            "$OUT_DIR/02_trimmed/" 2>/dev/null || true
cp -a *_fastqc.zip                      "$OUT_DIR/03_qc_post/" 2>/dev/null
cp -a "${SAMPLE}_R1_clean.fq.gz"        "$OUT_DIR/04_host_depletion/"
cp -a "${SAMPLE}_R2_clean.fq.gz"        "$OUT_DIR/04_host_depletion/"
cp -a "${SAMPLE}_target_mapped_sorted.bam"     "$OUT_DIR/05_mapping_target/"
cp -a "${SAMPLE}_target_mapped_sorted.bam.bai" "$OUT_DIR/05_mapping_target/"
cp -a "${SAMPLE}.counts.tsv"            "$OUT_DIR/05_mapping_target/"
cp -a "${SAMPLE}.vcf.gz"                "$OUT_DIR/06_variants/"
cp -a "${SAMPLE}.vcf.gz.tbi"            "$OUT_DIR/06_variants/"
cp -a "${SAMPLE}.bcftools_stats.txt"    "$OUT_DIR/06_variants/"

cd /
rm -rf "$TASK_SCRATCH"
echo "Sample $SAMPLE finished."
EOF
    # Substitute config-block placeholders into the array sbatch script
    sed -i \
        -e "s|__MOD_FASTP__|$MOD_FASTP|g" \
        -e "s|__MOD_FASTQC__|$MOD_FASTQC|g" \
        -e "s|__MOD_BWA__|$MOD_BWA|g" \
        -e "s|__MOD_SAMTOOLS__|$MOD_SAMTOOLS|g" \
        -e "s|__MOD_BCFTOOLS__|$MOD_BCFTOOLS|g" \
        -e "s|__SCRATCH_BASE__|$SCRATCH_BASE|g" \
        "$ARRAY_SCRIPT"

    # ---------------------------------------------------------
    # JOB 2: Consolidation (Merge)
    # ---------------------------------------------------------
    local MERGE_SCRIPT="${LOG_DIR}/02_merge_tables.sbatch"
    cat << 'EOF' > "$MERGE_SCRIPT"
#!/bin/bash
#SBATCH --job-name=rx_merge
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G

# Args: $1=REF_MAP $2=GFF_FILE $3=OUT_DIR $4=WINDOW_SIZE
REF_MAP=$1
GFF_FILE=$2
OUT_DIR=$3
WINDOW_SIZE=$4

set -euo pipefail

module load __MOD_SAMTOOLS__
module load __MOD_BEDTOOLS__
module load __MOD_MULTIQC__

# ----- MULTIQC -----
# Note: MultiQC 1.30 has a known bug with bcftools_stats files describing
# VCFs that contain zero variants — common in low-prevalence pathogen
# detection — which raises "No datasets to plot" and aborts. We exclude
# the bcftools module (variant counts are already in sample_metrics.tsv)
# and additionally wrap in `|| true` so a MultiQC failure can never kill
# the pipeline at the consolidation step.
multiqc --exclude bcftools \
    "$OUT_DIR/01_qc_pre/" "$OUT_DIR/02_trimmed/" "$OUT_DIR/03_qc_post/" \
    -o "$OUT_DIR/07_multiqc_report/" -q || true

# ----- CONSOLIDATE FAILED SAMPLES REPORT -----
# Each failed array task wrote OUT_DIR/logs/failed_${SAMPLE}.tsv with: SAMPLE<TAB>reason
FAILED_REPORT="$OUT_DIR/final_reports/failed_samples.tsv"
mapfile -t FAILED_FILES < <(ls "$OUT_DIR/logs"/failed_*.tsv 2>/dev/null)
if [ ${#FAILED_FILES[@]} -gt 0 ]; then
    {
        printf "Sample\tReason\n"
        cat "${FAILED_FILES[@]}"
    } > "$FAILED_REPORT"
    echo "WARNING: ${#FAILED_FILES[@]} sample(s) skipped — see $FAILED_REPORT"
fi

# ----- DEDICATED SCRATCH FOR JOB 2 INTERMEDIATES -----
MERGE_SCRATCH="__SCRATCH_BASE__/rx_merge_${SLURM_JOB_ID}"
mkdir -p "$MERGE_SCRATCH"
cd "$MERGE_SCRATCH"

# ----- COLLECT PER-SAMPLE COUNTS -----
mapfile -t COUNTS_FILES < <(ls "$OUT_DIR/05_mapping_target/"*.counts.tsv 2>/dev/null | sort)
if [ ${#COUNTS_FILES[@]} -eq 0 ]; then
    echo "WARNING: no samples finished successfully. See $FAILED_REPORT"
    exit 0   # exit 0: pipeline ran correctly, data was just unusable
fi

# Build base table from per-sample counts (header from first file, body from all)
head -n 1 "${COUNTS_FILES[0]}" > base_counts.tsv
for f in "${COUNTS_FILES[@]}"; do
    tail -n +2 "$f" >> base_counts.tsv
done

# Extract sample list in same order as base_counts.tsv (excluding header)
mapfile -t PROCESSED_SAMPLES < <(tail -n +2 base_counts.tsv | cut -f1)

# ----- BUILD REFERENCE GENOME FILE (correct multi-contig handling) -----
# Use samtools view -H from first BAM to get accurate contig sizes — no hardcoded values
FIRST_BAM="$OUT_DIR/05_mapping_target/${PROCESSED_SAMPLES[0]}_target_mapped_sorted.bam"
samtools view -H "$FIRST_BAM" | awk -F'\t' '/^@SQ/{
    name=""; len=""
    for(i=2;i<=NF;i++){
        if($i ~ /^SN:/){ name=substr($i,4) }
        else if($i ~ /^LN:/){ len=substr($i,4) }
    }
    if(name!="" && len!="") print name"\t"len
}' > ref_genome.txt

# Keep only contigs that are in the target reference (not control)
grep "^>" "$REF_MAP" | sed 's/>//' | awk '{print $1}' > target_contigs.txt
awk 'NR==FNR{a[$1]; next} $1 in a' target_contigs.txt ref_genome.txt > ref_target_only.txt

# ----- BUILD WINDOWS + ANNOTATE -----
bedtools makewindows -g ref_target_only.txt -w "$WINDOW_SIZE" > windows.bed
sort -k1,1 -k2,2n windows.bed > windows_sorted.bed

# Filter GFF to features of interest, sort
awk '$3=="CDS" || $3=="rRNA" || $3=="tRNA"' "$GFF_FILE" | sort -k1,1 -k4,4n > gff_filtered.gff3

# Map features onto windows (collapse multiple overlaps)
bedtools map -a windows_sorted.bed -b gff_filtered.gff3 -c 3,9 -o collapse,collapse > windows_mapped.txt

# Parse: assign feature type and name to each window
awk -F'\t' -v OFS='\t' '{
    if ($4 == ".") { feat="other"; nome="NA" }
    else {
        split($4, f, ","); feat=f[1]
        if (match($5, /Name=[^;,]+/)) { nome=substr($5, RSTART+5, RLENGTH-5) }
        else if (match($5, /locus_tag=[^;,]+/)) { nome=substr($5, RSTART+10, RLENGTH-10) }
        else { nome="NA" }
    }
    print $1, $2, $3, feat, nome
}' windows_mapped.txt > windows_annotated.bed

# ----- PER-SAMPLE COVERAGE PER WINDOW (properly paired only, midpoints) -----
TEMP_FILES=""
for SAMPLE in "${PROCESSED_SAMPLES[@]}"; do
    bam="$OUT_DIR/05_mapping_target/${SAMPLE}_target_mapped_sorted.bam"
    # Filter to properly paired, convert to BED, take read pair midpoint
    samtools view -f 2 -F 256 -b "$bam" 2>/dev/null | \
        bedtools bamtobed -i - | \
        awk -F'\t' -v OFS='\t' '{mid=int(($2+$3)/2); print $1, mid, mid+1}' | \
        bedtools coverage -a windows_annotated.bed -b - -counts | \
        awk '{print $NF}' > "temp_${SAMPLE}.txt"
    TEMP_FILES="$TEMP_FILES temp_${SAMPLE}.txt"
done

# Assemble full window x sample matrix (windows in rows, samples in columns)
paste windows_annotated.bed $TEMP_FILES > windows_full_matrix.tsv

# ----- AGGREGATE COUNTS BY FEATURE TYPE PER SAMPLE -----
# For each sample, sum counts across all windows of each feature type
# Output: feature_aggregates.tsv with columns: Sample | CDS | rRNA | tRNA | other
awk -F'\t' -v OFS='\t' -v SAMPLES_LIST="$(IFS=,; echo "${PROCESSED_SAMPLES[*]}")" '
BEGIN {
    n_samples = split(SAMPLES_LIST, sample_arr, ",")
    n_feats = split("CDS,rRNA,tRNA,other", feat_arr, ",")
}
{
    feat = $4
    for (i=1; i<=n_samples; i++) {
        col = 5 + i  # columns 6..(5+n_samples) hold sample counts
        matrix[sample_arr[i], feat] += $col
    }
}
END {
    printf "Sample"
    for (f=1; f<=n_feats; f++) printf "\t%s", feat_arr[f]
    printf "\n"
    for (i=1; i<=n_samples; i++) {
        printf "%s", sample_arr[i]
        for (f=1; f<=n_feats; f++) {
            val = matrix[sample_arr[i], feat_arr[f]] + 0
            printf "\t%s", val
        }
        printf "\n"
    }
}' windows_full_matrix.tsv > feature_aggregates.tsv

# ----- JOIN BASE COUNTS + FEATURE AGGREGATES -----
# Both files keyed on column 1 (Sample). Strip Sample column from features file before join.
# IMPORTANT: header rows are stripped BEFORE sorting. Otherwise `sort -k1,1`
# orders the "Sample" header line alphabetically along with the data,
# and a subsequent `tail -n +2` drops the wrong line (whichever sample sorted
# first), causing the header to leak into the join body and appear as a
# duplicate row at the end of the final table.

# Preserve headers separately (BEFORE any sorting)
head -n 1 base_counts.tsv > base_header.tsv
head -n 1 feature_aggregates.tsv | cut -f2- > feat_header.tsv  # drop Sample column
paste base_header.tsv feat_header.tsv > final_header.tsv

# Sort BODIES only (no header), keyed on column 1
tail -n +2 base_counts.tsv        | LC_ALL=C sort -k1,1 > base_body_sorted.tsv
tail -n +2 feature_aggregates.tsv | LC_ALL=C sort -k1,1 > feat_body_sorted.tsv

# Join the two bodies
LC_ALL=C join -t $'\t' -1 1 -2 1 base_body_sorted.tsv feat_body_sorted.tsv > joined_body.tsv

cat final_header.tsv joined_body.tsv > sample_metrics.tsv

# ----- COPY FINAL DELIVERABLES TO HD -----
cp sample_metrics.tsv                    "$OUT_DIR/final_reports/"
cp "$OUT_DIR/07_multiqc_report/multiqc_report.html" "$OUT_DIR/final_reports/" 2>/dev/null || true

# ----- BUILD HUMAN-READABLE SUMMARY -----
SUMMARY="$OUT_DIR/final_reports/SUMMARY.txt"
N_SUCCESS=${#PROCESSED_SAMPLES[@]}
N_FAILED=0
if [ -s "$FAILED_REPORT" ]; then
    N_FAILED=$(( $(wc -l < "$FAILED_REPORT") - 1 ))   # subtract header
    [ $N_FAILED -lt 0 ] && N_FAILED=0
fi
{
    echo "RIEUX SHORT READS MAPPING — Run summary"
    echo "Generated: $(date -Iseconds)"
    echo
    echo "Samples succeeded : $N_SUCCESS"
    echo "Samples skipped   : $N_FAILED   (see failed_samples.tsv for reasons)"
    echo
    echo "KEY OUTPUTS"
    echo "  sample_metrics.tsv         Main consolidated metrics table (one row per sample)."
    echo "                              Contains read counts at each pipeline stage, mapping"
    echo "                              quality, coverage statistics, Spread_Index, variant"
    echo "                              counts, and read counts per feature type (CDS / rRNA /"
    echo "                              tRNA / other) aggregated across coverage windows."
    echo "                              See MANUAL section 8 for column-by-column meaning."
    echo "  multiqc_report.html        Aggregated QC report. Open in a web browser."
    echo "  failed_samples.tsv         Samples whose FASTQs were invalid (only if any)."
    echo "  run_config.json            Machine-readable record of all parameters used."
    echo "  run_command.sh             Exact command that launched this run (executable)."
    echo
    echo "PER-SAMPLE FILES"
    echo "  05_mapping_target/*.bam              Target-purified sorted BAM (+ .bai index)"
    echo "  06_variants/*.vcf.gz                 Variant calls (+ .tbi index)"
    echo "  06_variants/*.bcftools_stats.txt     Variant calling QC stats"
    echo "  02_trimmed/*.fastp.json              Trimming QC report"
    echo "  02_trimmed/*.fastp.html              Trimming QC report (human-readable)"
    echo "  04_host_depletion/*_R[12]_clean.fq.gz Post-trim, post-host-depletion FASTQs"
    echo
    echo "NEXT STEPS"
    echo "  1. Open multiqc_report.html in a web browser to inspect QC."
    echo "  2. Open sample_metrics.tsv in Excel/R/Python for downstream analysis."
    echo "  3. To re-run this exact configuration:  bash run_command.sh"
    echo "  4. For variant inspection, load *.vcf.gz files in IGV alongside the BAMs."
} > "$SUMMARY"

# ----- CLEANUP SCRATCH -----
cd /
rm -rf "$MERGE_SCRATCH"

echo "PIPELINE FINISHED SUCCESSFULLY"
echo "Consolidated table : $OUT_DIR/final_reports/sample_metrics.tsv"
echo "Run summary        : $SUMMARY"
EOF
    # Substitute config-block placeholders into the merge sbatch script
    sed -i \
        -e "s|__MOD_SAMTOOLS__|$MOD_SAMTOOLS|g" \
        -e "s|__MOD_BEDTOOLS__|$MOD_BEDTOOLS|g" \
        -e "s|__MOD_MULTIQC__|$MOD_MULTIQC|g" \
        -e "s|__SCRATCH_BASE__|$SCRATCH_BASE|g" \
        "$MERGE_SCRIPT"

    # ---------------------------------------------------------
    # Orchestration & SLURM submission
    # ---------------------------------------------------------
    cd "$OUT_DIR"

    # Dry-run: skip submission. The SBATCH scripts and output tree are
    # already on disk for the user to inspect.
    if [ "$DRY_RUN" -eq 1 ]; then
        echo ""
        echo "🧪 DRY RUN — No jobs submitted to SLURM."
        echo "   Inspect the generated SBATCH scripts at:"
        echo "     $INDEX_SCRIPT"
        echo "     $ARRAY_SCRIPT"
        echo "     $MERGE_SCRIPT"
        echo "   To launch for real, re-run without the -n flag."
        return 0
    fi

    echo -e "\n⏳ Submitting jobs to SLURM..."

    # Build common sbatch CLI options (absolute paths for logs, optional email)
    local SBATCH_COMMON=( --output="${LOG_DIR}/%x_%j.out" --error="${LOG_DIR}/%x_%j.err" )
    if [ -n "$EMAIL" ]; then
        SBATCH_COMMON+=( --mail-type=FAIL,END --mail-user="$EMAIL" )
    fi

    # JOB 0: Index
    local INDEX_ID
    INDEX_ID=$(sbatch --parsable "${SBATCH_COMMON[@]}" "$INDEX_SCRIPT" "$REF_MAP" "$CONTROL_REF" "$OUT_DIR")
    echo "   [ID: $INDEX_ID] 1. Indexing job submitted."

    # JOB 1: Array
    local ARRAY_ID
    ARRAY_ID=$(sbatch --parsable --dependency=afterok:$INDEX_ID \
        --array=1-${NUM_SAMPLES}%${MAX_CONCURRENT_ARRAY} \
        --partition="$PARTITION" --cpus-per-task="$THREADS" --mem="$MEM" \
        --output="${LOG_DIR}/array_%A_%a.out" --error="${LOG_DIR}/array_%A_%a.err" \
        $([ -n "$EMAIL" ] && echo "--mail-type=FAIL --mail-user=$EMAIL") \
        "$ARRAY_SCRIPT" \
        "$INPUT_DIR" "$TARGET_INDEX" "$HOST_EXCLUDE" "$MAPQ" "$OUT_DIR" "$REF_MAP" \
        "$MIN_DEPTH" "$MIN_QUAL" "$PLOIDY" "$RESUME")
    echo "   [ID: $ARRAY_ID] 2. Mapping array submitted ($NUM_SAMPLES tasks, max $MAX_CONCURRENT_ARRAY concurrent)."

    # JOB 2: Merge
    local MERGE_ID
    MERGE_ID=$(sbatch --parsable --dependency=afterok:$ARRAY_ID "${SBATCH_COMMON[@]}" \
        "$MERGE_SCRIPT" "$REF_MAP" "$GFF_FILE" "$OUT_DIR" "$WINDOW_SIZE")
    echo "   [ID: $MERGE_ID] 3. Consolidation job queued."

    echo -e "\n✅ Job chain submitted!"
    echo "   Monitor with    : squeue -u \$USER"
    echo "   Run config      : $CONFIG_FILE"
    echo "   Run command     : $RUN_CMD_FILE"
    echo "   Final summary   : $OUT_DIR/final_reports/SUMMARY.txt   (created when the merge job finishes)"
    echo "   Note: samples with corrupted or empty FASTQ files are automatically"
    echo "         skipped and listed in:"
    echo "           $OUT_DIR/final_reports/failed_samples.tsv"
}

# ---------------------------------------------------------------------
# Dispatcher: run the function when this file is executed directly,
# or just define it when this file is sourced (source/. <file>)
# ---------------------------------------------------------------------
if [ "${BASH_SOURCE[0]}" = "${0}" ]; then
    rieux_short_reads_mapping "$@"
fi

