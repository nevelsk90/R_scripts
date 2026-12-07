#!/usr/bin/env bash
# Bulk RNA-seq: STAR mapping + gene counts with the current lab settings (mapping/mapping.conf).
#
# Usage:
#   bash mapping/star_bulk_rnaseq.sh samples.tsv <species|index_dir> output_dir [threads] [count_column]
#     species       a key of mapping.conf (mouse, human, pig, cow, sheep, buffalo), or a STAR index directory
#     threads       default THREADS of mapping.conf
#     count_column  auto (default: strand detected from the data), 2 unstranded, 3 forward, 4 reverse
# Example:
#   bash /cellfile/datapublic/tpadvits/PROJECTS/utility.SCRIPTS/mapping/star_bulk_rnaseq.sh samples.tsv mouse star_out
#
# samples.tsv (tab-separated, with header; r2 = NA or . for single-end):
#   sample	r1	r2
#   sample1	/path/sample1_R1.fastq.gz	/path/sample1_R2.fastq.gz
#
# Output in output_dir:
#   bam/<sample>.bam, logs/<sample>.Log.final.out, star/<sample>_ReadsPerGene.out.tab (all 3 strand columns)
#   counts/<sample>.counts.tsv     gene_id + the chosen column
#   gene_counts.tsv                gene_id x samples (Ensembl IDs; symbols: mapping/read_star_counts.R)
#   strand_check.tsv               forward/reverse counts per sample and the chosen column
#   mapping_provenance.txt         script commit, STAR version, index, genome, GTF, strand, command, date
# Samples whose ReadsPerGene table already exists are not mapped again (rerun = resume).
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# shellcheck source=mapping.conf
source "$HERE/mapping.conf"

SAMPLES=${1:?Provide samples.tsv}
GENOME=${2:?Provide a species key of mapping.conf or a STAR index directory}
OUTDIR=${3:?Provide output directory}
THREADS=${4:-$THREADS}
COUNT_COL=${5:-auto}

if [[ -d "$GENOME" ]]; then
  GENOME_DIR=$GENOME
else
  var="INDEX_${GENOME}"
  GENOME_DIR=${!var:-}
  [[ -n "$GENOME_DIR" ]] || { echo "ERROR: unknown species '$GENOME' (keys: $(grep -o '^INDEX_[a-z]*' "$HERE/mapping.conf" | sed 's/INDEX_//' | tr '\n' ' '))" >&2; exit 1; }
fi
[[ -f "$GENOME_DIR/genomeParameters.txt" ]] || { echo "ERROR: not a STAR index: $GENOME_DIR" >&2; exit 1; }
[[ "$COUNT_COL" =~ ^(auto|2|3|4)$ ]] || { echo "ERROR: count_column must be auto, 2, 3 or 4" >&2; exit 1; }

[[ -x "$STAR_BIN" ]] || { echo "ERROR: STAR not found: $STAR_BIN (mapping.conf)" >&2; exit 1; }
star_ver=$("$STAR_BIN" --version)
[[ "$star_ver" == "$STAR_VERSION" ]] || { echo "ERROR: $STAR_BIN is $star_ver, mapping.conf expects $STAR_VERSION" >&2; exit 1; }

mkdir -p "$OUTDIR"/{bam,counts,logs,star}

# ---- mapping
samples=()
while IFS=$'\t' read -r sample r1 r2 _; do
  [[ -n "$sample" ]] || continue
  samples+=("$sample")
  prefix="$OUTDIR/star/${sample}_"
  if [[ -s "${prefix}ReadsPerGene.out.tab" ]]; then echo "skip ${sample}: already mapped"; continue; fi
  echo "mapping ${sample}"
  [[ -f "$r1" ]] || { echo "ERROR: R1 not found: $r1" >&2; exit 1; }
  reads=("$r1")
  if [[ -n "${r2:-}" && "$r2" != "NA" && "$r2" != "." ]]; then
    [[ -f "$r2" ]] || { echo "ERROR: R2 not found: $r2" >&2; exit 1; }
    reads+=("$r2")
  fi
  read_command=()
  [[ "$r1" == *.gz ]] && read_command=(--readFilesCommand zcat)
  "$STAR_BIN" \
    --runThreadN "$THREADS" \
    --genomeDir "$GENOME_DIR" \
    --readFilesIn "${reads[@]}" \
    "${read_command[@]}" \
    --twopassMode Basic \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMattributes Standard \
    --quantMode GeneCounts \
    --outFileNamePrefix "$prefix" \
    --limitBAMsortRAM "$BAM_SORT_RAM"
  mv "${prefix}Aligned.sortedByCoord.out.bam" "$OUTDIR/bam/${sample}.bam"
  cp "${prefix}Log.final.out" "$OUTDIR/logs/${sample}.Log.final.out"
  rm -rf "${prefix}_STARgenome" "${prefix}_STARpass1" "${prefix}_STARtmp"
done < <(tail -n +2 "$SAMPLES")
[[ ${#samples[@]} -gt 0 ]] || { echo "ERROR: no samples in $SAMPLES" >&2; exit 1; }

# ---- strand: columns 3 (forward) and 4 (reverse) summed over all samples
{
  printf "sample\tunstranded\tforward\treverse\n"
  for s in "${samples[@]}"; do
    awk -v s="$s" '$1 !~ /^N_/ {u += $2; f += $3; r += $4} END {printf "%s\t%d\t%d\t%d\n", s, u, f, r}' \
      "$OUTDIR/star/${s}_ReadsPerGene.out.tab"
  done
} > "$OUTDIR/strand_check.tsv"
read -r fwd rev < <(awk 'NR > 1 {f += $3; r += $4} END {print f, r}' "$OUTDIR/strand_check.tsv")
auto_col=$(awk -v f="$fwd" -v r="$rev" -v m="$STRAND_MIN" 'BEGIN {t = f + r; if (t > 0 && f / t > m) print 3; else if (t > 0 && r / t > m) print 4; else print 2}')
if [[ "$COUNT_COL" == auto ]]; then
  COUNT_COL=$auto_col
elif [[ "$COUNT_COL" != "$auto_col" ]]; then
  echo "WARNING: count_column $COUNT_COL given, but the data suggest $auto_col (strand_check.tsv)" >&2
fi
strand_name=$(case $COUNT_COL in 2) echo unstranded;; 3) echo forward;; 4) echo reverse;; esac)
echo "strand: forward $fwd, reverse $rev -> column $COUNT_COL ($strand_name)"
printf "# chosen\t%s\t%s\n" "$COUNT_COL" "$strand_name" >> "$OUTDIR/strand_check.tsv"

# ---- per-sample counts and the matrix (gene order must agree)
first="$OUTDIR/star/${samples[0]}_ReadsPerGene.out.tab"
for s in "${samples[@]}"; do
  f="$OUTDIR/star/${s}_ReadsPerGene.out.tab"
  cmp -s <(awk '$1 !~ /^N_/ {print $1}' "$first") <(awk '$1 !~ /^N_/ {print $1}' "$f") ||
    { echo "ERROR: gene order of $s differs from ${samples[0]}" >&2; exit 1; }
  awk -v c="$COUNT_COL" '$1 !~ /^N_/ {print $1 "\t" $c}' "$f" > "$OUTDIR/counts/${s}.counts.tsv"
done
files=(); for s in "${samples[@]}"; do files+=("$OUTDIR/counts/${s}.counts.tsv"); done
{
  printf "gene_id"; printf "\t%s" "${samples[@]}"; printf "\n"
  awk -F'\t' 'FNR == 1 {k++} {id[FNR] = $1; v[FNR, k] = $2; if (FNR > n) n = FNR}
    END {for (i = 1; i <= n; i++) {line = id[i]; for (j = 1; j <= k; j++) line = line "\t" v[i, j]; print line}}' "${files[@]}"
} > "$OUTDIR/gene_counts.tsv"

# ---- provenance
repo=$(cd "$HERE/.." && git rev-parse --short HEAD 2>/dev/null || echo unknown)
dirty=$(cd "$HERE/.." && git status --porcelain -- mapping 2>/dev/null | grep -q . && echo " (mapping/ has uncommitted changes)" || true)
{
  echo "date	$(date '+%Y-%m-%d %H:%M')"
  echo "host	$(hostname)"
  echo "script	$HERE/star_bulk_rnaseq.sh"
  echo "R_scripts_commit	${repo}${dirty}"
  echo "star	$STAR_BIN"
  echo "star_version	$star_ver"
  echo "index	$GENOME_DIR"
  grep -E "^(versionGenome|genomeFastaFiles|sjdbGTFfile|sjdbOverhang)" "$GENOME_DIR/genomeParameters.txt"
  echo "star_options	--twopassMode Basic --outSAMtype BAM SortedByCoordinate --outSAMattributes Standard --quantMode GeneCounts"
  echo "strand	column $COUNT_COL ($strand_name); forward $fwd, reverse $rev; rule > $STRAND_MIN"
  echo "samples	${#samples[@]} ($SAMPLES)"
  echo "command	$0 $*"
} > "$OUTDIR/mapping_provenance.txt"

echo "done: $OUTDIR/gene_counts.tsv (${#samples[@]} samples); provenance: $OUTDIR/mapping_provenance.txt"
