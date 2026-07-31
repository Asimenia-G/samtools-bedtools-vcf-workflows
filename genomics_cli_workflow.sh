#!/usr/bin/env bash
set -Eeuo pipefail

# Command-line genomics coursework workflow.
#
# This script collects the main operations from the original assignment into
# reusable subcommands. It demonstrates FASTQ read counting, SAM/BAM handling,
# coverage analysis, target-region manipulation, read extraction, BAM-to-FASTQ
# conversion, and VCF comparison.
#
# Run without arguments to display usage.

THREADS="${THREADS:-4}"

die() {
    echo "ERROR: $*" >&2
    exit 1
}

require_commands() {
    local missing=0
    for command_name in "$@"; do
        if ! command -v "$command_name" >/dev/null 2>&1; then
            echo "Missing required command: $command_name" >&2
            missing=1
        fi
    done
    (( missing == 0 )) || exit 1
}

require_file() {
    [[ -f "$1" ]] || die "File not found: $1"
}

count_lines() {
    local input="$1"
    if [[ "$input" == *.gz ]]; then
        gzip -cd -- "$input" | wc -l
    else
        wc -l < "$input"
    fi
}

count_fastq_reads() {
    local input="$1"
    require_file "$input"

    local lines
    lines=$(count_lines "$input")

    if (( lines % 4 != 0 )); then
        echo "WARNING: line count is not divisible by four; verify FASTQ integrity." >&2
    fi

    printf '%s\t%s\n' "$input" "$(( lines / 4 ))"
}

alignment_summary() {
    require_commands samtools
    local input="$1"
    require_file "$input"

    local total mapped unmapped
    total=$(samtools view -c "$input")
    mapped=$(samtools view -c -F 4 "$input")
    unmapped=$(samtools view -c -f 4 "$input")

    printf 'input\t%s\n' "$input"
    printf 'total_alignment_records\t%s\n' "$total"
    printf 'mapped_records\t%s\n' "$mapped"
    printf 'unmapped_records\t%s\n' "$unmapped"

    if (( total > 0 )); then
        awk -v mapped="$mapped" -v total="$total" \
            'BEGIN {printf "mapped_percentage\t%.2f\n", 100 * mapped / total}'
    fi
}

prepare_bam() {
    require_commands samtools
    local input_sam="$1"
    local output_prefix="$2"
    require_file "$input_sam"

    local unsorted_bam="${output_prefix}.bam"
    local sorted_bam="${output_prefix}.sorted.bam"

    samtools view \
        -@ "$THREADS" \
        -b \
        -o "$unsorted_bam" \
        "$input_sam"

    samtools sort \
        -@ "$THREADS" \
        -o "$sorted_bam" \
        "$unsorted_bam"

    samtools index \
        -@ "$THREADS" \
        "$sorted_bam"

    samtools quickcheck -v "$sorted_bam"

    printf 'unsorted_bam\t%s\n' "$unsorted_bam"
    printf 'sorted_bam\t%s\n' "$sorted_bam"
    printf 'index\t%s.bai\n' "$sorted_bam"
}

coverage_outputs() {
    require_commands bedtools
    local sorted_bam="$1"
    local output_prefix="$2"
    require_file "$sorted_bam"

    local histogram="${output_prefix}.coverage_histogram.tsv"
    local bedgraph="${output_prefix}.coverage.bedgraph"

    # A genome-size file is unnecessary with BAM input because chromosome
    # lengths are read from the BAM header.
    bedtools genomecov \
        -ibam "$sorted_bam" \
        > "$histogram"

    bedtools genomecov \
        -ibam "$sorted_bam" \
        -bg \
        > "$bedgraph"

    printf 'coverage_histogram\t%s\n' "$histogram"
    printf 'bedgraph\t%s\n' "$bedgraph"
}

bam_to_fastq() {
    require_commands samtools
    local input_bam="$1"
    local output_prefix="$2"
    require_file "$input_bam"

    local name_sorted="${output_prefix}.name_sorted.bam"
    local r1="${output_prefix}_R1.fastq.gz"
    local r2="${output_prefix}_R2.fastq.gz"
    local singletons="${output_prefix}_singletons.fastq.gz"

    # Paired reads must be grouped by read name before FASTQ conversion.
    samtools sort \
        -@ "$THREADS" \
        -n \
        -o "$name_sorted" \
        "$input_bam"

    samtools fastq \
        -@ "$THREADS" \
        -n \
        -1 >(gzip -c > "$r1") \
        -2 >(gzip -c > "$r2") \
        -0 /dev/null \
        -s >(gzip -c > "$singletons") \
        "$name_sorted"

    rm -f "$name_sorted"

    printf 'read_1\t%s\n' "$r1"
    printf 'read_2\t%s\n' "$r2"
    printf 'singletons\t%s\n' "$singletons"
}

prepare_target_regions() {
    require_commands bedtools
    local input_bed="$1"
    local genome_file="$2"
    local output_prefix="$3"
    require_file "$input_bed"
    require_file "$genome_file"

    local expanded="${output_prefix}.expanded_100bp.bed"
    local sorted="${output_prefix}.expanded_100bp.sorted.bed"
    local merged="${output_prefix}.expanded_100bp.merged.bed"

    # Extend the right genomic coordinate by 100 bp. This is coordinate-aware,
    # not strand-aware. Add -s if biological downstream extension is required.
    bedtools slop \
        -i "$input_bed" \
        -g "$genome_file" \
        -l 0 \
        -r 100 \
        > "$expanded"

    bedtools sort \
        -i "$expanded" \
        -g "$genome_file" \
        > "$sorted"

    bedtools merge \
        -i "$sorted" \
        > "$merged"

    printf 'expanded_regions\t%s\n' "$expanded"
    printf 'sorted_regions\t%s\n' "$sorted"
    printf 'merged_regions\t%s\n' "$merged"
}

extract_target_reads() {
    require_commands bedtools samtools
    local sorted_bam="$1"
    local target_bed="$2"
    local output_bam="$3"
    require_file "$sorted_bam"
    require_file "$target_bed"

    bedtools intersect \
        -a "$sorted_bam" \
        -b "$target_bed" \
        -ubam \
        > "$output_bam"

    samtools index "$output_bam"

    local count
    count=$(samtools view -c "$output_bam")

    printf 'output_bam\t%s\n' "$output_bam"
    printf 'overlapping_alignment_records\t%s\n' "$count"
}

prepare_vcf() {
    require_commands bcftools
    local input="$1"
    local output="$2"
    require_file "$input"

    bcftools view \
        -Oz \
        -o "$output" \
        "$input"

    bcftools index \
        --tbi \
        --force \
        "$output"
}

compare_vcfs() {
    require_commands bcftools
    local vcf_a="$1"
    local vcf_b="$2"
    local output_dir="$3"
    require_file "$vcf_a"
    require_file "$vcf_b"

    mkdir -p "$output_dir"

    local a_gz="$output_dir/A.vcf.gz"
    local b_gz="$output_dir/B.vcf.gz"

    prepare_vcf "$vcf_a" "$a_gz"
    prepare_vcf "$vcf_b" "$b_gz"

    # bcftools isec replaces the legacy vcf-compare command.
    bcftools isec \
        -p "$output_dir/isec" \
        "$a_gz" "$b_gz"

    bcftools stats \
        "$a_gz" "$b_gz" \
        > "$output_dir/comparison.stats.txt"

    cat > "$output_dir/README.txt" <<'EOF'
The isec directory contains:
  0000.vcf  variants unique to A
  0001.vcf  variants unique to B
  0002.vcf  records from A shared with B
  0003.vcf  records from B shared with A

comparison.stats.txt contains bcftools comparison statistics.

For robust biological comparison, variants should first be normalized against the
same reference genome with `bcftools norm`.
EOF

    printf 'comparison_directory\t%s\n' "$output_dir"
    printf 'statistics\t%s/comparison.stats.txt\n' "$output_dir"
}

usage() {
    cat <<EOF
Usage:
  $0 count-fastq FASTQ [FASTQ ...]
  $0 alignment-summary INPUT.sam_or_bam
  $0 prepare-bam INPUT.sam OUTPUT_PREFIX
  $0 coverage SORTED.bam OUTPUT_PREFIX
  $0 bam-to-fastq INPUT.bam OUTPUT_PREFIX
  $0 prepare-targets REGIONS.bed GENOME_FILE OUTPUT_PREFIX
  $0 extract-targets SORTED.bam MERGED_REGIONS.bed OUTPUT.bam
  $0 compare-vcfs A.vcf B.vcf OUTPUT_DIRECTORY

Examples:
  $0 count-fastq sample_1.fastq sample_2.fastq
  $0 alignment-summary aligned.sam
  $0 prepare-bam aligned.sam sample
  $0 coverage sample.sorted.bam sample
  $0 bam-to-fastq sample.sorted.bam sample
  $0 prepare-targets TargetRegion.bed human_g1k_v37.genome targets
  $0 extract-targets sample.sorted.bam targets.expanded_100bp.merged.bed target_reads.bam
  $0 compare-vcfs A.vcf B.vcf vcf_comparison

Set THREADS to control parallel SAMtools operations:
  THREADS=8 $0 prepare-bam aligned.sam sample
EOF
}

main() {
    local command="${1:-}"

    case "$command" in
        count-fastq)
            shift
            (( $# >= 1 )) || die "Provide at least one FASTQ file."
            local fastq
            for fastq in "$@"; do
                count_fastq_reads "$fastq"
            done
            ;;
        alignment-summary)
            (( $# == 2 )) || die "Usage: $0 alignment-summary INPUT"
            alignment_summary "$2"
            ;;
        prepare-bam)
            (( $# == 3 )) || die "Usage: $0 prepare-bam INPUT.sam OUTPUT_PREFIX"
            prepare_bam "$2" "$3"
            ;;
        coverage)
            (( $# == 3 )) || die "Usage: $0 coverage SORTED.bam OUTPUT_PREFIX"
            coverage_outputs "$2" "$3"
            ;;
        bam-to-fastq)
            (( $# == 3 )) || die "Usage: $0 bam-to-fastq INPUT.bam OUTPUT_PREFIX"
            bam_to_fastq "$2" "$3"
            ;;
        prepare-targets)
            (( $# == 4 )) || die "Usage: $0 prepare-targets REGIONS.bed GENOME_FILE OUTPUT_PREFIX"
            prepare_target_regions "$2" "$3" "$4"
            ;;
        extract-targets)
            (( $# == 4 )) || die "Usage: $0 extract-targets SORTED.bam TARGETS.bed OUTPUT.bam"
            extract_target_reads "$2" "$3" "$4"
            ;;
        compare-vcfs)
            (( $# == 4 )) || die "Usage: $0 compare-vcfs A.vcf B.vcf OUTPUT_DIRECTORY"
            compare_vcfs "$2" "$3" "$4"
            ;;
        *)
            usage
            exit 1
            ;;
    esac
}

main "$@"
