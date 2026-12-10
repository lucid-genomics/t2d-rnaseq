#!/usr/bin/env bash
# ENCODE-style stranded bigWigs from an nf-core BAM:
# uniquely mapped reads only (MAPQ 255), one track per strand,
# scaled to reads per million uniquely mapped reads (RPM).
# Usage: encode_style_bigwig.sh <sample.markdup.sorted.bam> <genome.fa.fai> <output_prefix>
# Needs: samtools, bedtools, bedGraphToBigWig (conda env bwtools)
set -euo pipefail
BAM=$1
FAI=$2
OUT=$3

# chromosome sizes for the bigWig
cut -f1,2 "$FAI" | sort -k1,1 > "$OUT.chrom.sizes"

# 1. keep uniquely mapped reads only (drop unmapped, secondary, supplementary)
samtools view -b -q 255 -F 0x904 "$BAM" > "$OUT.unique.bam"
samtools index "$OUT.unique.bam"

# 2. coverage per strand, scaled to reads per million unique reads
N=$(samtools view -c "$OUT.unique.bam")
S=$(python3 -c "print(1e6 / $N)")
for s in + -; do
  bedtools genomecov -ibam "$OUT.unique.bam" -bg -split -strand $s -scale "$S" \
    | sort -k1,1 -k2,2n > "$OUT.cov_$s.bedGraph"
done

# 3. reverse-stranded library: reads on the minus strand come from plus-strand genes
bedGraphToBigWig "$OUT.cov_-.bedGraph" "$OUT.chrom.sizes" "$OUT.plus.bw"
bedGraphToBigWig "$OUT.cov_+.bedGraph" "$OUT.chrom.sizes" "$OUT.minus.bw"