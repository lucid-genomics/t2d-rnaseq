# encode_matched

Additions to nf-core/rnaseq **3.28.0** (unchanged) so that the RNA-seq tracks we build
match the ENCODE tracks Borzoi was trained on.

## What differs from a default nf-core run

1. **Reference = ENCODE's.** GRCh38 no-alt analysis set + ERCC + PhiX, with GENCODE v29
   (primary assembly, UCSC names) + GENCODE v29 tRNAs. This is the same set ENCODE used to build
   its STAR index (ENCFF598IDH).
2. **GENCODE flag.** `--gencode`, because the annotation is GENCODE.
3. **ENCODE-style bigWigs.** nf-core's default bigWigs count all reads (including multimappers)
   with no depth scaling. `scripts/encode_style_bigwig.sh` rebuilds them from nf-core's BAM the
   ENCODE way: uniquely mapped reads only (MAPQ 255), one track per strand, reads per million
   uniquely mapped reads.

Test on ENCODE liver ENCSR135IAL (FASTQ ENCFF734EBF), compared with ENCODE's bigWigs
ENCFF565QRM / ENCFF253OSP (Borzoi tracks 6490/6491):
Pearson 0.996 / 0.998, Spearman 0.988 / 0.987.

## Files

| File | What it does |
|---|---|
| `conf/custom.config` | Server settings: Singularity temp folder, resource limits (24 CPUs, 100 GB, 24 h) |
| `scripts/scan_read_names.sh` | Finds repeated read names in FASTQs (run before the pipeline) |
| `scripts/make_nfcore_samplesheet.py` | Builds the nf-core samplesheet from the HPAP FASTQs |
| `scripts/collect_strandedness.py` | Collects Salmon's strandedness call per sample after a run |
| `scripts/encode_style_bigwig.sh` | ENCODE-style stranded RPM bigWigs from an nf-core BAM |
| `scripts/compare_bigwigs.py` | Compares our bigWigs with ENCODE's (correlations, totals) |

## How to run

```bash
nextflow run lucid-genomics/t2d-rnaseq -r rnaseq-adapted \
  -profile singularity -c encode_matched/conf/custom.config \
  --input samplesheet.csv --outdir results \
  --fasta GRCh38_noalt_ERCC_PhiX.fa --gtf gencode.v29_UCSC_tRNA.gtf --gencode --save_reference

encode_matched/scripts/encode_style_bigwig.sh \
  results/star_salmon/<sample>.markdup.sorted.bam GRCh38_noalt_ERCC_PhiX.fa.fai <sample>
```

Software: Nextflow 26.10.7, Singularity 3.7.0; for the bigWig script samtools 1.25,
bedtools 2.31.1, bedGraphToBigWig (UCSC 502).

## Building the reference

The same five input files ENCODE used for its STAR index (ENCFF598IDH), downloaded from ENCODE
(found by tracing Borzoi's liver bigWig ENCFF565QRM back through its "derived from" links).

```bash
mkdir -p ref/encode_grch38_v29 && cd ref/encode_grch38_v29

# download links of the 5 files from the ENCODE API
python - <<'EOF' > urls.txt
import json, urllib.request
ids = ["GRCh38_no_alt_analysis_set_GCA_000001405.15",
       "gencode.v29.primary_assembly.annotation_UCSC_names", "gencode.v29.tRNAs",
       "ENCFF001RTP", "ENCFF335FFV"]
for i in ids:
    r = urllib.request.Request(f"https://www.encodeproject.org/files/{i}/", headers={"Accept": "application/json"})
    print("https://www.encodeproject.org" + json.load(urllib.request.urlopen(r))["href"])
EOF
wget -q -i urls.txt

# genome + ERCC + PhiX into one FASTA; GENCODE V29 + tRNAs into one GTF
zcat GRCh38_no_alt_analysis_set_GCA_000001405.15*.gz ENCFF001RTP*.gz ENCFF335FFV*.gz > GRCh38_noalt_ERCC_PhiX.fa
zcat gencode.v29.primary_assembly.annotation_UCSC_names*.gz gencode.v29.tRNAs*.gz > gencode.v29_UCSC_tRNA.gtf

# index, needed by encode_style_bigwig.sh for chromosome sizes
samtools faidx GRCh38_noalt_ERCC_PhiX.fa
```

Result: 292 sequences in the FASTA. ENCODE's own STAR index can't be reused because it was
built with STAR 2.5.1b, and nf-core's newer STAR needs its own index format. So nf-core builds
the index from these files (`--save_reference` keeps it).