Y=/lvm-storage/yoga_development

# count reads, different read names and repeated names in one fastq
scan_one() {
    sample=$1
    f=$2
    zcat "$f" | awk 'NR%4==1{print $1}' | sort -T $Y/tmp -S 2G | uniq -c |
        awk -v s="$sample" -v f="$(basename "$f")" '
            {reads += $1; names++; if ($1 > 1) twice++}
            END {printf "%s\t%s\t%d\t%d\t%d\t%.2f\n", s, f, reads, names, twice, 100*(reads-names)/reads}'
}
export -f scan_one
export Y

echo -e "sample\tfile\treads\tunique_names\tnames_2plus\tpct_repeated" > stageA/read_name_scan.tsv
tail -n +2 stageA/samplesheet_hpap.csv | cut -d, -f1,2 | tr ',' '\t' |
    xargs -P 4 -L 1 bash -c 'scan_one "$0" "$1"' >> stageA/read_name_scan.tsv

echo "done: $(($(wc -l < stageA/read_name_scan.tsv) - 1)) files scanned"
