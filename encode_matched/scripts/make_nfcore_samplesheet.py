import os
import pandas as pd

meta = pd.read_csv("hpap_sample_metadata.tsv", sep="\t")
meta = meta[(meta.n_files_on_disk > 0) & (meta.Age >= 18)]

# where is every fastq on the server
fastqs = {}
for root, dirs, files in os.walk("data/rna/hpapdata"):
    for f in files:
        if f.endswith(".fastq.gz"):
            fastqs[f] = os.path.join(root, f)

# one line per fastq, same sample name for all lanes of a sample
os.makedirs("stageA/fastq", exist_ok=True)
rows = []
for _, s in meta.iterrows():
    for f in s.SequenceRawDataFiles.split(";"):
        link = os.path.abspath(f"stageA/fastq/{f}")
        if not os.path.islink(link):
            os.symlink(os.path.abspath(fastqs[f]), link)
        rows.append([s.SampleID, link, "", "auto"])

sheet = pd.DataFrame(rows, columns=["sample", "fastq_1", "fastq_2", "strandedness"])
sheet.to_csv("stageA/samplesheet_hpap.csv", index=False)

print(sheet["sample"].nunique(), "samples,", len(sheet), "fastq files")
print(meta.ReagentKit.value_counts())
