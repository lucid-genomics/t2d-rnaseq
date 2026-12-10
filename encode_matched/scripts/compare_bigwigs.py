import sys
import numpy as np
import pyBigWig

# our plus and minus track: from the command line, or nf-core's bigWigs by default
plus = sys.argv[1] if len(sys.argv) > 2 else "results/star_salmon/bigwig/ENCSR135IAL_liver.forward.bigWig"
minus = sys.argv[2] if len(sys.argv) > 2 else "results/star_salmon/bigwig/ENCSR135IAL_liver.reverse.bigWig"
ours = {"ours_plus": plus, "ours_minus": minus}
encode = {"plus": "ENCFF565QRM.bigWig", "minus": "ENCFF253OSP.bigWig"}
bw = {k: pyBigWig.open(v) for k, v in {**ours, **encode}.items()}

# 1. ALB (chr4, plus strand): which of our files is the plus strand?
for k, b in bw.items():
    print(k, "ALB mean:", round(b.stats("chr4", 73397000, 73422000, type="mean")[0] or 0, 3))

# 2. mean signal in 1 kb windows on chr1-22 and X
chroms = [f"chr{i}" for i in list(range(1, 23)) + ["X"]]
def windows(b):
    out = []
    for c in chroms:
        n = b.chroms(c) // 1000
        out.append(np.nan_to_num(np.array(b.stats(c, 0, n * 1000, nBins=n, type="mean"), dtype=float)))
    return np.concatenate(out)
v = {k: windows(b) for k, b in bw.items()}

# 3. correlation of log signal, every pair of our file vs ENCODE file
for o in ours:
    for e in encode:
        print(o, "vs", e, "Pearson r (log) =", round(np.corrcoef(np.log1p(v[o]), np.log1p(v[e]))[0, 1], 3))

# 4. overall scale: total signal per file
for k in v:
    print(k, "total signal:", round(v[k].sum()))

# 5. Spearman (rank) correlation for the matching strands
def ranks(x):
    return np.argsort(np.argsort(x))
for o, e in [("ours_plus", "plus"), ("ours_minus", "minus")]:
    print(o, "vs", e, "Spearman r =", round(np.corrcoef(ranks(v[o]), ranks(v[e]))[0, 1], 3))

