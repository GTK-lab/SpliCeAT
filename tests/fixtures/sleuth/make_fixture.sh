#!/usr/bin/env bash
# Rebuild the sleuth test fixture in this folder: 11 simulated transcripts
# (10 "Ensembl" with FASTA-header text and version suffixes, 1 MSTRG), six
# samples with mixed-case names (3 control, 3 treated), 30,000 simulated
# read pairs each, quantified with kallisto (5 bootstraps).
#
# Usage (from anywhere, with kallisto and python3 on PATH, e.g. inside the
# pipeline's kallisto env): bash tests/fixtures/sleuth/make_fixture.sh
# Only kallisto/ , tx.fa, the t2g tables and design.tsv are kept; reads and
# the index are deleted afterwards.
set -euo pipefail
unset CDPATH
cd "$(dirname "${BASH_SOURCE[0]}")"
rm -rf kallisto work; mkdir -p work
python3 -I - <<'PY'
import random, gzip
random.seed(1)
def rs(n): return "".join(random.choice("ACGT") for _ in range(n))
comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
def rc(s): return "".join(comp[c] for c in reversed(s))
tx = []
for g in range(1, 6):
    for t in range(1, 3):
        tx.append((f"ENSMUST0000000{g}{t}.{t}|ENSMUSG0000000{g}.1|Gene{g}|cds",
                   f"ENSMUST0000000{g}{t}", f"ENSMUSG0000000{g}", f"Gene{g}", rs(1500)))
tx.append(("MSTRG.1.1", "MSTRG.1.1", "ENSMUSG00000001", "Gene1", rs(1500)))
with open("tx.fa", "w") as f:
    for h, _, _, _, s in tx: f.write(f">{h}\n{s}\n")
with open("t2g_uncollapsed.csv", "w") as f, open("t2g_collapsed.csv", "w") as c:
    f.write('"target_id","ens_gene","ext_gene"\n')
    c.write('"target_id","ens_gene","ext_gene","collapsed_target_id"\n')
    for _, tid, gid, gn, _ in tx:
        f.write(f'"{tid}","{gid}","{gn}"\n')
        col = gid + ".NovelGroup" if tid.startswith("MSTRG") else tid
        c.write(f'"{tid}","{gid}","{gn}","{col}"\n')
samples = [("CTL_a", "control"), ("ctl_b", "control"), ("CTL_c", "control"),
           ("trt_D", "treated"), ("TRT_e", "treated"), ("trt_F", "treated")]
with open("design.tsv", "w") as f:
    f.write("sample_name\tgroup\tfq1\tfq2\tbam_file\n")
    for s, g in samples: f.write(f"{s}\t{g}\tx\tx\tx\n")
for s, g in samples:
    w = [1.0] * len(tx)
    if g == "treated": w[0] = 5.0; w[-1] = 5.0
    with gzip.open(f"work/{s}_1.fq.gz", "wt") as f1, gzip.open(f"work/{s}_2.fq.gz", "wt") as f2:
        for i in range(30000):
            k = random.choices(range(len(tx)), weights=w)[0]; seq = tx[k][4]
            st = random.randint(0, 1500 - 300); frag = seq[st:st + 300]
            f1.write(f"@r{i}/1\n{frag[:100]}\n+\n{'I' * 100}\n")
            f2.write(f"@r{i}/2\n{rc(frag)[:100]}\n+\n{'I' * 100}\n")
PY
kallisto index -i work/idx tx.fa > /dev/null 2>&1
mkdir -p kallisto
for s in CTL_a ctl_b CTL_c trt_D TRT_e trt_F; do
	(cd work > /dev/null && kallisto quant -i idx -o ../kallisto/$s -b 5 ${s}_1.fq.gz ${s}_2.fq.gz > /dev/null 2>&1)
done
rm -rf work
echo "fixture rebuilt: $(ls kallisto | wc -l) samples"
