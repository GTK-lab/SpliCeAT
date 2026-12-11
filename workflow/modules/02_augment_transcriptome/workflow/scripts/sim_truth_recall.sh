#!/usr/bin/env bash
# Simulation sensitivity for the novelty report (task 01, "Simulation sensitivity").
# Not a pipeline rule: the polyT-AS-Ter truth set is not a pipeline input.
#
# Transcript recall = share of planted truth transcripts with an '=' MSTRG match
# (gffcompare -r <truth GTF>), at the merged and final checkpoints. Also flags truth
# transcripts whose intron chain is already annotated in the unfiltered Ensembl GTF.
#
# Usage: sim_truth_recall.sh <truth novel_transcripts.gtf> <unfiltered reference.gtf>
#                            <stringtie_assembly.gtf> <consensus_novel_transcripts.gtf> <outdir>
# Needs gffcompare and python3 on PATH (envs/novelty_tools.yaml).
set -euo pipefail
# absolute paths before the cd, so relative arguments work (review point 4)
abspath() { python3 -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$1"; }
truth=$(abspath "$1"); ref=$(abspath "$2"); merged=$(abspath "$3"); final=$(abspath "$4"); out=$(abspath "$5")
mkdir -p "$out"; cd "$out"
cp "$truth" truth.gtf; cp "$merged" merged.gtf; cp "$final" final.gtf
gffcompare -K -r truth.gtf -o recall_merged merged.gtf
gffcompare -K -r truth.gtf -o recall_final final.gtf
gffcompare -K -r "$ref" -o truth_vs_ref truth.gtf
gffcompare --version > gffcompare_version.txt 2>&1 || true

python3 - <<'EOF'
import csv, re
from collections import defaultdict

def tmap(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

# truth transcript ids
truth = []
with open("truth.gtf") as fh:
    for line in fh:
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "exon": continue
        m = re.search(r'transcript_id "([^"]+)"', f[8])
        if m and m.group(1) not in truth: truth.append(m.group(1))

def etype(t):
    m = re.search(r"ENS[A-Z]*T\d+(?:\.\d+)?_(.+)$", t)
    return m.group(1) if m else "unknown"

recalled = {}
for cp in ("merged", "final"):
    hits = defaultdict(list)
    for r in tmap(f"recall_{cp}.merged.gtf.tmap" if cp == "merged" else f"recall_{cp}.final.gtf.tmap"):
        if r["class_code"] == "=" and r["qry_id"].startswith("MSTRG"):
            hits[r["ref_id"]].append(r["qry_id"])
    recalled[cp] = hits

annot = {}
for r in tmap("truth_vs_ref.truth.gtf.tmap"):
    annot[r["qry_id"]] = (r["class_code"], r["ref_id"])

with open("truth_recall.tsv", "w") as out:
    out.write("truth_transcript_id\tevent_type\tclass_vs_ensembl\tensembl_match\talready_annotated\t"
              "merged_mstrg\tfinal_mstrg\n")
    for t in truth:
        cc, rid = annot.get(t, ("NA", "-"))
        out.write("\t".join([t, etype(t), cc, rid, "yes" if cc == "=" else "no",
                             ",".join(recalled["merged"].get(t, [])),
                             ",".join(recalled["final"].get(t, []))]) + "\n")

rows = list(csv.DictReader(open("truth_recall.tsv"), delimiter="\t"))
groups = defaultdict(list)
for r in rows:
    groups["all"].append(r); groups[r["event_type"]].append(r)
with open("recall_summary.tsv", "w") as out:
    out.write("event_type\tn_truth\talready_annotated\trecalled_merged\trecalled_final\t"
              "recall_merged\trecall_final\n")
    for g in ["all"] + sorted(k for k in groups if k != "all"):
        rs = groups[g]; n = len(rs)
        a = sum(r["already_annotated"] == "yes" for r in rs)
        m = sum(bool(r["merged_mstrg"]) for r in rs); f = sum(bool(r["final_mstrg"]) for r in rs)
        out.write(f"{g}\t{n}\t{a}\t{m}\t{f}\t{m/n:.3f}\t{f/n:.3f}\n")
print(open("recall_summary.tsv").read())
EOF
rm -f truth.gtf merged.gtf final.gtf
