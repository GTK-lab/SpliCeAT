#!/usr/bin/env python3
"""Acceptance checks for the novelty report on the toy fixtures.

Usage: check_results.py <novelty_report_dir> <event|gene>
Exits non-zero on the first failed check.
"""
import csv
import sys
from collections import Counter
from pathlib import Path

out = Path(sys.argv[1])
mode = sys.argv[2]
failures = []


def read(name):
    with open(out / name, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        failures.append(msg)


tx = read("novelty_transcripts.tsv")
by = {(r["checkpoint"], r["transcript_id"]): r for r in tx}

# --- MSTRG-only, both checkpoints ---
check(all(r["transcript_id"].startswith("MSTRG") for r in tx), "only MSTRG transcripts are reported")
check(sum(r["checkpoint"] == "merged" for r in tx) == 7, "merged checkpoint has 7 MSTRG transcripts")
check(sum(r["checkpoint"] == "final" for r in tx) == 3, "final checkpoint has 3 MSTRG transcripts")

# --- Test 1: annotated isoform (MSTRG copy of retained_intron T2, not in guide) ---
for cp in ("merged", "final"):
    r = by[(cp, "MSTRG.1.1")]
    check(r["class_code"] == "=", f"[{cp}] MSTRG.1.1 class '='")
    check(r["verdict"] == "false_novel", f"[{cp}] MSTRG.1.1 false_novel")
    check(r["ref_transcript_id"] == "ENSTTOY0002", f"[{cp}] MSTRG.1.1 matches ENSTTOY0002")
    check(r["ref_transcript_biotype"] == "retained_intron", f"[{cp}] MSTRG.1.1 biotype retained_intron")
    check(r["ref_gene_biotype"] == "protein_coding", f"[{cp}] MSTRG.1.1 gene biotype protein_coding")
    check(r["ref_gene_name"] == "Gtoy", f"[{cp}] MSTRG.1.1 gene name Gtoy")
    check(r["ref_tsl"] == "2", f"[{cp}] MSTRG.1.1 TSL 2")
    check(r["in_guide"] == "no", f"[{cp}] MSTRG.1.1 in_guide no")
    check(r["likely_cause"] == "guide_filter", f"[{cp}] MSTRG.1.1 likely_cause guide_filter")
    check(r["ref_gene_id_st"] == "ENSGTOY0001", f"[{cp}] MSTRG.1.1 ref_gene_id_st cleaned")
    check(r["n_exons"] == "3" and r["length"] == "500", f"[{cp}] MSTRG.1.1 size 3 exons / 500 bp")
f11 = by[("final", "MSTRG.1.1")]
check(f11["identical_to"] == "ENSTTOY0002", "[final] MSTRG.1.1 identical_to ENSTTOY0002")
check(f11["n_retained_introns"] == "1" and f11["n_annotated_retentions"] == "1",
      "[final] MSTRG.1.1 one retained intron, annotated")
check(f11["n_unannotated_junctions"] == "0", "[final] MSTRG.1.1 no unannotated junction")
check(by[("merged", "MSTRG.1.1")]["identical_to"] == "", "[merged] identical_to left empty")

ident = read("identical_sequences.tsv")
check(len(ident) == 1, "exactly one identical-sequence pair")
check(ident and ident[0]["transcript_id"] == "MSTRG.1.1" and ident[0]["ref_transcript_id"] == "ENSTTOY0002",
      "identical pair is MSTRG.1.1 / ENSTTOY0002")

# --- Test 2: contained (missing T1's last exon) ---
r = by[("merged", "MSTRG.1.2")]
check(r["class_code"] == "c", "MSTRG.1.2 class 'c'")
check(r["verdict"] == "candidate_novel" and r["contained"] == "yes", "MSTRG.1.2 candidate_novel, contained yes")
check(r["ref_transcript_id"] == "ENSTTOY0001", "MSTRG.1.2 contained in ENSTTOY0001")
check(r["likely_cause"] == "", "MSTRG.1.2 has no likely_cause")

# --- Test 3: new combination of annotated junctions (exon skip) ---
r = by[("final", "MSTRG.1.3")]
check(r["class_code"] in ("j", "k"), f"MSTRG.1.3 class j/k (got {r['class_code']})")
check(r["verdict"] == "candidate_novel", "MSTRG.1.3 candidate_novel")
check(r["n_unannotated_junctions"] == "0" and r["n_retained_introns"] == "0", "MSTRG.1.3 no new event")
check(r["tier"] == "2", "MSTRG.1.3 tier 2")
check(r["contained"] == "no", "MSTRG.1.3 contained no")

# --- extra: new junction, novel locus, single exon ---
r = by[("final", "MSTRG.1.4")]
check(r["verdict"] == "candidate_novel" and r["n_unannotated_junctions"] == "1" and r["tier"] == "3",
      "MSTRG.1.4 candidate_novel, 1 unannotated junction, tier 3")
r = by[("merged", "MSTRG.2.1")]
check(r["class_code"] == "u" and r["verdict"] == "novel_locus", "MSTRG.2.1 novel_locus")
r = by[("merged", "MSTRG.3.1")]
check(r["verdict"] == "single_exon_review" and r["ref_transcript_id"] == "ENSTTOY0004",
      "MSTRG.3.1 single_exon_review matched to ENSTTOY0004 (>=80% reciprocal)")
r = by[("merged", "MSTRG.4.1")]
check(r["verdict"] == "single_exon_review" and r["ref_transcript_id"] == "", "MSTRG.4.1 single_exon_review, no match")
check(all(by[("merged", t)]["n_unannotated_junctions"] == "" for t in ("MSTRG.1.1", "MSTRG.1.4")),
      "event columns empty at merged checkpoint")

# --- counts reconcile ---
summ = read("novelty_summary.tsv")
for cp in ("merged", "final"):
    total = [int(s["n"]) for s in summ if s["checkpoint"] == cp and s["metric"] == "mstrg_total"]
    verd = sum(int(s["n"]) for s in summ if s["checkpoint"] == cp and s["metric"] == "verdict")
    rows = Counter(r["verdict"] for r in tx if r["checkpoint"] == cp)
    check(len(total) == 1 and total[0] == verd == sum(rows.values()), f"[{cp}] verdict counts sum to MSTRG total")


def metric(cp, m, cat):
    v = [s["n"] for s in summ if s["checkpoint"] == cp and s["metric"] == m and s["category"] == cat]
    return int(v[0]) if v else None


check(metric("final", "false_novel_by_biotype_in_guide", "retained_intron|no") == 1, "biotype x in_guide cell")
check(metric("final", "false_novel_by_cause", "guide_filter") == 1, "false_novel by cause")
check(metric("final", "tier", "tier2") == 1 and metric("final", "tier", "tier3") == 1, "tier counts")
check(metric("merged", "contained", "yes") == 1, "contained count")
check(metric("final", "identical_sequence_pairs", "all") == 1, "identical pair count")
check(metric("final", "with_annotated_retention", "all") == 1, "annotated retention count")

# --- events ---
ev = {(r["start"], r["end"], r["event_type"]): r for r in read("novelty_events.tsv")}
check(ev[("201", "500", "splice_junction")]["annotated"] == "yes", "SJ 201-500 annotated")
check(ev[("251", "300", "splice_junction")]["annotated"] == "no", "SJ 251-300 not annotated")
check(ev[("401", "500", "intron_retention")]["annotated"] == "yes", "IR 401-500 annotated")
check(ev[("1401", "1500", "intron_retention")]["annotated"] == "no", "IR 1401-1500 not annotated")
check(ev[("251", "300", "splice_junction")]["n_final_transcripts"] == "1", "SJ 251-300 used by one final transcript")
if mode == "gene":
    check(ev[("501", "600", "exon_node")]["annotated"] == "yes", "exon node 501-600 annotated")
    check(ev[("1301", "1400", "exon_node")]["annotated"] == "no", "exon node 1301-1400 not annotated")
    check(len(ev) == 6, "gene-mode events deduplicated across tools (6 events)")
else:
    check(len(ev) == 4, "event mode has 4 events")

info = (out / "run_info.txt").read_text()
for key in ("ensembl_release", "event_overlap", "biotype", "max_transcript_support_level",
            "gffcompare_version", "gffread_version", "stringtie_version", "git_commit"):
    check(key in info, f"run_info has {key}")
check(f"event_overlap\t{mode == 'event'}" in info, "run_info records the overlap mode")

print(f"\n{len(failures)} failure(s)")
sys.exit(1 if failures else 0)
