#!/usr/bin/env python3
"""Summary metrics of module 02 outputs, for tests/regression/module02_regression.sh.

Usage: module02_metrics.py [--novel-only] [--prefix P] R2_RESULTS_DIR
Prints metric<TAB>value lines. *_sha metrics are the first 16 hex digits of
the SHA-256 of a sorted list, so any change in identity is caught, not only
changes in counts.
"""
import argparse, collections, csv, hashlib, os, re

def sha(items):
    return hashlib.sha256("\n".join(sorted(items)).encode()).hexdigest()[:16]

def gtf_transcripts(path):
    ids = set()
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            m = re.search(r'transcript_id "([^"]+)"', line)
            if m:
                ids.add(m.group(1))
    return ids

p = argparse.ArgumentParser()
p.add_argument("r2"); p.add_argument("--novel-only", action="store_true"); p.add_argument("--prefix", default="")
a = p.parse_args()
at, tm = os.path.join(a.r2, "augmented_transcriptome"), os.path.join(a.r2, "transcript_mapping")
out = []
if not a.novel_only:
    ml = os.path.join(a.r2, "masterlists")
    with open(os.path.join(ml, "consensus_genes_LSV.tsv")) as f:
        ev = list(csv.DictReader(f, delimiter="\t"))
    out += [("consensus_gene_level_events", len(ev)),
            ("consensus_gene_level_events_sha", sha("{chr}|{strand}|{start}|{end}|{gene_id}|{tool}|{feature_type}".format(**r) for r in ev))]
    gr = os.path.join(ml, "consensus_granges_LSV.tsv")
    if os.path.exists(gr):  # event-level consensus only
        with open(gr) as f:
            ev = list(csv.DictReader(f, delimiter="\t"))
        out += [("consensus_event_level_events", len(ev)),
                ("consensus_event_level_events_sha", sha("{chr}|{strand}|{start}|{end}|{gene_id}|{n_tools}".format(**r) for r in ev))]
        for n, k in sorted(collections.Counter(r["n_tools"] for r in ev).items()):
            out.append((f"consensus_event_level_events_{n}_tools", k))
novel = gtf_transcripts(os.path.join(at, "consensus_novel_transcripts.gtf"))
out += [("novel_transcripts", len(novel)), ("novel_transcripts_sha", sha(novel))]
if not a.novel_only:
    with open(os.path.join(at, "novel_transcript_events.tsv")) as f:
        pairs = list(csv.DictReader(f, delimiter="\t"))
    out += [("transcript_event_pairs", len(pairs)),
            ("transcript_event_pairs_sha", sha("{transcript_id}|{event_type}|{chr}|{strand}|{start}|{end}|{gene_id}".format(**r) for r in pairs))]
    with open(os.path.join(tm, "novel_transcript_gene_assignment.tsv")) as f:
        assign = list(csv.DictReader(f, delimiter="\t"))
    for rule, n in sorted(collections.Counter(r["rule"] for r in assign).items()):
        out.append(("gene_assignment_rule_" + rule, n))
    out += [("novel_without_reference_gene", sum(r["ens_gene"].startswith("MSTRG") for r in assign)),
            ("novel_gene_assignment_sha", sha(r["target_id"] + "|" + r["ens_gene"] for r in assign))]
    with open(os.path.join(tm, "t2g_augment_collapsed.csv")) as f:
        t2g = list(csv.DictReader(f))
    out += [("t2g_rows", len(t2g)),
            ("t2g_novel_sha", sha("{target_id}|{ens_gene}|{collapsed_target_id}".format(**r) for r in t2g if r["target_id"].startswith("MSTRG")))]
    fa_ids = []
    with open(os.path.join(tm, "augmented_transcripts.fa")) as f:
        fa_ids = [l[1:].split()[0] for l in f if l.startswith(">")]
    aug = gtf_transcripts(os.path.join(at, "augmented_transcriptome.gtf"))
    t2g_ids = {r["target_id"] for r in t2g}
    out += [("augmented_fasta_sequences", len(fa_ids)),
            ("augmented_fasta_distinct_ids", len(set(fa_ids))),
            ("augmented_fasta_ids_sha", sha(fa_ids)),
            ("augmented_fasta_ids_missing_from_t2g", len(set(fa_ids) - t2g_ids)),
            ("augmented_gtf_transcripts", len(aug))]
for k, v in out:
    print(f"{a.prefix}{k}\t{v}")
