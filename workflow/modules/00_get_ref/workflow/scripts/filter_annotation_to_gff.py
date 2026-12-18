#!/usr/bin/env python3

import os
import sys
import gffutils
import gzip
# from snakemake.script import snakemake # type: ignore

sys.stderr = open(snakemake.log[0], "w")
biotype = snakemake.params["biotype"]
# transcript_biotype_filter: apply `biotype` to transcripts too (True) or to genes only (False)
tx_biotype_filter = snakemake.params.get("transcript_biotype_filter", True)
if isinstance(tx_biotype_filter, str):
	tx_biotype_filter = tx_biotype_filter.strip().lower() in ("true", "yes", "1")
# transcript_filter: which transcripts of the kept genes go into the guide
#   gencode_basic   (default) transcripts with the Ensembl "gencode_basic" tag
#                   (called "basic" before Ensembl release 113; both are accepted)
#   gencode_primary transcripts with the "gencode_primary" tag (about one per gene;
#                   the tag exists from Ensembl release 114)
#   tsl             transcript support level <= max_transcript_support_level
tx_filter = str(snakemake.params.get("transcript_filter") or "gencode_basic").strip().lower()
if tx_filter not in ("gencode_basic", "gencode_primary", "tsl"):
	raise ValueError(f"transcript_filter must be gencode_basic, gencode_primary or tsl, not {tx_filter!r}")
max_transcript_support = snakemake.params.get("max_support_level")
if tx_filter == "tsl" and max_transcript_support is None:
	raise ValueError("transcript_filter: tsl needs experiment.max_transcript_support_level")
ensembl_release = snakemake.params.get("ensembl_release", "unknown")
# Tags that count as passing for each tag-based filter
FILTER_TAGS = {"gencode_basic": {"gencode_basic", "basic"}, "gencode_primary": {"gencode_primary"}}
print(f"biotype={biotype!r} transcript_biotype_filter={tx_biotype_filter} transcript_filter={tx_filter}"
	+ (f" max_transcript_support_level={max_transcript_support}" if tx_filter == "tsl" else ""), file=sys.stderr)

def passes_transcript_filter(tx):
	if tx_filter == "tsl":
		if tx.attributes.get('transcript_support_level'):
			TSL = tx.attributes['transcript_support_level'][0].split(' ', 1)[0]
			return TSL.isdigit() and int(TSL) <= max_transcript_support
		return False
	return not FILTER_TAGS[tx_filter].isdisjoint(tx.attributes.get('tag', []))

db = gffutils.FeatureDB(snakemake.input[0],keep_order=True)

if snakemake.output[0].endswith(".gz"):
	fout = gzip.open(snakemake.output[0],"wt")
else:
	fout = open(snakemake.output[0],"w")


for d in db.directives:
	fout.write("#" + str(d) + '\n')

n_tx = 0
for g in db.features_of_type('gene'):
	if (not biotype) or (biotype  == g['biotype'][0]):
		gid = g.id.removeprefix("gene:")
		fout.write(str(g) + '\n')
		for tx in db.children(g,featuretype=('transcript','mRNA')):
			if (not biotype) or (not tx_biotype_filter) or (biotype  == tx['biotype'][0]):
				if passes_transcript_filter(tx):
					n_tx += 1
					fout.write(str(tx) + '\n')
					for exon in db.children(tx,featuretype="exon"):
						fout.write(str(exon) + '\n')

fout.close()
print(f"{n_tx} transcripts written to the filtered annotation", file=sys.stderr)
# An empty guide would make StringTie run unguided and the DS tools read an empty
# annotation, so nearly everything would come out as novel: stop instead.
if n_tx == 0:
	os.remove(snakemake.output[0])
	raise ValueError(
		f"No transcript passed the annotation filter (transcript_filter={tx_filter}, biotype={biotype!r}, "
		f"transcript_biotype_filter={tx_biotype_filter}, Ensembl release {ensembl_release}). "
		"Check that the release has the tags or TSL values this filter needs "
		"(gencode_primary needs release 114 or later).")
