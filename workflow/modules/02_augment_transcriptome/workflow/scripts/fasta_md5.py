#!/usr/bin/env python3
"""Write one line per FASTA record: id, length, MD5 of the upper-cased sequence.

Usage: fasta_md5.py <in.fa> <out.tsv>
The id is the first word of the header.
"""
import hashlib
import sys


def records(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            elif line:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


with open(sys.argv[2], "w") as out:
    out.write("transcript_id\tlength\tmd5\n")
    for name, seq in records(sys.argv[1]):
        seq = seq.upper()
        out.write(f"{name}\t{len(seq)}\t{hashlib.md5(seq.encode()).hexdigest()}\n")
