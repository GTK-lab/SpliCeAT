"""filter_annotation_to_gff.py (module 00) on a tiny Ensembl-style GFF3: which
transcripts each guide filter keeps, the pre-113 "basic" tag, and the error on
an empty guide."""
import os, runpy, sys, types
import pytest

gffutils = pytest.importorskip("gffutils")

SCRIPT = os.environ.get("FILTER_SCRIPT") or os.path.join(
    os.path.dirname(__file__), "..", "workflow", "modules", "00_get_ref",
    "workflow", "scripts", "filter_annotation_to_gff.py")

# G1 protein_coding gene with:
#   T1 gencode_basic + gencode_primary, TSL 1   T2 gencode_basic, TSL 5
#   T3 untagged, TSL 2                          T4 retained_intron, untagged, TSL 1
#   T6 tagged "basic" (Ensembl < 113), TSL 4
# G2 lncRNA gene with T5 (gencode_basic)
GFF3 = """##gff-version 3
1\tensembl\tgene\t1000\t9000\t.\t+\t.\tID=gene:G1;biotype=protein_coding;gene_id=G1
1\tensembl\tmRNA\t1000\t9000\t.\t+\t.\tID=transcript:T1;Parent=gene:G1;biotype=protein_coding;tag=gencode_basic,gencode_primary,Ensembl_canonical;transcript_support_level=1
1\tensembl\texon\t1000\t2000\t.\t+\t.\tParent=transcript:T1
1\tensembl\texon\t8000\t9000\t.\t+\t.\tParent=transcript:T1
1\tensembl\tmRNA\t1000\t9000\t.\t+\t.\tID=transcript:T2;Parent=gene:G1;biotype=protein_coding;tag=gencode_basic;transcript_support_level=5
1\tensembl\texon\t1000\t2000\t.\t+\t.\tParent=transcript:T2
1\tensembl\texon\t7000\t9000\t.\t+\t.\tParent=transcript:T2
1\tensembl\tmRNA\t1000\t9000\t.\t+\t.\tID=transcript:T3;Parent=gene:G1;biotype=protein_coding;transcript_support_level=2
1\tensembl\texon\t1000\t2500\t.\t+\t.\tParent=transcript:T3
1\tensembl\texon\t8000\t9000\t.\t+\t.\tParent=transcript:T3
1\tensembl\ttranscript\t1000\t9000\t.\t+\t.\tID=transcript:T4;Parent=gene:G1;biotype=retained_intron;transcript_support_level=1
1\tensembl\texon\t1000\t9000\t.\t+\t.\tParent=transcript:T4
1\tensembl\tmRNA\t1000\t9000\t.\t+\t.\tID=transcript:T6;Parent=gene:G1;biotype=protein_coding;tag=basic;transcript_support_level=4
1\tensembl\texon\t1000\t3000\t.\t+\t.\tParent=transcript:T6
1\tensembl\texon\t8000\t9000\t.\t+\t.\tParent=transcript:T6
1\tensembl\tgene\t20000\t25000\t.\t-\t.\tID=gene:G2;biotype=lncRNA;gene_id=G2
1\tensembl\tlnc_RNA\t20000\t25000\t.\t-\t.\tID=transcript:T5;Parent=gene:G2;biotype=lncRNA;tag=gencode_basic;transcript_support_level=1
1\tensembl\texon\t20000\t25000\t.\t-\t.\tParent=transcript:T5
"""


class Params(dict):
    def __getattr__(self, k):
        return self[k]


@pytest.fixture(scope="module")
def db(tmp_path_factory):
    d = tmp_path_factory.mktemp("db")
    gff, dbfn = d / "tiny.gff3", d / "tiny.db"
    gff.write_text(GFF3)
    gffutils.create_db(str(gff), str(dbfn), force=True, force_gff=True,
                       id_spec="ID", merge_strategy="create_unique")
    return str(dbfn)


def run(db, tmp_path, **params):
    params.setdefault("biotype", "protein_coding")
    params.setdefault("ensembl_release", 115)
    out = tmp_path / "filtered.gff3"
    smk = types.SimpleNamespace(input=[db], output=[str(out)], log=[str(tmp_path / "log")],
                                params=Params(params))
    stderr = sys.stderr
    try:
        g = runpy.run_path(SCRIPT, init_globals={"snakemake": smk})
        if hasattr(g.get("fout"), "close"):
            g["fout"].close()  # flush, for script versions that leave it open
    finally:
        if sys.stderr is not stderr:
            sys.stderr.close()
        sys.stderr = stderr
    kept = []
    for line in out.read_text().splitlines():
        f = line.split("\t")
        if len(f) > 8 and f[2] in ("mRNA", "transcript"):
            kept.append(f[8].split(";")[0].removeprefix("ID=transcript:"))
    return kept


def test_default_is_basic_and_accepts_old_basic_tag(db, tmp_path):
    assert run(db, tmp_path) == ["T1", "T2", "T6"]


def test_gencode_basic(db, tmp_path):
    assert run(db, tmp_path, transcript_filter="gencode_basic") == ["T1", "T2", "T6"]


def test_tsl(db, tmp_path):
    assert run(db, tmp_path, transcript_filter="tsl", max_support_level=3) == ["T1", "T3"]


def test_gencode_primary(db, tmp_path):
    assert run(db, tmp_path, transcript_filter="gencode_primary") == ["T1"]


def test_gene_biotype_only(db, tmp_path):
    kept = run(db, tmp_path, transcript_filter="tsl", max_support_level=3, transcript_biotype_filter=False)
    assert kept == ["T1", "T3", "T4"]


def test_empty_guide_fails_with_release(db, tmp_path):
    with pytest.raises(ValueError, match=r"No transcript passed.*release 110"):
        run(db, tmp_path, biotype="snoRNA", ensembl_release=110)
    assert not (tmp_path / "filtered.gff3").exists()
