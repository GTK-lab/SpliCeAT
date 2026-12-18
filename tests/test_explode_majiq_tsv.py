"""explode_majiq_tsv.py on a tiny MAJIQ deltapsi/het pair, including LSVs whose
type MAJIQ wrote as "t|na" / "s|na|i" (type string over 245 characters).

Columns follow a real MAJIQ deltapsi TSV: an IR junction is listed last in
junctions_coords (and again in ir_coords), and num_exons is "na" for na LSVs."""
import os, runpy, types
import pandas as pd

SCRIPT = os.environ.get("EXPLODE_SCRIPT") or os.path.join(
    os.path.dirname(__file__), "..", "workflow", "modules", "01_ds_detection",
    "workflow", "scripts", "explode_majiq_tsv.py")

DPSI = pd.DataFrame({
    "gene_id": ["gene:G1", "gene:G2", "gene:G3"],
    "lsv_id": ["gene:G1:s:100-200", "gene:G2:t:500-600", "gene:G3:s:900-1000"],
    "lsv_type": ["s|1e1.1o1|1e2.1o1", "t|na", "s|na|i"],
    "mean_dpsi_per_lsv_junction": ["0.5;-0.5", "0.1;0.0;-0.1", "0.2;0.0;0.0;-0.2"],
    "probability_changing": ["0.99;0.99", "0.1;0.0;0.1", "0.5;0.0;0.0;0.5"],
    "probability_non_changing": ["0.01;0.01", "0.9;1.0;0.9", "0.5;1.0;1.0;0.5"],
    "control_mean_psi": ["0.2;0.8", "0.3;0.3;0.4", "0.1;0.3;0.3;0.3"],
    "treated_mean_psi": ["0.7;0.3", "0.4;0.3;0.3", "0.3;0.3;0.3;0.1"],
    "num_junctions": [2, 3, 3],
    "num_exons": ["3", "na", "na"],
    "junctions_coords": ["150-300;150-400", "510-700;520-700;530-700",
                         "950-1100;960-1100;970-1100;1001-1099"],
    "ir_coords": ["", "", "1001-1099"],
})
HET = pd.DataFrame({"lsv_id": DPSI["lsv_id"], "strand": ["+", "-", "+"], "seqid": ["1", "1", "2"]})


def run(tmp_path):
    d, h, o, log = (str(tmp_path / f) for f in ("dpsi.tsv", "het.tsv", "out.tsv", "log"))
    DPSI.to_csv(d, sep="\t", index=False)
    HET.to_csv(h, sep="\t", index=False)
    smk = types.SimpleNamespace(input=types.SimpleNamespace(dPSI_tsv=d, het_tsv=h), output=[o], log=[log])
    runpy.run_path(SCRIPT, init_globals={"snakemake": smk})
    return pd.read_csv(o, sep="\t", dtype=str, keep_default_na=False)


def test_one_row_per_junction(tmp_path):
    out = run(tmp_path)
    assert out.groupby("lsv_id").size().to_dict() == {"G1:s:100-200": 2, "G2:t:500-600": 3, "G3:s:900-1000": 4}


def test_normal_lsv_unchanged(tmp_path):
    g1 = run(tmp_path).query("gene_id == 'G1'")
    assert g1["lsv_type_rest"].tolist() == ["1e1.1o1", "1e2.1o1"]
    assert g1["mean_dpsi_per_lsv_junction"].tolist() == ["0.5", "-0.5"]


def test_na_padded(tmp_path):
    out = run(tmp_path)
    assert out.query("gene_id == 'G2'")["lsv_type_rest"].tolist() == ["na", "na", "na"]


def test_na_with_ir_keeps_trailing_i(tmp_path):
    g3 = run(tmp_path).query("gene_id == 'G3'")
    assert g3["lsv_type_rest"].tolist() == ["na", "na", "na", "i"]
    assert g3["mean_dpsi_per_lsv_junction"].tolist() == ["0.2", "0.0", "0.0", "-0.2"]
    assert g3["junctions_coords"].tolist()[-1] == "1001-1099"
    assert set(g3["strand"]) == {"+"}
