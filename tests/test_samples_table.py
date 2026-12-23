"""results/samples.tsv follows the design table (workflow/common_rules/utils.smk).

utils.smk is plain Python, so it is run here directly, with stand-ins for the
names Snakemake provides (config, workflow, snakemake.utils)."""
import os, sys, types
import pandas as pd
import pytest

UTILS = os.path.join(os.path.dirname(__file__), "..", "workflow", "common_rules", "utils.smk")
OLD = 1_000_000_000  # an mtime that any rewrite would change


@pytest.fixture
def project(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "snakemake", types.ModuleType("snakemake"))
    utils = types.ModuleType("snakemake.utils")
    utils.validate = None
    monkeypatch.setitem(sys.modules, "snakemake.utils", utils)
    # imported by utils.smk but not used there, and not in the base environment
    monkeypatch.setitem(sys.modules, "yaml", types.ModuleType("yaml"))
    (tmp_path / "config").mkdir()

    class Project:
        samples_tsv = tmp_path / "results" / "samples.tsv"

        def design(self, groups, bam=False):
            rows = [{"sample_name": s, "group": g, "fq1": f"{s}_1.fq.gz", "fq2": f"{s}_2.fq.gz",
                     **({"bam_file": f"/bams/{s}.bam"} if bam else {})} for s, g in groups.items()]
            pd.DataFrame(rows).to_csv(tmp_path / "config" / "design.tsv", sep="\t", index=False)

        def load(self, star=True, main_process=True):
            ns = {"config": {"pipeline_dir": str(tmp_path), "samples": "design.tsv",
                             "ref": {"species": "Mus_musculus"}, "STAR": {"activate": star},
                             "experiment": {"event_overlap": True, "groups": ["control", "treated"]}},
                  "workflow": types.SimpleNamespace(is_main_process=main_process)}
            exec(compile(open(UTILS).read(), UTILS, "exec"), ns)
            return ns

        def written(self):
            return pd.read_csv(self.samples_tsv, sep="\t", dtype=str)

    return Project()


@pytest.mark.parametrize("star", [True, False])
def test_edited_design_updates_samples_tsv(project, star):
    project.design({"a": "control", "b": "treated"}, bam=not star)
    project.load(star)
    project.design({"a": "treated", "b": "control", "c": "control"}, bam=not star)
    ns = project.load(star)
    assert ns["SAMPLES"] == ["a", "b", "c"]
    assert ns["sample_for_group"]("control") == ["b", "c"]
    assert project.written()["group"].tolist() == ["treated", "control", "control"]
    assert project.written()["bam_file"].notna().all()


@pytest.mark.parametrize("star", [True, False])
def test_unchanged_design_leaves_samples_tsv_untouched(project, star):
    project.design({"a": "control", "b": "treated"}, bam=not star)
    project.load(star)
    os.utime(project.samples_tsv, (OLD, OLD))
    project.load(star)
    assert os.stat(project.samples_tsv).st_mtime == OLD


def test_jobs_of_a_running_workflow_keep_its_samples_tsv(project):
    # Snakemake parses the workflow again for each job; an edit made during a
    # run must wait for the next run.
    project.design({"a": "control", "b": "treated"})
    project.load()
    project.design({"a": "treated", "b": "control"})
    ns = project.load(main_process=False)
    assert ns["sample_for_group"]("control") == ["a"]
    assert project.written()["group"].tolist() == ["control", "treated"]


@pytest.mark.parametrize("star", [True, False])
def test_design_that_does_not_fit_the_star_setting_stops(project, star):
    project.design({"a": "control", "b": "treated"}, bam=not star)
    project.load(star)
    project.design({"a": "control", "b": "treated"}, bam=star)
    with pytest.raises(ValueError, match="Metadata Error"):
        project.load(star)
    assert project.samples_tsv.exists()  # a finished run's table is not deleted
