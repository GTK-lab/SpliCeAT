"""A failing StringTie stops its rule, and a run without warnings does not.

The shell commands are taken from stringtie.smk and run as Snakemake runs them
(bash with -euo pipefail), with a stand-in for the stringtie program."""
import os, re, subprocess, types
import pytest

SMK = os.path.join(os.path.dirname(__file__), "..", "workflow", "modules",
                   "02_augment_transcriptome", "workflow", "rules", "stringtie.smk")
COMMANDS = dict(re.findall(r'^rule (\w+):.*?shell:\s*"""(.*?)"""', open(SMK).read(), re.S | re.M))


class Files(str):
    gtf = ref_gtf = "guide.gtf"


def run(rule, tmp_path, message, status, log="run.log", gtf="a complete line\\n"):
    fake = tmp_path / "stringtie"
    fake.write_text(f"#!/bin/bash\nprintf '{gtf}' > out.gtf\necho '{message}' >&2\nexit {status}\n")
    fake.chmod(0o755)
    command = COMMANDS[rule].format(input=Files("in"), output="out.gtf", threads=1, log=log,
                                    params=types.SimpleNamespace(juncs=20, strand="--rf"))
    return subprocess.run(["bash", "-c", "set -euo pipefail; " + command], cwd=tmp_path,
                          env={**os.environ, "PATH": f"{tmp_path}:{os.environ['PATH']}"},
                          capture_output=True).returncode


def test_both_rules_are_covered():
    assert set(COMMANDS) == {"stringtie_assembly", "stringtie_merge"}


@pytest.mark.parametrize("rule", COMMANDS)
def test_stringtie_failure_stops_the_rule(rule, tmp_path):
    assert run(rule, tmp_path, "Error: disk full", 1) != 0
    assert "disk full" in (tmp_path / "run.log").read_text()


@pytest.mark.parametrize("rule", COMMANDS)
def test_failure_without_a_logged_error_stops_the_rule(rule, tmp_path):
    assert run(rule, tmp_path, "loading", 139) != 0


@pytest.mark.parametrize("rule", COMMANDS)
@pytest.mark.parametrize("message", ["all done", "Warning: merging segments"])
def test_success_passes_with_or_without_warnings(rule, message, tmp_path):
    assert run(rule, tmp_path, message, 0) == 0
    assert (tmp_path / "run.log.raw").read_text().strip() == message
    assert ((tmp_path / "run.log").read_text() != "") == message.startswith("Warning")


@pytest.mark.parametrize("rule", COMMANDS)
def test_unwritable_log_stops_the_rule(rule, tmp_path):
    assert run(rule, tmp_path, "all done", 0, log="no_such_folder/run.log") != 0


@pytest.mark.parametrize("rule", COMMANDS)
@pytest.mark.parametrize("gtf", ["1\\tStringTie\\texon\\n1\\tStri", ""])
def test_cut_off_gtf_stops_the_rule_although_stringtie_reports_success(rule, gtf, tmp_path):
    # StringTie 2.2.1 exits 0 when the disk fills up while it writes the GTF
    assert run(rule, tmp_path, "All threads finished.", 0, gtf=gtf) != 0
    assert "incomplete" in (tmp_path / "run.log").read_text()
