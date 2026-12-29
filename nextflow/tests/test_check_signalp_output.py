"""RUN_SIGNALP: checks before the run (proteins, GPU) and before storing (bin/check_signalp_output.py). Small made-up files only."""
import gzip
import re
import subprocess
import sys
from pathlib import Path

import pytest

NF = Path(__file__).resolve().parents[1]
CHECK = NF / "bin" / "check_signalp_output.py"
FASTA = ">F1_1-T1 F1_1\nMKL\n>F1_2-T1 F1_2\nMAA\n>F1_3-T1 F1_3\nMCC\n"
RESULTS = ("# SignalP-6.0\tOrganism: Eukarya\tTimestamp: 1\n# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tCS Position\n"
           "F1_1-T1 F1_1\tOTHER\t1.0\t0.0\t\nF1_2-T1 F1_2\tSP\t0.0\t1.0\tCS pos: 20-21. Pr: 0.9\nF1_3-T1 F1_3\tOTHER\t1.0\t0.0\t\n")
GFF = "## gff-version 3\nF1_2-T1 F1_2\tSignalP-6.0\tsignal_peptide\t1\t20\t0.99\t.\t.\t.\n"


def gz(text):
    return gzip.compress(text.encode())


def run(tmp_path, results=gz(RESULTS), gff=gz(GFF), fasta=FASTA):
    (tmp_path / "p.fa").write_text(fasta)
    for name, data in (("r.gz", results), ("g.gz", gff)):
        if data is not None:
            (tmp_path / name).write_bytes(data)
    r = subprocess.run([sys.executable, str(CHECK), "--fasta", str(tmp_path / "p.fa"), "--results", str(tmp_path / "r.gz"),
                        "--gff3", str(tmp_path / "g.gz")], capture_output=True, text=True)
    return r.returncode, r.stderr


def test_good_output(tmp_path):
    assert run(tmp_path) == (0, "")


def test_genome_without_signal_peptides_is_good(tmp_path):
    res = RESULTS.replace("\tSP\t", "\tOTHER\t")
    assert run(tmp_path, gz(res), gz("## gff-version 3\n"))[0] == 0


@pytest.mark.parametrize("results,gff,why", [
    (b"", b"", "empty"),                                                    # what gpu05 stored
    (gz(""), gz(""), "empty"),
    (None, None, "cannot read"),
    (gz(RESULTS)[:-12], gz(GFF), "cannot read"),                            # cut .gz
    (gz(RESULTS), b"", "gff3 file is empty"),
    (gz(RESULTS.rsplit("F1_3", 2)[0]), gz(GFF), "2 result rows for 3 proteins"),
    (gz(RESULTS), gz("## gff-version 3\n"), "0 gff3 lines for 1 predicted"),
])
def test_bad_output_is_rejected(tmp_path, results, gff, why):
    code, err = run(tmp_path, results, gff)
    assert code == 1 and why in err


TORCH = """class cuda:
    is_available = staticmethod(lambda: %s)
    get_device_name = staticmethod(lambda i: "Fake GPU")
class T:
    def __matmul__(self, o):
        %s
    sum = lambda self: self
    item = lambda self: 512
def ones(*a, **k): return T()
"""
GOOD_GPU = TORCH % (True, "return self")


def script_with(tmp_path, signalp_body, fasta=FASTA, torch=GOOD_GPU):
    """Run the real RUN_SIGNALP script block in 'bash' with a fake signalp6 and torch; return (exit code, stored-name files)."""
    text = (NF / "modules/BFD/SIGNALP/main.nf").read_text()
    block = re.search(r'script:.*?"""\n(.*?)"""', text, re.S).group(1)
    for a, b in (("${gzInflate(proteins)}", ""), ("${proteins_plain}", "p.fa"), ("${task.cpus}", "1"),
                 ("${projectDir}", str(NF)), ("${meta.locustag}", "F1"), ("\\\\", "\\"), ("\\$", "$")):
        block = block.replace(a, b)
    b = tmp_path / "bin"
    b.mkdir()
    for name, body in (("signalp6", signalp_body), ("pigz", 'exec gzip "$@"'), ("python3", f'exec {sys.executable} "$@"')):
        (b / name).write_text(f"#!/bin/bash\n{body}\n")
        (b / name).chmod(0o755)
    (tmp_path / "lib").mkdir()
    (tmp_path / "lib" / "torch.py").write_text(torch)
    (tmp_path / "p.fa").write_text(fasta)
    (tmp_path / "res").write_text(RESULTS)
    (tmp_path / "gff").write_text(GFF)
    r = subprocess.run(["bash", "-c", f'export PATH="{b}:$PATH" PYTHONPATH="{tmp_path}/lib"; module() {{ :; }}\n' + block], cwd=tmp_path, capture_output=True, text=True)
    return r.returncode, sorted(p.name for p in tmp_path.glob("F1.*"))


def test_step_stores_good_output(tmp_path):
    code, files = script_with(tmp_path, 'cp res "$2/prediction_results.txt"; cp gff "$2/output.gff3"')
    assert code == 0 and files == ["F1.signalp.gff3.gz", "F1.signalp.results.txt.gz"]


@pytest.mark.parametrize("body", ["exit 0", "exit 1", ': > "$2/prediction_results.txt"; : > "$2/output.gff3"',
                                  'head -4 res > "$2/prediction_results.txt"; cp gff "$2/output.gff3"'])
def test_step_fails_and_leaves_no_file_to_store(tmp_path, body):
    code, files = script_with(tmp_path, body)
    assert code != 0 and files == []


@pytest.mark.parametrize("fasta,torch", [
    ("", GOOD_GPU),                                                         # no proteins
    (FASTA, TORCH % (False, "return self")),                                # no GPU
    (FASTA, TORCH % (True, "raise RuntimeError('no kernel image')")),       # a card torch cannot use
    (FASTA, "raise ImportError('broken torch')"),
])
def test_step_stops_before_signalp(tmp_path, fasta, torch):
    code, files = script_with(tmp_path, 'touch ran; cp res "$2/prediction_results.txt"; cp gff "$2/output.gff3"', fasta, torch)
    assert code != 0 and files == [] and not (tmp_path / "ran").exists()


def test_signalp_gets_proteins_without_stops(tmp_path):
    body = 'cp signalp_in.faa seen; cp res "$2/prediction_results.txt"; cp gff "$2/output.gff3"'
    code, files = script_with(tmp_path, body, FASTA.replace("MKL", "MKL*").replace("MAA", "M*A*"))
    assert code == 0 and len(files) == 2
    assert (tmp_path / "seen").read_text() == FASTA.replace("MAA", "MXA")


def test_signalp_jobs_avoid_old_gpus():
    text = (NF / "conf/profile_BFD.config").read_text()
    block = text[text.index("withLabel: 'signalp'"):]
    opts = next(x for x in block.splitlines() if x.strip().startswith("clusterOptions"))
    assert opts.count("--gres=gpu:1") == opts.count("--constraint=gpu_latest") == 2
