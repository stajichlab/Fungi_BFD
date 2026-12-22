#!/usr/bin/env python3
"""test_merge_manifest.py -- MERGE_* steps read a manifest, never staged files.

Usage: python3 nextflow/tests/test_merge_manifest.py
Needs no DuckDB and no Nextflow. Part 1 tests bin/merge_manifest.py. Part 2 reads
the .nf files and fails when a merge module takes its per-genome files as a
path() input (see docs/ADDING_A_BFD_TOOL.md for why that crashes).
"""
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

NF = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(NF / "bin"))
from merge_manifest import read_manifest  # noqa: E402

# Merge modules with a reason to take something other than a manifest.
STAGED_OK = {
    "MERGE_SAMPLES": "one file, samples.csv",
    "MERGE_SWISSPROT": "one genome bucket per task (1/256 of the genomes)",
    "MERGE_SWISSPROT_GATHER": "at most 256 bucket files",
}


class ReadManifest(unittest.TestCase):
    def write(self, *lines):
        f = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
        f.write("".join(l + "\n" for l in lines))
        f.close()
        self.addCleanup(Path(f.name).unlink)
        return f.name

    def test_field_one_in_file_name_order(self):
        m = self.write("/r/00/F2.x.gz\t1\t9", "/r/ff/F1.x.gz\t2\t9")
        self.assertEqual(read_manifest(m), ["/r/ff/F1.x.gz", "/r/00/F2.x.gz"])

    def test_plain_list_and_suffix(self):
        m = self.write("/r/F1.a.gz", "/r/F1.b.gz", "")
        self.assertEqual(read_manifest(m, ".b.gz"), ["/r/F1.b.gz"])

    def test_same_file_name_twice_is_an_error(self):
        m = self.write("/r/00/F1.x.gz\t1\t9", "/r/ff/F1.x.gz\t1\t9")
        with self.assertRaises(SystemExit) as e:
            read_manifest(m)
        self.assertIn("listed twice", str(e.exception))

    def test_empty_is_an_error(self):
        with self.assertRaises(SystemExit):
            read_manifest(self.write(""))

    def test_scripts_need_exactly_one_input_kind(self):
        for tool in ("cazy_cgc", "deeptmhmm", "phobius", "trnascan", "deeploc", "antismash"):
            r = subprocess.run([sys.executable, str(NF / "bin" / f"merge_{tool}.py")],
                               capture_output=True, text=True)
            self.assertEqual(r.returncode, 2, tool)
            self.assertIn("--manifest", r.stderr, tool)


class Modules(unittest.TestCase):
    def modules(self):
        mods = sorted((NF / "modules" / "BFD").glob("MERGE_*/main.nf"))
        self.assertGreater(len(mods), 20)
        return [(m.parent.name, m.read_text()) for m in mods]

    def test_merge_inputs_are_manifests(self):
        for name, text in self.modules():
            if name in STAGED_OK:
                continue
            block = re.search(r"\n\s+input:\n(.*?)\n\s+output:", text, re.S).group(1)
            self.assertRegex(block, r"path\s*\(?\s*\w*manifest\b", f"{name}: no manifest input")
            self.assertNotRegex(block, r"path\s*\(?\s*['\"].*\*", f"{name}: stages files")
            for var in re.findall(r"path\s*\(?\s*(\w+)", block):
                self.assertTrue(var.endswith("manifest") or var == "samples",
                                f"{name}: input '{var}' is not a manifest; add it to STAGED_OK "
                                "only if the number of files per task is bounded")

    def test_merge_inputs_come_from_a_manifest_helper(self):
        wf = (NF / "subworkflows" / "local" / "BFD_FUNCTIONAL.nf").read_text()
        for name in re.findall(r"^\s+(MERGE_\w+)\(", wf, re.M):
            if name in STAGED_OK:
                continue
            args = re.search(rf"^\s+{name}\((.*?)\n", wf, re.M).group(1)
            if not args.strip():
                continue                         # call spans lines; nothing to check here
            # One-line call: MERGE_X(x_in) or MERGE_X(x_in, file(params.samples)).
            # Only the first argument is the merge input; a module that needs the
            # samplesheet too takes it as a second `path samples` (see
            # test_merge_inputs_are_manifests).
            parts = [p.strip() for p in args.strip().rstrip(")").split(",")]
            self.assertRegex(wf, rf"def {parts[0]} = .*mergeInput\(", f"{name}: {parts[0]}")
            for extra in parts[1:]:
                self.assertIn("params.samples", extra,
                              f"{name}: extra argument '{extra}' is not the samplesheet")
        self.assertEqual(len(re.findall(r"mergeFiles\(use_glob", wf)), 1,
                         "only MERGE_SWISSPROT may use mergeFiles(); use mergeInput()")


if __name__ == "__main__":
    unittest.main()
