#!/usr/bin/env python3
"""test_sample_tag.py -- bin/sample_tag.py reproduces the pipeline's <out> tag.

Usage: python3 nextflow/tests/test_sample_tag.py
Needs no DuckDB and no Nextflow.

Part 1 checks the port against every worked example in the Groovy source
(makeSampleTag/cleanStrain, modules/common/utils.nf).
Part 2 checks the <out> -> LOCUSTAG map: collisions are refused, empty keys
are skipped.
Part 3 is the one that matters: it compares the port against the <out> names
the pipeline has actually written to disk (genome_annotation/ directory names).
It is skipped when that tree is not reachable, so the test is still useful off
the cluster -- but on the cluster it is the real contract.
"""
import csv
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin"))
from sample_tag import clean_strain, make_sample_tag, out_to_locustag  # noqa: E402

# genome_annotation/ holds one directory per genome, named with the <out> tag.
# Entries that are not genome directories (bookkeeping files the predict stage
# writes beside them), excluded by name.
GENOME_ANNOTATION = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation"
SAMPLES_CSV = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/samples.csv"


class TestCleanStrain(unittest.TestCase):
    def test_groovy_examples(self):
        # Verbatim from the doc comment on cleanStrain() in utils.nf.
        self.assertEqual(clean_strain("Af293; CBS 101"), "Af293")
        self.assertEqual(clean_strain("T-34*"), "T-34")
        self.assertEqual(clean_strain("ABC*DEF"), "ABC-DEF")
        self.assertEqual(clean_strain("ARSEF * 2860"), "ARSEF-2860")

    def test_shell_metacharacter_becomes_space(self):
        # '&' in a STRAIN once truncated a downstream bash command (utils.nf,
        # 2026-09-17). cleanStrain leaves the run of spaces; makeSampleTag
        # collapses it, which is why the Groovy example shows one '_'.
        self.assertEqual(clean_strain("Kirika 4819 & Lumbsch F").split(), ["Kirika", "4819", "Lumbsch", "F"])
        self.assertEqual(make_sample_tag("Bulbothrix sp. DP-2024a", "Kirika 4819 & Lumbsch F"),
                         "Bulbothrix_sp._DP-2024a_Kirika_4819_Lumbsch_F")

    def test_quotes_and_colon(self):
        self.assertEqual(clean_strain("'CBS 101'"), "CBS 101")
        self.assertEqual(clean_strain("ATCC:1234"), "ATCC 1234")

    def test_empty(self):
        self.assertEqual(clean_strain(""), "")
        self.assertEqual(clean_strain(None), "")


class TestMakeSampleTag(unittest.TestCase):
    def test_groovy_examples(self):
        # Verbatim from the doc comment on makeSampleTag() in utils.nf.
        self.assertEqual(make_sample_tag("Saccharomyces cerevisiae", "CBS 1171"),
                         "Saccharomyces_cerevisiae_CBS_1171")
        self.assertEqual(make_sample_tag("Aspergillus fumigatus", "Af293; CBS 101"),
                         "Aspergillus_fumigatus_Af293")
        self.assertEqual(make_sample_tag("Fusarium oxysporum", ""), "Fusarium_oxysporum")
        self.assertEqual(make_sample_tag("Beauveria bassiana", "ARSEF 2860*"),
                         "Beauveria_bassiana_ARSEF_2860")

    def test_no_strain_keeps_species_alone(self):
        # The case that broke the first downstream reconstruction of this tag
        # (BFD_dashboard v_infernal_rfam_tagged, 2026-12-22): it required a
        # non-empty STRAIN and so dropped 155 of 4,745 scanned genomes.
        for species in ("Agaricus langei", "Sporothrix epigloea", "Cladonia squamosa"):
            tag = make_sample_tag(species, "")
            self.assertEqual(tag, species.replace(" ", "_"))
            self.assertEqual(make_sample_tag(species, None), tag)

    def test_dots_and_hyphens_are_kept(self):
        # The other half of that bug: a rule that replaces every character
        # outside [A-Za-z0-9_] mangles names the pipeline leaves alone.
        self.assertEqual(make_sample_tag("Penicillium cf. chrysogenum", "S-N-302-OC-P1"),
                         "Penicillium_cf._chrysogenum_S-N-302-OC-P1")
        self.assertEqual(make_sample_tag("Absidia glauca", "CBS 101.48"),
                         "Absidia_glauca_CBS_101.48")

    def test_separator_runs_collapse(self):
        self.assertEqual(make_sample_tag("Genus species", "A/B  C"), "Genus_species_A_B_C")
        # A trailing separator leaves a trailing '_': makeSampleTag does not
        # strip one, so neither may the port.
        self.assertEqual(make_sample_tag("Genus species", "X[1]?{2}"), "Genus_species_X_1_2_")


class TestOutToLocustag(unittest.TestCase):
    def write_samples(self, rows):
        fh = tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False, newline="")
        w = csv.DictWriter(fh, fieldnames=["LOCUSTAG", "SPECIES", "STRAIN"])
        w.writeheader()
        for r in rows:
            w.writerow(r)
        fh.close()
        self.addCleanup(os.unlink, fh.name)
        return fh.name

    def test_maps_rows(self):
        path = self.write_samples([
            {"LOCUSTAG": "F0A", "SPECIES": "Agaricus langei", "STRAIN": ""},
            {"LOCUSTAG": "F0B", "SPECIES": "Saccharomyces cerevisiae", "STRAIN": "CBS 1171"},
        ])
        self.assertEqual(out_to_locustag(path),
                         {"Agaricus_langei": "F0A", "Saccharomyces_cerevisiae_CBS_1171": "F0B"})

    def test_collision_is_refused(self):
        # Two rows, one tag: a table keyed on <out> cannot tell them apart, so
        # the merge must stop rather than attach one genome's hits to the other.
        path = self.write_samples([
            {"LOCUSTAG": "F0A", "SPECIES": "Genus species", "STRAIN": "A B"},
            {"LOCUSTAG": "F0B", "SPECIES": "Genus species", "STRAIN": "A/B"},
        ])
        with self.assertRaises(SystemExit) as cm:
            out_to_locustag(path)
        self.assertIn("more than one", str(cm.exception))

    def test_rows_without_a_locustag_are_skipped(self):
        path = self.write_samples([
            {"LOCUSTAG": "", "SPECIES": "Genus species", "STRAIN": "A"},
            {"LOCUSTAG": "F0A", "SPECIES": "Genus species", "STRAIN": "B"},
        ])
        self.assertEqual(out_to_locustag(path), {"Genus_species_B": "F0A"})


class TestAgainstWrittenNames(unittest.TestCase):
    """The port must reproduce the names Nextflow itself wrote."""

    def test_genome_annotation_dir_names(self):
        if not (os.path.isdir(GENOME_ANNOTATION) and os.path.isfile(SAMPLES_CSV)):
            self.skipTest(f"{GENOME_ANNOTATION} or {SAMPLES_CSV} not reachable")
        with os.scandir(GENOME_ANNOTATION) as it:
            on_disk = {e.name for e in it if e.is_dir() and not e.name.startswith("_")}
        produced = set(out_to_locustag(SAMPLES_CSV))
        with open(SAMPLES_CSV, newline="") as fh:
            current = {make_sample_tag(r.get("SPECIES"), r.get("STRAIN")) for r in csv.DictReader(fh)}
        # A directory may outlive its samples.csv row (strain replaced, genome
        # suppressed). Only names still in samples.csv are this port's business.
        missed = sorted((on_disk & current) - produced)
        self.assertEqual(missed, [], f"{len(missed)} <out> dir name(s) the port does not produce")
        # And the check must not be vacuous.
        self.assertGreater(len(on_disk & produced), 10000,
                           "too few matches: the ground-truth set looks wrong")


class TestTrnascanMergeKey(unittest.TestCase):
    """bin/merge_trnascan.py reads LOCUSTAG off the file name, not a split('.')."""

    GFF = ("##gff-version 3\n"
           "ctg1\ttRNAscan-SE\ttRNA\t100\t172\t.\t+\t.\tID=t1;product=tRNA-Ala;note=n\n")

    def run_merge(self, filename):
        import gzip as gz
        import shutil
        import subprocess
        bindir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin")
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp)
        gff = os.path.join(tmp, filename)
        with gz.open(gff, "wt") as fh:
            fh.write(self.GFF)
        manifest = os.path.join(tmp, "manifest.tsv")
        with open(manifest, "w") as fh:
            fh.write(f"{gff}\t0\t0\n")
        outfile = os.path.join(tmp, "trnascan.csv")
        subprocess.run([sys.executable, os.path.join(bindir, "merge_trnascan.py"),
                        "--manifest", manifest, "-o", outfile],
                       check=True, capture_output=True, text=True)
        with open(outfile, newline="") as fh:
            return list(csv.DictReader(fh))

    def test_locustag_filename_becomes_species_prefix(self):
        rows = self.run_merge("F0ABCDEF.trnascan.no-overlaps.gff3.gz")
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["species_prefix"], "F0ABCDEF")

    def test_a_dotted_name_is_not_truncated(self):
        # RUN_TRNASCAN now writes <LOCUSTAG>..., which has no dots. This guards
        # the parsing itself: the old split(".")[0] turned any dotted stem into
        # a prefix, which is how Absidia_glauca_CBS_101.48 became
        # Absidia_glauca_CBS_101 in the Infernal merge before 2026-11-06.
        rows = self.run_merge("Absidia_glauca_CBS_101.48.trnascan.no-overlaps.gff3.gz")
        self.assertEqual(rows[0]["species_prefix"], "Absidia_glauca_CBS_101.48")


if __name__ == "__main__":
    unittest.main(verbosity=2)
