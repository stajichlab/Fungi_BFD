#!/usr/bin/env python3
"""merge_manifest.py -- read the input list of a MERGE_* step.

A MERGE_* process does not stage its per-genome input files. It gets one
manifest file, written by toManifest() in modules/common/utils.nf:

    <absolute path>\\t<mtime ms>\\t<size bytes>

and every merge script reads the files from their published location. Import
this module instead of parsing the manifest again:

    from merge_manifest import add_input_args, input_paths, read_manifest

Why: `path(files)` in a merge process makes Nextflow write one `ln -s` line per
file into nxf_stage() in .command.run. With 24,353 genomes x 2 files (48,706
lines) bash dumped core in that function (exit 139, MERGE_IDP, 2026-12-21).
See docs/ADDING_A_BFD_TOOL.md.

Order: file-name order, not path order. Files are named <LOCUSTAG>.<type>...
under sha1 bucket folders, so path order is hash order. File-name order writes
rows roughly sorted by genome, which keeps Parquet row-group statistics useful.

Duplicate file names are an error. Two files with one name are the same genome
stored twice (e.g. in an old and a new bucket), and would double its rows.
Staging gave this check for free ("input file name collision").
"""
import os
import sys


def name_order(paths):
    return sorted(paths, key=lambda p: (os.path.basename(p), p))


def check_unique_names(paths, source="input list"):
    seen, dups = {}, []
    for p in paths:
        n = os.path.basename(p)
        if n in seen:
            dups.append(f"{seen[n]} and {p}")
        else:
            seen[n] = p
    if dups:
        sys.exit(f"ERROR: {source}: {len(dups)} file name(s) listed twice; a genome would be "
                 "counted twice. First: " + "; ".join(dups[:3]))


def read_manifest(manifest, suffix=""):
    """Paths (TAB field 1) that end in suffix, in file-name order. Exits if none."""
    with open(manifest) as fh:
        paths = [line.rstrip("\n").split("\t")[0] for line in fh]
    paths = [p for p in paths if p and p.endswith(suffix)]
    if not paths:
        sys.exit(f"ERROR: no files in {manifest}" + (f" end with '{suffix}'" if suffix else ""))
    check_unique_names(paths, manifest)
    return name_order(paths)


def add_input_args(parser, dest, help_text):
    """Add the two ways to give inputs: FILE ... (by hand) or --manifest (pipeline)."""
    parser.add_argument(dest, nargs="*", help=help_text)
    parser.add_argument("--manifest", help="file list from toManifest(): path in TAB field 1. "
                        "Use it for many files: 24,000 paths do not fit on a command line")


def input_paths(parser, args, dest):
    files = getattr(args, dest)
    if bool(files) == bool(args.manifest):
        parser.error(f"give either {dest} or --manifest")
    if args.manifest:
        return read_manifest(args.manifest)
    check_unique_names(files)
    return name_order(files)
