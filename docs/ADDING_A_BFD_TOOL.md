# Adding a tool to the BFD pipeline

A tool has two halves. `RUN_<TOOL>` runs once per genome (or per batch of
genomes) and stores one result file per genome. `MERGE_<TOOL>` reads all of
those files and writes one Parquet table to `tables/`. Templates for both are in
[`docs/templates/bfd_tool/`](templates/bfd_tool/).

## The rule for merges

> **A `MERGE_*` process takes `path manifest`. It never takes the per-genome
> files as a `path` input.**

`nextflow/tests/test_merge_manifest.py` fails when a merge module breaks this
rule.

### Why a manifest

For `path(files)`, Nextflow links every input file into the work directory. It
writes one `ln -s` line per file into a bash function, `nxf_stage()`, in
`.command.run`. Bash overflows its stack when that function gets too long:

| lines in the function | `ulimit -s` 8 MB (our default) |
|---|---|
| 24,000 | works |
| 44,000 | segmentation fault, exit 139 |

(bash 4.4.20, synthetic function with lines like ours, 2026-12-21. With
`ulimit -s unlimited`, 97,000 lines work, so the stack is the cause. The exact
limit between 24,000 and 44,000 was not measured and depends on the line.)

`MERGE_IDP` hit this on 2026-12-21 with 24,353 genomes x 2 files = 48,706 lines.
The run still ended with exit 0, because the default `errorStrategy` ignores a
task after its third failure. **Check the log for `failed=` after a merge run.**

The same problem in a second form: do not put the file list on a command line.
24,000 absolute paths are over the 2 MB argument limit.

### What a manifest is

`toManifest()` in `modules/common/utils.nf` writes one line per file, sorted:

    <absolute path> TAB <mtime ms> TAB <size bytes>

The merge task reads the files from `results/function/`. Because mtime and size
are in the text, a changed result file changes the manifest, and `-resume` runs
the merge again.

Read it with `bin/merge_manifest.py`. The two generic drivers already do:

| your per-genome file | use |
|---|---|
| CSV with a header, table = the same columns | `bin/manifest_to_parquet.py --manifest` (example: `MERGE_IDP`) |
| anything DuckDB can parse with some SQL | `bin/duckdb_merge.py --sql --files` (example: `MERGE_KOFAM`) |
| needs real parsing in Python | your script with `add_input_args()` / `input_paths()` (example: `bin/merge_phobius.py`) |

`merge_manifest.py` stops when two files have the same name. That means one
genome is stored twice, for example in an old and a new bucket, and its rows
would be doubled. Delete the wrong copy; do not turn the check off.

### Do not merge while result files are being deleted

The manifest comes from a folder listing (`gatedGlobIn()`). If a file disappears
during the listing, Nextflow stops walking that folder. It writes only a DEBUG
line, `No such file or directory: ... -- Skipping visit`, and returns a short
list. On 2026-12-21 a merge that ran during a cleanup listed 10,357 of 18,080
Phobius files. `coverageCheck()` stops a loss of more than 10% of the genomes,
but not a smaller one. After a merge, check:

    grep -c "Skipping visit" .nextflow.log     # must be 0

`merge_if_stale` does not see deleted files. After a cleanup, use `force_merges`.

## Steps

Replace `mytool` everywhere. `6ca1349` (KOfam) is a complete example commit.

1. **Run module** `nextflow/modules/BFD/MYTOOL/main.nf`. Start from
   `RUN_MYTOOL.nf`. Output: `<outdir>/mytool/<bucket>/<LOCUSTAG>.mytool.tsv.gz`,
   compressed. If one genome takes only minutes, batch genomes to about 1-1.5 h
   per task, as `modules/BFD/TCDB/main.nf` does.
2. **Merge module** `nextflow/modules/BFD/MERGE_MYTOOL/main.nf` and
   `nextflow/sql/merge/mytool.sql`. Start from the templates.
   - Keep the `codeMd5([...])` line, and list every helper file the script calls.
     Nextflow does not hash them, so without it `-resume` reuses an old table
     after you change the SQL.
   - Keep `coverageCheck()`. It refuses a table with far fewer genomes than the
     table it replaces. It needs a `species_prefix` (or `LOCUSTAG`/`ASMID`) column.
3. **Wiring** in `nextflow/subworkflows/local/BFD_FUNCTIONAL.nf`:

   ```groovy
   include { RUN_MYTOOL   } from '../../modules/BFD/MYTOOL/main.nf'
   include { MERGE_MYTOOL } from '../../modules/BFD/MERGE_MYTOOL/main.nf'
   // main:
   def run_mytool = params.run_mytool.toBoolean()
   if (run_mytool)
       RUN_MYTOOL(staleGuard(proteins_ch, byLocustag('mytool', ['.mytool.tsv.gz'])))
   // inside if (!skip_merge):
   def mytool_glob = "mytool/**/*.mytool.tsv.gz"
   def mytool_in = !mergeWanted(run_mytool, 'MERGE_MYTOOL', params.outdir as String, [mytool_glob], ['mytool.parquet']) ? null
       : mergeInput(use_glob, run_mytool, run_mytool ? RUN_MYTOOL.out.results : null, mytool_glob, 'mytool')
   if (mytool_in) {
       MERGE_MYTOOL(mytool_in)
       merge_outs << MERGE_MYTOOL.out.parquet
   }
   ```

   - `mergeInput()` returns the manifest. Call it once per input file type.
   - Use `**/` in the glob: the files are one bucket folder down.
   - Add every Parquet output to `merge_outs`, or `BUILD_DUCKDB` can read a
     half-copied file.
4. **Config** `nextflow/conf/profile_BFD.config`: `run_mytool = false`, the
   tool's parameters, and a `withLabel: 'mytool'` block with measured cpus,
   memory and time. Load modules in the `script:` block, not in `beforeScript`.
5. **Schema** `nextflow/nextflow_schema.json`: an entry for each new parameter.
6. **Test profile** `nextflow/conf/test.config`: `run_mytool = true`, so the stub
   run covers it.
7. **Params files** `nextflow/param_files/`: add `run_mytool: false` to
   `params_merge_only.yaml`.
8. **Database view** `nextflow/bin/build_BFD_duckDB.sh`: a `mkview` line. A new
   table does not appear in `BFD.duckdb` without it.
9. **Docs**: how the settings were chosen and checked, in `nextflow/docs/`.

## Give every table the same genome key

Every BFD table must carry `species_prefix`, the samples.csv `LOCUSTAG`. That is
what joins a table to `species`, to the gene and protein tables, and to every
other tool's output. As of 2026-12-22 every table in BFD does, and an audit of
all 46 found none that resolved below 99.9% against `species.LOCUSTAG`.

**Name your tool's output `<LOCUSTAG>.<whatever>` and the merge gets the key for
free**, straight off the file name. Do that even for a genome-level tool, where
`meta.id` is the obvious handle: use `meta.locustag` in both the output name and
the `storeDir` bucket.

The alternative, naming output after `meta.id` (the `<out>` tag that
`genome_annotation/` uses), is a trap with two separate teeth.

**It gives the table a key nothing can join.** `<out>` is not `LOCUSTAG`, and
there is no way between them without samples.csv. A join on the normal key
returns zero rows and no error, so it reads as a clean negative result.
`infernal_rfam` shipped like that; the first consumer to work around it wrote
its own regexp for the tag and silently dropped 155 of 4,745 genomes.

**It duplicates genomes over time.** `<out>` is `makeSampleTag(SPECIES, STRAIN)`
— derived, not stable. A taxonomic rename rebuilds it, the next run writes a NEW
path, and the merge glob then reads the orphan alongside its replacement: two
copies of one genome in the table. CAZY reached 24 such pairs before moving to
LOCUSTAG buckets. A lookup map does not fix this — it hides it, by resolving
both copies to the same `species_prefix`.

If you inherit a tool that already names by `<out>`, migrate it rather than
mapping it. `storeDir` reuses output by file presence, so renaming the stored
files preserves every result and costs no recompute. Two worked examples:
`scripts/one-off/migrate_cazy_to_hash_buckets.py` and
`scripts/one-off/migrate_infernal_to_locustag.py`. Both default to `--dry-run`,
quarantine rather than delete, and must be applied together with the matching
module change — either alone points `storeDir` at an empty path and re-runs the
tool for every genome.

**Never rebuild the `<out>` tag by hand.** `make_sample_tag()` in
`scripts/create_samples_file.py` is the one Python port of the Groovy
`makeSampleTag()`/`cleanStrain()`; import it, as the migration scripts do. The
rule is fiddly in ways that are easy to miss: an empty `STRAIN` gives the
species name alone, and `.`, `-` and `:` are not treated like other
punctuation. `nextflow/tests/test_create_samples_file.py` checks that port
against the names the pipeline has actually written to `genome_annotation/`.

A merge that still cannot resolve a key should write `NULL`, not drop the row. A
result file whose genome has left samples.csv is worth keeping and worth seeing.

## Check it before you open a pull request

Run tests in `.nf_launch/<UNIQUE_NAME>/`, never in a production launch folder.

1. `python3 nextflow/tests/test_merge_manifest.py`, and
   `python3 -m pytest nextflow/tests/test_create_samples_file.py` if you touched
   anything to do with the genome key
2. `nextflow lint nextflow/modules/BFD/MERGE_MYTOOL/main.nf nextflow/subworkflows/local/BFD_FUNCTIONAL.nf`
3. A stub run (`-profile BFD,test -stub-run`). It tests the wiring with
   `merge_all = false`. It needs about 16 CPUs and 12 GB, since the real
   resource requests still apply; in a smaller allocation add a config with
   `process { withName: '.*' { cpus = 1; memory = '1.GB' } }`.
   Check your process in the task list afterwards -- a tool whose inputs the
   fixture cannot supply is skipped silently, and the run still says
   `[SUCCESS] failed=0`.
4. A real merge with `merge_all: true` on about 40 genomes copied to an isolated
   `--outdir`, with `--tables` in the same test folder. Count the rows yourself
   and compare them with the table.
5. In the log: `failed=0`, no `Skipping visit` in `.nextflow.log`, and the `merge filter: ... kept N of M files` line has
   the N you expect.

## Inputs that are not manifests

`MERGE_SWISSPROT` stages its files, because each task gets one hash bucket
(1/256 of the genomes). `MERGE_SWISSPROT_GATHER` takes those (at most 256)
bucket files. `MERGE_SAMPLES` takes one file. These are listed in `STAGED_OK` in
the test. Add a module there only when the number of files per task has a fixed,
small limit.
