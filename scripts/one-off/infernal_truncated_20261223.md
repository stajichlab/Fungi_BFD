# Truncated Infernal scans found in the live store, 2026-12-23

The 14 files below, of 4,747 in
`Fungi_BFD_runs/results/function/infernal`, do not end with cmscan's final
`# [ok]` line. The scan did not finish, so the ncRNA inventory for these
genomes is partial.

`migrate_infernal_to_locustag.py` marks them `TRUNCATED` and moves them to
`infernal.superseded_<DATE>/TRUNCATED/` instead of migrating them. Nothing is
deleted. Emptying their `storeDir` path is what makes the next run redo the
scan.

| rows kept | size | genome (`<out>` name) | mtime |
|---:|---:|---|---|
| 1604 | 512K | Phakopsora_pachyrhizi_LA_Houma_15 | 2026-12-11 21:11 |
| 1604 | 512K | Phakopsora_pachyrhizi_GA_Moultrie_14.1 | 2026-12-11 05:06 |
| 1604 | 512K | Phakopsora_pachyrhizi_GA_GRIF_14 | 2026-12-09 00:24 |
| 510 | 512K | Batrachochytrium_salamandrivorans_AMFP13 | 2026-12-07 01:00 |
| 368 | 512K | Rhizopus_stolonifer_PRFJ02 | 2026-12-10 23:49 |
| 298 | 512K | Metschnikowia_zobellii | 2026-12-07 14:22 |
| 232 | 512K | Tricholoma_hemisulphureum | 2026-12-11 10:49 |
| 168 | 512K | Schizosaccharomyces_pombe_SZY5827 | 2026-12-08 15:02 |
| 168 | 512K | Schizosaccharomyces_pombe_SZY44 | 2026-12-08 21:57 |
| 166 | 512K | Schizosaccharomyces_pombe_SZY2047 | 2026-12-07 22:44 |
| 136 | 512K | Lentinula_edodes_XR1_hap1 | 2026-12-09 12:06 |
| 95 | 512 | Rhizopus_stolonifer | 2026-12-08 14:57 |
| 0 | 512 | Pyrenophora_teres_W1-1 | 2026-12-10 22:19 |
| 0 | 512 | Colletotrichum_brevisporum_C1 | 2026-12-07 22:59 |

## What the pattern says, and what it does not

- **Eleven are exactly 512K.** That is a block boundary, not a point a scan
  would stop at on its own. It points at a truncated write or copy into the
  store rather than cmscan being killed mid-search. The work directories are
  gone and the run wrote no trace file, so the cause is not established.
- **They are spread over the whole run**, 2026-12-07 to 2026-12-11, not
  clustered at its end. So this was a recurring failure at about 0.3%, not one
  kill event. The newest file in the store is among them, which is consistent
  with the run also ending there.
- **Row counts would not have caught them.** The median complete scan holds 217
  rows (sample of 40, range 54-1435). The three *Phakopsora* files hold 1,604
  each. Any "looks empty" check passes them.

These rows were already in `infernal_rfam.parquet`, contributing partial ncRNA
inventories for 14 genomes with nothing to mark them.

## Provenance

Found by reading every stored file and testing its last line, then reproduced
independently by `scan_complete()` in the migration script: both name the same
14 of 4,747, with no disagreement.

`RUN_INFERNAL` refuses to store a scan without `# [ok]` as of Fungi_BFD #152.
That guard cannot reach files already in the store; this list can.
