// Build the serialized KOfam database that RUN_KOFAM loads: one gzip pickle of the
// ko_list thresholds and the pyhmmer HMM objects, written by pykofamsearch's
// serialize_kofam_models inside params.kofam_sif.
//
// Why: reading the 25,884 per-KO .hmm files from /srv/projects/db takes about 11 min
// (about 30 files/s); the pickle loads in about 20 s (2026-12-21, EPYC 7713).
//
// The pickle holds pyhmmer objects, so it must be loaded by the same pyhmmer version
// that wrote it. Both steps use params.kofam_sif. The file name carries the KOfam
// release (the resolved directory name of params.kofam_db_dir), and storeDir builds it
// once per release. Rebuild it (delete the file) if the image's pyhmmer version changes.
process SETUP_KOFAM_DB {
    label 'kofam_setup'
    storeDir { params.kofam_pkl_dir }

    input:
        val(release)

    output:
        path("kofam_${release}.pkl.gz"), emit: pkl

    script:
    """
    set -euo pipefail
    module load apptainer
    DB=\$(readlink -f ${params.kofam_db_dir})
    test -s \$DB/ko_list && test -d \$DB/profiles
    apptainer exec --bind \${PWD}:\${PWD},\$DB:\$DB ${params.kofam_sif} \\
        serialize_kofam_models -d \$DB/profiles -k \$DB/ko_list -b kofam_${release}.pkl.gz.tmp.gz \\
        2> >(tr '\\r' '\\n' | grep -v '^Loading KOfam HMMs' >&2)
    mv kofam_${release}.pkl.gz.tmp.gz kofam_${release}.pkl.gz
    """

    stub:
    """
    touch kofam_${release}.pkl.gz
    """
}
