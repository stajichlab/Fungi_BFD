#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 2 --mem 4gb --time 02:00:00 -p short
#SBATCH --job-name=tp_pilot_nf
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot/logs/pilot.%j.log
# usage: sbatch --export=ALL,PILOT_LIST=genomes_run1.tsv,TAG=run1 pilot_run.sh [extra nextflow args]
cd /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot
mkdir -p run_${TAG:-x}; cd run_${TAG:-x}
source /etc/profile.d/modules.sh
export PILOT_LIST=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot/${PILOT_LIST:?}
export NXF_OPTS="-Xms256m -Xmx2g"
nextflow run /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_wt_targetp/nextflow/targetp_store_test.nf -c /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_wt_targetp/nextflow/nextflow.config -profile BFD -c /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot/pilot.config ${EXTRA_CONFIG:+-c $EXTRA_CONFIG} \
    -w /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot/work_${TAG:-x} -with-trace /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/targetp_store_pilot/logs/trace.${TAG:-x}.txt -ansi-log false "$@"
