#!/bin/sh
# Submits each NVT equilibration job, then queues the paired GCMC production
# job behind it with --dependency=afterok so it only starts once the restart
# file exists. If the equi job fails, the gcmc job stays pending until it's
# cancelled or the equi job is fixed and resubmitted.

base_dir="/pfs/10/work/st_ac139418-raspa_simulations/raspa_templates/RASPA3/simulations"

for run_dir in "$base_dir"/*/; do
    equi_dir="${run_dir}equi"
    gcmc_dir="${run_dir}gcmc"
    [ -d "$equi_dir" ] && [ -d "$gcmc_dir" ] || continue

    echo "Submitting $equi_dir"
    equi_jobid=$(cd "$equi_dir" && sbatch --parsable raspa.job)
    echo "  -> job $equi_jobid"

    echo "Submitting $gcmc_dir (dependency: afterok:$equi_jobid)"
    gcmc_jobid=$(cd "$gcmc_dir" && sbatch --parsable --dependency=afterok:"$equi_jobid" raspa.job)
    echo "  -> job $gcmc_jobid"
done
