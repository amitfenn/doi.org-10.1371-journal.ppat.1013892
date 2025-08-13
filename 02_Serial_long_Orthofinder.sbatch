#!/bin/bash
#Job specific variables
#SBATCH --job-name=Solanum_Orthofinder
#SBATCH -o /dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/%x.%j.%a.out 
#SBATCH -e /dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/%x.%j.%a.err
#SBATCH --chdir=/dss/dssfs03/pn57ba/pn57ba-dss-0001/computational-plant-biology/Solanum-Pangenomics/sol_pangenomics_downloads/protein_fastas

#This is where you allocate some of cluster specific parameters.
#---
#SBATCH --clusters=serial
#SBATCH --partition=serial_long
#SBATCH --ntasks=1    # Physical CPU count (max 96 for serial_std)
#SBATCH --cpus-per-task=20  # Logical CPU count (min 1- max 20 for serial_std)
#SBATCH --time=7-00:00:00     # Time limit (max 24 hours: 7-00:00:00)
#SBATCH --mem=120G        # Memory per node (max 96) default: 6.2 GiB per logical CPU core


source /dss/dsshome1/04/ge46ban4/miniconda3/etc/profile.d/conda.sh
conda activate TrrOrthofinderWorkshop
set -euo pipefail
START_TIME=$(date +%s)
cd /dss/dssfs03/pn57ba/pn57ba-dss-0001/computational-plant-biology/Solanum-Pangenomics/sol_pangenomics_downloads/protein_fastas
echo Current working directory: $(pwd)
# Run OrthoFinder and wait for it to complete
orthofinder -f ./ -o orthofinder_output/

# Check if OrthoFinder completed successfully
if [ $? -eq 0 ]; then
    echo "OrthoFinder completed successfully. Starting compression..."
    
    # Create results zip file
    echo "Compressing all OrthoFinder results..."
    cd orthofinder_output/
    zip -r ../orthofinder_results.zip ./*
    cd ..
    
    echo "Compression completed. Cleaning up temporary directory..."
    rm -rf orthofinder_output/
    
    echo "Results saved in orthofinder_results.zip"
    ls -lh orthofinder_results.zip
else
    echo "OrthoFinder failed to complete successfully!"
    exit 1
fi

# End time and summary
END_TIME=$(date +%s)
DURATION=$((END_TIME - START_TIME))
echo "=============================================="
echo "Job completed at $(date)"
echo "Total runtime: $DURATION seconds ($(($DURATION / 3600)) hours $(($DURATION % 3600 / 60)) minutes)"
echo "=============================================="