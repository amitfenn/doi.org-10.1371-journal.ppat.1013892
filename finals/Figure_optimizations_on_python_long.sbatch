#!/bin/bash
# Execute Jupyter notebook with all cells
#SBATCH --job-name=jupyter_execute
#SBATCH -o /dss/dsshome1/04/ge46ban4/slurm/%x.%j.out 
#SBATCH -e /dss/dsshome1/04/ge46ban4/slurm/%x.%j.err
#SBATCH --chdir=/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/finals
#SBATCH --clusters=serial
#SBATCH --partition=serial_std
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=0-06:00:00
#SBATCH --mem=32G
#SBATCH --get-user-env

# Start time tracking
START_TIME=$(date +%s)

echo "=============================================="
echo "JUPYTER NOTEBOOK EXECUTION JOB"
echo "=============================================="
echo "Job ID: $SLURM_JOB_ID"
echo "Job name: $SLURM_JOB_NAME"
echo "Start time: $(date)"
echo "Working directory: $(pwd)"
echo "Target notebook: Figure_optimizations_on_python_long.ipynb"
echo "=============================================="

# Best practice for conda in SLURM: source .bashrc and use eval
source ~/.bashrc

# Initialize conda for the current shell session
eval "$(conda shell.bash hook)"

# Activate your conda environment
conda activate TrrOrthofinderWorkshop

# Verify environment and kernel availability
echo "Active conda environment: $CONDA_DEFAULT_ENV"
echo "Python path: $(which python)"
echo "Available kernels:"
jupyter kernelspec list

# Execute the notebook with all cells (no timeout limit)
echo "Executing all cells in notebook (no timeout)..."
jupyter nbconvert \
    --to notebook \
    --execute \
    --inplace \
    --ExecutePreprocessor.timeout=None \
    --ExecutePreprocessor.kernel_name=python3 \
    /dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/finals/Figure_optimizations_on_python_long.ipynb

# Check if execution was successful
if [ $? -eq 0 ]; then
    echo "Notebook executed successfully!"
else
    echo "ERROR: Notebook execution failed!"
    exit 1
fi

# End time and summary
END_TIME=$(date +%s)
DURATION=$((END_TIME - START_TIME))
echo "=============================================="
echo "Job completed at $(date)"
echo "Total runtime: $DURATION seconds"
echo "=============================================="