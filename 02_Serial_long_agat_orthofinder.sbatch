#!/bin/bash
#Job specific variables
#SBATCH --job-name=Solanum_agat_Orthofinder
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

START_TIME=$(date +%s)

# Echo all SLURM variables
echo "=============================================="
echo "SLURM JOB INFORMATION:"
echo "=============================================="
echo "JOB BASICS:"
echo "  Job ID: $SLURM_JOB_ID"
echo "  Job name: $SLURM_JOB_NAME"
echo "  Job array ID: $SLURM_ARRAY_JOB_ID"
echo "  Array task ID: $SLURM_ARRAY_TASK_ID"
echo "  Job user: $SLURM_JOB_USER"
echo "  Job account: $SLURM_JOB_ACCOUNT"

echo "SCHEDULING INFO:"
echo "  Submission time: $(squeue -j $SLURM_JOB_ID -o '%V' -h)"
echo "  Start time: $(squeue -j $SLURM_JOB_ID -o '%S' -h)"
echo "  Time limit: $SLURM_TIMELIMIT"

echo "RESOURCE ALLOCATION:"
echo "  Requested CPUs per task: $SLURM_CPUS_PER_TASK"
echo "  Allocated CPUs: $SLURM_JOB_CPUS_PER_NODE"
echo "  Requested tasks: $SLURM_NTASKS"
echo "  Requested nodes: $SLURM_JOB_NUM_NODES"
echo "  Allocated nodes: $SLURM_JOB_NODELIST"
echo "  Requested memory: $SLURM_MEM_PER_NODE MB"
echo "  Memory per CPU: $SLURM_MEM_PER_CPU MB"

echo "ENVIRONMENT INFO:"
echo "  Cluster name: $SLURM_CLUSTER_NAME"
echo "  Partition: $SLURM_JOB_PARTITION"
echo "  QOS: $SLURM_JOB_QOS"
echo "  Working directory: $SLURM_SUBMIT_DIR"
echo "  Current directory: $(pwd)"

echo "FILE I/O:"
echo "  STDOUT file: $SLURM_STDOUT_FILE"
echo "  STDERR file: $SLURM_STDERR_FILE"

echo "=========== RUNTIME ENVIRONMENT =============="
echo "CPU INFO:"
lscpu | grep -E 'Model name|Socket|Core|Thread|CPU\(s\)'

echo "MEMORY INFO:"
free -h

echo "AVAILABLE DISK SPACE:"
df -h $SLURM_SUBMIT_DIR

echo "LOADED MODULES:"
module list 2>&1
#----
source /dss/dsshome1/04/ge46ban4/miniconda3/etc/profile.d/conda.sh
conda activate TrrOrthofinderWorkshop
set -euo pipefail

# assuming that all tar files have been extracted in the ../agat/ directory. If not, please use code below to extract them.
# for i in *.genome_annotation.gz ; do j=$(tar --list -f $i | grep fasta$ |grep -vi cds | grep -vi proteins | grep -vi EDTA | grep -vi genes) ; k=$(tar --list -f $i | grep -vi fasta | grep -vi ".te."); tar -xvzf $i $j $k -C ./agat ; done &

echo "=============================================="
echo "STARTING PROTEIN FASTA GENERATION..."
echo "=============================================="

# Change to the directory containing the source files
cd ../agat/

echo "Processing FASTA and GFF files to generate protein sequences..."

for i in *.fasta; do
    # Extract base name (remove .fasta extension and any version numbers)
    base=$(echo $i | cut -d "_" -f 1 | cut -d "." -f1)
    
    # Find the corresponding GFF file
    gff_file=$(ls ${base}*genes*.gff* 2>/dev/null | head -1)
    
    if [ -n "$gff_file" ]; then
        echo "Processing $i with $gff_file"
        
        # Keep longest isoform
        agat_sp_keep_longest_isoform.pl -f "$gff_file" -o "${gff_file%.*}.longest_transcript.gff"
        
        # Extract protein sequences
        agat_sp_extract_sequences.pl -g "${gff_file%.*}.longest_transcript.gff" -f "$i" -p -o "../protein_fastas/${base}.fa"
        
        echo "  Generated protein file: ${base}.fa"
    else
        echo "Warning: No GFF file found for $i"
    fi
done

echo "Removing trailing asterisks from protein FASTA files..."
for file in *.fa; do
    awk '{gsub(/\*/, ""); print}' "$file" > "${file}.tmp" && mv "${file}.tmp" "$file"
done

echo "Protein FASTA generation completed!"
echo "Generated files:"
ls -la ../protein_fastas/*.fa

# Return to protein_fastas directory for OrthoFinder
cd ../protein_fastas/

echo "=============================================="
echo "STARTING ORTHOFINDER..."
echo "=============================================="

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