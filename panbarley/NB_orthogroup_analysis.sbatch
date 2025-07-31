#!/bin/bash
#SBATCH --job-name=NB_analysis_streamlined_serial_std_commentedcm4.v1
#SBATCH -o /dss/dsshome1/04/ge46ban4/slurm/%x.%j.out 
#SBATCH -e /dss/dsshome1/04/ge46ban4/slurm/%x.%j.err
#SBATCH --chdir=/dss/dssfs03/tumdss/pn29su/pn29su-dss-0011/users/afenn

##SBATCH --clusters=cm4
##SBATCH --partition=cm4_std
##SBATCH --qos=cm4_std

#SBATCH --clusters=serial
#SBATCH --partition=serial_std
#SBATCH --mem=1G

#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --time=24:00:00
#SBATCH --get-user-env

# Record start time
START_TIME=$(date +%s)

# Activate conda environment
echo "Activating conda environment TrrOrthofinderWorkshop..."
source ~/.bashrc
conda activate TrrOrthofinderWorkshop

# Create output directory
OUTPUT_BASE="/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/nb_GeneExpansions-analysis_results"
DATE_DIR="${OUTPUT_BASE}/streamlined_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$DATE_DIR"

echo "Output directory: $DATE_DIR"
echo "Using $SLURM_CPUS_PER_TASK CPU cores for parallel processing"

# Create the streamlined Python script
cat > "${DATE_DIR}/streamlined_nb_analysis.py" << 'EOF'
import pandas as pd
import numpy as np
import statsmodels.api as sm
from statsmodels.discrete.discrete_model import NegativeBinomial
from statsmodels.stats.multitest import multipletests
from scipy.stats import mannwhitneyu, ttest_ind
import multiprocessing as mp
import os
import json
from datetime import datetime
import sys
import warnings
warnings.filterwarnings('ignore')

def load_species_groups(labels_file):
    """Load species group assignments from CSV file"""
    print(f"Loading species labels from: {labels_file}")
    
    labels_df = pd.read_csv(labels_file, header=None)
    species_names = labels_df.iloc[0].tolist()
    group_labels = labels_df.iloc[1].tolist()
    
    species_groups = {}
    for species, group in zip(species_names, group_labels):
        if group.lower() == 'outgroup':
            continue
        elif group.lower() == 'wild':
            species_groups[species] = 'Wild'
        elif group.lower() == 'domesticated':
            species_groups[species] = 'Domesticated'
    
    wild_count = sum(1 for g in species_groups.values() if g == 'Wild')
    dom_count = sum(1 for g in species_groups.values() if g == 'Domesticated')
    print(f"Loaded {len(species_groups)} species: {wild_count} wild, {dom_count} domesticated")
    
    return species_groups

def process_orthofinder_data(orthofinder_df, species_groups):
    """Convert OrthoFinder N0.tsv to copy number format"""
    metadata_cols = ['HOG', 'OG', 'Gene Tree Parent Clade']
    species_cols = [col for col in orthofinder_df.columns if col not in metadata_cols]
    valid_species = [col for col in species_cols if col in species_groups]
    
    print(f"Processing {len(valid_species)} species from labels file")
    
    cnv_data = []
    for _, row in orthofinder_df.iterrows():
        hog_id = row['HOG']
        for species in valid_species:
            genes = str(row[species])
            if pd.isna(row[species]) or genes == 'nan' or genes == '':
                copy_number = 0
            else:
                gene_list = [g.strip() for g in genes.split(',') if g.strip()]
                copy_number = len(gene_list)
            
            cnv_data.append({
                'Gene_ID': hog_id,
                'Species': species,
                'Copy_Number': copy_number,
                'Group': species_groups[species]
            })
    
    return pd.DataFrame(cnv_data)

def analyze_single_hog(gene_data, gene_id):
    """Comprehensive analysis of a single HOG"""
    gene_subset = gene_data[gene_data['Gene_ID'] == gene_id].copy()
    wild_data = gene_subset[gene_subset['Group'] == 'Wild']
    dom_data = gene_subset[gene_subset['Group'] == 'Domesticated']
    
    # Basic validation
    if len(wild_data) < 2 or len(dom_data) < 2:
        return {
            'gene_id': gene_id,
            'error': 'Insufficient data',
            'failed': True
        }
    
    wild_mean = wild_data['Copy_Number'].mean()
    dom_mean = dom_data['Copy_Number'].mean()
    fold_change = (wild_mean + 0.001) / (dom_mean + 0.001)
    
    # Statistical tests (with fallback hierarchy)
    best_result = None
    
    # 1. Try Negative Binomial first
    try:
        if len(gene_subset['Copy_Number'].unique()) > 1:
            gene_subset_work = gene_subset.copy()
            gene_subset_work['Group_coded'] = (gene_subset_work['Group'] == 'Wild').astype(int)
            y = gene_subset_work['Copy_Number'].values
            X = sm.add_constant(gene_subset_work['Group_coded'].values)
            
            nb_model = NegativeBinomial(y, X)
            nb_results = nb_model.fit(disp=False, maxiter=1000)
            
            if nb_results.mle_retvals['converged']:
                best_result = {
                    'test': 'negative_binomial',
                    'p_value': float(nb_results.pvalues[1]),
                    'confidence': 'high'
                }
    except:
        pass
    
    # 2. Fallback to Mann-Whitney U
    if best_result is None:
        try:
            mw_stat, mw_p = mannwhitneyu(wild_data['Copy_Number'], 
                                       dom_data['Copy_Number'], 
                                       alternative='two-sided')
            best_result = {
                'test': 'mann_whitney_u',
                'p_value': float(mw_p),
                'confidence': 'medium'
            }
        except:
            pass
    
    # 3. Final fallback to t-test
    if best_result is None:
        try:
            t_stat, t_p = ttest_ind(wild_data['Copy_Number'], 
                                  dom_data['Copy_Number'], 
                                  equal_var=False)
            best_result = {
                'test': 'welch_t_test',
                'p_value': float(t_p),
                'confidence': 'low'
            }
        except:
            pass
    
    # Return result
    if best_result is not None:
        return {
            'gene_id': gene_id,
            'wild_mean': float(wild_mean),
            'domesticated_mean': float(dom_mean),
            'fold_change': float(fold_change),
            'p_value': best_result['p_value'],
            'test_used': best_result['test'],
            'confidence': best_result['confidence'],
            'effect_direction': 'wild_enriched' if fold_change > 1 else 'domesticated_enriched',
            'total_wild': len(wild_data),
            'total_domesticated': len(dom_data),
            'significant_at_0.05': best_result['p_value'] < 0.05,
            'failed': False
        }
    else:
        return {
            'gene_id': gene_id,
            'wild_mean': float(wild_mean),
            'domesticated_mean': float(dom_mean),
            'fold_change': float(fold_change),
            'error': 'All statistical tests failed',
            'failed': True
        }

def worker_function(args):
    """Worker function for parallel processing"""
    gene_id, gene_data_subset = args
    return analyze_single_hog(gene_data_subset, gene_id)

def filter_hogs(cnv_data, min_total_copies=3, min_species_with_copies=2):
    """Filter HOGs based on minimum thresholds"""
    print(f"Filtering HOGs with criteria: min_total_copies >= {min_total_copies}, min_species_with_copies >= {min_species_with_copies}")
    
    hog_stats = cnv_data.groupby('Gene_ID').agg({
        'Copy_Number': ['sum', lambda x: (x > 0).sum()]
    })
    hog_stats.columns = ['Total_Copies', 'Species_With_Copies']
    
    pass_filter = (
        (hog_stats['Total_Copies'] >= min_total_copies) & 
        (hog_stats['Species_With_Copies'] >= min_species_with_copies)
    )
    
    filtered_hogs = hog_stats[pass_filter].index.tolist()
    
    print(f"HOGs before filtering: {len(hog_stats)}")
    print(f"HOGs after filtering: {len(filtered_hogs)}")
    
    filtered_data = cnv_data[cnv_data['Gene_ID'].isin(filtered_hogs)].copy()
    return filtered_data, filtered_hogs

def main():
    """Main analysis function"""
    output_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    n_cpus = int(os.environ.get('SLURM_CPUS_PER_TASK', mp.cpu_count()))
    
    # File paths
    n0_file = "/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/panbarley/BPGv2_N0.tsv"
    labels_file = "/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/panbarley/BPGv2_N0_labels.csv"
    
    print("="*60)
    print("GENE FAMILY EXPANSION ANALYSIS")
    print("="*60)
    print(f"N0 file: {n0_file}")
    print(f"Labels file: {labels_file}")
    print(f"Output directory: {output_dir}")
    print(f"Using {n_cpus} CPU cores")
    
    # Load data
    print("\n1. Loading species classifications...")
    species_groups = load_species_groups(labels_file)
    
    print("\n2. Loading OrthoFinder data...")
    n0 = pd.read_csv(n0_file, sep="\t")
    print(f"Loaded {len(n0)} HOGs")
    
    print("\n3. Converting to copy number format...")
    cnv_data = process_orthofinder_data(n0, species_groups)
    print(f"CNV data shape: {cnv_data.shape}")
    
    print("\n4. Filtering HOGs...")
    cnv_data_filtered, filtered_hogs = filter_hogs(cnv_data)
    print(f"HOGs for analysis: {len(filtered_hogs)}")
    
    if len(filtered_hogs) == 0:
        print("No HOGs remaining after filtering!")
        return
    
    print("\n5. Running statistical analysis...")
    gene_data_pairs = [(gene_id, cnv_data_filtered[cnv_data_filtered['Gene_ID'] == gene_id]) 
                       for gene_id in filtered_hogs]
    
    with mp.Pool(processes=n_cpus) as pool:
        results_list = pool.map(worker_function, gene_data_pairs)
    
    print("\n6. Processing results...")
    results_df = pd.DataFrame(results_list)
    valid_results = results_df[~results_df.get('failed', False)].copy()
    
    print(f"Total analyses: {len(results_df)}")
    print(f"Valid results: {len(valid_results)}")
    print(f"Failed analyses: {len(results_df) - len(valid_results)}")
    
    if len(valid_results) == 0:
        print("No valid results!")
        return
    
    # Multiple testing correction
    print("\n7. Multiple testing correction...")
    valid_p = ~valid_results['p_value'].isna()
    if valid_p.sum() > 0:
        _, p_adj_bh, _, _ = multipletests(valid_results.loc[valid_p, 'p_value'], method='fdr_bh')
        valid_results.loc[valid_p, 'p_adjusted_bh'] = p_adj_bh
    
    # Save results
    print("\n8. Saving results...")
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    
    # All results
    results_df.to_csv(f"{output_dir}/all_results_{timestamp}.csv", index=False)
    valid_results.to_csv(f"{output_dir}/valid_results_{timestamp}.csv", index=False)
    
    # Significant results
    significant_05 = valid_results[valid_results['p_value'] < 0.05].copy()
    if len(significant_05) > 0:
        significant_05_sorted = significant_05.sort_values('p_value')
        significant_05_sorted.to_csv(f"{output_dir}/significant_p005_{timestamp}.csv", index=False)
        
        # Effect direction splits
        wild_enriched = significant_05[significant_05['fold_change'] > 1].copy()
        dom_enriched = significant_05[significant_05['fold_change'] < 1].copy()
        
        if len(wild_enriched) > 0:
            wild_enriched.sort_values('fold_change', ascending=False).to_csv(
                f"{output_dir}/wild_enriched_{timestamp}.csv", index=False)
        
        if len(dom_enriched) > 0:
            dom_enriched.sort_values('fold_change', ascending=True).to_csv(
                f"{output_dir}/domesticated_enriched_{timestamp}.csv", index=False)
    
    # Summary
    summary = {
        'analysis_completed': datetime.now().isoformat(),
        'species_analyzed': len(species_groups),
        'hogs_analyzed': len(filtered_hogs),
        'valid_results': len(valid_results),
        'significant_p005': len(significant_05) if len(significant_05) > 0 else 0,
        'wild_enriched': len(wild_enriched) if len(significant_05) > 0 else 0,
        'domesticated_enriched': len(dom_enriched) if len(significant_05) > 0 else 0
    }
    
    with open(f"{output_dir}/summary_{timestamp}.json", 'w') as f:
        json.dump(summary, f, indent=2)
    
    print("\n" + "="*60)
    print("ANALYSIS COMPLETE")
    print("="*60)
    print(f"Valid results: {len(valid_results)}")
    print(f"Significant (p<0.05): {len(significant_05) if len(significant_05) > 0 else 0}")
    if len(significant_05) > 0:
        print(f"Wild-enriched: {len(wild_enriched)}")
        print(f"Domesticated-enriched: {len(dom_enriched)}")
    print(f"\nResults saved in: {output_dir}")

if __name__ == "__main__":
    main()
EOF

# Run the streamlined analysis
echo "Starting streamlined analysis..."
python "${DATE_DIR}/streamlined_nb_analysis.py" "$DATE_DIR"

# Create summary
END_TIME=$(date +%s)
DURATION=$((END_TIME - START_TIME))

echo ""
echo "=================================================="
echo "STREAMLINED ANALYSIS COMPLETED"
echo "=================================================="
echo "Runtime: $DURATION seconds ($((DURATION / 60)) minutes)"
echo "Results in: $DATE_DIR"
echo ""
echo "Key output files:"
echo "- significant_p005_*.csv (significant results)"
echo "- wild_enriched_*.csv (wild-enriched HOGs)"
echo "- domesticated_enriched_*.csv (domesticated-enriched HOGs)"
echo "- summary_*.json (analysis summary)"
echo "=================================================="