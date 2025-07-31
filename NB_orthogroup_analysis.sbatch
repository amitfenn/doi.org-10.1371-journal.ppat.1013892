#!/bin/bash
#Job specific variables
#SBATCH --job-name=NB_comprehensive_analysis
#SBATCH -o /dss/dsshome1/04/ge46ban4/slurm/%x.%j.out 
#SBATCH -e /dss/dsshome1/04/ge46ban4/slurm/%x.%j.err
#SBATCH --chdir=/dss/dssfs03/tumdss/pn29su/pn29su-dss-0011/users/afenn
#This is where you allocate some of cluster specific parameters.
#---
#SBATCH --clusters=cm4
#SBATCH --partition=cm4_tiny
##SBATCH --qos=cm4_tiny
# Cluster specific Resources:
#---
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --time=2:00:00
#SBATCH --get-user-env

# Record start time
START_TIME=$(date +%s)

# Activate conda environment
echo "Activating conda environment TrrOrthofinderWorkshop..."
source ~/.bashrc
conda activate TrrOrthofinderWorkshop

# Create output directory with date
OUTPUT_BASE="/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/nb_GeneExpansions-analysis_results"
DATE_DIR="${OUTPUT_BASE}/comprehensive_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$DATE_DIR"
mkdir -p "$DATE_DIR/intermediates"
mkdir -p "$DATE_DIR/logs"

echo "Output directory: $DATE_DIR"
echo "Using $SLURM_CPUS_PER_TASK CPU cores for parallel processing"

# Create the comprehensive Python script
cat > "${DATE_DIR}/comprehensive_nb_analysis.py" << 'EOF'
import pandas as pd
import numpy as np
import statsmodels.api as sm
from statsmodels.discrete.discrete_model import NegativeBinomial
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from scipy.stats import mannwhitneyu, ttest_ind
from sklearn.utils import resample
import warnings
import multiprocessing as mp
import os
import pickle
import json
from datetime import datetime
import sys
import traceback
from pathlib import Path

warnings.filterwarnings('ignore')

def setup_logging(output_dir):
    """Setup logging directories and files"""
    log_dir = Path(output_dir) / "logs"
    intermediate_dir = Path(output_dir) / "intermediates"
    
    log_dir.mkdir(exist_ok=True)
    intermediate_dir.mkdir(exist_ok=True)
    
    return log_dir, intermediate_dir

def load_species_groups(labels_file):
    """
    Load species group assignments from the CSV file
    """
    print(f"Loading species labels from: {labels_file}")
    
    # Read the CSV file
    labels_df = pd.read_csv(labels_file, header=None)
    
    # First row contains species names, second row contains group labels
    species_names = labels_df.iloc[0].tolist()
    group_labels = labels_df.iloc[1].tolist()
    
    # Create the species_groups dictionary
    species_groups = {}
    for species, group in zip(species_names, group_labels):
        # Skip outgroup species
        if group.lower() == 'outgroup':
            continue
        
        # Standardize group names
        if group.lower() == 'wild':
            species_groups[species] = 'Wild'
        elif group.lower() == 'domesticated':
            species_groups[species] = 'Domesticated'
        else:
            print(f"Warning: Unknown group '{group}' for species '{species}', skipping...")
    
    print(f"Loaded {len(species_groups)} species:")
    wild_count = sum(1 for g in species_groups.values() if g == 'Wild')
    dom_count = sum(1 for g in species_groups.values() if g == 'Domesticated')
    print(f"  - Wild: {wild_count} species")
    print(f"  - Domesticated: {dom_count} species")
    
    return species_groups

def process_orthofinder_data(orthofinder_df, species_groups):
    """
    Convert OrthoFinder N0.tsv data to copy number format for statistical analysis
    """
    # Get species columns (exclude metadata)
    metadata_cols = ['HOG', 'OG', 'Gene Tree Parent Clade']
    species_cols = [col for col in orthofinder_df.columns if col not in metadata_cols]
    
    # Filter to only include species that are in our species_groups
    valid_species = [col for col in species_cols if col in species_groups]
    excluded_species = [col for col in species_cols if col not in species_groups]
    
    if excluded_species:
        print(f"Excluding {len(excluded_species)} species not in labels file: {excluded_species}")
    
    print(f"Processing {len(valid_species)} species from labels file")
    
    cnv_data = []
    
    for _, row in orthofinder_df.iterrows():
        hog_id = row['HOG']
        
        for species in valid_species:
            # Count genes for this species in this HOG
            genes = str(row[species])
            if pd.isna(row[species]) or genes == 'nan' or genes == '':
                copy_number = 0
            else:
                gene_list = [g.strip() for g in genes.split(',') if g.strip()]
                copy_number = len(gene_list)
            
            # Get species group
            group = species_groups[species]
            
            cnv_data.append({
                'Gene_ID': hog_id,
                'Species': species,
                'Copy_Number': copy_number,
                'Group': group
            })
    
    return pd.DataFrame(cnv_data)

def analyze_single_hog_comprehensive(gene_data, gene_id, log_dir):
    """
    Comprehensive analysis of a single HOG with detailed logging
    """
    log_file = log_dir / f"{gene_id}_analysis.json"
    
    # Initialize results dictionary
    result = {
        'Gene_ID': gene_id,
        'timestamp': datetime.now().isoformat(),
        'analysis_steps': [],
        'final_result': {}
    }
    
    try:
        # Step 1: Data preparation
        gene_subset = gene_data[gene_data['Gene_ID'] == gene_id].copy()
        wild_data = gene_subset[gene_subset['Group'] == 'Wild']
        dom_data = gene_subset[gene_subset['Group'] == 'Domesticated']
        
        # Log basic statistics
        basic_stats = {
            'step': 'data_preparation',
            'total_observations': len(gene_subset),
            'wild_observations': len(wild_data),
            'domesticated_observations': len(dom_data),
            'wild_copy_numbers': wild_data['Copy_Number'].tolist(),
            'domesticated_copy_numbers': dom_data['Copy_Number'].tolist(),
            'wild_mean': wild_data['Copy_Number'].mean(),
            'domesticated_mean': dom_data['Copy_Number'].mean(),
            'wild_std': wild_data['Copy_Number'].std(),
            'domesticated_std': dom_data['Copy_Number'].std(),
            'wild_zeros': (wild_data['Copy_Number'] == 0).sum(),
            'domesticated_zeros': (dom_data['Copy_Number'] == 0).sum(),
            'overall_variance': gene_subset['Copy_Number'].var(),
            'unique_values': sorted(gene_subset['Copy_Number'].unique().tolist())
        }
        result['analysis_steps'].append(basic_stats)
        
        # Step 2: Statistical tests
        statistical_tests = {
            'step': 'statistical_tests',
            'tests_performed': []
        }
        
        # Mann-Whitney U Test
        try:
            if len(wild_data) > 0 and len(dom_data) > 0:
                mw_stat, mw_p = mannwhitneyu(wild_data['Copy_Number'], 
                                           dom_data['Copy_Number'], 
                                           alternative='two-sided')
                mw_result = {
                    'test': 'mann_whitney_u',
                    'statistic': float(mw_stat),
                    'p_value': float(mw_p),
                    'success': True
                }
            else:
                mw_result = {
                    'test': 'mann_whitney_u',
                    'error': 'Insufficient data for one or both groups',
                    'success': False
                }
        except Exception as e:
            mw_result = {
                'test': 'mann_whitney_u',
                'error': str(e),
                'success': False
            }
        statistical_tests['tests_performed'].append(mw_result)
        
        # T-test
        try:
            if len(wild_data) > 1 and len(dom_data) > 1:
                t_stat, t_p = ttest_ind(wild_data['Copy_Number'], 
                                      dom_data['Copy_Number'], 
                                      equal_var=False)
                t_result = {
                    'test': 'welch_t_test',
                    'statistic': float(t_stat),
                    'p_value': float(t_p),
                    'success': True
                }
            else:
                t_result = {
                    'test': 'welch_t_test',
                    'error': 'Insufficient data for t-test',
                    'success': False
                }
        except Exception as e:
            t_result = {
                'test': 'welch_t_test',
                'error': str(e),
                'success': False
            }
        statistical_tests['tests_performed'].append(t_result)
        
        # Negative Binomial Test
        nb_result = run_negative_binomial_test(gene_subset, gene_id)
        statistical_tests['tests_performed'].append(nb_result)
        
        result['analysis_steps'].append(statistical_tests)
        
        # Step 3: Effect size calculations
        effect_sizes = {
            'step': 'effect_sizes',
            'calculations': []
        }
        
        # Fold change
        wild_mean = wild_data['Copy_Number'].mean() if len(wild_data) > 0 else 0
        dom_mean = dom_data['Copy_Number'].mean() if len(dom_data) > 0 else 0
        fold_change = (wild_mean + 0.001) / (dom_mean + 0.001)
        
        effect_sizes['calculations'].append({
            'metric': 'fold_change',
            'value': float(fold_change),
            'interpretation': 'wild_enriched' if fold_change > 1 else 'domesticated_enriched'
        })
        
        # Cohen's d (effect size)
        try:
            if len(wild_data) > 1 and len(dom_data) > 1:
                pooled_std = np.sqrt(((len(wild_data) - 1) * wild_data['Copy_Number'].var() + 
                                    (len(dom_data) - 1) * dom_data['Copy_Number'].var()) / 
                                   (len(wild_data) + len(dom_data) - 2))
                cohens_d = (wild_mean - dom_mean) / pooled_std if pooled_std > 0 else 0
                effect_sizes['calculations'].append({
                    'metric': 'cohens_d',
                    'value': float(cohens_d),
                    'interpretation': 'large' if abs(cohens_d) > 0.8 else 'medium' if abs(cohens_d) > 0.5 else 'small'
                })
        except:
            pass
        
        result['analysis_steps'].append(effect_sizes)
        
        # Step 4: Final recommendation
        recommendation = {
            'step': 'recommendation',
            'best_test': None,
            'recommended_p_value': None,
            'confidence': 'low'
        }
        
        # Choose best statistical test
        valid_tests = [test for test in statistical_tests['tests_performed'] if test.get('success', False)]
        if valid_tests:
            # Prefer negative binomial if it worked, otherwise Mann-Whitney
            if any(test['test'] == 'negative_binomial' for test in valid_tests):
                best_test = next(test for test in valid_tests if test['test'] == 'negative_binomial')
                recommendation['confidence'] = 'high'
            elif any(test['test'] == 'mann_whitney_u' for test in valid_tests):
                best_test = next(test for test in valid_tests if test['test'] == 'mann_whitney_u')
                recommendation['confidence'] = 'medium'
            else:
                best_test = valid_tests[0]
                recommendation['confidence'] = 'low'
            
            recommendation['best_test'] = best_test['test']
            recommendation['recommended_p_value'] = best_test['p_value']
        
        result['analysis_steps'].append(recommendation)
        
        # Final result summary
        result['final_result'] = {
            'gene_id': gene_id,
            'wild_mean': float(wild_mean),
            'domesticated_mean': float(dom_mean),
            'fold_change': float(fold_change),
            'p_value': recommendation.get('recommended_p_value'),
            'test_used': recommendation.get('best_test'),
            'confidence': recommendation.get('confidence'),
            'effect_direction': 'wild_enriched' if fold_change > 1 else 'domesticated_enriched',
            'wild_zeros': int((wild_data['Copy_Number'] == 0).sum()),
            'domesticated_zeros': int((dom_data['Copy_Number'] == 0).sum()),
            'total_wild': len(wild_data),
            'total_domesticated': len(dom_data),
            'significant_at_0.05': recommendation.get('recommended_p_value', 1) < 0.05 if recommendation.get('recommended_p_value') is not None else False
        }
        
    except Exception as e:
        result['analysis_steps'].append({
            'step': 'error',
            'error_message': str(e),
            'traceback': traceback.format_exc()
        })
        result['final_result'] = {
            'gene_id': gene_id,
            'error': str(e),
            'failed': True
        }
    
    # Write detailed log
    with open(log_file, 'w') as f:
        json.dump(result, f, indent=2, default=str)
    
    return result['final_result']

def run_negative_binomial_test(gene_subset, gene_id):
    """
    Run negative binomial regression with detailed error reporting
    """
    nb_result = {
        'test': 'negative_binomial',
        'success': False,
        'details': {}
    }
    
    try:
        # Check data requirements
        if len(gene_subset['Copy_Number'].unique()) == 1:
            nb_result['error'] = 'No variation in copy numbers'
            return nb_result
        
        if (gene_subset['Copy_Number'] == 0).all():
            nb_result['error'] = 'All copy numbers are zero'
            return nb_result
        
        # Prepare data
        gene_subset_work = gene_subset.copy()
        gene_subset_work['Group_coded'] = (gene_subset_work['Group'] == 'Wild').astype(int)
        y = gene_subset_work['Copy_Number'].values
        X = sm.add_constant(gene_subset_work['Group_coded'].values)
        
        # Fit model
        nb_model = NegativeBinomial(y, X)
        nb_results = nb_model.fit(disp=False, maxiter=1000)
        
        if nb_results.mle_retvals['converged']:
            nb_result.update({
                'success': True,
                'coefficient': float(nb_results.params[1]),
                'std_error': float(nb_results.bse[1]),
                'p_value': float(nb_results.pvalues[1]),
                'log_likelihood': float(nb_results.llf),
                'aic': float(nb_results.aic),
                'converged': True
            })
        else:
            nb_result['error'] = 'Model did not converge'
            
    except Exception as e:
        nb_result['error'] = str(e)
    
    return nb_result

def worker_function(args):
    """Worker function for parallel processing"""
    gene_id, gene_data_subset, log_dir = args
    return analyze_single_hog_comprehensive(gene_data_subset, gene_id, log_dir)

def filter_hogs_with_logging(cnv_data, output_dir, min_total_copies=3, min_species_with_copies=2):
    """Filter HOGs with detailed logging"""
    print(f"=== FILTERING HOGs ===")
    print(f"Criteria: min_total_copies >= {min_total_copies}, min_species_with_copies >= {min_species_with_copies}")
    
    hog_stats = cnv_data.groupby('Gene_ID').agg({
        'Copy_Number': ['sum', lambda x: (x > 0).sum(), 'mean', 'std', 'max']
    }).round(4)
    hog_stats.columns = ['Total_Copies', 'Species_With_Copies', 'Mean_Copies', 'Std_Copies', 'Max_Copies']
    
    # Save pre-filtering statistics
    hog_stats.to_csv(f"{output_dir}/hog_statistics_prefiltering.csv")
    
    # Apply filters
    pass_filter = (
        (hog_stats['Total_Copies'] >= min_total_copies) & 
        (hog_stats['Species_With_Copies'] >= min_species_with_copies)
    )
    
    filtered_hogs = hog_stats[pass_filter].index.tolist()
    excluded_hogs = hog_stats[~pass_filter].index.tolist()
    
    print(f"HOGs before filtering: {len(hog_stats)}")
    print(f"HOGs after filtering: {len(filtered_hogs)}")
    print(f"HOGs excluded: {len(excluded_hogs)}")
    print(f"Reduction: {100 * (1 - len(filtered_hogs)/len(hog_stats)):.1f}%")
    
    # Save filtering results
    filtering_summary = {
        'total_hogs_input': len(hog_stats),
        'hogs_passed_filter': len(filtered_hogs),
        'hogs_excluded': len(excluded_hogs),
        'filter_criteria': {
            'min_total_copies': min_total_copies,
            'min_species_with_copies': min_species_with_copies
        },
        'excluded_hog_ids': excluded_hogs,
        'passed_hog_ids': filtered_hogs
    }
    
    with open(f"{output_dir}/filtering_summary.json", 'w') as f:
        json.dump(filtering_summary, f, indent=2)
    
    # Filter the data
    filtered_data = cnv_data[cnv_data['Gene_ID'].isin(filtered_hogs)].copy()
    
    return filtered_data, filtered_hogs

def analyze_zero_inflation_detailed(cnv_data, output_dir):
    """Detailed zero-inflation analysis"""
    print("=== ZERO-INFLATION ANALYSIS ===")
    
    # Overall statistics
    total_observations = len(cnv_data)
    total_zeros = (cnv_data['Copy_Number'] == 0).sum()
    zero_rate = total_zeros / total_observations
    
    print(f"Overall zero rate: {zero_rate:.3f} ({total_zeros}/{total_observations})")
    
    # By group
    group_stats = cnv_data.groupby('Group')['Copy_Number'].agg([
        'count', 
        lambda x: (x == 0).sum(),
        lambda x: (x == 0).sum() / len(x),
        'mean',
        'std',
        'min',
        'max',
        lambda x: np.percentile(x, 25),
        lambda x: np.percentile(x, 50),
        lambda x: np.percentile(x, 75)
    ]).round(4)
    group_stats.columns = ['Total', 'Zeros', 'Zero_Rate', 'Mean', 'Std', 'Min', 'Max', 'Q25', 'Median', 'Q75']
    
    print("By group:")
    print(group_stats)
    
    # By HOG
    hog_zero_stats = cnv_data.groupby('Gene_ID')['Copy_Number'].agg([
        lambda x: (x == 0).sum() / len(x),
        'mean',
        'std'
    ]).round(4)
    hog_zero_stats.columns = ['Zero_Rate', 'Mean', 'Std']
    
    # Save detailed statistics
    group_stats.to_csv(f"{output_dir}/zero_inflation_by_group.csv")
    hog_zero_stats.to_csv(f"{output_dir}/zero_inflation_by_hog.csv")
    
    return group_stats, hog_zero_stats
# Add this improved validation and error handling to your comprehensive script

def validate_input_files(n0_file, labels_file):
    """
    Validate input files and check compatibility
    """
    print("=== VALIDATING INPUT FILES ===")
    
    # Check if files exist
    if not os.path.exists(n0_file):
        raise FileNotFoundError(f"N0 file not found: {n0_file}")
    if not os.path.exists(labels_file):
        raise FileNotFoundError(f"Labels file not found: {labels_file}")
    
    print(f"✓ Both input files exist")
    
    # Load and examine N0 file structure
    try:
        n0_sample = pd.read_csv(n0_file, sep="\t", nrows=5)
        print(f"✓ N0 file is readable")
        print(f"  - Shape (sample): {n0_sample.shape}")
        print(f"  - Columns: {list(n0_sample.columns)}")
        
        # Identify species columns
        metadata_cols = ['HOG', 'OG', 'Gene Tree Parent Clade']
        n0_species_cols = [col for col in n0_sample.columns if col not in metadata_cols]
        print(f"  - Species columns detected: {len(n0_species_cols)}")
        print(f"  - Species: {n0_species_cols}")
        
    except Exception as e:
        raise ValueError(f"Error reading N0 file: {e}")
    
    # Load and examine labels file
    try:
        labels_df = pd.read_csv(labels_file, header=None)
        if len(labels_df) < 2:
            raise ValueError("Labels file must have at least 2 rows")
        
        labels_species = labels_df.iloc[0].tolist()
        labels_groups = labels_df.iloc[1].tolist()
        
        print(f"✓ Labels file is readable")
        print(f"  - Species in labels: {len(labels_species)}")
        print(f"  - Groups: {set(labels_groups)}")
        
    except Exception as e:
        raise ValueError(f"Error reading labels file: {e}")
    
    # Check overlap between N0 and labels
    n0_species_set = set(n0_species_cols)
    labels_species_set = set(labels_species)
    
    overlap = n0_species_set.intersection(labels_species_set)
    n0_only = n0_species_set - labels_species_set
    labels_only = labels_species_set - n0_species_set
    
    print(f"\n=== SPECIES OVERLAP ANALYSIS ===")
    print(f"Species in both files: {len(overlap)}")
    print(f"Species only in N0: {len(n0_only)} - {list(n0_only)}")
    print(f"Species only in labels: {len(labels_only)} - {list(labels_only)}")
    
    if len(overlap) < 4:
        raise ValueError(f"Insufficient species overlap ({len(overlap)}). Need at least 4 species for meaningful analysis.")
    
    # Check group representation in overlapping species
    overlap_groups = {}
    for species, group in zip(labels_species, labels_groups):
        if species in overlap:
            if group.lower() != 'outgroup':  # Skip outgroups
                overlap_groups[species] = group.lower()
    
    wild_in_overlap = sum(1 for g in overlap_groups.values() if g == 'wild')
    dom_in_overlap = sum(1 for g in overlap_groups.values() if g == 'domesticated')
    
    print(f"\nIn overlapping species:")
    print(f"  - Wild: {wild_in_overlap}")
    print(f"  - Domesticated: {dom_in_overlap}")
    
    if wild_in_overlap < 2:
        raise ValueError(f"Insufficient wild species in overlap ({wild_in_overlap}). Need at least 2.")
    if dom_in_overlap < 2:
        raise ValueError(f"Insufficient domesticated species in overlap ({dom_in_overlap}). Need at least 2.")
    
    print(f"✓ Validation passed: {wild_in_overlap} wild, {dom_in_overlap} domesticated species available")
    
    return {
        'n0_species': n0_species_cols,
        'labels_species': labels_species,
        'overlap_species': list(overlap),
        'wild_count': wild_in_overlap,
        'domesticated_count': dom_in_overlap,
        'excluded_from_n0': list(n0_only),
        'excluded_from_labels': list(labels_only)
    }

def load_species_groups_robust(labels_file, validation_info=None):
    """
    Robust species group loading with validation
    """
    print(f"Loading species labels from: {labels_file}")
    
    # Read the CSV file
    labels_df = pd.read_csv(labels_file, header=None)
    
    # First row contains species names, second row contains group labels
    species_names = labels_df.iloc[0].tolist()
    group_labels = labels_df.iloc[1].tolist()
    
    # Create the species_groups dictionary
    species_groups = {}
    excluded_count = 0
    
    for species, group in zip(species_names, group_labels):
        # Skip outgroup species
        if group.lower() == 'outgroup':
            excluded_count += 1
            continue
        
        # Only include species that are in the N0 file (if validation info provided)
        if validation_info and species not in validation_info['overlap_species']:
            excluded_count += 1
            continue
        
        # Standardize group names
        if group.lower() == 'wild':
            species_groups[species] = 'Wild'
        elif group.lower() == 'domesticated':
            species_groups[species] = 'Domesticated'
        else:
            print(f"Warning: Unknown group '{group}' for species '{species}', skipping...")
            excluded_count += 1
    
    wild_count = sum(1 for g in species_groups.values() if g == 'Wild')
    dom_count = sum(1 for g in species_groups.values() if g == 'Domesticated')
    
    print(f"Loaded {len(species_groups)} species (excluded {excluded_count}):")
    print(f"  - Wild: {wild_count} species")
    print(f"  - Domesticated: {dom_count} species")
    
    # Final validation
    if wild_count < 2 or dom_count < 2:
        raise ValueError(f"Insufficient species after filtering: Wild={wild_count}, Domesticated={dom_count}")
    
    return species_groups

def analyze_single_hog_robust(gene_data, gene_id, log_dir, min_group_size=2):
    """
    Robust single HOG analysis with better error handling
    """
    log_file = log_dir / f"{gene_id}_analysis.json"
    
    # Initialize results dictionary
    result = {
        'Gene_ID': gene_id,
        'timestamp': datetime.now().isoformat(),
        'analysis_steps': [],
        'final_result': {}
    }
    
    try:
        # Step 1: Data preparation and validation
        gene_subset = gene_data[gene_data['Gene_ID'] == gene_id].copy()
        wild_data = gene_subset[gene_subset['Group'] == 'Wild']
        dom_data = gene_subset[gene_subset['Group'] == 'Domesticated']
        
        # Check minimum group sizes
        if len(wild_data) < min_group_size:
            result['final_result'] = {
                'gene_id': gene_id,
                'error': f'Insufficient wild species data ({len(wild_data)} < {min_group_size})',
                'failed': True
            }
            with open(log_file, 'w') as f:
                json.dump(result, f, indent=2, default=str)
            return result['final_result']
        
        if len(dom_data) < min_group_size:
            result['final_result'] = {
                'gene_id': gene_id,
                'error': f'Insufficient domesticated species data ({len(dom_data)} < {min_group_size})',
                'failed': True
            }
            with open(log_file, 'w') as f:
                json.dump(result, f, indent=2, default=str)
            return result['final_result']
        
        # Log basic statistics
        basic_stats = {
            'step': 'data_preparation',
            'total_observations': len(gene_subset),
            'wild_observations': len(wild_data),
            'domesticated_observations': len(dom_data),
            'wild_copy_numbers': wild_data['Copy_Number'].tolist(),
            'domesticated_copy_numbers': dom_data['Copy_Number'].tolist(),
            'wild_mean': wild_data['Copy_Number'].mean(),
            'domesticated_mean': dom_data['Copy_Number'].mean(),
            'wild_std': wild_data['Copy_Number'].std(),
            'domesticated_std': dom_data['Copy_Number'].std(),
            'wild_zeros': (wild_data['Copy_Number'] == 0).sum(),
            'domesticated_zeros': (dom_data['Copy_Number'] == 0).sum(),
            'overall_variance': gene_subset['Copy_Number'].var(),
            'unique_values': sorted(gene_subset['Copy_Number'].unique().tolist())
        }
        result['analysis_steps'].append(basic_stats)
        
        # Check for minimal variation
        if len(gene_subset['Copy_Number'].unique()) == 1:
            result['final_result'] = {
                'gene_id': gene_id,
                'wild_mean': float(wild_data['Copy_Number'].mean()),
                'domesticated_mean': float(dom_data['Copy_Number'].mean()),
                'fold_change': 1.0,
                'p_value': np.nan,
                'test_used': 'none',
                'confidence': 'failed',
                'error': 'No variation in copy numbers',
                'failed': True
            }
            with open(log_file, 'w') as f:
                json.dump(result, f, indent=2, default=str)
            return result['final_result']
        
        # Step 2: Statistical tests with fallback hierarchy
        statistical_tests = {
            'step': 'statistical_tests',
            'tests_performed': []
        }
        
        best_result = None
        
        # Try Negative Binomial first
        try:
            nb_result = run_negative_binomial_robust(gene_subset, gene_id)
            statistical_tests['tests_performed'].append(nb_result)
            if nb_result.get('success', False):
                best_result = nb_result
        except Exception as e:
            statistical_tests['tests_performed'].append({
                'test': 'negative_binomial',
                'error': str(e),
                'success': False
            })
        
        # Fallback to Mann-Whitney U if NB failed
        if best_result is None:
            try:
                if len(wild_data) > 0 and len(dom_data) > 0:
                    mw_stat, mw_p = mannwhitneyu(wild_data['Copy_Number'], 
                                               dom_data['Copy_Number'], 
                                               alternative='two-sided')
                    mw_result = {
                        'test': 'mann_whitney_u',
                        'statistic': float(mw_stat),
                        'p_value': float(mw_p),
                        'success': True
                    }
                    statistical_tests['tests_performed'].append(mw_result)
                    best_result = mw_result
            except Exception as e:
                statistical_tests['tests_performed'].append({
                    'test': 'mann_whitney_u',
                    'error': str(e),
                    'success': False
                })
        
        # Final fallback to t-test
        if best_result is None:
            try:
                if len(wild_data) > 1 and len(dom_data) > 1:
                    t_stat, t_p = ttest_ind(wild_data['Copy_Number'], 
                                          dom_data['Copy_Number'], 
                                          equal_var=False)
                    t_result = {
                        'test': 'welch_t_test',
                        'statistic': float(t_stat),
                        'p_value': float(t_p),
                        'success': True
                    }
                    statistical_tests['tests_performed'].append(t_result)
                    best_result = t_result
            except Exception as e:
                statistical_tests['tests_performed'].append({
                    'test': 'welch_t_test',
                    'error': str(e),
                    'success': False
                })
        
        result['analysis_steps'].append(statistical_tests)
        
        # Calculate basic effect sizes
        wild_mean = wild_data['Copy_Number'].mean()
        dom_mean = dom_data['Copy_Number'].mean()
        fold_change = (wild_mean + 0.001) / (dom_mean + 0.001)
        
        # Final result
        if best_result is not None:
            result['final_result'] = {
                'gene_id': gene_id,
                'wild_mean': float(wild_mean),
                'domesticated_mean': float(dom_mean),
                'fold_change': float(fold_change),
                'p_value': best_result['p_value'],
                'test_used': best_result['test'],
                'confidence': 'high' if best_result['test'] == 'negative_binomial' else 'medium',
                'effect_direction': 'wild_enriched' if fold_change > 1 else 'domesticated_enriched',
                'wild_zeros': int((wild_data['Copy_Number'] == 0).sum()),
                'domesticated_zeros': int((dom_data['Copy_Number'] == 0).sum()),
                'total_wild': len(wild_data),
                'total_domesticated': len(dom_data),
                'significant_at_0.05': best_result['p_value'] < 0.05,
                'failed': False
            }
        else:
            result['final_result'] = {
                'gene_id': gene_id,
                'wild_mean': float(wild_mean),
                'domesticated_mean': float(dom_mean),
                'fold_change': float(fold_change),
                'p_value': np.nan,
                'test_used': 'none',
                'confidence': 'failed',
                'error': 'All statistical tests failed',
                'failed': True
            }
        
    except Exception as e:
        result['final_result'] = {
            'gene_id': gene_id,
            'error': str(e),
            'failed': True
        }
    
    # Write detailed log
    with open(log_file, 'w') as f:
        json.dump(result, f, indent=2, default=str)
    
    return result['final_result']

def run_negative_binomial_robust(gene_subset, gene_id):
    """
    Robust negative binomial with better error handling
    """
    nb_result = {
        'test': 'negative_binomial',
        'success': False
    }
    
    try:
        # More thorough data checks
        copy_numbers = gene_subset['Copy_Number'].values
        
        if len(np.unique(copy_numbers)) == 1:
            nb_result['error'] = 'No variation in copy numbers'
            return nb_result
        
        if np.all(copy_numbers == 0):
            nb_result['error'] = 'All copy numbers are zero'
            return nb_result
        
        if np.var(copy_numbers) == 0:
            nb_result['error'] = 'Zero variance in copy numbers'
            return nb_result
        
        # Check for sufficient data
        if len(gene_subset) < 4:
            nb_result['error'] = f'Insufficient observations ({len(gene_subset)})'
            return nb_result
        
        # Prepare data
        gene_subset_work = gene_subset.copy()
        gene_subset_work['Group_coded'] = (gene_subset_work['Group'] == 'Wild').astype(int)
        y = gene_subset_work['Copy_Number'].values
        X = sm.add_constant(gene_subset_work['Group_coded'].values)
        
        # Check for design matrix issues
        if np.linalg.matrix_rank(X) < X.shape[1]:
            nb_result['error'] = 'Singular design matrix'
            return nb_result
        
        # Fit model with more conservative settings
        nb_model = NegativeBinomial(y, X)
        nb_results = nb_model.fit(disp=False, maxiter=2000, method='newton')
        
        if nb_results.mle_retvals['converged']:
            # Additional convergence checks
            if np.any(np.isnan(nb_results.params)) or np.any(np.isnan(nb_results.bse)):
                nb_result['error'] = 'NaN parameters or standard errors'
                return nb_result
            
            nb_result.update({
                'success': True,
                'coefficient': float(nb_results.params[1]),
                'std_error': float(nb_results.bse[1]),
                'p_value': float(nb_results.pvalues[1]),
                'log_likelihood': float(nb_results.llf),
                'aic': float(nb_results.aic),
                'converged': True
            })
        else:
            nb_result['error'] = 'Model did not converge'
            
    except Exception as e:
        nb_result['error'] = f'Unexpected error: {str(e)}'
    
    return nb_result

# Modified main function with robust validation
def main_robust():
    # ... existing setup code ...
    
    # File paths - these should be configurable
    n0_file = "/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/res-jul17-pho-N0.tsv"  # UPDATE THIS
    labels_file = "/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/PanSolanum-res-jul17-pho-N0.headers.forwilcoxen.csv"
    
    # Step 1: Validate input files
    try:
        validation_info = validate_input_files(n0_file, labels_file)
        
        # Save validation report
        with open(f"{output_dir}/input_validation.json", 'w') as f:
            json.dump(validation_info, f, indent=2)
            
    except Exception as e:
        print(f"❌ Input validation failed: {e}")
        return
    
    # Step 2: Load species groups with validation
    try:
        species_groups = load_species_groups_robust(labels_file, validation_info)
        
        # Save species groups
        with open(f"{output_dir}/species_groups_used.json", 'w') as f:
            json.dump(species_groups, f, indent=2)
            
    except Exception as e:
        print(f"❌ Species loading failed: {e}")
        return
    
    # ... rest of the analysis continues as before but with robust functions ...
    
    print(f"✅ Analysis completed successfully with {len(species_groups)} species")

if __name__ == "__main__":
    main_robust()
def main():
    """
    Consolidated main function with robust validation and comprehensive analysis
    """
    # Get arguments
    output_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    
    # Setup logging
    log_dir, intermediate_dir = setup_logging(output_dir)
    
    # Get number of CPUs from environment
    n_cpus = int(os.environ.get('SLURM_CPUS_PER_TASK', mp.cpu_count()))
    print(f"Using {n_cpus} CPU cores for parallel processing")
    
    # File paths - UPDATE THESE FOR YOUR NEW FILES
    n0_file = "/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/res-jul21-psol-N2-filtered.tsv"
    labels_file = "/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/PanSolanum-res-jul17-pho-N2.headers.forwilcoxen.csv"
    
    print("="*60)
    print("STARTING COMPREHENSIVE GENE FAMILY EXPANSION ANALYSIS")
    print("="*60)
    print(f"N0 file: {n0_file}")
    print(f"Labels file: {labels_file}")
    print(f"Output directory: {output_dir}")
    
    # STEP 1: Input Validation
    print("\n" + "="*40)
    print("STEP 1: VALIDATING INPUT FILES")
    print("="*40)
    
    try:
        validation_info = validate_input_files(n0_file, labels_file)
        
        # Save validation report
        with open(f"{output_dir}/input_validation.json", 'w') as f:
            json.dump(validation_info, f, indent=2)
        
        print(f"✅ Input validation successful:")
        print(f"   - N0 species: {len(validation_info['n0_species'])}")
        print(f"   - Labels species: {len(validation_info['labels_species'])}")
        print(f"   - Overlapping species: {len(validation_info['overlap_species'])}")
        print(f"   - Wild species available: {validation_info['wild_count']}")
        print(f"   - Domesticated species available: {validation_info['domesticated_count']}")
        
    except Exception as e:
        print(f"❌ Input validation failed: {e}")
        print("Analysis cannot proceed. Please check your input files.")
        return
    
    # STEP 2: Load Species Groups
    print("\n" + "="*40)
    print("STEP 2: LOADING SPECIES CLASSIFICATIONS")
    print("="*40)
    
    try:
        species_groups = load_species_groups_robust(labels_file, validation_info)
        
        # Save species groups
        with open(f"{output_dir}/species_groups_used.json", 'w') as f:
            json.dump(species_groups, f, indent=2)
        
        print(f"✅ Species groups loaded successfully:")
        wild_count = sum(1 for g in species_groups.values() if g == 'Wild')
        dom_count = sum(1 for g in species_groups.values() if g == 'Domesticated')
        print(f"   - Total species for analysis: {len(species_groups)}")
        print(f"   - Wild: {wild_count}")
        print(f"   - Domesticated: {dom_count}")
            
    except Exception as e:
        print(f"❌ Species loading failed: {e}")
        return
    
    # STEP 3: Load N0 Data
    print("\n" + "="*40)
    print("STEP 3: LOADING ORTHOFINDER DATA")
    print("="*40)
    
    try:
        n0 = pd.read_csv(n0_file, sep="\t", header=0, index_col=False)
        print(f"✅ N0 file loaded successfully:")
        print(f"   - Total HOGs: {len(n0)}")
        print(f"   - Total columns: {len(n0.columns)}")
        
        # Save basic N0 statistics
        metadata_cols = ['HOG', 'OG', 'Gene Tree Parent Clade']
        species_columns = [col for col in n0.columns if col not in metadata_cols]
        
        n0_stats = {
            'total_hogs': len(n0),
            'total_columns': len(n0.columns),
            'metadata_columns': metadata_cols,
            'species_columns': species_columns,
            'species_count': len(species_columns)
        }
        
        with open(f"{output_dir}/n0_file_stats.json", 'w') as f:
            json.dump(n0_stats, f, indent=2)
        
        print(f"   - Species columns detected: {len(species_columns)}")
        print(f"   - Metadata columns: {len(metadata_cols)}")
            
    except Exception as e:
        print(f"❌ Error loading N0 file: {e}")
        return
    
    # STEP 4: Convert to CNV Format
    print("\n" + "="*40)
    print("STEP 4: CONVERTING TO COPY NUMBER FORMAT")
    print("="*40)
    
    try:
        cnv_data = process_orthofinder_data(n0, species_groups)
        print(f"✅ CNV conversion successful:")
        print(f"   - CNV data shape: {cnv_data.shape}")
        print(f"   - Unique HOGs: {cnv_data['Gene_ID'].nunique()}")
        print(f"   - Unique species: {cnv_data['Species'].nunique()}")
        
        # Save raw CNV data
        cnv_data.to_csv(f"{output_dir}/cnv_data_raw.csv", index=False)
        print(f"   - Raw CNV data saved")
        
    except Exception as e:
        print(f"❌ CNV conversion failed: {e}")
        return
    
    # STEP 5: Zero-Inflation Analysis
    print("\n" + "="*40)
    print("STEP 5: ANALYZING ZERO-INFLATION PATTERNS")
    print("="*40)
    
    try:
        group_stats, hog_zero_stats = analyze_zero_inflation_detailed(cnv_data, output_dir)
        print(f"✅ Zero-inflation analysis complete")
        print(f"   - Group statistics saved")
        print(f"   - HOG-level statistics saved")
        
    except Exception as e:
        print(f"❌ Zero-inflation analysis failed: {e}")
        # Continue anyway - this is not critical
        group_stats, hog_zero_stats = None, None
    
    # STEP 6: Filter HOGs
    print("\n" + "="*40)
    print("STEP 6: FILTERING HOGs FOR ANALYSIS")
    print("="*40)
    
    try:
        # Use conservative filtering for robustness
        min_total_copies = max(3, len(species_groups) // 4)  # Adaptive based on species count
        min_species_with_copies = max(2, len(species_groups) // 6)  # Adaptive based on species count
        
        print(f"   - Filter criteria:")
        print(f"     * Minimum total copies: {min_total_copies}")
        print(f"     * Minimum species with copies: {min_species_with_copies}")
        
        cnv_data_filtered, filtered_hogs = filter_hogs_with_logging(
            cnv_data, output_dir, 
            min_total_copies=min_total_copies,
            min_species_with_copies=min_species_with_copies
        )
        
        print(f"✅ HOG filtering complete:")
        print(f"   - HOGs before filtering: {cnv_data['Gene_ID'].nunique()}")
        print(f"   - HOGs after filtering: {len(filtered_hogs)}")
        print(f"   - Reduction: {100 * (1 - len(filtered_hogs)/cnv_data['Gene_ID'].nunique()):.1f}%")
        
        # Save filtered CNV data
        cnv_data_filtered.to_csv(f"{output_dir}/cnv_data_filtered.csv", index=False)
        print(f"   - Filtered CNV data saved")
        
    except Exception as e:
        print(f"❌ HOG filtering failed: {e}")
        return
    
    # STEP 7: Prepare for Analysis
    print("\n" + "="*40)
    print("STEP 7: PREPARING FOR STATISTICAL ANALYSIS")
    print("="*40)
    
    # Get unique gene IDs for analysis
    unique_genes = cnv_data_filtered['Gene_ID'].unique()
    print(f"   - HOGs to analyze: {len(unique_genes)}")
    
    if len(unique_genes) == 0:
        print("❌ No HOGs remaining after filtering. Try less stringent criteria.")
        return
    
    # Prepare data for parallel processing
    gene_data_pairs = []
    for gene_id in unique_genes:
        gene_subset = cnv_data_filtered[cnv_data_filtered['Gene_ID'] == gene_id]
        gene_data_pairs.append((gene_id, gene_subset, log_dir))
    
    print(f"   - Parallel processing setup complete")
    print(f"   - Using {n_cpus} CPU cores")
    
    # STEP 8: Run Statistical Analysis
    print("\n" + "="*40)
    print("STEP 8: RUNNING STATISTICAL ANALYSIS")
    print("="*40)
    
    try:
        print(f"   - Starting parallel analysis...")
        print(f"   - Each HOG will have detailed logging in: {log_dir}")
        
        with mp.Pool(processes=n_cpus) as pool:
            results_list = pool.map(worker_function_robust, gene_data_pairs)
        
        print(f"✅ Statistical analysis complete")
        
    except Exception as e:
        print(f"❌ Statistical analysis failed: {e}")
        return
    
    # STEP 9: Process Results
    print("\n" + "="*40)
    print("STEP 9: PROCESSING AND SAVING RESULTS")
    print("="*40)
    
    try:
        # Convert results to DataFrame
        results_df = pd.DataFrame(results_list)
        
        # Filter out failed results for statistical analysis
        valid_results = results_df[~results_df.get('failed', False)].copy()
        failed_count = len(results_df) - len(valid_results)
        
        print(f"   - Total analyses attempted: {len(results_df)}")
        print(f"   - Valid results: {len(valid_results)}")
        print(f"   - Failed analyses: {failed_count}")
        
        if failed_count > 0:
            print(f"   - Failure rate: {100 * failed_count / len(results_df):.1f}%")
        
    except Exception as e:
        print(f"❌ Results processing failed: {e}")
        return
    
    # STEP 10: Multiple Testing Correction
    print("\n" + "="*40)
    print("STEP 10: MULTIPLE TESTING CORRECTION")
    print("="*40)
    
    try:
        if len(valid_results) > 0 and 'p_value' in valid_results.columns:
            valid_p = ~valid_results['p_value'].isna()
            valid_results['p_adjusted_bh'] = np.nan
            valid_results['p_adjusted_bonferroni'] = np.nan
            
            if valid_p.sum() > 0:
                # Benjamini-Hochberg
                _, p_adj_bh, _, _ = multipletests(valid_results.loc[valid_p, 'p_value'], 
                                               method='fdr_bh')
                valid_results.loc[valid_p, 'p_adjusted_bh'] = p_adj_bh
                
                # Bonferroni
                _, p_adj_bonf, _, _ = multipletests(valid_results.loc[valid_p, 'p_value'], 
                                                 method='bonferroni')
                valid_results.loc[valid_p, 'p_adjusted_bonferroni'] = p_adj_bonf
                
                print(f"✅ Multiple testing correction applied")
                print(f"   - Tests corrected: {valid_p.sum()}")
            else:
                print(f"⚠️  No valid p-values for correction")
        else:
            print(f"⚠️  No valid results for multiple testing correction")
            
    except Exception as e:
        print(f"❌ Multiple testing correction failed: {e}")
        # Continue anyway
    
    # STEP 11: Save Results
    print("\n" + "="*40)
    print("STEP 11: SAVING FINAL RESULTS")
    print("="*40)
    
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    
    try:
        # All results (including failed)
        results_df.to_csv(f"{output_dir}/all_results_{timestamp}.csv", index=False)
        print(f"   - All results saved: all_results_{timestamp}.csv")
        
        # Valid results only
        if len(valid_results) > 0:
            valid_results.to_csv(f"{output_dir}/valid_results_{timestamp}.csv", index=False)
            print(f"   - Valid results saved: valid_results_{timestamp}.csv")
            
            # Significant results at p < 0.05
            significant_05 = valid_results[
                (valid_results['p_value'] < 0.05) & 
                (~valid_results['p_value'].isna())
            ].copy()
            
            if len(significant_05) > 0:
                significant_05_sorted = significant_05.sort_values('p_value')
                significant_05_sorted.to_csv(f"{output_dir}/significant_p005_{timestamp}.csv", index=False)
                print(f"   - Significant results (p<0.05) saved: significant_p005_{timestamp}.csv")
                
                # Effect size categories
                wild_enriched = significant_05[significant_05['fold_change'] > 1].copy()
                dom_enriched = significant_05[significant_05['fold_change'] < 1].copy()
                
                if len(wild_enriched) > 0:
                    wild_enriched.sort_values('fold_change', ascending=False).to_csv(
                        f"{output_dir}/wild_enriched_p005_{timestamp}.csv", index=False)
                    print(f"   - Wild-enriched HOGs saved: wild_enriched_p005_{timestamp}.csv")
                
                if len(dom_enriched) > 0:
                    dom_enriched.sort_values('fold_change', ascending=True).to_csv(
                        f"{output_dir}/domesticated_enriched_p005_{timestamp}.csv", index=False)
                    print(f"   - Domesticated-enriched HOGs saved: domesticated_enriched_p005_{timestamp}.csv")
                
                print(f"   - Significant HOGs (p < 0.05): {len(significant_05)}")
                print(f"   - Wild-enriched: {len(wild_enriched)}")
                print(f"   - Domesticated-enriched: {len(dom_enriched)}")
            else:
                significant_05 = pd.DataFrame()  # Empty for summary
                print(f"   - No significant results at p < 0.05")
        else:
            significant_05 = pd.DataFrame()  # Empty for summary
            print(f"   - No valid results to save")
            
    except Exception as e:
        print(f"❌ Results saving failed: {e}")
        return
    
    # STEP 12: Create Comprehensive Summary
    print("\n" + "="*40)
    print("STEP 12: CREATING COMPREHENSIVE SUMMARY")
    print("="*40)
    
    try:
        summary = {
            'analysis_completed': datetime.now().isoformat(),
            'input_validation': validation_info,
            'input_data': {
                'n0_file': n0_file,
                'labels_file': labels_file,
                'total_hogs_in_n0': len(n0),
                'species_analyzed': len(species_groups),
                'wild_species': sum(1 for g in species_groups.values() if g == 'Wild'),
                'domesticated_species': sum(1 for g in species_groups.values() if g == 'Domesticated')
            },
            'filtering': {
                'hogs_before_filtering': len(cnv_data['Gene_ID'].unique()),
                'hogs_after_filtering': len(filtered_hogs),
                'hogs_analyzed': len(unique_genes),
                'filter_criteria': {
                    'min_total_copies': min_total_copies,
                    'min_species_with_copies': min_species_with_copies
                }
            },
            'results': {
                'total_results': len(results_df),
                'valid_results': len(valid_results),
                'failed_analyses': len(results_df) - len(valid_results),
                'significant_p005': len(significant_05)
            },
            'output_files': {
                'all_results': f"all_results_{timestamp}.csv",
                'valid_results': f"valid_results_{timestamp}.csv" if len(valid_results) > 0 else None,
                'significant_results': f"significant_p005_{timestamp}.csv" if len(significant_05) > 0 else None,
                'wild_enriched': f"wild_enriched_p005_{timestamp}.csv" if len(significant_05[significant_05['fold_change'] > 1]) > 0 else None,
                'domesticated_enriched': f"domesticated_enriched_p005_{timestamp}.csv" if len(significant_05[significant_05['fold_change'] < 1]) > 0 else None,
                'individual_logs': f"logs/ directory with {len(unique_genes)} files",
                'intermediate_data': "Multiple CSV and JSON files"
            }
        }
        
        if len(valid_results) > 0:
            summary['statistics'] = {
                'mean_p_value_all': float(valid_results['p_value'].mean()),
                'median_p_value_all': float(valid_results['p_value'].median()),
                'min_p_value': float(valid_results['p_value'].min()),
                'max_fold_change': float(valid_results['fold_change'].max()),
                'min_fold_change': float(valid_results['fold_change'].min())
            }
            
            if len(significant_05) > 0:
                summary['statistics'].update({
                    'mean_fold_change_significant': float(significant_05['fold_change'].mean()),
                    'median_fold_change_significant': float(significant_05['fold_change'].median()),
                    'wild_enriched_count': int((significant_05['fold_change'] > 1).sum()),
                    'domesticated_enriched_count': int((significant_05['fold_change'] < 1).sum())
                })
        
        # Save comprehensive summary
        with open(f"{output_dir}/comprehensive_summary_{timestamp}.json", 'w') as f:
            json.dump(summary, f, indent=2, default=str)
        
        print(f"✅ Comprehensive summary saved: comprehensive_summary_{timestamp}.json")
        
    except Exception as e:
        print(f"❌ Summary creation failed: {e}")
        # Continue to final output anyway
    
    # FINAL OUTPUT
    print("\n" + "="*60)
    print("COMPREHENSIVE ANALYSIS COMPLETE")
    print("="*60)
    
    print(f"📊 ANALYSIS SUMMARY:")
    print(f"   • Input files validated and processed successfully")
    print(f"   • Species analyzed: {len(species_groups)} ({sum(1 for g in species_groups.values() if g == 'Wild')} wild, {sum(1 for g in species_groups.values() if g == 'Domesticated')} domesticated)")
    print(f"   • HOGs analyzed: {len(unique_genes)}")
    print(f"   • Valid statistical results: {len(valid_results)}")
    print(f"   • Failed analyses: {len(results_df) - len(valid_results)}")
    
    if len(valid_results) > 0:
        print(f"   • Significant results (p < 0.05): {len(significant_05)}")
        
        if len(significant_05) > 0:
            wild_enriched_count = (significant_05['fold_change'] > 1).sum()
            dom_enriched_count = (significant_05['fold_change'] < 1).sum()
            print(f"     - Wild-enriched: {wild_enriched_count}")
            print(f"     - Domesticated-enriched: {dom_enriched_count}")
            
            if len(significant_05) > 0:
                print(f"\n🔝 TOP CANDIDATES:")
                
                top_wild = significant_05[significant_05['fold_change'] > 1].nlargest(5, 'fold_change')
                if len(top_wild) > 0:
                    print(f"   Top wild-enriched HOGs:")
                    for _, row in top_wild.iterrows():
                        print(f"     • {row['gene_id']}: FC={row['fold_change']:.2f}, p={row['p_value']:.2e}")
                
                top_dom = significant_05[significant_05['fold_change'] < 1].nsmallest(5, 'fold_change')
                if len(top_dom) > 0:
                    print(f"   Top domesticated-enriched HOGs:")
                    for _, row in top_dom.iterrows():
                        print(f"     • {row['gene_id']}: FC={row['fold_change']:.2f}, p={row['p_value']:.2e}")
    
    print(f"\n📁 OUTPUT LOCATION:")
    print(f"   {output_dir}")
    
    print(f"\n📋 KEY FILES:")
    print(f"   • significant_p005_{timestamp}.csv (main results)")
    print(f"   • comprehensive_summary_{timestamp}.json (full summary)")
    print(f"   • logs/ (detailed per-HOG analysis)")
    
    print(f"\n✅ Analysis completed successfully!")
    print("="*60)

# Add the robust worker function
def worker_function_robust(args):
    """Robust worker function for parallel processing"""
    gene_id, cnv_data_subset, log_dir = args
    return analyze_single_hog_robust(cnv_data_subset, gene_id, log_dir)
    
if __name__ == "__main__":
    main()
EOF

# Run the comprehensive Python script
echo "Starting comprehensive negative binomial analysis..."
python "${DATE_DIR}/comprehensive_nb_analysis.py" "$DATE_DIR"

# Create a summary report
echo "Creating final summary report..."
cat > "${DATE_DIR}/ANALYSIS_SUMMARY.txt" << EOF
COMPREHENSIVE GENE FAMILY EXPANSION ANALYSIS
============================================
Analysis completed: $(date)
Job ID: $SLURM_JOB_ID
Output directory: $DATE_DIR

ANALYSIS PARAMETERS:
- P-value threshold for significance: 0.05
- Minimum total copies per HOG: 3
- Minimum species with copies: 2
- Statistical tests performed: Negative Binomial, Mann-Whitney U, Welch's t-test
- Multiple testing correction: Benjamini-Hochberg FDR

OUTPUT FILES:
1. MAIN RESULTS:
   - significant_p005_*.csv         : HOGs significant at p<0.05
   - wild_enriched_p005_*.csv       : Wild-enriched significant HOGs
   - domesticated_enriched_p005_*.csv : Domesticated-enriched significant HOGs
   - valid_results_*.csv            : All valid statistical results
   - all_results_*.csv              : All results including failed analyses

2. INTERMEDIATE DATA:
   - cnv_data_raw.csv               : Raw copy number data
   - cnv_data_filtered.csv          : Filtered copy number data
   - hog_statistics_prefiltering.csv : HOG statistics before filtering
   - zero_inflation_by_group.csv    : Zero-inflation analysis by group
   - zero_inflation_by_hog.csv      : Zero-inflation analysis by HOG

3. DETAILED LOGS:
   - logs/                          : Individual analysis logs for each HOG
   - filtering_summary.json         : Details of HOG filtering process
   - species_groups_used.json       : Species classifications used
   - comprehensive_summary_*.json   : Complete analysis summary

4. CONFIGURATION:
   - comprehensive_nb_analysis.py   : The analysis script used

USAGE NOTES:
- Each HOG has a detailed JSON log in the logs/ directory
- Significant results are sorted by p-value
- Wild-enriched HOGs have fold_change > 1
- Domesticated-enriched HOGs have fold_change < 1
- Multiple testing corrections are provided (Benjamini-Hochberg and Bonferroni)

For visualization, use the significant_p005_*.csv file with p<0.05 threshold.
EOF

# End time and summary
END_TIME=$(date +%s)
DURATION=$((END_TIME - START_TIME))
echo ""
echo "=================================================="
echo "COMPREHENSIVE ANALYSIS COMPLETED"
echo "=================================================="
echo "Job completed at $(date)"
echo "Total runtime: $DURATION seconds ($((DURATION / 60)) minutes)"
echo "Results saved in: $DATE_DIR"
echo ""
echo "Key output files:"
echo "- ${DATE_DIR}/significant_p005_*.csv (main results)"
echo "- ${DATE_DIR}/wild_enriched_p005_*.csv"
echo "- ${DATE_DIR}/domesticated_enriched_p005_*.csv"
echo "- ${DATE_DIR}/ANALYSIS_SUMMARY.txt (this summary)"
echo "- ${DATE_DIR}/logs/ (detailed per-HOG analysis)"
echo ""
echo "Next steps:"
echo "1. Check significant_p005_*.csv for significant HOGs"
echo "2. Review comprehensive_summary_*.json for overall statistics"
echo "3. Use results for visualization with updated visualization script"
echo "=================================================="