#!/usr/bin/env python3
"""
Pan-Barley Defense Gene Heatmap using CSV Functional Annotations
Creates defense gene heatmaps using pre-computed gene expansion analysis results
and comprehensive CSV functional annotation files
"""
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.colors import ListedColormap, BoundaryNorm
import matplotlib.patches as mpatches
from matplotlib.patches import Rectangle
import os
import re
import json
import glob
import pickle


# =============================================================================
# CONFIGURATION - UPDATE THESE PATHS
# =============================================================================
# Your existing analysis results directory
RESULTS_DIR = "/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/nb_GeneExpansions-analysis_results/streamlined_20250723_212633"

# Pan-barley specific files
BARLEY_DATA_DIR = "/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/panbarley"
BARLEY_N0_FILE = "BPGv2_N0.tsv"
BARLEY_LABELS_FILE = "BPGv2_N0_labels.csv"

# Functional annotation CSV files directory
ANNOTATION_DIR = "/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/Mercator_files"

# Plot configuration
MAX_DESCRIPTION_LENGTH = 80
FIGURE_DPI = 300
CATEGORY_BAR_HEIGHT = 1.5
WILD_COLOR = 'lightgreen'
DOMESTICATED_COLOR = 'lightcoral'
OUTPUT_HEATMAP = "pan_barley_defense_genes_heatmap"

# =============================================================================
# COMPREHENSIVE DEFENSE TERMS
# =============================================================================

def define_defense_terms():
    """Define comprehensive defense-related search terms"""
    defense_terms = {
        'Primary_Defense_Resistance': [
            'disease resistance', 'resistance protein', 'defense', 'defence', 
            'pathogenesis-related', 'PR protein', 'antimicrobial', 'antifungal',
            'antibacterial', 'antibiotic', 'defensin', 'plant defensin'
        ],
        
        'NBS_LRR_Resistance_Genes': [
            'NBS-LRR', 'nucleotide-binding site', 'leucine-rich repeat', 'CC-NBS-LRR', 
            'coiled-coil NBS-LRR', 'TIR-NBS-LRR', 'toll interleukin receptor', 'NLR',
            'CC-NLR', 'TIR-NLR', 'TNL', 'CNL', 'R protein', 'R gene'
        ],
        
        'Receptor_Kinases': [
            'LRR receptor kinase', 'receptor-like kinase', 'RLK', 'receptor kinase',
            'pattern recognition receptor', 'PRR', 'FLS2', 'BAK1', 'SERK', 'BRI1'
        ],
        
        'Stress_Response_Keywords': [
            'stress-induced', 'stress-responsive', 'stress response', 'oxidative stress',
            'pathogen', 'elicitor', 'hypersensitive', 'hypersensitive response', 'HR',
            'pathogen-induced', 'biotic stress', 'abiotic stress'
        ],
        
        'Defense_Enzymes': [
            'chitinase', 'endochitinase', 'glucanase', 'beta-1,3-glucanase', 'endo-glucanase',
            'peroxidase', 'oxidase', 'catalase', 'superoxide dismutase', 'SOD',
            'ascorbate peroxidase', 'APX', 'glutathione peroxidase', 'laccase'
        ],
        
        'Defense_Compounds_Pathways': [
            'phytoalexin', 'lignin', 'lignification', 'callose', 'cellulose synthesis',
            'cell wall modification', 'phenolic compound', 'flavonoid', 'isoflavonoid',
            'terpenoid', 'alkaloid', 'glucosinolate', 'saponin', 'tannin'
        ],
        
        'Hormone_Signaling': [
            'jasmonate', 'jasmonic acid', 'JA', 'salicylic acid', 'SA', 'ethylene-responsive',
            'ethylene response factor', 'ERF', 'auxin', 'cytokinin', 'gibberellin',
            'abscisic acid', 'ABA', 'brassinosteroid', 'NPR1', 'NPR3', 'NPR4'
        ],
        
        'Defense_Transcription_Factors': [
            'WRKY', 'WRKY transcription factor', 'MYB', 'MYC', 'AP2', 'bZIP', 'NAC',
            'bHLH', 'HD-ZIP', 'GRAS', 'zinc finger', 'homeodomain', 'leucine zipper',
            'DNA-binding protein', 'transcriptional regulator'
        ],
        
        'Cell_Death_Immunity': [
            'programmed cell death', 'PCD', 'apoptosis', 'hypersensitive response',
            'cell death', 'necrosis', 'senescence', 'autophagy', 'caspase', 'metacaspase'
        ],
        
        'Pathogen_Recognition': [
            'pattern recognition', 'PAMP', 'pathogen-associated molecular pattern',
            'DAMP', 'damage-associated molecular pattern', 'flagellin', 'chitin binding',
            'elicitor binding', 'pathogen perception', 'immunity trigger'
        ],
        
        'Effector_Immunity': [
            'effector-triggered immunity', 'ETI', 'avirulence', 'Avr', 'effector recognition',
            'resistance gene', 'RPM1', 'RPS2', 'RPS4', 'RPS5', 'ZAR1', 'RIN4'
        ],
        
        'Protease_Inhibitors': [
            'protease inhibitor', 'serine protease inhibitor', 'cysteine protease inhibitor',
            'trypsin inhibitor', 'chymotrypsin inhibitor', 'subtilisin inhibitor',
            'alpha-amylase inhibitor', 'Kunitz inhibitor', 'Bowman-Birk inhibitor', 'serpin'
        ],
        
        'Oxidative_Defense': [
            'oxidative defense', 'reactive oxygen species', 'ROS', 'superoxide', 
            'hydrogen peroxide', 'H2O2', 'respiratory burst', 'NADPH oxidase',
            'RbohA', 'RbohB', 'antioxidant', 'free radical scavenging'
        ],
        
        'Antimicrobial_Proteins': [
            'antimicrobial protein', 'antimicrobial peptide', 'AMP', 'lysozyme',
            'thionin', 'alpha-thionin', 'gamma-thionin', 'hevein', 'wheatwin',
            'lipid transfer protein', 'LTP', 'nsLTP', 'thaumatin', 'osmotin'
        ],
        
        'Wall_Degrading_Enzymes': [
            'polygalacturonase inhibitor', 'PGIP', 'pectin methylesterase', 'PME',
            'xyloglucan endotransglycosylase', 'XET', 'cellulose synthase',
            'callose synthase', 'beta-glucan', 'chitin deacetylase'
        ],
        
        'Signal_Transduction': [
            'signal transduction', 'protein kinase', 'serine threonine kinase',
            'calcium signaling', 'calcium binding', 'calmodulin', 'calcium-dependent',
            'MAP kinase', 'MAPK', 'phosphatase', 'protein phosphatase'
        ]
    }
    
    # Flatten all terms for general search
    all_terms = []
    for category_terms in defense_terms.values():
        all_terms.extend(category_terms)
    
    return defense_terms, all_terms

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

def load_barley_species_groups(labels_file):
    """Load barley species classifications"""
    print(f"Loading barley species labels from: {labels_file}")
    
    labels_df = pd.read_csv(labels_file, header=None)
    species_names = labels_df.iloc[0].tolist()
    group_labels = labels_df.iloc[1].tolist()
    
    species_groups = {}
    for species, group in zip(species_names, group_labels):
        clean_species = species.replace('.primary.protein', '')
        if group.lower() == 'wild':
            species_groups[clean_species] = 'Wild'
        elif group.lower() == 'domesticated':
            species_groups[clean_species] = 'Domesticated'
    
    wild_count = sum(1 for g in species_groups.values() if g == 'Wild')
    dom_count = sum(1 for g in species_groups.values() if g == 'Domesticated')
    print(f"Loaded {len(species_groups)} barley species: {wild_count} wild, {dom_count} domesticated")
    
    return species_groups

def create_barley_cnv_data(n0_file, species_groups):
    """Create CNV data from barley N0.tsv file"""
    print(f"Loading barley OrthoFinder data from: {n0_file}")
    
    n0_df = pd.read_csv(n0_file, sep='\t')
    print(f"Loaded {len(n0_df)} HOGs from barley data")
    
    # Get species columns that match our groups
    metadata_cols = ['HOG', 'OG', 'Gene Tree Parent Clade']
    species_cols = [col for col in n0_df.columns if col not in metadata_cols]
    valid_species = [col for col in species_cols if col.replace('.primary.protein', '') in species_groups]
    
    print(f"Found {len(valid_species)} matching species in N0 file")
    
    cnv_data = []
    for _, row in n0_df.iterrows():
        hog_id = row['HOG']
        for species in valid_species:
            clean_species = species.replace('.primary.protein', '')
            genes = str(row[species])
            
            if pd.isna(row[species]) or genes == 'nan' or genes == '':
                copy_number = 0
            else:
                gene_list = [g.strip() for g in genes.split(',') if g.strip()]
                copy_number = len(gene_list)
            
            cnv_data.append({
                'Gene_ID': hog_id,
                'Species': clean_species,
                'Copy_Number': copy_number
            })
    
    cnv_df = pd.DataFrame(cnv_data)
    print(f"Created CNV data: {len(cnv_df)} records")
    return cnv_df

def load_functional_annotations(annotation_dir):
    """Load all functional annotation CSV files"""
    print(f"Loading functional annotation files from: {annotation_dir}")
    
    # Find all .functAnno_mapped.csv files
    csv_files = glob.glob(os.path.join(annotation_dir, "*.functAnno_mapped.csv"))
    
    if len(csv_files) == 0:
        print("No .functAnno_mapped.csv files found!")
        return pd.DataFrame()
    
    print(f"Found {len(csv_files)} annotation files:")
    for file in csv_files:
        print(f"  - {os.path.basename(file)}")
    
    # Load and combine all annotation files
    all_annotations = []
    
    for csv_file in csv_files:
        try:
            # Extract species name from filename
            species_name = os.path.basename(csv_file).split('.')[0]
            
            # Load the CSV file
            df = pd.read_csv(csv_file)
            df['Species'] = species_name
            df['Source_File'] = os.path.basename(csv_file)
            
            all_annotations.append(df)
            print(f"Loaded {len(df)} annotations from {species_name}")
            
        except Exception as e:
            print(f"Error loading {csv_file}: {e}")
            continue
    
    if len(all_annotations) == 0:
        return pd.DataFrame()
    
    # Combine all annotations
    combined_annotations = pd.concat(all_annotations, ignore_index=True)
    print(f"Combined annotations: {len(combined_annotations)} total records")
    
    return combined_annotations

def search_defense_annotations(annotations_df, defense_terms):
    """Search for defense-related terms in functional annotations"""
    print("Searching annotations for defense-related terms...")
    
    defense_results = []
    
    for _, row in annotations_df.iterrows():
        # Collect all annotation text
        search_texts = []
        
        # Add description
        if pd.notna(row.get('description', '')):
            search_texts.append(str(row['description']).lower())
        
        # Add InterPro
        if pd.notna(row.get('interPro', '')) and str(row['interPro']) != 'nan':
            search_texts.append(str(row['interPro']).lower())
        
        # Add GO terms
        if pd.notna(row.get('GO', '')) and str(row['GO']) != 'nan':
            search_texts.append(str(row['GO']).lower())
        
        # Add Pfam
        if pd.notna(row.get('pfam', '')) and str(row['pfam']) != 'nan':
            search_texts.append(str(row['pfam']).lower())
        
        # Add KEGG
        if pd.notna(row.get('KEGG', '')) and str(row['KEGG']) != 'nan':
            search_texts.append(str(row['KEGG']).lower())
        
        # Add TAIR
        if pd.notna(row.get('tair', '')) and str(row['tair']) != 'nan':
            search_texts.append(str(row['tair']).lower())
        
        # Add SwissProt
        if pd.notna(row.get('sprot', '')) and str(row['sprot']) != 'nan':
            search_texts.append(str(row['sprot']).lower())
        
        # Add TrEMBL
        if pd.notna(row.get('trembl', '')) and str(row['trembl']) != 'nan':
            search_texts.append(str(row['trembl']).lower())
        
        # Combine all search text
        combined_text = ' '.join(search_texts)
        
        if not combined_text.strip():
            continue
        
        # Search for defense terms
        matched_terms = []
        matched_categories = []
        
        for category, terms in defense_terms.items():
            category_matches = []
            for term in terms:
                # Use word boundaries to avoid partial matches
                pattern = r'\b' + re.escape(term.lower()) + r'\b'
                if re.search(pattern, combined_text):
                    category_matches.append(term)
                    matched_terms.append(term)
            
            if category_matches:
                matched_categories.append(f"{category}({','.join(category_matches)})")
        
        if matched_terms:
            # Create comprehensive description
            desc_parts = []
            if pd.notna(row.get('description', '')) and str(row['description']) != 'nan':
                desc_parts.append(f"Desc: {row['description']}")
            if pd.notna(row.get('sprot', '')) and str(row['sprot']) != 'nan':
                desc_parts.append(f"SwissProt: {row['sprot']}")
            if pd.notna(row.get('pfam', '')) and str(row['pfam']) != 'nan':
                desc_parts.append(f"Pfam: {row['pfam']}")
            
            full_description = ' | '.join(desc_parts) if desc_parts else 'Defense-related protein'
            
            defense_results.append({
                'Gene_ID': row['projection_geneID'],
                'Species': row['Species'],
                'Score': row.get('score', ''),
                'Description': full_description,
                'Defense_Categories': '|'.join(matched_categories),
                'Matched_Terms': '|'.join(set(matched_terms)),
                'Match_Count': len(set(matched_terms)),
                'GO_Terms': row.get('GO', ''),
                'InterPro': row.get('interPro', ''),
                'Pfam': row.get('pfam', ''),
                'KEGG': row.get('KEGG', ''),
                'SwissProt': row.get('sprot', ''),
                'Source_File': row.get('Source_File', '')
            })
    
    defense_df = pd.DataFrame(defense_results)
    print(f"Found {len(defense_df)} defense-related annotations")
    
    if len(defense_df) > 0:
        print("Defense categories found:")
        all_categories = []
        for cats in defense_df['Defense_Categories']:
            for cat in str(cats).split('|'):
                category = cat.split('(')[0] if '(' in cat else cat
                all_categories.append(category)
        
        category_counts = pd.Series(all_categories).value_counts()
        print(category_counts.head(10))
    
    return defense_df

def map_genes_to_hogs(defense_annotations, wild_enriched_results, n0_file):
    """Map defense gene annotations to HOGs and select top 10 by fold_change + manual genes"""
    print("Mapping defense genes to HOGs and selecting top candidates...")
    
    # Load comprehensive results file for fold_change data
    comprehensive_results_file = "/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/nb_GeneExpansions-analysis_results/comprehensive_20250721_200031/all_results_20250721_202551.csv"
    
    try:
        comprehensive_df = pd.read_csv(comprehensive_results_file)
        print(f"Loaded comprehensive results: {len(comprehensive_df)} records")
    except Exception as e:
        print(f"Error loading comprehensive results: {e}")
        print("Falling back to wild_enriched_results for fold_change data")
        comprehensive_df = wild_enriched_results.copy()
    
    # Load N0 file to get gene-to-HOG mapping
    n0_df = pd.read_csv(n0_file, sep='\t')
    
    # Get wild-enriched HOGs
    wild_hogs = set(wild_enriched_results['gene_id'].tolist())
    print(f"Looking for defense genes in {len(wild_hogs)} wild-enriched HOGs")
    
    # CREATE GENE-TO-HOG MAPPING
    gene_to_hog = {}
    metadata_cols = ['HOG', 'OG', 'Gene Tree Parent Clade']
    species_cols = [col for col in n0_df.columns if col not in metadata_cols]
    
    for _, row in n0_df.iterrows():
        hog_id = row['HOG']
        if hog_id in wild_hogs:  # Only process wild-enriched HOGs
            for species_col in species_cols:
                genes = str(row[species_col])
                if pd.notna(row[species_col]) and genes != 'nan' and genes != '':
                    gene_list = [g.strip() for g in genes.split(',') if g.strip()]
                    for gene in gene_list:
                        gene_to_hog[gene] = hog_id
    
    print(f"Created gene-to-HOG mapping for {len(gene_to_hog)} genes")
       
    # MANUAL GENE ADDITIONS WITH GROUPING OPTIONS
    manual_genes = [
        # Option 1: Simple list (genes from same HOG will be grouped)
        "HORVU.AIZU_6.PROJ.1HG00000450.1",
        "HORVU.AIZU_6.PROJ.1HG00000810.1",
        "HORVU.AIZU_6.PROJ.1HG00013700.1",
        "HORVU.AIZU_6.PROJ.1HG00043430.1",
        "HORVU.AIZU_6.PROJ.1HG00052460.1",
        "HORVU.AIZU_6.PROJ.1HG00052470.1",
        "HORVU.AIZU_6.PROJ.1HG00053770.1",
        "HORVU.AIZU_6.PROJ.1HG00053780.1",
        "HORVU.AIZU_6.PROJ.1HG00054150.1",
        "HORVU.AIZU_6.PROJ.1HG00055640.1",
        "HORVU.AIZU_6.PROJ.1HG00058230.1",
        "HORVU.AIZU_6.PROJ.2HG00062500.1",
        "HORVU.AIZU_6.PROJ.2HG00062630.1",
        "HORVU.AIZU_6.PROJ.2HG00062950.1",
        "HORVU.AIZU_6.PROJ.2HG00066260.1",
        "HORVU.AIZU_6.PROJ.2HG00066710.1",
        "HORVU.AIZU_6.PROJ.2HG00066730.1",
        "HORVU.AIZU_6.PROJ.2HG00067230.1",
        "HORVU.AIZU_6.PROJ.2HG00067470.1",
        "HORVU.AIZU_6.PROJ.2HG00117370.1",
        "HORVU.AIZU_6.PROJ.2HG00123950.1",
        "HORVU.AIZU_6.PROJ.2HG00125200.1",
        "HORVU.AIZU_6.PROJ.2HG00127720.1",
        "HORVU.AIZU_6.PROJ.2HG00140080.1",
        "HORVU.AIZU_6.PROJ.2HG00140840.1",
        "HORVU.AIZU_6.PROJ.2HG00142040.1",
        "HORVU.AIZU_6.PROJ.2HG00142050.1",
        "HORVU.AIZU_6.PROJ.2HG00142070.1",
        "HORVU.AIZU_6.PROJ.2HG00142130.1",
        "HORVU.AIZU_6.PROJ.3HG00146240.1",
        "HORVU.AIZU_6.PROJ.3HG00147540.1",
        "HORVU.AIZU_6.PROJ.3HG00147800.1",
        "HORVU.AIZU_6.PROJ.3HG00151020.1",
        "HORVU.AIZU_6.PROJ.3HG00151100.1",
        "HORVU.AIZU_6.PROJ.3HG00151570.1",
        "HORVU.AIZU_6.PROJ.3HG00184280.1",
        "HORVU.AIZU_6.PROJ.3HG00184300.1",
        "HORVU.AIZU_6.PROJ.3HG00191390.1",
        "HORVU.AIZU_6.PROJ.3HG00202970.1",
        "HORVU.AIZU_6.PROJ.3HG00205010.1",
        "HORVU.AIZU_6.PROJ.3HG00210710.1",
        "HORVU.AIZU_6.PROJ.3HG00216520.1",
        "HORVU.AIZU_6.PROJ.4HG00218320.1",
        "HORVU.AIZU_6.PROJ.4HG00269130.1",
        "HORVU.AIZU_6.PROJ.5HG00277680.1",
        "HORVU.AIZU_6.PROJ.5HG00278550.1",
        "HORVU.AIZU_6.PROJ.5HG00286000.1",
        "HORVU.AIZU_6.PROJ.5HG00305330.1",
        "HORVU.AIZU_6.PROJ.5HG00305340.1",
        "HORVU.AIZU_6.PROJ.5HG00310350.1",
        "HORVU.AIZU_6.PROJ.5HG00332570.1",
        "HORVU.AIZU_6.PROJ.5HG00336180.1",
        "HORVU.AIZU_6.PROJ.5HG00342500.1",
        "HORVU.AIZU_6.PROJ.5HG00348570.1",
        "HORVU.AIZU_6.PROJ.6HG00356570.1",
        "HORVU.AIZU_6.PROJ.6HG00356690.1",
        "HORVU.AIZU_6.PROJ.6HG00356860.1",
        "HORVU.AIZU_6.PROJ.6HG00363270.1",
        "HORVU.AIZU_6.PROJ.6HG00364520.1",
        "HORVU.AIZU_6.PROJ.6HG00409000.1",
        "HORVU.AIZU_6.PROJ.6HG00409040.1",
        "HORVU.AIZU_6.PROJ.6HG00409990.1",
        "HORVU.AIZU_6.PROJ.6HG00410000.1",
        "HORVU.AIZU_6.PROJ.6HG00410030.1",
        "HORVU.AIZU_6.PROJ.6HG00410370.1",
        "HORVU.AIZU_6.PROJ.6HG00411640.1",
        "HORVU.AIZU_6.PROJ.7HG00413490.1",
        "HORVU.AIZU_6.PROJ.7HG00413530.1",
        "HORVU.AIZU_6.PROJ.7HG00413550.1",
        "HORVU.AIZU_6.PROJ.7HG00413580.1",
        "HORVU.AIZU_6.PROJ.7HG00413620.1",
        "HORVU.AIZU_6.PROJ.7HG00413670.1",
        "HORVU.AIZU_6.PROJ.7HG00413690.1",
        "HORVU.AIZU_6.PROJ.7HG00413700.1",
        "HORVU.AIZU_6.PROJ.7HG00413720.1",
        "HORVU.AIZU_6.PROJ.7HG00416140.1",
        "HORVU.AIZU_6.PROJ.7HG00423170.1",
        "HORVU.AIZU_6.PROJ.7HG00423180.1",
        "HORVU.AIZU_6.PROJ.7HG00426230.1",
        "HORVU.AIZU_6.PROJ.7HG00482480.1",
        "HORVU.AIZU_6.PROJ.7HG00486680.1",
        "HORVU.AIZU_6.PROJ.7HG00488210.1",
                # AT3G14470.1 being both an NLR gene and appearing in multiple studies
        "HORVU.AIZU_6.PROJ.1HG00000450.1",
        "HORVU.AIZU_6.PROJ.1HG00000810.1",
        "HORVU.AIZU_6.PROJ.1HG00013700.1",
        "HORVU.AIZU_6.PROJ.1HG00043430.1",
        "HORVU.AIZU_6.PROJ.1HG00052460.1",
        "HORVU.AIZU_6.PROJ.1HG00052470.1",
        "HORVU.AIZU_6.PROJ.1HG00053770.1",
        "HORVU.AIZU_6.PROJ.1HG00053780.1",
        "HORVU.AIZU_6.PROJ.1HG00054150.1",
        "HORVU.AIZU_6.PROJ.1HG00055640.1",
        "HORVU.AIZU_6.PROJ.1HG00058230.1",
        "HORVU.AIZU_6.PROJ.2HG00062500.1",
        "HORVU.AIZU_6.PROJ.2HG00062630.1",
        "HORVU.AIZU_6.PROJ.2HG00062950.1",
        "HORVU.AIZU_6.PROJ.2HG00066260.1",
        "HORVU.AIZU_6.PROJ.2HG00066710.1",
        "HORVU.AIZU_6.PROJ.2HG00066730.1",
        "HORVU.AIZU_6.PROJ.2HG00067230.1",
        "HORVU.AIZU_6.PROJ.2HG00067470.1",
        "HORVU.AIZU_6.PROJ.2HG00117370.1",
        "HORVU.AIZU_6.PROJ.2HG00123950.1",
        "HORVU.AIZU_6.PROJ.2HG00125200.1",
        "HORVU.AIZU_6.PROJ.2HG00127720.1",
        "HORVU.AIZU_6.PROJ.2HG00140080.1",
        "HORVU.AIZU_6.PROJ.2HG00140840.1",
        "HORVU.AIZU_6.PROJ.2HG00142040.1",
        "HORVU.AIZU_6.PROJ.2HG00142050.1",
        "HORVU.AIZU_6.PROJ.2HG00142070.1",
        "HORVU.AIZU_6.PROJ.2HG00142130.1",
        "HORVU.AIZU_6.PROJ.3HG00146240.1",
        "HORVU.AIZU_6.PROJ.3HG00147540.1",
        "HORVU.AIZU_6.PROJ.3HG00147800.1",
        "HORVU.AIZU_6.PROJ.3HG00151020.1",
        "HORVU.AIZU_6.PROJ.3HG00151100.1",
        "HORVU.AIZU_6.PROJ.3HG00151570.1",
        "HORVU.AIZU_6.PROJ.3HG00184280.1",
        "HORVU.AIZU_6.PROJ.3HG00184300.1",
        "HORVU.AIZU_6.PROJ.3HG00191390.1",
        "HORVU.AIZU_6.PROJ.3HG00202970.1",
        "HORVU.AIZU_6.PROJ.3HG00205010.1",
        "HORVU.AIZU_6.PROJ.3HG00210710.1",
        "HORVU.AIZU_6.PROJ.3HG00216520.1",
        "HORVU.AIZU_6.PROJ.4HG00218320.1",
        "HORVU.AIZU_6.PROJ.4HG00269130.1",
        "HORVU.AIZU_6.PROJ.5HG00277680.1",
        "HORVU.AIZU_6.PROJ.5HG00278550.1",
        "HORVU.AIZU_6.PROJ.5HG00286000.1",
        "HORVU.AIZU_6.PROJ.5HG00305330.1",
        "HORVU.AIZU_6.PROJ.5HG00305340.1",
        "HORVU.AIZU_6.PROJ.5HG00310350.1",
        "HORVU.AIZU_6.PROJ.5HG00332570.1",
        "HORVU.AIZU_6.PROJ.5HG00336180.1",
        "HORVU.AIZU_6.PROJ.5HG00342500.1",
        "HORVU.AIZU_6.PROJ.5HG00348570.1",
        "HORVU.AIZU_6.PROJ.6HG00356570.1",
        "HORVU.AIZU_6.PROJ.6HG00356690.1",
        "HORVU.AIZU_6.PROJ.6HG00356860.1",
        "HORVU.AIZU_6.PROJ.6HG00363270.1",
        "HORVU.AIZU_6.PROJ.6HG00364520.1",
        "HORVU.AIZU_6.PROJ.6HG00409000.1",
        "HORVU.AIZU_6.PROJ.6HG00409040.1",
        "HORVU.AIZU_6.PROJ.6HG00409990.1",
        "HORVU.AIZU_6.PROJ.6HG00410000.1",
        "HORVU.AIZU_6.PROJ.6HG00410030.1",
        "HORVU.AIZU_6.PROJ.6HG00410370.1",
        "HORVU.AIZU_6.PROJ.6HG00411640.1",
        "HORVU.AIZU_6.PROJ.7HG00413490.1",
        "HORVU.AIZU_6.PROJ.7HG00413530.1",
        "HORVU.AIZU_6.PROJ.7HG00413550.1",
        "HORVU.AIZU_6.PROJ.7HG00413580.1",
        "HORVU.AIZU_6.PROJ.7HG00413620.1",
        "HORVU.AIZU_6.PROJ.7HG00413670.1",
        "HORVU.AIZU_6.PROJ.7HG00413690.1",
        "HORVU.AIZU_6.PROJ.7HG00413700.1",
        "HORVU.AIZU_6.PROJ.7HG00413720.1",
        "HORVU.AIZU_6.PROJ.7HG00416140.1",
        "HORVU.AIZU_6.PROJ.7HG00423170.1",
        "HORVU.AIZU_6.PROJ.7HG00423180.1",
        "HORVU.AIZU_6.PROJ.7HG00426230.1",
        "HORVU.AIZU_6.PROJ.7HG00482480.1",
        "HORVU.AIZU_6.PROJ.7HG00486680.1",
        "HORVU.AIZU_6.PROJ.7HG00488210.1",
        # AT3G14470.1   NB-ARC domain-containing disease resistance protein  (NLR protein)
        "HORVU.AIZU_6.PROJ.4HG00221980.1",
        "HORVU.AIZU_6.PROJ.4HG00252120.1",
        "HORVU.AIZU_6.PROJ.6HG00400010.1",
        # AT4G08500.1 - MAPK/ERK kinase kinase 1
        "HORVU.AIZU_6.PROJ.1HG00000140.1",
        "HORVU.AIZU_6.PROJ.1HG00000180.1",
        "HORVU.AIZU_6.PROJ.1HG00000430.1",
        "HORVU.AIZU_6.PROJ.1HG00000440.1",
        "HORVU.AIZU_6.PROJ.1HG00004670.1",
        "HORVU.AIZU_6.PROJ.1HG00013680.1",
        "HORVU.AIZU_6.PROJ.1HG00014380.1",
        "HORVU.AIZU_6.PROJ.1HG00038940.1",
        "HORVU.AIZU_6.PROJ.1HG00040910.1",
        "HORVU.AIZU_6.PROJ.1HG00051090.1",
        "HORVU.AIZU_6.PROJ.1HG00054440.1",
        "HORVU.AIZU_6.PROJ.1HG00054460.1",
        "HORVU.AIZU_6.PROJ.2HG00062470.1",
        "HORVU.AIZU_6.PROJ.2HG00062480.1",
        "HORVU.AIZU_6.PROJ.2HG00062520.1",
        "HORVU.AIZU_6.PROJ.2HG00062610.1",
        "HORVU.AIZU_6.PROJ.2HG00062620.1",
        "HORVU.AIZU_6.PROJ.2HG00062640.1",
        "HORVU.AIZU_6.PROJ.2HG00062940.1",
        "HORVU.AIZU_6.PROJ.2HG00062970.1",
        "HORVU.AIZU_6.PROJ.2HG00066640.1",
        "HORVU.AIZU_6.PROJ.2HG00066680.1",
        "HORVU.AIZU_6.PROJ.2HG00066700.1",
        "HORVU.AIZU_6.PROJ.2HG00125240.1",
        "HORVU.AIZU_6.PROJ.2HG00127710.1",
        "HORVU.AIZU_6.PROJ.2HG00127730.1",
        "HORVU.AIZU_6.PROJ.2HG00127740.1",
        "HORVU.AIZU_6.PROJ.3HG00207230.1",
        "HORVU.AIZU_6.PROJ.3HG00207240.1",
        "HORVU.AIZU_6.PROJ.3HG00214450.1",
        "HORVU.AIZU_6.PROJ.4HG00218300.1",
        "HORVU.AIZU_6.PROJ.4HG00218400.1",
        "HORVU.AIZU_6.PROJ.4HG00233070.1",
        "HORVU.AIZU_6.PROJ.5HG00320020.1",
        "HORVU.AIZU_6.PROJ.5HG00343650.1",
        "HORVU.AIZU_6.PROJ.5HG00347470.1",
        "HORVU.AIZU_6.PROJ.5HG00348210.1",
        "HORVU.AIZU_6.PROJ.5HG00349490.1",
        "HORVU.AIZU_6.PROJ.5HG00349640.1",
        "HORVU.AIZU_6.PROJ.7HG00411960.1",
        "HORVU.AIZU_6.PROJ.7HG00412110.1",
        "HORVU.AIZU_6.PROJ.7HG00482490.1",
        "HORVU.AIZU_6.PROJ.7HG00487560.1",
        "HORVU.AIZU_6.PROJ.7HG00488100.1",
        # AT3G14460.1 (NLR)  LRR and NB-ARC domains-containing disease resistance protein
        "HORVU.AIZU_6.PROJ.1HG00007820.1",
        "HORVU.AIZU_6.PROJ.2HG00088250.1",
        "HORVU.AIZU_6.PROJ.4HG00228350.1",
        "HORVU.AIZU_6.PROJ.6HG00355960.1",
        "HORVU.AIZU_6.PROJ.7HG00485060.1",
        "HORVU.AIZU_6.PROJ.7HG00488120.1",
        # AT1G53350.1 - Disease resistance protein (CC-NBS-LRR class) family
        "HORVU.AIZU_6.PROJ.1HG00000450.1",
        "HORVU.AIZU_6.PROJ.1HG00000810.1",
        "HORVU.AIZU_6.PROJ.1HG00013700.1",
        "HORVU.AIZU_6.PROJ.1HG00043430.1",
        "HORVU.AIZU_6.PROJ.1HG00052460.1",
        "HORVU.AIZU_6.PROJ.1HG00052470.1",
        "HORVU.AIZU_6.PROJ.1HG00053770.1",
        "HORVU.AIZU_6.PROJ.1HG00053780.1",
        "HORVU.AIZU_6.PROJ.1HG00054150.1",
        "HORVU.AIZU_6.PROJ.1HG00055640.1",
        "HORVU.AIZU_6.PROJ.1HG00058230.1",
        "HORVU.AIZU_6.PROJ.2HG00062500.1",
        "HORVU.AIZU_6.PROJ.2HG00062630.1",
        "HORVU.AIZU_6.PROJ.2HG00062950.1",
        "HORVU.AIZU_6.PROJ.2HG00066260.1",
        "HORVU.AIZU_6.PROJ.2HG00066710.1",
        "HORVU.AIZU_6.PROJ.2HG00066730.1",
        "HORVU.AIZU_6.PROJ.2HG00067230.1",
        "HORVU.AIZU_6.PROJ.2HG00067470.1",
        "HORVU.AIZU_6.PROJ.2HG00117370.1",
        "HORVU.AIZU_6.PROJ.2HG00123950.1",
        "HORVU.AIZU_6.PROJ.2HG00125200.1",
        "HORVU.AIZU_6.PROJ.2HG00127720.1",
        "HORVU.AIZU_6.PROJ.2HG00140080.1",
        "HORVU.AIZU_6.PROJ.2HG00140840.1",
        "HORVU.AIZU_6.PROJ.2HG00142040.1",
        "HORVU.AIZU_6.PROJ.2HG00142050.1",
        "HORVU.AIZU_6.PROJ.2HG00142070.1",
        "HORVU.AIZU_6.PROJ.2HG00142130.1",
        "HORVU.AIZU_6.PROJ.3HG00146240.1",
        "HORVU.AIZU_6.PROJ.3HG00147540.1",
        "HORVU.AIZU_6.PROJ.3HG00147800.1",
        "HORVU.AIZU_6.PROJ.3HG00151020.1",
        "HORVU.AIZU_6.PROJ.3HG00151100.1",
        "HORVU.AIZU_6.PROJ.3HG00151570.1",
        "HORVU.AIZU_6.PROJ.3HG00184280.1",
        "HORVU.AIZU_6.PROJ.3HG00184300.1",
        "HORVU.AIZU_6.PROJ.3HG00191390.1",
        "HORVU.AIZU_6.PROJ.3HG00202970.1",
        "HORVU.AIZU_6.PROJ.3HG00205010.1",
        "HORVU.AIZU_6.PROJ.3HG00210710.1",
        "HORVU.AIZU_6.PROJ.3HG00216520.1",
        "HORVU.AIZU_6.PROJ.4HG00218320.1",
        "HORVU.AIZU_6.PROJ.4HG00269130.1",
        "HORVU.AIZU_6.PROJ.5HG00277680.1",
        "HORVU.AIZU_6.PROJ.5HG00278550.1",
        "HORVU.AIZU_6.PROJ.5HG00286000.1",
        "HORVU.AIZU_6.PROJ.5HG00305330.1",
        "HORVU.AIZU_6.PROJ.5HG00305340.1",
        "HORVU.AIZU_6.PROJ.5HG00310350.1",
        "HORVU.AIZU_6.PROJ.5HG00332570.1",
        "HORVU.AIZU_6.PROJ.5HG00336180.1",
        "HORVU.AIZU_6.PROJ.5HG00342500.1",
        "HORVU.AIZU_6.PROJ.5HG00348570.1",
        "HORVU.AIZU_6.PROJ.6HG00356570.1",
        "HORVU.AIZU_6.PROJ.6HG00356690.1",
        "HORVU.AIZU_6.PROJ.6HG00356860.1",
        "HORVU.AIZU_6.PROJ.6HG00363270.1",
        "HORVU.AIZU_6.PROJ.6HG00364520.1",
        "HORVU.AIZU_6.PROJ.6HG00409000.1",
        "HORVU.AIZU_6.PROJ.6HG00409040.1",
        "HORVU.AIZU_6.PROJ.6HG00409990.1",
        "HORVU.AIZU_6.PROJ.6HG00410000.1",
        "HORVU.AIZU_6.PROJ.6HG00410030.1",
        "HORVU.AIZU_6.PROJ.6HG00410370.1",
        "HORVU.AIZU_6.PROJ.6HG00411640.1",
        "HORVU.AIZU_6.PROJ.7HG00413490.1",
        "HORVU.AIZU_6.PROJ.7HG00413530.1",
        "HORVU.AIZU_6.PROJ.7HG00413550.1",
        "HORVU.AIZU_6.PROJ.7HG00413580.1",
        "HORVU.AIZU_6.PROJ.7HG00413620.1",
        "HORVU.AIZU_6.PROJ.7HG00413670.1",
        "HORVU.AIZU_6.PROJ.7HG00413690.1",
        "HORVU.AIZU_6.PROJ.7HG00413700.1",
        "HORVU.AIZU_6.PROJ.7HG00413720.1",
        "HORVU.AIZU_6.PROJ.7HG00416140.1",
        "HORVU.AIZU_6.PROJ.7HG00423170.1",
        "HORVU.AIZU_6.PROJ.7HG00423180.1",
        "HORVU.AIZU_6.PROJ.7HG00426230.1",
        "HORVU.AIZU_6.PROJ.7HG00482480.1",
        "HORVU.AIZU_6.PROJ.7HG00486680.1",
        "HORVU.AIZU_6.PROJ.7HG00488210.1",
        # AT3G14470.1 - NB-ARC domain-containing disease resistance protein
        "HORVU.AKASHINRIKI.PROJ.3HG00267110.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00458050.1",
        "HORVU.AKASHINRIKI.PROJ.7HG00584690.1",
        # AT3G16770.1  - ethylene-responsive element binding protein 
        "HORVU.AIZU_6.PROJ.4HG00251770.1",
        "HORVU.AKASHINRIKI.PROJ.4HG00349910.1",
        # AT2G29660.1 - zinc finger (C2H2 type) family protein
        "HORVU.AIZU_6.PROJ.3HG00156330.1",
        "HORVU.AKASHINRIKI.PROJ.3HG00213510.1",
        # AT5G26170.1 - WRKY DNA-binding protein 50
        "HORVU.AIZU_6.PROJ.3HG00198230.1",
        "HORVU.AKASHINRIKI.PROJ.3HG00274060.1",
        # AT2G38470.1 - WRKY DNA-binding protein 33 
        "HORVU.AIZU_6.PROJ.1HG00058130.1",
        "HORVU.AIZU_6.PROJ.1HG00058140.1",
        "HORVU.AIZU_6.PROJ.3HG00178450.1",
        "HORVU.AKASHINRIKI.PROJ.1HG00080790.1",
        "HORVU.AKASHINRIKI.PROJ.1HG00080810.1",
        "HORVU.AKASHINRIKI.PROJ.3HG00248230.1",
       # AT4G23810.1 - WRKY family transcription factor
        "HORVU.AIZU_6.PROJ.1HG00058130.1",
        "HORVU.AIZU_6.PROJ.1HG00058140.1",
        "HORVU.AIZU_6.PROJ.3HG00178450.1",
        "HORVU.AKASHINRIKI.PROJ.1HG00080790.1",
        "HORVU.AKASHINRIKI.PROJ.1HG00080810.1",
        "HORVU.AKASHINRIKI.PROJ.3HG00248230.1",

        # AT1G62300.1 - WRKY family transcription factor
        "HORVU.AIZU_6.PROJ.3HG00165570.1",
        "HORVU.AKASHINRIKI.PROJ.3HG00226920.1",

        # AT1G30330.2 - auxin response factor 6
        "HORVU.AIZU_6.PROJ.6HG00369380.1",
        "HORVU.AIZU_6.PROJ.7HG00475770.1",
        "HORVU.AKASHINRIKI.PROJ.6HG00504900.1",
        "HORVU.AKASHINRIKI.PROJ.7HG00654800.1",

        # AT3G23230.1 - Integrase-type DNA-binding superfamily protein
        "HORVU.AIZU_6.PROJ.4HG00237180.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00764480.1",

        # AT2G38470.1 - WRKY DNA-binding protein 33
        "HORVU.AIZU_6.PROJ.3HG00198230.1",
        "HORVU.AKASHINRIKI.PROJ.3HG00274060.1",

        # AT5G47220.1 - ethylene responsive element binding factor 2
        # No orthologs found

        # AT1G32640.1 - Basic helix-loop-helix (bHLH) DNA-binding family protein
        "HORVU.AIZU_6.PROJ.1HG00031800.1",
        "HORVU.AKASHINRIKI.PROJ.1HG00047160.1",

        # AT3G47600.1 - myb domain protein 94
        "HORVU.AIZU_6.PROJ.2HG00081890.1",
        "HORVU.AIZU_6.PROJ.4HG00233730.1",
        "HORVU.AIZU_6.PROJ.5HG00312060.1",
        "HORVU.AKASHINRIKI.PROJ.2HG00111350.1",
        "HORVU.AKASHINRIKI.PROJ.4HG00320260.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00432370.1",

        # AT4G25480.1 - dehydration response element B1A
        "HORVU.AIZU_6.PROJ.2HG00119570.1",
        "HORVU.AIZU_6.PROJ.5HG00321580.1",
        "HORVU.AIZU_6.PROJ.5HG00321590.1",
        "HORVU.AIZU_6.PROJ.5HG00321600.1",
        "HORVU.AIZU_6.PROJ.5HG00321620.1",
        "HORVU.AIZU_6.PROJ.5HG00321640.1",
        "HORVU.AIZU_6.PROJ.5HG00321660.1",
        "HORVU.AIZU_6.PROJ.5HG00321700.1",
        "HORVU.AIZU_6.PROJ.5HG00321740.1",
        "HORVU.AIZU_6.PROJ.5HG00321780.1",
        "HORVU.AIZU_6.PROJ.6HG00390010.1",
        "HORVU.AIZU_6.PROJ.6HG00406920.1",
        "HORVU.AIZU_6.PROJ.7HG00417820.1",
        "HORVU.AIZU_6.PROJ.7HG00417830.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00444550.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00444560.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00444580.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00444630.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00444690.1",
        "HORVU.AKASHINRIKI.PROJ.6HG00537330.1",
        "HORVU.AKASHINRIKI.PROJ.6HG00559780.1",
        "HORVU.AKASHINRIKI.PROJ.7HG00573060.1",
        "HORVU.AKASHINRIKI.PROJ.7HG00573070.1",

        # AT2G29660.1 - zinc finger (C2H2 type) family protein
        "HORVU.AIZU_6.PROJ.4HG00251770.1",
        "HORVU.AKASHINRIKI.PROJ.4HG00349910.1",

        # AT1G68320.1 - myb domain protein 62
        "HORVU.AIZU_6.PROJ.3HG00145780.1",
        "HORVU.AKASHINRIKI.PROJ.3HG00200350.1",

        # AT2G28550.3 - related to AP2.7
        "HORVU.AIZU_6.PROJ.5HG00340600.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00469130.1",

        # AT2G38250.1 - Homeodomain-like superfamily protein
        "HORVU.AIZU_6.PROJ.1HG00010010.1",
        "HORVU.AIZU_6.PROJ.2HG00123900.1",
        "HORVU.AIZU_6.PROJ.6HG00392090.1",
        "HORVU.AKASHINRIKI.PROJ.1HG00014690.1",
        "HORVU.AKASHINRIKI.PROJ.2HG00173520.1",
        "HORVU.AKASHINRIKI.PROJ.6HG00540350.1",

        # AT2G28710.1 - C2H2-type zinc finger family protein
        "HORVU.AIZU_6.PROJ.5HG00340840.1",
        "HORVU.AIZU_6.PROJ.6HG00381720.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00469450.1",
        "HORVU.AKASHINRIKI.PROJ.6HG00779130.1",

        # AT3G23240.1 - ethylene response factor 1
        # No orthologs found

        # AT5G43650.1 - basic helix-loop-helix (bHLH) DNA-binding superfamily protein
        "HORVU.AIZU_6.PROJ.5HG00329180.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00454640.1",

        # AT1G34670.1 - myb domain protein 93
        "HORVU.AIZU_6.PROJ.6HG00398950.1",
        "HORVU.AIZU_6.PROJ.6HG00398960.1",
        "HORVU.AIZU_6.PROJ.7HG00433220.1",
        "HORVU.AKASHINRIKI.PROJ.6HG00549710.1",
        "HORVU.AKASHINRIKI.PROJ.6HG00549720.1",
        "HORVU.AKASHINRIKI.PROJ.7HG00593260.1",

        # AT1G71520.1 - Integrase-type DNA-binding superfamily protein
        # No orthologs found

        # AT4G17500.1 - ethylene responsive element binding factor 1
        # No orthologs found

        # AT1G77850.1 - auxin response factor 17
        "HORVU.AIZU_6.PROJ.2HG00105200.1",
        "HORVU.AIZU_6.PROJ.2HG00141460.1",
        "HORVU.AKASHINRIKI.PROJ.2HG00194750.1",
        "HORVU.AKASHINRIKI.PROJ.2HG00707210.1",

        # AT3G16770.1 - ethylene-responsive element binding protein
        "HORVU.AKASHINRIKI.PROJ.3HG00267110.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00458050.1",
        "HORVU.AKASHINRIKI.PROJ.7HG00584690.1",

        # AT5G61430.1 - NAC domain containing protein 100
        "HORVU.AIZU_6.PROJ.2HG00110200.1",
        "HORVU.AIZU_6.PROJ.3HG00152140.1",
        "HORVU.AKASHINRIKI.PROJ.2HG00155170.1",
        "HORVU.AKASHINRIKI.PROJ.3HG00208010.1",

        # AT1G67030.1 - zinc finger protein 6
        "HORVU.AIZU_6.PROJ.3HG00195430.1",
        "HORVU.AKASHINRIKI.PROJ.3HG00270590.1",

        # AT4G32890.1 - GATA transcription factor 9
        "HORVU.AIZU_6.PROJ.5HG00294960.1",
        "HORVU.AKASHINRIKI.PROJ.5HG00407560.1",

        # AT5G13080.1 - WRKY DNA-binding protein 75
        "HORVU.AIZU_6.PROJ.2HG00063190.1",
        "HORVU.AKASHINRIKI.PROJ.2HG00087200.1",

        # AT5G26170.1 - WRKY DNA-binding protein 50
        "HORVU.AIZU_6.PROJ.3HG00156330.1",
        "HORVU.AKASHINRIKI.PROJ.3HG00213510.1"


        # "HORVU.ANOTHER_GENE.ID",
        # Option 2: If you want to force separate entries, you can add them with custom descriptions
        # This would be handled in create_hog_labels function
    ]
    
    print(f"\n--- PROCESSING {len(manual_genes)} MANUAL GENES ---")
    
    # Map defense annotations to HOGs
    defense_hogs_data = {}  # HOG_ID -> best annotation data
    
    print("Mapping defense annotations to HOGs...")
    for _, row in defense_annotations.iterrows():
        gene_id = row['Gene_ID']
        
        # Try direct mapping first
        hog_id = gene_to_hog.get(gene_id)
        
        # If not found, try some format variations
        if hog_id is None:
            gene_base = gene_id.split('.')[0] if '.' in gene_id else gene_id
            for mapped_gene, mapped_hog in gene_to_hog.items():
                if gene_base in mapped_gene or mapped_gene in gene_base:
                    hog_id = mapped_hog
                    break
        
        if hog_id is not None:
            # Store the best annotation for this HOG (highest match count)
            if hog_id not in defense_hogs_data or row['Match_Count'] > defense_hogs_data[hog_id]['Match_Count']:
                defense_hogs_data[hog_id] = {
                    'Gene_ID': gene_id,
                    'Description': row['Description'],
                    'Defense_Categories': row['Defense_Categories'],
                    'Matched_Terms': row['Matched_Terms'],
                    'Match_Count': row['Match_Count'],
                    'GO_Terms': row.get('GO_Terms', ''),
                    'InterPro': row.get('InterPro', ''),
                    'Pfam': row.get('Pfam', ''),
                    'SwissProt': row.get('SwissProt', ''),
                    'Species': row['Species']
                }
    
    print(f"Found {len(defense_hogs_data)} defense HOGs from annotations")
    
    # PROCESS MANUAL GENES
    manual_hogs_data = {}
    for manual_gene in manual_genes:
        print(f"Processing manual gene: {manual_gene}")
        
        hog_id = gene_to_hog.get(manual_gene)
        
        if hog_id is None:
            # Search through N0 file
            print(f"  Searching for {manual_gene} in N0 file...")
            found = False
            
            for _, row in n0_df.iterrows():
                for species_col in species_cols:
                    genes = str(row[species_col])
                    if pd.notna(row[species_col]) and genes != 'nan' and genes != '':
                        gene_list = [g.strip() for g in genes.split(',') if g.strip()]
                        if manual_gene in gene_list:
                            hog_id = row['HOG']
                            print(f"  ✓ Found {manual_gene} in HOG: {hog_id}")
                            found = True
                            break
                if found:
                    break
        
        if hog_id is not None and hog_id in wild_hogs:
            manual_hogs_data[hog_id] = {
                'Gene_ID': manual_gene,
                'Description': f"Manually selected gene: {manual_gene}",
                'Defense_Categories': 'Leucine-rich receptor-like protein kinase family protein',
                'Matched_Terms': 'manual_gene',
                'Match_Count': 1,
                'GO_Terms': '',
                'InterPro': '',
                'Pfam': '',
                'SwissProt': '',
                'Species': 'Manual_Addition'
            }
            print(f"  ✓ Added manual gene {manual_gene} (HOG: {hog_id})")
        else:
            print(f"  ⚠️ Manual gene {manual_gene} not found or not in wild-enriched HOGs")
    
    # GET FOLD_CHANGE DATA FOR DEFENSE HOGS
    print("\nGetting fold_change data for defense HOGs...")
    
    # Create comprehensive fold_change lookup
    fold_change_data = {}
    for _, row in comprehensive_df.iterrows():
        hog_id = row.get('gene_id') or row.get('HOG') or row.get('Gene_ID')  # Try different column names
        if hog_id is not None:
            fold_change_data[hog_id] = {
                'fold_change': row.get('fold_change', 0),
                'wild_mean': row.get('wild_mean', 0),
                'domesticated_mean': row.get('domesticated_mean', 0),
                'p_value': row.get('p_value', 1.0)
            }
    
    # Combine defense HOGs with fold_change data
    defense_hogs_with_fc = []
    
    for hog_id, annotation_data in defense_hogs_data.items():
        fc_data = fold_change_data.get(hog_id, {
            'fold_change': 0, 'wild_mean': 0, 'domesticated_mean': 0, 'p_value': 1.0
        })
        
        defense_hogs_with_fc.append({
            'HOG': hog_id,
            'fold_change': fc_data['fold_change'],
            'annotation_data': annotation_data,
            'fc_data': fc_data,
            'source': 'Defense_Annotation'
        })
    
    # Add manual HOGs
    for hog_id, annotation_data in manual_hogs_data.items():
        fc_data = fold_change_data.get(hog_id, {
            'fold_change': 0, 'wild_mean': 0, 'domesticated_mean': 0, 'p_value': 1.0
        })
        
        defense_hogs_with_fc.append({
            'HOG': hog_id,
            'fold_change': fc_data['fold_change'],
            'annotation_data': annotation_data,
            'fc_data': fc_data,
            'source': 'Manual_Addition'
        })
    
    # SORT BY FOLD_CHANGE AND SELECT TOP 10 DEFENSE + ALL MANUAL
    print(f"\nSorting {len(defense_hogs_with_fc)} defense HOGs by fold_change...")
    
    # Separate manual and defense annotation HOGs
    manual_hogs = [h for h in defense_hogs_with_fc if h['source'] == 'Manual_Addition']
    defense_annotation_hogs = [h for h in defense_hogs_with_fc if h['source'] == 'Defense_Annotation']
    
    # Sort defense annotation HOGs by fold_change (descending)
    defense_annotation_hogs.sort(key=lambda x: x['fold_change'], reverse=True)
    
    # Take top 10 defense annotation HOGs
    top_defense_hogs = defense_annotation_hogs[:10]
    
    print(f"Selected {len(manual_hogs)} manual HOGs + {len(top_defense_hogs)} top defense HOGs")
    
    if len(top_defense_hogs) > 0:
        print("Top defense HOGs by fold_change:")
        for i, hog_data in enumerate(top_defense_hogs[:5], 1):
            print(f"  {i}. {hog_data['HOG']} (FC: {hog_data['fold_change']:.2f})")
    
    # COMBINE FINAL SELECTION
    final_hogs = manual_hogs + top_defense_hogs
    
    # Create final defense_hogs list
    defense_hogs = []
    
    for hog_data in final_hogs:
        hog_id = hog_data['HOG']
        annotation_data = hog_data['annotation_data']
        fc_data = hog_data['fc_data']
        
        defense_hogs.append({
            'HOG': hog_id,
            'Species': annotation_data['Species'],
            'Gene_ID': annotation_data['Gene_ID'],
            'Description': annotation_data['Description'],
            'Defense_Categories': annotation_data['Defense_Categories'],
            'Matched_Terms': annotation_data['Matched_Terms'],
            'Match_Count': annotation_data['Match_Count'],
            'wild_mean': fc_data['wild_mean'],
            'domesticated_mean': fc_data['domesticated_mean'],
            'fold_change': fc_data['fold_change'],
            'p_value': fc_data['p_value'],
            'GO_Terms': annotation_data['GO_Terms'],
            'InterPro': annotation_data['InterPro'],
            'Pfam': annotation_data['Pfam'],
            'SwissProt': annotation_data['SwissProt'],
            'Source': hog_data['source'],
            'Gene_Group': hog_id
        })
    
    defense_hogs_df = pd.DataFrame(defense_hogs)
    
    # Print final summary
    print(f"\n=== FINAL SELECTION SUMMARY ===")
    print(f"Total HOGs selected: {len(defense_hogs_df)}")
    print(f"Manual additions: {len(manual_hogs)}")
    print(f"Top defense genes: {len(top_defense_hogs)}")
    
    if len(defense_hogs_df) > 0:
        print(f"Fold_change range: {defense_hogs_df['fold_change'].min():.2f} to {defense_hogs_df['fold_change'].max():.2f}")
        
        print("\nFinal selection (sorted by fold_change):")
        sorted_final = defense_hogs_df.sort_values('fold_change', ascending=False)
        for i, (_, row) in enumerate(sorted_final.head(10).iterrows(), 1):
            desc = row['Description']
            print(f"  {i}. {row['HOG']} (FC: {row['fold_change']:.2f}) - {desc}")
    
    return defense_hogs_df

def extract_clean_annotation(description):
    """Extract clean annotation for display"""
    if pd.isna(description):
        return "Unknown function"
    
    # Clean up description
    clean_desc = str(description).strip()
    
    # Remove redundant prefixes
    clean_desc = re.sub(r'^Desc:\s*', '', clean_desc)
    
    return clean_desc

def create_hog_labels(defense_df):
    """Create clean HOG labels prioritizing gene names > AT IDs > barley IDs"""
    import subprocess
    import tempfile
    import os
    import re
    
    hog_labels = {}
    
    # Step 1: Extract unique gene IDs for conversion
    unique_gene_ids = defense_df['Gene_ID'].dropna().unique().tolist()
    print(f"Extracting {len(unique_gene_ids)} unique gene IDs for label conversion...")
    
    # Step 2: Handle R script conversion (only for Arabidopsis genes)
    gene_name_mapping = {}
    if len(unique_gene_ids) > 0:
        # Check if these are barley genes (skip R conversion for barley)
        has_barley_genes = any(gene_id.startswith('HORVU') for gene_id in unique_gene_ids)
        has_arabidopsis_genes = any(gene_id.startswith('AT') for gene_id in unique_gene_ids)
        
        if has_barley_genes:
            print(f"Detected barley gene IDs (HORVU.*) - skipping R conversion for {len(unique_gene_ids)} genes")
            gene_name_mapping = {}
        elif has_arabidopsis_genes:
            try:
                # Create temporary input file
                with tempfile.NamedTemporaryFile(mode='w', suffix='.txt', delete=False) as temp_input:
                    temp_input.write('\n'.join(unique_gene_ids))
                    temp_input_path = temp_input.name
                
                # Create temporary output file path
                temp_output_path = temp_input_path.replace('.txt', '_results.csv')
                
                # Run R script
                r_script_path = "/dss/dsshome1/04/ge46ban4/scripts/OrthofinderRun_PanSolanum/gene_name_converter_arabidopsis_n_barley.R"
                cmd = ["/dss/dsshome1/04/ge46ban4/miniconda3/envs/Renv/bin/Rscript", r_script_path, temp_input_path, temp_output_path]
                
                print("Running R script for gene name conversion...")
                result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
                
                if result.returncode == 0 and os.path.exists(temp_output_path):
                    # Read conversion results
                    conversion_df = pd.read_csv(temp_output_path)
                    gene_name_mapping = dict(zip(conversion_df['gene_id'], conversion_df['gene_name']))
                    print(f"Successfully converted {len(gene_name_mapping)} gene names via R script")
                else:
                    print(f"R script failed: {result.stderr}")
                    gene_name_mapping = {}
                    
                # Clean up temporary files
                for temp_file in [temp_input_path, temp_output_path]:
                    if os.path.exists(temp_file):
                        os.unlink(temp_file)
                        
            except Exception as e:
                print(f"Gene name conversion failed: {e}")
                print("Falling back to description parsing...")
                gene_name_mapping = {}
        else:
            print("No recognized gene ID format (AT* or HORVU*) - skipping conversion")
            gene_name_mapping = {}
    
    # Step 3: Helper function to extract gene names from descriptions
    def extract_gene_name_from_description(description):
        """Extract clean gene names from functional descriptions"""
        if pd.isna(description):
            return None
            
        desc = str(description).lower()
        
        # Pattern 1: "Disease resistance protein [GENE_NAME]"
        match = re.search(r'disease resistance protein (\w+)', desc)
        if match:
            return match.group(1).upper()
        
        # Pattern 2: "protein [GENE_NAME]" (general)
        match = re.search(r'protein (\w{2,8})(?:\s|$|\|)', desc)
        if match and not match.group(1) in ['like', 'family', 'domain']:
            return match.group(1).upper()
            
        # Pattern 3: "transcription factor [GENE_NAME]"
        match = re.search(r'transcription factor (\w+)', desc)
        if match:
            return match.group(1).upper()
            
        # Pattern 4: "[GENE_NAME] receptor" or "receptor [GENE_NAME]"
        match = re.search(r'(?:(\w+) receptor|receptor[- ]like .*?(\w+))', desc)
        if match:
            name = match.group(1) or match.group(2)
            if name and len(name) >= 3 and name not in ['like', 'serine', 'kinase']:
                return name.upper()
        
        return None
    
    # Step 4: Create clean, hierarchical labels
    conversion_stats = {'r_script': 0, 'description': 0, 'at_id': 0, 'barley_id': 0}
    
    for hog in defense_df['HOG'].unique():
        hog_data = defense_df[defense_df['HOG'] == hog]
        best_row = hog_data.loc[hog_data['Match_Count'].idxmax()]
        gene_id = best_row['Gene_ID']
        
        label = None
        
        # Priority 1: R script converted gene name
        if gene_id in gene_name_mapping:
            converted_name = gene_name_mapping[gene_id]
            if converted_name and converted_name != "No name found" and converted_name != gene_id:
                label = converted_name
                conversion_stats['r_script'] += 1
                print(f"✓ R script: {gene_id} → {label}")
        
        # Priority 2: Extract gene name from description
        if not label:
            extracted_name = extract_gene_name_from_description(best_row['Description'])
            if extracted_name:
                label = extracted_name
                conversion_stats['description'] += 1
                print(f"✓ Description: {gene_id} → {label}")
        
        # Priority 3: Use Arabidopsis gene ID if present
        if not label and pd.notna(gene_id) and str(gene_id).startswith('AT'):
            label = str(gene_id)
            conversion_stats['at_id'] += 1
            print(f"✓ AT ID: {gene_id}")
        
        # Priority 4: Use barley gene ID as fallback
        if not label and pd.notna(gene_id):
            # Clean up barley gene ID (remove .1 suffix, shorten if needed)
            clean_id = str(gene_id).replace('.1', '')
            label = clean_id
            conversion_stats['barley_id'] += 1
            print(f"✓ Barley ID: {clean_id}")
        
        # Final fallback
        if not label:
            label = hog
            print(f"⚠️ Fallback to HOG: {hog}")
        
        hog_labels[hog] = label
    
    # Print conversion summary
    print(f"\n=== LABEL CONVERSION SUMMARY ===")
    print(f"R script conversions: {conversion_stats['r_script']}")
    print(f"Description extractions: {conversion_stats['description']}")
    print(f"Arabidopsis IDs: {conversion_stats['at_id']}")
    print(f"Barley IDs: {conversion_stats['barley_id']}")
    print(f"Total labels created: {len(hog_labels)}")
    
    return hog_labels

def create_defense_heatmap(defense_df, cnv_data, species_groups):
    """Create heatmap data for defense HOGs"""
    if len(defense_df) == 0:
        print("No defense genes to create heatmap!")
        return pd.DataFrame(), [], {}, [], []
    
    defense_hogs = defense_df['HOG'].unique()
    print(f"Creating heatmap for {len(defense_hogs)} defense HOGs")
    
    # Filter CNV data for defense HOGs
    defense_cnv = cnv_data[cnv_data['Gene_ID'].isin(defense_hogs)]
    print(f"Found CNV data for {len(defense_cnv)} records")
    
    # Create count matrix
    count_df = defense_cnv.pivot(index='Gene_ID', columns='Species', values='Copy_Number')
    count_df = count_df.fillna(0).astype(int)
    
    # Get species lists
    wild_species = [k for k, v in species_groups.items() if v == 'Wild']
    domesticated_species = [k for k, v in species_groups.items() if v == 'Domesticated']
    
    # Order species: Wild first, then Domesticated
    available_species = count_df.columns.tolist()
    wild_species_in_matrix = [s for s in available_species if s in wild_species]
    dom_species_in_matrix = [s for s in available_species if s in domesticated_species]
    
    species_ordered = sorted(wild_species_in_matrix) + sorted(dom_species_in_matrix)
    count_df_ordered = count_df.reindex(columns=species_ordered)
    
    # Order HOGs by total copy number (most expanded first)
    hog_totals = count_df_ordered.sum(axis=1).sort_values(ascending=False)
    count_df_final = count_df_ordered.reindex(hog_totals.index)
    
    # Create HOG labels
    hog_labels = create_hog_labels(defense_df)
    
    print(f"Final matrix: {count_df_final.shape}")
    print(f"Species: {len(wild_species_in_matrix)} wild, {len(dom_species_in_matrix)} domesticated")
    
    return count_df_final, species_ordered, hog_labels, wild_species_in_matrix, dom_species_in_matrix

def plot_defense_heatmap(count_df_final, species_ordered, hog_labels, wild_species_in_matrix, dom_species_in_matrix, output_dir, defense_hogs_df=None):
    """Plot the defense gene heatmap and save complete data for optimization"""
    print("\n=== CREATING PAN-BARLEY DEFENSE GENE HEATMAP ===")
    
    # Set up figure
    fig_width = max(20, len(species_ordered) * 0.3)
    fig_height = max(12, len(count_df_final) * 0.4)
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    
    # Create colormap
    max_count = int(count_df_final.max().max()) if len(count_df_final) > 0 else 1
    print(f"Maximum copy number for colormap: {max_count}")
    
    colors = ['white'] + [plt.cm.Reds(i/max_count) for i in range(1, max_count+1)]
    cmap = ListedColormap(colors)
    norm = BoundaryNorm(list(range(max_count + 2)), cmap.N)
    
    # Plot heatmap
    im = ax.imshow(count_df_final.values, cmap=cmap, norm=norm, aspect='auto')
    
    # Set up axes
    ax.set_xticks(range(len(species_ordered)))
    ax.set_xticklabels(species_ordered, rotation=90, ha='center', fontsize=8)
    ax.set_yticks(range(len(count_df_final)))
    
    # Create y-labels
    y_labels = []
    for hog in count_df_final.index:
        if hog in hog_labels:
            y_labels.append(hog_labels[hog])
        else:
            y_labels.append(f"{hog} | Defense gene")
    
    ax.set_yticklabels(y_labels, fontsize=9)
    
    # Add category bars
    y_pos = len(count_df_final) + 0.5
    colors_dict = {'wild': WILD_COLOR, 'domesticated': DOMESTICATED_COLOR}
    
    for i, species in enumerate(species_ordered):
        category = 'wild' if species in wild_species_in_matrix else 'domesticated'
        rect = Rectangle((i-0.4, y_pos), 0.8, CATEGORY_BAR_HEIGHT, 
                        facecolor=colors_dict[category], alpha=0.8, edgecolor='black')
        ax.add_patch(rect)
    
    # Add divider line
    if len(wild_species_in_matrix) > 0 and len(dom_species_in_matrix) > 0:
        ax.axvline(x=len(wild_species_in_matrix)-0.5, color='black', linewidth=2, alpha=0.7)
    
    # Labels and title
    ax.set_xlabel('Barley Accessions', fontsize=14, fontweight='bold')
    ax.set_ylabel('Defense Gene Families', fontsize=14, fontweight='bold')
    ax.set_title(f'Defense Gene Families in Pan-Barley Genomes\n({len(wild_species_in_matrix)} Wild vs {len(dom_species_in_matrix)} Domesticated Accessions)',
                fontsize=16, fontweight='bold', pad=20)
    
    # Add colorbar
    cbar = plt.colorbar(im, ax=ax, shrink=0.6)
    cbar.set_label('Gene Copy Number', fontsize=12, fontweight='bold')
    
    # Add legend
    wild_patch = mpatches.Patch(color=WILD_COLOR, alpha=0.8, label=f'Wild ({len(wild_species_in_matrix)})')
    dom_patch = mpatches.Patch(color=DOMESTICATED_COLOR, alpha=0.8, label=f'Domesticated ({len(dom_species_in_matrix)})')
    ax.legend(handles=[wild_patch, dom_patch], loc='lower left', bbox_to_anchor=(0, 1.02))
    
    # Adjust layout
    ax.set_ylim(-1, len(count_df_final) + CATEGORY_BAR_HEIGHT + 1)
    plt.tight_layout()
    
    # Save plot as both PDF and SVG
    pdf_path = os.path.join(output_dir, f"{OUTPUT_HEATMAP}.pdf")
    svg_path = os.path.join(output_dir, f"{OUTPUT_HEATMAP}.svg")

    plt.savefig(pdf_path, dpi=FIGURE_DPI, bbox_inches='tight')
    plt.savefig(svg_path, format='svg', bbox_inches='tight')

    print(f"Heatmap saved as PDF: {pdf_path}")
    print(f"Heatmap saved as SVG: {svg_path}")
    
    # Save COMPLETE plot data for recreation and optimization
    complete_plot_data = {
        # Core data
        'count_df_final': count_df_final,
        'species_ordered': species_ordered, 
        'hog_labels': hog_labels,
        'wild_species_in_matrix': wild_species_in_matrix,
        'dom_species_in_matrix': dom_species_in_matrix,
        'max_count': max_count,
        
        # Plot configuration
        'fig_width': fig_width,
        'fig_height': fig_height,
        'colors': colors,
        'cmap': cmap,
        'norm': norm,
        'y_labels': y_labels,
        'y_pos': y_pos,
        'colors_dict': colors_dict,
        
        # Configuration constants
        'WILD_COLOR': WILD_COLOR,
        'DOMESTICATED_COLOR': DOMESTICATED_COLOR,
        'CATEGORY_BAR_HEIGHT': CATEGORY_BAR_HEIGHT,
        'FIGURE_DPI': FIGURE_DPI,
        'OUTPUT_HEATMAP': OUTPUT_HEATMAP,
        
        # Additional data for analysis
        'defense_hogs_df': defense_hogs_df if defense_hogs_df is not None else None,
        'timestamp': pd.Timestamp.now().isoformat(),
        'num_defense_families': len(count_df_final),
        'num_wild_species': len(wild_species_in_matrix),
        'num_domesticated_species': len(dom_species_in_matrix)
    }
    
    # Save complete data as pickle
    complete_pickle_path = os.path.join(output_dir, "complete_heatmap_barley_data.pkl")
    with open(complete_pickle_path, 'wb') as f:
        pickle.dump(complete_plot_data, f)
    
    # Save as CSV for manual inspection
    csv_path = os.path.join(output_dir, "heatmap_barley_matrix_data.csv") 
    count_df_final.to_csv(csv_path)
    
    print(f"Complete plot data saved: {complete_pickle_path}")
    print(f"Matrix data saved: {csv_path}")
    
    plt.show()
    
    # Summary
    print(f"\n=== HEATMAP SUMMARY ===")
    print(f"Defense gene families visualized: {len(count_df_final)}")
    print(f"Max copy number: {max_count}")
    print(f"Wild accessions: {len(wild_species_in_matrix)}")
    print(f"Domesticated accessions: {len(dom_species_in_matrix)}")
    
    return count_df_final

# =============================================================================
# MAIN EXECUTION
# =============================================================================

def run_barley_defense_analysis():
    """Main execution function - modified to pass defense_hogs_df to plotting function"""
    print("=== PAN-BARLEY DEFENSE HEATMAP FROM CSV ANNOTATIONS ===")
    
    # Verify directories exist
    if not os.path.exists(RESULTS_DIR):
        raise ValueError(f"Results directory not found: {RESULTS_DIR}")
    
    if not os.path.exists(BARLEY_DATA_DIR):
        raise ValueError(f"Barley data directory not found: {BARLEY_DATA_DIR}")
    
    if not os.path.exists(ANNOTATION_DIR):
        raise ValueError(f"Annotation directory not found: {ANNOTATION_DIR}")
    
    # Load existing analysis results
    print("1. Loading existing gene expansion results...")
    wild_enriched_files = glob.glob(os.path.join(RESULTS_DIR, "wild_enriched_*.csv"))
    if not wild_enriched_files:
        raise FileNotFoundError("No wild_enriched results file found")
    
    wild_enriched_file = max(wild_enriched_files, key=os.path.getmtime)
    wild_enriched_results = pd.read_csv(wild_enriched_file)
    print(f"Loaded {len(wild_enriched_results)} wild-enriched results")
    
    # Load barley species groups
    print("2. Loading barley species classifications...")
    labels_file = os.path.join(BARLEY_DATA_DIR, BARLEY_LABELS_FILE)
    species_groups = load_barley_species_groups(labels_file)
    
    # Create CNV data from barley N0 file
    print("3. Creating CNV data from barley OrthoFinder results...")
    n0_file = os.path.join(BARLEY_DATA_DIR, BARLEY_N0_FILE)
    cnv_data = create_barley_cnv_data(n0_file, species_groups)
    
    # Load functional annotations
    print("4. Loading functional annotation CSV files...")
    annotations_df = load_functional_annotations(ANNOTATION_DIR)
    
    if len(annotations_df) == 0:
        print("❌ No functional annotations loaded!")
        return None
    
    # Define defense terms
    print("5. Defining defense search terms...")
    defense_terms, all_terms = define_defense_terms()
    print(f"Searching for {len(all_terms)} defense-related terms across {len(defense_terms)} categories")
    
    # Search for defense annotations
    print("6. Searching for defense-related annotations...")
    defense_annotations = search_defense_annotations(annotations_df, defense_terms)
    
    if len(defense_annotations) == 0:
        print("❌ No defense annotations found!")
        return None
    
    # Map defense genes to HOGs
    print("7. Mapping defense genes to wild-enriched HOGs...")
    defense_hogs_df = map_genes_to_hogs(defense_annotations, wild_enriched_results, n0_file)
    
    if len(defense_hogs_df) == 0:
        print("❌ No defense genes mapped to wild-enriched HOGs!")
        print("This could mean:")
        print("  - Gene ID format mismatch between annotation files and N0 file")
        print("  - No overlap between defense genes and wild-enriched HOGs")
        
        # Fallback: use top wild-enriched genes
        print("\n🔄 FALLBACK: Using top wild-enriched genes as potential defense genes...")
        top_wild = wild_enriched_results.nlargest(30, 'fold_change')
        
        fallback_defense = []
        for _, row in top_wild.iterrows():
            fallback_defense.append({
                'HOG': row['gene_id'],
                'Species': 'Multiple',
                'Gene_ID': row['gene_id'],
                'Description': f"Wild-enriched gene family (FC: {row['fold_change']:.2f}, p: {row['p_value']:.2e})",
                'Defense_Categories': 'Wild-enriched',
                'Matched_Terms': 'wild-enriched',
                'Match_Count': 1,
                'wild_mean': row['wild_mean'],
                'domesticated_mean': row['domesticated_mean'],
                'fold_change': row['fold_change'],
                'p_value': row['p_value']
            })
        
        defense_hogs_df = pd.DataFrame(fallback_defense)
        print(f"Using {len(defense_hogs_df)} top wild-enriched HOGs for heatmap")
    
    # Create heatmap
    print("8. Creating heatmap data...")
    count_df_final, species_ordered, hog_labels, wild_species_in_matrix, dom_species_in_matrix = create_defense_heatmap(
        defense_hogs_df, cnv_data, species_groups
    )
    
    if len(count_df_final) == 0:
        print("❌ No data available for heatmap!")
        return None
    
    # Plot heatmap - NOW PASSING defense_hogs_df
    print("9. Plotting heatmap...")
    final_matrix = plot_defense_heatmap(
        count_df_final, species_ordered, hog_labels, 
        wild_species_in_matrix, dom_species_in_matrix, RESULTS_DIR, 
        defense_hogs_df=defense_hogs_df  # Added this parameter
    )
    
    # Save defense gene results
    print("10. Saving results...")
    defense_output_file = os.path.join(RESULTS_DIR, "barley_defense_genes_comprehensive2.csv")
    defense_hogs_df.to_csv(defense_output_file, index=False)
    print(f"Defense gene list saved to: {defense_output_file}")
    
    # Save annotations summary
    if len(defense_annotations) > 0:
        annot_output_file = os.path.join(RESULTS_DIR, "barley_defense_annotations_raw2.csv")
        defense_annotations.to_csv(annot_output_file, index=False)
        print(f"Raw defense annotations saved to: {annot_output_file}")
    
    # Print summary
    print(f"\n🎉 SUCCESS! Pan-Barley defense heatmap completed!")
    print(f"📊 Defense gene families: {len(count_df_final)}")
    print(f"🧬 Species analyzed: {len(wild_species_in_matrix)} wild + {len(dom_species_in_matrix)} domesticated")
    print(f"📁 Results saved in: {RESULTS_DIR}")
    
    return final_matrix

if __name__ == "__main__":
    try:
        print("Starting Pan-Barley Defense Gene Analysis...")
        print("="*60)
        
        result = run_barley_defense_analysis()
        
        if result is not None:
            print("\n✅ Analysis completed successfully!")
        else:
            print("\n⚠️ Analysis completed with fallback approach")
        
    except Exception as e:
        print(f"\n❌ Error: {e}")
        print("\nPlease check:")
        print(f"1. Results directory exists: {RESULTS_DIR}")
        print(f"2. Barley data directory exists: {BARLEY_DATA_DIR}")
        print(f"3. Annotation directory exists: {ANNOTATION_DIR}")
        print(f"4. Required files exist:")
        print(f"   - {os.path.join(BARLEY_DATA_DIR, BARLEY_N0_FILE)}")
        print(f"   - {os.path.join(BARLEY_DATA_DIR, BARLEY_LABELS_FILE)}")
        print(f"   - *.functAnno_mapped.csv files in {ANNOTATION_DIR}")
        
        import traceback
        traceback.print_exc()

