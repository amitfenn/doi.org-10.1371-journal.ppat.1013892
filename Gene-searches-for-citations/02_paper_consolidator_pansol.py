#!/usr/bin/env python3
"""
Post-Processing Script for Pan-Solanum Defense Papers
===================================================

This script takes the output from pan-Solanum defense literature search and:
1. Consolidates papers so each unique paper appears once per line
2. Lists all corresponding Solanum and Arabidopsis genes for each paper
3. Retrieves full abstracts (not just previews)
4. Creates a clean CSV output

Input: pan_solanum_defense_papers_clickable.csv
Output: consolidated_papers_with_full_abstracts_pan_solanum.csv

Usage:
    python pan_solanum_paper_consolidator.py

Requirements:
    pip install requests pandas tqdm

Author: Claude (adapted from barley version)
Date: August 2025
"""

import pandas as pd
import numpy as np
import requests
import time
import json
import logging
from pathlib import Path
from typing import Dict, List, Optional
from tqdm import tqdm
import re

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class PanSolanumPaperPostProcessor:
    """
    Post-processes pan-Solanum defense literature results to consolidate papers
    and retrieve full abstracts.
    """
    
    def __init__(self, rate_limit_delay: float = 0.5):
        """
        Initialize the post-processor.
        
        Args:
            rate_limit_delay: Delay between API calls in seconds
        """
        self.rate_limit_delay = rate_limit_delay
    
    def load_results(self, filepath: str) -> pd.DataFrame:
        """
        Load the pan-Solanum results CSV file.
        
        Args:
            filepath: Path to the pan_solanum_defense_papers_clickable.csv file
            
        Returns:
            DataFrame with results
        """
        try:
            df = pd.read_csv(filepath)
            logger.info(f"Loaded {len(df)} rows from {filepath}")
            logger.info(f"Columns: {list(df.columns)}")
            
            # Remove rows with no papers found
            df_with_papers = df[df['paper_title'] != 'No papers found'].copy()
            logger.info(f"Found {len(df_with_papers)} rows with actual papers")
            
            return df_with_papers
            
        except Exception as e:
            logger.error(f"Error loading results: {e}")
            return pd.DataFrame()
    
    def identify_unique_papers(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Identify unique papers and create paper identifiers.
        
        Args:
            df: DataFrame with literature results
            
        Returns:
            DataFrame with unique paper identifiers added
        """
        df = df.copy()
        
        # Clean identifiers
        df['pmid'] = df['pmid'].astype(str).str.strip().replace(['', 'nan'], np.nan)
        df['doi'] = df['doi'].astype(str).str.strip().replace(['', 'nan'], np.nan)
        df['paper_title'] = df['paper_title'].astype(str).str.strip()
        
        # Create unique paper identifier
        def create_paper_id(row):
            if pd.notna(row['pmid']) and row['pmid'] != 'nan':
                return f"pmid_{row['pmid']}"
            elif pd.notna(row['doi']) and row['doi'] != 'nan':
                # Clean DOI for ID
                clean_doi = str(row['doi']).replace('/', '_').replace(':', '_')
                return f"doi_{clean_doi}"
            else:
                # Use cleaned title
                clean_title = re.sub(r'[^\w\s]', '', row['paper_title']).strip()
                clean_title = '_'.join(clean_title.split()[:10])  # First 10 words
                return f"title_{clean_title}"
        
        df['paper_id'] = df.apply(create_paper_id, axis=1)
        
        unique_papers = df['paper_id'].nunique()
        total_rows = len(df)
        
        logger.info(f"Identified {unique_papers} unique papers from {total_rows} rows")
        
        return df
    
    def consolidate_papers(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Consolidate papers so each unique paper appears once with all associated genes.
        
        Args:
            df: DataFrame with paper identifiers
            
        Returns:
            DataFrame with consolidated papers
        """
        consolidated_papers = []
        
        logger.info("Consolidating papers by unique identifier...")
        
        for paper_id, paper_group in tqdm(df.groupby('paper_id'), desc="Consolidating papers"):
            
            # Get paper information (should be identical across the group)
            first_row = paper_group.iloc[0]
            
            # Collect unique Solanum genes (updated from barley_gene)
            solanum_genes = paper_group['solanum_gene'].dropna().unique().tolist()
            solanum_genes = [str(gene) for gene in solanum_genes if str(gene) != 'nan']
            
            # Collect unique Arabidopsis genes
            arabidopsis_genes = paper_group['arabidopsis_gene'].dropna().unique().tolist()
            arabidopsis_genes = [str(gene) for gene in arabidopsis_genes if str(gene) != 'nan']
            
            # Collect unique Solanum species (updated from barley_species)
            solanum_species = paper_group['solanum_species'].dropna().unique().tolist()
            solanum_species = [str(sp) for sp in solanum_species if str(sp) != 'nan']
            
            # Collect unique N2 HOGs
            n2_hogs = []
            if 'n2_hog' in paper_group.columns:
                n2_hogs = paper_group['n2_hog'].dropna().unique().tolist()
                n2_hogs = [str(hog) for hog in n2_hogs if str(hog) != 'nan' and str(hog) != 'None']
            
            # Collect unique N0 HOGs
            n0_hogs = []
            if 'n0_hog' in paper_group.columns:
                n0_hogs = paper_group['n0_hog'].dropna().unique().tolist()
                n0_hogs = [str(hog) for hog in n0_hogs if str(hog) != 'nan' and str(hog) != 'None']
            
            # Collect unique defense categories
            defense_categories = paper_group['defense_category'].dropna().unique().tolist()
            defense_categories = [str(cat) for cat in defense_categories if str(cat) not in ['nan', '', 'None']]
            
            # Collect unique functional categories
            functional_categories = []
            if 'functional_category' in paper_group.columns:
                functional_categories = paper_group['functional_category'].dropna().unique().tolist()
                functional_categories = [str(cat) for cat in functional_categories if str(cat) not in ['nan', '', 'None']]
            
            # Create consolidated entry
            consolidated_entry = {
                'paper_id': paper_id,
                'paper_title': first_row['paper_title'],
                'journal': first_row['journal'],
                'pub_year': first_row['pub_year'],
                'authors': first_row['authors'],
                'pmid': first_row['pmid'],
                'doi': first_row['doi'],
                'citation_count': first_row['citation_count'],
                'abstract_preview': first_row['abstract_preview'],
                'primary_url': first_row['primary_url'],
                'doi_url': first_row['doi_url'],
                'pubmed_url': first_row['pubmed_url'],
                'europepmc_url': first_row['europepmc_url'],
                
                # Gene information (updated for Solanum)
                'num_solanum_genes': len(solanum_genes),
                'num_arabidopsis_genes': len(arabidopsis_genes),
                'solanum_genes': ' | '.join(solanum_genes),
                'arabidopsis_genes': ' | '.join(arabidopsis_genes),
                'solanum_species': ' | '.join(solanum_species),
                'n2_hogs': ' | '.join(n2_hogs),
                'n0_hogs': ' | '.join(n0_hogs),
                'defense_categories': ' | '.join(defense_categories),
                'functional_categories': ' | '.join(functional_categories),
                
                # Keep lists for further processing
                'solanum_genes_list': solanum_genes,
                'arabidopsis_genes_list': arabidopsis_genes
            }
            
            consolidated_papers.append(consolidated_entry)
        
        consolidated_df = pd.DataFrame(consolidated_papers)
        
        logger.info(f"Consolidated {len(df)} rows into {len(consolidated_df)} unique papers")
        
        return consolidated_df
    
    def get_full_abstract(self, pmid: str, doi: str) -> str:
        """
        Retrieve full abstract from Europe PMC or PubMed.
        
        Args:
            pmid: PubMed ID
            doi: DOI
            
        Returns:
            Full abstract text
        """
        abstract = ""
        
        # Try Europe PMC first (usually has full abstracts)
        if pmid and str(pmid) != 'nan':
            try:
                url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search"
                params = {
                    'query': f'ext_id:{pmid}',
                    'format': 'json',
                    'resultType': 'core'
                }
                
                response = requests.get(url, params=params, timeout=30)
                time.sleep(self.rate_limit_delay)
                
                if response.status_code == 200:
                    data = response.json()
                    results = data.get('resultList', {}).get('result', [])
                    
                    if results:
                        abstract = results[0].get('abstractText', '')
                        if abstract:
                            # Clean HTML tags and normalize whitespace
                            abstract = re.sub(r'<[^>]+>', '', abstract)
                            abstract = ' '.join(abstract.split())
                            return abstract
                            
            except Exception as e:
                logger.debug(f"Europe PMC failed for PMID {pmid}: {e}")
        
        # Try PubMed E-utilities as backup
        if pmid and str(pmid) != 'nan' and not abstract:
            try:
                url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                params = {
                    'db': 'pubmed',
                    'id': pmid,
                    'retmode': 'xml',
                    'rettype': 'abstract'
                }
                
                response = requests.get(url, params=params, timeout=30)
                time.sleep(self.rate_limit_delay)
                
                if response.status_code == 200:
                    # Parse XML to extract abstract
                    import xml.etree.ElementTree as ET
                    try:
                        root = ET.fromstring(response.content)
                        abstract_elem = root.find('.//AbstractText')
                        if abstract_elem is not None:
                            abstract = abstract_elem.text or ''
                            abstract = ' '.join(abstract.split())
                            return abstract
                    except ET.ParseError:
                        pass
                        
            except Exception as e:
                logger.debug(f"PubMed failed for PMID {pmid}: {e}")
        
        return abstract
    
    def retrieve_full_abstracts(self, df: pd.DataFrame, max_papers: Optional[int] = None) -> pd.DataFrame:
        """
        Retrieve full abstracts for all papers.
        
        Args:
            df: Consolidated papers DataFrame
            max_papers: Maximum number of papers to process (for testing)
            
        Returns:
            DataFrame with full abstracts added
        """
        df = df.copy()
        
        # Limit for testing if specified
        if max_papers:
            df = df.head(max_papers)
            logger.info(f"Processing first {max_papers} papers for testing")
        
        logger.info(f"Retrieving full abstracts for {len(df)} papers...")
        
        full_abstracts = []
        
        for _, row in tqdm(df.iterrows(), total=len(df), desc="Fetching full abstracts"):
            pmid = row['pmid'] if pd.notna(row['pmid']) else ""
            doi = row['doi'] if pd.notna(row['doi']) else ""
            
            full_abstract = self.get_full_abstract(pmid, doi)
            
            if not full_abstract:
                # Fall back to preview if full abstract not available
                full_abstract = row['abstract_preview']
            
            full_abstracts.append(full_abstract)
        
        df['full_abstract'] = full_abstracts
        
        # Count how many full abstracts we got
        preview_only = sum(df['full_abstract'] == df['abstract_preview'])
        full_retrieved = len(df) - preview_only
        
        logger.info(f"Retrieved {full_retrieved} full abstracts, {preview_only} remain as previews")
        
        return df
    
    def rank_papers(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Rank papers by relevance (gene count + citations).
        
        Args:
            df: DataFrame with consolidated papers
            
        Returns:
            Ranked DataFrame
        """
        df = df.copy()
        
        # Ensure citation_count is numeric
        df['citation_count'] = pd.to_numeric(df['citation_count'], errors='coerce').fillna(0)
        
        # Calculate relevance score (updated for Solanum)
        df['gene_coverage_score'] = df['num_solanum_genes'] + df['num_arabidopsis_genes'] * 0.5
        df['citation_score'] = np.log1p(df['citation_count'])  # Log scale for citations
        df['relevance_score'] = df['gene_coverage_score'] * 2 + df['citation_score']
        
        # Sort by relevance
        df_ranked = df.sort_values(
            ['relevance_score', 'citation_count', 'num_solanum_genes'], 
            ascending=[False, False, False]
        ).reset_index(drop=True)
        
        # Add rank
        df_ranked['paper_rank'] = df_ranked.index + 1
        
        return df_ranked
    
    def save_consolidated_csv(self, df: pd.DataFrame, output_file: str):
        """
        Save consolidated results to a clean CSV file.
        
        Args:
            df: Final consolidated DataFrame
            output_file: Output CSV filename
        """
        # Select and order columns for output (updated for Solanum)
        output_columns = [
            'paper_rank',
            'paper_title',
            'journal',
            'pub_year',
            'authors',
            'citation_count',
            'num_solanum_genes',
            'num_arabidopsis_genes',
            'solanum_genes',
            'arabidopsis_genes',
            'defense_categories',
            'functional_categories',
            'solanum_species',
            'n2_hogs',
            'n0_hogs',
            'pmid',
            'doi',
            'primary_url',
            'doi_url',
            'pubmed_url',
            'europepmc_url',
            'full_abstract',
            'abstract_preview',
            'relevance_score'
        ]
        
        # Keep only existing columns
        existing_columns = [col for col in output_columns if col in df.columns]
        df_output = df[existing_columns].copy()
        
        # Format URLs as clickable hyperlinks for Excel
        url_columns = ['primary_url', 'doi_url', 'pubmed_url', 'europepmc_url']
        for col in url_columns:
            if col in df_output.columns:
                df_output[col] = df_output[col].apply(
                    lambda x: f'=HYPERLINK("{x}","Link")' if x and str(x) not in ['', 'nan'] else ''
                )
        
        # Save to CSV
        df_output.to_csv(output_file, index=False)
        logger.info(f"Consolidated results saved to {output_file}")
        
        # Generate summary
        self._generate_summary(df_output, output_file)
    
    def _generate_summary(self, df: pd.DataFrame, output_file: str):
        """Generate and save summary statistics."""
        
        # Calculate statistics (updated for Solanum)
        total_papers = len(df)
        total_solanum_genes = len(set([gene for genes_str in df['solanum_genes'] 
                                      for gene in str(genes_str).split(' | ') if gene]))
        total_arabidopsis_genes = len(set([gene for genes_str in df['arabidopsis_genes'] 
                                          for gene in str(genes_str).split(' | ') if gene]))
        
        summary = {
            'consolidation_summary': {
                'total_unique_papers': total_papers,
                'total_unique_solanum_genes': total_solanum_genes,
                'total_unique_arabidopsis_genes': total_arabidopsis_genes,
                'avg_solanum_genes_per_paper': df['num_solanum_genes'].mean(),
                'avg_arabidopsis_genes_per_paper': df['num_arabidopsis_genes'].mean(),
                'papers_with_multiple_solanum_genes': len(df[df['num_solanum_genes'] > 1]),
                'max_solanum_genes_in_single_paper': df['num_solanum_genes'].max()
            },
            'species_coverage': {
                'species_represented': len(set([sp for sps_str in df['solanum_species'] 
                                               for sp in str(sps_str).split(' | ') if sp])),
                'defense_categories': len(set([cat for cats_str in df['defense_categories'] 
                                              for cat in str(cats_str).split(' | ') if cat]))
            },
            'citation_statistics': {
                'total_citations': int(df['citation_count'].sum()),
                'avg_citations_per_paper': df['citation_count'].mean(),
                'median_citations': df['citation_count'].median(),
                'highly_cited_papers_50plus': len(df[df['citation_count'] >= 50]),
                'highly_cited_papers_100plus': len(df[df['citation_count'] >= 100])
            },
            'content_statistics': {
                'papers_with_full_abstracts': len(df[df['full_abstract'] != df['abstract_preview']]),
                'papers_with_abstracts_only': len(df[df['full_abstract'] == df['abstract_preview']]),
                'top_journals': df['journal'].value_counts().head(10).to_dict(),
                'papers_by_year': df[df['pub_year'] != '']['pub_year'].value_counts().sort_index().to_dict()
            }
        }
        
        # Save summary as JSON
        summary_file = output_file.replace('.csv', '_summary.json')
        with open(summary_file, 'w') as f:
            json.dump(summary, f, indent=2, default=str)
        
        logger.info(f"Summary statistics saved to {summary_file}")
        
        # Print key statistics
        logger.info("=== POST-PROCESSING SUMMARY ===")
        logger.info(f"Total unique papers: {total_papers}")
        logger.info(f"Total unique Solanum genes: {total_solanum_genes}")
        logger.info(f"Total unique Arabidopsis genes: {total_arabidopsis_genes}")
        logger.info(f"Papers with multiple Solanum genes: {summary['consolidation_summary']['papers_with_multiple_solanum_genes']}")
        logger.info(f"Papers with full abstracts: {summary['content_statistics']['papers_with_full_abstracts']}")
        logger.info(f"Species represented: {summary['species_coverage']['species_represented']}")


def main():
    """Main execution function."""
    
    # Configuration
    config = {
        'input_file': 'pan_solanum_defense_papers_clickable.csv',
        'output_file': 'consolidated_papers_with_full_abstracts_pan_solanum.csv',
        'rate_limit_delay': 0.5,  # seconds between API calls
        'test_abstracts': None  # Set to None to process all papers, or number to limit for testing
    }
    
    logger.info("=== Pan-Solanum Defense Papers Post-Processing Script ===")
    
    # Initialize processor
    processor = PanSolanumPaperPostProcessor(rate_limit_delay=config['rate_limit_delay'])
    
    # Step 1: Load results
    logger.info("Step 1: Loading pan-Solanum results...")
    df = processor.load_results(config['input_file'])
    
    if df.empty:
        logger.error("Failed to load results. Exiting.")
        return
    
    # Step 2: Identify unique papers
    logger.info("Step 2: Identifying unique papers...")
    df_with_ids = processor.identify_unique_papers(df)
    
    # Step 3: Consolidate papers
    logger.info("Step 3: Consolidating papers...")
    consolidated_df = processor.consolidate_papers(df_with_ids)
    
    # Step 4: Retrieve full abstracts
    logger.info("Step 4: Retrieving full abstracts...")
    df_with_abstracts = processor.retrieve_full_abstracts(
        consolidated_df, 
        max_papers=config['test_abstracts']
    )
    
    # Step 5: Rank papers
    logger.info("Step 5: Ranking papers by relevance...")
    final_df = processor.rank_papers(df_with_abstracts)
    
    # Step 6: Save results
    logger.info("Step 6: Saving consolidated CSV...")
    processor.save_consolidated_csv(final_df, config['output_file'])
    
    logger.info("=== POST-PROCESSING COMPLETED SUCCESSFULLY ===")
    logger.info(f"Results saved to: {config['output_file']}")


if __name__ == "__main__":
    main()