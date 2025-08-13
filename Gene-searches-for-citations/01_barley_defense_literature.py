#!/usr/bin/env python3
"""
Pan-Barley Defense Gene Literature Search Framework
===================================================

This framework maps barley defense genes to Arabidopsis orthologs and searches
scientific literature to create a comprehensive, clickable CSV linking barley
genes to relevant defense papers.

Usage:
    python barley_defense_literature.py

Requirements:
    pip install requests pandas tqdm

Author: Claude
Date: July 2025
"""

import pandas as pd
import requests
import time
import csv
import json
import re
from pathlib import Path
from typing import Dict, List, Tuple, Optional
from urllib.parse import quote
from tqdm import tqdm
import logging

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class BarleyDefenseLiteratureSearch:
    """
    Main class for mapping barley defense genes to Arabidopsis orthologs
    and searching literature for defense-related papers.
    """
    
    def __init__(self, rate_limit_delay: float = 0.5):
        """
        Initialize the literature search framework.
        
        Args:
            rate_limit_delay: Delay between API calls in seconds
        """
        self.rate_limit_delay = rate_limit_delay
        self.defense_keywords = [
            "pathogen", "immunity", "resistance", "defense", "defence",
            "immune", "disease", "infection", "antimicrobial", "antifungal",
            "antibacterial", "biotic stress", "plant pathogen", "effector",
            "PAMP", "PTI", "ETI", "hypersensitive response", "HR",
            "salicylic acid", "jasmonic acid", "ethylene signaling",
            "R gene", "NLR", "RLK", "PRR", "pattern recognition"
        ]
        
    def load_barley_defense_genes(self, filepath: str) -> pd.DataFrame:
        """
        Load barley defense genes from CSV file.
        
        Args:
            filepath: Path to barley_defense_genes_comprehensive.csv
            
        Returns:
            DataFrame with barley defense gene information
        """
        try:
            df = pd.read_csv(filepath)
            required_cols = ['Species', 'Gene_ID', 'Defense_Categories', 'Description']
            
            # Check for required columns
            missing_cols = [col for col in required_cols if col not in df.columns]
            if missing_cols:
                logger.warning(f"Missing columns in barley defense genes file: {missing_cols}")
                
            logger.info(f"Loaded {len(df)} barley defense genes from {filepath}")
            return df
            
        except Exception as e:
            logger.error(f"Error loading barley defense genes: {e}")
            return pd.DataFrame()
    
    def load_annotation_files(self, annotation_dir: str) -> Dict[str, pd.DataFrame]:
        """
        Load all functional annotation mapping files.
        
        Args:
            annotation_dir: Directory containing *.functAnno_mapped.csv files
            
        Returns:
            Dictionary mapping cultivar names to annotation DataFrames
        """
        annotation_data = {}
        annotation_path = Path(annotation_dir)
        
        # Find all functional annotation files
        annotation_files = list(annotation_path.glob("*.functAnno_mapped.csv"))
        
        if not annotation_files:
            logger.warning(f"No annotation files found in {annotation_dir}")
            return annotation_data
            
        for file_path in annotation_files:
            cultivar_name = file_path.stem.replace('.functAnno_mapped', '')
            
            try:
                df = pd.read_csv(file_path)
                
                # Check for required columns
                if 'projection_geneID' in df.columns and 'tair' in df.columns:
                    annotation_data[cultivar_name] = df
                    logger.info(f"Loaded {len(df)} annotations for {cultivar_name}")
                else:
                    logger.warning(f"Missing required columns in {file_path}")
                    
            except Exception as e:
                logger.error(f"Error loading {file_path}: {e}")
                
        return annotation_data
    
    def map_barley_to_arabidopsis(self, barley_genes: pd.DataFrame, 
                                  annotations: Dict[str, pd.DataFrame]) -> pd.DataFrame:
        """
        Map barley defense genes to Arabidopsis TAIR identifiers.
        
        Args:
            barley_genes: DataFrame with barley defense genes
            annotations: Dictionary of annotation DataFrames by cultivar
            
        Returns:
            DataFrame with barley-Arabidopsis mappings
        """
        mappings = []
        
        for _, gene_row in barley_genes.iterrows():
            gene_id = gene_row['Gene_ID']
            species = gene_row['Species']
            
            # Find matching annotation data
            arabidopsis_gene = None
            cultivar_source = None
            
            # Try to find the gene in annotation files
            for cultivar, anno_df in annotations.items():
                matches = anno_df[anno_df['projection_geneID'] == gene_id]
                if not matches.empty:
                    tair_id = matches.iloc[0]['tair']
                    if pd.notna(tair_id) and tair_id.startswith('AT'):
                        arabidopsis_gene = tair_id
                        cultivar_source = cultivar
                        break
            
            mapping = {
                'barley_gene': gene_id,
                'barley_species': species,
                'cultivar_source': cultivar_source,
                'defense_category': gene_row.get('Defense_Categories', ''),
                'gene_description': gene_row.get('Description', ''),
                'arabidopsis_gene': arabidopsis_gene
            }
            mappings.append(mapping)
        
        mapping_df = pd.DataFrame(mappings)
        successful_mappings = mapping_df[mapping_df['arabidopsis_gene'].notna()]
        
        logger.info(f"Successfully mapped {len(successful_mappings)} out of {len(mappings)} barley genes to Arabidopsis")
        
        return mapping_df
    
    def search_literature_europepmc(self, arabidopsis_gene: str, 
                                   defense_category: str = "") -> List[Dict]:
        """
        Search literature using Europe PMC API for Arabidopsis gene.
        
        Args:
            arabidopsis_gene: Arabidopsis TAIR gene identifier
            defense_category: Defense category for enhanced search
            
        Returns:
            List of paper dictionaries
        """
        papers = []
        
        # Create enhanced query with defense keywords
        base_query = f'"{arabidopsis_gene}"'
        
        # Add defense-related terms
        defense_terms = ["pathogen", "immunity", "Immunogenic", "resistance", "defense", "defence", "disease", "infection","PAMP", "MAMP", "Pattern Triggered Immunity", "Effector Triggered Immunity"]
        if defense_category:
            # Add specific defense category terms
            category_terms = defense_category.lower().replace("_", " ").split()
            defense_terms.extend(category_terms)
        
        # Create query with OR logic for defense terms
        defense_query = " OR ".join([f'"{term}"' for term in defense_terms[:5]])  # Limit to avoid too long queries
        full_query = f"({base_query}) AND ({defense_query})"
        
        try:
            # Europe PMC search URL
            url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
            params = {
                'query': full_query,
                'format': 'json',
                'resultType': 'core',
                'pageSize': 50,  # Get up to 50 results per gene
                'sort': 'CITED DESC'  # Sort by citation count
            }
            
            response = requests.get(url, params=params, timeout=30)
            time.sleep(self.rate_limit_delay)  # Rate limiting
            
            if response.status_code == 200:
                data = response.json()
                results = data.get('resultList', {}).get('result', [])
                
                for result in results:
                    paper = {
                        'paper_title': result.get('title', ''),
                        'journal': result.get('journalTitle', ''),
                        'pub_year': result.get('pubYear', ''),
                        'authors': self._format_authors(result.get('authorList', [])),
                        'pmid': result.get('pmid', ''),
                        'doi': result.get('doi', ''),
                        'abstract_preview': self._get_abstract_preview(result.get('abstractText', '')),
                        'citation_count': result.get('citedByCount', 0)
                    }
                    
                    # Generate URLs
                    paper.update(self._generate_urls(paper['pmid'], paper['doi']))
                    papers.append(paper)
                    
            else:
                logger.warning(f"Europe PMC search failed for {arabidopsis_gene}: {response.status_code}")
                
        except Exception as e:
            logger.error(f"Error searching literature for {arabidopsis_gene}: {e}")
        
        return papers[:10]  # Return top 10 papers
    
    def _format_authors(self, author_list) -> str:
        """Format author list for display."""
        if not author_list:
            return ""
        
        # Handle case where author_list might not be a list
        if not isinstance(author_list, list):
            return str(author_list) if author_list else ""
        
        authors = []
        # Safely get first 5 authors
        for i, author in enumerate(author_list):
            if i >= 5:  # Limit to first 5 authors
                break
                
            if isinstance(author, dict):
                if 'fullName' in author:
                    authors.append(str(author['fullName']))
                elif 'lastName' in author:
                    first_initial = str(author.get('initials', author.get('firstName', '')))
                    if first_initial:
                        first_initial = first_initial[0] if len(first_initial) > 0 else ''
                    authors.append(f"{author['lastName']} {first_initial}".strip())
            else:
                # Handle case where author is not a dict
                authors.append(str(author))
        
        author_str = ", ".join(authors)
        if len(author_list) > 5:
            author_str += " et al."
            
        return author_str
    
    def _get_abstract_preview(self, abstract: str) -> str:
        if not abstract:
            return ""
        clean_abstract = re.sub(r'<[^>]+>', '', abstract)
        clean_abstract = ' '.join(clean_abstract.split())
        return clean_abstract
    
    def _generate_urls(self, pmid: str, doi: str) -> Dict[str, str]:
        """Generate various URLs for accessing the paper."""
        urls = {
            'primary_url': '',
            'doi_url': '',
            'pubmed_url': '',
            'europepmc_url': ''
        }
        
        if pmid:
            urls['pubmed_url'] = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
            urls['europepmc_url'] = f"https://europepmc.org/article/med/{pmid}"
            urls['primary_url'] = urls['pubmed_url']  # Use PubMed as primary
            
        if doi:
            urls['doi_url'] = f"https://doi.org/{doi}"
            if not urls['primary_url']:
                urls['primary_url'] = urls['doi_url']
        
        return urls
    
    def process_all_genes(self, mappings: pd.DataFrame, test_mode: bool = False) -> pd.DataFrame:
        """
        Process all mapped genes and search for literature with caching optimization.
        
        Args:
            mappings: DataFrame with barley-Arabidopsis mappings
            test_mode: If True, process only first 5 genes
            
        Returns:
            DataFrame with comprehensive results
        """
        results = []
        
        # Filter to genes with successful Arabidopsis mappings
        valid_mappings = mappings[mappings['arabidopsis_gene'].notna()].copy()
        
        if test_mode:
            valid_mappings = valid_mappings.head(5)
            logger.info("Running in test mode - processing first 5 genes only")
        
        logger.info(f"Processing {len(valid_mappings)} genes with Arabidopsis mappings")
        
        # Create cache to avoid duplicate searches for the same Arabidopsis gene
        arabidopsis_cache = {}
        unique_searches = valid_mappings[['arabidopsis_gene', 'defense_category']].drop_duplicates()
        
        logger.info(f"Unique Arabidopsis gene-defense category combinations: {len(unique_searches)}")
        logger.info(f"This optimization will save {len(valid_mappings) - len(unique_searches)} redundant API calls")
        
        # Phase 1: Perform unique literature searches and cache results
        logger.info("Phase 1: Performing literature searches for unique Arabidopsis genes...")
        
        for _, search_combo in tqdm(unique_searches.iterrows(), 
                                total=len(unique_searches), 
                                desc="Searching literature (unique genes)"):
            
            arabidopsis_gene = search_combo['arabidopsis_gene']
            defense_category = search_combo['defense_category']
            
            # Create cache key
            cache_key = f"{arabidopsis_gene}_{defense_category}"
            
            # Search for papers
            papers = self.search_literature_europepmc(arabidopsis_gene, defense_category)
            
            # Store in cache
            arabidopsis_cache[cache_key] = papers
            
            # Log progress for genes with/without papers
            if papers and any(paper.get('paper_title') != 'No papers found' for paper in papers):
                logger.debug(f"Found {len(papers)} papers for {arabidopsis_gene}")
            else:
                logger.debug(f"No papers found for {arabidopsis_gene}")
        
        # Phase 2: Apply cached results to all barley gene mappings
        logger.info("Phase 2: Applying literature results to all barley gene mappings...")
        
        for _, mapping in tqdm(valid_mappings.iterrows(), 
                            total=len(valid_mappings), 
                            desc="Mapping results to barley genes"):
            
            arabidopsis_gene = mapping['arabidopsis_gene']
            defense_category = mapping['defense_category']
            
            # Get papers from cache
            cache_key = f"{arabidopsis_gene}_{defense_category}"
            papers = arabidopsis_cache.get(cache_key, [])
            
            if papers:
                # Create result entry for each paper found
                for paper in papers:
                    result = mapping.to_dict()
                    result.update(paper)
                    results.append(result)
            else:
                # Add entry even if no papers found
                result = mapping.to_dict()
                result.update({
                    'paper_title': 'No papers found',
                    'journal': '', 
                    'pub_year': '', 
                    'authors': '',
                    'pmid': '', 
                    'doi': '', 
                    'abstract_preview': '',
                    'primary_url': '', 
                    'doi_url': '', 
                    'pubmed_url': '', 
                    'europepmc_url': '',
                    'citation_count': 0
                })
                results.append(result)
        
        results_df = pd.DataFrame(results)
        
        # Generate summary statistics
        unique_barley_genes = results_df['barley_gene'].nunique()
        unique_arabidopsis_genes = results_df['arabidopsis_gene'].nunique()
        papers_found = len(results_df[results_df['paper_title'] != 'No papers found'])
        
        logger.info(f"=== PROCESSING SUMMARY ===")
        logger.info(f"Unique barley genes processed: {unique_barley_genes}")
        logger.info(f"Unique Arabidopsis genes searched: {unique_arabidopsis_genes}")
        logger.info(f"Total gene-paper combinations: {len(results_df)}")
        logger.info(f"Combinations with papers found: {papers_found}")
        logger.info(f"API calls saved by caching: {len(valid_mappings) - len(unique_searches)}")
        
        return results_df   
    
    
    def save_results(self, results: pd.DataFrame, output_file: str, 
                    make_clickable: bool = True):
        """
        Save results to CSV with optional clickable URLs.
        
        Args:
            results: DataFrame with all results
            output_file: Output CSV filename
            make_clickable: Whether to format URLs as clickable links
        """
        # Reorder columns for better readability
        column_order = [
            'barley_gene', 'barley_species', 'cultivar_source', 'defense_category',
            'gene_description', 'arabidopsis_gene', 'paper_title', 'journal',
            'pub_year', 'authors', 'pmid', 'doi', 'primary_url', 'doi_url',
            'pubmed_url', 'europepmc_url', 'abstract_preview', 'citation_count'
        ]
        
        # Keep only existing columns
        existing_cols = [col for col in column_order if col in results.columns]
        results_ordered = results[existing_cols].copy()
        
        if make_clickable:
            # Format URLs as Excel hyperlinks
            url_columns = ['primary_url', 'doi_url', 'pubmed_url', 'europepmc_url']
            for col in url_columns:
                if col in results_ordered.columns:
                    results_ordered[col] = results_ordered[col].apply(
                        lambda x: f'=HYPERLINK("{x}","Link")' if x else ''
                    )
        
        # Save to CSV
        results_ordered.to_csv(output_file, index=False, quoting=csv.QUOTE_ALL)
        logger.info(f"Results saved to {output_file}")
        
        # Generate summary statistics
        self._generate_summary(results_ordered, output_file)
    
    def _generate_summary(self, results: pd.DataFrame, output_file: str):
        """Generate and save summary statistics."""
        summary = {
            'total_barley_genes': results['barley_gene'].nunique(),
            'genes_with_arabidopsis_mapping': results[results['arabidopsis_gene'].notna()]['barley_gene'].nunique(),
            'genes_with_papers': results[results['paper_title'] != 'No papers found']['barley_gene'].nunique(),
            'total_papers_found': len(results[results['paper_title'] != 'No papers found']),
            'defense_categories': results['defense_category'].value_counts().to_dict(),
            'top_journals': results[results['journal'] != '']['journal'].value_counts().head(10).to_dict(),
            'papers_by_year': results[results['pub_year'] != '']['pub_year'].value_counts().sort_index().to_dict()
        }
        
        # Save summary as JSON
        summary_file = output_file.replace('.csv', '_summary.json')
        with open(summary_file, 'w') as f:
            json.dump(summary, f, indent=2)
        
        logger.info(f"Summary statistics saved to {summary_file}")
        
        # Print key statistics
        logger.info("=== SUMMARY STATISTICS ===")
        logger.info(f"Total barley genes processed: {summary['total_barley_genes']}")
        logger.info(f"Genes with Arabidopsis mapping: {summary['genes_with_arabidopsis_mapping']}")
        logger.info(f"Genes with papers found: {summary['genes_with_papers']}")
        logger.info(f"Total papers found: {summary['total_papers_found']}")


def main():
    """Main execution function."""
    
    # Configuration
    config = {
        'barley_defense_file': 'barley_defense_genes_comprehensive.csv',
        'annotation_directory': './',  # Directory with *.functAnno_mapped.csv files
        'output_file': 'barley_defense_papers_clickable.csv',
        'rate_limit_delay': 0.5  # seconds between API calls
    }
    
    # Initialize the framework
    searcher = BarleyDefenseLiteratureSearch(rate_limit_delay=config['rate_limit_delay'])
    
    logger.info("=== Pan-Barley Defense Gene Literature Search Framework ===")
    
    # Step 1: Load barley defense genes
    logger.info("Step 1: Loading barley defense genes...")
    barley_genes = searcher.load_barley_defense_genes(config['barley_defense_file'])
    
    if barley_genes.empty:
        logger.error("Failed to load barley defense genes. Exiting.")
        return
    
    # Step 2: Load annotation files
    logger.info("Step 2: Loading functional annotation files...")
    annotations = searcher.load_annotation_files(config['annotation_directory'])
    
    if not annotations:
        logger.error("Failed to load annotation files. Exiting.")
        return
    
    # Step 3: Map barley genes to Arabidopsis
    logger.info("Step 3: Mapping barley genes to Arabidopsis orthologs...")
    mappings = searcher.map_barley_to_arabidopsis(barley_genes, annotations)
    
    # Step 4: Process all genes
    logger.info("Step 4: Processing all genes and searching literature...")
    logger.info("This may take several hours depending on the number of genes...")
    full_results = searcher.process_all_genes(mappings, test_mode=False)
    searcher.save_results(full_results, config['output_file'])
    
    logger.info("=== FRAMEWORK COMPLETED SUCCESSFULLY ===")
    logger.info(f"Results saved to: {config['output_file']}")


if __name__ == "__main__":
    main()


# Example usage and additional utilities

class BarleyDefenseAnalyzer:
    """Additional analysis utilities for the barley defense literature results."""
    
    @staticmethod
    def analyze_defense_categories(results_file: str):
        """Analyze defense categories and their literature coverage."""
        df = pd.read_csv(results_file)
        
        category_analysis = df.groupby('defense_category').agg({
            'barley_gene': 'nunique',
            'paper_title': lambda x: sum(x != 'No papers found'),
            'citation_count': 'mean'
        }).round(2)
        
        category_analysis.columns = ['Unique_Genes', 'Papers_Found', 'Avg_Citations']
        return category_analysis.sort_values('Papers_Found', ascending=False)
    
    @staticmethod
    def find_highly_cited_papers(results_file: str, min_citations: int = 50):
        """Find highly cited papers in the results."""
        df = pd.read_csv(results_file)
        
        highly_cited = df[
            (df['citation_count'] >= min_citations) & 
            (df['paper_title'] != 'No papers found')
        ].sort_values('citation_count', ascending=False)
        
        return highly_cited[['barley_gene', 'arabidopsis_gene', 'paper_title', 
                           'journal', 'pub_year', 'citation_count', 'primary_url']]


# Example analysis functions
def run_example_analysis():
    """Run example analysis on the results."""
    
    # Analyze defense categories
    print("=== Defense Category Analysis ===")
    category_stats = BarleyDefenseAnalyzer.analyze_defense_categories(
        'barley_defense_papers_clickable.csv'
    )
    print(category_stats)
    
    # Find highly cited papers
    print("\n=== Highly Cited Papers (50+ citations) ===")
    highly_cited = BarleyDefenseAnalyzer.find_highly_cited_papers(
        'barley_defense_papers_clickable.csv', min_citations=50
    )
    print(highly_cited.head(10))