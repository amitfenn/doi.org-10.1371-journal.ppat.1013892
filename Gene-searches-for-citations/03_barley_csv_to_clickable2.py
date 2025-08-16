#!/usr/bin/env python3
"""
Simplified Arabidopsis Literature Search Framework
=================================================

This framework takes a CSV with Arabidopsis gene IDs and searches for
defense/immunity-related literature for wild-enriched genes.

Usage:
    python arabidopsis_literature_search.py input.csv [annotation_dir]

Requirements:
    pip install requests pandas tqdm

Author: Modified from original barley defense framework
Date: August 2025
"""

import pandas as pd
import requests
import time
import csv
import json
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional
from tqdm import tqdm
import logging

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class ArabidopsisLiteratureSearch:
    """
    Simplified class for searching literature for Arabidopsis genes.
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
            "PAMP", "MAMP", "PTI", "ETI", "hypersensitive response", "HR",
            "salicylic acid", "jasmonic acid", "ethylene signaling",
            "R gene", "NLR", "RLK", "PRR", "pattern recognition",
            "wild", "natural variation", "adaptation"
        ]
        self.annotation_data = {}  # Will store annotation mappings
        
    def load_annotation_files(self, annotation_dir: str) -> Dict[str, pd.DataFrame]:
        """
        Load all functional annotation mapping files to get gene descriptions.
        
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
            # Try alternative patterns
            alternative_files = list(annotation_path.glob("*annotation*.csv")) + list(annotation_path.glob("*Anno*.csv"))
            if alternative_files:
                logger.info(f"Found {len(alternative_files)} potential annotation files with different naming:")
                for f in alternative_files[:5]:  # Show first 5
                    logger.info(f"  - {f.name}")
                logger.info("Please rename to *.functAnno_mapped.csv format or specify correct pattern")
            
            logger.warning(f"No *.functAnno_mapped.csv files found in {annotation_dir}")
            logger.info(f"Looking for files matching pattern: *.functAnno_mapped.csv")
            logger.info(f"Current directory contents: {list(annotation_path.glob('*.csv'))[:10]}")
            return annotation_data
            
        for file_path in annotation_files:
            cultivar_name = file_path.stem.replace('.functAnno_mapped', '')
            
            try:
                df = pd.read_csv(file_path)
                
                # Print column names for debugging
                logger.info(f"Columns in {cultivar_name}: {list(df.columns)}")
                
                # Check for required columns (be flexible with column names)
                tair_col = None
                desc_col = None
                
                # Look for TAIR column
                for col in df.columns:
                    if 'tair' in col.lower():
                        tair_col = col
                        break
                
                # Look for description column
                for col in df.columns:
                    if 'description' in col.lower() or 'desc' in col.lower():
                        desc_col = col
                        break
                
                if tair_col and desc_col:
                    # Rename columns to standard names
                    df = df.rename(columns={tair_col: 'tair', desc_col: 'description'})
                    annotation_data[cultivar_name] = df
                    
                    # Show sample of data
                    sample_with_tair = df[df['tair'].notna() & df['tair'].str.startswith('AT', na=False)]
                    logger.info(f"Sample TAIR entries in {cultivar_name}: {sample_with_tair['tair'].head(3).tolist()}")
                    logger.info(f"Sample descriptions: {sample_with_tair['description'].head(3).tolist()}")
                    logger.info(f"Loaded {len(df)} annotations for {cultivar_name}")
                else:
                    logger.warning(f"Missing required columns in {file_path}")
                    logger.warning(f"Looking for TAIR column (found: {tair_col}) and description column (found: {desc_col})")
                    
            except Exception as e:
                logger.error(f"Error loading {file_path}: {e}")
                
        return annotation_data
    
    def get_gene_description(self, arabidopsis_gene: str) -> str:
        """
        Get gene description from annotation files.
        
        Args:
            arabidopsis_gene: Arabidopsis TAIR gene identifier (e.g., AT3G47570)
            
        Returns:
            Gene description from annotation files
        """
        for cultivar, anno_df in self.annotation_data.items():
            # Look for matches where the tair column starts with the gene ID
            # Handle format like "AT2G34930.1 disease resistance family protein"
            matches = anno_df[anno_df['tair'].str.startswith(arabidopsis_gene, na=False)]
            
            if not matches.empty:
                # Use the description column
                description = matches.iloc[0]['description']
                if pd.notna(description) and str(description).strip():
                    logger.debug(f"Found description for {arabidopsis_gene} in {cultivar}: {str(description).strip()}")
                    return str(description).strip()
                    
                # If description column is empty, try to extract from tair column
                tair_entry = matches.iloc[0]['tair']
                if pd.notna(tair_entry):
                    # Extract description part after gene ID (e.g., "AT2G34930.1 description here")
                    tair_parts = str(tair_entry).split(' ', 1)  # Split on first space
                    if len(tair_parts) > 1:
                        extracted_desc = tair_parts[1].strip()
                        if extracted_desc:
                            logger.debug(f"Extracted description for {arabidopsis_gene} from tair column: {extracted_desc}")
                            return extracted_desc
        
        logger.debug(f"No description found for {arabidopsis_gene}")
        return ""  # Return empty string if no description found
    
    def load_arabidopsis_genes(self, filepath: str) -> pd.DataFrame:
        """
        Load Arabidopsis genes from CSV file and filter for wild-enriched genes.
        
        Args:
            filepath: Path to CSV file with Arabidopsis gene data
            
        Returns:
            DataFrame with wild-enriched Arabidopsis genes
        """
        print("!!! INSIDE load_arabidopsis_genes METHOD !!!")
        logger.info("!!! INSIDE load_arabidopsis_genes METHOD !!!")
        
        logger.info("=== DEBUG: load_arabidopsis_genes() method called ===")
        try:
            df = pd.read_csv(filepath)
            logger.info(f"=== DEBUG: Loaded {len(df)} total entries from {filepath} ===")
            
            # Check for required columns
            if 'Arabidopsis_GENE_ID' not in df.columns:
                logger.error("Missing required column: Arabidopsis_GENE_ID")
                return pd.DataFrame()
            
            if 'Notes' not in df.columns:
                logger.error("Missing required column: Notes")
                return pd.DataFrame()
            
            logger.info("=== DEBUG: About to start filtering ===")
            
            # Filter for wild-enriched genes with proper criteria
            logger.info("Filtering for wild-enriched genes...")
            
            # Step by step filtering with logging
            step1 = df[df['Notes'].str.contains('Wild-enriched', case=False, na=False)]
            logger.info(f"Step 1 - Wild-enriched in Notes: {len(step1)} genes")
            
            step2 = step1[step1['Arabidopsis_GENE_ID'].notna()]
            logger.info(f"Step 2 - With non-null Arabidopsis_GENE_ID: {len(step2)} genes")
            
            step3 = step2[step2['Arabidopsis_GENE_ID'] != '']
            logger.info(f"Step 3 - With non-empty Arabidopsis_GENE_ID: {len(step3)} genes")
            
            step4 = step3[step3['Arabidopsis_GENE_ID'].str.startswith('AT', na=False)]
            logger.info(f"Step 4 - Starting with 'AT': {len(step4)} genes")
            
            step5 = step4[step4['N0_HOGID'].notna()]
            logger.info(f"Step 5 - With non-null HOG ID: {len(step5)} genes")
            
            step6 = step5[step5['N0_HOGID'] != '']
            logger.info(f"Step 6 - With non-empty HOG ID: {len(step6)} genes")
            
            wild_enriched = step6[(step6['N0_HOGID'] != 'nan')].copy()
            logger.info(f"Final - After removing 'nan' HOG IDs: {len(wild_enriched)} genes")
            
            # Show the genes we're working with
            logger.info(f"Genes to process: {wild_enriched['Arabidopsis_GENE_ID'].tolist()}")
            
            logger.info(f"Found {len(wild_enriched)} wild-enriched genes with valid Arabidopsis IDs and HOG IDs")
            
            # Extract fold change information from Notes
            wild_enriched['fold_change'] = wild_enriched['Notes'].str.extract(r'FC:(\d+\.?\d*)')
            wild_enriched['fold_change'] = pd.to_numeric(wild_enriched['fold_change'], errors='coerce')
            
            # Get gene descriptions from annotation files
            logger.info("Getting gene descriptions from annotation files...")
            wild_enriched['gene_description'] = wild_enriched['Arabidopsis_GENE_ID'].apply(
                lambda x: self.get_gene_description(x)
            )
            
            # Log genes without descriptions
            no_desc = wild_enriched[wild_enriched['gene_description'] == '']
            if len(no_desc) > 0:
                logger.info(f"Found {len(no_desc)} genes without descriptions in annotation files")
                # For debugging, show which genes lack descriptions
                for gene in no_desc['Arabidopsis_GENE_ID'].head(5):
                    logger.info(f"No description found for: {gene}")
            
            # Log some examples of found descriptions
            with_desc = wild_enriched[wild_enriched['gene_description'] != '']
            if len(with_desc) > 0:
                logger.info(f"Found descriptions for {len(with_desc)} genes")
                for _, row in with_desc.head(3).iterrows():
                    logger.info(f"{row['Arabidopsis_GENE_ID']}: {row['gene_description']}")
            
            return wild_enriched
            
        except Exception as e:
            logger.error(f"Error loading Arabidopsis genes: {e}")
            return pd.DataFrame()
    
    def search_literature_europepmc(self, arabidopsis_gene: str, 
                                   gene_description: str = "") -> List[Dict]:
        """
        Search literature using Europe PMC API for Arabidopsis gene.
        
        Args:
            arabidopsis_gene: Arabidopsis TAIR gene identifier
            gene_description: Gene description for enhanced search
            
        Returns:
            List of paper dictionaries
        """
        papers = []
        
        # Create enhanced query with defense keywords
        base_query = f'"{arabidopsis_gene}"'
        
        # Add defense-related terms, focusing on wild/natural variation
        defense_terms = [
            "pathogen", "immunity", "resistance", "defense", "defence", 
            "disease", "infection", "wild", "natural variation", 
            "adaptation", "PAMP", "effector", "biotic stress"
        ]
        
        # Add terms from gene description if available (from annotation files)
        try:
            if gene_description is not None and not pd.isna(gene_description):
                desc_str = str(gene_description).strip()
                if desc_str and desc_str != 'nan' and desc_str.lower() != 'nan':
                    # Clean and split the description
                    desc_terms_list = desc_str.lower().replace(',', ' ').replace(';', ' ').split()
                    # Add relevant terms from description
                    for term in desc_terms_list:
                        if len(term) > 3 and term not in defense_terms:
                            defense_terms.append(term)
                    logger.debug(f"Added description terms for {arabidopsis_gene}: {desc_str}")
        except (AttributeError, ValueError, TypeError):
            # Skip if there's any issue with the description
            pass
        
        # Create query with OR logic for defense terms
        defense_query = " OR ".join([f'"{term}"' for term in defense_terms[:8]])  # Limit to avoid too long queries
        full_query = f"({base_query}) AND ({defense_query})"
        
        try:
            # Europe PMC search URL
            url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
            params = {
                'query': full_query,
                'format': 'json',
                'resultType': 'core',
                'pageSize': 25,  # Get up to 25 results per gene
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
        
        return papers[:15]  # Return top 15 papers
    
    def _format_authors(self, author_list) -> str:
        """Format author list for display."""
        if not author_list:
            return ""
        
        if not isinstance(author_list, list):
            return str(author_list) if author_list else ""
        
        authors = []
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
                authors.append(str(author))
        
        author_str = ", ".join(authors)
        if len(author_list) > 5:
            author_str += " et al."
            
        return author_str
    
    def _get_abstract_preview(self, abstract: str) -> str:
        """Get a clean preview of the abstract."""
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
    
    def consolidate_papers_by_gene(self, results: pd.DataFrame) -> pd.DataFrame:
        """
        Consolidate results so each unique paper appears once per gene with full abstract.
        
        Args:
            results: Raw results DataFrame
            
        Returns:
            Consolidated DataFrame with full abstracts
        """
        if results.empty:
            return results
            
        logger.info("Consolidating papers and retrieving full abstracts...")
        
        # Remove rows with no papers
        papers_only = results[results['paper_title'] != 'No papers found'].copy()
        
        if papers_only.empty:
            logger.warning("No papers found in results")
            return results
        
        # Clean identifiers
        papers_only['pmid'] = papers_only['pmid'].astype(str).str.strip().replace(['', 'nan'], pd.NA)
        papers_only['doi'] = papers_only['doi'].astype(str).str.strip().replace(['', 'nan'], pd.NA)
        papers_only['paper_title'] = papers_only['paper_title'].astype(str).str.strip()
        
        # Create unique paper identifier
        def create_paper_id(row):
            if pd.notna(row['pmid']) and row['pmid'] != 'nan':
                return f"pmid_{row['pmid']}"
            elif pd.notna(row['doi']) and row['doi'] != 'nan':
                clean_doi = str(row['doi']).replace('/', '_').replace(':', '_')
                return f"doi_{clean_doi}"
            else:
                clean_title = re.sub(r'[^\w\s]', '', row['paper_title']).strip()
                clean_title = '_'.join(clean_title.split()[:8])  # First 8 words
                return f"title_{clean_title}"
        
        papers_only['paper_id'] = papers_only.apply(create_paper_id, axis=1)
        
        # Group by gene and paper combination
        consolidated = []
        
        for (gene, paper_id), group in tqdm(papers_only.groupby(['arabidopsis_gene', 'paper_id']), 
                                          desc="Consolidating papers per gene"):
            
            # Use first row as template
            first_row = group.iloc[0]
            
            # Get full abstract
            pmid = first_row['pmid'] if pd.notna(first_row['pmid']) else ""
            doi = first_row['doi'] if pd.notna(first_row['doi']) else ""
            
            full_abstract = self.get_full_abstract(pmid, doi)
            
            if not full_abstract:
                # Fall back to original abstract if full one not available
                full_abstract = first_row['abstract_preview']
            
            # Create consolidated entry
            consolidated_entry = first_row.to_dict()
            consolidated_entry['full_abstract'] = full_abstract
            consolidated_entry['abstract_length'] = len(full_abstract) if full_abstract else 0
            
            consolidated.append(consolidated_entry)
        
        consolidated_df = pd.DataFrame(consolidated)
        
        # Remove duplicate paper-gene combinations (shouldn't happen but just in case)
        consolidated_df = consolidated_df.drop_duplicates(subset=['arabidopsis_gene', 'paper_id'])
        
        # Count abstract improvements
        full_abstracts = len(consolidated_df[consolidated_df['full_abstract'] != consolidated_df['abstract_preview']])
        logger.info(f"Retrieved {full_abstracts} full abstracts out of {len(consolidated_df)} papers")
        
        return consolidated_df
    
    def process_all_genes(self, genes_df: pd.DataFrame, test_mode: bool = False) -> pd.DataFrame:
        """
        Process all genes and search for literature.
        
        Args:
            genes_df: DataFrame with wild-enriched Arabidopsis genes
            test_mode: If True, process only first 5 genes
            
        Returns:
            DataFrame with comprehensive results
        """
        results = []
        
        if test_mode:
            genes_df = genes_df.head(5)
            logger.info("Running in test mode - processing first 5 genes only")
        
        logger.info(f"Processing {len(genes_df)} wild-enriched Arabidopsis genes")
        
        for _, gene_row in tqdm(genes_df.iterrows(), 
                               total=len(genes_df), 
                               desc="Searching literature"):
            
            arabidopsis_gene = gene_row['Arabidopsis_GENE_ID']
            description = gene_row.get('gene_description', '')
            
            # Handle NaN description values
            if pd.isna(description):
                description = ''
            
            # Search for papers
            papers = self.search_literature_europepmc(arabidopsis_gene, description)
            
            if papers:
                # Create result entry for each paper found
                for paper in papers:
                    result = {
                        'arabidopsis_gene': arabidopsis_gene,
                        'hogid': gene_row.get('N0_HOGID', ''),
                        'fold_change': gene_row.get('fold_change', ''),
                        'gene_description': description,
                        'original_notes': gene_row.get('Notes', '')
                    }
                    result.update(paper)
                    results.append(result)
            else:
                # Add entry even if no papers found
                result = {
                    'arabidopsis_gene': arabidopsis_gene,
                    'hogid': gene_row.get('N0_HOGID', ''),
                    'fold_change': gene_row.get('fold_change', ''),
                    'gene_description': description,
                    'original_notes': gene_row.get('Notes', ''),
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
                }
                results.append(result)
        
        results_df = pd.DataFrame(results)
        
        # Generate summary statistics
        unique_genes = results_df['arabidopsis_gene'].nunique()
        papers_found = len(results_df[results_df['paper_title'] != 'No papers found'])
        
        logger.info(f"=== PROCESSING SUMMARY ===")
        logger.info(f"Wild-enriched Arabidopsis genes processed: {unique_genes}")
        logger.info(f"Total gene-paper combinations: {len(results_df)}")
        logger.info(f"Combinations with papers found: {papers_found}")
        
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
            'arabidopsis_gene', 'hogid', 'fold_change', 'gene_description',
            'paper_title', 'journal', 'pub_year', 'authors', 'pmid', 'doi', 
            'primary_url', 'doi_url', 'pubmed_url', 'europepmc_url', 
            'full_abstract', 'abstract_length', 'citation_count', 'original_notes'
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
            'total_arabidopsis_genes': results['arabidopsis_gene'].nunique(),
            'genes_with_papers': results[results['paper_title'] != 'No papers found']['arabidopsis_gene'].nunique(),
            'total_papers_found': len(results[results['paper_title'] != 'No papers found']),
            'papers_with_full_abstracts': len(results[(results.get('full_abstract', '') != results.get('abstract_preview', '')) & (results.get('full_abstract', '') != '')]) if 'full_abstract' in results.columns else 0,
            'avg_abstract_length': results['abstract_length'].mean() if 'abstract_length' in results.columns else 0,
            'avg_fold_change': results['fold_change'].mean() if 'fold_change' in results.columns else 0,
            'fold_change_range': {
                'min': results['fold_change'].min() if 'fold_change' in results.columns else 0,
                'max': results['fold_change'].max() if 'fold_change' in results.columns else 0
            },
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
        logger.info(f"Wild-enriched Arabidopsis genes processed: {summary['total_arabidopsis_genes']}")
        logger.info(f"Genes with papers found: {summary['genes_with_papers']}")
        logger.info(f"Total papers found: {summary['total_papers_found']}")
        logger.info(f"Papers with full abstracts: {summary.get('papers_with_full_abstracts', 0)}")
        if summary['avg_fold_change']:
            logger.info(f"Average fold change: {summary['avg_fold_change']:.2f}")
        if summary.get('avg_abstract_length'):
            logger.info(f"Average abstract length: {summary['avg_abstract_length']:.0f} characters")


def main():
    """Main execution function."""
    
    logger.info("=== DEBUG: main() function called ===")
    
    # Check command line arguments
    if len(sys.argv) < 2:
        print("Usage: python arabidopsis_literature_search.py input.csv [annotation_dir]")
        print("  input.csv: CSV file with Arabidopsis gene data")
        print("  annotation_dir: Directory with *.functAnno_mapped.csv files (optional, defaults to current directory)")
        sys.exit(1)
    
    input_file = sys.argv[1]
    annotation_dir = sys.argv[2] if len(sys.argv) > 2 else "./"
    
    logger.info(f"=== DEBUG: Input file: {input_file} ===")
    logger.info(f"=== DEBUG: Annotation dir: {annotation_dir} ===")
    
    # Check if input file exists
    if not Path(input_file).exists():
        logger.error(f"Input file not found: {input_file}")
        sys.exit(1)
    
    # Configuration
    config = {
        'input_file': input_file,
        'annotation_dir': annotation_dir,
        'output_file': input_file.replace('.csv', '_literature_results.csv'),
        'rate_limit_delay': 0.5,  # seconds between API calls
        'test_mode': False  # Set to True to test with first 5 genes only
    }
    
    logger.info("=== DEBUG: Initializing searcher ===")
    
    # Initialize the framework
    searcher = ArabidopsisLiteratureSearch(rate_limit_delay=config['rate_limit_delay'])
    
    logger.info("=== Arabidopsis Wild-Enriched Gene Literature Search ===")
    
    # Step 1: Load annotation files
    logger.info(f"Step 1: Loading annotation files from {config['annotation_dir']}...")
    searcher.annotation_data = searcher.load_annotation_files(config['annotation_dir'])
    
    if not searcher.annotation_data:
        logger.warning("No annotation files found - gene descriptions will be empty")
    
    # Step 2: Load and filter Arabidopsis genes
    logger.info(f"Step 2: Loading wild-enriched genes from {config['input_file']}...")
    logger.info("=== DEBUG: About to call load_arabidopsis_genes ===")
    wild_enriched_genes = searcher.load_arabidopsis_genes(config['input_file'])
    logger.info("=== DEBUG: Returned from load_arabidopsis_genes ===")
    
    if wild_enriched_genes.empty:
        logger.error("No wild-enriched genes with valid HOG IDs found. Exiting.")
        return
    
    # Step 3: Process all genes and get initial results
    logger.info("Step 3: Processing genes and searching literature...")
    if not config['test_mode']:
        logger.info("This may take some time depending on the number of genes...")
    
    initial_results = searcher.process_all_genes(wild_enriched_genes, test_mode=config['test_mode'])
    
    # Step 4: Consolidate papers and get full abstracts
    logger.info("Step 4: Consolidating papers and retrieving full abstracts...")
    results = searcher.consolidate_papers_by_gene(initial_results)
    
    # Step 5: Save results
    logger.info("Step 5: Saving results...")
    searcher.save_results(results, config['output_file'])
    
    logger.info("=== SEARCH COMPLETED SUCCESSFULLY ===")
    logger.info(f"Results saved to: {config['output_file']}")


if __name__ == "__main__":
    main()


# Example usage:
# python arabidopsis_literature_search.py your_input_file.csv ./annotation_files/
# python arabidopsis_literature_search.py your_input_file.csv  # Uses current directory for annotations

# The script will:
# 1. Load annotation files to get gene descriptions
# 2. Load your CSV file and filter for wild-enriched genes with valid HOG IDs
# 3. Extract Arabidopsis gene IDs (starting with "AT") that have HOG IDs
# 4. Get gene descriptions from annotation files (exact same as "description" column)
# 5. Search literature for each gene using defense/immunity keywords
# 6. Save results to a new CSV with clickable links