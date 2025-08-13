#!/usr/bin/env python3
"""
Pan-Solanum Defense Gene Literature Search Framework
===================================================

This framework maps Solanum defense genes to Arabidopsis orthologs using 
OrthoFinder N0 output and searches scientific literature to create a 
comprehensive, clickable CSV linking Solanum genes to relevant defense papers.

Usage:
    python pan_solanum_defense_literature.py

Requirements:
    pip install requests pandas tqdm

Author: Claude (adapted from pan-barley framework)
Date: August 2025
"""

import pandas as pd
import requests
import time
import csv
import json
import re
from pathlib import Path
from typing import Dict, List, Tuple, Optional, Set
from urllib.parse import quote
from tqdm import tqdm
import logging

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class PanSolanumDefenseLiteratureSearch:
    """
    Main class for mapping Solanum defense genes to Arabidopsis orthologs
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
            "PAMP", "MAMP", "PTI", "ETI", "hypersensitive response", "HR",
            "salicylic acid", "jasmonic acid", "ethylene signaling",
            "R gene", "NLR", "RLK", "PRR", "pattern recognition",
            "TNL", "CNL", "effector-triggered", "PCD", "programmed cell death"
        ]
        
    def load_n0_orthofinder_file(self, n0_filepath: str) -> pd.DataFrame:
        """
        Load N0 OrthoFinder output file and extract relevant columns.
        
        Args:
            n0_filepath: Path to N0 orthofinder TSV file
            
        Returns:
            DataFrame with HOG mappings
        """
        try:
            # Load the N0 file - it's tab-separated
            df = pd.read_csv(n0_filepath, sep='\t', low_memory=False)
            
            logger.info(f"Loaded N0 file with {len(df)} HOGs and {len(df.columns)} species")
            logger.info(f"Columns: {list(df.columns)}")
            
            # Check for required columns
            required_cols = ['HOG', 'TAIR10_pep_20110103_representative_gene_model']
            missing_cols = [col for col in required_cols if col not in df.columns]
            if missing_cols:
                logger.error(f"Missing required columns: {missing_cols}")
                return pd.DataFrame()
            
            # Get Solanum species columns (those starting with 'S' but not 'TAIR')
            solanum_columns = [col for col in df.columns if col.startswith('S') and 'TAIR' not in col]
            logger.info(f"Found {len(solanum_columns)} Solanum species: {solanum_columns}")
            
            return df
            
        except Exception as e:
            logger.error(f"Error loading N0 file: {e}")
            return pd.DataFrame()
    
    def load_defense_gene_files(self, defense_files: List[str]) -> pd.DataFrame:
        """
        Load multiple defense gene CSV files and combine them.
        
        Args:
            defense_files: List of paths to defense gene CSV files
            
        Returns:
            Combined DataFrame with all defense genes
        """
        all_defense_genes = []
        
        for file_path in defense_files:
            try:
                df = pd.read_csv(file_path)
                
                # Check for required columns
                required_cols = ['HOG', 'Species', 'Gene_ID', 'Defense_Categories']
                missing_cols = [col for col in required_cols if col not in df.columns]
                if missing_cols:
                    logger.warning(f"Missing columns in {file_path}: {missing_cols}")
                    continue
                
                logger.info(f"Loaded {len(df)} defense genes from {file_path}")
                all_defense_genes.append(df)
                
            except Exception as e:
                logger.error(f"Error loading {file_path}: {e}")
        
        if all_defense_genes:
            combined_df = pd.concat(all_defense_genes, ignore_index=True)
            logger.info(f"Combined {len(combined_df)} total defense genes from {len(all_defense_genes)} files")
            return combined_df
        else:
            logger.error("No defense gene files loaded successfully")
            return pd.DataFrame()
    
    def map_solanum_to_arabidopsis(self, defense_genes: pd.DataFrame, 
                                   n0_data: pd.DataFrame) -> pd.DataFrame:
        """
        Map Solanum defense genes to Arabidopsis orthologs using N0 HOG data.
        Since we have a N2->N0 HOG mismatch, we'll search for the actual Solanum gene IDs
        in the N0 file directly.
        
        Args:
            defense_genes: DataFrame with Solanum defense genes
            n0_data: DataFrame with N0 OrthoFinder output
            
        Returns:
            DataFrame with Solanum-Arabidopsis mappings
        """
        mappings = []
        
        # Debug: Check for HOG mismatch issue
        logger.info(f"DEBUG: Defense genes HOG prefix: {defense_genes['HOG'].iloc[0][:3]}")
        logger.info(f"DEBUG: N0 data HOG prefix: {n0_data['HOG'].iloc[0][:3]}")
        
        # Since we have N2 vs N0 HOG mismatch, we'll search by gene IDs directly
        logger.info("Using gene ID matching approach due to HOG prefix mismatch")
        
        # Get Solanum species columns from N0 file
        solanum_columns = [col for col in n0_data.columns if col.startswith('S') and 'TAIR' not in col]
        arabidopsis_col = 'TAIR10_pep_20110103_representative_gene_model'
        
        logger.info(f"Will search in {len(solanum_columns)} Solanum species columns")
        
        # Create a gene-to-arabidopsis mapping
        gene_to_arabidopsis = {}
        gene_to_hog = {}
        
        # For each row in N0 data, collect all Solanum genes and map to Arabidopsis
        for _, row in n0_data.iterrows():
            hog = row['HOG']
            arabidopsis_genes = row[arabidopsis_col]
            
            # Parse Arabidopsis genes if present
            clean_arab_genes = []
            if pd.notna(arabidopsis_genes) and arabidopsis_genes.strip():
                arab_gene_list = str(arabidopsis_genes).strip().strip('"').split(', ')
                for gene in arab_gene_list:
                    gene = gene.strip()
                    if gene and gene.startswith('AT') and 'G' in gene:
                        clean_arab_genes.append(gene)
            
            if clean_arab_genes:
                # Check each Solanum species column for genes
                for species_col in solanum_columns:
                    species_genes = row[species_col]
                    if pd.notna(species_genes) and species_genes.strip():
                        # Parse genes (comma-separated, quoted)
                        gene_list = str(species_genes).strip().strip('"').split(', ')
                        for gene in gene_list:
                            gene = gene.strip()
                            if gene and gene.startswith('mRNA_'):
                                gene_to_arabidopsis[gene] = clean_arab_genes
                                gene_to_hog[gene] = hog
        
        logger.info(f"Created gene mapping with {len(gene_to_arabidopsis)} Solanum genes mapped to Arabidopsis")
        
        # Debug: Show some example mappings
        if gene_to_arabidopsis:
            sample_genes = list(gene_to_arabidopsis.keys())[:3]
            logger.info("DEBUG: Sample Gene->Arabidopsis mappings:")
            for gene in sample_genes:
                logger.info(f"  {gene}: {gene_to_arabidopsis[gene]}")
        
        # Now map each defense gene
        successful_mappings = 0
        for _, gene_row in defense_genes.iterrows():
            gene_id = gene_row['Gene_ID']
            species = gene_row['Species']
            n2_hog = gene_row['HOG']
            
            # Look for this gene in our mapping
            if gene_id in gene_to_arabidopsis:
                arabidopsis_genes = gene_to_arabidopsis[gene_id]
                n0_hog = gene_to_hog[gene_id]
                
                # Create mapping for each Arabidopsis ortholog
                for arab_gene in arabidopsis_genes:
                    mapping = {
                        'solanum_gene': gene_id,
                        'solanum_species': species,
                        'n2_hog': n2_hog,  # Keep original N2 HOG
                        'n0_hog': n0_hog,  # Add N0 HOG
                        'defense_category': gene_row.get('Defense_Categories', ''),
                        'functional_category': gene_row.get('Functional_Category', ''),
                        'bincode': gene_row.get('BINCODE', ''),
                        'gene_description': gene_row.get('Description', ''),
                        'matched_terms': gene_row.get('Matched_Terms', ''),
                        'match_count': gene_row.get('Match_Count', 0),
                        'arabidopsis_gene': arab_gene
                    }
                    mappings.append(mapping)
                    successful_mappings += 1
            else:
                # Add entry even if no Arabidopsis mapping found
                mapping = {
                    'solanum_gene': gene_id,
                    'solanum_species': species,
                    'n2_hog': n2_hog,
                    'n0_hog': None,
                    'defense_category': gene_row.get('Defense_Categories', ''),
                    'functional_category': gene_row.get('Functional_Category', ''),
                    'bincode': gene_row.get('BINCODE', ''),
                    'gene_description': gene_row.get('Description', ''),
                    'matched_terms': gene_row.get('Matched_Terms', ''),
                    'match_count': gene_row.get('Match_Count', 0),
                    'arabidopsis_gene': None
                }
                mappings.append(mapping)
        
        mapping_df = pd.DataFrame(mappings)
        successful_unique = mapping_df[mapping_df['arabidopsis_gene'].notna()]['solanum_gene'].nunique()
        
        logger.info(f"Successfully mapped {successful_unique} out of {defense_genes['Gene_ID'].nunique()} Solanum genes to Arabidopsis")
        logger.info(f"Total gene-arabidopsis combinations: {successful_mappings}")
        logger.info(f"Unique Arabidopsis genes found: {mapping_df['arabidopsis_gene'].nunique()}")
        
        return mapping_df
        
        # Map each defense gene
        for _, gene_row in defense_genes.iterrows():
            hog = gene_row['HOG']
            gene_id = gene_row['Gene_ID']
            species = gene_row['Species']
            
            # Find Arabidopsis ortholog(s) for this HOG
            arabidopsis_genes = hog_to_arabidopsis.get(hog, [])
            
            if arabidopsis_genes:
                # Create mapping for each Arabidopsis ortholog
                for arab_gene in arabidopsis_genes:
                    mapping = {
                        'solanum_gene': gene_id,
                        'solanum_species': species,
                        'hog': hog,
                        'defense_category': gene_row.get('Defense_Categories', ''),
                        'functional_category': gene_row.get('Functional_Category', ''),
                        'bincode': gene_row.get('BINCODE', ''),
                        'gene_description': gene_row.get('Description', ''),
                        'matched_terms': gene_row.get('Matched_Terms', ''),
                        'match_count': gene_row.get('Match_Count', 0),
                        'arabidopsis_gene': arab_gene
                    }
                    mappings.append(mapping)
            else:
                # Add entry even if no Arabidopsis mapping found
                mapping = {
                    'solanum_gene': gene_id,
                    'solanum_species': species,
                    'hog': hog,
                    'defense_category': gene_row.get('Defense_Categories', ''),
                    'functional_category': gene_row.get('Functional_Category', ''),
                    'bincode': gene_row.get('BINCODE', ''),
                    'gene_description': gene_row.get('Description', ''),
                    'matched_terms': gene_row.get('Matched_Terms', ''),
                    'match_count': gene_row.get('Match_Count', 0),
                    'arabidopsis_gene': None
                }
                mappings.append(mapping)
        
        mapping_df = pd.DataFrame(mappings)
        successful_mappings = mapping_df[mapping_df['arabidopsis_gene'].notna()]
        
        logger.info(f"Successfully mapped {len(successful_mappings)} out of {len(mappings)} Solanum genes to Arabidopsis")
        logger.info(f"Unique Arabidopsis genes found: {successful_mappings['arabidopsis_gene'].nunique()}")
        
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
        
        # Enhanced defense terms for Solanum research
        defense_terms = [
            "pathogen", "immunity", "resistance", "defense", "defence", 
            "disease", "infection", "PAMP", "MAMP", "PTI", "ETI",
            "effector-triggered", "pattern recognition", "NLR", "TNL", "CNL",
            "salicylic acid", "jasmonic acid", "PCD", "programmed cell death",
            "hypersensitive response", "plant immunity", "biotic stress"
        ]
        
        # Add category-specific terms
        if defense_category:
            category_lower = defense_category.lower()
            if "pattern_recognition" in category_lower:
                defense_terms.extend(["PRR", "receptor kinase", "LRR", "RLK"])
            elif "immune_signaling" in category_lower:
                defense_terms.extend(["signaling", "hormone", "pathway"])
            elif "defense_responses" in category_lower:
                defense_terms.extend(["cell death", "necrosis", "lesion"])
            elif "effector" in category_lower:
                defense_terms.extend(["effector", "avirulence", "virulence"])
        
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
        """Extract first sentence or 200 characters of abstract."""
        if not abstract:
            return ""
        clean_abstract = re.sub(r'<[^>]+>', '', abstract)
        clean_abstract = ' '.join(clean_abstract.split())
        
        # Get first sentence or first 200 characters
        sentences = clean_abstract.split('.')
        if len(sentences) > 0 and len(sentences[0]) < 200:
            return sentences[0] + '.'
        else:
            return clean_abstract[:200] + '...' if len(clean_abstract) > 200 else clean_abstract
    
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
            mappings: DataFrame with Solanum-Arabidopsis mappings
            test_mode: If True, process only first 10 genes
            
        Returns:
            DataFrame with comprehensive results
        """
        results = []
        
        # Filter to genes with successful Arabidopsis mappings
        valid_mappings = mappings[mappings['arabidopsis_gene'].notna()].copy()
        
        if test_mode:
            valid_mappings = valid_mappings.head(10)
            logger.info("Running in test mode - processing first 10 genes only")
        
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
        
        # Phase 2: Apply cached results to all Solanum gene mappings
        logger.info("Phase 2: Applying literature results to all Solanum gene mappings...")
        
        for _, mapping in tqdm(valid_mappings.iterrows(), 
                            total=len(valid_mappings), 
                            desc="Mapping results to Solanum genes"):
            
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
        
        # Handle empty results case
        if results_df.empty:
            logger.error("No results generated - all gene mappings failed")
            return pd.DataFrame()
        
        print(results_df.head())  # Your debug print
        
        # Generate summary statistics
        unique_solanum_genes = results_df['solanum_gene'].nunique()
        unique_arabidopsis_genes = results_df['arabidopsis_gene'].nunique()
        papers_found = len(results_df[results_df['paper_title'] != 'No papers found'])
        
        logger.info(f"=== PROCESSING SUMMARY ===")
        logger.info(f"Unique Solanum genes processed: {unique_solanum_genes}")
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
            'solanum_gene', 'solanum_species', 'n2_hog', 'n0_hog', 'defense_category',
            'functional_category', 'bincode', 'gene_description', 'matched_terms',
            'match_count', 'arabidopsis_gene', 'paper_title', 'journal',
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
        
        # Calculate statistics
        total_solanum_genes = results['solanum_gene'].nunique()
        genes_with_arabidopsis = results[results['arabidopsis_gene'].notna()]['solanum_gene'].nunique()
        genes_with_papers = results[results['paper_title'] != 'No papers found']['solanum_gene'].nunique()
        total_papers = len(results[results['paper_title'] != 'No papers found'])
        
        # Defense category breakdown
        defense_categories = results['defense_category'].value_counts().to_dict()
        
        # Species breakdown
        species_breakdown = results['solanum_species'].value_counts().to_dict()
        
        # Top journals
        journal_counts = results[results['journal'] != '']['journal'].value_counts().head(15)
        top_journals = journal_counts.to_dict()
        
        # Papers by year (recent focus)
        year_counts = results[results['pub_year'] != '']['pub_year'].value_counts()
        papers_by_year = year_counts.sort_index().to_dict()
        
        summary = {
            'total_solanum_genes': total_solanum_genes,
            'genes_with_arabidopsis_mapping': genes_with_arabidopsis,
            'genes_with_papers': genes_with_papers,
            'total_papers_found': total_papers,
            'mapping_success_rate': round(genes_with_arabidopsis / total_solanum_genes * 100, 2),
            'literature_success_rate': round(genes_with_papers / genes_with_arabidopsis * 100, 2),
            'species_breakdown': species_breakdown,
            'defense_categories': defense_categories,
            'top_journals': top_journals,
            'papers_by_year': papers_by_year,
            'unique_arabidopsis_genes': results['arabidopsis_gene'].nunique()
        }
        
        # Save summary as JSON
        summary_file = output_file.replace('.csv', '_summary.json')
        with open(summary_file, 'w') as f:
            json.dump(summary, f, indent=2)
        
        logger.info(f"Summary statistics saved to {summary_file}")
        
        # Print key statistics
        logger.info("=== FINAL SUMMARY STATISTICS ===")
        logger.info(f"Total Solanum defense genes processed: {summary['total_solanum_genes']}")
        logger.info(f"Genes with Arabidopsis mapping: {summary['genes_with_arabidopsis_mapping']} ({summary['mapping_success_rate']}%)")
        logger.info(f"Genes with papers found: {summary['genes_with_papers']} ({summary['literature_success_rate']}%)")
        logger.info(f"Total papers found: {summary['total_papers_found']}")
        logger.info(f"Unique Arabidopsis genes used: {summary['unique_arabidopsis_genes']}")
        
        # Print species breakdown
        logger.info("\nSpecies breakdown:")
        for species, count in species_breakdown.items():
            logger.info(f"  {species}: {count} genes")
        
        # Print defense category breakdown
        logger.info("\nDefense category breakdown:")
        for category, count in defense_categories.items():
            logger.info(f"  {category}: {count} genes")


class PanSolanumDefenseAnalyzer:
    """Additional analysis utilities for the pan-Solanum defense literature results."""
    
    @staticmethod
    def analyze_defense_categories(results_file: str):
        """Analyze defense categories and their literature coverage."""
        df = pd.read_csv(results_file)
        
        category_analysis = df.groupby('defense_category').agg({
            'solanum_gene': 'nunique',
            'paper_title': lambda x: sum(x != 'No papers found'),
            'citation_count': 'mean',
            'solanum_species': 'nunique'
        }).round(2)
        
        category_analysis.columns = ['Unique_Genes', 'Papers_Found', 'Avg_Citations', 'Species_Count']
        return category_analysis.sort_values('Papers_Found', ascending=False)
    
    @staticmethod
    def analyze_species_coverage(results_file: str):
        """Analyze literature coverage by Solanum species."""
        df = pd.read_csv(results_file)
        
        species_analysis = df.groupby('solanum_species').agg({
            'solanum_gene': 'nunique',
            'arabidopsis_gene': lambda x: x.notna().sum(),
            'paper_title': lambda x: sum(x != 'No papers found'),
            'citation_count': 'mean'
        }).round(2)
        
        species_analysis.columns = ['Defense_Genes', 'Arabidopsis_Mapped', 'Papers_Found', 'Avg_Citations']
        
        # Calculate mapping and literature success rates
        species_analysis['Mapping_Rate'] = (species_analysis['Arabidopsis_Mapped'] / 
                                          species_analysis['Defense_Genes'] * 100).round(1)
        species_analysis['Literature_Rate'] = (species_analysis['Papers_Found'] / 
                                             species_analysis['Arabidopsis_Mapped'] * 100).round(1)
        
        return species_analysis.sort_values('Papers_Found', ascending=False)
    
    @staticmethod
    def find_highly_cited_papers(results_file: str, min_citations: int = 50):
        """Find highly cited papers in the results."""
        df = pd.read_csv(results_file)
        
        highly_cited = df[
            (df['citation_count'] >= min_citations) & 
            (df['paper_title'] != 'No papers found')
        ].sort_values('citation_count', ascending=False)
        
        return highly_cited[['solanum_gene', 'solanum_species', 'arabidopsis_gene', 
                           'defense_category', 'paper_title', 'journal', 'pub_year', 
                           'citation_count', 'primary_url']]
    
    @staticmethod
    def find_novel_defense_genes(results_file: str):
        """Find Solanum defense genes with no literature (potential novel targets)."""
        df = pd.read_csv(results_file)
        
        # Genes with Arabidopsis mapping but no papers found
        novel_candidates = df[
            (df['arabidopsis_gene'].notna()) & 
            (df['paper_title'] == 'No papers found')
        ][['solanum_gene', 'solanum_species', 'arabidopsis_gene', 'defense_category', 
           'functional_category', 'gene_description']].drop_duplicates()
        
        return novel_candidates.sort_values(['defense_category', 'solanum_species'])


def main():
    """Main execution function."""
    
    # Configuration
    config = {
        'n0_orthofinder_file': 'res-jul17-pho-N0.tsv',  # OrthoFinder N0 output file
        'defense_gene_files': [
            'defense_genes_wild_enriched.Sanguivi.csv',
            'defense_genes_wild_enriched.Slinnaeanum.csv'
            # Add more defense gene files as needed
        ],
        'output_file': 'pan_solanum_defense_papers_clickable.csv',
        'rate_limit_delay': 0.5,  # seconds between API calls
        'test_mode': False  # Set to True for testing with subset
    }
    
    # Initialize the framework
    searcher = PanSolanumDefenseLiteratureSearch(rate_limit_delay=config['rate_limit_delay'])
    
    logger.info("=== Pan-Solanum Defense Gene Literature Search Framework ===")
    
    # Step 1: Load N0 OrthoFinder file
    logger.info("Step 1: Loading N0 OrthoFinder output...")
    n0_data = searcher.load_n0_orthofinder_file(config['n0_orthofinder_file'])
    
    if n0_data.empty:
        logger.error("Failed to load N0 OrthoFinder file. Exiting.")
        return
    
    # Step 2: Load defense gene files
    logger.info("Step 2: Loading Solanum defense gene files...")
    defense_genes = searcher.load_defense_gene_files(config['defense_gene_files'])
    
    if defense_genes.empty:
        logger.error("Failed to load defense gene files. Exiting.")
        return
    
    # Step 3: Map Solanum genes to Arabidopsis orthologs
    logger.info("Step 3: Mapping Solanum defense genes to Arabidopsis orthologs...")
    mappings = searcher.map_solanum_to_arabidopsis(defense_genes, n0_data)
    
    # Debug: Check mapping results
    logger.info(f"DEBUG: Mappings shape: {mappings.shape}")
    if not mappings.empty:
        logger.info(f"DEBUG: Mappings columns: {list(mappings.columns)}")
        logger.info(f"DEBUG: Successful Arabidopsis mappings: {mappings['arabidopsis_gene'].notna().sum()}")
        logger.info(f"DEBUG: Sample mappings:")
        logger.info(mappings.head())
    else:
        logger.error("DEBUG: No mappings created - this is the problem!")
        return
    
    # Step 4: Process all genes and search literature
    logger.info("Step 4: Processing all genes and searching literature...")
    if config['test_mode']:
        logger.info("Running in TEST MODE - processing subset of genes")
    else:
        logger.info("This may take several hours depending on the number of genes...")
    
    full_results = searcher.process_all_genes(mappings, test_mode=config['test_mode'])
    
    # Step 5: Save results
    searcher.save_results(full_results, config['output_file'])
    
    logger.info("=== FRAMEWORK COMPLETED SUCCESSFULLY ===")
    logger.info(f"Results saved to: {config['output_file']}")
    logger.info(f"Summary saved to: {config['output_file'].replace('.csv', '_summary.json')}")


def run_analysis_examples():
    """Run example analyses on the results."""
    
    results_file = 'pan_solanum_defense_papers_clickable.csv'
    
    print("=== Pan-Solanum Defense Gene Analysis Examples ===\n")
    
    # Defense category analysis
    print("=== Defense Category Analysis ===")
    try:
        category_stats = PanSolanumDefenseAnalyzer.analyze_defense_categories(results_file)
        print(category_stats)
    except FileNotFoundError:
        print("Results file not found. Run main analysis first.")
        return
    
    print("\n=== Species Coverage Analysis ===")
    species_stats = PanSolanumDefenseAnalyzer.analyze_species_coverage(results_file)
    print(species_stats)
    
    print("\n=== Highly Cited Papers (50+ citations) ===")
    highly_cited = PanSolanumDefenseAnalyzer.find_highly_cited_papers(results_file, min_citations=50)
    print(highly_cited.head(10))
    
    print("\n=== Novel Defense Gene Candidates (No Literature) ===")
    novel_genes = PanSolanumDefenseAnalyzer.find_novel_defense_genes(results_file)
    print(f"Found {len(novel_genes)} potential novel defense genes")
    print(novel_genes.head(10))
    
    # Save novel genes to separate file
    novel_output = results_file.replace('.csv', '_novel_candidates.csv')
    novel_genes.to_csv(novel_output, index=False)
    print(f"\nNovel gene candidates saved to: {novel_output}")


# Additional utility functions for pan-Solanum specific analyses

def compare_defense_across_species(results_file: str):
    """Compare defense gene families across Solanum species."""
    df = pd.read_csv(results_file)
    
    # Create species vs defense category matrix
    species_defense_matrix = df.groupby(['solanum_species', 'defense_category']).size().unstack(fill_value=0)
    
    print("=== Defense Gene Distribution Across Species ===")
    print(species_defense_matrix)
    
    # Calculate Jaccard similarity between species
    from sklearn.metrics import jaccard_score
    import numpy as np
    
    species_list = list(species_defense_matrix.index)
    similarity_matrix = pd.DataFrame(index=species_list, columns=species_list)
    
    for i, sp1 in enumerate(species_list):
        for j, sp2 in enumerate(species_list):
            if i <= j:
                # Convert to binary presence/absence
                vec1 = (species_defense_matrix.loc[sp1] > 0).astype(int)
                vec2 = (species_defense_matrix.loc[sp2] > 0).astype(int)
                
                # Calculate Jaccard similarity
                intersection = sum(vec1 & vec2)
                union = sum(vec1 | vec2)
                jaccard = intersection / union if union > 0 else 0
                
                similarity_matrix.loc[sp1, sp2] = jaccard
                similarity_matrix.loc[sp2, sp1] = jaccard
    
    print("\n=== Species Similarity Matrix (Jaccard Index) ===")
    print(similarity_matrix.round(3))
    
    return species_defense_matrix, similarity_matrix


def identify_core_vs_accessory_defense_genes(results_file: str, min_species: int = 2):
    """Identify core vs accessory defense genes across Solanum species."""
    df = pd.read_csv(results_file)
    
    # Group by HOG and count species
    hog_species_count = df.groupby('hog')['solanum_species'].nunique().reset_index()
    hog_species_count.columns = ['hog', 'species_count']
    
    # Merge with defense gene info
    hog_info = df.groupby('hog').agg({
        'defense_category': 'first',
        'functional_category': 'first',
        'arabidopsis_gene': 'first',
        'paper_title': lambda x: sum(x != 'No papers found')
    }).reset_index()
    
    hog_analysis = hog_species_count.merge(hog_info, on='hog')
    hog_analysis.columns = ['hog', 'species_count', 'defense_category', 'functional_category', 
                           'arabidopsis_gene', 'papers_found']
    
    # Classify as core vs accessory
    total_species = df['solanum_species'].nunique()
    hog_analysis['gene_type'] = hog_analysis['species_count'].apply(
        lambda x: 'Core' if x >= min_species else 'Accessory'
    )
    
    core_genes = hog_analysis[hog_analysis['gene_type'] == 'Core']
    accessory_genes = hog_analysis[hog_analysis['gene_type'] == 'Accessory']
    
    print(f"=== Core vs Accessory Defense Genes ===")
    print(f"Core genes (≥{min_species} species): {len(core_genes)}")
    print(f"Accessory genes (<{min_species} species): {len(accessory_genes)}")
    print(f"\nCore genes with literature: {sum(core_genes['papers_found'] > 0)}")
    print(f"Accessory genes with literature: {sum(accessory_genes['papers_found'] > 0)}")
    
    return hog_analysis


if __name__ == "__main__":
    # Run main analysis
    main()
    
    # Uncomment to run additional analyses after main analysis completes
    # run_analysis_examples()
    # compare_defense_across_species('pan_solanum_defense_papers_clickable.csv')
    # identify_core_vs_accessory_defense_genes('pan_solanum_defense_papers_clickable.csv')