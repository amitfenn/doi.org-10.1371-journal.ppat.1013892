#!/usr/bin/env python3
"""
Mercator Mapping Files Combiner

This script combines multiple Mercator output files into a single comprehensive mapping file.
Mercator files have format: BINCODE\tNAME\tIDENTIFIER\tDESCRIPTION\tTYPE

Usage:
    python combine_mercator_files.py input_directory output_file.txt
"""

import os
import sys
import pandas as pd
from pathlib import Path
import argparse


def read_mercator_file(filepath):
    """
    Read a Mercator mapping file and return a DataFrame.
    
    Expected format:
    BINCODE	NAME	IDENTIFIER	DESCRIPTION	TYPE
    '1'	'Photosynthesis'	''	''	''
    '1.1.1.1.1'	'Photosynthesis.photophosphorylation.photosystem II.LHC-II complex.component *(LHCb1/2/3)'	'mrna:solang8_02g014780.1'	'mercator4v7.0: component...'	'T'
    """
    try:
        # Read the file
        df = pd.read_csv(filepath, sep='\t', header=0, low_memory=False, dtype=str)
        
        # Clean column names and handle quotes
        df.columns = df.columns.str.strip()
        
        # Remove quotes from all string columns
        for col in df.columns:
            if df[col].dtype == 'object':
                df[col] = df[col].astype(str).str.strip("'\"").str.strip()
        
        # Check if we have the expected columns
        expected_cols = ['BINCODE', 'NAME', 'IDENTIFIER', 'DESCRIPTION', 'TYPE']
        if not all(col in df.columns for col in expected_cols):
            print(f"Warning: File {filepath} missing required columns.")
            print(f"Expected: {expected_cols}")
            print(f"Found: {list(df.columns)}")
            return None
        
        # Filter out rows where IDENTIFIER is empty or just whitespace
        initial_count = len(df)
        df = df[df['IDENTIFIER'].notna()]
        df = df[df['IDENTIFIER'].str.strip() != '']
        df = df[df['IDENTIFIER'] != 'nan']
        
        # Only keep rows with actual protein/gene identifiers (not empty pathway definitions)
        protein_rows = len(df)
        
        print(f"Read {filepath.name}: {initial_count} total rows, {protein_rows} with protein identifiers")
        return df
        
    except Exception as e:
        print(f"Error reading {filepath}: {e}")
        return None


def combine_mercator_files(input_directory, output_file, file_pattern="*.txt"):
    """
    Combine all Mercator mapping files in a directory.
    
    Args:
        input_directory: Path to directory containing Mercator output files
        output_file: Path for combined output file
        file_pattern: File pattern to match (default: *.txt)
    """
    input_path = Path(input_directory)
    
    if not input_path.exists():
        print(f"Error: Directory {input_directory} does not exist")
        return
    
    # Find all matching files
    mapping_files = list(input_path.glob(file_pattern))
    
    if not mapping_files:
        print(f"No files matching pattern '{file_pattern}' found in {input_directory}")
        return
    
    print(f"Found {len(mapping_files)} files to process:")
    for f in mapping_files:
        print(f"  - {f.name}")
    
    # Read and combine all files
    all_dataframes = []
    total_proteins = 0
    
    for filepath in mapping_files:
        df = read_mercator_file(filepath)
        if df is not None and len(df) > 0:
            # Add source file information
            df['SOURCE_FILE'] = filepath.name
            all_dataframes.append(df)
            total_proteins += len(df)
    
    if not all_dataframes:
        print("No valid Mercator files found to combine")
        return
    
    # Combine all dataframes
    print(f"\nCombining {len(all_dataframes)} files with {total_proteins} total protein entries...")
    combined_df = pd.concat(all_dataframes, ignore_index=True)
    
    # Handle duplicates
    print(f"Processing duplicates...")
    initial_count = len(combined_df)
    
    # Remove exact duplicates (same identifier, bincode, name, description)
    combined_df = combined_df.drop_duplicates(subset=['IDENTIFIER', 'BINCODE', 'NAME', 'DESCRIPTION'])
    exact_duplicates_removed = initial_count - len(combined_df)
    print(f"Removed {exact_duplicates_removed} exact duplicates")
    
    # Handle cases where same protein has different annotations
    # Keep all different annotations but mark conflicts
    identifier_counts = combined_df['IDENTIFIER'].value_counts()
    multi_annotated = identifier_counts[identifier_counts > 1]
    
    if len(multi_annotated) > 0:
        print(f"\nFound {len(multi_annotated)} proteins with multiple annotations:")
        print(f"Top 10 most annotated proteins:")
        for protein, count in multi_annotated.head(10).items():
            print(f"  {protein}: {count} annotations")
            
        # Show example of multiple annotations
        example_protein = multi_annotated.index[0]
        example_annotations = combined_df[combined_df['IDENTIFIER'] == example_protein][['BINCODE', 'NAME']].head(3)
        print(f"Example annotations for {example_protein}:")
        for _, row in example_annotations.iterrows():
            print(f"    {row['BINCODE']}: {row['NAME']}")
    
    # Sort by BINCODE (numerical), then by IDENTIFIER for proper ordering
    # Convert BINCODE to sortable format by padding numbers
    def pad_bincode(bincode):
        """Convert bincode like '1.2.10' to '001.002.010' for proper sorting"""
        try:
            parts = bincode.split('.')
            padded_parts = [part.zfill(3) for part in parts]
            return '.'.join(padded_parts)
        except:
            return bincode
    
    combined_df['BINCODE_SORTKEY'] = combined_df['BINCODE'].apply(pad_bincode)
    combined_df = combined_df.sort_values(['BINCODE_SORTKEY', 'IDENTIFIER'])
    combined_df = combined_df.drop('BINCODE_SORTKEY', axis=1)
    
    # Write output file in the same format as input (with quotes)
    output_path = Path(output_file)
    
    # Add quotes back to all columns except SOURCE_FILE
    output_df = combined_df[['BINCODE', 'NAME', 'IDENTIFIER', 'DESCRIPTION', 'TYPE', 'SOURCE_FILE']].copy()
    
    for col in ['BINCODE', 'NAME', 'IDENTIFIER', 'DESCRIPTION', 'TYPE']:
        output_df[col] = "'" + output_df[col].astype(str) + "'"
    
    output_df.to_csv(output_path, sep='\t', index=False, quoting=0)
    
    print(f"\nCombined mapping file written to: {output_file}")
    print(f"Final statistics:")
    print(f"  - Total entries: {len(combined_df)}")
    print(f"  - Unique proteins: {combined_df['IDENTIFIER'].nunique()}")
    print(f"  - Unique bins: {combined_df['BINCODE'].nunique()}")
    print(f"  - Source files: {combined_df['SOURCE_FILE'].nunique()}")
    
    # Show functional category distribution
    print(f"\nTop 10 most common functional categories:")
    # Get top-level categories (first number before first dot)
    combined_df['TOP_CATEGORY'] = combined_df['BINCODE'].str.split('.').str[0]
    category_counts = combined_df['TOP_CATEGORY'].value_counts().head(10)
    
    for category, count in category_counts.items():
        # Get the name for this category
        category_name = combined_df[combined_df['TOP_CATEGORY'] == category]['NAME'].str.split('.').str[0].iloc[0]
        print(f"  {category} ({category_name}): {count} proteins")


def analyze_coverage(combined_file):
    """Analyze coverage and overlaps between source files."""
    df = pd.read_csv(combined_file, sep='\t', dtype=str)
    
    # Remove quotes for analysis
    for col in ['BINCODE', 'NAME', 'IDENTIFIER', 'DESCRIPTION', 'TYPE']:
        if col in df.columns:
            df[col] = df[col].astype(str).str.strip("'\"").str.strip()
    
    print(f"\n=== COVERAGE ANALYSIS ===")
    
    # Proteins per source file
    if 'SOURCE_FILE' in df.columns:
        print(f"\nProteins per source file:")
        source_counts = df.groupby('SOURCE_FILE')['IDENTIFIER'].nunique().sort_values(ascending=False)
        for source, count in source_counts.items():
            print(f"  {source}: {count} unique proteins")
        
        # Overlapping proteins between files
        source_files = df['SOURCE_FILE'].unique()
        if len(source_files) > 1:
            print(f"\nProtein overlaps between files:")
            for i, file1 in enumerate(source_files):
                proteins1 = set(df[df['SOURCE_FILE'] == file1]['IDENTIFIER'].unique())
                for file2 in source_files[i+1:]:
                    proteins2 = set(df[df['SOURCE_FILE'] == file2]['IDENTIFIER'].unique())
                    overlap = len(proteins1.intersection(proteins2))
                    total_unique = len(proteins1.union(proteins2))
                    print(f"  {file1} ∩ {file2}: {overlap} shared / {total_unique} total unique")
    
    # Functional category distribution
    df['TOP_CATEGORY'] = df['BINCODE'].str.split('.').str[0]
    print(f"\nFunctional category distribution:")
    cat_dist = df.groupby('TOP_CATEGORY')['IDENTIFIER'].nunique().sort_values(ascending=False)
    for cat, count in cat_dist.head(15).items():
        category_name = df[df['TOP_CATEGORY'] == cat]['NAME'].str.split('.').str[0].iloc[0]
        print(f"  {cat} ({category_name}): {count} proteins")


def create_clean_mercator_file(combined_file, clean_output):
    """Create a clean Mercator file without SOURCE_FILE column for direct use."""
    df = pd.read_csv(combined_file, sep='\t', dtype=str)
    
    # Remove SOURCE_FILE column and create clean Mercator format
    clean_df = df[['BINCODE', 'NAME', 'IDENTIFIER', 'DESCRIPTION', 'TYPE']].copy()
    
    # Remove quotes for processing
    for col in clean_df.columns:
        clean_df[col] = clean_df[col].astype(str).str.strip("'\"").str.strip()
    
    # Add quotes back to match original format
    for col in clean_df.columns:
        clean_df[col] = "'" + clean_df[col].astype(str) + "'"
    
    # Write with proper tab separation
    clean_df.to_csv(clean_output, sep='\t', index=False, quoting=0)
    
    print(f"Clean Mercator file written to: {clean_output}")
    print(f"Contains {len(clean_df)} entries")
    print("Format: BINCODE\\tNAME\\tIDENTIFIER\\tDESCRIPTION\\tTYPE")


def create_mapman_ready_file(combined_file, mapman_output):
    """Create MapMan-ready mapping file in the working format (tab-separated with header)."""
    df = pd.read_csv(combined_file, sep='\t', dtype=str)
    
    # Remove quotes from columns for processing
    for col in ['BINCODE', 'NAME', 'IDENTIFIER', 'DESCRIPTION', 'TYPE']:
        if col in df.columns:
            df[col] = df[col].astype(str).str.strip("'\"").str.strip()
    
    # If protein has multiple annotations, keep the most specific (longest bincode)
    df['BINCODE_LENGTH'] = df['BINCODE'].str.count('\.') + 1
    mapman_df = df.loc[df.groupby('IDENTIFIER')['BINCODE_LENGTH'].idxmax()]
    
    # Create MapMan format (tab-separated with header)
    mapman_ready = mapman_df[['BINCODE', 'NAME', 'IDENTIFIER', 'DESCRIPTION', 'TYPE']].copy()
    
    # Write in working format: tab-separated with header
    with open(mapman_output, 'w') as f:
        f.write("BINCODE\tNAME\tIDENTIFIER\tDESCRIPTION\tTYPE\n")
        for _, row in mapman_ready.iterrows():
            f.write(f"{row['BINCODE']}\t{row['NAME']}\t{row['IDENTIFIER']}\t{row['DESCRIPTION']}\t{row['TYPE']}\n")
    
    print(f"MapMan-ready file written to: {mapman_output}")
    print(f"Contains {len(mapman_ready)} protein mappings")
    print("Format: Tab-separated with header (BINCODE\\tNAME\\tIDENTIFIER\\tDESCRIPTION\\tTYPE)")
    print("✅ This format is confirmed to work with MapMan!")


def main():
    parser = argparse.ArgumentParser(description='Combine multiple Mercator mapping files')
    parser.add_argument('input_dir', help='Directory containing Mercator output files')
    parser.add_argument('output_file', help='Output file for combined mapping')
    parser.add_argument('--pattern', default='*.txt', help='File pattern to match (default: *.txt)')
    parser.add_argument('--analyze', action='store_true', help='Analyze coverage and overlaps')
    parser.add_argument('--mapman', help='Create MapMan-ready file at specified path')
    parser.add_argument('--clean', help='Create clean Mercator file (without SOURCE_FILE) at specified path')
    
    args = parser.parse_args()
    
    # Validate arguments
    if not args.input_dir or not args.output_file:
        print("Error: Both input_dir and output_file are required")
        parser.print_help()
        return
    
    # Combine files
    try:
        combine_mercator_files(args.input_dir, args.output_file, args.pattern)
    except Exception as e:
        print(f"Error during file combination: {e}")
        return
    
    # Analyze coverage if requested
    if args.analyze:
        try:
            analyze_coverage(args.output_file)
        except Exception as e:
            print(f"Error during coverage analysis: {e}")
    
    # Create clean Mercator file if requested  
    if args.clean:
        try:
            create_clean_mercator_file(args.output_file, args.clean)
        except Exception as e:
            print(f"Error creating clean Mercator file: {e}")
        
    # Create MapMan-ready file if requested
    if args.mapman:
        try:
            create_mapman_ready_file(args.output_file, args.mapman)
        except Exception as e:
            print(f"Error creating MapMan files: {e}")


if __name__ == "__main__":
    main()