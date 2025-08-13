#!/usr/bin/env python3
"""
Script to merge two Mercator plant annotation files, keeping the line with more information
when duplicates are found based on BINCODE and NAME combination.
"""

import sys
import csv
from collections import defaultdict

def count_non_empty_fields(row):
    """Count non-empty fields in a row (excluding empty strings and whitespace)"""
    return sum(1 for field in row if field.strip() and field.strip() != "''")

def parse_mercator_file(filename):
    """Parse a Mercator results file and return a dictionary of entries"""
    entries = {}
    line_count = 0
    skipped_lines = 0
    
    with open(filename, 'r', encoding='utf-8') as f:
        # Skip the header line
        header = next(f)
        
        for line_num, line in enumerate(f, 2):  # Start from line 2
            line_count += 1
            line = line.strip()
            if not line:
                continue
                
            # Split by tab and handle the case where TYPE field might be missing
            parts = line.split('\t')
            
            # Ensure we have at least 4 columns (BINCODE, NAME, IDENTIFIER, DESCRIPTION)
            if len(parts) < 4:
                skipped_lines += 1
                print(f"Warning: Skipping malformed line {line_num}: {line[:100]}...")
                continue
            
            # Pad with empty string if TYPE is missing
            while len(parts) < 5:
                parts.append('')
            
            bincode = parts[0].strip("'").strip()
            name = parts[1].strip("'").strip()
            identifier = parts[2].strip("'").strip()
            description = parts[3].strip("'").strip()
            type_field = parts[4].strip("'").strip() if len(parts) > 4 else ''
            
            # Use BINCODE + NAME + IDENTIFIER as the key for uniqueness
            # This allows multiple genes per functional category
            key = (bincode, name, identifier)
            
            # Store the full row data
            entry = {
                'bincode': bincode,
                'name': name,
                'identifier': identifier,
                'description': description,
                'type': type_field,
                'info_count': count_non_empty_fields([bincode, name, identifier, description, type_field])
            }
            
            entries[key] = entry
    
    if skipped_lines > 0:
        print(f"Skipped {skipped_lines} malformed lines out of {line_count} total lines")
    
    return entries

def merge_entries(entries1, entries2):
    """Merge two dictionaries of entries, keeping the one with more information"""
    merged = {}
    
    # First, add all entries from file1
    for key, entry in entries1.items():
        merged[key] = entry
    
    # Then process entries from file2
    for key, entry in entries2.items():
        if key in merged:
            # Same gene in both files - compare information content
            if entry['info_count'] > merged[key]['info_count']:
                merged[key] = entry
            elif entry['info_count'] == merged[key]['info_count']:
                # If same amount of info, prefer the one with longer description
                if len(entry['description']) > len(merged[key]['description']):
                    merged[key] = entry
        else:
            # New entry, add it
            merged[key] = entry
    
    return merged

def write_merged_file(merged_entries, output_filename):
    """Write the merged entries to a new file"""
    with open(output_filename, 'w', encoding='utf-8') as f:
        # Write header
        f.write("BINCODE\tNAME\tIDENTIFIER\tDESCRIPTION\tTYPE\n")
        
        # Sort by bincode for consistent output
        sorted_entries = sorted(merged_entries.values(), key=lambda x: x['bincode'])
        
        for entry in sorted_entries:
            # Format fields with quotes as in original
            bincode = f"'{entry['bincode']}'"
            name = f"'{entry['name']}'"
            identifier = f"'{entry['identifier']}'"
            description = f"'{entry['description']}'"
            type_field = f"'{entry['type']}'"
            
            f.write(f"{bincode}\t{name}\t{identifier}\t{description}\t{type_field}\n")

def main():
    if len(sys.argv) != 4:
        print("Usage: python merge_mercator.py <file1> <file2> <output_file>")
        print("Example: python merge_mercator.py Job10758.results.txt Job18676.results.txt merged_results.txt")
        sys.exit(1)
    
    file1, file2, output_file = sys.argv[1], sys.argv[2], sys.argv[3]
    
    print(f"Reading {file1}...")
    entries1 = parse_mercator_file(file1)
    print(f"Found {len(entries1)} entries in {file1}")
    
    print(f"Reading {file2}...")
    entries2 = parse_mercator_file(file2)
    print(f"Found {len(entries2)} entries in {file2}")
    
    print("Merging entries...")
    merged = merge_entries(entries1, entries2)
    print(f"Merged to {len(merged)} unique entries")
    
    print(f"Writing merged results to {output_file}...")
    write_merged_file(merged, output_file)
    print("Done!")
    
    # Print some statistics
    total_original = len(entries1) + len(entries2)
    duplicates_removed = total_original - len(merged)
    print(f"\nStatistics:")
    print(f"Total entries in both files: {total_original}")
    print(f"Unique entries after merge: {len(merged)}")
    print(f"Duplicate entries removed: {duplicates_removed}")

if __name__ == "__main__":
    main()