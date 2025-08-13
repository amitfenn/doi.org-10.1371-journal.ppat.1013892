#!/usr/bin/env python3
"""
Debug script to understand what's happening with the Mercator files
"""

import sys

def analyze_file(filename):
    """Analyze a Mercator file line by line"""
    print(f"\n=== Analyzing {filename} ===")
    
    with open(filename, 'r', encoding='utf-8') as f:
        lines = f.readlines()
    
    print(f"Total lines in file: {len(lines)}")
    
    # Check header
    header = lines[0].strip()
    print(f"Header: {header}")
    
    # Analyze first 10 data lines
    print("\nFirst 10 data lines:")
    for i in range(1, min(11, len(lines))):
        line = lines[i].strip()
        parts = line.split('\t')
        print(f"Line {i+1}: {len(parts)} fields - {line[:100]}...")
    
    # Count lines with different field counts
    field_counts = {}
    empty_lines = 0
    
    for i in range(1, len(lines)):  # Skip header
        line = lines[i].strip()
        if not line:
            empty_lines += 1
            continue
        
        parts = line.split('\t')
        field_count = len(parts)
        field_counts[field_count] = field_counts.get(field_count, 0) + 1
    
    print(f"\nField count distribution:")
    for count, freq in sorted(field_counts.items()):
        print(f"  {count} fields: {freq} lines")
    
    print(f"Empty lines: {empty_lines}")
    
    # Check for duplicate keys (BINCODE + NAME)
    keys = set()
    duplicate_keys = set()
    
    for i in range(1, len(lines)):  # Skip header
        line = lines[i].strip()
        if not line:
            continue
        
        parts = line.split('\t')
        if len(parts) >= 2:
            bincode = parts[0].strip("'").strip()
            name = parts[1].strip("'").strip()
            key = (bincode, name)
            
            if key in keys:
                duplicate_keys.add(key)
            else:
                keys.add(key)
    
    print(f"\nUnique keys (BINCODE + NAME): {len(keys)}")
    print(f"Duplicate keys within file: {len(duplicate_keys)}")
    
    if duplicate_keys:
        print("Sample duplicate keys:")
        for i, key in enumerate(list(duplicate_keys)[:5]):
            print(f"  {key}")

def main():
    if len(sys.argv) != 3:
        print("Usage: python debug_mercator.py <file1> <file2>")
        sys.exit(1)
    
    file1, file2 = sys.argv[1], sys.argv[2]
    
    analyze_file(file1)
    analyze_file(file2)
    
    # Check for overlap between files
    print("\n=== Checking overlap between files ===")
    
    def get_keys_from_file(filename):
        keys = set()
        with open(filename, 'r', encoding='utf-8') as f:
            next(f)  # Skip header
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split('\t')
                if len(parts) >= 2:
                    bincode = parts[0].strip("'").strip()
                    name = parts[1].strip("'").strip()
                    keys.add((bincode, name))
        return keys
    
    keys1 = get_keys_from_file(file1)
    keys2 = get_keys_from_file(file2)
    
    overlap = keys1.intersection(keys2)
    only_in_1 = keys1 - keys2
    only_in_2 = keys2 - keys1
    
    print(f"Keys only in {file1}: {len(only_in_1)}")
    print(f"Keys only in {file2}: {len(only_in_2)}")
    print(f"Keys in both files: {len(overlap)}")
    print(f"Total unique keys: {len(keys1.union(keys2))}")

if __name__ == "__main__":
    main()
