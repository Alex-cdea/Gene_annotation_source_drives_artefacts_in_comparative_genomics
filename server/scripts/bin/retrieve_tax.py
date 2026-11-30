#!/usr/bin/env python3
"""
Script to retrieve recursive parent names from two or three files:
- File 1: number\tname (maps numbers to names)
- File 2: child\tparent (maps child numbers to parent numbers)
- File 3 (optional): accession\tchildnumber (batch query file)

Usage:
    python script.py <file1> <file2> <number>           # Single query
    python script.py <file1> <file2>                    # Interactive mode
    python script.py <file1> <file2> -f <file3>         # Batch mode with file3
"""

import sys

def load_number_to_name(filename):
    """Load mapping of numbers to names from file1."""
    mapping = {}
    with open(filename, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) >= 2:
                number = parts[0].strip()
                name = parts[1].strip()
                mapping[number] = name
    return mapping

def load_child_to_parent(filename):
    """Load mapping of child to parent numbers from file2."""
    mapping = {}
    with open(filename, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) >= 2:
                child = parts[0].strip()
                parent = parts[1].strip()
                mapping[child] = parent
    return mapping

def load_accession_queries(filename):
    """Load accession to child number mappings from file3."""
    queries = []
    with open(filename, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) >= 2:
                accession = parts[0].strip()
                child_number = parts[1].strip()
                queries.append((accession, child_number))
    return queries

def get_parent_hierarchy(number, num_to_name, child_to_parent, visited=None):
    """
    Recursively get all parent names for a given number.
    Returns a list of names from child to ultimate parent.
    """
    if visited is None:
        visited = set()
    
    # Avoid infinite loops
    if number in visited:
        return []
    visited.add(number)
    
    # Get the name for current number
    names = []
    if number in num_to_name:
        names.append(num_to_name[number])
    
    # Check if this number has a parent
    if number in child_to_parent:
        parent_number = child_to_parent[number]
        # Recursively get parent names
        parent_names = get_parent_hierarchy(parent_number, num_to_name, 
                                            child_to_parent, visited)
        names.extend(parent_names)
    
    return names

def main():
    # Parse command line arguments
    if len(sys.argv) < 3:
        print("Usage: python script.py <file1> <file2> [number]", file=sys.stderr)
        print("       python script.py <file1> <file2> -f <file3>", file=sys.stderr)
        print("  file1: Path to number->name mapping file", file=sys.stderr)
        print("  file2: Path to child->parent mapping file", file=sys.stderr)
        print("  number: (optional) Number to query", file=sys.stderr)
        print("  -f file3: Batch mode with accession->number file", file=sys.stderr)
        sys.exit(1)
    
    file1 = sys.argv[1]
    file2 = sys.argv[2]
    
    # Load mappings
    #print("Loading data...", file=sys.stderr)
    try:
        num_to_name = load_number_to_name(file1)
        child_to_parent = load_child_to_parent(file2)
    except FileNotFoundError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)
    
    #print(f"Loaded {len(num_to_name)} number-to-name mappings", file=sys.stderr)
    #print(f"Loaded {len(child_to_parent)} child-to-parent relationships", file=sys.stderr)
    
    # Batch mode with file3
    if len(sys.argv) >= 4 and sys.argv[3] == '-f':
        if len(sys.argv) < 5:
            print("Error: -f requires a file path", file=sys.stderr)
            sys.exit(1)
        
        file3 = sys.argv[4]
        try:
            queries = load_accession_queries(file3)
        except FileNotFoundError as e:
            print(f"Error: {e}", file=sys.stderr)
            sys.exit(1)
        
        print(f"Processing {len(queries)} queries from {file3}...", file=sys.stderr)
        
        for accession, child_number in queries:
            hierarchy = get_parent_hierarchy(child_number, num_to_name, child_to_parent)
            
            if hierarchy:
                result = ";".join(hierarchy)
                print(f"{accession}\t{result}")
            else:
                print(f"{accession}\t", file=sys.stderr)
                print(f"Warning: No data found for {accession} (number: {child_number})", file=sys.stderr)
    
    # Single query mode
    elif len(sys.argv) >= 4:
        number = sys.argv[3]
        hierarchy = get_parent_hierarchy(number, num_to_name, child_to_parent)
        
        if hierarchy:
            result = ";".join(hierarchy)
            print(result)
        else:
            print(f"No data found for number: {number}", file=sys.stderr)
            sys.exit(1)
    
    # Interactive query loop
    else:
        while True:
            print("\n" + "="*50, file=sys.stderr)
            try:
                number = input("\nEnter a number (or 'quit' to exit): ").strip()
            except (EOFError, KeyboardInterrupt):
                print("\nExiting...", file=sys.stderr)
                break
            
            if number.lower() in ('quit', 'exit', 'q'):
                break
            
            if not number:
                continue
            
            # Get hierarchy
            hierarchy = get_parent_hierarchy(number, num_to_name, child_to_parent)
            
            if hierarchy:
                result = ";".join(hierarchy)
                print(f"\nHierarchy: {result}")
            else:
                print(f"\nNo data found for number: {number}")

if __name__ == "__main__":
    main()