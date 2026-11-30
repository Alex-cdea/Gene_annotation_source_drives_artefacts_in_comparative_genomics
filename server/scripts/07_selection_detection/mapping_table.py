import os
import sys
import argparse
from ete3 import Tree
import re
import xml.etree.ElementTree as ET

def parse_arguments():
    parser = argparse.ArgumentParser(
        description='Create mapping between gene branches and species branches with statistical enrichment.'
    )
    parser.add_argument(
        '-s', '--species-tree',
        required=True,
        help='Path to the species tree file (Newick format)'
    )
    parser.add_argument(
        '-x', '--xml-dir',
        help='Directory containing GeneRax XML output files for multiple orthogroups'
    )
    parser.add_argument(
        '-X', '--xml-file',
        help='Single XML file for one orthogroup'
    )
    parser.add_argument(
        '-t', '--tree-path',
        help='Path to gene tree file (single file mode) or directory containing gene tree files (multi-orthogroup mode)'
    )
    parser.add_argument(
        '-g', '--godon-stats',
        required=True,
        help='Path to the Godon statistics file (CSV format)'
    )
    parser.add_argument(
        '-o', '--output-dir',
        required=True,
        help='Directory where output files will be created'
    )
    parser.add_argument(
        '-c', '--clade',
        help='Clade/orthogroup name (required when using --xml-file)'
    )
    
    args = parser.parse_args()
    
    # Validation: must provide either xml-dir or xml-file
    if not args.xml_dir and not args.xml_file:
        parser.error("Must provide either --xml-dir or --xml-file")
    
    if args.xml_dir and args.xml_file:
        parser.error("Cannot use both --xml-dir and --xml-file. Choose one.")
    
    # If using single file mode, clade name is required
    if args.xml_file and not args.clade:
        parser.error("--clade is required when using --xml-file")
    
    # Set tree-path default
    if not args.tree_path:
        if args.xml_dir:
            args.tree_path = args.xml_dir
        else:
            args.tree_path = os.path.dirname(args.xml_file)
    
    return args

def parse_species_tree(species_tree_path):
    """Parse species tree and return dictionaries of branch lengths by name and by leaf set."""
    print(f"Reading species tree from: {species_tree_path}")
    with open(species_tree_path, 'r') as in_tree:
        tree = in_tree.read()
    out_tree = Tree(tree, format=1)
    
    # Dictionary by node name (for backwards compatibility)
    dic_branch = {}
    for branch_tree in out_tree.traverse():
        if "spbranch" in branch_tree.name:
            speciesbr = branch_tree.name.split('spbranch')[1]
        else:
            speciesbr = branch_tree.name
        dic_branch[speciesbr] = str(branch_tree.dist)
    
    # Dictionary by leaf set (for matching with XML node names)
    dic_branch_by_leafset = {}
    for node in out_tree.traverse():
        leaf_names = frozenset([leaf.name for leaf in node.get_leaves()])
        if len(leaf_names) > 0:
            dic_branch_by_leafset[leaf_names] = str(node.dist)
    
    print(f"Parsed {len(dic_branch)} species branches by name")
    print(f"Parsed {len(dic_branch_by_leafset)} species branches by leaf set")
    return dic_branch, dic_branch_by_leafset

def find_gene_tree_file(xml_filename, tree_dir):
    """Find the corresponding gene tree file (NHX format) for an XML file."""
    base_name = xml_filename.replace('.xml', '')
    
    # Look for .nhx file with same base name
    nhx_file = os.path.join(tree_dir, f"{base_name}.nhx")
    if os.path.exists(nhx_file):
        return nhx_file
    
    # Try without _reconciliated suffix
    base_name_clean = base_name.replace('_reconciliated', '')
    nhx_file = os.path.join(tree_dir, f"{base_name_clean}.nhx")
    if os.path.exists(nhx_file):
        return nhx_file
    
    # Try .tree or .treefile
    for ext in ['.tree', '.treefile']:
        tree_file = os.path.join(tree_dir, f"{base_name}{ext}")
        if os.path.exists(tree_file):
            return tree_file
        tree_file = os.path.join(tree_dir, f"{base_name_clean}{ext}")
        if os.path.exists(tree_file):
            return tree_file
    
    return None

def parse_nhx_tree_with_species(gene_tree_path):
    """Parse NHX gene tree by direct string parsing to extract branch info and species locations."""
    print(f"    Reading gene tree: {os.path.basename(gene_tree_path)}")
    
    with open(gene_tree_path, 'r') as f:
        tree_str = f.read()
    
    # Use regex to find all branch annotations
    # Pattern: )BRANCH_NAME:LENGTH[&&NHX:S=SPECIES_LOCATION:...]
    pattern = r'\)(_[^:]+_branch(\d+)):[0-9.e-]+\[&&NHX:S=([^:]+)'
    
    branch_info = {}
    matches = re.findall(pattern, tree_str)
    
    for full_name, branch_num, species_loc in matches:
        # Also need to get the branch length
        length_pattern = rf'\){re.escape(full_name)}:([0-9.e-]+)'
        length_match = re.search(length_pattern, tree_str)
        if length_match:
            branch_length = length_match.group(1)
            branch_info[branch_num] = {
                'length': branch_length,
                'species': species_loc
            }
    
    print(f"    Found {len(branch_info)} named gene branches with species locations")
    
    # Also parse with ete3 to get leaf information if needed
    gene_tree = Tree(tree_str, format=1)
    
    return branch_info, gene_tree

def parse_xml_reconciliation(xml_path, species_tree_path):
    """Parse XML to extract species locations for internal nodes based on leaf sets.
    Also parse species tree from XML to get the mapping of node names to leaf sets."""
    # Parse XML
    tree = ET.parse(xml_path)
    root = tree.getroot()
    
    # Define namespace
    ns = {'rec': 'http://www.recg.org'}
    
    # First, parse the species tree in the XML to get node name to leaf set mapping
    sp_tree = root.find('.//rec:spTree/rec:phylogeny/rec:clade', ns)
    if sp_tree is None:
        sp_tree = root.find('.//spTree/phylogeny/clade')
    
    species_node_to_leafset = {}
    
    def parse_species_clade(clade_elem, use_ns=True):
        """Parse species tree clade to get node_name -> leaf_set mapping."""
        if use_ns:
            name_elem = clade_elem.find('rec:name', ns)
            child_clades = clade_elem.findall('rec:clade', ns)
        else:
            name_elem = clade_elem.find('name')
            child_clades = clade_elem.findall('clade')
        
        node_name = name_elem.text.strip() if name_elem is not None and name_elem.text else None
        
        if len(child_clades) == 0:
            # Leaf node
            if node_name:
                return {node_name: frozenset([node_name])}
            return {}
        else:
            # Internal node
            all_leaves = set()
            result = {}
            
            for child in child_clades:
                child_result = parse_species_clade(child, use_ns)
                result.update(child_result)
                for leaf_set in child_result.values():
                    all_leaves.update(leaf_set)
            
            if node_name and len(all_leaves) > 0:
                result[node_name] = frozenset(all_leaves)
            
            return result
    
    if sp_tree is not None:
        use_namespace = root.find('.//rec:spTree', ns) is not None
        species_node_to_leafset = parse_species_clade(sp_tree, use_namespace)
    
    print(f"    Parsed {len(species_node_to_leafset)} species nodes from XML")
    
    # Now parse recGeneTree section
    rec_gene_tree = root.find('.//rec:recGeneTree/rec:phylogeny/rec:clade', ns)
    
    # If not found with namespace, try without
    if rec_gene_tree is None:
        rec_gene_tree = root.find('.//recGeneTree/phylogeny/clade')
    
    if rec_gene_tree is None:
        print("    Warning: Could not find recGeneTree section")
        return {}
    
    # Recursively parse the gene tree to get leaf sets and species locations
    def parse_clade(clade_elem, use_ns=True):
        """Recursively parse clade and return dict {leaf_set: (species_location, species_leafset)}."""
        if use_ns:
            name_elem = clade_elem.find('rec:name', ns)
            events_elem = clade_elem.find('rec:eventsRec', ns)
            child_clades = clade_elem.findall('rec:clade', ns)
        else:
            name_elem = clade_elem.find('name')
            events_elem = clade_elem.find('eventsRec')
            child_clades = clade_elem.findall('clade')
        
        # Get species location from eventsRec
        species_loc = None
        if events_elem is not None:
            for event in events_elem:
                if 'speciesLocation' in event.attrib:
                    species_loc = event.attrib['speciesLocation']
                    break
        
        # Get the species leaf set for this location
        species_leafset = None
        if species_loc and species_loc in species_node_to_leafset:
            species_leafset = species_node_to_leafset[species_loc]
        
        if len(child_clades) == 0:
            # This is a leaf
            if name_elem is not None and name_elem.text:
                leaf_name = name_elem.text.strip()
                # Skip "loss" and "NULL" nodes
                if leaf_name in ['loss', 'NULL', '']:
                    return {}
                return {frozenset([leaf_name]): (species_loc, species_leafset)}
            return {}
        else:
            # This is an internal node
            all_leaves = set()
            result = {}
            
            for child in child_clades:
                child_result = parse_clade(child, use_ns)
                if child_result:  # Only process if not None/empty
                    result.update(child_result)
                    for leaf_set in child_result.keys():
                        all_leaves.update(leaf_set)
            
            # Add this internal node's mapping
            if len(all_leaves) > 0 and species_loc:
                result[frozenset(all_leaves)] = (species_loc, species_leafset)
            
            return result
    
    # Try with namespace first, then without
    use_namespace = root.find('.//rec:recGeneTree', ns) is not None
    return parse_clade(rec_gene_tree, use_namespace)

def process_xml_file(xml_path, tree_path, dic_branch, dic_branch_by_leafset, clade, mapping_file):
    """Process a single XML file and write mappings.
    
    Args:
        xml_path: Path to XML file
        tree_path: Path to gene tree file OR directory containing gene tree files
        dic_branch: Dictionary of species branch lengths by name
        dic_branch_by_leafset: Dictionary of species branch lengths by leaf set
        clade: Clade/orthogroup name
        mapping_file: Output mapping file path
    """
    xml_filename = os.path.basename(xml_path)
    
    # Extract orthogroup from filename
    parts = xml_filename.replace('_reconciliated.xml', '').replace('.xml', '').split('_')
    if len(parts) >= 2:
        sf_xml = parts[1]
    else:
        sf_xml = parts[0]
    
    print(f"  Processing orthogroup: {sf_xml}")
    
    # Determine gene tree file path
    if os.path.isfile(tree_path):
        gene_tree_path = tree_path
    elif os.path.isdir(tree_path):
        gene_tree_path = find_gene_tree_file(xml_filename, tree_path)
        if not gene_tree_path:
            print(f"    Warning: Could not find gene tree file for {xml_filename}")
            print(f"    Searched in: {tree_path}")
            return
    else:
        print(f"    Error: tree_path '{tree_path}' is neither a file nor a directory")
        return
    
    # Parse gene tree to get branch info including species locations from NHX
    branch_info, gene_tree = parse_nhx_tree_with_species(gene_tree_path)
    
    # Parse XML species tree to get species node to leaf set mapping
    tree = ET.parse(xml_path)
    root = tree.getroot()
    ns = {'rec': 'http://www.recg.org'}
    
    sp_tree = root.find('.//rec:spTree/rec:phylogeny/rec:clade', ns)
    if sp_tree is None:
        sp_tree = root.find('.//spTree/phylogeny/clade')
    
    species_node_to_leafset = {}
    
    def parse_species_clade(clade_elem, use_ns=True):
        """Parse species tree clade to get node_name -> leaf_set mapping."""
        if use_ns:
            name_elem = clade_elem.find('rec:name', ns)
            child_clades = clade_elem.findall('rec:clade', ns)
        else:
            name_elem = clade_elem.find('name')
            child_clades = clade_elem.findall('clade')
        
        node_name = name_elem.text.strip() if name_elem is not None and name_elem.text else None
        
        if len(child_clades) == 0:
            # Leaf node
            if node_name:
                return {node_name: frozenset([node_name])}
            return {}
        else:
            # Internal node
            all_leaves = set()
            result = {}
            
            for child in child_clades:
                child_result = parse_species_clade(child, use_ns)
                result.update(child_result)
                for leaf_set in child_result.values():
                    all_leaves.update(leaf_set)
            
            if node_name and len(all_leaves) > 0:
                result[node_name] = frozenset(all_leaves)
            
            return result
    
    if sp_tree is not None:
        use_namespace = root.find('.//rec:spTree', ns) is not None
        species_node_to_leafset = parse_species_clade(sp_tree, use_namespace)
        print(f"    Parsed {len(species_node_to_leafset)} species nodes from XML")
    
    # Now process each gene branch using its NHX species location annotation
    mappings_found = 0
    debug_count = 0
    
    for branch_num, info in branch_info.items():
        species_loc = info['species']
        
        # Debug output for first few branches
        if debug_count < 5:
            print(f"    Branch {branch_num}: species = {species_loc}")
            debug_count += 1
        
        if not species_loc:
            continue
        
        # Skip species_0 entries
        if 'species_0' in species_loc:
            continue
        
        g_branch_dist = info['length']
        
        # Get species leaf set from the species node name
        species_leafset = species_node_to_leafset.get(species_loc)
        
        # Try to find species branch length using the species leaf set
        sp_branch_dist = None
        if species_leafset and species_leafset in dic_branch_by_leafset:
            sp_branch_dist = dic_branch_by_leafset[species_leafset]
        elif species_loc:
            # Try by name (backwards compatibility)
            sp_branch_name = species_loc
            if 'spbranch' in sp_branch_name:
                sp_branch_name = sp_branch_name.split('spbranch')[1]
            if sp_branch_name in dic_branch:
                sp_branch_dist = dic_branch[sp_branch_name]
        
        if sp_branch_dist:
            # Use species_loc as the branch identifier
            sp_branch_label = species_loc
            if 'spbranch' in sp_branch_label:
                sp_branch_label = sp_branch_label.split('spbranch')[1]
            
            # Write to mapping file
            with open(mapping_file, 'a') as mapf:
                towrite = f"{clade},{sf_xml},{branch_num},{g_branch_dist},{sp_branch_label},{sp_branch_dist}\n"
                mapf.write(towrite)
            mappings_found += 1
        else:
            if species_loc:
                print(f"    Warning: Could not find species branch length for '{species_loc}'")
    
    print(f"    Found {mappings_found} gene-to-species branch mappings")

def enrich_with_statistics(mapping_file, godon_stats_path, mapping_stats_file):
    """Enrich mapping file with Godon statistics."""
    print(f"\nEnriching mapping with statistics from: {godon_stats_path}")
    
    # Check if godon stats file has content
    if os.path.getsize(godon_stats_path) == 0:
        print("  Warning: Godon statistics file is empty. Creating mapping stats file without statistics.")
        with open(mapping_stats_file, 'w') as mapstatsf:
            mapstatsf.write("Clade,Subfamily,Gene branch,Gene branch length,Species branch,Species branch length,lnull,lalt,deltal2,pval,qval\n")
            with open(mapping_file, 'r') as mapf:
                next(mapf)  # Skip header
                for line in mapf:
                    mapstatsf.write(line.strip() + ",NA,NA,NA,NA,NA\n")
        return
    
    # Initialize statistics mapping file
    with open(mapping_stats_file, 'w') as mapstatsf:
        mapstatsf.write("Clade,Subfamily,Gene branch,Gene branch length,Species branch,Species branch length,lnull,lalt,deltal2,pval,qval\n")
    
    # Read and match statistics
    matches_found = 0
    with open(mapping_file, 'r') as mapf:
        next(mapf)  # Skip header
        for line_map in mapf:
            fields = line_map.strip().split(',')
            if len(fields) < 6:
                continue
                
            clade = fields[0]
            sf_map = fields[1]
            gbranch_map = fields[2]
            gbranchlength_map = fields[3]
            spbranch_map = fields[4]
            spbranchlength_map = fields[5]
            
            # Find matching statistics
            found = False
            with open(godon_stats_path, 'r') as godonstats:
                for line_godonstats in godonstats:
                    if line_godonstats.startswith('Clade') or line_godonstats.startswith('Subfamily'):
                        continue  # Skip header
                    stats_fields = line_godonstats.strip().split(',')
                    if len(stats_fields) < 7:
                        continue
                    sf_stats = stats_fields[0]
                    gbranch_stats = stats_fields[1]
                    lnull_stats = stats_fields[2]
                    lalt_stats = stats_fields[3]
                    deltal2_stats = stats_fields[4]
                    pval_stats = stats_fields[5]
                    qval_stats = stats_fields[6]
                    
                    if sf_map == sf_stats and gbranch_map == gbranch_stats:
                        with open(mapping_stats_file, 'a') as mapstatsf:
                            mapstatsf.write(f"{clade},{sf_map},{gbranch_map},{gbranchlength_map},{spbranch_map},{spbranchlength_map},{lnull_stats},{lalt_stats},{deltal2_stats},{pval_stats},{qval_stats}\n")
                        matches_found += 1
                        found = True
                        break
            
            # If no match found, write with NA values
            if not found:
                with open(mapping_stats_file, 'a') as mapstatsf:
                    mapstatsf.write(f"{clade},{sf_map},{gbranch_map},{gbranchlength_map},{spbranch_map},{spbranchlength_map},NA,NA,NA,NA,NA\n")
    
    print(f"  Matched {matches_found} entries with statistics")

def main():
    args = parse_arguments()
    
    # Create output directory if it doesn't exist
    os.makedirs(args.output_dir, exist_ok=True)
    
    # Parse species tree
    dic_branch, dic_branch_by_leafset = parse_species_tree(args.species_tree)
    
    # Determine processing mode
    if args.xml_dir:
        # Multi-orthogroup mode
        print(f"\nProcessing multiple orthogroups from: {args.xml_dir}")
        
        # Create combined mapping file
        combined_mapping = os.path.join(args.output_dir, "all_orthogroups.csv")
        print(f"Creating combined mapping file: {combined_mapping}")
        with open(combined_mapping, 'w') as mapf:
            mapf.write("Clade,Subfamily,Gene branch,Gene branch length,Species branch,Species branch length\n")
        
        # Process all XML files
        xml_files = [f for f in os.listdir(args.xml_dir) if f.endswith('.xml')]
        print(f"Found {len(xml_files)} XML files")
        
        for xml_file in xml_files:
            # Extract clade/orthogroup name from filename
            clade = xml_file.split('_')[0]
            xml_path = os.path.join(args.xml_dir, xml_file)
            
            print(f"\nProcessing file: {xml_file}")
            process_xml_file(xml_path, args.tree_path, dic_branch, dic_branch_by_leafset, clade, combined_mapping)
        
        # Enrich with statistics
        combined_mapping_stats = os.path.join(args.output_dir, "all_orthogroups.mapping_table.branch_length.csv")
        enrich_with_statistics(combined_mapping, args.godon_stats, combined_mapping_stats)
        
        print("\nProcessing complete!")
        print(f"Output files created:")
        print(f"  - {combined_mapping}")
        print(f"  - {combined_mapping_stats}")
        
    else:
        # Single orthogroup mode
        clade = args.clade
        
        print(f"\nProcessing single orthogroup: {clade}")
        print(f"XML file: {args.xml_file}")
        
        # Create mapping file for this orthogroup
        mapping = os.path.join(args.output_dir, f"{clade}.csv")
        print(f"Creating mapping file: {mapping}")
        with open(mapping, 'w') as mapf:
            mapf.write("Clade,Subfamily,Gene branch,Gene branch length,Species branch,Species branch length\n")
        
        # Process the single XML file
        process_xml_file(args.xml_file, args.tree_path, dic_branch, dic_branch_by_leafset, clade, mapping)
        
        # Enrich with statistics
        mapping_stats = os.path.join(args.output_dir, f"{clade}.mapping_table.branch_length.csv")
        enrich_with_statistics(mapping, args.godon_stats, mapping_stats)
        
        print("\nProcessing complete!")
        print(f"Output files created:")
        print(f"  - {mapping}")
        print(f"  - {mapping_stats}")

if __name__ == "__main__":
    main()

'''
# Description for script whith '-h'
parser = argparse.ArgumentParser(description = "Different functions needed to deal with Guidance2")
optional_args = parser.add_argument_group(title = "Arguments")

# Define arguments with help message
optional_args.add_argument('-sp', dest = 'species_tree', help = "Species tree")
optional_args.add_argument('-in', dest = 'inpath', help = "Path to input tree")
optional_args.add_argument('-out', dest = 'outpath', help = "Output path")


with open(args.species_tree, 'r') as in_tree:
    tree = in_tree.read()
out_tree = Tree(tree, format=1)
dic_branch = {}
for branch_tree in out_tree.traverse():
    if "spbranch" in branch_tree.name:
        speciesbr = branch_tree.name.split('spbranch')[1]
    else:
        speciesbr = branch_tree.name
    dic_branch[speciesbr] = str(branch_tree.dist)

clade = os.path.basename(args.inpath)
generax_dir = args.outpath + "/"
mapping = generax_dir + clade + ".csv"
godon_stats = clade + ".godonBS.all.fdr.csv"
mapping_stats = generax_dir + clade + ".mapping_table.branch_length.csv"

g_branches = []
branch_list = []

with open(mapping, 'w') as mapf:
    mapf.write("Clade,Subfamily,Gene branch,Gene branch length,Species branch,Species branch length\n")
for file_xml in os.listdir(generax_dir):
    xml = os.fsdecode(file_xml)
    if xml.endswith(".xml"):
        in_rectree = False
        sf_xml = xml.split('_')[1]
        print(sf_xml)
        xml = generax_dir + xml
        with open(xml, 'r') as xmlfile:
            for line_xml in xmlfile:
                if "<recGeneTree>" in line_xml:
                    in_rectree = True
                if in_rectree:
                    if '<name>' in line_xml and '_' in line_xml:
                        sp_branch = next(xmlfile)
                        sp_branch = next(xmlfile)
                        if 'species_0' in sp_branch:
                            continue
                        if 'speciesLocation=' in sp_branch:
                            print(line_xml)
                            g_branch = line_xml.split('<name>')[1]
                            g_branch = g_branch.split('<')[0]
                            
                            generaxtree = args.inpath #generax_dir+rf"generax.{sf_xml}.tree"
                            with open(generaxtree, 'r') as generax_tree:
                                generaxtree = generax_tree.read()
                            gene_tree = Tree(generaxtree, format=1)
                            for gene_branch in gene_tree.traverse():
                                if g_branch == gene_branch.name:
                                    g_branch_dist = str(gene_branch.dist)
                                    
                            g_branch = g_branch.split('_branch')[1]
                            sp_branch = sp_branch.split('"')[1]
                            if 'spbranch' in sp_branch:
                                sp_branch = sp_branch.split('spbranch')[1]
                            
                            with open(mapping, 'a') as mapf:
                                towrite = clade+","+sf_xml+","+g_branch+","+g_branch_dist+","+sp_branch+","+dic_branch[sp_branch]+"\n"
                                mapf.write(towrite)

with open(mapping_stats, 'w') as mapstatsf:
    mapstatsf.write("Clade,Subfamily,Gene branch,Gene branch length,Species branch,Species branch length,lnull,lalt,deltal2,pval,qval\n")

with open(mapping, 'r') as mapf:
    for line_map in mapf:
        clade = line_map.split(',')[0]
        sf_map = line_map.split(',')[1]
        gbranch_map = line_map.split(',')[2]
        gbranchlength_map = line_map.split(',')[3]
        spbranch_map = line_map.split(',')[4]
        spbranchlength_map = line_map.split(',')[5][:-1]
        
        with open(godon_stats, 'r') as godonstats:
            for line_godonstats in godonstats:
                sf_stats = line_godonstats.split(',')[0]
                gbranch_stats = line_godonstats.split(',')[1]
                lnull_stats = line_godonstats.split(',')[2]
                lalt_stats = line_godonstats.split(',')[3]
                deltal2_stats = line_godonstats.split(',')[4]
                pval_stats = line_godonstats.split(',')[5]
                qval_stats = line_godonstats.split(',')[6][:-1]
                
                if sf_map == sf_stats and gbranch_map == gbranch_stats:
                    with open(mapping_stats, 'a') as mapstatsf:
                        mapstatsf.write(clade+","+sf_map+","+gbranch_map+","+gbranchlength_map+","+spbranch_map+","+spbranchlength_map+","+lnull_stats+","+lalt_stats+","+deltal2_stats+","+pval_stats+","+qval_stats+"\n")
                        






import os
import sys
from ete3 import Tree

with open("/mnt/c/Users/user/OneDrive/Bureau/Thesis/workspace/GAGA/GAGAsp.tree", 'r') as in_tree:
    tree = in_tree.read()
out_tree = Tree(tree, format=1)
dic_branch = {}
for branch_tree in out_tree.traverse():
    if "spbranch" in branch_tree.name:
        speciesbr = branch_tree.name.split('spbranch')[1]
    else:
        speciesbr = branch_tree.name
    dic_branch[speciesbr] = str(branch_tree.dist)

clade = os.path.basename(os.getcwd())
generax_dir = os.getcwd() + "/generax_" + clade + "/"
mapping = generax_dir + clade + ".csv"
godon_stats = clade + ".godonBS.all.fdr.csv"
mapping_stats = generax_dir + clade + ".mapping_table.branch_length.csv"

g_branches = []
branch_list = []

with open(mapping, 'w') as mapf:
    mapf.write("Clade,Subfamily,Gene branch,Gene branch length,Species branch,Species branch length\n")
for file_xml in os.listdir(generax_dir):
    xml = os.fsdecode(file_xml)
    if xml.endswith(".xml"):
        in_rectree = False
        sf_xml = xml.split('_')[1]
        print(sf_xml)
        xml = generax_dir + xml
        with open(xml, 'r') as xmlfile:
            for line_xml in xmlfile:
                if "<recGeneTree>" in line_xml:
                    in_rectree = True
                if in_rectree:
                    if '<name>' in line_xml and '_' in line_xml:
                        sp_branch = next(xmlfile)
                        sp_branch = next(xmlfile)
                        if 'species_0' in sp_branch:
                            continue
                        if 'speciesLocation=' in sp_branch:
                            print(line_xml)
                            g_branch = line_xml.split('<name>')[1]
                            g_branch = g_branch.split('<')[0]
                            
                            generaxtree = generax_dir+rf"generax.{sf_xml}.tree"
                            with open(generaxtree, 'r') as generax_tree:
                                generaxtree = generax_tree.read()
                            gene_tree = Tree(generaxtree, format=1)
                            for gene_branch in gene_tree.traverse():
                                if g_branch == gene_branch.name:
                                    g_branch_dist = str(gene_branch.dist)
                                    
                            g_branch = g_branch.split('_branch')[1]
                            sp_branch = sp_branch.split('"')[1]
                            if 'spbranch' in sp_branch:
                                sp_branch = sp_branch.split('spbranch')[1]
                            
                            with open(mapping, 'a') as mapf:
                                towrite = clade+","+sf_xml+","+g_branch+","+g_branch_dist+","+sp_branch+","+dic_branch[sp_branch]+"\n"
                                mapf.write(towrite)

with open(mapping_stats, 'w') as mapstatsf:
    mapstatsf.write("Clade,Subfamily,Gene branch,Gene branch length,Species branch,Species branch length,lnull,lalt,deltal2,pval,qval\n")

with open(mapping, 'r') as mapf:
    for line_map in mapf:
        clade = line_map.split(',')[0]
        sf_map = line_map.split(',')[1]
        gbranch_map = line_map.split(',')[2]
        gbranchlength_map = line_map.split(',')[3]
        spbranch_map = line_map.split(',')[4]
        spbranchlength_map = line_map.split(',')[5][:-1]
        
        with open(godon_stats, 'r') as godonstats:
            for line_godonstats in godonstats:
                sf_stats = line_godonstats.split(',')[0]
                gbranch_stats = line_godonstats.split(',')[1]
                lnull_stats = line_godonstats.split(',')[2]
                lalt_stats = line_godonstats.split(',')[3]
                deltal2_stats = line_godonstats.split(',')[4]
                pval_stats = line_godonstats.split(',')[5]
                qval_stats = line_godonstats.split(',')[6][:-1]
                
                if sf_map == sf_stats and gbranch_map == gbranch_stats:
                    with open(mapping_stats, 'a') as mapstatsf:
                        mapstatsf.write(clade+","+sf_map+","+gbranch_map+","+gbranchlength_map+","+spbranch_map+","+spbranchlength_map+","+lnull_stats+","+lalt_stats+","+deltal2_stats+","+pval_stats+","+qval_stats+"\n")
                        

'''