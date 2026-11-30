import re
import pandas as pd
from ete3 import Tree
import argparse

def assign_node_names(tree):
    unnamed_count = 1
    for node in tree.traverse():
        if not node.name:
            if hasattr(node, "Node") and node.Node:  # Handle Nexus &Node= style
                node.name = node.Node
            else:
                node.name = f"internal_{unnamed_count}"
                unnamed_count += 1

def extract_node_name(tip_name):
    m = re.search(r'\[&Node=(\d+)\]', tip_name)
    if m:
        node_num = m.group(1)
        base_name = re.sub(r'\[&Node=\d+\]', '', tip_name)
        return f"{base_name}<{node_num}>"
    else:
        return tip_name

def parse_newick(newick):
    print("Extracted Newick (first 200 chars):", newick[:200])  # Debug print
    #newick = re.sub(r'\[\&[^\]]+\]', '', newick)
    newick = re.sub('\]', '>',re.sub('\[\&Node=', '<', newick))
    print("Cleaned Newick (first 200 chars):", newick[:200])  # Debug print
    tree = Tree(newick, format=1, quoted_node_names=True)
    assign_node_names(tree)
    return tree

def parse_tree(treefile):
    with open(treefile) as f:
       for line in f:
         line = line.strip()
         if line.upper().startswith("TREE "):
             newick = line.split("=", 1)[1].strip()
             if newick.startswith("[&R]"):
                 newick = newick[len("[&R]"):].strip()
             return newick
    raise ValueError("No valid TREE line found in Nexus file.")


def read_expansion_contraction_table(filename):
    df = pd.read_csv(filename, sep='\t', comment='\\', dtype=str)
    data = {}
    for idx, row in df.iterrows():
        node = row['#Taxon_ID']
        inc = int(row['Increase'])
        dec = int(row['Decrease'])
        data[node] = {'Increase': inc, 'Decrease': dec}
    return data

def read_contingency_table(filename):
    df = pd.read_csv(filename, sep='\t', index_col=1)
    df = df.drop(columns=[df.columns[0]])  # drop 'NULL'
    df = df.apply(pd.to_numeric, errors='coerce').fillna(0).astype(int)
    df = (df > 0).astype(int)
    return df

def fitch_bottom_up(tree, leaf_states):
    possible_states = {}
    for node in tree.traverse("postorder"):
        if node.is_leaf():
            state = set([leaf_states[node.name]])
        else:
            left, right = node.get_children()
            state = possible_states[left.name] & possible_states[right.name]
            if not state:
                state = possible_states[left.name] | possible_states[right.name]
        possible_states[node.name] = state
    return possible_states

def fitch_top_down(tree, possible_states):
    resolved = {}
    root = tree.get_tree_root()
    root_state = possible_states[root.name]
    # Assign root a resolved state — pick 1 if possible, else 0
    resolved[root.name] = 1 if 1 in root_state else 0
    for node in root.traverse("preorder"):
        if node.is_root():
            continue
        parent_state = resolved[node.up.name]
        node_poss_states = possible_states[node.name]
        # If parent's state in node's possible states, assign parent's state
        if parent_state in node_poss_states:
            resolved[node.name] = parent_state
        else:
            # Otherwise assign arbitrary possible state (e.g., min)
            resolved[node.name] = min(node_poss_states)
    return resolved

def infer_gains_losses(tree, ancestral_states):
    node_events = {node.name: {'Gain': 0, 'Loss': 0} for node in tree.traverse()}
    node_family_events = {node.name: {} for node in tree.traverse()}
    for node in tree.traverse("preorder"):
        if node.is_root():
            for fam, state in ancestral_states[node.name].items():
                node_family_events[node.name][fam] = 0
            continue
        parent = node.up
        for fam in ancestral_states[node.name]:
            parent_state = ancestral_states[parent.name][fam]
            node_state = ancestral_states[node.name][fam]
            if parent_state == 0 and node_state == 1:
                node_events[node.name]['Gain'] += 1
                node_family_events[node.name][fam] = 1
            elif parent_state == 1 and node_state == 0:
                node_events[node.name]['Loss'] += 1
                node_family_events[node.name][fam] = -1
            else:
                node_family_events[node.name][fam] = 0
    return node_events, node_family_events

def main(tree_file, exp_contr_file, contingency_file, out_summary, out_events):
    print("Reading tree...")
    newick_tree = parse_tree(tree_file)
    tree = parse_newick(newick_tree)

    print("Reading expansion/contraction table...")
    exp_contr = read_expansion_contraction_table(exp_contr_file)

    print("Reading contingency table...")
    cont = read_contingency_table(contingency_file)

    leaves = [leaf.name for leaf in tree]
    tab_leaf = []
    for leaf in leaves:
      tab_leaf.append(re.sub('<.*>','',leaf))

    leaves_tab = pd.DataFrame({'leaves_in_table': tab_leaf,'leaves_in_tree': leaves})

    rename_dict = dict(zip(leaves_tab['leaves_in_table'], leaves_tab['leaves_in_tree']))
    cont.rename(columns=rename_dict, inplace=True)
 
    missing_leaves = [l for l in leaves if l not in cont.columns]
    if missing_leaves:
        print("Warning: Leaves missing in contingency table columns:", missing_leaves)

    print("Inferring ancestral states per family...")
    ancestral_states = {node.name: {} for node in tree.traverse()}

    for fam in cont.index:
        leaf_states = cont.loc[fam].to_dict()
        possible_states = fitch_bottom_up(tree, leaf_states)
        missing_states = [node.name for node in tree.traverse() if node.name not in possible_states]
        if missing_states:
            print("⚠️ Nodes missing from possible_states:", missing_states)
        resolved_states = fitch_top_down(tree, possible_states)
        for node_name, state in resolved_states.items():
            ancestral_states[node_name][fam] = state

    print("Inferring gains and losses on tree...")
    node_events, node_family_events = infer_gains_losses(tree, ancestral_states)

    print("Writing output summary file...")
    with open(out_summary, 'w') as f:
        f.write("#Taxon_ID\tIncrease\tDecrease\tGain\tLoss\n")
        for node in tree.traverse():
            node_name = node.name
            inc = exp_contr.get(node_name, {}).get('Increase', 0)
            dec = exp_contr.get(node_name, {}).get('Decrease', 0)
            gain = node_events[node_name]['Gain']
            loss = node_events[node_name]['Loss']
            f.write(f"{node_name}\t{inc}\t{dec}\t{gain}\t{loss}\n")

    print("Writing family gain/loss matrix file...")
    fams = cont.index.tolist()
    nodes = [node.name for node in tree.traverse()]
    df_events = pd.DataFrame(index=fams, columns=nodes, data=0)
    for node in nodes:
        for fam in fams:
            df_events.at[fam, node] = node_family_events[node].get(fam, 0)
    df_events.index.name = "FamilyID"
    df_events.to_csv(out_events, sep='\t')

    print("All done.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Infer gains and losses of families on a tree with MCA parsimony.")
    parser.add_argument("tree_file", help="Input tree file (Nexus-like format)")
    parser.add_argument("exp_contr_file", help="Expansion/Contraction table file (tab-separated)")
    parser.add_argument("contingency_file", help="Contingency presence/absence table (tab-separated)")
    parser.add_argument("out_summary", help="Output summary file per node")
    parser.add_argument("out_events", help="Output gain/loss events matrix file")

    args = parser.parse_args()
    main(args.tree_file, args.exp_contr_file, args.contingency_file, args.out_summary, args.out_events)



'''
import pandas as pd
from ete3 import Tree
import re
import argparse

def extract_newick_from_nexus(nexus_file):
    with open(nexus_file) as f:
        for line in f:
            line = line.strip()
            if line.upper().startswith("TREE "):
                newick = line.split("=", 1)[1].strip()
                if newick.startswith("[&R]"):
                    newick = newick[len("[&R]"):].strip()
                return newick
    raise ValueError("No valid TREE line found in Nexus file.")

def parse_node_ids(tree):
    node_map = {}
    for node in tree.traverse():
        m = re.search(r'\[&Node=(\d+)\]', node.name)
        if m:
            node.add_feature("node_id", m.group(1))
            node_map[m.group(1)] = node
    return node_map

def load_family_table(path):
    df = pd.read_csv(path, sep="\t", index_col=1)
    df = df.drop(columns=[df.columns[0]])  # drop 'NULL'
    df = df.apply(pd.to_numeric, errors='coerce').fillna(0).astype(int)
    return df

def compute_gain_loss(tree, family_df):
    presence = family_df > 0
    family_gain_loss = {}

    for node in tree.traverse("postorder"):
        if node.is_leaf():
            # Store the single-column presence for leaf
            node.add_feature("families", presence[[node.name]])
        else:
            children = node.get_children()
            if not hasattr(children[0], "families") or not hasattr(children[1], "families"):
                continue

            c1 = children[0].families
            c2 = children[1].families
            node_families = c1 | c2
            node.add_feature("families", node_families)

            gained = (~c1 & ~c2) & node_families
            lost = (c1 & c2) & ~node_families

            node.add_feature("gained", gained)
            node.add_feature("lost", lost)

            if hasattr(node, "node_id"):
                family_gain_loss[node.node_id] = {
                    "gained_count": int(gained.sum().sum()),
                    "lost_count": int(lost.sum().sum()),
                    "gained_matrix": gained.astype(int),
                    "lost_matrix": lost.astype(int)
                }

    return family_gain_loss

def update_summary_table(summary_path, family_gain_loss, output_path):
    df = pd.read_csv(summary_path, sep="\t")
    df["Gained_families"] = df["Node"].map(lambda x: family_gain_loss.get(str(x), {}).get("gained_count", 0))
    df["Lost_families"] = df["Node"].map(lambda x: family_gain_loss.get(str(x), {}).get("lost_count", 0))
    df.to_csv(output_path, sep="\t", index=False)

def write_family_gain_loss_matrix(family_df, tree, output_path):
    presence = family_df > 0
    matrix = pd.DataFrame(index=family_df.index)

    for node in tree.traverse():
        if not hasattr(node, "node_id") or not hasattr(node, "families"):
            continue

        children = node.get_children()
        if not (hasattr(children[0], "families") and hasattr(children[1], "families")):
            continue

        c1_f = children[0].families
        c2_f = children[1].families
        n_f = node.families

        gained = (~c1_f & ~c2_f) & n_f
        lost = (c1_f & c2_f) & ~n_f

        # Collapse boolean DataFrame to Series of "+", "-", "0"
        status = gained.astype(int) - lost.astype(int)
        status = status.applymap(lambda x: "+" if x == 1 else ("-" if x == -1 else "0"))
        matrix[node.node_id] = status.iloc[:, 0]

    matrix.to_csv(output_path, sep="\t")

def main():
    parser = argparse.ArgumentParser(description="Compute family gains and losses per internal node.")
    parser.add_argument("--tree", required=True, help="Input Nexus tree file")
    parser.add_argument("--families", required=True, help="Input family table (tsv)")
    parser.add_argument("--summary", required=True, help="Summary table with Node\tExpanded\tContracted")
    parser.add_argument("--out_summary", required=True, help="Output updated summary TSV")
    parser.add_argument("--out_matrix", required=True, help="Output family gain/loss matrix TSV")
    args = parser.parse_args()

    newick = extract_newick_from_nexus(args.tree)
    tree = Tree(newick, format=1)
    parse_node_ids(tree)

    family_df = load_family_table(args.families)
    family_gain_loss = compute_gain_loss(tree, family_df)

    update_summary_table(args.summary, family_gain_loss, args.out_summary)
    write_family_gain_loss_matrix(family_df, tree, args.out_matrix)

if __name__ == "__main__":
    main()
'''

'''
import argparse
import pandas as pd
from ete3 import Tree
from collections import defaultdict

def extract_newick_from_nexus(nexus_file):
    with open(nexus_file) as f:
        for line in f:
            if line.strip().startswith("TREE "):
                newick = line.split("=", 1)[1].strip()
                return newick
    raise ValueError("No TREE found in the Nexus file.")

def extract_annotated_newick_from_nexus(nexus_path):
    with open(nexus_path) as f:
        for line in f:
            line = line.strip()
            if line.upper().startswith("TREE "):
                newick = line.split("=", 1)[1].strip()
                # Remove [&R] or other global annotations at start
                if newick.startswith("[&R]"):
                    newick = newick[len("[&R]"):].strip()
                return newick
    raise ValueError("No valid TREE line found in Nexus file.")

def load_family_table(path):
    df = pd.read_csv(path, sep="\t", index_col=1)  # Use family/Orthogroup column as index
    df = df.drop(columns=[df.columns[0]])  # Drop 'NULL' column
    df = df.apply(pd.to_numeric, errors='coerce')  # Force numeric, NaNs for non-numeric
    df = df.fillna(0).astype(int)  # Replace NaNs with 0
    return df > 0

def name_internal_nodes(tree):
    counter = 0
    for node in tree.traverse():
      if not node.is_leaf():
        print("Node:", node.name)
    for node in tree.traverse():
        if node.is_leaf():
            continue
        if hasattr(node, "Node"):
            node.name = str(node.Node)
        elif not node.name:
            node.name = f"internal_{counter}"
            counter += 1

def infer_dollo_gains_and_losses(tree, presence_table):
    gains = defaultdict(set)
    losses = defaultdict(set)

    species_in_tree = set(tree.get_leaf_names())
    presence_table = presence_table.loc[:, presence_table.columns.intersection(species_in_tree)]

    for family in presence_table.index:
        present_species = presence_table.columns[presence_table.loc[family]].tolist()
        if not present_species:
            continue
        try:
            mrca = tree.get_common_ancestor(present_species)
        except:
            continue

        gains[mrca.name].add(family)

        for leaf in mrca.iter_leaves():
            if not presence_table.at[family, leaf.name]:
                parent = leaf.up
                if parent:
                    losses[parent.name].add(family)

    gain_counts = {node: len(fams) for node, fams in gains.items()}
    loss_counts = {node: len(fams) for node, fams in losses.items()}
    return gain_counts, loss_counts

def export_family_gain_loss_table(tree, presence_table, output_path):
    species = sorted(tree.get_leaf_names())
    result = pd.DataFrame(index=presence_table.index, columns=species, data=0)

    for family in presence_table.index:
        present_species = presence_table.columns[presence_table.loc[family]].tolist()
        if not present_species:
            continue

        try:
            mrca = tree.get_common_ancestor(present_species)
        except:
            continue

        # Mark gain (1) for species where the family is present under MRCA
        for leaf in mrca.iter_leaves():
            if presence_table.at[family, leaf.name]:
                result.at[family, leaf.name] = 1

        # Mark loss (-1) for species under MRCA that lack the family
        for leaf in mrca.iter_leaves():
            if not presence_table.at[family, leaf.name]:
                result.at[family, leaf.name] = -1

    result.index.name = "Orthogroup"
    result.to_csv(output_path, sep="\t")
    print(f"✅ Family gain/loss matrix saved to: {output_path}")

def main():
    parser = argparse.ArgumentParser(description="Add Dollo family gains/losses to node summary.")
    parser.add_argument("--tree", required=True, help="Nexus tree with named nodes")
    parser.add_argument("--families", required=True, help="Gene family table (TSV)")
    parser.add_argument("--summary", required=True, help="Node summary table (TSV)")
    parser.add_argument("--output", required=True, help="Output TSV with gains/losses")
    args = parser.parse_args()

    # Load and prep
    newick_str = extract_annotated_newick_from_nexus(args.tree)
    tree = Tree(newick_str, format=1)
    name_internal_nodes(tree)

    family_table = load_family_table(args.families)
    gain_counts, loss_counts = infer_dollo_gains_and_losses(tree, family_table)
    export_family_gain_loss_table(tree, family_table, "family_gain_loss_matrix.tsv")

    summary = pd.read_csv(args.summary, sep="\t")
    summary["families_gained"] = summary["node"].map(gain_counts).fillna(0).astype(int)
    summary["families_lost"] = summary["node"].map(loss_counts).fillna(0).astype(int)
    summary.to_csv(args.output, sep="\t", index=False)
    print(f"✅ Saved output to: {args.output}")

if __name__ == "__main__":
    main()
'''

'''
from ete3 import Tree
import pandas as pd
import argparse
from collections import defaultdict

def load_family_table(file_path):
    df = pd.read_csv(file_path, sep="\t", index_col=0)
    df = df > 0  # Convert to boolean presence/absence
    return df

def name_internal_nodes(tree):
    """Assign unique names to internal nodes that have no name."""
    idx = 0
    for node in tree.traverse():
        if not node.is_leaf() and (not node.name or node.name.strip() == ""):
            node.name = f"Node{idx}"
            idx += 1
            
def annotate_dollo_gains_and_losses(tree, family_table):
    gains_per_node = defaultdict(set)
    losses_per_node = defaultdict(set)

    species_set = set(tree.get_leaf_names())
    family_table = family_table.loc[:, family_table.columns.intersection(species_set)]

    for family in family_table.index:
        present_species = family_table.columns[family_table.loc[family]].tolist()
        if not present_species:
            continue

        # Get MRCA: point of gain
        mrca = tree.get_common_ancestor(present_species)
        gains_per_node[mrca].add(family)

        # Traverse descendants under MRCA and mark species where the family is absent = lost
        for leaf in mrca.iter_leaves():
            if not family_table.at[family, leaf.name]:
                # Assign loss to branch leading to this leaf
                losses_per_node[leaf.up].add(family)

    # Annotate all nodes
    for node in tree.traverse():
        gained = gains_per_node.get(node, set())
        lost = losses_per_node.get(node, set())
        node.add_feature("Family_gained", len(gained))
        node.add_feature("Family_lost", len(lost))
        node.name += f"[&Family_gained={len(gained)},Family_lost={len(lost)}]"

def write_nexus(tree, output_path):
    tree.write(format=9, outfile=output_path)

def main():
    parser = argparse.ArgumentParser(description="Dollo parsimony: Annotate gene family gains and losses on a Nexus tree.")
    parser.add_argument("-t", "--tree", required=True, help="Input Nexus tree")
    parser.add_argument("-f", "--family_table", required=True, help="Gene family presence table (TSV)")
    parser.add_argument("-o", "--output", required=True, help="Output annotated tree (Nexus)")
    args = parser.parse_args()

    tree = Tree(args.tree, format=1)
    # Name unnamed internal nodes so annotations appear
    name_internal_nodes(tree)
    family_table = load_family_table(args.family_table)

    annotate_dollo_gains_and_losses(tree, family_table)
    write_nexus(tree, args.output)

    print(f"Annotated tree with Dollo gains and losses written to: {args.output}")

if __name__ == "__main__":
    main()
'''