"""
Prepares and writes all output files for the OGD pipeline.

This module handles the final annotations on the tree, the generation of
OG tables, sequence-to-OG mappings, and the final annotated Newick tree.
"""

import argparse
import csv
import json
import logging
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, Set

from ete4 import PhyloTree

import ogd.utils as utils

# Properties written to <tree>.tree_annot.nw by default. --full_annotations writes
# every property. The per-node metrics left out here go to <tree>.nodes_info.tsv.
FINAL_TREE_PROPS = {
    # internal node names (leaf names, distances and supports are always written)
    'name',
    # taxonomy. Internal nodes: LCA after excluding outliers (lca_node/lca_node_name,
    # also in taxid/sci_name) and before (old_lca_node/old_lca_name). named_lineage and
    # best_tax_name: scientific names for the viewer.
    'taxid', 'sci_name', 'named_lineage', 'lca_node', 'lca_node_name',
    'old_lca_node', 'old_lca_name', 'best_tax', 'best_tax_name',
    # outliers
    'sp_out', 'sp_out_kept', 'leaves_out', 'len_leaves_out', 'taxo_outlier', 'long_branch_outlier',
    # event, scores and counts
    'evoltype_2', 'so_score', 'dup_score', 'inparalogs_rate', 'species_losses',
    'species_losses_percentage', 'total_leaves', 'len_leaves_in', 'len_sp_in',
    # duplications and OGs
    'dup_lineage', 'dup_node_name', 'lca_dup', 'so_score_dup', 'node_create_og',
    'monophyletic_og', 'og_name', 'pOG', 'paraphyletic_og',
    # root summary
    'is_root', 'parameters', 'general_result', 'OGD_annot',
    # optional steps: recovery and eggNOG-mapper
    'recover_in', 'recover_seqs', 'seq_out_og',
    'basal_og', 'dom_arq', 'kegg_ko', 'kegg_path', 'pref_name',
}

# Columns of <tree>.nodes_info.tsv (one row per internal node, preorder).
NODES_INFO_COLUMNS = [
    'node', 'parent', 'evoltype_2', 'lca_node', 'lca_node_name', 'old_lca_node', 'old_lca_name',
    'best_tax_taxid', 'best_tax_name', 'best_tax_fraction',
    'total_leaves', 'len_leaves_in', 'len_leaves_out', 'len_sp_in',
    'so_score', 'dup_score', 'score1', 'score2', 'inparalogs_rate',
    'species_losses', 'species_losses_percentage', 'lost_from_uppernode',
    'ch1_name', 'ch2_name', 'sp_out', 'sp_out_kept', 'overlaped_species',
]

# --- Main Orchestrator for Outputs ---

def finalize_and_write_outputs(
    tree: PhyloTree,
    ogs_info: Dict,
    total_seqs: Set[str],
    seqs_in_ogs: Set[str],
    recovered_seqs: Set[str],
    clean_tree_name: str,
    output_path: Path,
    args: argparse.Namespace,
    tax_db=None
):
    """
    Orchestrates all finalization and output writing steps.

    Args:
        tree: The final, processed PhyloTree object.
        ogs_info: Dictionary containing information about each OG.
        total_seqs: Set of all sequence names in the original tree.
        seqs_in_ogs: Set of sequence names assigned to an OG.
        recovered_seqs: Set of sequence names recovered by the recovery step.
        clean_tree_name: The base name for output files.
        output_path: The directory (Path object) to write results to.
        args: The command-line arguments namespace.
        tax_db: Taxonomy database, used to write scientific names (lineage, best_tax).
    """


    # 1. Add final summary annotations to the tree root
    _finalize_tree_annotations(tree, ogs_info, total_seqs, seqs_in_ogs, recovered_seqs, args)

    # 2. Flag all sequences that were not assigned to any OG
    _flag_unassigned_sequences(tree, seqs_in_ogs, total_seqs)

    # 3. Write OG information and sequence mappings to tables
    write_ogs_info(ogs_info, clean_tree_name, output_path)
    seq2ogs = get_seq2og(ogs_info)
    write_seq2ogs(seq2ogs, output_path, clean_tree_name)

    # 4. Per-node metrics table (keeps the metrics left out of the tree)
    names = _taxid_names(tree, tax_db)
    write_nodes_info(tree, names, clean_tree_name, output_path)

    # 5. Readable annotations for the viewer: lineage and best_tax with scientific names
    _add_display_annotations(tree, names)

    # 6. Sanitize and write the final annotated tree (only the final properties,
    #    unless --full_annotations)
    sanitized_tree, all_props = utils.sanitize_tree_properties(tree)
    if not getattr(args, 'full_annotations', False):
        all_props = all_props & FINAL_TREE_PROPS
    utils.write_annotated_tree(sanitized_tree, output_path, clean_tree_name, all_props)


# --- Helper Functions (Final Annotations) ---

def _finalize_tree_annotations(
    tree: PhyloTree, ogs_info: dict, total_seqs: set,
    seqs_in_ogs: set, recovered_seqs: set, args: argparse.Namespace
):
    
    
    """Adds summary information as properties to the tree's root node."""
    params = [f"lineage_thr@{args.lineage_thr}", f"best_tax_thr@{args.best_tax_thr}",
              f"sp_loss_perc@{args.sp_loss_perc}", f"inherit_out@{args.no_inherit_outliers}",
              f"sp_ovlap_all@{args.so_all}"]
    if args.so_bact is not None: params.append(f"sp_ovlap_bact@{args.so_bact}")
    if args.so_euk is not None: params.append(f"sp_ovlap_euk@{args.so_euk}")
    if args.so_arq is not None: params.append(f"sp_ovlap_arq@{args.so_arq}")
    if getattr(args, 'outlier_min_node_sp', 0):
        params.append(f"outlier_min_node_sp@{args.outlier_min_node_sp}")
    tree.add_prop('parameters', '|'.join(params))

    seqs_out_ogs = total_seqs - seqs_in_ogs
    results = [f"Tree_name@{args.tree.name}", f"Total_seqs@{len(total_seqs)}",
               f"Total_species@{len(tree.get_species())}", f"Seqs_in_OGs@{len(seqs_in_ogs)}",
               f"Recovered_seqs@{len(recovered_seqs)}", f"Seqs_out_OGs@{len(seqs_out_ogs)}",
               f"Num_OGs@{len(ogs_info)}"]

    tree.add_prop('general_result', '|'.join(results))
    tree.add_prop("OGD_annot", True)

def _flag_unassigned_sequences(tree: PhyloTree, seqs_in_ogs: set, total_seqs: set):
    """Flags leaf nodes that were not assigned to any OG."""
    unassigned_seqs = total_seqs - seqs_in_ogs
    for leaf in tree:
        if leaf.name in unassigned_seqs:
            leaf.add_prop('seq_out_og', "true")
    logging.info(f"Flagged {len(unassigned_seqs)} sequences as not belonging to any OG.")


def _split_best_tax(value) -> tuple:
    """Splits the internal best_tax value '<taxid>_<fraction>' into (taxid, fraction)."""
    if not value or '_' not in str(value):
        return str(value or ''), ''
    taxid, frac = str(value).rsplit('_', 1)
    return taxid, frac


def _taxid_names(tree: PhyloTree, tax_db) -> Dict[str, str]:
    """Scientific names of every taxid used in lineages and best_tax, in one query.

    With GTDB (or without a taxonomy) the identifiers are already names.
    """
    taxids = set()
    for node in tree.traverse():
        taxids.update(str(t) for t in (node.props.get('lineage') or []))
        taxids.add(_split_best_tax(node.props.get('best_tax'))[0])
    if tax_db is None or utils.is_gtdb(tax_db):
        return {t: t for t in taxids}
    numeric = [int(t) for t in taxids if t.isdigit()]
    try:
        translator = tax_db.get_taxid_translator(numeric)
    except Exception as e:
        logging.warning(f"Could not translate taxids to scientific names: {e}")
        translator = {}
    return {t: translator.get(int(t), t) if t.isdigit() else t for t in taxids}


def _clean_name(name: str) -> str:
    """Newick-safe name for list properties (also removes list/field separators)."""
    return re.sub(r"[|,;()]", "", utils.sanitize_string_for_newick(str(name)))


def _add_display_annotations(tree: PhyloTree, names: Dict[str, str]):
    """Adds two properties for the viewer: 'named_lineage' (lineage with scientific
    names, leaves only) and 'best_tax_name' ('<scientific name>_<fraction with 2 decimals>').
    'best_tax' ('<taxid>_<fraction>') is kept unchanged; the lineage taxids stay in
    'lineage' (written only with --full_annotations)."""
    for node in tree.traverse():
        lineage = node.props.get('lineage')
        named = node.props.get('named_lineage')  # already present with GTDB
        if not node.is_leaf:
            # Leaves only: in internal nodes it would take most of the file (the
            # LCA name is in sci_name / lca_node_name).
            node.del_prop('named_lineage')
        elif named:
            node.add_prop('named_lineage', [_clean_name(t) for t in named])
        elif lineage:
            node.add_prop('named_lineage', [_clean_name(names.get(str(t), t)) for t in lineage])
        best_tax = node.props.get('best_tax')
        if best_tax and best_tax != 'NO LEAVES':
            taxid, frac = _split_best_tax(best_tax)
            try:
                frac = f"{float(frac):.2f}"
            except ValueError:
                pass
            node.add_prop('best_tax_name', f"{_clean_name(names.get(taxid, taxid))}_{frac}")


def _format_cell(value) -> str:
    """Formats a property value for a TSV cell (lists and sets as sorted, comma-joined)."""
    if value is None:
        return ''
    if isinstance(value, (list, tuple, set)):
        items = sorted(map(str, value)) if isinstance(value, set) else map(str, value)
        return ','.join(items)
    return str(value)


def write_nodes_info(tree: PhyloTree, names: Dict[str, str], clean_tree_name: str, output_path: Path):
    """Writes one row per internal node with its metrics to <tree>.nodes_info.tsv."""
    path = output_path / f"{clean_tree_name}.nodes_info.tsv"
    with open(path, 'w', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t', lineterminator='\n')
        writer.writerow(NODES_INFO_COLUMNS)
        for node in tree.traverse('preorder'):
            if node.is_leaf:
                continue
            taxid, frac = _split_best_tax(node.props.get('best_tax'))
            row = {
                'node': node.name,
                'parent': node.up.name if node.up else '',
                'best_tax_taxid': taxid,
                'best_tax_name': names.get(taxid, taxid),
                'best_tax_fraction': frac,
            }
            values = [row[c] if c in row else _format_cell(node.props.get(c)) for c in NODES_INFO_COLUMNS]
            writer.writerow(values)
    logging.info(f"Per-node metrics written to: {path}")


# --- Worker Functions (File Writing) ---

def get_seq2og(ogs_info: Dict) -> Dict[str, Set[str]]:
    """
    Generates a dictionary mapping each sequence to a set of OG names.
    """
    seq2ogs = defaultdict(set)
    for og, info in ogs_info.items():
        og_tag = f"{og}@{info['TaxoLevel']}"
        
        for s in info['Mems']:
            seq2ogs[s].add(og_tag)
        
        for s in info['RecoverySeqs']:
            if s and s != '-': # Check for empty or placeholder strings
                seq2ogs[s].add(og_tag)

    return seq2ogs


def write_seq2ogs(seq2ogs: Dict[str, Set[str]], output_path: Path, clean_tree_name: str):
    """
    Writes the sequence-to-OG mapping to both .tsv and .jsonl files.
    """
    tsv_path = output_path / f"{clean_tree_name}.seq2ogs.tsv"
    jsonl_path = output_path / f"{clean_tree_name}.seq2ogs.jsonl"

    try:
        # Open both files at once for efficient, single-pass writing
        with open(tsv_path, 'w') as tsv_file, open(jsonl_path, 'w') as json_file:
            # Add a header to the TSV file for clarity
            tsv_file.write("Sequence\tOGs_at_TaxaLevel\n")
            
            for seq, ogs in sorted(seq2ogs.items()): # Sort rows for reproducible output
                ogs_list = sorted(list(ogs)) # Sort for consistent output
                
                # Write TSV line
                tsv_file.write(f"{seq}\t{','.join(ogs_list)}\n")
                
                # Write JSONL line
                json_line = json.dumps({seq: ogs_list})
                json_file.write(json_line + "\n")
                
    except IOError as e:
        logging.error(f"Error writing seq2ogs files: {e}")


def write_ogs_info(ogs_info: Dict, clean_tree_name: str, output_path: Path):
    """
    Writes the main OG information table to a .tsv file.
    """
    
    def _join_helper(data):
        """Safely joins list/set elements (sorted, for reproducible output) or returns '-'."""
        if isinstance(data, (list, set)) and data:
            # Ensure all elements are strings before joining
            return ','.join(sorted(map(str, data)))
        if isinstance(data, str) and data == '-':
            return '-'
        return '-' # Default for empty lists/sets

    tsv_path = output_path / f"{clean_tree_name}.ogs_info.tsv"

    try:
        with open(tsv_path, "w", newline='') as myfile:
            w = csv.writer(myfile, delimiter='\t')
            # Write the header
            w.writerow((
                '#OG_name', 'Lca_Dup', 'TaxoLevel', 'SciName_TaxoLevel', 'AssocNode', 
                'NumSP', 'OG_down', 'OG_up', 'NumSeqs', 'NumRecoverySeqs', 
                'Species_Outliers', 'Num_SP_Outliers', 'Inparalogs_Rate', 
                'SP_overlap_dup', 'Seqs', 'RecoverySeqs'
            ))

            # Write the data rows
            for og_name, info in ogs_info.items():
                
                og_name_extend = f"{clean_tree_name}@{og_name}"
                
                # Use the robust helper to format list-like data
                ogs_down = _join_helper(info['OG_down'])
                ogs_up = _join_helper(info['OG_up'])
                sp_outliers = _join_helper(info['Species_Outliers'])
                seqs = _join_helper(info['Mems'])
                rec_seqs = _join_helper(info['RecoverySeqs'])
                
                w.writerow((
                    og_name_extend,
                    info['Lca_Dup'],
                    info['TaxoLevel'],
                    info['SciName_TaxoLevel'],
                    info['AssocNode'],
                    info['NumSP'],
                    ogs_down,
                    ogs_up,
                    info['NumMems'],
                    info['NumRecoverySeqs'],
                    sp_outliers,
                    info['Num_SP_Outliers'],
                    info['Inparalogs_Rate'],
                    info['SP_overlap_dup'],
                    seqs,
                    rec_seqs
                ))
    except IOError as e:
        logging.error(f"Error writing OG info file: {e}")
    except KeyError as e:
        logging.error(f"Missing expected key in ogs_info dictionary: {e}. Check orthologs_groups.py")