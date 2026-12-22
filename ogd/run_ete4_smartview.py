#!/usr/bin/env python3

from ete4.smartview import Layout, explorer
from ogd.import_layouts import all_layouts
import ogd.emapper_layouts as el
import sys


def run_smartview(tree, alignment, user_ip):

    # Properties shown in the popup: those written to the annotated tree by default
    # (prepare_outputs.FINAL_TREE_PROPS), plus the Newick name, distance and support.
    props_popup = [
        'name', 'dist', 'support',
        'sci_name', 'taxid', 'named_lineage', 'lca_node', 'lca_node_name',
        'old_lca_node', 'old_lca_name', 'best_tax_name',
        'evoltype_2', 'so_score', 'dup_score', 'inparalogs_rate',
        'species_losses', 'species_losses_percentage',
        'total_leaves', 'len_leaves_in', 'len_sp_in', 'len_leaves_out',
        'sp_out', 'sp_out_kept', 'leaves_out', 'taxo_outlier', 'long_branch_outlier',
        'node_create_og', 'monophyletic_og', 'og_name', 'pOG', 'paraphyletic_og',
        'lca_dup', 'dup_node_name', 'dup_lineage', 'so_score_dup', 'is_root',
        'recover_seqs', 'recover_in', 'seq_out_og',
        'pref_name', 'kegg_ko', 'kegg_path', 'basal_og']

    if alignment:
        tree.link_to_alignment(alignment=alignment, alg_format='fasta') 
        for l in tree:
            len_alg = len(l.props['sequence'])
            break
    
        
        pfam_layout = Layout('PFAM', draw_node=el.draw_pfam_domains(tree, len_alg=len_alg))
        all_layouts.append(pfam_layout)

    if user_ip:
        host = user_ip
    else:
        host = 'localhost'

    # Set a small root branch length so the tree renders correctly in smartview
    # (root.dist may be None, which breaks the layout).
    tree.dist = 0.1
    
    tree.explore(layouts=all_layouts, show_leaf_name=False, show_popup_props=props_popup, keep_server=True, host=host, port=5000)


if __name__ == "__main__":
    
    from ete4 import Tree, Alignment


    tpath = sys.argv[1]
    apath = sys.argv[2]
    
    # Cargamos el árbol y el alineamiento
    try:
        t = Tree(tpath, format=1)
        a = Alignment(apath, format="fasta")
        
    except Exception as e:
        print(f"Error al cargar los archivos: {e}")
        sys.exit(1)

    # Llamamos a la función principal con los objetos cargados
    run_smartview(t, a)