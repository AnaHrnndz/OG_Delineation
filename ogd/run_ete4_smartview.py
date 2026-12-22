#!/usr/bin/env python3

from ete4.smartview import Layout, explorer
from ogd.import_layouts import all_layouts
import ogd.emapper_layouts as el
import sys
from urllib.parse import quote

# Taxonomy properties shown in the popup as links to the taxonomy browser.
# The links are added in memory only (never written to the output files).
# Only lca_node: in internal nodes taxid == lca_node, and in leaves lca_node is the
# species taxid.
_LINKED_TAXID_PROPS = ['lca_node']
_NCBI_URL = 'https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={}'
_GTDB_URL = 'https://gtdb.ecogenomic.org/tree?r={}'


def _taxonomy_link(taxid):
    """HTML link to the NCBI (numeric taxid) or GTDB ('x__Name') page of a taxon,
    or None for missing/placeholder values ('Empty', 'Unk', 'r_root'...)."""
    value = str(taxid).strip()
    if value.isdigit():
        url = _NCBI_URL.format(value)
    elif '__' in value:
        url = _GTDB_URL.format(quote(value))
    else:
        return None
    return f'<a href="{url}" target="_blank" rel="noopener">{value}</a>'


def add_taxonomy_links(tree):
    """Adds '<prop>_link' properties (HTML links) for the taxonomy ids of every node.

    The viewer popup renders property values as HTML, so the links are clickable.
    'taxid' itself is kept unchanged: the viewer's right-click menu
    ("Show in taxonomy browser") and searches use it.
    """
    for node in tree.traverse():
        for prop in _LINKED_TAXID_PROPS:
            if prop in node.props:
                link = _taxonomy_link(node.props[prop])
                if link:
                    node.add_prop(f'{prop}_link', link)


def run_smartview(tree, alignment, user_ip):

    # Properties shown in the popup: those written to the annotated tree by default
    # (prepare_outputs.FINAL_TREE_PROPS), plus distance and support. Not shown: the
    # node name (the popup already shows it) and the LCA before excluding outliers
    # (old_lca_*). The LCA taxid is shown as a link (lca_node_link); 'taxid' is also
    # kept because the right-click menu of the viewer needs it in the popup properties.
    props_popup = [
        'dist', 'support',
        'sci_name', 'named_lineage', 'lca_node_link', 'lca_node_name', 'best_tax_name',
        'evoltype_2', 'so_score', 'dup_score', 'inparalogs_rate',
        'species_losses', 'species_losses_percentage',
        'total_leaves', 'len_leaves_in', 'len_sp_in', 'len_leaves_out',
        'sp_out', 'sp_out_kept', 'leaves_out', 'taxo_outlier', 'long_branch_outlier',
        'node_create_og', 'monophyletic_og', 'og_name', 'pOG', 'paraphyletic_og',
        'lca_dup', 'dup_node_name', 'dup_lineage', 'so_score_dup', 'is_root',
        'recover_seqs', 'recover_in', 'seq_out_og',
        'pref_name', 'kegg_ko', 'kegg_path', 'basal_og',
        'taxid']

    add_taxonomy_links(tree)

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