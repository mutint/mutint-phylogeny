"""Building and reading the stored tree."""

import logging

from aledb_phylogeny import genotypes, parsimony
from aledb_phylogeny.models import PhylogeneticTree

logger = logging.getLogger(__name__)


def build_tree(ale_experiment_id, include_populations=True):
    """Infer the tree and return everything needed to store it, without touching the DB."""
    matrix = genotypes.build_matrix(ale_experiment_id, include_populations)
    taxa = matrix["taxa"]
    nsites = len(matrix["columns"])

    packed = {taxon: parsimony.pack(matrix["states"][taxon]) for taxon in taxa}
    tree, score = parsimony.search(taxa, packed, nsites)

    # Reroot before the up pass, or a mutation shared by every sample is reported as a gain on
    # one branch and a reversal on the ancestor's -- the root has to be the ancestor for the
    # differences to read as gains in the direction of evolution.
    tree = parsimony.reroot(tree, genotypes.ANCESTOR_TAXON)

    branch_sites = parsimony.up_pass(tree, packed, nsites) if nsites else {}

    # A length for every node, so no branch is left without one. Bio.Phylo's own scorer trips
    # over a tree with missing branch lengths, and phylotree's scale bar needs them too.

    # The ancestor exists to root the tree, not to be looked at -- it is a synthetic
    # all-ancestral row standing for the reference, never a sequenced sample. So it is
    # pruned from what gets drawn.
    #
    # Pruning it leaves the root with a single child, and that is deliberate rather than
    # sloppy: the branch below the ancestor carries every mutation shared by all samples,
    # and dropping the root outright would take that branch's edge with it, leaving those
    # mutations on nothing clickable. Serializing `(rest,)` keeps the stem as a real edge.
    # Verified against phylotree: the unary form keeps the stem, the plain form loses it.
    #
    # Nothing is lost by the prune itself. The up pass resolves the root to all-ancestral,
    # so the ancestor's own branch is empty by construction.
    display_tree = tree
    if isinstance(tree, tuple):
        remaining = [child for child in tree if child != genotypes.ANCESTOR_TAXON]
        if len(remaining) == 1:
            display_tree = (remaining[0],)

    lengths = {}
    for clade in parsimony.iter_clades(display_tree):
        lengths[clade] = len(branch_sites.get(clade, []))
    lengths.pop(display_tree, None)  # the root has no branch above it

    display = genotypes.display_names(matrix)
    newick, names = parsimony.to_newick(display_tree, lengths, labels=display)

    branch_mutations = {}
    for node, sites in branch_sites.items():
        name = names.get(node)
        if name is None:
            continue
        ids = []
        for site in sites:
            ids.extend(matrix["columns"][site]["mutation_ids"])
        branch_mutations[name] = ids

    return {
        "newick": newick,
        "parsimony_score": score,
        # Sequenced samples, which is what the tree now shows -- the ancestor roots it and
        # is then pruned, so counting it here would describe a tip nobody can see.
        "n_taxa": len([t for t in taxa if t != genotypes.ANCESTOR_TAXON]),
        "n_sites": nsites,
        # Keyed by the name printed in the Newick, because that is what a click on a branch
        # reports and what branch_mutations is keyed by.
        "taxon_key": {
            display[taxon]: {"reseq_id": matrix["sample_ids"].get(taxon),
                             "label": matrix["labels"][taxon],
                             "taxon": taxon,
                             "population": matrix["populations"].get(taxon, False),
                             "flask": matrix["flasks"].get(taxon)}
            for taxon in taxa if taxon != genotypes.ANCESTOR_TAXON
        },
        "site_mutation_ids": [column["mutation_ids"] for column in matrix["columns"]],
        "branch_mutations": branch_mutations,
        "matrix": matrix,
    }


def rebuild_phylogeny(ale_experiment_id, include_populations=True):
    """Recompute and store the tree for one experiment. Returns the row."""
    import aledb_experiment.models

    built = build_tree(ale_experiment_id, include_populations)
    experiment = aledb_experiment.models.AleExperiment.objects.get(ale_id=ale_experiment_id)

    PhylogeneticTree.objects.filter(ale_experiment=experiment).delete()
    return PhylogeneticTree.objects.create(
        ale_experiment=experiment,
        newick=built["newick"],
        parsimony_score=built["parsimony_score"],
        n_taxa=built["n_taxa"],
        n_sites=built["n_sites"],
        include_populations=include_populations,
        taxon_key=built["taxon_key"],
        site_mutation_ids=built["site_mutation_ids"],
        branch_mutations=built["branch_mutations"],
    )


def resync_after_rename(ale_experiment_id, renames):
    """Rebuild the stored tree after core renames an experiment's contigs.

    Registered on `aledb_common.plugin_registry.register_sequence_rename_hook`. Core rewrites
    everything it owns -- `Mutation.reseq_reference`, the verbatim `gd_data`, the evidence
    rows -- but what this plugin *derived* from those names is its own to correct.

    Most of the stored tree survives a rename untouched: `taxon_key`, `branch_mutations` and
    `site_mutation_ids` all hold Mutation **ids**, and ids do not move. What does not survive
    is ordering. The character matrix is built `order_by("reseq_reference", "position", "id")`
    and `site_mutation_ids` is a positional list, so renaming one contig can move its columns
    relative to another's and leave every index off by some amount. A single-contig experiment
    is unaffected; a multi-contig one silently attributes sites to the wrong column.

    Rebuilding whole is this plugin's own contract for exactly this reason -- see
    `PhylogeneticTree`'s docstring -- and it is cheaper than reasoning about which renames
    perturb the order.

    Only when a tree already exists. A rename must not conjure derived data nobody asked for,
    and `get_tree` deliberately does not build on demand.
    """
    tree = get_tree(ale_experiment_id)
    if tree is None:
        return None
    return rebuild_phylogeny(ale_experiment_id,
                             include_populations=tree.include_populations)


def get_tree(ale_experiment_id):
    return PhylogeneticTree.objects.filter(
        ale_experiment__ale_id=ale_experiment_id).first()


def branch_mutation_queryset(tree, node):
    """The Mutation rows on the branch leading to ``node``."""
    from aledb_seq.models import Mutation

    ids = (tree.branch_mutations or {}).get(node, [])
    if not ids:
        return Mutation.objects.none()
    return Mutation.objects.filter(id__in=ids).order_by("reseq_reference", "position")
