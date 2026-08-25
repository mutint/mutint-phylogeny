"""Building and reading the stored tree."""

import logging

from aledb_phylogeny import genotypes, parsimony
from aledb_phylogeny.models import PhylogeneticTree

logger = logging.getLogger(__name__)


_NEWICK_UNSAFE = set(" \t()[]{},:;'\"")


def _display_names(matrix):
    """``{taxon: name to print in the Newick}``.

    Newick forbids whitespace, parentheses, commas, colons, semicolons and quotes in a name,
    and sample labels contain several of them -- ``A1 F500 I1 R1`` has spaces. Emitting a label
    verbatim does not error; it produces a tree that *parses* with the name silently truncated
    at the first illegal character, which is how this was found.

    So labels are sanitized, and any collision falls back to the ``S1``/``S2`` placeholder that
    is unique by construction. Two isolates really can share a description.
    """
    names = {}
    taken = set()
    for taxon in matrix["taxa"]:
        label = matrix["labels"].get(taxon, taxon)
        cleaned = "".join("_" if character in _NEWICK_UNSAFE else character
                          for character in label).strip("_")
        if not cleaned or cleaned in taken:
            cleaned = taxon
        taken.add(cleaned)
        names[taxon] = cleaned
    return names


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

    display = _display_names(matrix)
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
                             "taxon": taxon}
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
