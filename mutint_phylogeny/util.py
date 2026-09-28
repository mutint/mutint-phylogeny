"""Building a tree, and caching it under the question it answers.

`PhylogeneticTree` is a **cache**. `build_tree` does the work, `rebuild_phylogeny` stores the
result under its `selection_key`, `get_tree` looks one up, and `discard_cached_trees` throws
an experiment's away when its mutations move. There is no staleness here and no repair: a tree
inferred from mutations that have since changed is not partially wrong, it is an answer to a
question nobody is asking, so it is deleted rather than flagged.
"""

import logging

from mutint_phylogeny import genotypes, parsimony, selection
from mutint_phylogeny.models import PhylogeneticTree

logger = logging.getLogger(__name__)

#: How many built trees to keep per experiment, newest first. Every distinct selection a reader
#: builds is a row, and the largest tree here serializes to ~300 KB, so the table is unbounded
#: without a cap. Evicting one somebody is looking at drops them to "no tree for this selection
#: -- build it", which is one click and a rebuild; an unbounded table is not recoverable.
MAX_TREES_PER_EXPERIMENT = 8


def build_tree(experiment_id, include_mixed=True, population_names=None, treatments=None):
    """Infer the tree and return everything needed to store it, without touching the DB."""
    matrix = genotypes.build_matrix(experiment_id, include_mixed, population_names, treatments)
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
            display[taxon]: {"sample_id": matrix["sample_ids"].get(taxon),
                             "label": matrix["labels"][taxon],
                             "taxon": taxon,
                             "mixed": matrix["mixed"].get(taxon, False),
                             "time_point": matrix["time_points"].get(taxon)}
            for taxon in taxa if taxon != genotypes.ANCESTOR_TAXON
        },
        "branch_mutations": branch_mutations,
        "matrix": matrix,
    }


def rebuild_phylogeny(experiment_id, include_mixed=True, population_names=None, treatments=None):
    """Recompute and cache the tree for one selection. Returns the row.

    ``population_names=None`` means every ALE the experiment has -- what this function meant before the
    page grew a menu, so the command line and the tests are unchanged -- and it is resolved to
    the actual labels before storing, because a row has to record *which* ALEs it covered and
    "all of them at the time" is not that. ``treatments`` is the opposite: ``None`` and ``[]``
    both mean no narrowing and are stored as ``[]``, since "every treatment" is not a
    question the tree answers -- a sample with no treatment is a tip like any other.

    Replaces the row for this selection and leaves every other selection's alone: two readers
    looking at different ALEs are looking at two rows, not fighting over one.
    """
    import mutint_experiment.models

    # Before writing a row, make the cache consistent with the mutations as they are now.
    # Without this a tree built while a discard was still pending would be written beside
    # rows inferred from the *old* mutations, and clearing the mark afterwards would leave
    # them there looking current. It is also what stops a tree built on a database where no
    # rebuild has ever run -- `./mutint rebuild_phylogeny` on a fresh import, or a test -- from
    # being thrown away by the very next page view, since a missing `DerivedDataState` row
    # already counts as stale.
    ensure_current(experiment_id)

    experiment = mutint_experiment.models.Experiment.objects.get(pk=experiment_id)
    if population_names is None:
        population_names = [entry["label"] for entry in selection.available_populations(experiment_id)]

    treatments = list(treatments or [])
    built = build_tree(experiment_id, include_mixed, population_names, treatments)
    key = selection.selection_key(population_names, include_mixed, treatments)

    PhylogeneticTree.objects.filter(experiment=experiment, selection_key=key).delete()
    tree = PhylogeneticTree.objects.create(
        experiment=experiment,
        ale_ids=list(population_names),
        include_mixed=include_mixed,
        treatments=treatments,
        selection_key=key,
        newick=built["newick"],
        parsimony_score=built["parsimony_score"],
        n_taxa=built["n_taxa"],
        n_sites=built["n_sites"],
        taxon_key=built["taxon_key"],
        branch_mutations=built["branch_mutations"],
    )
    _evict(experiment)
    return tree


def _evict(experiment):
    """Keep only the newest `MAX_TREES_PER_EXPERIMENT` rows for this experiment."""
    keep = PhylogeneticTree.objects.filter(experiment=experiment).order_by(
        "-built", "-id").values_list("id", flat=True)[:MAX_TREES_PER_EXPERIMENT]
    PhylogeneticTree.objects.filter(experiment=experiment).exclude(
        id__in=list(keep)).delete()


#: The name `AppConfig.ready()` registered the invalidation under, stored there rather than
#: written out here -- the registry derives it and hands it back. None until the app is ready,
#: which is why every reader guards on it.
REBUILD_NAME = None


def discard_cached_trees(experiment_id):
    """Every cached tree for this experiment, gone.

    This is what is registered with `rebuild_registry`, and it is a *deletion* where the other
    plugins register a recomputation. A parsimony tree is inferred from the mutations as a
    whole -- a single added or deleted one can move branches anywhere in it -- so there is no
    part of a tree built from the old mutations that can be trusted on its own, and
    `branch_mutations` holds bare `Mutation` ids that a delete can have invalidated outright.

    Recomputing instead was what this did, and it was wrong twice over once the ALE selection
    became per-reader: it would infer every stored selection again, seconds each, for questions
    nobody may ask again -- and it kept the row alive long enough to need a staleness flag, an
    "out of date" banner, and a 409 on the branch endpoint to stop it being read meanwhile.
    Deleting needs none of that. There is a current tree, or there is none, and "none" is a
    state the page already had words for.

    Registered with `auto` at its default, unlike the recomputation it replaces: the reason for
    `auto=False` was that inferring a tree costs seconds and nobody had asked for one. A DELETE
    costs nothing, so it can run wherever anything else does.
    """
    PhylogeneticTree.objects.filter(experiment_id=experiment_id).delete()


def ensure_current(experiment_id):
    """Turn a pending staleness mark into a discard, before anything reads or writes a tree.

    `run_rebuilds` already does this wherever it is called -- at the end of an import, on a
    mutation edit -- but one path deliberately marks without running: `mutint_experiment/
    samples.py` names this plugin in `request_rebuild(only=...)` on a sample renumber and
    leaves it out of its own `run_rebuilds`, so a renumber does not pay for anything. This is
    the lazy half of that bargain, and it is the pattern `rebuild_registry.ensure_fresh`
    exists for.
    """
    if not REBUILD_NAME:
        return
    from mutint_common.rebuild_registry import ensure_fresh

    ensure_fresh(REBUILD_NAME, experiment_id)


def get_tree(experiment_id, population_names, include_mixed, treatments=()):
    """The cached tree for exactly this question, or None.

    Deliberately does not build on demand: a tree is inferred when somebody asks for one, and a
    read path that quietly spent five seconds inferring one would be a page that sometimes
    hangs for no reason the reader can see.
    """
    return PhylogeneticTree.objects.filter(
        experiment_id=experiment_id,
        selection_key=selection.selection_key(population_names, include_mixed,
                                              treatments)).first()


def branch_mutation_queryset(tree, node):
    """The Mutation rows on the branch leading to ``node``."""
    from django.db.models import F

    from mutint_sample.models import Mutation

    ids = (tree.branch_mutations or {}).get(node, [])
    if not ids:
        return Mutation.objects.none()
    # nulls_first: seq_id is nullable, and SQLite sorts NULLs first while
    # PostgreSQL sorts them last. Stated rather than inherited.
    return Mutation.objects.filter(id__in=ids).order_by(
        F("seq_id").asc(nulls_first=True), "position")
