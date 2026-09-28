from django.db import models

from mutint_experiment.models import Experiment


class PhylogeneticTree(models.Model):
    """One inferred parsimony tree, cached under the question it answers.

    **This is a cache, not derived data of record.** A tree is a function of the mutations, of
    which ALEs were asked for and of whether population samples were included -- and the first
    of those three can change under it. So a row lives exactly as long as the mutations it was
    inferred from are unchanged: `util.discard_cached_trees` deletes every row of an experiment
    the moment anything marks it, and the page then offers to build again. There is no stale
    state and no staleness column; there is a current tree, or there is none.

    That is a change. This model used to be one row per experiment, hung off the rebuild
    registry with `auto=False` and shown behind an "out of date" banner when its experiment's
    mutations moved. The banner existed because the row was shared and repairing it in place
    was the only option. Once the ALE selection became a per-reader choice
    (`mutint_phylogeny.selection`), a row answers a question only one reader asked, and
    discarding it is both cheaper -- a DELETE against seconds of parsimony search -- and
    honest: nothing that survives is trustworthy anyway.

    Rebuilt whole rather than incrementally, which has not changed: a sample arriving out of
    order can move branches anywhere in the topology, not locally.
    """

    # A ForeignKey, not a OneToOneField: an experiment holds one row per selection.
    experiment = models.ForeignKey(Experiment, on_delete=models.CASCADE,
                                       related_name="phylogenies")

    # --- what was asked ---------------------------------------------------------------
    #
    # The two together are the question. `selection_key` is their canonical hash and is what
    # the unique constraint and every lookup use; these two are the readable truth beside it,
    # and what a rebuild reads back so it asks the same question again.

    #: `Population.name` labels, sorted the way `selection.available_populations` orders them.
    ale_ids = models.JSONField(default=list)
    include_mixed = models.BooleanField(default=True)
    #: The treatment labels the tips were narrowed to, or `[]` for no narrowing -- the third
    #: part of the question, and absent from the key when empty so older rows still match.
    treatments = models.JSONField(default=list)

    #: sha256 hex of the canonical JSON of `(population_names, include_mixed[, treatments])` -- see
    #: `mutint_phylogeny.selection.selection_key`. A hash rather than the labels themselves
    #: because an ALE label is free text up to 100 characters and an experiment may have many,
    #: so the labels joined do not fit an index any database will promise to keep unique.
    selection_key = models.CharField(max_length=64, db_index=True)

    # --- what was inferred ------------------------------------------------------------

    newick = models.TextField(default="")
    parsimony_score = models.IntegerField(default=0)
    n_taxa = models.IntegerField(default=0)
    n_sites = models.IntegerField(default=0)
    built = models.DateTimeField(auto_now=True)

    # "S3" -> {"sample_id": 41, "label": "1 / 1500 / 1-1"}. Taxon ids are placeholders because
    # Newick forbids , ( ) : ; ' in a name -- breseq solves this the same way, renaming each
    # sample _1_, _2_ before writing and substituting back afterwards.
    taxon_key = models.JSONField(default=dict)

    # node name as printed in the Newick ("n3", "S7") -> [Mutation.id, ...] on the branch
    # leading to it. This is what the branch panel reads.
    #
    # `site_mutation_ids` stood beside this and is gone. It was a positional list of the same
    # ids, column by column, written on every build and read by nothing -- no view, no util, no
    # template -- and it was 164 KB of the 301 KB the largest tree here serializes to. Its one
    # live consequence was indirect: being positional, it was the whole reason this plugin
    # registered a sequence-rename hook, since renaming a contig reorders the character matrix.
    # Nothing stored is positional now, so that hook is gone too.
    branch_mutations = models.JSONField(default=dict)

    class Meta:
        unique_together = (("experiment", "selection_key"),)

    def __str__(self):
        return "Phylogeny for %s over ALE %s (%d taxa, %d steps)" % (
            self.experiment_id, ", ".join(self.ale_ids or []) or "(none)",
            self.n_taxa, self.parsimony_score)
