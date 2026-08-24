from django.db import models

from aledb_experiment.models import AleExperiment


class PhylogeneticTree(models.Model):
    """The stored parsimony tree for one experiment.

    One row per experiment, rebuilt whole on demand -- the same delete-and-recompute contract
    the other plugins use, because a sample arriving out of order can change the topology
    everywhere, not incrementally.

    Unlike fixation and converge this is *not* wired to the post-experiment hook. Building a
    tree is an explicit act, and `run_post_experiment_hooks` has no exception isolation: a hook
    that raises aborts every later plugin's rebuild and fails the upload.
    """

    ale_experiment = models.OneToOneField(AleExperiment, on_delete=models.CASCADE,
                                          related_name="phylogeny")

    newick = models.TextField(default="")
    parsimony_score = models.IntegerField(default=0)
    n_taxa = models.IntegerField(default=0)
    n_sites = models.IntegerField(default=0)
    include_populations = models.BooleanField(default=True)
    built = models.DateTimeField(auto_now=True)

    # "S3" -> {"reseq_id": 41, "label": "A1 F1500 I1 R1"}. Taxon ids are placeholders because
    # Newick forbids , ( ) : ; ' in a name -- breseq solves this the same way, renaming each
    # sample _1_, _2_ before writing and substituting back afterwards.
    taxon_key = models.JSONField(default=dict)

    # column index -> [Mutation.id, ...]  (a list because rows differing only in annotation
    # are merged into one column; see genotypes._column_key)
    site_mutation_ids = models.JSONField(default=list)

    # node name as printed in the Newick ("n3", "S7") -> [Mutation.id, ...] on the branch
    # leading to it. This is what the branch panel reads.
    branch_mutations = models.JSONField(default=dict)

    def __str__(self):
        return "Phylogeny for %s (%d taxa, %d steps)" % (
            self.ale_experiment_id, self.n_taxa, self.parsimony_score)
