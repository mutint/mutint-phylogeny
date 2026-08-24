"""Rebuild the parsimony tree for one experiment, or for all of them.

    ./mutint rebuild_phylogeny 4      # one experiment
    ./mutint rebuild_phylogeny        # every live experiment

Unlike fixation and converge, phylogeny is *not* recomputed by the post-experiment hook -- a
tree is built when someone asks for one, from the page or from here. So this is the only way
to refresh a stored tree after new samples arrive, and the only way to build one at all
without a browser.

The count printed is the number of taxa and the parsimony score. A tree over fewer than three
taxa has no topology to speak of, which is the usual reason a tree looks trivial rather than
wrong.
"""

from django.core.management.base import BaseCommand, CommandError

from aledb_phylogeny.util import rebuild_phylogeny


class Command(BaseCommand):

    help = "Rebuild the parsimony tree for an experiment, or for every experiment."

    def add_arguments(self, parser):
        parser.add_argument("experiment_id", nargs="?", type=int, default=None,
                            help="AleExperiment primary key; omit for all live experiments")
        parser.add_argument("--exclude-populations", action="store_true",
                            help="leave population samples out of the tree")

    def handle(self, *args, **options):
        from aledb_experiment.models import AleExperiment, live

        experiment_id = options.get("experiment_id")
        if experiment_id is not None:
            try:
                experiments = [AleExperiment.objects.get(ale_id=experiment_id)]
            except AleExperiment.DoesNotExist:
                raise CommandError("no such experiment: %s" % experiment_id)
        else:
            # live(), not objects.all(): a soft-deleted experiment's tree is work whose
            # result nobody can see.
            experiments = list(live(AleExperiment.objects.all()))

        include_populations = not options.get("exclude_populations")

        for experiment in experiments:
            tree = rebuild_phylogeny(experiment.ale_id, include_populations)
            note = ""
            if tree.n_taxa < 3:
                note = "  (fewer than 3 taxa -- no topology to infer)"
            elif tree.n_sites == 0:
                note = "  (no mutations, so every sample is identical)"
            self.stdout.write("%s (%s): %d taxa, %d sites, %d steps%s"
                              % (experiment.ale_id, experiment.name, tree.n_taxa,
                                 tree.n_sites, tree.parsimony_score, note))
