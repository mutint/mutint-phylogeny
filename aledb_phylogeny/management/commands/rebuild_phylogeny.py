"""Build a parsimony tree for one experiment, or for all of them.

    ./mutint rebuild_phylogeny 4                 # the page's default: the first ALE
    ./mutint rebuild_phylogeny 4 --ale 1 --ale 3 # a particular pair of lineages
    ./mutint rebuild_phylogeny --all-ales        # every lineage, as one tree
    ./mutint rebuild_phylogeny                   # every live experiment

**This warms a cache.** A tree is stored under the question it answers -- which ALEs, and
whether population samples are in -- and the page builds one when a reader asks for a
selection nothing has been built for yet. That build costs seconds on a real experiment, so
this exists to pay for it in advance rather than in front of somebody.

It is not how a tree is *refreshed* after the mutations change. Nothing refreshes one:
`./aledb rebuild --only aledb_phylogeny` **discards** an experiment's cached trees, and the
page then offers to build again. `--list` shows the entry under that name.

`--ale` takes an `AleId` label (`1`, `Ara-1`), repeatable, and defaults to the same first ALE
the page opens on, so the two agree about what "the tree for this experiment" means. The count
printed is the number of taxa and the parsimony score. A tree over fewer than three taxa has no
topology to speak of, which is the usual reason a tree looks trivial rather than wrong -- and
with the default of one lineage it is the usual reason full stop, so name more ALEs.
"""

from django.core.management.base import BaseCommand, CommandError

from aledb_phylogeny import selection
from aledb_phylogeny.util import rebuild_phylogeny


class Command(BaseCommand):

    help = "Build the parsimony tree for an experiment's ALEs, or for every experiment."

    def add_arguments(self, parser):
        parser.add_argument("experiment_id", nargs="?", type=int, default=None,
                            help="AleExperiment primary key; omit for all live experiments")
        parser.add_argument("--exclude-populations", action="store_true",
                            help="leave population samples out of the tree")
        parser.add_argument("--ale", action="append", dest="ales", default=None,
                            metavar="LABEL",
                            help="an ALE to include, repeatable; default is the first")
        parser.add_argument("--all-ales", action="store_true",
                            help="every ALE the experiment has, as one tree")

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
        named = options.get("ales")
        every = options.get("all_ales")
        if named and every:
            raise CommandError("--ale and --all-ales say different things; pick one")

        for experiment in experiments:
            available = selection.available_ales(experiment.ale_id)
            labels = [entry["label"] for entry in available]
            if named:
                # Refused rather than skipped: a label that matches nothing is a typo, and a
                # command that silently built a different tree than the one asked for would be
                # indistinguishable from having built the right one.
                unknown = [label for label in named if label not in labels]
                if unknown:
                    raise CommandError(
                        "experiment %s has no ALE %s (it has: %s)"
                        % (experiment.ale_id, ", ".join(unknown), ", ".join(labels) or "none"))
                chosen = [label for label in labels if label in set(named)]
            elif every:
                chosen = labels
            else:
                chosen = selection.default_ale_ids(available)

            if not chosen:
                self.stdout.write("%s (%s): no ALEs, nothing to build"
                                  % (experiment.ale_id, experiment.name))
                continue

            tree = rebuild_phylogeny(experiment.ale_id, include_populations, chosen)
            note = ""
            if tree.n_taxa < 3:
                note = "  (fewer than 3 taxa -- no topology to infer)"
            elif tree.n_sites == 0:
                note = "  (no mutations, so every sample is identical)"
            self.stdout.write("%s (%s) ALE %s: %d taxa, %d sites, %d steps%s"
                              % (experiment.ale_id, experiment.name, ",".join(chosen),
                                 tree.n_taxa, tree.n_sites, tree.parsimony_score, note))
