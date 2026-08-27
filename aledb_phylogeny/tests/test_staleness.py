"""The tree goes stale when the mutations move, and disappears until it is rebuilt.

Run with ``./mutint test aledb_phylogeny``.

Before this the plugin registered nothing with `rebuild_registry` at all, because the only way
to be told your data had gone stale was to promise to be rebuilt automatically -- and inferring
a tree is an explicit act with a parameter, not a count to be refreshed. `auto=False` is what
made the two separable, so this suite is as much about that flag as about the tree.
"""

from django.contrib.auth.models import User
from django.test import TestCase

from aledb_common.rebuild_registry import (
    INPUT_FILTERS, INPUT_MUTATIONS, is_stale, request_rebuild, run_rebuilds,
)
from aledb_experiment.models import (AleExperiment, AleId, Flask, FreezerBox,
                                     Isolate, Media, TechnicalReplicate)
from aledb_seq.models import Mutation, ObservedMutation, ResequencingExperiment

from aledb_phylogeny import util
from aledb_phylogeny.models import PhylogeneticTree

PAGE = "/phylogeny/"


class TreeStalenessTestCase(TestCase):

    def setUp(self):
        # Through the view, not `Project.objects.create`: access is granted on the project and
        # an experiment with none can be viewed by nobody, so the page 500s before it renders.
        self.owner = User.objects.create(username="owner", email="o@e.com", is_active=True)
        self.client.force_login(self.owner)
        created = self.client.post(
            "/ale/projects/create/", {"name": "P", "experiment": "E"}).json()
        self.experiment = AleExperiment.objects.get(pk=created["experiment_id"])

        self.media = Media.objects.create()
        self.freezer_box = FreezerBox.objects.create()
        self.ale = AleId.objects.create(ale_experiment=self.experiment, ale_id=1)

        # Three samples sharing some mutations and not others, so there is a topology rather
        # than a star.
        self.a, self.b, self.c = (self._sample(1), self._sample(2), self._sample(3))
        shared = self._mutation(10)
        self._observe(self.a, shared)
        self._observe(self.b, shared)
        self._observe(self.a, self._mutation(20))
        self._observe(self.c, self._mutation(30))

        self.tree = util.rebuild_phylogeny(self.experiment.ale_id)
        self._mark_fresh()

    def _mark_fresh(self):
        """A missing DerivedDataState row already counts as stale, so a test asserting the
        tree is *not* stale has to start from a row that says so -- otherwise it passes on a
        clean database whatever the code does."""
        run_rebuilds(self.experiment.ale_id, only=[util.REBUILD_NAME], force=True)

    def _sample(self, flask_number):
        flask, _ = Flask.objects.get_or_create(ale_id=self.ale, media=self.media,
                                               flask_number=flask_number)
        isolate = Isolate.objects.create(flask=flask, isolate_number=1, is_population=False,
                                         freezer_box=self.freezer_box)
        tech_rep = TechnicalReplicate.objects.create(isolate=isolate)
        return ResequencingExperiment.objects.create(tech_rep=tech_rep)

    def _mutation(self, position):
        return Mutation.objects.create(
            ale_experiment=self.experiment, mutation_type="SNP", position=position,
            sequence_change="T", gene="geneA", reseq_reference="SYN001",
            gd_data={"new_seq": "T"})

    def _observe(self, sample, mutation):
        return ObservedMutation.objects.create(sequencing_experiment=sample,
                                               mutation=mutation, present=True, frequency=1)

    def _get(self):
        return self.client.get(PAGE, {"ale_experiment_id": self.experiment.ale_id})

    # --- what marks it ---------------------------------------------------------------------

    def test_it_starts_fresh(self):
        self.assertFalse(util.is_tree_stale(self.experiment.ale_id))

    def test_a_mutation_change_marks_it(self):
        request_rebuild(self.experiment.ale_id, changed=INPUT_MUTATIONS, reason='test')

        self.assertTrue(util.is_tree_stale(self.experiment.ale_id))

    def test_a_filter_change_does_not(self):
        """`genotypes` reads ObservedMutation directly rather than through
        `filter_observed_mutations`, so a cutoff cannot change this tree. Marking it would
        hide the page behind a warning asking for a rebuild that would redraw the same
        answer, and warnings people learn to ignore are worse than none."""
        request_rebuild(self.experiment.ale_id, changed=INPUT_FILTERS, reason='test')

        self.assertFalse(util.is_tree_stale(self.experiment.ale_id))

    def test_nothing_rebuilds_it_on_its_own(self):
        """The whole point of `auto=False`. An import forces every rebuild it can find, and
        this one must sit that out."""
        request_rebuild(self.experiment.ale_id, reason='test')

        run_rebuilds(self.experiment.ale_id, force=True)

        self.assertTrue(util.is_tree_stale(self.experiment.ale_id),
                        "still stale: nothing built it")

    def test_naming_it_rebuilds_it(self):
        request_rebuild(self.experiment.ale_id, reason='test')

        run_rebuilds(self.experiment.ale_id, only=[util.REBUILD_NAME])

        self.assertFalse(util.is_tree_stale(self.experiment.ale_id))

    # --- what the page does ----------------------------------------------------------------

    def test_a_fresh_tree_is_rendered(self):
        html = self._get().content.decode()

        self.assertIn("mutation sites", html)
        self.assertNotIn("out of date", html)

    def test_a_stale_tree_is_not_rendered(self):
        request_rebuild(self.experiment.ale_id, changed=INPUT_MUTATIONS, reason='test')

        html = self._get().content.decode()

        self.assertIn("This tree is out of date", html)
        self.assertNotIn(self.tree.newick, html)

    def test_the_warning_says_when_it_was_built(self):
        """"Out of date" is not actionable on its own -- out of date relative to what, and how
        far? The stored row is kept precisely so the page can say."""
        request_rebuild(self.experiment.ale_id, changed=INPUT_MUTATIONS, reason='test')

        html = self._get().content.decode()

        self.assertIn("%d samples" % self.tree.n_taxa, html)
        self.assertIn("%d mutation sites" % self.tree.n_sites, html)

    def test_the_stored_row_is_kept(self):
        """Nothing is discarded on going stale. Every mutation edit throwing away a tree that
        took seconds to infer would be its own problem."""
        request_rebuild(self.experiment.ale_id, changed=INPUT_MUTATIONS, reason='test')
        self._get()

        self.assertTrue(PhylogeneticTree.objects.filter(
            ale_experiment=self.experiment).exists())

    def test_a_stale_tree_is_distinct_from_no_tree(self):
        PhylogeneticTree.objects.all().delete()

        html = self._get().content.decode()

        self.assertIn("No tree has been built", html)
        self.assertNotIn("out of date", html)

    # --- the branch pages ------------------------------------------------------------------

    def test_branches_refuse_while_stale(self):
        """`branch_mutations` is a list of bare Mutation ids, and a delete can invalidate
        them. Rendering the subset that still resolves would look like a shorter branch."""
        node = next(iter(self.tree.branch_mutations))
        request_rebuild(self.experiment.ale_id, changed=INPUT_MUTATIONS, reason='test')

        response = self.client.get("/phylogeny/branch/%s" % node,
                                   {"ale_experiment_id": self.experiment.ale_id})

        self.assertEqual(409, response.status_code)

    def test_branches_work_when_fresh(self):
        node = next(iter(self.tree.branch_mutations))

        response = self.client.get("/phylogeny/branch/%s" % node,
                                   {"ale_experiment_id": self.experiment.ale_id})

        self.assertEqual(200, response.status_code)

    # --- rebuilding ------------------------------------------------------------------------

    def test_the_button_rebuilds_and_clears_the_mark(self):
        """The trap in this whole change. Calling `rebuild_phylogeny` and stopping there
        leaves the tree correct and still declaring itself out of date -- so the page would
        hide a tree it had just built, which is worse than not rebuilding at all."""
        request_rebuild(self.experiment.ale_id, changed=INPUT_MUTATIONS, reason='test')

        response = self.client.post(
            "%s?ale_experiment_id=%d" % (PAGE, self.experiment.ale_id),
            {"include_populations": "1"})

        self.assertEqual(302, response.status_code)
        self.assertFalse(util.is_tree_stale(self.experiment.ale_id))
        self.assertNotIn("out of date", self._get().content.decode())

    def test_the_registered_rebuild_asks_the_same_question_again(self):
        """`include_populations` is a question, not a setting: a tree with population samples
        in it is a different tree. Refreshing an answer and quietly asking something else are
        not the same thing, and `./aledb rebuild` must do the first."""
        util.rebuild_phylogeny(self.experiment.ale_id, include_populations=False)
        request_rebuild(self.experiment.ale_id, changed=INPUT_MUTATIONS, reason='test')

        run_rebuilds(self.experiment.ale_id, only=[util.REBUILD_NAME])

        self.assertFalse(
            PhylogeneticTree.objects.get(ale_experiment=self.experiment).include_populations,
            "the stored answer was reused, not replaced with the default")

    def test_it_does_not_conjure_a_tree_for_an_experiment_that_never_had_one(self):
        """`./aledb rebuild --all --only aledb_phylogeny` must not infer a tree for every
        experiment in the installation. A tree is built when somebody asks for one."""
        PhylogeneticTree.objects.all().delete()

        run_rebuilds(self.experiment.ale_id, only=[util.REBUILD_NAME], force=True)

        self.assertEqual(0, PhylogeneticTree.objects.count())

    def test_a_tree_built_outside_the_registry_is_not_born_stale(self):
        """A missing DerivedDataState row counts as stale, so recording freshness has to
        happen where the tree is *written* rather than in the view that happens to ask for
        it. Without that, `load_example`, a rename resync and the Generate button all produced
        a tree that the very next page load hid as out of date -- which is how this was found:
        four of the example suite's branch tests started returning 409."""
        request_rebuild(self.experiment.ale_id, changed=INPUT_MUTATIONS, reason='test')
        self.assertTrue(util.is_tree_stale(self.experiment.ale_id))

        util.rebuild_phylogeny(self.experiment.ale_id)

        self.assertFalse(util.is_tree_stale(self.experiment.ale_id))
