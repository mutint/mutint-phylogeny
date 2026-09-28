"""The stored tree is a cache, and what invalidates it throws it away.

Run with ``./mutint test mutint_phylogeny``.

This suite replaces `test_staleness.py`, and the difference is the point. A tree used to be one
row per experiment, registered `auto=False` so nothing rebuilt it behind anyone's back, marked
stale when the mutations moved and hidden behind an "out of date" banner until somebody pressed
a button. Every part of that existed because the row was *shared*: repairing it in place was
the only option, so it had to survive long enough to be repaired.

Once the ALE selection became a per-reader choice, a row answers a question one reader asked.
So it is thrown away instead -- a DELETE against seconds of parsimony search -- and there is no
stale state left to test: there is a current tree, or there is none, and "none" is a state the
page already had words for.
"""

from django.contrib.auth.models import User
from django.test import TestCase

from mutint_common.rebuild_registry import is_stale, request_rebuild, run_rebuilds
from mutint_experiment.models import Experiment, Population
from mutint_sample.models import Mutation, MutationCall, Sample

from mutint_phylogeny import selection, util
from mutint_phylogeny.models import PhylogeneticTree

PAGE = "/phylogeny/"


class TreeCacheTestCase(TestCase):

    def setUp(self):
        # Through the view, not `Project.objects.create`: access is granted on the project and
        # an experiment with none can be viewed by nobody, so the page 500s before it renders.
        self.owner = User.objects.create(username="owner", email="o@e.com", is_active=True)
        self.client.force_login(self.owner)
        created = self.client.post(
            "/project/create/", {"name": "P", "experiment": "E"}).json()
        self.experiment = Experiment.objects.get(pk=created["experiment_id"])
        self.ale = Population.objects.create(experiment=self.experiment, name="1")
        self.other_ale = Population.objects.create(experiment=self.experiment, name="2")

        # Three samples in ALE 1 sharing some mutations and not others, so there is a topology
        # rather than a star, and one in ALE 2 so a selection can mean something.
        self.a, self.b, self.c = (self._sample(self.ale, 1), self._sample(self.ale, 2),
                                  self._sample(self.ale, 3))
        self.d = self._sample(self.other_ale, 1)
        shared = self._mutation(10)
        self._observe(self.a, shared)
        self._observe(self.b, shared)
        self._observe(self.a, self._mutation(20))
        self._observe(self.c, self._mutation(30))
        self.private_to_ale_2 = self._mutation(40)
        self._observe(self.d, self.private_to_ale_2)

        self.tree = util.rebuild_phylogeny(self.experiment.id)
        self.all_populations = list(self.tree.ale_ids)

    def _sample(self, ale, time_point):
        return Sample.objects.create(
            population=ale, time_point=time_point, name=1, is_clonal=True)

    def _mutation(self, position):
        return Mutation.objects.create(
            experiment=self.experiment, mutation_type="SNP", start_position=position,
            sequence_change="T", gene="geneA", seq_id="SYN001",
            supplemental_data=Mutation.genome_diff_container({"new_seq": "T"}))

    def _observe(self, sample, mutation):
        return MutationCall.objects.create(sample=sample,
                                               mutation=mutation, present=True, frequency=1)

    def _get(self):
        return self.client.get(PAGE, {"experiment_id": self.experiment.id})

    def _post(self, population_names, populations=True):
        data = {"population_names": population_names}
        if populations:
            data["include_mixed"] = "1"
        return self.client.post(
            "%s?experiment_id=%s" % (PAGE, self.experiment.id), data)

    # --- what throws it away ---------------------------------------------------------------

    def test_a_mutation_change_discards_every_cached_tree(self):
        self._post(["1"])                       # a second selection, so there are two rows
        self.assertEqual(2, PhylogeneticTree.objects.count())

        request_rebuild(self.experiment.id, reason="test")
        run_rebuilds(self.experiment.id)

        self.assertEqual(0, PhylogeneticTree.objects.count())

    def test_it_runs_without_being_named(self):
        """The reason `auto=False` is gone. It was there because inferring a tree costs
        seconds and nobody had asked for one; a DELETE costs nothing, so this now runs
        wherever any other rebuild does -- at the end of an import, on a mutation edit."""
        request_rebuild(self.experiment.id, reason="test")

        run_rebuilds(self.experiment.id, force=True)     # not named in `only=`

        self.assertEqual(0, PhylogeneticTree.objects.count())
        self.assertFalse(is_stale(util.REBUILD_NAME, self.experiment.id))

    def test_the_read_path_discards_on_a_mark_that_never_ran(self):
        """One path marks without running: `mutint_experiment/samples.py` names this plugin in
        `request_rebuild(only=...)` on a sample renumber and leaves it out of its
        `run_rebuilds`, so a renumber does not pay for anything. `ensure_fresh` on the page is
        the lazy half of that bargain -- without it the reader would be shown a tree whose tip
        labels are the numbers the samples used to have."""
        request_rebuild(self.experiment.id, only=[util.REBUILD_NAME], reason="renumber")

        html = self._get().content.decode()

        self.assertEqual(0, PhylogeneticTree.objects.count())
        self.assertIn("No tree has been built for this selection", html)

    def test_a_rebuild_is_not_born_discarded(self):
        """A missing `DerivedDataState` row already counts as stale, so a tree built by any
        route on a clean database would be thrown away by the very next page view unless the
        registry clears the mark when the discard runs."""
        run_rebuilds(self.experiment.id, only=[util.REBUILD_NAME], force=True)
        util.rebuild_phylogeny(self.experiment.id)

        self._get()

        self.assertEqual(1, PhylogeneticTree.objects.count())

    # --- one row per question --------------------------------------------------------------

    def test_two_selections_are_two_rows(self):
        self._post(["1"])

        self.assertEqual(2, PhylogeneticTree.objects.count())
        self.assertIsNotNone(util.get_tree(self.experiment.id, self.all_populations, True))
        self.assertIsNotNone(util.get_tree(self.experiment.id, ["1"], True))

    def test_the_populations_answer_is_part_of_the_question(self):
        util.rebuild_phylogeny(self.experiment.id, include_mixed=False)

        self.assertIsNotNone(util.get_tree(self.experiment.id, self.all_populations, True))
        self.assertIsNotNone(util.get_tree(self.experiment.id, self.all_populations, False))

    def test_rebuilding_one_selection_replaces_only_its_own_row(self):
        first = util.get_tree(self.experiment.id, self.all_populations, True)
        self._post(["1"])

        util.rebuild_phylogeny(self.experiment.id, population_names=["1"])

        self.assertEqual(2, PhylogeneticTree.objects.count())
        self.assertEqual(first.pk,
                         util.get_tree(self.experiment.id, self.all_populations, True).pk)

    def test_one_ale_leaves_the_other_ales_samples_and_columns_out(self):
        self._post(["1"])
        tree = util.get_tree(self.experiment.id, ["1"], True)

        self.assertEqual(3, tree.n_taxa)
        # ALE 2's private mutation is not a column at all: columns are the mutations observed
        # in the *included* samples, which is how gdtools PHYLOGENY behaves.
        placed = {mid for ids in tree.branch_mutations.values() for mid in ids}
        self.assertNotIn(self.private_to_ale_2.id, placed)
        self.assertEqual(3, tree.n_sites)

    def test_the_cache_is_capped(self):
        """Every distinct selection a reader builds is a row, and the largest tree here
        serializes to a few hundred kilobytes. Oldest goes first."""
        original = util.MAX_TREES_PER_EXPERIMENT
        util.MAX_TREES_PER_EXPERIMENT = 2
        try:
            util.rebuild_phylogeny(self.experiment.id, population_names=["1"])
            util.rebuild_phylogeny(self.experiment.id, population_names=["2"])

            self.assertEqual(2, PhylogeneticTree.objects.count())
            self.assertIsNone(util.get_tree(self.experiment.id, self.all_populations, True),
                              "the oldest selection is the one evicted")
        finally:
            util.MAX_TREES_PER_EXPERIMENT = original

    # --- what the page does ----------------------------------------------------------------

    def test_a_cached_tree_is_rendered(self):
        self._post(self.all_populations)     # setUp built this, but the page opens on one ALE
        html = self._get().content.decode()

        self.assertIn("mutation sites", html)
        self.assertIn("Regenerate tree", html)

    def test_the_page_opens_on_one_ale(self):
        """A tree drawn across independent lineages is mostly a star; the nesting worth
        reading is within a lineage. So the menu opens on the first ALE, not on all of them --
        which is why the tree built over every ALE in setUp is not the one shown."""
        html = self._get().content.decode()

        self.assertIn('<span id="phylo-population-count">1</span>', html)
        self.assertIn("No tree has been built for this selection", html)

    def test_the_selection_survives_the_next_request(self):
        """The session serializes to JSON and integer dict keys come back as strings, so a
        selection keyed on the experiment id would be written on the POST and missed on every
        request after -- which reads as "the menu does not stick" and no single-request test
        can see it."""
        self._post(["1", "2"])

        self._get()   # a request in between, so the round trip through the session is real
        response = self._get()

        self.assertIn('<span id="phylo-population-count">2</span>', response.content.decode())

    def test_switching_to_a_cached_selection_does_not_rebuild(self):
        self._post(["1"])
        built_at = util.get_tree(self.experiment.id, ["1"], True).built

        self._post(self.all_populations)               # away
        self._post(["1"])                       # and back

        self.assertEqual(built_at, util.get_tree(self.experiment.id, ["1"], True).built)

    def test_pressing_the_button_on_the_displayed_selection_regenerates(self):
        """The other half of that rule, and what makes one button mean both things: switching
        is instant when the answer is cached, and pressing it where you are rebuilds."""
        self._post(["1"])
        tree = util.get_tree(self.experiment.id, ["1"], True)

        response = self.client.post(
            "%s?experiment_id=%s" % (PAGE, self.experiment.id),
            {"population_names": ["1"], "include_mixed": "1",
             "displayed_key": tree.selection_key})

        self.assertEqual(302, response.status_code)
        self.assertNotEqual(tree.pk, util.get_tree(self.experiment.id, ["1"], True).pk)

    def test_a_deleted_ale_drops_out_of_a_stored_selection(self):
        """A session outlives the rows it names. Without the intersection a selection could
        name only ALEs that no longer exist, and the tree would be the synthetic ancestor
        alone."""
        self._post(["1", "2"])
        self.other_ale.delete()

        available = selection.available_populations(self.experiment.id)
        response = self._get()
        request = response.wsgi_request

        self.assertEqual((["1"], True, []),
                         selection.get_selection(request, self.experiment.id, available))

    # --- treatments ----------------------------------------------------------------------

    def test_no_treatment_leaves_the_key_it_always_was(self):
        """The upgrade must not orphan every cached tree: with no treatments chosen the key
        is the two-part one older rows were stored under."""
        key = selection.selection_key(self.all_populations, True)
        self.assertEqual(key, selection.selection_key(self.all_populations, True, []))
        self.assertEqual(key, selection.selection_key(self.all_populations, True, ()))
        self.assertEqual(key, self.tree.selection_key)
        self.assertNotEqual(key, selection.selection_key(self.all_populations, True, ["g"]))
        self.assertEqual(selection.selection_key(["1"], True, ["b", "a"]),
                         selection.selection_key(["1"], True, ["a", "b"]))

    def test_a_treatment_narrows_the_tips_and_is_part_of_the_question(self):
        for sample in (self.a, self.b):
            sample.treatment = "glucose"
            sample.save(update_fields=["treatment"])
        self.c.treatment = "lactose"
        self.c.save(update_fields=["treatment"])

        tree = util.rebuild_phylogeny(self.experiment.id, population_names=["1"],
                                      treatments=["glucose"])
        self.assertEqual(2, tree.n_taxa)
        self.assertEqual(["glucose"], tree.treatments)
        self.assertIsNotNone(util.get_tree(self.experiment.id, ["1"], True, ["glucose"]))
        self.assertIsNone(util.get_tree(self.experiment.id, ["1"], True))
        self.assertEqual([{"label": "glucose", "samples": 2}, {"label": "lactose", "samples": 1}],
                         selection.available_treatments(self.experiment.id))

    def test_the_page_offers_the_treatments_and_remembers_the_choice(self):
        # The script names the menu's id whether or not it is drawn; the markup is what is
        # absent on an experiment whose samples carry no treatment.
        self.assertNotIn('id="phylo-treatment-list"', self._get().content.decode())
        self.a.treatment = "glucose"
        self.a.save(update_fields=["treatment"])
        body = self._get().content.decode()
        self.assertIn('id="phylo-treatment-list"', body)
        self.assertIn('data-treatment="glucose"', body)

        response = self.client.post(
            "%s?experiment_id=%s" % (PAGE, self.experiment.id),
            {"population_names": ["1", "2"], "include_mixed": "1",
             "treatment_names": ["glucose", "nonsense"]})
        self.assertEqual(302, response.status_code)
        tree = util.get_tree(self.experiment.id, ["1", "2"], True, ["glucose"])
        self.assertIsNotNone(tree)
        self.assertEqual(1, tree.n_taxa)
        response = self._get()
        available = selection.available_populations(self.experiment.id)
        self.assertEqual((["1", "2"], True, ["glucose"]),
                         selection.get_selection(response.wsgi_request, self.experiment.id,
                                                 available))
        self.assertIn('data-treatment="glucose" class="active"', response.content.decode())

    # --- who may build -----------------------------------------------------------------------

    def test_a_reader_without_write_access_can_build_their_own_selection(self):
        """The one permission change here, and the guard for it.

        This POST used to ask `can_edit_experiment`, because it rewrote the single tree
        everybody shared. What it writes now is a row keyed by a selection this reader made,
        which changes nobody else's page -- so it is a rebuild in the sense the experiment lock
        already exempts, and gating it would leave a reader unable to change a menu that is
        their own.
        """
        from mutint_experiment.models import ProjectAccess
        from mutint_experiment.roles import ROLE_READ

        reader = User.objects.create(username="reader", email="r@e.com", is_active=True)
        ProjectAccess.objects.create(project=self.experiment.project, user=reader,
                                     role=ROLE_READ)
        self.client.force_login(reader)

        response = self._post(["2"])

        self.assertEqual(302, response.status_code)
        self.assertIsNotNone(util.get_tree(self.experiment.id, ["2"], True))

    def test_a_lock_does_not_stop_a_reader_building_one(self):
        """A lock guards the dataset, and a cached tree is not the dataset. Derived-data
        rebuilds are exempt from it by design; this is one."""
        self.experiment.lock(self.owner)

        response = self._post(["2"])

        self.assertEqual(302, response.status_code)
        self.assertIsNotNone(util.get_tree(self.experiment.id, ["2"], True))

    # --- the branch endpoint ---------------------------------------------------------------

    def test_branches_answer_for_the_readers_own_selection(self):
        self._post(["1"])
        tree = util.get_tree(self.experiment.id, ["1"], True)
        node = next(name for name, ids in tree.branch_mutations.items() if ids)

        response = self.client.get("%sbranch/%s" % (PAGE, node),
                                   {"experiment_id": self.experiment.id})

        self.assertEqual(200, response.status_code)
        self.assertEqual([node], response.json()["nodes"])

    def test_several_branches_merge_into_one_deduplicated_table(self):
        self._post(["1"])
        tree = util.get_tree(self.experiment.id, ["1"], True)
        carrying = [name for name, ids in tree.branch_mutations.items() if ids][:2]
        self.assertEqual(2, len(carrying), "need two branches carrying mutations")
        expected = len({mid for name in carrying for mid in tree.branch_mutations[name]})

        response = self.client.get("%sbranch/%s" % (PAGE, ",".join(carrying)),
                                   {"experiment_id": self.experiment.id})

        payload = response.json()
        self.assertEqual(carrying, payload["nodes"])
        self.assertEqual(expected, payload["count"])
        self.assertEqual(1, payload["html"].count("<tbody>"), "one merged table, not two")

    def test_branches_are_a_404_once_the_tree_is_discarded(self):
        """Not a 409. A tree inferred from mutations that have since moved is not shown behind
        a warning any more -- it is gone, and the honest answer is that there is no tree."""
        self._post(["1"])
        request_rebuild(self.experiment.id, reason="test")
        run_rebuilds(self.experiment.id)

        response = self.client.get("%sbranch/n1" % PAGE,
                                   {"experiment_id": self.experiment.id})

        self.assertEqual(404, response.status_code)
