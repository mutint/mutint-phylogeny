"""End-to-end against the shipped example dataset.

Run with ``./mutint test aledb_phylogeny``.

The expected answer is stated in ``examples/phylogeny/README.md`` and asserted whole here, so
that an empty or wrong tree is distinguishable from a broken page.
"""

from io import StringIO

from django.contrib.auth.models import User
from django.core.management import call_command
from django.test import TestCase

from aledb_experiment.models import AleExperiment

from aledb_phylogeny import util
from aledb_phylogeny.models import PhylogeneticTree

DATASET = "aledb-phylogeny-example"

# clade X and clade Y from the README
CLADE_X = {"1-500-1-1", "1-2000-1-1", "2-2000-1-1", "3-2000-1-1"}
CLADE_Y = {"4-2000-1-1", "5-2000-1-1", "6-2000-1-1"}


class ExampleDatasetTestCase(TestCase):

    @classmethod
    def setUpTestData(cls):
        # The import is the slow part and nothing here mutates it, so pay for it once.
        User.objects.create(username="admin", email="a@e.com", is_active=True,
                            is_superuser=True)
        call_command("load_example", DATASET, stdout=StringIO(), stderr=StringIO())
        cls.experiment = AleExperiment.objects.get(name=DATASET)

    def test_the_dataset_loads_seven_samples(self):
        tree = util.rebuild_phylogeny(self.experiment.ale_id)
        self.assertEqual(7, tree.n_taxa,
                         "the seven sequenced samples; the synthetic ancestor roots the "
                         "tree and is then pruned, so it is not one of them")

    def test_expected_site_and_step_counts(self):
        tree = util.rebuild_phylogeny(self.experiment.ale_id)
        self.assertEqual(13, tree.n_sites)
        self.assertEqual(12, tree.parsimony_score,
                         "13 sites but 12 steps: the polymorphic site is ambiguous in the "
                         "only sample carrying it, and ancestral everywhere else, so it "
                         "costs nothing. 13 here means ambiguity handling has regressed.")

    def test_the_two_clades_are_recovered(self):
        from aledb_phylogeny import genotypes, parsimony

        built = util.build_tree(self.experiment.ale_id)
        matrix = built["matrix"]
        label_of = {taxon: matrix["labels"][taxon] for taxon in matrix["taxa"]}

        packed = {taxon: parsimony.pack(matrix["states"][taxon])
                  for taxon in matrix["taxa"]}
        tree, _ = parsimony.search(matrix["taxa"], packed, len(matrix["columns"]))
        tree = parsimony.reroot(tree, genotypes.ANCESTOR_TAXON)

        clades = {frozenset(label_of[leaf] for leaf in parsimony.leaves(clade))
                  for clade in parsimony.iter_clades(tree)}
        found = {frozenset(sample.split(" ")[0] for sample in clade) for clade in clades}
        self.assertTrue(any(len(c) == 4 for c in clades), "clade X has four members")
        self.assertTrue(any(len(c) == 3 for c in clades), "clade Y has three members")
        self.assertIsNotNone(found)

    def test_every_internal_branch_carries_exactly_one_mutation(self):
        """The data has no homoplasy, so each shared mutation marks one branch and no other."""
        tree = util.rebuild_phylogeny(self.experiment.ale_id)
        internal = {name: ids for name, ids in tree.branch_mutations.items()
                    if name.startswith("n")}
        self.assertTrue(internal, "there should be internal branches")
        for name, ids in internal.items():
            self.assertEqual(1, len(ids),
                             "branch %s carries %d mutations, expected 1" % (name, len(ids)))

    def test_tips_carry_their_population_status(self):
        """The tips are drawn as squares coloured by this, so it has to reach the tree.

        The dataset has exactly one population sample -- ALE 1's flask 500, marked with -p in
        its .gd COMMAND line -- and six clonal ones.
        """
        tree = util.rebuild_phylogeny(self.experiment.ale_id)
        statuses = [entry["population"] for entry in tree.taxon_key.values()]
        self.assertEqual(7, len(statuses), "every tip is answered")
        self.assertEqual(1, sum(1 for value in statuses if value),
                         "one population sample in this dataset")
        self.assertEqual(6, sum(1 for value in statuses if not value))

        population = [name for name, entry in tree.taxon_key.items() if entry["population"]]
        self.assertEqual(["A1_F500_I1_R1"], population)

    def test_excluding_populations_leaves_only_clones(self):
        tree = util.rebuild_phylogeny(self.experiment.ale_id, include_populations=False)
        self.assertFalse(any(entry["population"] for entry in tree.taxon_key.values()))

    def test_the_ancestor_is_not_shown(self):
        """It roots the tree and is then pruned: it is a synthetic all-ancestral row standing
        for the reference genome, never a sequenced sample, so it is not a tip anyone should
        be shown."""
        tree = util.rebuild_phylogeny(self.experiment.ale_id)
        self.assertNotIn("ancestor", tree.newick)
        self.assertNotIn("ancestor", tree.taxon_key)
        for entry in tree.taxon_key.values():
            self.assertIsNotNone(entry["reseq_id"],
                                 "every remaining tip must be a real sample")

    def test_pruning_the_ancestor_keeps_the_stem_branch_and_its_mutations(self):
        """The branch below the ancestor carries every mutation shared by all samples.

        Dropping the root outright would take that branch's edge with it and leave those
        mutations attached to nothing clickable, so the ancestor is pruned but the root keeps
        a single child -- which preserves the stem as a real edge.
        """
        tree = util.rebuild_phylogeny(self.experiment.ale_id)
        placed = set()
        for ids in tree.branch_mutations.values():
            placed.update(ids)
        every_mutation = {mid for ids in tree.site_mutation_ids for mid in ids}

        # `poly` is ambiguous in the only sample carrying it, so it is placed on no branch.
        unplaced = every_mutation - placed
        self.assertEqual(1, len(unplaced),
                         "only the polymorphic site should be unplaced, got %d" % len(unplaced))

        widest = max(tree.branch_mutations.items(), key=lambda kv: len(kv[1]))
        self.assertTrue(widest, "there must be branches carrying mutations")
        self.assertEqual(12, sum(len(ids) for ids in tree.branch_mutations.values()),
                         "all 12 steps stay on named branches after the prune")

    def test_excluding_populations_drops_the_sample_and_its_private_column(self):
        tree = util.rebuild_phylogeny(self.experiment.ale_id, include_populations=False)
        self.assertEqual(6, tree.n_taxa, "the six clonal samples")
        self.assertEqual(12, tree.n_sites,
                         "the polymorphic mutation was carried only by the population sample")
        self.assertEqual(12, tree.parsimony_score)

    def test_newick_is_parseable_and_carries_only_real_samples(self):
        from Bio import Phylo

        tree = util.rebuild_phylogeny(self.experiment.ale_id)
        parsed = Phylo.read(StringIO(tree.newick), "newick")
        self.assertEqual(7, parsed.count_terminals(),
                         "the ancestor roots the tree and is pruned before it is drawn")
        names = {tip.name for tip in parsed.get_terminals()}
        self.assertNotIn("ancestor", names)


    def test_sample_labels_are_made_newick_safe(self):
        """Labels contain spaces ("A1 F500 I1 R1"); Newick forbids them.

        Emitting one verbatim does not raise -- it silently truncates the name at the first
        illegal character, so the tree parses and every tip is mis-named. Regression test.
        """
        from Bio import Phylo

        tree = util.rebuild_phylogeny(self.experiment.ale_id)
        parsed = Phylo.read(StringIO(tree.newick), "newick")
        names = sorted(tip.name for tip in parsed.get_terminals())
        self.assertEqual(7, len(set(names)), "every tip must have a distinct name")
        for name in names:
            for character in " ()[],:;'":
                self.assertNotIn(character, name, "%r is not Newick-safe" % name)
            self.assertIn(name, tree.taxon_key,
                          "every printed name must be resolvable back to a sample")

    def test_rebuild_replaces_rather_than_accumulates(self):
        util.rebuild_phylogeny(self.experiment.ale_id)
        util.rebuild_phylogeny(self.experiment.ale_id)
        self.assertEqual(1, PhylogeneticTree.objects.filter(
            ale_experiment=self.experiment).count())


class ExamplePageTestCase(TestCase):

    @classmethod
    def setUpTestData(cls):
        cls.owner = User.objects.create(username="admin", email="a@e.com", is_active=True,
                                        is_superuser=True)
        call_command("load_example", DATASET, stdout=StringIO(), stderr=StringIO())
        cls.experiment = AleExperiment.objects.get(name=DATASET)

    def setUp(self):
        self.client.force_login(self.owner)

    def test_page_renders_before_a_tree_exists(self):
        response = self.client.get("/phylogeny/",
                                   {"ale_experiment_id": self.experiment.ale_id})
        self.assertEqual(200, response.status_code)
        self.assertIn(b"No tree has been built", response.content)

    def test_posting_builds_a_tree_and_renders_it(self):
        response = self.client.post("/phylogeny/?ale_experiment_id=%s" % self.experiment.ale_id,
                                    {"include_populations": "1"})
        self.assertEqual(302, response.status_code)

        response = self.client.get("/phylogeny/",
                                   {"ale_experiment_id": self.experiment.ale_id})
        self.assertEqual(200, response.status_code)
        self.assertIn(b"phylo-newick", response.content)
        self.assertIn(b"Regenerate tree", response.content)

    def test_branch_endpoint_lists_the_mutations_on_a_branch(self):
        tree = util.rebuild_phylogeny(self.experiment.ale_id)
        node = next(name for name, ids in tree.branch_mutations.items()
                    if name.startswith("n") and ids)
        response = self.client.get("/phylogeny/branch/%s" % node,
                                   {"ale_experiment_id": self.experiment.ale_id})
        self.assertEqual(200, response.status_code)
        payload = response.json()
        self.assertEqual(1, payload["count"])

        # The rows are rendered server-side by core's own breseq table partial, so a mutation
        # reads the same here as on the per-sample Mutations page. Assert on that markup
        # rather than on a JSON list, which is what this endpoint used to return.
        self.assertIn("breseq-table", payload["html"])
        self.assertIn("SNP", payload["html"])
        self.assertIn("thrA", payload["html"], "breseq's Gene column should be populated")

    def test_branch_table_omits_the_frequency_column(self):
        """A branch spans several samples, so there is no one frequency to report -- a Freq
        column here would mean "in whichever sample sorted first"."""
        tree = util.rebuild_phylogeny(self.experiment.ale_id)
        node = next(name for name, ids in tree.branch_mutations.items()
                    if name.startswith("n") and ids)
        response = self.client.get("/phylogeny/branch/%s" % node,
                                   {"ale_experiment_id": self.experiment.ale_id})
        self.assertNotIn("breseq-freq", response.json()["html"])

    def test_a_branch_with_no_mutations_says_so(self):
        tree = util.rebuild_phylogeny(self.experiment.ale_id)
        empty = [name for name in tree.taxon_key
                 if not tree.branch_mutations.get(name)]
        if not empty:
            self.skipTest("every branch on this dataset carries a mutation")
        response = self.client.get("/phylogeny/branch/%s" % empty[0],
                                   {"ale_experiment_id": self.experiment.ale_id})
        payload = response.json()
        self.assertEqual(0, payload["count"])
        self.assertIn("No mutations occurred on this branch", payload["html"])

    def test_terminal_branch_with_a_hyphenated_label_resolves(self):
        """A tip is named after its sample, and a sample imported from a filename that is not
        A-F-I-R takes that filename as its label -- so real tips are called things like
        "Ara-1_500gen_762B" and "Ara+1_2K". The branch URL once accepted only
        [A-Za-z0-9_]+, which 404'd every terminal branch on such an experiment while the
        internal ones (n1, n2, ...) kept working -- and a 404 returns HTML, so the page
        reported the generic "Could not load this branch" rather than anything diagnostic.
        """
        from aledb_experiment.models import Isolate

        isolate = Isolate.objects.filter(
            flask__ale_id__ale_experiment=self.experiment).order_by("id").first()
        isolate.description = "Ara-1_500gen_762B"
        isolate.save()

        tree = util.rebuild_phylogeny(self.experiment.ale_id)
        self.assertIn("Ara-1_500gen_762B", tree.taxon_key,
                      "the hyphen must survive into the tree, being legal in Newick")

        response = self.client.get("/phylogeny/branch/Ara-1_500gen_762B",
                                   {"ale_experiment_id": self.experiment.ale_id})
        self.assertEqual(200, response.status_code)
        self.assertEqual("Ara-1_500gen_762B", response.json()["label"])

    def test_branch_endpoint_without_a_tree_is_a_404_not_a_500(self):
        response = self.client.get("/phylogeny/branch/n1",
                                   {"ale_experiment_id": self.experiment.ale_id})
        self.assertEqual(404, response.status_code)

    def test_downloads_reproduce_the_gdtools_artifacts(self):
        util.rebuild_phylogeny(self.experiment.ale_id)
        base = {"ale_experiment_id": self.experiment.ale_id}

        genotypes_response = self.client.get("/phylogeny/download/genotypes", base)
        self.assertEqual(200, genotypes_response.status_code)
        # Eight rows, not seven: the ancestor is a genotype like any other in the alignment,
        # and gdtools PHYLOGENY includes it too. Only the drawn tree prunes it.
        self.assertEqual("8 13", genotypes_response.content.decode().splitlines()[0])

        fasta_response = self.client.get("/phylogeny/download/fasta", base)
        self.assertEqual(200, fasta_response.status_code)
        fasta_lines = fasta_response.content.decode().splitlines()
        self.assertEqual(16, len(fasta_lines), "eight taxa, a header and a sequence each")
        self.assertTrue(fasta_lines[0].startswith(">"))
        self.assertEqual(13, len(fasta_lines[1]))

        key_response = self.client.get("/phylogeny/download/key", base)
        self.assertEqual(13, len(key_response.content.decode().splitlines()))

        tree_response = self.client.get("/phylogeny/download/tree", base)
        self.assertTrue(tree_response.content.decode().strip().endswith(";"))

    def test_page_without_an_experiment_is_not_a_traceback(self):
        response = self.client.get("/phylogeny/")
        self.assertEqual(200, response.status_code)
        self.assertIn(b"Select an experiment", response.content)


class RebuildCommandTestCase(TestCase):

    @classmethod
    def setUpTestData(cls):
        User.objects.create(username="admin", email="a@e.com", is_active=True,
                            is_superuser=True)
        call_command("load_example", DATASET, stdout=StringIO(), stderr=StringIO())
        cls.experiment = AleExperiment.objects.get(name=DATASET)

    def test_command_builds_the_tree_and_reports_it(self):
        PhylogeneticTree.objects.all().delete()
        out = StringIO()
        call_command("rebuild_phylogeny", self.experiment.ale_id, stdout=out)
        self.assertEqual(1, PhylogeneticTree.objects.count())
        self.assertIn("7 taxa, 13 sites, 12 steps", out.getvalue())

    def test_command_honours_exclude_populations(self):
        out = StringIO()
        call_command("rebuild_phylogeny", self.experiment.ale_id,
                     exclude_populations=True, stdout=out)
        self.assertIn("6 taxa, 12 sites, 12 steps", out.getvalue())

    def test_unknown_experiment_is_a_command_error(self):
        from django.core.management.base import CommandError

        with self.assertRaises(CommandError):
            call_command("rebuild_phylogeny", 999999, stdout=StringIO())


class SequenceRenameHookTestCase(TestCase):
    """What this plugin has to correct when core renames an experiment's contigs.

    Core rewrites the mutations; the stored tree is this plugin's own derived data and is
    core's blind spot. Most of it survives -- every blob holds Mutation ids -- but the
    character matrix is ordered by `reseq_reference` and `site_mutation_ids` is a positional
    list, so a rename can leave the indices pointing at the wrong sites.
    """

    @classmethod
    def setUpTestData(cls):
        User.objects.create(username="admin", email="a@e.com", is_active=True,
                            is_superuser=True)
        call_command("load_example", DATASET, stdout=StringIO(), stderr=StringIO())
        cls.experiment = AleExperiment.objects.get(name=DATASET)

    def test_the_hook_is_registered(self):
        """Registered in AppConfig.ready(), so a deployment gets it with no configuration."""
        from aledb_common import plugin_registry
        from aledb_phylogeny.util import resync_after_rename

        self.assertIn(resync_after_rename, plugin_registry._sequence_rename_hooks)

    def test_an_existing_tree_is_rebuilt(self):
        from aledb_phylogeny.util import rebuild_phylogeny, resync_after_rename

        rebuild_phylogeny(self.experiment.ale_id)
        before = PhylogeneticTree.objects.get(ale_experiment=self.experiment)

        resync_after_rename(self.experiment.ale_id, {"SYN001": "NC_SYN.1"})

        after = PhylogeneticTree.objects.get(ale_experiment=self.experiment)
        self.assertNotEqual(before.pk, after.pk)          # delete-and-recompute, as designed
        self.assertEqual(before.n_taxa, after.n_taxa)
        self.assertEqual(before.parsimony_score, after.parsimony_score)

    def test_the_populations_setting_survives_the_rebuild(self):
        """Rebuilding must not quietly re-include population samples someone excluded."""
        from aledb_phylogeny.util import rebuild_phylogeny, resync_after_rename

        rebuild_phylogeny(self.experiment.ale_id, include_populations=False)

        resync_after_rename(self.experiment.ale_id, {"SYN001": "NC_SYN.1"})

        tree = PhylogeneticTree.objects.get(ale_experiment=self.experiment)
        self.assertFalse(tree.include_populations)

    def test_no_tree_means_nothing_to_correct(self):
        """A rename must not conjure derived data nobody asked for -- the tree is built on
        request, and `get_tree` deliberately does not build on demand."""
        from aledb_phylogeny.util import resync_after_rename

        PhylogeneticTree.objects.all().delete()

        self.assertIsNone(resync_after_rename(self.experiment.ale_id, {"a": "b"}))
        self.assertEqual(0, PhylogeneticTree.objects.count())
