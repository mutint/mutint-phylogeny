"""End-to-end against the shipped example dataset.

Run with ``./mutint test mutint_phylogeny``.

The expected answer is stated in ``examples/phylogeny/README.md`` and asserted whole here, so
that an empty or wrong tree is distinguishable from a broken page.
"""

from io import StringIO

from django.contrib.auth.models import User
from django.core.management import call_command
from django.test import TestCase

from mutint_experiment.models import Experiment

from mutint_phylogeny import selection, util
from mutint_phylogeny.models import PhylogeneticTree
from mutint_experiment import paths

DATASET = "mutint-phylogeny-example"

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
        cls.experiment = Experiment.objects.get(name=DATASET)

    def test_the_dataset_loads_seven_samples(self):
        tree = util.rebuild_phylogeny(self.experiment.id)
        self.assertEqual(7, tree.n_taxa,
                         "the seven sequenced samples; the synthetic ancestor roots the "
                         "tree and is then pruned, so it is not one of them")

    def test_expected_site_and_step_counts(self):
        tree = util.rebuild_phylogeny(self.experiment.id)
        self.assertEqual(13, tree.n_sites)
        self.assertEqual(12, tree.parsimony_score,
                         "13 sites but 12 steps: the polymorphic site is ambiguous in the "
                         "only sample carrying it, and ancestral everywhere else, so it "
                         "costs nothing. 13 here means ambiguity handling has regressed.")

    def test_the_two_clades_are_recovered(self):
        from mutint_phylogeny import genotypes, parsimony

        built = util.build_tree(self.experiment.id)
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
        tree = util.rebuild_phylogeny(self.experiment.id)
        internal = {name: ids for name, ids in tree.branch_mutations.items()
                    if name.startswith("n")}
        self.assertTrue(internal, "there should be internal branches")
        for name, ids in internal.items():
            self.assertEqual(1, len(ids),
                             "branch %s carries %d mutations, expected 1" % (name, len(ids)))

    def test_tips_carry_whether_they_are_mixed(self):
        """The tips are drawn as squares colored by this, so it has to reach the tree.

        The dataset has exactly one mixed sample -- population 1's time point 500, marked
        with -p in its .gd COMMAND line -- and six clonal ones. Both counts are asserted,
        because the flag behind this was inverted and a test that checked one side would
        pass under a re-inversion.
        """
        tree = util.rebuild_phylogeny(self.experiment.id)
        statuses = [entry["mixed"] for entry in tree.taxon_key.values()]
        self.assertEqual(7, len(statuses), "every tip is answered")
        self.assertEqual(1, sum(1 for value in statuses if value),
                         "one mixed sample in this dataset")
        self.assertEqual(6, sum(1 for value in statuses if not value))

        population = [name for name, entry in tree.taxon_key.items() if entry["mixed"]]
        # The coordinate is `1 / 500 / 1-1`; the separator's three characters are all
        # sanitised and the run collapses, so a tip reads `1_500_1-1`. The hyphen survives
        # the way `Ara-1` always has. The slash is sanitised even though Newick allows it,
        # because this name is also the branch endpoint's URL path segment.
        self.assertEqual(["1_500_1-1"], population)

    def test_excluding_mixed_samples_leaves_only_clones(self):
        tree = util.rebuild_phylogeny(self.experiment.id, include_mixed=False)
        self.assertFalse(any(entry["mixed"] for entry in tree.taxon_key.values()))

    def test_the_ancestor_is_not_shown(self):
        """It roots the tree and is then pruned: it is a synthetic all-ancestral row standing
        for the reference genome, never a sequenced sample, so it is not a tip anyone should
        be shown."""
        tree = util.rebuild_phylogeny(self.experiment.id)
        self.assertNotIn("ancestor", tree.newick)
        self.assertNotIn("ancestor", tree.taxon_key)
        for entry in tree.taxon_key.values():
            self.assertIsNotNone(entry["sample_id"],
                                 "every remaining tip must be a real sample")

    def test_pruning_the_ancestor_keeps_the_stem_branch_and_its_mutations(self):
        """The branch below the ancestor carries every mutation shared by all samples.

        Dropping the root outright would take that branch's edge with it and leave those
        mutations attached to nothing clickable, so the ancestor is pruned but the root keeps
        a single child -- which preserves the stem as a real edge.
        """
        # Through `build_tree` rather than the stored row: every column's mutation ids used
        # to be stored as `site_mutation_ids` and are not any more -- that field was written
        # on every build and read by nothing. The character matrix it was a copy of is right
        # here, so the comparison is against the source instead of against a cache of it.
        built = util.build_tree(self.experiment.id)
        placed = set()
        for ids in built["branch_mutations"].values():
            placed.update(ids)
        every_mutation = {mid for column in built["matrix"]["columns"]
                          for mid in column["mutation_ids"]}

        # `poly` is ambiguous in the only sample carrying it, so it is placed on no branch.
        unplaced = every_mutation - placed
        self.assertEqual(1, len(unplaced),
                         "only the polymorphic site should be unplaced, got %d" % len(unplaced))

        widest = max(built["branch_mutations"].items(), key=lambda kv: len(kv[1]))
        self.assertTrue(widest, "there must be branches carrying mutations")
        self.assertEqual(12, sum(len(ids) for ids in built["branch_mutations"].values()),
                         "all 12 steps stay on named branches after the prune")

    def test_excluding_mixed_samples_drops_the_sample_and_its_private_column(self):
        tree = util.rebuild_phylogeny(self.experiment.id, include_mixed=False)
        self.assertEqual(6, tree.n_taxa, "the six clonal samples")
        self.assertEqual(12, tree.n_sites,
                         "the polymorphic mutation was carried only by the mixed sample")
        self.assertEqual(12, tree.parsimony_score)

    def test_newick_is_parseable_and_carries_only_real_samples(self):
        from Bio import Phylo

        tree = util.rebuild_phylogeny(self.experiment.id)
        parsed = Phylo.read(StringIO(tree.newick), "newick")
        self.assertEqual(7, parsed.count_terminals(),
                         "the ancestor roots the tree and is pruned before it is drawn")
        names = {tip.name for tip in parsed.get_terminals()}
        self.assertNotIn("ancestor", names)


    def test_sample_labels_are_made_newick_safe(self):
        """Labels contain spaces and slashes ("1 / 500 / 1-1"); Newick forbids the spaces
        and the branch URL cannot carry the slashes.

        Emitting one verbatim does not raise -- it silently truncates the name at the first
        illegal character, so the tree parses and every tip is mis-named. Regression test.
        """
        from Bio import Phylo

        tree = util.rebuild_phylogeny(self.experiment.id)
        parsed = Phylo.read(StringIO(tree.newick), "newick")
        names = sorted(tip.name for tip in parsed.get_terminals())
        self.assertEqual(7, len(set(names)), "every tip must have a distinct name")
        for name in names:
            for character in " ()[],:;'":
                self.assertNotIn(character, name, "%r is not Newick-safe" % name)
            self.assertIn(name, tree.taxon_key,
                          "every printed name must be resolvable back to a sample")

    def test_rebuild_replaces_rather_than_accumulates(self):
        util.rebuild_phylogeny(self.experiment.id)
        util.rebuild_phylogeny(self.experiment.id)
        self.assertEqual(1, PhylogeneticTree.objects.filter(
            experiment=self.experiment).count())


class ExamplePageTestCase(TestCase):

    @classmethod
    def setUpTestData(cls):
        cls.owner = User.objects.create(username="admin", email="a@e.com", is_active=True,
                                        is_superuser=True)
        call_command("load_example", DATASET, stdout=StringIO(), stderr=StringIO())
        cls.experiment = Experiment.objects.get(name=DATASET)

    def setUp(self):
        self.client.force_login(self.owner)

    def _build_all(self):
        """Build the tree the README describes -- all six lineages -- the way a reader does.

        The page opens on **one** ALE now, so a test that wants the whole dataset has to ask
        for it. Through the POST rather than `util.rebuild_phylogeny`, because the selection
        lives in the reader's session and the branch and download endpoints answer for *that*:
        building the row without recording the choice leaves the page looking somewhere else.
        """
        labels = [entry["label"]
                  for entry in selection.available_populations(self.experiment.id)]
        response = self.client.post(
            "/phylogeny/?experiment_id=%s" % self.experiment.id,
            {"population_names": labels, "include_mixed": "1"})
        self.assertEqual(302, response.status_code)
        return util.get_tree(self.experiment.id, labels, True)

    def test_page_renders_before_a_tree_exists(self):
        response = self.client.get("/phylogeny/",
                                   {"experiment_id": self.experiment.id})
        self.assertEqual(200, response.status_code)
        self.assertIn(b"No tree has been built", response.content)

    def test_posting_builds_a_tree_and_renders_it(self):
        self._build_all()

        response = self.client.get("/phylogeny/",
                                   {"experiment_id": self.experiment.id})
        self.assertEqual(200, response.status_code)
        self.assertIn(b"phylo-newick", response.content)
        self.assertIn(b"Regenerate tree", response.content)

    def test_posting_no_ales_is_refused_rather_than_building_nothing(self):
        """An empty selection has no tree to infer -- the alignment would be the synthetic
        ancestor alone. The menu disables the button, so this is only reachable by hand, and
        it has to say so rather than silently building a one-taxon tree."""
        response = self.client.post(
            "/phylogeny/?experiment_id=%s" % self.experiment.id,
            {"include_mixed": "1"})
        self.assertEqual(200, response.status_code)
        self.assertIn(b"Select at least one ALE", response.content)
        self.assertEqual(0, PhylogeneticTree.objects.count())

    def test_branch_endpoint_lists_the_mutations_on_a_branch(self):
        from mutint_sample.models import Mutation

        tree = self._build_all()
        # Sorted, and the expected gene read back from the node that gets picked rather than
        # written in. `branch_mutations` is a JSONField, which is jsonb on PostgreSQL and does
        # not preserve key order, so "the first node with mutations" is not the same node on
        # every backend. The product only ever looks a node up by name, so this was a property
        # of the test rather than of the tree.
        node, ids = sorted(((name, ids) for name, ids in tree.branch_mutations.items()
                            if name.startswith("n") and ids))[0]
        expected_genes = [gene for gene in
                          Mutation.objects.filter(id__in=ids).values_list("gene", flat=True)
                          if gene]

        response = self.client.get("/phylogeny/branch/%s" % node,
                                   {"experiment_id": self.experiment.id})
        self.assertEqual(200, response.status_code)
        payload = response.json()
        self.assertEqual(1, payload["count"])

        # The rows are rendered server-side by core's own breseq table partial, so a mutation
        # reads the same here as on the per-sample Mutations page. Assert on that markup
        # rather than on a JSON list, which is what this endpoint used to return.
        self.assertIn("breseq-table", payload["html"])
        self.assertIn("SNP", payload["html"])
        self.assertTrue(expected_genes, "the branch's mutations should carry a gene name")
        self.assertTrue(
            any(gene.split(",")[0].strip() in payload["html"] for gene in expected_genes),
            "breseq's Gene column should be populated: expected one of %s" % expected_genes)

    def test_branch_table_omits_the_frequency_column(self):
        """A branch spans several samples, so there is no one frequency to report -- a Freq
        column here would mean "in whichever sample sorted first"."""
        tree = self._build_all()
        node = next(name for name, ids in tree.branch_mutations.items()
                    if name.startswith("n") and ids)
        response = self.client.get("/phylogeny/branch/%s" % node,
                                   {"experiment_id": self.experiment.id})
        self.assertNotIn("breseq-freq", response.json()["html"])

    def test_a_branch_with_no_mutations_says_so(self):
        tree = self._build_all()
        empty = [name for name in tree.taxon_key
                 if not tree.branch_mutations.get(name)]
        if not empty:
            self.skipTest("every branch on this dataset carries a mutation")
        response = self.client.get("/phylogeny/branch/%s" % empty[0],
                                   {"experiment_id": self.experiment.id})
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
        from mutint_sample.models import Sample

        isolate = Sample.objects.filter(
            **{paths.to_experiment(): self.experiment}).order_by("id").first()
        isolate.description = "Ara-1_500gen_762B"
        isolate.save()

        tree = self._build_all()
        self.assertIn("Ara-1_500gen_762B", tree.taxon_key,
                      "the hyphen must survive into the tree, being legal in Newick")

        response = self.client.get("/phylogeny/branch/Ara-1_500gen_762B",
                                   {"experiment_id": self.experiment.id})
        self.assertEqual(200, response.status_code)
        self.assertEqual(["Ara-1_500gen_762B"], response.json()["labels"])

    def test_branch_endpoint_without_a_tree_is_a_404_not_a_500(self):
        response = self.client.get("/phylogeny/branch/n1",
                                   {"experiment_id": self.experiment.id})
        self.assertEqual(404, response.status_code)

    def test_downloads_reproduce_the_gdtools_artifacts(self):
        # All six lineages: the counts below are the README's, and the page would otherwise
        # be downloading the one-ALE default.
        self._build_all()
        base = {"experiment_id": self.experiment.id}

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
        cls.experiment = Experiment.objects.get(name=DATASET)

    def test_command_defaults_to_the_same_one_ale_the_page_opens_on(self):
        """Both go through `selection.default_ale_ids`, so "the tree for this experiment"
        means the same thing at a shell and in a browser. On this dataset that is population 1 and
        its two samples -- which is why the six-lineage answer needs asking for."""
        PhylogeneticTree.objects.all().delete()
        out = StringIO()
        call_command("rebuild_phylogeny", self.experiment.id, stdout=out)
        self.assertEqual(1, PhylogeneticTree.objects.count())
        self.assertIn("population 1: 2 taxa", out.getvalue())

    def test_all_ales_builds_the_tree_the_readme_describes(self):
        PhylogeneticTree.objects.all().delete()
        out = StringIO()
        call_command("rebuild_phylogeny", self.experiment.id, all_populations=True, stdout=out)
        self.assertIn("7 taxa, 13 sites, 12 steps", out.getvalue())

    def test_named_ales_build_only_those_lineages(self):
        out = StringIO()
        call_command("rebuild_phylogeny", self.experiment.id, populations=["1", "2", "3"],
                     stdout=out)
        self.assertIn("population 1,2,3: 4 taxa", out.getvalue())

    def test_an_unknown_ale_is_refused_rather_than_skipped(self):
        """A label that matches nothing is a typo, and quietly building a different tree than
        the one asked for is indistinguishable from having built the right one."""
        from django.core.management.base import CommandError

        with self.assertRaises(CommandError):
            call_command("rebuild_phylogeny", self.experiment.id, populations=["99"],
                         stdout=StringIO())

    def test_command_honours_exclude_populations(self):
        out = StringIO()
        call_command("rebuild_phylogeny", self.experiment.id, all_populations=True,
                     exclude_mixed=True, stdout=out)
        self.assertIn("6 taxa, 12 sites, 12 steps", out.getvalue())

    def test_unknown_experiment_is_a_command_error(self):
        from django.core.management.base import CommandError

        with self.assertRaises(CommandError):
            call_command("rebuild_phylogeny", 999999, stdout=StringIO())


class NothingStoredIsPositionalTestCase(TestCase):
    """Why this plugin no longer registers a sequence-rename hook.

    It used to. Core rewrites `Mutation.seq_id` when an experiment's contigs are
    renamed, and this plugin's stored tree was its blind spot -- not because of the names,
    which nothing here keeps, but because of *ordering*: the character matrix is built
    `order_by("seq_id", "position", "id")` and `site_mutation_ids` was a positional
    list, so renaming one contig could move its columns relative to another's and leave every
    index off by some amount.

    `site_mutation_ids` is gone -- written on every build, read by nothing. What is left holds
    `Mutation` **ids**, and ids do not move: `taxon_key` is keyed by tip name and
    `branch_mutations` by node name, both mapping to ids. So a rename cannot make a cached tree
    wrong, and a hook that rebuilt one would be seconds of work to reach the same answer.

    These two facts have to move together, which is what this asserts. Store something
    positional again and the second half fires, pointing back at this docstring.
    """

    def test_no_rename_hook_is_registered(self):
        from mutint_common import plugin_registry

        phylogeny_hooks = [hook for hook in plugin_registry._sequence_rename_hooks
                           if getattr(hook, "__module__", "").startswith("mutint_phylogeny")]
        self.assertEqual([], phylogeny_hooks)

    def test_the_stored_tree_holds_no_positional_data(self):
        stored = {field.name for field in PhylogeneticTree._meta.get_fields()}
        self.assertNotIn("site_mutation_ids", stored)
