"""The designated ancestor is not a tip, and its mutations are not sites.

Two senses of "ancestor" meet in this app and they are not the same thing. `ANCESTOR_TAXON` is
the synthetic root standing for the *reference genome*; `AleExperiment.ancestor` is a real
sequenced sample the experiment designates. These tests are about the second, and about why
leaving it in would be worse here than anywhere else:

its own mutations are subtracted from the matrix, so its row would come out all-ANCESTRAL --
character-for-character identical to the synthetic root -- and parsimony would be handed two
indistinguishable taxa to hang off an arbitrary zero-length branch.

Subtraction also makes that synthetic root *more* honest rather than less. Its character at each
site is the reference base, which was quietly wrong wherever the real ancestor already differed
from the reference; those are exactly the sites that go.

The fixtures are built here rather than inherited from `test_genotypes.MatrixTestCase`: that
class carries its own tests, so subclassing it would re-run all of them against this file's
setUp.

Run with ``./mutint test aledb_phylogeny``.
"""

from django.test import TestCase

from aledb_experiment.models import (AleExperiment, AleId, Flask, FreezerBox, Instrument,
                                     Isolate, Media, TechnicalReplicate)
from aledb_seq.models import Mutation, ObservedMutation, ResequencingExperiment

from aledb_phylogeny import genotypes


class PhylogenyAncestorTestCase(TestCase):
    """One ALE of two samples. `ancestral` is in both; `evolved` is in one."""

    def setUp(self):
        self.media = Media.objects.create()
        self.freezer_box = FreezerBox.objects.create()
        self.experiment = AleExperiment.objects.create(
            instrument=Instrument.objects.create())
        self.ale = AleId.objects.create(ale_experiment=self.experiment, ale_id="1")

        self.ancestor = self.make_sample(flask_number=1)
        self.evolved_sample = self.make_sample(flask_number=2)

        self.ancestral = self.make_mutation(3, "A")
        self.evolved = self.make_mutation(5, "T")

        self.observe(self.ancestor, self.ancestral)
        self.observe(self.evolved_sample, self.ancestral)
        self.observe(self.evolved_sample, self.evolved)

    def make_sample(self, flask_number):
        flask, _ = Flask.objects.get_or_create(ale_id=self.ale, media=self.media,
                                               flask_number=flask_number)
        isolate = Isolate.objects.create(flask=flask, isolate_number="1",
                                         is_population=False,
                                         freezer_box=self.freezer_box)
        tech_rep = TechnicalReplicate.objects.create(isolate=isolate)
        return ResequencingExperiment.objects.create(tech_rep=tech_rep)

    def make_mutation(self, position, new_seq):
        return Mutation.objects.create(
            ale_experiment=self.experiment, mutation_type="SNP", position=position,
            sequence_change=new_seq, gene="geneA", reseq_reference="SYN001",
            gd_data={"new_seq": new_seq})

    def observe(self, sample, mutation):
        return ObservedMutation.objects.create(sequencing_experiment=sample,
                                               mutation=mutation, present=True, frequency=1)

    def matrix(self):
        return genotypes.build_matrix(self.experiment.ale_id)

    def designate(self):
        self.experiment.set_ancestor(self.ancestor)


class TestWithoutADesignation(PhylogenyAncestorTestCase):

    def test_both_samples_are_tips(self):
        self.assertEqual(len(genotypes.get_samples(self.experiment.ale_id)), 2)

    def test_the_ancestral_mutation_is_a_site(self):
        self.assertEqual(len(self.matrix()["columns"]), 2)


class TestWithADesignation(PhylogenyAncestorTestCase):

    def test_the_ancestor_is_not_a_tip(self):
        self.designate()
        samples = genotypes.get_samples(self.experiment.ale_id)
        self.assertEqual([sample.id for sample in samples], [self.evolved_sample.id])

    def test_its_mutation_is_not_a_site(self):
        """Only mutations observed in an included sample become columns, and after subtraction
        the ancestral one is observed in none."""
        self.designate()
        self.assertEqual(len(self.matrix()["columns"]), 1)

    def test_the_evolved_mutation_survives(self):
        """An over-broad exclusion would empty the matrix instead."""
        self.designate()
        self.assertEqual([column["position"] for column in self.matrix()["columns"]],
                         [self.evolved.position])

    def test_the_synthetic_root_is_still_there(self):
        """It stands for the reference, not for the designated sample, and rooting needs it."""
        self.designate()
        self.assertIn(genotypes.ANCESTOR_TAXON, self.matrix()["states"])

    def test_only_the_root_and_the_remaining_sample_are_taxa(self):
        self.designate()
        self.assertEqual(len(self.matrix()["taxa"]), 2)
