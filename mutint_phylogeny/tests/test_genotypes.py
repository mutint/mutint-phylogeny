"""The character matrix, against breseq's encoding rules.

Run with ``./mutint test mutint_phylogeny``.
"""

import os
import tempfile

from django.test import TestCase, override_settings

from mutint_common.store import REFERENCE_FASTA, ensure_dir, experiment_reference_dir
from mutint_experiment.models import Experiment, Population
from mutint_sample.tests.second_caller import SecondCallerMixin
from mutint_sample.models import (CallSet, Mutation, MutationCall, Sample,
                              UncalledRegion)

from mutint_phylogeny import genotypes, parsimony

A, D, N = parsimony.ANCESTRAL, parsimony.DERIVED, parsimony.AMBIGUOUS

# SYN001 positions 1-10 for the reference written by _write_reference.
REFERENCE = "ACGTACGTAC"


class MatrixTestCase(TestCase):

    def setUp(self):
        self.experiment = Experiment.objects.create()
        self.ale = Population.objects.create(experiment=self.experiment, name=1)

    # ---- helpers -------------------------------------------------------

    def _sample(self, time_point, label=1, is_mixed=False):
        sample = Sample.objects.create(
            population=self.ale, time_point=time_point, name=label, is_clonal=not is_mixed)
        CallSet.objects.create(sample=sample, name="breseq", caller="breseq")
        return sample

    def _mutation(self, position, new_seq="T", mutation_type="SNP", gene="geneA",
                  feature_length=None):
        return Mutation.objects.create(
            experiment=self.experiment, mutation_type=mutation_type,
            start_position=position, sequence_change=new_seq, gene=gene,
            feature_length=feature_length, seq_id="SYN001",
            supplemental_data=Mutation.genome_diff_container({"new_seq": new_seq} if mutation_type == "SNP" else {}))

    def _observe(self, sample, mutation, frequency=1):
        return MutationCall.objects.create(sample=sample,
                                               mutation=mutation, present=True,
                                               frequency=frequency)

    def _write_reference(self, directory):
        path = os.path.join(ensure_dir(experiment_reference_dir(self.experiment.id)),
                            REFERENCE_FASTA)
        with open(path, "w") as handle:
            handle.write(">SYN001 synthetic\n%s\n" % REFERENCE)

    def _matrix(self, **kwargs):
        return genotypes.build_matrix(self.experiment.id, **kwargs)

    # ---- the encoding table -------------------------------------------

    def test_fixed_snp_is_derived_and_renders_new_seq(self):
        sample = self._sample(1)
        self._observe(sample, self._mutation(3, new_seq="A"))
        matrix = self._matrix()
        self.assertEqual([D], matrix["states"]["S1"])
        self.assertEqual("A", matrix["chars"]["S1"])

    def test_absent_snp_is_ancestral_and_renders_the_reference_base(self):
        with tempfile.TemporaryDirectory() as store:
            with override_settings(MUTINT_STORE_DIR=store):
                self._write_reference(store)
                carrier = self._sample(1)
                other = self._sample(2)
                self._observe(carrier, self._mutation(3, new_seq="A"))
                matrix = self._matrix()
                # position 3 of "ACGTACGTAC" is G
                self.assertEqual("G", matrix["chars"]["S2"])
                self.assertEqual([A], matrix["states"]["S2"])
                self.assertEqual("G", matrix["chars"][genotypes.ANCESTOR_TAXON])
                self.assertIsNotNone(other)

    def test_non_snp_uses_A_and_T_rather_than_bases(self):
        carrier = self._sample(1)
        self._sample(2)
        deletion = self._mutation(3, new_seq="del 5 bp", mutation_type="DEL",
                                  feature_length=5)
        self._observe(carrier, deletion)
        matrix = self._matrix()
        self.assertEqual("T", matrix["chars"]["S1"])
        self.assertEqual("A", matrix["chars"]["S2"])

    def test_intermediate_frequency_is_ambiguous(self):
        sample = self._sample(1)
        self._observe(sample, self._mutation(3), frequency=0.6)
        matrix = self._matrix()
        self.assertEqual([N], matrix["states"]["S1"])
        self.assertEqual("N", matrix["chars"]["S1"])

    def test_a_call_just_short_of_one_is_ambiguous_not_derived(self):
        """A behavior change, pinned so it stays a decision.

        `MutationCall.frequency` was `DecimalField(max_digits=5, decimal_places=4)`, so this
        value was rounded up to 1.0000 by the column and reached `_encode` as fixed. The
        column is a float now and the value arrives whole, which is ambiguous -- the honest
        reading, and the reason the thresholds were deliberately left alone rather than given
        a tolerance to reproduce the old answer.
        """
        sample = self._sample(1)
        self._observe(sample, self._mutation(3), frequency=0.99997)
        matrix = self._matrix()
        self.assertEqual([N], matrix["states"]["S1"])
        self.assertEqual("N", matrix["chars"]["S1"])

    def test_missing_coverage_is_ambiguous(self):
        carrier = self._sample(1)
        uncovered = self._sample(2)
        self._observe(carrier, self._mutation(3))
        UncalledRegion.objects.create(
            seq_id="SYN001", start="1", end="10", sample=uncovered)
        matrix = self._matrix()
        self.assertEqual([N], matrix["states"]["S2"],
                         "a position with no coverage cannot be called either way")
        self.assertEqual("N", matrix["chars"]["S2"])

    def test_missing_coverage_outside_the_region_is_not_ambiguous(self):
        """Guards the CharField cast: as strings, "100" < "9" and the range is wrong."""
        carrier = self._sample(1)
        covered = self._sample(2)
        self._observe(carrier, self._mutation(9))
        UncalledRegion.objects.create(
            seq_id="SYN001", start="1", end="8", sample=covered)
        matrix = self._matrix()
        self.assertEqual([A], matrix["states"]["S2"])

    def test_ancestor_row_is_all_ancestral(self):
        sample = self._sample(1)
        self._observe(sample, self._mutation(3))
        self._observe(sample, self._mutation(5))
        matrix = self._matrix()
        self.assertEqual([A, A], matrix["states"][genotypes.ANCESTOR_TAXON])

    # ---- the multi-allelic question ------------------------------------

    def test_three_bases_at_one_position_give_two_two_state_columns(self):
        """new_seq is part of a SNP's identity, so alleles never share a column.

        This is why recoding to ancestral/derived loses nothing: a column's states are always
        just the reference base and one derived allele.
        """
        with tempfile.TemporaryDirectory() as store:
            with override_settings(MUTINT_STORE_DIR=store):
                self._write_reference(store)
                x = self._sample(1)
                y = self._sample(2)
                self._observe(x, self._mutation(3, new_seq="T"))
                self._observe(y, self._mutation(3, new_seq="C"))
                matrix = self._matrix()

                self.assertEqual(2, len(matrix["columns"]),
                                 "two alleles at one position are two characters")
                for column in matrix["columns"]:
                    states = {matrix["chars"][taxon][column["index"]]
                              for taxon in matrix["taxa"]}
                    self.assertEqual(2, len(states),
                                     "a column may only ever hold two states, got %s" % states)
                self.assertEqual([D, A], matrix["states"]["S1"])
                self.assertEqual([A, D], matrix["states"]["S2"])

    # ---- the annotation-drift guard ------------------------------------

    def test_rows_differing_only_in_annotation_collapse_to_one_column(self):
        """MutInt's dedup key includes `gene`; breseq's identity does not.

        Two .gd files annotating the same variant differently would otherwise produce two
        columns and count one evolutionary event twice.
        """
        first = self._sample(1)
        second = self._sample(2)
        self._observe(first, self._mutation(3, new_seq="T", gene="geneA"))
        self._observe(second, self._mutation(3, new_seq="T", gene="geneA, geneB"))
        matrix = self._matrix()
        self.assertEqual(1, len(matrix["columns"]),
                         "annotation drift must not split a character")
        self.assertEqual([D], matrix["states"]["S1"])
        self.assertEqual([D], matrix["states"]["S2"])

    def test_genuinely_different_mutations_stay_separate(self):
        first = self._sample(1)
        self._observe(first, self._mutation(3, new_seq="T"))
        self._observe(first, self._mutation(5, new_seq="T"))
        self.assertEqual(2, len(self._matrix()["columns"]))

    # ---- sample selection ----------------------------------------------

    def test_a_treatment_narrows_the_tips(self):
        glucose = self._sample(1, label="g")
        glucose.treatment = "glucose"
        glucose.save(update_fields=["treatment"])
        lactose = self._sample(1, label="l")
        lactose.treatment = "lactose"
        lactose.save(update_fields=["treatment"])
        untreated = self._sample(1, label="u")

        every = genotypes.get_samples(self.experiment.id)
        self.assertEqual({glucose.id, lactose.id, untreated.id}, {s.id for s in every})
        self.assertEqual({glucose.id, lactose.id, untreated.id},
                         {s.id for s in genotypes.get_samples(self.experiment.id, treatments=[])})
        self.assertEqual([glucose.id],
                         [s.id for s in genotypes.get_samples(self.experiment.id,
                                                              treatments=["glucose"])])
        matrix = self._matrix(treatments=["glucose", "lactose"])
        self.assertEqual(3, len(matrix["taxa"]))  # the two, plus the synthetic ancestor

    def test_population_samples_can_be_excluded(self):
        clone = self._sample(1)
        population = self._sample(2, is_mixed=True)
        shared = self._mutation(3)
        self._observe(clone, shared)
        self._observe(population, shared)

        self.assertEqual(3, len(self._matrix()["taxa"]))               # ancestor + 2
        excluded = self._matrix(include_mixed=False)
        self.assertEqual(2, len(excluded["taxa"]))                     # ancestor + 1

    def test_excluding_a_sample_drops_the_columns_only_it_carried(self):
        """gdtools merges only the .gd files it is given, so a dropped sample takes its
        private mutations with it rather than leaving a constant column behind."""
        clone = self._sample(1)
        population = self._sample(2, is_mixed=True)
        self._observe(clone, self._mutation(3))
        self._observe(population, self._mutation(5))

        self.assertEqual(2, len(self._matrix()["columns"]))
        self.assertEqual(1, len(self._matrix(include_mixed=False)["columns"]))

    def test_taxa_are_newick_safe_placeholders(self):
        self._observe(self._sample(1), self._mutation(3))
        matrix = self._matrix()
        for taxon in matrix["taxa"]:
            for character in ",():;'":
                self.assertNotIn(character, taxon)
        self.assertIn("S1", matrix["labels"])


class PhylipTestCase(TestCase):

    def setUp(self):
        self.experiment = Experiment.objects.create()
        self.ale = Population.objects.create(experiment=self.experiment, name=1)
        self.sample = Sample.objects.create(
            population=self.ale, time_point=1, name=1, is_clonal=True)
        mutation = Mutation.objects.create(
            experiment=self.experiment, mutation_type="SNP", start_position=3,
            sequence_change="T", gene="geneA", seq_id="SYN001",
            supplemental_data=Mutation.genome_diff_container({"new_seq": "T"}))
        MutationCall.objects.create(sample=self.sample,
                                        mutation=mutation, present=True, frequency=1)

    def test_header_is_taxon_count_then_site_count(self):
        matrix = genotypes.build_matrix(self.experiment.id)
        first_line = genotypes.to_phylip(matrix).splitlines()[0]
        self.assertEqual("2 1", first_line, "ancestor + one sample, one site")

    def test_names_are_padded_to_ten_columns(self):
        matrix = genotypes.build_matrix(self.experiment.id)
        for line in genotypes.to_phylip(matrix).splitlines()[1:]:
            self.assertEqual(10, len(line) - len(line[10:]))

    def test_fasta_is_a_header_and_a_sequence_per_taxon(self):
        matrix = genotypes.build_matrix(self.experiment.id)
        lines = genotypes.to_fasta(matrix).splitlines()
        self.assertEqual(2 * len(matrix["taxa"]), len(lines),
                         "no count header, unlike PHYLIP -- just >name then the sequence")
        self.assertTrue(lines[0].startswith(">"))
        self.assertEqual(len(matrix["columns"]), len(lines[1]))

    def test_fasta_headers_carry_the_sample_names_not_the_placeholders(self):
        """PHYLIP's ten-character limit is why that format uses S1/S2. FASTA has no limit, so
        the headers match the tree's tip labels and the two files can be read together."""
        matrix = genotypes.build_matrix(self.experiment.id)
        headers = [line[1:] for line in genotypes.to_fasta(matrix).splitlines()
                   if line.startswith(">")]
        self.assertIn("ancestor", headers)
        self.assertEqual(set(genotypes.display_names(matrix).values()), set(headers))
        for header in headers:
            for character in " ()[],:;'":
                self.assertNotIn(character, header,
                                 "%r must survive a Newick tip label too" % header)

    def test_fasta_and_phylip_describe_the_same_alignment(self):
        matrix = genotypes.build_matrix(self.experiment.id)
        fasta = genotypes.to_fasta(matrix).splitlines()
        phylip = genotypes.to_phylip(matrix).splitlines()
        self.assertEqual([line[10:] for line in phylip[1:]],
                         [line for line in fasta if not line.startswith(">")])

    def test_mutation_key_has_one_line_per_column(self):
        matrix = genotypes.build_matrix(self.experiment.id)
        lines = genotypes.to_mutation_key(matrix).splitlines()
        self.assertEqual(len(matrix["columns"]), len(lines))
        self.assertTrue(lines[0].endswith("_SNP_3"), lines[0])


class DisplayNameSanitisingTestCase(TestCase):
    """What a sample's label becomes when it is printed as a Newick tip.

    Two separate constraints meet on this string, and only one of them is Newick's.
    """

    def names(self, *labels):
        matrix = {"taxa": ["S%d" % index for index, _ in enumerate(labels, 1)],
                  "labels": {"S%d" % index: label
                             for index, label in enumerate(labels, 1)}}
        return list(genotypes.display_names(matrix).values())

    def test_the_coordinate_separator_collapses_to_one_underscore(self):
        """` / ` is three unsafe characters in a row. Substituting each would print
        `Ara-1___30000___763A`; the collapse is what keeps the tip readable."""
        self.assertEqual(["Ara-1_30000_763A"], self.names("Ara-1 / 30000 / 763A"))

    def test_the_slash_goes_even_though_newick_allows_it(self):
        """**Not a Newick rule.** A taxon's display name is also the path segment of
        `/phylogeny/branch/<nodes>`, which matches `[^/]+` -- so a slash in it addresses
        nothing, and every terminal branch on every experiment would 404."""
        self.assertNotIn("/", self.names("Ara-1 / 30000 / 763A")[0])

    def test_a_hyphen_survives(self):
        """`Ara-1` and `1-2` are real values, not separators."""
        self.assertEqual(["Ara-1_500_1-2"], self.names("Ara-1 / 500 / 1-2"))

    def test_a_filename_label_is_left_alone(self):
        """A sample imported from a name that says something keeps it verbatim; nothing in
        `Ara-1_500gen_762B` is unsafe."""
        self.assertEqual(["Ara-1_500gen_762B"], self.names("Ara-1_500gen_762B"))

    def test_two_samples_that_sanitise_alike_fall_back_to_the_placeholder(self):
        """Two samples really can share a description, and a Newick file with two identical
        tip names is not readable as either."""
        self.assertEqual(["a_b", "S2"], self.names("a / b", "a ( b"))


class SeveralCallersTestCase(SecondCallerMixin, TestCase):
    _sample, _mutation, _observe = (MatrixTestCase._sample, MatrixTestCase._mutation,
                                    MatrixTestCase._observe)

    def setUp(self):
        MatrixTestCase.setUp(self)
        first, second = self._sample(1, label="a"), self._sample(1, label="b")
        shared = self._mutation(3)
        self._observe(first, shared)
        self._observe(second, shared)
        self._observe(first, self._mutation(5))

    def answers(self):
        return genotypes.build_matrix(self.experiment.id)

    def test_a_sample_nobody_was_run_on_is_not_a_tip(self):
        """Its caller's results were deleted. It is unknown, not a sample with no mutations;
        one a caller was run on and found nothing in is a tip."""
        sample = Sample.objects.first()
        CallSet.objects.filter(sample=sample).delete()
        sample.mutationcall_set.all().delete()
        self.assertNotIn(sample.id, genotypes.build_matrix(self.experiment.id)["sample_ids"].values())
        CallSet.objects.create(sample=sample, name="gatk", caller="gatk")
        self.assertIn(sample.id, genotypes.build_matrix(self.experiment.id)["sample_ids"].values())

    def test_only_the_run_that_counts_says_what_was_uncovered(self):
        before = genotypes.build_matrix(self.experiment.id)["states"]
        sample = Sample.objects.first()
        CallSet.objects.create(sample=sample, name="second", caller="breseq", is_primary=False)
        for mutation in Mutation.objects.filter(experiment=self.experiment):
            UncalledRegion.objects.create(sample=sample, seq_id=mutation.seq_id, start=1,
                                          end=10 ** 7, source="second")
        self.assertEqual(before, genotypes.build_matrix(self.experiment.id)["states"])
