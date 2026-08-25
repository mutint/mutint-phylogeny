"""The character matrix, against breseq's encoding rules.

Run with ``./mutint test aledb_phylogeny``.
"""

import os
import tempfile

from django.test import TestCase, override_settings

from aledb_common.store import REFERENCE_FASTA, ensure_dir, experiment_reference_dir
from aledb_experiment.models import (AleExperiment, AleId, Flask, FreezerBox, Instrument,
                                     Isolate, Media, TechnicalReplicate)
from aledb_seq.models import (Mutation, ObservedMutation, ResequencingExperiment,
                              UnassignedMissingCoverageEvidence)

from aledb_phylogeny import genotypes, parsimony

A, D, N = parsimony.ANCESTRAL, parsimony.DERIVED, parsimony.AMBIGUOUS

# SYN001 positions 1-10 for the reference written by _write_reference.
REFERENCE = "ACGTACGTAC"


class MatrixTestCase(TestCase):

    def setUp(self):
        self.media = Media.objects.create()
        self.instrument = Instrument.objects.create()
        self.experiment = AleExperiment.objects.create(instrument=self.instrument)
        self.freezer_box = FreezerBox.objects.create()
        self.ale = AleId.objects.create(ale_experiment=self.experiment, ale_id=1)

    # ---- helpers -------------------------------------------------------

    def _sample(self, flask_number, isolate_number=1, is_population=False):
        flask, _ = Flask.objects.get_or_create(ale_id=self.ale, media=self.media,
                                               flask_number=flask_number)
        isolate = Isolate.objects.create(flask=flask, isolate_number=isolate_number,
                                         is_population=is_population,
                                         freezer_box=self.freezer_box)
        tech_rep = TechnicalReplicate.objects.create(isolate=isolate)
        return ResequencingExperiment.objects.create(tech_rep=tech_rep)

    def _mutation(self, position, new_seq="T", mutation_type="SNP", gene="geneA",
                  feature_length=None):
        return Mutation.objects.create(
            ale_experiment=self.experiment, mutation_type=mutation_type,
            position=position, sequence_change=new_seq, gene=gene,
            feature_length=feature_length, reseq_reference="SYN001",
            gd_data={"new_seq": new_seq} if mutation_type == "SNP" else {})

    def _observe(self, sample, mutation, frequency=1):
        return ObservedMutation.objects.create(sequencing_experiment=sample,
                                               mutation=mutation, present=True,
                                               frequency=frequency)

    def _write_reference(self, directory):
        path = os.path.join(ensure_dir(experiment_reference_dir(self.experiment.ale_id)),
                            REFERENCE_FASTA)
        with open(path, "w") as handle:
            handle.write(">SYN001 synthetic\n%s\n" % REFERENCE)

    def _matrix(self, **kwargs):
        return genotypes.build_matrix(self.experiment.ale_id, **kwargs)

    # ---- the encoding table -------------------------------------------

    def test_fixed_snp_is_derived_and_renders_new_seq(self):
        sample = self._sample(1)
        self._observe(sample, self._mutation(3, new_seq="A"))
        matrix = self._matrix()
        self.assertEqual([D], matrix["states"]["S1"])
        self.assertEqual("A", matrix["chars"]["S1"])

    def test_absent_snp_is_ancestral_and_renders_the_reference_base(self):
        with tempfile.TemporaryDirectory() as store:
            with override_settings(ALEDB_STORE_DIR=store):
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

    def test_missing_coverage_is_ambiguous(self):
        carrier = self._sample(1)
        uncovered = self._sample(2)
        self._observe(carrier, self._mutation(3))
        UnassignedMissingCoverageEvidence.objects.create(
            seq_id="SYN001", start="1", end="10", sequencing_experiment=uncovered)
        matrix = self._matrix()
        self.assertEqual([N], matrix["states"]["S2"],
                         "a position with no coverage cannot be called either way")
        self.assertEqual("N", matrix["chars"]["S2"])

    def test_missing_coverage_outside_the_region_is_not_ambiguous(self):
        """Guards the CharField cast: as strings, "100" < "9" and the range is wrong."""
        carrier = self._sample(1)
        covered = self._sample(2)
        self._observe(carrier, self._mutation(9))
        UnassignedMissingCoverageEvidence.objects.create(
            seq_id="SYN001", start="1", end="8", sequencing_experiment=covered)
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
            with override_settings(ALEDB_STORE_DIR=store):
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
        """ALEdb's dedup key includes `gene`; breseq's identity does not.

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

    def test_population_samples_can_be_excluded(self):
        clone = self._sample(1)
        population = self._sample(2, is_population=True)
        shared = self._mutation(3)
        self._observe(clone, shared)
        self._observe(population, shared)

        self.assertEqual(3, len(self._matrix()["taxa"]))               # ancestor + 2
        excluded = self._matrix(include_populations=False)
        self.assertEqual(2, len(excluded["taxa"]))                     # ancestor + 1

    def test_excluding_a_sample_drops_the_columns_only_it_carried(self):
        """gdtools merges only the .gd files it is given, so a dropped sample takes its
        private mutations with it rather than leaving a constant column behind."""
        clone = self._sample(1)
        population = self._sample(2, is_population=True)
        self._observe(clone, self._mutation(3))
        self._observe(population, self._mutation(5))

        self.assertEqual(2, len(self._matrix()["columns"]))
        self.assertEqual(1, len(self._matrix(include_populations=False)["columns"]))

    def test_taxa_are_newick_safe_placeholders(self):
        self._observe(self._sample(1), self._mutation(3))
        matrix = self._matrix()
        for taxon in matrix["taxa"]:
            for character in ",():;'":
                self.assertNotIn(character, taxon)
        self.assertIn("S1", matrix["labels"])


class PhylipTestCase(TestCase):

    def setUp(self):
        self.media = Media.objects.create()
        self.instrument = Instrument.objects.create()
        self.experiment = AleExperiment.objects.create(instrument=self.instrument)
        self.freezer_box = FreezerBox.objects.create()
        self.ale = AleId.objects.create(ale_experiment=self.experiment, ale_id=1)
        flask = Flask.objects.create(ale_id=self.ale, media=self.media, flask_number=1)
        isolate = Isolate.objects.create(flask=flask, isolate_number=1, is_population=False,
                                         freezer_box=self.freezer_box)
        tech_rep = TechnicalReplicate.objects.create(isolate=isolate)
        self.sample = ResequencingExperiment.objects.create(tech_rep=tech_rep)
        mutation = Mutation.objects.create(
            ale_experiment=self.experiment, mutation_type="SNP", position=3,
            sequence_change="T", gene="geneA", reseq_reference="SYN001",
            gd_data={"new_seq": "T"})
        ObservedMutation.objects.create(sequencing_experiment=self.sample,
                                        mutation=mutation, present=True, frequency=1)

    def test_header_is_taxon_count_then_site_count(self):
        matrix = genotypes.build_matrix(self.experiment.ale_id)
        first_line = genotypes.to_phylip(matrix).splitlines()[0]
        self.assertEqual("2 1", first_line, "ancestor + one sample, one site")

    def test_names_are_padded_to_ten_columns(self):
        matrix = genotypes.build_matrix(self.experiment.ale_id)
        for line in genotypes.to_phylip(matrix).splitlines()[1:]:
            self.assertEqual(10, len(line) - len(line[10:]))

    def test_fasta_is_a_header_and_a_sequence_per_taxon(self):
        matrix = genotypes.build_matrix(self.experiment.ale_id)
        lines = genotypes.to_fasta(matrix).splitlines()
        self.assertEqual(2 * len(matrix["taxa"]), len(lines),
                         "no count header, unlike PHYLIP -- just >name then the sequence")
        self.assertTrue(lines[0].startswith(">"))
        self.assertEqual(len(matrix["columns"]), len(lines[1]))

    def test_fasta_headers_carry_the_sample_names_not_the_placeholders(self):
        """PHYLIP's ten-character limit is why that format uses S1/S2. FASTA has no limit, so
        the headers match the tree's tip labels and the two files can be read together."""
        matrix = genotypes.build_matrix(self.experiment.ale_id)
        headers = [line[1:] for line in genotypes.to_fasta(matrix).splitlines()
                   if line.startswith(">")]
        self.assertIn("ancestor", headers)
        self.assertEqual(set(genotypes.display_names(matrix).values()), set(headers))
        for header in headers:
            for character in " ()[],:;'":
                self.assertNotIn(character, header,
                                 "%r must survive a Newick tip label too" % header)

    def test_fasta_and_phylip_describe_the_same_alignment(self):
        matrix = genotypes.build_matrix(self.experiment.ale_id)
        fasta = genotypes.to_fasta(matrix).splitlines()
        phylip = genotypes.to_phylip(matrix).splitlines()
        self.assertEqual([line[10:] for line in phylip[1:]],
                         [line for line in fasta if not line.startswith(">")])

    def test_mutation_key_has_one_line_per_column(self):
        matrix = genotypes.build_matrix(self.experiment.ale_id)
        lines = genotypes.to_mutation_key(matrix).splitlines()
        self.assertEqual(len(matrix["columns"]), len(lines))
        self.assertTrue(lines[0].endswith("_SNP_3"), lines[0])
