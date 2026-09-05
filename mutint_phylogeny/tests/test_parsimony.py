"""Unit tests for the Fitch parsimony core.

Run with ``./mutint test mutint_phylogeny`` -- ``./mutint test`` cannot reach a plugin's tests.
"""

from django.test import SimpleTestCase

from mutint_phylogeny import parsimony as P

A, D, N = P.ANCESTRAL, P.DERIVED, P.AMBIGUOUS


def _score(tree, columns):
    """Score ``tree`` over columns given as one list of states per taxon position."""
    names = sorted({name for column in columns for name in column})
    nsites = len(columns)
    packed = {name: P.pack([column[name] for column in columns]) for name in names}
    return P.score(tree, packed, nsites)


class AmbiguityTestCase(SimpleTestCase):
    """The cases Biopython's ParsimonyScorer gets wrong.

    Biopython treats the ambiguous state as a fifth character state rather than as missing
    data, so it scores `AANN` as 1 and `AATN` as 2. The obvious workaround -- a ParsimonyScorer
    cost matrix giving N zero cost -- is worse, because Sankoff may then put N at an *internal*
    node and route every change through it, scoring every column 0. These assertions are the
    reason this module exists; if they start failing, ambiguity has stopped being a tip-only
    wildcard.
    """

    tree = (("a", "b"), ("c", "d"))

    def _column(self, states):
        return dict(zip("abcd", states))

    def test_shared_derived_costs_one_step(self):
        self.assertEqual(1, _score(self.tree, [self._column([A, A, D, D])]))

    def test_conflicting_column_costs_two_steps(self):
        self.assertEqual(2, _score(self.tree, [self._column([A, D, A, D])]))

    def test_invariant_column_is_free(self):
        self.assertEqual(0, _score(self.tree, [self._column([A, A, A, A])]))

    def test_ambiguity_is_free_against_an_invariant_column(self):
        """AANN -- Biopython scores this 1."""
        self.assertEqual(0, _score(self.tree, [self._column([A, A, N, N])]))

    def test_all_ambiguous_is_free(self):
        self.assertEqual(0, _score(self.tree, [self._column([N, N, N, N])]))

    def test_ambiguity_does_not_add_a_step(self):
        """AATN -- Biopython scores this 2."""
        self.assertEqual(1, _score(self.tree, [self._column([A, A, D, N])]))

    def test_ambiguity_never_makes_a_tree_free(self):
        """Guards the cost-matrix failure mode: a real change must still cost."""
        columns = [self._column([A, D, A, D]), self._column([A, A, N, N])]
        self.assertEqual(2, _score(self.tree, columns))


class SearchTestCase(SimpleTestCase):

    def _data(self):
        # sites: 0 = clade {A,B}, 1 = clade {C,D}, 2 = A only, 3 = C only, 4 = all four
        return {
            "ancestor": [A, A, A, A, A],
            "A": [D, A, D, A, D],
            "B": [D, A, A, A, D],
            "C": [A, D, A, D, D],
            "D": [A, D, A, A, D],
        }

    def test_search_recovers_the_true_topology(self):
        states = self._data()
        packed = {name: P.pack(values) for name, values in states.items()}
        tree, score = P.search(list(states), packed, 5)
        self.assertEqual(5, score, "one step per site is the minimum for this data")
        rooted = P.reroot(tree, "ancestor")
        clades = {tuple(sorted(P.leaves(clade))) for clade in P.iter_clades(rooted)}
        self.assertIn(("A", "B"), clades)
        self.assertIn(("C", "D"), clades)

    def test_rerooting_puts_the_ancestor_at_the_root(self):
        states = self._data()
        packed = {name: P.pack(values) for name, values in states.items()}
        tree, _ = P.search(list(states), packed, 5)
        rooted = P.reroot(tree, "ancestor")
        self.assertIn("ancestor", [child for child in rooted if isinstance(child, str)])

    def test_rerooting_does_not_change_the_score(self):
        states = self._data()
        packed = {name: P.pack(values) for name, values in states.items()}
        tree, score = P.search(list(states), packed, 5)
        self.assertEqual(score, P.score(P.reroot(tree, "ancestor"), packed, 5))


class BranchMutationTestCase(SimpleTestCase):

    def test_each_mutation_lands_on_the_branch_it_marks(self):
        states = {
            "ancestor": [A, A, A, A, A],
            "A": [D, A, D, A, D],
            "B": [D, A, A, A, D],
            "C": [A, D, A, D, D],
            "D": [A, D, A, A, D],
        }
        packed = {name: P.pack(values) for name, values in states.items()}
        tree, _ = P.search(list(states), packed, 5)
        tree = P.reroot(tree, "ancestor")
        branches = P.up_pass(tree, packed, 5)

        by_clade = {tuple(sorted(P.leaves(node))): sites
                    for node, sites in branches.items()}
        self.assertEqual([4], by_clade[("A", "B", "C", "D")], "site 4 is in all four")
        self.assertEqual([0], by_clade[("A", "B")])
        self.assertEqual([1], by_clade[("C", "D")])
        self.assertEqual([2], by_clade[("A",)])
        self.assertEqual([3], by_clade[("C",)])

    def test_no_mutation_is_placed_on_the_ancestor_branch(self):
        """A reversal on the ancestor's own branch means the reroot happened too late."""
        states = {"ancestor": [A, A], "A": [D, D], "B": [D, A]}
        packed = {name: P.pack(values) for name, values in states.items()}
        tree, _ = P.search(list(states), packed, 2)
        tree = P.reroot(tree, "ancestor")
        branches = P.up_pass(tree, packed, 2)
        self.assertEqual([], branches.get("ancestor", []))


class NewickTestCase(SimpleTestCase):

    def test_names_match_what_is_printed(self):
        tree = (("a", "b"), "c")
        text, names = P.to_newick(tree)
        for node, name in names.items():
            self.assertIn(name, text)

    def test_branch_lengths_are_rendered_as_integers(self):
        tree = ("a", "b")
        text, _ = P.to_newick(tree, {"a": 3, "b": 0})
        self.assertIn("a:3", text)
        self.assertIn("b:0", text)

    def test_biopython_can_parse_the_output(self):
        """Bio.Phylo is the only Biopython we rely on, so this is the contract that matters."""
        from io import StringIO

        from Bio import Phylo

        tree = (("a", "b"), ("c", "d"))
        lengths = {clade: 1 for clade in P.iter_clades(tree)}
        lengths.pop(tree)
        text, _ = P.to_newick(tree, lengths)
        parsed = Phylo.read(StringIO(text), "newick")
        self.assertEqual(4, parsed.count_terminals())


class PackTestCase(SimpleTestCase):

    def test_ambiguous_state_sets_both_bits(self):
        """This single property is what makes ambiguity a tip-only wildcard."""
        has0, has1 = P.pack([N])
        self.assertEqual(1, has0 & 1)
        self.assertEqual(1, has1 & 1)

    def test_definite_states_set_one_bit_each(self):
        self.assertEqual((1, 0), P.pack([A]))
        self.assertEqual((0, 1), P.pack([D]))
