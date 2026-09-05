"""Fitch maximum parsimony over binary characters, packed into bitmasks.

Each character is one mutation: a sample either carries it (derived), does not (ancestral),
or we cannot tell (ambiguous). Fitch's algorithm carries a *set* of possible states up the
tree -- intersect the children's sets, and if the intersection is empty take the union and
charge one step. The number of steps is the parsimony score.

With only two states a state set needs two bits, so a node's whole state assignment across
every site fits in two Python ints (which are arbitrary-precision). One ``&`` then intersects
all sites at once, and ``bin(x).count("1")`` counts the steps. Scoring a tree over 1000 sites
takes ~6 microseconds, which is what lets the search try thousands of rearrangements.

**Why not Bio.Phylo.TreeConstruction.** Biopython scores ``N`` as a fifth character state
rather than as ambiguity -- on ``((A,B),(C,D))`` the column ``AANN`` scores 1 where it should
score 0, so samples that merely share missing data get pulled together as though they shared
a derived allele. The obvious fix, a ``ParsimonyScorer`` cost matrix giving ``N`` zero cost,
is worse: Sankoff may then label *internal* nodes ``N`` and route every change through them,
so every column scores 0. Ambiguity has to be a wildcard at the tips only, which that API
cannot express.

Here it is, and correctly: an ambiguous tip sets *both* bits, so it is compatible with either
state and never forces a step, while internal sets are only ever computed by intersect/union
-- never assigned -- so nothing can absorb changes for free.

Biopython is still used, but only to serialize Newick (see ``to_newick``).

Trees are plain nested tuples of leaf names, ``(left, right)``, with a leaf being a string.
The root is a tuple of two or three children (three when unrooted).
"""

import itertools

ANCESTRAL = 0
DERIVED = 1
AMBIGUOUS = None


def pack(states):
    """``[0|1|None, ...]`` over sites -> ``(has0, has1)`` bitmasks.

    Bit *i* of ``has0`` is set when state 0 is possible at site *i*. An ambiguous state sets
    the bit in *both* masks -- that is the whole of how missing data is handled.
    """
    has0 = has1 = 0
    for i, state in enumerate(states):
        if state == DERIVED:
            has1 |= 1 << i
        elif state == ANCESTRAL:
            has0 |= 1 << i
        else:
            has0 |= 1 << i
            has1 |= 1 << i
    return has0, has1


def _popcount(value):
    # int.bit_count() is Python 3.10+; this suite runs 3.9.
    return bin(value).count("1")


def _children(node):
    """The children of an internal node, or () for a leaf."""
    return () if isinstance(node, str) else tuple(node)


def iter_clades(node):
    """Yield every subtree, deepest first."""
    for child in _children(node):
        for clade in iter_clades(child):
            yield clade
    yield node


def leaves(node):
    if isinstance(node, str):
        return [node]
    found = []
    for child in _children(node):
        found.extend(leaves(child))
    return found


def down_pass(node, packed, mask):
    """Fitch bottom-up pass.

    Returns ``(sets, steps)`` where ``sets`` maps each subtree to its ``(has0, has1)``.
    Every site is processed simultaneously by the bitwise operations below.
    """
    sets = {}
    steps = 0

    def visit(current):
        nonlocal steps
        children = _children(current)
        if not children:
            sets[id(current)] = packed[current]
            return packed[current]

        acc0, acc1 = visit(children[0])
        for child in children[1:]:
            b0, b1 = visit(child)
            i0, i1 = acc0 & b0, acc1 & b1
            empty = ~(i0 | i1) & mask          # sites where the state sets are disjoint
            steps += _popcount(empty)          # one step at each -- all sites at once
            acc0 = i0 | (empty & (acc0 | b0))  # fall back to the union there
            acc1 = i1 | (empty & (acc1 | b1))
        sets[id(current)] = (acc0, acc1)
        return acc0, acc1

    visit(node)
    return sets, steps


def score(node, packed, nsites):
    """Parsimony score (number of steps) of ``node``."""
    return down_pass(node, packed, (1 << nsites) - 1)[1]


def up_pass(node, packed, nsites):
    """Resolve every node to a definite state and return the mutations on each branch.

    Returns ``{child_node: [site_index, ...]}`` -- the sites at which a node differs from its
    parent, which is exactly the set of mutations that occurred on the branch above it. The
    root is resolved to all-ancestral, which is what makes those differences read as
    *gains* of a derived allele in the direction of evolution.
    """
    mask = (1 << nsites) - 1
    sets, _ = down_pass(node, packed, mask)

    resolved = {}
    branch_sites = {}

    def assign(current, parent_state):
        has0, has1 = sets[id(current)]
        # Prefer the parent's state wherever this node's set allows it, so a change is only
        # recorded when the data actually force one.
        keep_parent = (has1 & parent_state) | (has0 & ~parent_state & mask)
        state = (parent_state & keep_parent) | (has1 & ~keep_parent & mask)
        state &= mask
        resolved[id(current)] = state

        changed = (state ^ parent_state) & mask
        if changed:
            branch_sites[current] = [i for i in range(nsites) if changed >> i & 1]

        for child in _children(current):
            assign(child, state)

    assign(node, 0)  # root is all-ancestral
    return branch_sites


# ---------------------------------------------------------------------------
# tree search
# ---------------------------------------------------------------------------

def _replace(node, target, replacement):
    """Rebuild ``node`` with ``target`` (matched by identity) swapped for ``replacement``."""
    if node is target:
        return replacement
    if isinstance(node, str):
        return node
    return tuple(_replace(child, target, replacement) for child in node)


def _stepwise_addition(names, packed, nsites):
    """Build a starting tree by adding taxa one at a time at their cheapest attachment."""
    if len(names) < 3:
        return tuple(names)

    tree = (names[0], names[1], names[2]) if len(names) >= 3 else tuple(names)
    for name in names[3:]:
        best, best_score = None, None
        for subtree in list(iter_clades(tree)):
            candidate = _replace(tree, subtree, (subtree, name))
            value = score(candidate, packed, nsites)
            if best_score is None or value < best_score:
                best, best_score = candidate, value
        tree = best
    return tree


def _nni_neighbours(tree):
    """Nearest-neighbour interchanges: for each internal edge, the two alternative pairings."""
    neighbours = []
    for clade in iter_clades(tree):
        children = _children(clade)
        if len(children) != 2:
            continue
        left, right = children
        for parent, other in ((left, right), (right, left)):
            sub = _children(parent)
            if len(sub) != 2:
                continue
            a, b = sub
            neighbours.append(_replace(tree, clade, ((a, other), b)))
            neighbours.append(_replace(tree, clade, ((b, other), a)))
    return neighbours


def search(names, packed, nsites, max_rounds=200):
    """Stepwise addition followed by an NNI hill-climb. Returns ``(tree, score)``."""
    if len(names) == 1:
        return names[0], 0
    if len(names) == 2:
        tree = tuple(names)
        return tree, score(tree, packed, nsites)

    tree = _stepwise_addition(list(names), packed, nsites)
    best = score(tree, packed, nsites)

    for _ in range(max_rounds):
        improved = False
        for candidate in _nni_neighbours(tree):
            value = score(candidate, packed, nsites)
            if value < best:
                tree, best, improved = candidate, value, True
        if not improved:
            break
    return tree, best


def reroot(tree, outgroup):
    """Re-hang an unrooted tree so ``outgroup`` (a leaf) is one child of the root.

    The search returns an unrooted topology, where "the root" is just wherever the recursion
    started. The up pass resolves the root to all-ancestral, so unless the ancestor really is
    at the root a shared mutation is reported as a gain on one branch *and a reversal on the
    ancestor's own branch*. Rerooting here is what makes branch mutations read as gains in
    the direction of evolution.
    """
    from collections import defaultdict

    adjacency = defaultdict(list)

    def key_of(node):
        return node if isinstance(node, str) else ("internal", id(node))

    def walk(node, parent_key):
        key = key_of(node)
        if parent_key is not None:
            adjacency[key].append(parent_key)
            adjacency[parent_key].append(key)
        for child in _children(node):
            walk(child, key)

    walk(tree, None)
    if outgroup not in adjacency:
        return tree

    def build(key, parent):
        kids = [k for k in adjacency[key] if k != parent]
        if not kids:
            return key
        if len(kids) == 1:
            return build(kids[0], key)
        return tuple(build(k, key) for k in kids)

    neighbour = adjacency[outgroup][0]
    return (outgroup, build(neighbour, outgroup))


# ---------------------------------------------------------------------------
# Newick
# ---------------------------------------------------------------------------

def to_newick(tree, branch_lengths=None, labels=None):
    """Serialize to Newick. Returns ``(newick, names)``.

    ``names`` maps each node object to the name printed for it, so branch data keyed by node
    (as ``up_pass`` returns) can be re-keyed to what the viewer will report on click. Internal
    nodes are named ``n1``, ``n2``, ... which is what makes every branch addressable -- a
    click handler gets the child node's name and that identifies the branch above it.

    One function assigns both the names and the text, deliberately: two traversals with two
    counters can drift apart, and the symptom would be a branch panel showing another
    branch's mutations.
    """
    branch_lengths = branch_lengths or {}
    labels = labels or {}
    names = {}
    counter = [0]

    def render(node):
        if isinstance(node, str):
            names[node] = labels.get(node, node)
            return "%s%s" % (names[node], suffix(node))
        inner = ",".join(render(child) for child in _children(node))
        counter[0] += 1
        names[node] = "n%d" % counter[0]
        return "(%s)%s%s" % (inner, names[node], suffix(node))

    def suffix(node):
        length = branch_lengths.get(node)
        return "" if length is None else ":%d" % length

    text = render(tree) + ";"
    return text, names
