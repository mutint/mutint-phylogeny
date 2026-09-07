# mutint-phylogeny

Parsimony trees over a genotype matrix, for
[MutInt](https://github.com/mutint/mutint-core), at `/phylogeny/`.

Each sample becomes a taxon and each mutation a binary site; the search is stdlib-only
(`mutint_phylogeny/parsimony.py`) and Newick serialization uses Bio.Phylo, which mutint-core
already pins. There is deliberately no `tools.txt` — PHYLIP's `dnapars` is not needed.

A built tree is **a cache, not derived data of record.** Which populations are on the tree comes
from the reader's own session, so a stored tree answers a question one person asked. When the
mutations change the plugin therefore registers a *deletion* rather than a recomputation: there
is a current answer or there is none, and "none" is the same screen as an experiment nobody has
built a tree for yet.

## Installing

```bash
git submodule add ../mutint-phylogeny mutint-phylogeny
```

MIT licensed. See [mutint-core](https://github.com/mutint/mutint-core) for the platform.
