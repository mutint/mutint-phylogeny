# mutint-phylogeny-example

Load with `./mutint load_example mutint-phylogeny-example`, then open **Phylogeny** for the
experiment, press *Select all* on the **ALEs** menu, and press *Build tree*.

**Select all matters here.** The page opens on one ALE, because a tree across independent
lineages is usually a star and the nesting worth reading is within a lineage. This dataset is
the exception it was built to be: its six lineages are arranged into real clades, and that is
only visible with all six selected. Opening it on ALE 1 alone draws that lineage's two samples
and nothing else &mdash; 2 taxa, 6 sites, 5 steps. Everything below describes the six-lineage
tree.

Six ALE lineages against the 6000 bp synthetic genome, arranged in **two nested clades** so the
tree has a real topology. `mutint-fixation`'s two lineages would draw a star, which demonstrates
nothing.

## The samples

| sample | ALE | flask | kind |
|---|---|---|---|
| `1-500-1-1` | 1 | 500 | **population** (`-p`) |
| `1-2000-1-1` | 1 | 2000 | clonal |
| `2-2000-1-1` | 2 | 2000 | clonal |
| `3-2000-1-1` | 3 | 2000 | clonal |
| `4-2000-1-1` | 4 | 2000 | clonal |
| `5-2000-1-1` | 5 | 2000 | clonal |
| `6-2000-1-1` | 6 | 2000 | clonal |

Seven samples become seven tips — **one tip per sequenced sample**, as `gdtools PHYLOGENY` does.

The tree is rooted on a synthetic all-ancestral state standing for the reference genome.
That ancestor is **not drawn**: it roots the tree and is then pruned, so every tip shown is a
real sample. The branch it rooted remains, and carries the mutations shared by all seven.

The downloadable alignment still has **eight** rows: the ancestor is a genotype like any other
there, and `gdtools PHYLOGENY` includes it too when it is given one. Only the drawing omits it.

## The mutations, and which branch each one marks

| mutation | position | gene | present in | marks |
|---|---:|---|---|---|
| `m_all` | 150 | thrA | all seven | the branch to all evolved samples |
| `m_X` | 1200 | araJ | ALE 1, 2, 3 | clade **X** |
| `m_X12` | 2200 | divB | ALE 1, 2 | inside X |
| `m_ALE1` | 1800 | divA | both ALE 1 samples | ALE 1's own lineage |
| `p_ALE1` | 2550 | splA | `1-2000-1-1` only | arose after flask 500 |
| `poly` | 3050 | splB | `1-500-1-1` at **frequency 0.6** | nothing — see below |
| `m_Y` | 600 | thrB | ALE 4, 5, 6 | clade **Y** |
| `m_Y45` | 5450 | ovlA | ALE 4, 5 | inside Y |
| `p_ALE2` … `p_ALE6` | various | | one sample each | that sample's own branch |

## The expected answer

**13 character sites, 12 steps**, and this topology:

```
(                                                            <- stem: carries m_all
  (((1-500-1-1, 1-2000-1-1), 2-2000-1-1), 3-2000-1-1),       <- clade X
  ((4-2000-1-1, 5-2000-1-1), 6-2000-1-1)                     <- clade Y
)
```

Every mutation arises exactly once — there is no homoplasy — so each internal branch carries
precisely the mutation named above, and clicking it lists that mutation and no other.

**13 sites but only 12 steps, and that is the point of `poly`.** It sits at frequency 0.6 in the
one sample that has it, so that cell is *ambiguous*, and every other sample is ancestral. A
column of all-ancestral plus one unknown costs nothing. Biopython's `ParsimonyScorer` would
score it 1, because it treats the ambiguous state as a fifth character state rather than as
missing data — which is exactly why `mutint_phylogeny/parsimony.py` exists. If this dataset ever
reports **13 steps**, ambiguity handling has regressed.

`poly` also means the two ALE 1 samples are joined by `m_ALE1` alone. Without it they would be
equally happy either side of `2-2000-1-1`, and the topology would not be unique.

## Untick *Include population samples*

`1-500-1-1` leaves the tree, and `poly` goes with it — no remaining sample carries that
mutation, so its column disappears too. (Columns are the mutations observed in the *included*
samples, which is how `gdtools PHYLOGENY` behaves: its master list is the merge of the `.gd`
files it was actually given.) `m_ALE1` stays, since `1-2000-1-1` still carries it, but it is now
a private mutation of that one sample rather than the marker joining two.

The answer becomes **12 sites, 12 steps** over six tips, and clade X reads
`((1-2000-1-1, 2-2000-1-1), 3-2000-1-1)`:

```
(
  ((1-2000-1-1, 2-2000-1-1), 3-2000-1-1),
  ((4-2000-1-1, 5-2000-1-1), 6-2000-1-1)
)
```

The step count does not drop even though a sample left, because the step `poly` never
contributed was zero to begin with.
