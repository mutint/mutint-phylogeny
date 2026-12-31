from django.urls import re_path
from mutint_common.guard_registry import costly

import mutint_phylogeny.views


urlpatterns = [
    re_path(r'^$', costly(mutint_phylogeny.views.phylogeny), name='phylogeny'),
    # A comma-separated list of node names, because branches are selected in sets now. Commas
    # are safe as the separator by construction: `genotypes._NEWICK_UNSAFE` includes one, so a
    # name that reaches here has had any comma replaced, and internal nodes are n1, n2, ...
    #
    # [^/]+ rather than a character class of "safe" characters, which is the older half of this
    # decision and still holds. A tip is named after its sample, and a sample imported from a
    # file whose name is not A-F-I-R takes that filename as its label -- so real tips are
    # called things like "Ara-1_500gen_762B" and "Ara+1_2K". Only Newick's own metacharacters
    # are stripped when the tree is built, so hyphens, plus signs and dots all reach this URL,
    # and a narrower pattern 404s every terminal branch while internal ones keep working. The
    # value is only ever split and used as dictionary keys, never in a query or a path, so
    # anything but "/" is safe here.
    re_path(r'^branch/(?P<nodes>[^/]+)$', mutint_phylogeny.views.branch,
            name='phylogeny_branch'),
    re_path(r'^download/(?P<what>genotypes|fasta|tree|key)$', costly('download')(mutint_phylogeny.views.download),
            name='phylogeny_download'),
]
