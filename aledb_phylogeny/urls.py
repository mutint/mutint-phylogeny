from django.urls import re_path

import aledb_phylogeny.views


urlpatterns = [
    re_path(r'^$', aledb_phylogeny.views.phylogeny, name='phylogeny'),
    # [^/]+ rather than a character class of "safe" characters. A tip is named after its
    # sample, and a sample imported from a file whose name is not A-F-I-R takes that filename
    # as its label -- so real tips are called things like "Ara-1_500gen_762B" and "Ara+1_2K".
    # Only Newick's own metacharacters are stripped when the tree is built, so hyphens, plus
    # signs and dots all reach this URL, and a narrower pattern 404s every terminal branch
    # while internal ones (n1, n2, ...) keep working. The value is only ever used as a
    # dictionary key, never in a query or a path, so anything but "/" is safe here.
    re_path(r'^branch/(?P<node>[^/]+)$', aledb_phylogeny.views.branch,
            name='phylogeny_branch'),
    re_path(r'^download/(?P<what>genotypes|fasta|tree|key)$', aledb_phylogeny.views.download,
            name='phylogeny_download'),
]
