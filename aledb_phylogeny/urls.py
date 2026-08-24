from django.urls import re_path

import aledb_phylogeny.views


urlpatterns = [
    re_path(r'^$', aledb_phylogeny.views.phylogeny, name='phylogeny'),
    re_path(r'^branch/(?P<node>[A-Za-z0-9_]+)$', aledb_phylogeny.views.branch,
            name='phylogeny_branch'),
    re_path(r'^download/(?P<what>genotypes|tree|key)$', aledb_phylogeny.views.download,
            name='phylogeny_download'),
]
