import os

from django.apps import AppConfig


class PhylogenyConfig(AppConfig):
    name = 'aledb_phylogeny'

    def ready(self):
        from django.urls import re_path, include
        from aledb_common.example_registry import register_example_dataset
        from aledb_common.plugin_registry import (
            register_plugin_urlpatterns,
            register_sequence_rename_hook,
        )
        from aledb_common.about_registry import register_about_section
        from aledb_common.nav_registry import EXPERIMENT_SECTION, register_nav_item

        register_plugin_urlpatterns([
            re_path(r'^phylogeny/', include('aledb_phylogeny.urls')),
        ])
        # url_name rather than a literal path, as aledb-compare does: nav_registry skips an
        # entry whose name will not reverse, so a half-installed plugin cannot leave a dead
        # link, and it avoids the APPEND_SLASH redirect a bare '/phylogeny' would rely on.
        register_nav_item('Phylogeny', url_name='phylogeny', section=EXPERIMENT_SECTION)
        register_about_section(self, name='aledb-phylogeny',
                               template='about/sections/aledb_phylogeny.html')

        # No register_post_experiment_hook: the tree is built on request, not on import.
        # No register_export_handler either -- this plugin derives no new mutation type, it
        # rearranges the ones already there.
        #
        # A rename hook, though, because the matrix is ordered by `reseq_reference` and
        # `site_mutation_ids` is a positional list: renaming a contig can move columns and
        # leave the stored indices pointing at the wrong sites. Unlike the post-experiment
        # hook this one isolates failures, so rebuilding here cannot fail someone's upload.
        from aledb_phylogeny.util import resync_after_rename

        register_sequence_rename_hook(resync_after_rename)

        # A tree needs lineages that share some mutations and not others. fixation's two ALEs
        # would draw a star, which demonstrates nothing. See examples/phylogeny/README.md.
        register_example_dataset(
            'aledb-phylogeny-example',
            os.path.join(os.path.dirname(__file__), 'examples', 'phylogeny'),
            description='Six ALE lineages in two nested clades, with one population sample.')
