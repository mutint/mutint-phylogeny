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

        # Registered `auto=False`: tracked and marked stale like anything else, and never
        # rebuilt behind anyone's back. That combination did not exist until now, which is why
        # this plugin previously registered nothing at all -- and so its stored tree was never
        # invalidated, and `/phylogeny` went on drawing a topology inferred from mutations
        # that had since been deleted.
        #
        # It declared `inputs={INPUT_MUTATIONS}` and deliberately not the filters: `genotypes`
        # reads ObservedMutation directly, so a cutoff could not change this tree, and being
        # marked by a filter save would have hidden the page behind a warning asking for a
        # rebuild that redrew the same answer. There are no filter saves now -- a filter belongs
        # to whoever is reading and lives in their session -- so that false alarm cannot happen
        # and the vocabulary for declaring independence from it is gone.
        #
        # No register_export_handler -- this plugin derives no new mutation type, it
        # rearranges the ones already there.
        from aledb_common.rebuild_registry import register_rebuilder
        from aledb_phylogeny import util as plugin_util

        plugin_util.REBUILD_NAME = register_rebuilder(
            'aledb_phylogeny', plugin_util.refresh_stored_tree,
            label='Phylogenetic tree', auto=False)
        #
        # A rename hook as well, because the matrix is ordered by `reseq_reference` and
        # `site_mutation_ids` is a positional list: renaming a contig can move columns and
        # leave the stored indices pointing at the wrong sites. Unlike the post-experiment
        # hook this one isolates failures, so rebuilding here cannot fail someone's upload.
        register_sequence_rename_hook(plugin_util.resync_after_rename)

        # A tree needs lineages that share some mutations and not others. fixation's two ALEs
        # would draw a star, which demonstrates nothing. See examples/phylogeny/README.md.
        register_example_dataset(
            'aledb-phylogeny-example',
            os.path.join(os.path.dirname(__file__), 'examples', 'phylogeny'),
            description='Six ALE lineages in two nested clades, with one population sample.')
