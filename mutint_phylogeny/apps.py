import os

from django.apps import AppConfig


class PhylogenyConfig(AppConfig):
    name = 'mutint_phylogeny'

    def ready(self):
        from django.urls import re_path, include
        from mutint_common.example_registry import register_example_dataset
        from mutint_common.plugin_registry import register_plugin_urlpatterns
        from mutint_common.about_registry import register_about_section
        from mutint_common.nav_registry import EXPERIMENT_SECTION, register_nav_item
        from mutint_phylogeny.version import __version__

        register_plugin_urlpatterns([
            re_path(r'^phylogeny/', include('mutint_phylogeny.urls')),
        ])
        # url_name rather than a literal path, as mutint-compare does: nav_registry skips an
        # entry whose name will not reverse, so a half-installed plugin cannot leave a dead
        # link, and it avoids the APPEND_SLASH redirect a bare '/phylogeny' would rely on.
        register_nav_item('Phylogeny', url_name='phylogeny', section=EXPERIMENT_SECTION)
        register_about_section(self, name='mutint-phylogeny', version=__version__,
                               template='about/sections/mutint_phylogeny.html')

        # What this registers is a **deletion**, where every other plugin registers a
        # recomputation -- `PhylogeneticTree` is a cache, and an experiment's cached trees are
        # thrown away when its mutations move rather than inferred again. See
        # `util.discard_cached_trees`.
        #
        # It was `auto=False` until the ALE selection became per-reader, because inferring a
        # tree costs seconds and nobody had asked for one, so being marked stale and left alone
        # was the only workable shape. A DELETE costs nothing, so `auto` is back at its default
        # and this simply runs wherever anything else does -- at the end of an import, on a
        # mutation edit, from `./mutint rebuild`.
        #
        # There is one path that marks without running: `mutint_experiment/samples.py` names
        # this in `request_rebuild(only=...)` on a sample renumber and leaves it out of
        # `run_rebuilds`, so a renumber does not pay for anything. The page's `ensure_fresh` on
        # the read path is what turns that mark into a discard.
        #
        # No `register_sequence_rename_hook` any more. It existed because `site_mutation_ids`
        # was a *positional* list and the character matrix is ordered by `seq_id`, so
        # renaming a contig could move columns under stored indices. Nothing stored is
        # positional now -- `taxon_key` and `branch_mutations` hold Mutation ids, and ids do
        # not move -- so a rename cannot make a cached tree wrong.
        #
        # No register_export_handler either: this plugin derives no new mutation type, it
        # rearranges the ones already there.
        from mutint_common.rebuild_registry import register_rebuilder
        from mutint_phylogeny import util as plugin_util

        plugin_util.REBUILD_NAME = register_rebuilder(
            'mutint_phylogeny', plugin_util.discard_cached_trees, label='Phylogenetic tree')

        # A tree needs lineages that share some mutations and not others. fixation's two ALEs
        # would draw a star, which demonstrates nothing. See examples/phylogeny/README.md.
        register_example_dataset(
            'mutint-phylogeny-example',
            os.path.join(os.path.dirname(__file__), 'examples', 'phylogeny'),
            description='Six ALE lineages in two nested clades, with one population sample.')
