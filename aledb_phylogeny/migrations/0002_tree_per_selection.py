"""One tree per experiment becomes one tree per *selection*, and the table becomes a cache.

An existing row was built from every sample the experiment had, so that is the selection it is
backfilled with -- it keeps meaning exactly what it meant and does not have to be rebuilt.

The data step imports `selection.selection_key`, which migrations are usually told not to do.
It is safe here for a reason peculiar to this table: a row whose key stops matching what the
app computes is simply never found again and is rebuilt on demand. The worst a drift between
this migration and the app can cost is one parsimony search.
"""

from django.db import migrations, models
import django.db.models.deletion


def backfill_selection(apps, schema_editor):
    from aledb_phylogeny.selection import selection_key

    PhylogeneticTree = apps.get_model('aledb_phylogeny', 'PhylogeneticTree')
    AleId = apps.get_model('aledb_experiment', 'AleId')

    for tree in PhylogeneticTree.objects.all():
        # Every ALE of the experiment: nothing narrowed the old build.
        labels = sorted(AleId.objects.filter(
            ale_experiment_id=tree.ale_experiment_id).values_list('ale_id', flat=True))
        tree.ale_ids = labels
        tree.selection_key = selection_key(labels, tree.include_populations)
        tree.save(update_fields=['ale_ids', 'selection_key'])


class Migration(migrations.Migration):

    dependencies = [
        ('aledb_phylogeny', '0001_initial'),
    ]

    operations = [
        migrations.AddField(
            model_name='phylogenetictree',
            name='ale_ids',
            field=models.JSONField(default=list),
        ),
        migrations.AddField(
            model_name='phylogenetictree',
            name='selection_key',
            field=models.CharField(db_index=True, default='', max_length=64),
            preserve_default=False,
        ),
        # Backfilled before the unique constraint exists, because two rows would otherwise
        # collide on the empty default the moment the column is added.
        migrations.RunPython(backfill_selection, migrations.RunPython.noop),
        migrations.AlterField(
            model_name='phylogenetictree',
            name='ale_experiment',
            field=models.ForeignKey(on_delete=django.db.models.deletion.CASCADE,
                                    related_name='phylogenies',
                                    to='aledb_experiment.aleexperiment'),
        ),
        migrations.AlterUniqueTogether(
            name='phylogenetictree',
            unique_together={('ale_experiment', 'selection_key')},
        ),
        # Written on every build and read by nothing. See the note in `models.py`.
        migrations.RemoveField(
            model_name='phylogenetictree',
            name='site_mutation_ids',
        ),
    ]
