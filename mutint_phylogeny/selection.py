"""Which ALEs a reader has asked for, and the identity that gives the tree they get.

**The selection belongs to the reader, not to the experiment.** An `Population` is one parallel
evolution lineage, and a tree drawn across independent lineages is mostly a star -- the nesting
worth reading is within a lineage, across its time_points. So the page opens on one ALE and the
reader adds others deliberately, and that choice lives in their session exactly as
`mutint_filter.view_filter` holds a view filter: it shapes the page you are looking at, it is
nobody else's business, and it is stored in no table of ours.

That is what turns `PhylogeneticTree` from derived data of record into a cache. A stored tree
answers a question one reader asked, so it is keyed by that question -- `selection_key` below --
rather than by the experiment alone.

## The session traps

All of them are `mutint_filter.view_filter`'s, and its module docstring is the long form. In
short, and they all bite silently:

- **The session uses `JSONSerializer`.** Only JSON-native types survive; no `set`.
- **Integer dict keys come back as strings.** Keying on `experiment_id` would hit on the write
  request and miss on every request after -- which reads as "the menu does not stick" and is
  invisible to a single-request test. Every key here is `str()`.
- **Mutating a nested dict in place does not save it.** `session[KEY][exp] = x` leaves
  `session.modified` False and the write is lost with no error. `set_selection` rebuilds and
  reassigns the whole top-level dict.
- **One key, not one per experiment.** `SESSION_SAVE_EVERY_REQUEST` is True, so that row is
  rewritten on every request site-wide; hence `MAX_REMEMBERED_EXPERIMENTS`.
"""

import hashlib
import json
import logging

from django.db.models import Count

from mutint_experiment.models import Population
from mutint_experiment.ordering import PAD, natural
from mutint_experiment import paths

logger = logging.getLogger(__name__)

#: Every experiment the reader has chosen ALEs for, under one session key:
#: `{"9": {"populations": ["1", "3"], "pops": true, "treatments": ["glucose"]}}`.
#: `treatments` is a second, orthogonal narrowing -- the samples' treatment labels -- and an
#: empty list (or no key, for a session written before it existed) means no narrowing.
SESSION_KEY = "mutint_phylogeny_selection"

#: How many experiments' selections to remember, oldest evicted first. Bounds a session row
#: that is rewritten on every single request -- the same reasoning, and the same number, as
#: `view_filter.MAX_REMEMBERED_EXPERIMENTS`.
MAX_REMEMBERED_EXPERIMENTS = 20


def selection_key(population_names, include_mixed, treatments=()):
    """The canonical identity of the question a tree answers.

    Plain `sorted()`, not the natural order `available_populations` presents in: this only has to be
    *deterministic*, so that ["10", "2"] and ["2", "10"] are one key, and reproducing LPAD's
    padding rule in Python to achieve that would be a second copy of it for no gain.

    Hashed rather than joined because an ALE label is free text up to 100 characters and an
    experiment may have many, so the labels themselves do not fit a unique index. Getting this
    wrong costs a rebuild and nothing else -- a row whose key no longer matches is simply never
    found again, which is the whole advantage of the table being a cache.

    **The treatments join the key only when there are any.** With none chosen the canonical
    form is the two-element one it always was, so every tree cached before treatments existed
    is still found under its key rather than orphaned by the upgrade.
    """
    canonical = [sorted(str(ale) for ale in population_names), bool(include_mixed)]
    if treatments:
        canonical.append(sorted(str(treatment) for treatment in treatments))
    canonical = json.dumps(canonical, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def available_populations(experiment_id):
    """`[{"label": ..., "samples": n}, ...]` for the menu, in the order a person would read.

    Ordered by `mutint_experiment.ordering.natural`, not by the column: `Population.name` is text,
    so the database puts `10` before `2`. That helper is what every sample listing already
    orders by, and reusing it is what makes "the first ALE" here mean the same first ALE the
    Mutations page's picker shows.

    The starting-strain sentinel (`name == "0"`) is **not** special-cased, which several
    other listings do. A founder clone is a sample like any other on a tree, and no experiment
    in this installation files one that way; a rule with no case to apply is a rule to explain
    and get wrong later.
    """
    rows = Population.objects.filter(
        experiment_id=experiment_id
    ).annotate(
        samples=Count(paths.down_chain("population"), distinct=True)
    ).order_by(natural("name"))
    return [{"label": row.name, "samples": row.samples} for row in rows]


def available_treatments(experiment_id):
    """`[{"label": ..., "samples": n}, ...]` for the Treatments menu, natural order.

    The treatment is a label on the sample rather than a row, so this asks the samples --
    every distinct non-blank value and how many carry it. An experiment whose samples carry
    none gets an empty list, and the page draws no menu.
    """
    from mutint_sample.models import Sample

    field = paths.to_sample_treatment()
    rows = (Sample.objects.filter(**{paths.to_experiment_id(): experiment_id})
            .exclude(**{field + "__isnull": True})
            .exclude(**{field: ""})
            .values(field)
            .annotate(samples=Count("id"))
            .order_by())
    entries = [{"label": row[field], "samples": row["samples"]} for row in rows]
    return sorted(entries, key=lambda entry: entry["label"].rjust(PAD, "0"))


def default_ale_ids(available):
    """One ALE -- the first -- or nothing when the experiment has none.

    Takes the list `available_populations` returned rather than an experiment id, so a caller that
    needs both does not ask the database twice.
    """
    return [available[0]["label"]] if available else []


def get_selection(request, experiment_id, available, available_treatment_entries=None):
    """`(population_names, include_mixed, treatments)` for this reader on this experiment.

    Stored labels are **intersected with what still exists**, and an empty intersection falls
    back to the default. An ALE can be renamed or deleted under a session that outlives it, and
    a selection that selects nothing would otherwise render a tree of one synthetic ancestor.

    The treatments are intersected the same way and fall back to *nothing* rather than to a
    default: no treatment chosen means no narrowing, so a stored label that has since been
    renamed away simply stops narrowing. `available_treatment_entries` is
    `available_treatments(experiment_id)`, passed in so a caller that needs both does not ask
    twice; None asks here.
    """
    stored = (request.session.get(SESSION_KEY) or {}).get(str(experiment_id)) or {}
    live = [entry["label"] for entry in available]
    chosen = [label for label in live if label in set(stored.get("populations") or [])]
    if not chosen:
        chosen = default_ale_ids(available)
    if available_treatment_entries is None:
        available_treatment_entries = available_treatments(experiment_id)
    wanted = set(stored.get("treatments") or [])
    treatments = [entry["label"] for entry in available_treatment_entries
                  if entry["label"] in wanted]
    return chosen, bool(stored.get("pops", True)), treatments


def set_selection(request, experiment_id, population_names, include_mixed, treatments=()):
    """Remember this reader's choice. Rebuilds the whole top-level dict -- see the traps above."""
    everything = dict(request.session.get(SESSION_KEY) or {})
    key = str(experiment_id)
    everything.pop(key, None)                       # re-inserted last, so it is the newest
    everything[key] = {"populations": [str(ale) for ale in population_names],
                       "pops": bool(include_mixed),
                       "treatments": [str(treatment) for treatment in treatments]}
    while len(everything) > MAX_REMEMBERED_EXPERIMENTS:
        everything.pop(next(iter(everything)))
    request.session[SESSION_KEY] = everything
