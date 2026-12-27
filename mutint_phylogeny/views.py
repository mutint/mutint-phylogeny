import logging
import time

from django.http import HttpResponse, JsonResponse
from django.shortcuts import redirect
from django.template import loader

import mutint_sample.views.common
from mutint_common.logger import join_extras, user_extra
from mutint_common.util import get_user_context
from mutint_experiment import accessions
from mutint_experiment.models import Experiment
from mutint_sample.breseq_report import build_rows
from mutint_sample.merged_calls import counting_calls
from mutint_sample.models import MutationCall, Sample

from mutint_phylogeny import genotypes, selection, util

logger = logging.getLogger(__name__)


def _experiment_url(experiment_id):
    return "/phylogeny/?experiment_id=%s" % experiment_id


def _error(request, context, message):
    context["err_message"] = message
    return HttpResponse(loader.get_template("500.html").render(context, request),
                        content_type="text/html")


def phylogeny(request):
    """The tree page. POST applies an ALE selection and builds; GET renders what is cached."""
    context = get_user_context(request.user)
    try:
        experiment = mutint_sample.views.common.get_experiment(request)
    except Experiment.DoesNotExist:
        return mutint_sample.views.common.no_experiment_selected(
            request, context, logger, "phylogeny")

    experiment_id = experiment.id
    available = selection.available_populations(experiment_id)
    available_treatments = selection.available_treatments(experiment_id)
    # Before either branch, and load-bearing on both. The GET needs it so a tree inferred from
    # mutations that have since moved is gone rather than drawn; the POST needs it *before* the
    # "is this selection already cached" test below, or a discard still pending would make a
    # doomed row look like a cache hit and the reader would be switched onto it.
    util.ensure_current(experiment_id)

    if request.method == "POST":
        # Building is **not** gated on `can_edit_experiment`, and that is a change. It was,
        # because building rewrote the one tree everybody shared. A tree is now cached under
        # the question one reader asked, so building changes nobody else's view -- the same
        # reasoning that already exempts rebuilds from the experiment lock. Gating it would
        # leave a reader with view access unable to change a selection that is their own.
        live = {entry["label"] for entry in available}
        requested = [label for label in request.POST.getlist("population_names") if label in live]
        include_mixed = request.POST.get("include_mixed") == "1"
        if not requested:
            return _error(request, context,
                          "Select at least one ALE to build a tree from.")
        # The treatments are a narrowing, not a selection: none chosen means every sample
        # of the chosen ALEs, so there is no "at least one" rule here. Kept in the order the
        # menu offers them, so the row and the key read the same whichever were ticked.
        wanted = set(request.POST.getlist("treatment_names"))
        treatments = [entry["label"] for entry in available_treatments
                      if entry["label"] in wanted]

        selection.set_selection(request, experiment_id, requested, include_mixed, treatments)

        # Build, unless the reader is switching to a selection already cached. Pressing the
        # button on the selection already shown therefore regenerates, which is what it meant
        # before; pressing it after changing the menu is instant when that answer is known.
        key = selection.selection_key(requested, include_mixed, treatments)
        switching = request.POST.get("displayed_key") != key
        if not switching or util.get_tree(experiment_id, requested, include_mixed,
                                          treatments) is None:
            start = time.time()
            tree = util.rebuild_phylogeny(experiment_id, include_mixed, requested, treatments)
            logger.info("phylogeny built",
                        extra=join_extras(user_extra(request),
                                          {"time taken": time.time() - start,
                                           "experiment": experiment_id,
                                           "populations": ",".join(requested),
                                           "treatments": ",".join(treatments),
                                           "taxa": tree.n_taxa}))
        return redirect(_experiment_url(experiment_id))

    logger.info("phylogeny usage", extra=user_extra(request))
    try:
        population_names, include_mixed, treatments = selection.get_selection(
            request, experiment_id, available, available_treatments)
        tree = util.get_tree(experiment_id, population_names, include_mixed, treatments)

        chosen = set(population_names)
        chosen_treatments = set(treatments)
        branch_labels = {}
        if tree:
            for name, ids in (tree.branch_mutations or {}).items():
                branch_labels[name] = len(ids)

        context.update({
            **experiment.experiment_context(),
            "title": "%s Phylogeny" % experiment.name,
            "template_header": "Phylogeny",
            "tree": tree,
            # The menu, and the state of every row in it. `selected` is on the row rather than
            # in a second list, so the template cannot render a tick the view did not mean.
            "populations": [dict(entry, selected=entry["label"] in chosen) for entry in available],
            "selected_population_count": len(population_names),
            # The Treatments menu, same shape; drawn only when the experiment has any.
            "treatments": [dict(entry, selected=entry["label"] in chosen_treatments)
                           for entry in available_treatments],
            "selected_treatment_count": len(treatments),
            # What is drawn right now, so the POST can tell "regenerate this" from "switch to
            # that". Empty when nothing is cached for this selection.
            "displayed_key": tree.selection_key if tree else "",
            # What the tree on screen was actually built from, so the page can tell the reader
            # when their menu no longer describes it. Ticking does not rebuild -- inferring a
            # tree costs seconds -- so without this the only way to know the drawing is not
            # your selection is to remember what you clicked.
            "built_selection": ({"populations": tree.ale_ids, "pops": tree.include_mixed,
                                 "treatments": tree.treatments or []}
                                if tree else None),
            "newick": tree.newick if tree else "",
            # Handed to the template as objects, not as JSON text. The `json_script` filter
            # does the encoding; dumping first meant the page parsed a *string* back out and
            # every lookup into it came up undefined -- which is why the per-branch mutation
            # count never reached its tooltip.
            "branch_counts": branch_labels,
            "taxon_key": _with_accessions(tree.taxon_key) if tree else {},
            "include_mixed": include_mixed,
        })
        template = loader.get_template("phylogeny/tree.html")
        return HttpResponse(template.render(context, request), content_type="text/html")
    except Exception as exception:
        logger.exception("phylogeny broke", extra=user_extra(request))
        return _error(request, context, str(exception))


def _with_accessions(taxon_key):
    """The stored key with each sample's permanent number, for its tip's tooltip. Read now
    rather than stored: a tree may be older than the numbers."""
    taxon_key = taxon_key or {}
    if not accessions.enabled():
        return taxon_key
    numbers = dict(Sample.objects.filter(pk__in=[entry.get("sample_id") for entry in taxon_key.values()])
                   .values_list("pk", "accession"))
    return {name: dict(entry, accession=numbers.get(entry.get("sample_id")) or "")
            for name, entry in taxon_key.items()}


def branch(request, nodes):
    """The mutations on the branches leading to ``nodes`` -- a comma-separated list.

    One merged table, deduplicated, in reference then position order. A merged table rather
    than one per branch because `breseq_table/_mutation_table.html` is core's shared partial
    with a fixed column set -- the same markup the per-sample Mutations page and the genome
    browser render -- so there is nowhere to say which branch a row came from without growing
    a column on it for one plugin's sake. Its cells come from `mutint_import.annotate.display`
    and mean nothing without those columns around them, which is why the markup is reused
    rather than imitated.

    Deduplicated because a mutation really can sit on two branches: two selected branches can
    carry the same character under homoplasy, and a column resolves to `Mutation` ids.
    """
    try:
        experiment = mutint_sample.views.common.get_experiment(request)
    except Experiment.DoesNotExist:
        return JsonResponse({"error": "no experiment selected"}, status=400)

    util.ensure_current(experiment.id)
    available = selection.available_populations(experiment.id)
    population_names, include_mixed, treatments = selection.get_selection(
        request, experiment.id, available)
    # The reader's own selection, so the panel and the drawing cannot answer for two different
    # trees. There is no stale case to refuse here any more: a tree built from mutations that
    # have since moved has been deleted, so this is a 404 and not a 409.
    tree = util.get_tree(experiment.id, population_names, include_mixed, treatments)
    if tree is None:
        return JsonResponse({"error": "no tree has been built"}, status=404)

    names = [name for name in nodes.split(",") if name]
    labels, mutation_ids, seen_ids = [], [], set()
    for name in names:
        labels.append((tree.taxon_key or {}).get(name, {}).get("label", name))
        for mutation_id in (tree.branch_mutations or {}).get(name, []):
            if mutation_id not in seen_ids:
                seen_ids.add(mutation_id)
                mutation_ids.append(mutation_id)

    # build_rows takes MutationCalls, and a mutation on a branch has one per sample below
    # it. Take a single representative each: every column the table shows is a property of the
    # mutation, not of the call.
    calls = []
    seen = set()
    queryset = counting_calls(MutationCall.objects.filter(
        mutation_id__in=mutation_ids,
        mutation__experiment_id=experiment.id,
    )).select_related("mutation").order_by(
        "mutation__seq_id", "mutation__start_position", "id")
    for call in queryset:
        if call.mutation_id in seen:
            continue
        seen.add(call.mutation_id)
        calls.append(call)

    html = loader.render_to_string("breseq_table/_mutation_table.html", {
        "rows": build_rows(calls),
        # A branch spans several samples, so there is no one frequency to report -- showing
        # a Freq column here would mean "in whichever sample happened to be picked first".
        "is_mixed": False,
        "empty_message": "No mutations occurred on %s." % (
            "this branch" if len(names) == 1 else "these branches"),
    }, request=request)

    return JsonResponse({"nodes": names, "labels": labels,
                         "count": len(calls), "html": html})


def download(request, what):
    """The artifacts ``gdtools PHYLOGENY`` writes, for reproducing the run outside MutInt."""
    try:
        experiment = mutint_sample.views.common.get_experiment(request)
    except Experiment.DoesNotExist:
        return HttpResponse("Select an experiment first.", status=400,
                            content_type="text/plain")

    # The reader's selection, not a stored row's: the three alignments are rebuilt from the
    # matrix anyway, so they can be had for any selection, and only the Newick needs a tree to
    # have been inferred. Taking these from the session is also what keeps a downloaded
    # alignment matching the tree on the page beside it.
    available = selection.available_populations(experiment.id)
    population_names, include_mixed, treatments = selection.get_selection(
        request, experiment.id, available)

    if what == "tree":
        tree = util.get_tree(experiment.id, population_names, include_mixed, treatments)
        if tree is None:
            return HttpResponse("No tree has been built for this selection.", status=404,
                                content_type="text/plain")
        body, filename = tree.newick + "\n", "phylogeny.tre"
    else:
        # Rebuilt rather than stored: the alignment is large, derives entirely from rows
        # already in the database, and is wanted rarely.
        matrix = genotypes.build_matrix(experiment.id, include_mixed, population_names,
                                        treatments)
        if what == "genotypes":
            body, filename = genotypes.to_phylip(matrix), "phylogeny.genotypes.txt"
        elif what == "fasta":
            body, filename = genotypes.to_fasta(matrix), "phylogeny.genotypes.fasta"
        else:
            body, filename = genotypes.to_mutation_key(matrix), "phylogeny.mutation.key.txt"

    response = HttpResponse(body, content_type="text/plain")
    response["Content-Disposition"] = 'attachment; filename="%s"' % filename
    return response
