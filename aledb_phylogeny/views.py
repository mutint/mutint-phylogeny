import logging
import time

from django.http import HttpResponse, JsonResponse
from django.shortcuts import redirect
from django.template import loader
from django.views.decorators.http import require_POST

import aledb_seq.views.common
from aledb_common.logger import join_extras, user_extra
from aledb_common.util import get_user_context
from aledb_experiment.models import AleExperiment
from aledb_experiment.permissions import can_edit_experiment
from aledb_seq.breseq_report import build_rows
from aledb_seq.models import ObservedMutation

from aledb_phylogeny import genotypes, util

logger = logging.getLogger(__name__)


def _experiment_url(experiment_id):
    return "/phylogeny/?ale_experiment_id=%s" % experiment_id


def phylogeny(request):
    """The tree page. POST (re)builds; GET renders whatever is stored."""
    context = get_user_context(request.user)
    try:
        experiment = aledb_seq.views.common.get_ale_experiment(request)
    except AleExperiment.DoesNotExist:
        return aledb_seq.views.common.no_experiment_selected(
            request, context, logger, "phylogeny")

    experiment_id = experiment.ale_id
    # `can_edit_experiment`, not `can_edit_project`: rebuilding a tree rewrites stored rows,
    # so a locked experiment refuses it like every other write.
    can_edit = can_edit_experiment(request.user, experiment)

    if request.method == "POST":
        if not can_edit:
            context["err_message"] = "You do not have permission to build this tree."
            return HttpResponse(loader.get_template("500.html").render(context, request),
                                content_type="text/html")
        include_populations = request.POST.get("include_populations") == "1"
        start = time.time()
        # Clears the staleness record itself -- see `rebuild_phylogeny`. Not routed through
        # `run_rebuilds` because this POST carries a *new* answer to the populations question,
        # which the registered rebuild deliberately does not: it reuses the stored one.
        util.rebuild_phylogeny(experiment_id, include_populations)
        logger.info("phylogeny built",
                    extra=join_extras(user_extra(request),
                                      {"time taken": time.time() - start,
                                       "experiment": experiment_id}))
        return redirect(_experiment_url(experiment_id))

    logger.info("phylogeny usage", extra=user_extra(request))
    try:
        stored = util.get_tree(experiment_id)
        # A stale tree is not shown at all. It was inferred from mutations that have since
        # changed, so its topology, its site count and its per-branch mutation lists are all
        # answers to a question nobody is asking any more -- and `branch_mutations` holds bare
        # Mutation ids that a delete can have invalidated. The row is kept: rebuilding is one
        # click, and `built` is what the page reports to say how out of date it is.
        stale = util.is_tree_stale(experiment_id)
        tree = None if stale else stored
        branch_labels = {}
        if tree:
            for name, ids in (tree.branch_mutations or {}).items():
                branch_labels[name] = len(ids)

        context.update({
            "ale_experiment_id": experiment_id,
            "ale_experiment_name": experiment.name,
            "ale_project_name": experiment.project.name,
            "ale_project_id": experiment.project.id,
            "title": "%s Phylogeny" % experiment.name,
            "template_header": "Phylogeny",
            "can_edit": can_edit,
            "tree": tree,
            # Distinct from `tree` being absent: "no tree yet" and "a tree that can no longer
            # be trusted" are different states and the page says different things about them.
            "stale_tree": stored if stale else None,
            "newick": tree.newick if tree else "",
            # Handed to the template as objects, not as JSON text. The `json_script` filter
            # does the encoding; dumping first meant the page parsed a *string* back out and
            # every lookup into it came up undefined -- which is why the per-branch mutation
            # count never reached its tooltip.
            "branch_counts": branch_labels,
            "taxon_key": tree.taxon_key if tree else {},
            # Default the toggle to whatever the stored tree used, so rebuilding does not
            # silently change the question being asked.
            "include_populations": stored.include_populations if stored else True,
        })
        template = loader.get_template("phylogeny/tree.html")
        return HttpResponse(template.render(context, request), content_type="text/html")
    except Exception as exception:
        logger.exception("phylogeny broke", extra=user_extra(request))
        context["err_message"] = str(exception)
        return HttpResponse(loader.get_template("500.html").render(context, request),
                            content_type="text/html")


def branch(request, node):
    """The mutations on the branch leading to ``node``.

    Rendered with core's own ``breseq_table/_mutation_table.html`` -- the same partial the
    per-sample Mutations page and the genome browser use -- so a mutation reads identically
    wherever it is met. Its cells come from ``aledb_import.annotate.display`` and mean nothing
    without those columns around them, which is why the markup is reused rather than imitated.
    """
    try:
        experiment = aledb_seq.views.common.get_ale_experiment(request)
    except AleExperiment.DoesNotExist:
        return JsonResponse({"error": "no experiment selected"}, status=400)

    tree = util.get_tree(experiment.ale_id)
    if tree is None:
        return JsonResponse({"error": "no tree has been built"}, status=404)
    if util.is_tree_stale(experiment.ale_id):
        # `branch_mutations` is a list of bare Mutation ids and this resolves them. After a
        # delete some of those ids mean nothing, and the ones that survive describe a branch
        # of a topology that no longer follows from the data. Refusing is the honest answer;
        # rendering the subset that still resolves would look like a shorter branch.
        return JsonResponse(
            {"error": "This tree is out of date -- the mutations have changed since it was "
                      "built. Rebuild it to see its branches."}, status=409)

    label = (tree.taxon_key or {}).get(node, {}).get("label", node)
    mutation_ids = (tree.branch_mutations or {}).get(node, [])

    # build_rows takes ObservedMutations, and a mutation on a branch has one per sample below
    # it. Take a single representative each: every column the table shows is a property of the
    # mutation, not of the observation.
    observed = []
    seen = set()
    queryset = ObservedMutation.objects.filter(
        mutation_id__in=mutation_ids,
        mutation__ale_experiment__ale_id=experiment.ale_id,
    ).select_related("mutation").order_by(
        "mutation__reseq_reference", "mutation__position", "id")
    for observation in queryset:
        if observation.mutation_id in seen:
            continue
        seen.add(observation.mutation_id)
        observed.append(observation)

    html = loader.render_to_string("breseq_table/_mutation_table.html", {
        "rows": build_rows(observed),
        # A branch spans several samples, so there is no one frequency to report -- showing
        # a Freq column here would mean "in whichever sample happened to be picked first".
        "is_population": False,
        "empty_message": "No mutations occurred on this branch.",
    }, request=request)

    return JsonResponse({"node": node, "label": label,
                         "count": len(observed), "html": html})


def download(request, what):
    """The artifacts ``gdtools PHYLOGENY`` writes, for reproducing the run outside ALEdb."""
    try:
        experiment = aledb_seq.views.common.get_ale_experiment(request)
    except AleExperiment.DoesNotExist:
        return HttpResponse("Select an experiment first.", status=400,
                            content_type="text/plain")

    tree = util.get_tree(experiment.ale_id)
    if tree is None:
        return HttpResponse("No tree has been built for this experiment.", status=404,
                            content_type="text/plain")

    if what == "tree":
        body, filename = tree.newick + "\n", "phylogeny.tre"
    else:
        # Rebuilt rather than stored: the alignment is large, derives entirely from rows
        # already in the database, and is wanted rarely.
        matrix = genotypes.build_matrix(experiment.ale_id, tree.include_populations)
        if what == "genotypes":
            body, filename = genotypes.to_phylip(matrix), "phylogeny.genotypes.txt"
        elif what == "fasta":
            body, filename = genotypes.to_fasta(matrix), "phylogeny.genotypes.fasta"
        else:
            body, filename = genotypes.to_mutation_key(matrix), "phylogeny.mutation.key.txt"

    response = HttpResponse(body, content_type="text/plain")
    response["Content-Disposition"] = 'attachment; filename="%s"' % filename
    return response
