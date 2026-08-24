import json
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
from aledb_experiment.permissions import can_edit_project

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
    can_edit = can_edit_project(request.user, experiment.project)

    if request.method == "POST":
        if not can_edit:
            context["err_message"] = "You do not have permission to build this tree."
            return HttpResponse(loader.get_template("500.html").render(context, request),
                                content_type="text/html")
        include_populations = request.POST.get("include_populations") == "1"
        start = time.time()
        util.rebuild_phylogeny(experiment_id, include_populations)
        logger.info("phylogeny built",
                    extra=join_extras(user_extra(request),
                                      {"time taken": time.time() - start,
                                       "experiment": experiment_id}))
        return redirect(_experiment_url(experiment_id))

    logger.info("phylogeny usage", extra=user_extra(request))
    try:
        tree = util.get_tree(experiment_id)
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
            "newick": tree.newick if tree else "",
            "branch_counts": json.dumps(branch_labels),
            "taxon_key": json.dumps(tree.taxon_key if tree else {}),
            # Default the toggle to whatever the stored tree used, so rebuilding does not
            # silently change the question being asked.
            "include_populations": tree.include_populations if tree else True,
        })
        template = loader.get_template("phylogeny/tree.html")
        return HttpResponse(template.render(context, request), content_type="text/html")
    except Exception as exception:
        logger.exception("phylogeny broke", extra=user_extra(request))
        context["err_message"] = str(exception)
        return HttpResponse(loader.get_template("500.html").render(context, request),
                            content_type="text/html")


def branch(request, node):
    """The mutations on the branch leading to ``node``, as JSON for the side panel."""
    try:
        experiment = aledb_seq.views.common.get_ale_experiment(request)
    except AleExperiment.DoesNotExist:
        return JsonResponse({"error": "no experiment selected"}, status=400)

    tree = util.get_tree(experiment.ale_id)
    if tree is None:
        return JsonResponse({"error": "no tree has been built"}, status=404)

    label = (tree.taxon_key or {}).get(node, {}).get("label", node)
    mutations = [{
        "id": mutation.id,
        "type": mutation.mutation_type,
        "position": mutation.position,
        "seq_id": mutation.reseq_reference,
        "change": mutation.sequence_change,
        "gene": mutation.gene or "",
        "product": mutation.product or "",
    } for mutation in util.branch_mutation_queryset(tree, node)]
    return JsonResponse({"node": node, "label": label,
                         "count": len(mutations), "mutations": mutations})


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
        else:
            body, filename = genotypes.to_mutation_key(matrix), "phylogeny.mutation.key.txt"

    response = HttpResponse(body, content_type="text/plain")
    response["Content-Disposition"] = 'attachment; filename="%s"' % filename
    return response
