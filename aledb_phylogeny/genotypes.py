"""Build the character matrix a parsimony tree is inferred from.

This emulates breseq's ``cGenomeDiff::write_genotype_sequence_file``
(``src/breseq/genome_diff.cpp:5073``), which is what ``gdtools PHYLOGENY`` feeds to PHYLIP.
Rows are samples, columns are unique mutational events:

===========================================  ==========  ==============  =================
condition                                    tree state  PHYLIP (SNP)    PHYLIP (other)
===========================================  ==========  ==============  =================
frequency == 1                               derived     ``new_seq``     ``T``
no observation, or frequency == 0            ancestral   reference base  ``A``
0 < frequency < 1                            ambiguous   ``N``           ``N``
position inside an MC region for the sample  ambiguous   ``N``           ``N``
===========================================  ==========  ==============  =================

**A column always has exactly two states.** ``new_seq`` is part of a SNP's identity -- breseq's
spec is ``(SEQ_ID)(POSITION)(NEW_SEQ)`` (``genome_diff_entry.cpp:195``) and ALEdb's
``Mutation.get_or_create`` key includes ``sequence_change``, which is ``new_seq`` for SNPs. So
three observed bases at one position do not make a three-state column; they make two two-state
columns, one per derived allele. The nucleotide letters therefore carry no information for
parsimony and are emitted only into the exported PHYLIP file, for comparability with gdtools.
It is also why breseq's own docs insist on *"basic parsimony that weights all genotype sequence
changes equally"*: a transition/transversion model would weight an A->T column differently from
an A->G column at the same site, which would be wrong.

Two alleles at one position stay independent characters, so the search does not know they are
mutually exclusive and may place them on different branches. breseq behaves the same way.
"""

import logging
import os

from aledb_common.store import REFERENCE_FASTA, experiment_reference_path
from aledb_import.reference import parse_fasta
from aledb_seq.models import (Mutation, ObservedMutation, ResequencingExperiment,
                              UnassignedMissingCoverageEvidence)

from aledb_phylogeny import parsimony

logger = logging.getLogger(__name__)

ANCESTOR_TAXON = "ancestor"

# breseq's identity fields, which are narrower than ALEdb's dedup key -- see _column_key.
IDENTITY_FIELDS = ("reseq_reference", "position", "mutation_type",
                   "sequence_change", "feature_length")


def _column_key(mutation):
    """The identity breseq would use for this mutation.

    ALEdb's ``Mutation`` dedup key is *wider* than breseq's: it also includes ``gene`` and the
    annotation that comes with it. Two samples whose ``.gd`` files annotate the same variant
    even slightly differently therefore produce two ``Mutation`` rows, which would become two
    columns and count one evolutionary event twice. Grouping on breseq's fields only is what
    stops annotation drift splitting a character.
    """
    return tuple(getattr(mutation, field) for field in IDENTITY_FIELDS)


def _reference_sequences(ale_experiment_id):
    """``{seq_id: sequence}`` for the experiment, or ``{}`` when no reference is stored.

    Needed only to look up the ancestral base of a SNP column, exactly as in breseq. Without
    it those columns fall back to ``A``/``T``, which changes nothing for the tree.
    """
    try:
        path = experiment_reference_path(ale_experiment_id, REFERENCE_FASTA)
    except (ValueError, TypeError):
        return {}
    if not path or not os.path.exists(path):
        return {}
    with open(path) as handle:
        return {seq_id: sequence for seq_id, sequence in parse_fasta(handle)}


def _missing_coverage(reseq_ids):
    """``{reseq_id: [(seq_id, start, end), ...]}``.

    ``start``/``end`` are ``CharField``s on the model, so they are cast here -- compared as
    strings, "1000" sorts before "9", and the ranges would be silently wrong.
    """
    regions = {}
    rows = UnassignedMissingCoverageEvidence.objects.filter(
        sequencing_experiment_id__in=reseq_ids)
    for row in rows:
        try:
            start, end = int(row.start), int(row.end)
        except (TypeError, ValueError):
            continue
        regions.setdefault(row.sequencing_experiment_id, []).append(
            (row.seq_id, start, end))
    return regions


def _is_uncovered(regions, seq_id, position):
    for region_seq_id, start, end in regions:
        if region_seq_id == seq_id and start <= position <= end:
            return True
    return False


def get_samples(ale_experiment_id, include_populations=True):
    """Ordered ``ResequencingExperiment`` rows that become tips.

    Ordering matches ``aledb_seq.util.get_ordered_reseq_queryset`` -- ALE, then flask, then
    isolate, then technical replicate -- so the alignment is stable between runs.
    """
    queryset = ResequencingExperiment.objects.select_related(
        "tech_rep__isolate__flask__ale_id"
    ).filter(
        tech_rep__isolate__flask__ale_id__ale_experiment__ale_id=ale_experiment_id
    ).order_by(
        "tech_rep__isolate__flask__ale_id__ale_id",
        "tech_rep__isolate__flask__flask_number",
        "tech_rep__isolate__isolate_number",
        "tech_rep__tech_rep_number",
    )
    if not include_populations:
        queryset = queryset.exclude(tech_rep__isolate__is_population=True)
    return list(queryset)


def build_matrix(ale_experiment_id, include_populations=True):
    """Return the character matrix for one experiment.

    ``{'taxa': [...], 'labels': {...}, 'states': {taxon: [0|1|None, ...]},
       'chars': {taxon: "ACGT..."}, 'columns': [{...}, ...]}``

    ``states`` is what the parsimony search uses; ``chars`` is the gdtools-compatible
    nucleotide rendering used for the downloadable PHYLIP file. ``columns`` carries each
    column's representative ``Mutation`` ids, in column order.
    """
    samples = get_samples(ale_experiment_id, include_populations)
    reseq_ids = [sample.id for sample in samples]

    # Only mutations actually observed in an included sample become columns. gdtools builds
    # its master list by merging the .gd files it was given, so a sample left out takes its
    # private mutations with it; keeping them would add constant columns that inflate the site
    # count while contributing nothing. This is what makes the populations toggle change the
    # alignment rather than just blank a row.
    observed_ids = set(ObservedMutation.objects.filter(
        sequencing_experiment_id__in=reseq_ids).values_list("mutation_id", flat=True))

    mutations = Mutation.objects.filter(
        ale_experiment__ale_id=ale_experiment_id, id__in=observed_ids
    ).order_by("reseq_reference", "position", "id")

    # Group by breseq's identity so annotation drift cannot split one event into two columns.
    grouped = {}
    order = []
    for mutation in mutations:
        key = _column_key(mutation)
        if key not in grouped:
            grouped[key] = []
            order.append(key)
        grouped[key].append(mutation)
    for key, rows in grouped.items():
        if len(rows) > 1:
            logger.info("phylogeny: merged %d Mutation rows differing only in annotation "
                        "into one column (%s)", len(rows), key)

    mutation_to_column = {}
    columns = []
    for index, key in enumerate(order):
        rows = grouped[key]
        for mutation in rows:
            mutation_to_column[mutation.id] = index
        first = rows[0]
        columns.append({
            "index": index,
            "mutation_ids": [row.id for row in rows],
            "mutation_id": first.id,
            "type": first.mutation_type,
            "position": first.position,
            "seq_id": first.reseq_reference,
            "new_seq": _new_seq(first),
            "gene": first.gene or "",
            "key": "%s_%s_%s" % (first.id, first.mutation_type, first.position),
        })

    nsites = len(columns)
    frequencies = {}
    for observed in ObservedMutation.objects.filter(
            sequencing_experiment_id__in=reseq_ids).only(
            "sequencing_experiment_id", "mutation_id", "frequency"):
        index = mutation_to_column.get(observed.mutation_id)
        if index is None:
            continue
        current = frequencies.get((observed.sequencing_experiment_id, index))
        value = observed.frequency
        # Several Mutation rows can now share a column; keep the strongest observation.
        if current is None or (value is not None and value > current):
            frequencies[(observed.sequencing_experiment_id, index)] = value

    regions = _missing_coverage(reseq_ids)
    reference = _reference_sequences(ale_experiment_id)

    taxa = [ANCESTOR_TAXON]
    labels = {ANCESTOR_TAXON: "ancestor (reference)"}
    states = {ANCESTOR_TAXON: [parsimony.ANCESTRAL] * nsites}
    chars = {ANCESTOR_TAXON: "".join(_ancestral_char(c, reference) for c in columns)}

    for position, sample in enumerate(samples, start=1):
        taxon = "S%d" % position
        taxa.append(taxon)
        labels[taxon] = sample.ale_flask_isolate_str
        sample_states = []
        sample_chars = []
        sample_regions = regions.get(sample.id, [])
        for column in columns:
            frequency = frequencies.get((sample.id, column["index"]))
            state, char = _encode(column, frequency, sample_regions, reference)
            sample_states.append(state)
            sample_chars.append(char)
        states[taxon] = sample_states
        chars[taxon] = "".join(sample_chars)

    return {"taxa": taxa, "labels": labels, "states": states,
            "chars": chars, "columns": columns,
            "sample_ids": {("S%d" % i): s.id for i, s in enumerate(samples, start=1)}}


def _new_seq(mutation):
    """The derived allele for a SNP, preferring the verbatim gd_data."""
    if mutation.mutation_type != "SNP":
        return ""
    if mutation.gd_data:
        value = mutation.gd_data.get("new_seq")
        if value:
            return str(value)[:1].upper()
    return (mutation.sequence_change or "")[:1].upper()


def _ancestral_char(column, reference):
    """The ancestral character: the reference base for a SNP, otherwise ``A``."""
    if column["type"] == "SNP":
        sequence = reference.get(column["seq_id"])
        position = column["position"]
        if sequence and position and 1 <= position <= len(sequence):
            return sequence[position - 1].upper()
        return "A"
    return "A"


def _derived_char(column, reference):
    if column["type"] == "SNP":
        return column["new_seq"] or "T"
    return "T"


def _encode(column, frequency, regions, reference):
    """One cell: ``(tree_state, phylip_char)``."""
    if _is_uncovered(regions, column["seq_id"], column["position"]):
        return parsimony.AMBIGUOUS, "N"
    if frequency is None:
        return parsimony.ANCESTRAL, _ancestral_char(column, reference)
    value = float(frequency)
    if value >= 1.0:
        return parsimony.DERIVED, _derived_char(column, reference)
    if value <= 0.0:
        return parsimony.ANCESTRAL, _ancestral_char(column, reference)
    return parsimony.AMBIGUOUS, "N"


def to_phylip(matrix):
    """The alignment as PHYLIP, in the shape ``gdtools PHYLOGENY`` writes.

    Taxon names are the ``S1``/``S2`` placeholders rather than sample labels, which is breseq's
    own trick (it renames each sample ``_1_``, ``_2_`` before writing) and sidesteps PHYLIP's
    ten-character name limit entirely.
    """
    taxa = matrix["taxa"]
    nsites = len(matrix["columns"])
    lines = ["%d %d" % (len(taxa), nsites)]
    for taxon in taxa:
        lines.append("%-10s%s" % (taxon[:10], matrix["chars"][taxon]))
    return "\n".join(lines) + "\n"


def to_mutation_key(matrix):
    """One line per column, as breseq's ``cDiffEntry::to_key()`` renders it."""
    return "".join("%s\n" % column["key"] for column in matrix["columns"])
