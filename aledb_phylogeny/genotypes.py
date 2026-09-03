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

from django.db.models import F

from aledb_common.store import REFERENCE_FASTA, experiment_reference_path
from aledb_import.reference import parse_fasta
from aledb_experiment.ancestor import exclude_ancestor_samples
from aledb_experiment.ordering import sample_order
from aledb_seq.util import observations_for_samples
from aledb_seq.models import (Mutation, ResequencingExperiment,
                              UnassignedMissingCoverageEvidence)

from aledb_phylogeny import parsimony

logger = logging.getLogger(__name__)

#: The synthetic root taxon: the reference genome, all-ANCESTRAL at every site.
#:
#: **Two senses of "ancestor" meet here, and they are not the same thing.** This one is the
#: reference sequence, the state a column is measured against. The other is
#: `AleExperiment.ancestor`, a real sequenced sample that an experiment designates and whose
#: mutations are subtracted before this matrix is built.
#:
#: Subtraction makes this root *more* honest than it was, rather than less. Its character at
#: each site is the reference base, which was quietly wrong wherever the real ancestor already
#: differed from the reference -- and those are exactly the sites subtraction removes. Every
#: column that survives genuinely does have the reference base as its ancestral state.
#:
#: Replacing this synthetic root with the designated sample's own genotype is a further step
#: and deliberately not taken here: the sample is excluded from the matrix, so it has no row.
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


def get_samples(ale_experiment_id, include_populations=True, ale_ids=None):
    """Ordered ``ResequencingExperiment`` rows that become tips.

    ``ale_ids`` narrows to those ALE labels; ``None`` means every ALE the experiment has, which
    is what every caller meant before the page grew a menu and is what keeps the exported
    alignment and the command line unchanged when nobody asks for a subset.

    Ordering matches ``aledb_seq.util.get_ordered_reseq_queryset`` -- ALE, then flask, then
    isolate, then technical replicate -- so the alignment is stable between runs. Through
    the same helper, not a copy of the field names: the ALE and the isolate are text
    columns, so ordering them numerically takes `aledb_experiment.ordering.sample_order`,
    and a tree whose tips came out in a different order than the tables' columns would be
    read as a different tree.
    """
    queryset = ResequencingExperiment.objects.select_related(
        "tech_rep__isolate__flask__ale_id"
    ).filter(
        tech_rep__isolate__flask__ale_id__ale_experiment__ale_id=ale_experiment_id
    ).order_by(*sample_order())
    if ale_ids is not None:
        queryset = queryset.filter(tech_rep__isolate__flask__ale_id__ale_id__in=ale_ids)
    if not include_populations:
        queryset = queryset.exclude(tech_rep__isolate__is_population=True)

    # The designated ancestor is never a tip. Beyond the general rule that it is excluded from
    # every analysis, leaving it in would be actively wrong *here*: its own mutations are
    # subtracted from the matrix, so its row comes out all-ANCESTRAL -- identical to the
    # synthetic root below -- and parsimony would be handed two indistinguishable taxa to hang
    # off an arbitrary zero-length branch.
    queryset = exclude_ancestor_samples(queryset, ale_experiment_id)
    return list(queryset)


def build_matrix(ale_experiment_id, include_populations=True, ale_ids=None):
    """Return the character matrix for one experiment, or for some of its ALEs.

    ``{'taxa': [...], 'labels': {...}, 'states': {taxon: [0|1|None, ...]},
       'chars': {taxon: "ACGT..."}, 'columns': [{...}, ...]}``

    ``states`` is what the parsimony search uses; ``chars`` is the gdtools-compatible
    nucleotide rendering used for the downloadable PHYLIP file. ``columns`` carries each
    column's representative ``Mutation`` ids, in column order.
    """
    samples = get_samples(ale_experiment_id, include_populations, ale_ids)
    reseq_ids = [sample.id for sample in samples]

    # Only mutations actually observed in an included sample become columns. gdtools builds
    # its master list by merging the .gd files it was given, so a sample left out takes its
    # private mutations with it; keeping them would add constant columns that inflate the site
    # count while contributing nothing. This is what makes the populations toggle -- and the
    # ALE menu, which drops samples the same way -- change the alignment rather than just
    # blank a row.
    observed_ids = set(observations_for_samples(reseq_ids, ale_experiment_id)
                       .values_list("mutation_id", flat=True))

    mutations = Mutation.objects.filter(
        ale_experiment__ale_id=ale_experiment_id, id__in=observed_ids
    # nulls_first, and it matters more here than anywhere else this rule is applied: these
    # are the character matrix's *columns*, so the backend's opinion about where a NULL
    # reseq_reference sorts changes the column order, and with it which of several equally
    # parsimonious trees is inferred. A different tree, with no error.
    ).order_by(F("reseq_reference").asc(nulls_first=True), "position", "id")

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
    for observed in observations_for_samples(reseq_ids, ale_experiment_id).only(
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
    labels = {ANCESTOR_TAXON: "ancestor"}
    # Whether each taxon is a population sample. Already known here -- it is the same field
    # the include/exclude toggle filters on -- so the tree can mark its tips without another
    # trip to the database. The ancestor is synthetic and neither, but it is pruned before
    # anything is drawn, so it never needs an answer.
    populations = {ANCESTOR_TAXON: None}
    # Flask number is ALEdb's time axis -- see the fixation plugin, which reads it the same
    # way -- and it is the only thing that is. Isolate number was carried here for a while as
    # a stand-in on experiments where every sample lands in flask 1, but an isolate is which
    # isolate came from a flask, not when it was taken: on an auto-numbered import it is
    # nothing but the order the files arrived in. Colouring by it drew a convincing ramp that
    # meant nothing. An experiment with one flask has one time point, and one colour is the
    # truthful answer.
    flasks = {ANCESTOR_TAXON: None}
    states = {ANCESTOR_TAXON: [parsimony.ANCESTRAL] * nsites}
    chars = {ANCESTOR_TAXON: "".join(_ancestral_char(c, reference) for c in columns)}

    for position, sample in enumerate(samples, start=1):
        taxon = "S%d" % position
        taxa.append(taxon)
        labels[taxon] = sample.ale_flask_isolate_str
        isolate = sample.tech_rep.isolate if sample.tech_rep else None
        populations[taxon] = bool(isolate.is_population) if isolate else False
        flask = isolate.flask if isolate else None
        flasks[taxon] = flask.flask_number if flask else None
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
            "chars": chars, "columns": columns, "populations": populations,
            "flasks": flasks,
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


_NEWICK_UNSAFE = set(" \t()[]{},:;'\"")


def display_names(matrix):
    """``{taxon: the name this sample is printed under}``.

    Newick forbids whitespace, parentheses, commas, colons, semicolons and quotes in a name,
    and sample labels contain several of them -- ``A1 F500 I1 R1`` has spaces. Emitting a
    label verbatim does not error; it produces a tree that *parses* with the name silently
    truncated at the first illegal character, which is how this was found.

    So labels are sanitized, and any collision falls back to the ``S1``/``S2`` placeholder,
    which is unique by construction. Two isolates really can share a description.

    Lives here rather than beside the tree because the FASTA alignment writes the same names:
    a header that matches its tip is what lets the two files be read together.
    """
    names = {}
    taken = set()
    for taxon in matrix["taxa"]:
        label = matrix["labels"].get(taxon, taxon)
        cleaned = "".join("_" if character in _NEWICK_UNSAFE else character
                          for character in label).strip("_")
        if not cleaned or cleaned in taken:
            cleaned = taxon
        taken.add(cleaned)
        names[taxon] = cleaned
    return names


def to_fasta(matrix):
    """The same alignment as FASTA, the other format ``write_genotype_sequence_file`` writes.

    PHYLIP's ten-character limit is why that format uses the ``S1``/``S2`` placeholders;
    FASTA has no such limit, so the headers carry the sample names -- the same ones the tree's
    tips are labelled with, so an alignment and a tree can be read side by side. breseq writes
    the title verbatim here too.
    """
    names = display_names(matrix)
    lines = []
    for taxon in matrix["taxa"]:
        lines.append(">%s" % names.get(taxon, taxon))
        lines.append(matrix["chars"][taxon])
    return "\n".join(lines) + "\n"
