import logging
import re
from typing import Dict, Tuple, Optional

logger = logging.getLogger(__name__)


def combine_gene_name_and_id(gene_name: Optional[str], identifier: str) -> str:
    """Prefix an unannotated identifier with its gene name."""

    if not gene_name or not identifier or gene_name == identifier:
        return identifier

    if "^" in identifier:
        return identifier

    return f"{gene_name}^{identifier}"


# Priority ranking for gffcompare class codes (lower value means higher specificity)
_DEFAULT_CLASS_CODE_PRIORITY: Dict[str, int] = {
    "=": 0,
    "c": 1,
    "k": 2,
    "m": 3,
    "n": 4,
    "j": 5,
    "e": 6,
    "o": 7,
    "s": 8,
    "x": 9,
    "i": 10,
    "y": 11,
    "p": 12,
    "r": 13,
    "u": 14,
}

# gffcompare class codes that indicate an OPPOSITE-strand (antisense) match:
#   "s" = intron match on the opposite strand
#   "x" = exonic overlap on the opposite strand
# These must never assign a gene symbol -- otherwise a +strand gene's symbol can
# be applied to a -strand transcript (and vice versa). They are skipped outright
# (not just deprioritized) so they cannot win via the default-priority fallback.
_ANTISENSE_CLASS_CODES = frozenset({"s", "x"})


def read_ig_tr_segment_kinds(gtf_filename: str) -> Dict[str, str]:
    """reference gene id -> "constant" or "segment" (V, D, J), from the GENCODE/Ensembl
    biotypes IG_C_gene, TR_V_gene, ... Empty for an annotation without them."""

    kinds = {}
    with open(gtf_filename, "rt") as fh:
        for line in fh:
            if line.startswith("#") or ("IG_" not in line and "TR_" not in line):
                continue
            m = re.search(r'\bgene_(?:bio)?type "(?:IG|TR)_([A-Z]+)_gene"', line)
            gene_id = re.search(r'\bgene_id "([^"]+)"', line)
            if m and gene_id:
                kinds[gene_id.group(1)] = "constant" if m.group(1) == "C" else "segment"
    return kinds


def get_default_class_code_priority() -> Dict[str, int]:
    """Return a copy of the default class code priorities."""

    return dict(_DEFAULT_CLASS_CODE_PRIORITY)


def parse_gffcompare_mappings(
    gffcompare_tracking_filename: str,
    class_code_priority: Optional[Dict[str, int]] = None,
    disallowed_class_codes: Optional[frozenset] = None,
    transcript_read_counts: Optional[Dict[str, float]] = None,
    ig_tr_segment_kinds: Optional[Dict[str, str]] = None,
) -> Dict[str, Tuple[str, str]]:
    """Parse gffcompare tracking output into target-id → (ref_gene_id, ref_trans_id).

    When multiple assignments exist for a target id, favor the one with the most
    specific (lowest-ranked) class code according to the provided priority map.

    Strand-aware: assignments whose class code is in `disallowed_class_codes`
    (default: the opposite-strand antisense codes 's' and 'x') are skipped, so a
    gene's symbol is never applied to a transcript on the other strand.

    transcript_read_counts (target transcript id -> reads): a target GENE then takes the
    reference gene holding most of its reads, each transcript counting for the reference
    gene it matches. One LRAA gene can span several reference genes, and by class code
    alone a model without a single read could name it. Only transcripts sharing exonic
    structure with the reference (class codes up to "o") count; a gene where none of those
    has reads keeps the class code choice. Transcript ids are unaffected.

    ig_tr_segment_kinds (read_ig_tr_segment_kinds): with read counts, an immunoglobulin or
    T cell receptor constant gene that has reads names the gene before any V, D or J segment
    does. A J segment spliced to the constant gene matches the J annotation, so on reads
    alone IGKC would be called IGKJ1.
    """

    if class_code_priority is None:
        class_code_priority = _DEFAULT_CLASS_CODE_PRIORITY

    if disallowed_class_codes is None:
        disallowed_class_codes = _ANTISENSE_CLASS_CODES

    logger.info("-parsing gffcompare output: %s", gffcompare_tracking_filename)

    mappings: Dict[str, Tuple[str, str, int]] = {}
    gene_to_transcripts: Dict[str, Dict[str, None]] = {}  # ordered, as listed

    def get_priority(code: str) -> int:
        return class_code_priority.get(code, 100)

    def consider_assignment(
        target_id: Optional[str], ref_gene_id: str, ref_trans_id: str, priority: int
    ) -> None:
        if not target_id or target_id == "-":
            return

        existing = mappings.get(target_id)
        if existing is None or priority < existing[2]:
            mappings[target_id] = (ref_gene_id, ref_trans_id, priority)

    with open(gffcompare_tracking_filename, "rt") as fh:
        for raw_line in fh:
            line = raw_line.rstrip()
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) < 5:
                continue

            _, _, ref_info, compare_code, target_info = parts[:5]

            if ref_info == "-":
                continue

            # never assign a symbol from an opposite-strand (antisense) match
            if compare_code in disallowed_class_codes:
                continue

            try:
                ref_gene_id, ref_trans_id = ref_info.split("|", 1)
            except ValueError:
                logger.warning("Skipping malformed ref info: %s", ref_info)
                continue

            priority = get_priority(compare_code)

            # Trackings can include multiple q#: entries separated by ',' or ';'.
            for entry in re.split(r"[,;]", target_info):
                candidate = entry.strip()
                if not candidate:
                    continue

                # Remove leading queue token (e.g. q1:...)
                token_split = candidate.split(":", 1)
                if len(token_split) == 2:
                    candidate = token_split[1]

                fields = candidate.split("|")
                if len(fields) < 2:
                    continue

                target_gene_id = fields[0]
                target_trans_id = fields[1]
                gene_to_transcripts.setdefault(target_gene_id, {})[target_trans_id] = None

                consider_assignment(target_gene_id, ref_gene_id, ref_trans_id, priority)
                consider_assignment(
                    target_trans_id, ref_gene_id, ref_trans_id, priority
                )

    if transcript_read_counts:
        num_renamed = 0
        for target_gene_id, target_trans_ids in gene_to_transcripts.items():
            # reference gene -> [reads, sort key of its best transcript, that one's match]
            support: Dict[str, list] = {}
            for target_trans_id in target_trans_ids:
                reads = transcript_read_counts.get(target_trans_id, 0.0)
                match = mappings.get(target_trans_id)
                if reads <= 0 or match is None or match[2] > get_priority("o"):
                    continue
                entry = support.setdefault(match[0], [0.0, None, None])
                entry[0] += reads
                if entry[1] is None or (match[2], -reads) < entry[1]:
                    entry[1], entry[2] = (match[2], -reads), match
            if not support:
                continue
            # most reads; then class code, then id, so ties don't follow file order
            kinds = ig_tr_segment_kinds or {}
            candidates = set(support)
            if any(kinds.get(g) == "constant" for g in support):
                candidates = {g for g in support if kinds.get(g) != "segment"}
            best = min(candidates, key=lambda g: (-support[g][0], support[g][1], g))
            if mappings[target_gene_id][0] != best:
                num_renamed += 1
                mappings[target_gene_id] = support[best][2]
        logger.info(
            "-%d of %d genes named by read support rather than class code alone",
            num_renamed,
            len(gene_to_transcripts),
        )

    # Strip priority metadata before returning
    return {
        target_id: (ref_gene_id, ref_trans_id)
        for target_id, (ref_gene_id, ref_trans_id, _) in mappings.items()
    }


def get_ref_gene_names(ref_gtf: str) -> Dict[str, str]:
    """Extract dictionaries mapping reference ids to gene symbols."""

    logger.info(
        "-extracting gene_names and identifiers from reference gtf: %s", ref_gtf
    )

    ref_id_to_gene_name: Dict[str, str] = {}

    with open(ref_gtf, "rt") as fh:
        for line in fh:
            vals = line.split("\t")
            if len(vals) < 9:
                continue

            if vals[2] != "transcript":
                continue

            info = vals[8]

            m = re.search('gene_id "([^"]+)";.*transcript_id "([^"]+)";', info)
            if not m:
                continue

            gene_id = m.group(1)
            transcript_id = m.group(2)
            gene_name = gene_id

            m2 = re.search(' gene_name "([^"]+)";', info)
            if m2:
                gene_name = m2.group(1)

            ref_id_to_gene_name[transcript_id] = gene_name
            ref_id_to_gene_name[gene_id] = gene_name

    return ref_id_to_gene_name


def resolve_gene_symbol(
    target_id: Optional[str],
    ref_id_to_gene_name: Dict[str, str],
    gffcompare_mapping: Optional[Dict[str, Tuple[str, str]]] = None,
    prefer_transcript_first: bool = True,
) -> Optional[str]:
    """Resolve the gene symbol for a target id using direct or mapped lookups."""

    if not target_id:
        return None

    if target_id in ref_id_to_gene_name:
        return ref_id_to_gene_name[target_id]

    if not gffcompare_mapping or target_id not in gffcompare_mapping:
        return None

    ref_gene_id, ref_trans_id = gffcompare_mapping[target_id]

    lookup_order = []
    if prefer_transcript_first:
        lookup_order = [ref_trans_id, ref_gene_id]
    else:
        lookup_order = [ref_gene_id, ref_trans_id]

    for ref_id in lookup_order:
        if ref_id and ref_id in ref_id_to_gene_name:
            return ref_id_to_gene_name[ref_id]

    return None
