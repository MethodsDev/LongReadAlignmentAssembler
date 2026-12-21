#!/usr/bin/env python3

import sys, os, re
import logging
import argparse
import gzip
import subprocess
import csv
from collections import defaultdict

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(os.path.dirname(SCRIPT_DIR))
PYLIB_DIR = os.path.join(ROOT_DIR, "pylib")
if PYLIB_DIR not in sys.path:
    sys.path.insert(0, PYLIB_DIR)

from gene_symbol_utils import (
    combine_gene_name_and_id,
    parse_gffcompare_mappings,
    read_ig_tr_segment_kinds,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s : %(levelname)s : %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)


def main():

    parser = argparse.ArgumentParser(
        description="""
        
        #############################################################################################################
        #
        # Incorporate gene symbols into single cell feature names as gene_name^identifier"
        # 
        # If LRAA was run in quant-only mode, then add gene symbols like so:
        # 
        #   incorporate_gene_symbols_in_sc_features.py --ref_gtf GRCh38.gencode.annotation.gtf \\
        #                                              --sparseM_dirs dataset^gene-sparseM dataset^isoform-sparseM
        #
        # If LRAA was run in isoform-discovery mode, then first use gffcompare to assign LRAA isoforms to reference annotation isoforms like so:
        #
        #     gffcompare -r  GRCh38.gencode.annotation.gtf  LRAA_gtf
        #
        #  then incorporate gene names like so:
        #
        #     incorporate_gene_symbols_in_sc_features.py --ref_gtf GRCh38.gencode.annotation.gtf \\
        #                                                --sparseM_dirs dataset^gene-sparseM dataset^isoform-sparseM \\
        #                                                --LRAA_gtf LRAA.gtf \\
        #                                                --gffcompare_tracking gffcmp.tracking 
        #
        ##############################################################################################################

        """,
        formatter_class=argparse.RawTextHelpFormatter,
    )

    # required - for ref-quant-only or invovling novel isoform ID discovery (ref-guided or de novo LRAA)
    parser.add_argument(
        "--ref_gtf", type=str, required=True, help="reference annotation GTF file"
    )

    parser.add_argument(
        "--id_mappings",
        type=str,
        required=True,
        help="id mappings file: *.gene_transcript_splicehashcode.tsv file",
    )

    parser.add_argument(
        "--sparseM_dirs",
        type=str,
        required=True,
        help="sparse matrix directory",
        nargs="+",
    )

    # optional - for ref-guided
    parser.add_argument(
        "--LRAA_gtf",
        type=str,
        required=False,
        default=None,
        help="LRAA gtf file",
    )

    parser.add_argument(
        "--gffcompare_tracking",
        type=str,
        required=False,
        default=None,
        help="provide the tracking file from running: gffcompare -r ref_gtf LRAA_gtf",
    )

    args = parser.parse_args()

    ref_gtf_filename = args.ref_gtf
    id_mappings_file = args.id_mappings
    LRAA_gtf_filename = args.LRAA_gtf
    sparseM_dirnames = args.sparseM_dirs
    gffcompare_tracking_filename = args.gffcompare_tracking

    # begin

    ref_id_to_gene_name = get_ref_gene_names(ref_gtf_filename)

    # print(str(ref_id_to_gene_name))

    id_mappings, splice_hash_to_transcript_ids = parse_id_mappings(id_mappings_file)

    gff_compare_LRAA_id_to_REF_id_mapping = None

    if gffcompare_tracking_filename is not None:
        gff_compare_LRAA_id_to_REF_id_mapping = parse_gffcompare_mappings(
            gffcompare_tracking_filename,
            transcript_read_counts=read_transcript_counts(
                sparseM_dirnames, id_mappings
            ),
            ig_tr_segment_kinds=read_ig_tr_segment_kinds(ref_gtf_filename),
        )

    # print(str(gff_compare_LRAA_id_to_REF_id_mapping))

    feature_ids_updated = dict()

    for sparseM_dirname in sparseM_dirnames:
        logger.info("-updating {}".format(sparseM_dirname))
        update_sparseM_feature_names(
            sparseM_dirname,
            gff_compare_LRAA_id_to_REF_id_mapping,
            ref_id_to_gene_name,
            id_mappings,
            splice_hash_to_transcript_ids,
            feature_ids_updated,
        )

    revised_id_mappings = write_annotated_id_mappings_file(
        id_mappings_file, feature_ids_updated, ref_id_to_gene_name
    )

    if LRAA_gtf_filename is not None:
        logger.info(
            "-writing " + LRAA_gtf_filename + ".updated.gtf including gene names"
        )
        update_LRAA_gff_feature_ids(
            LRAA_gtf_filename,
            LRAA_gtf_filename + ".updated.gtf",
            feature_ids_updated,
            revised_id_mappings,
        )

    sys.exit(0)


def write_annotated_id_mappings_file(
    id_mappings_file, feature_ids_updated, ref_id_to_gene_name
):

    revised_id_mappings = dict()

    with open(id_mappings_file, "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = [
            "gene_id",
            "transcript_id",
            "transcript_splice_hash_code",
        ]
        if "num_exons" in reader.fieldnames:
            fieldnames.append("num_exons")
        fieldnames.extend(
            [
                "new_gene_id",
                "new_transcript_id",
                "new_transcript_splice_hash_code",
            ]
        )
        new_id_mappings_file = id_mappings_file + ".wAnnotIDs"
        with open(new_id_mappings_file, "wt") as ofh:
            writer = csv.DictWriter(
                ofh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()

            for row in reader:
                row["new_gene_id"] = feature_ids_updated.get(
                    row["gene_id"], row["gene_id"]
                )
                row["new_transcript_id"] = feature_ids_updated.get(
                    row["transcript_id"], row["transcript_id"]
                )
                row["new_transcript_splice_hash_code"] = feature_ids_updated.get(
                    row["transcript_splice_hash_code"],
                    row["transcript_splice_hash_code"],
                )
                writer.writerow(row)

                revised_id_mappings[row["transcript_id"]] = row

    return revised_id_mappings


def read_transcript_counts(sparseM_dirnames, id_mappings):
    """transcript id -> reads over all cells, from the isoform matrix among the dirs.

    The isoform matrix is the one whose features are transcript ids. None when no dir has
    one, e.g. when only gene matrices are given: genes are then named by class code.
    """

    for dirname in sparseM_dirnames:
        with gzip.open(os.path.join(dirname, "features.tsv.gz"), "rt") as fh:
            # an id from an earlier pass may already carry its gene symbol
            features = [x.rstrip().split("\t")[0].split("^", 1)[-1] for x in fh]
        num_transcripts = sum(
            f in id_mappings and id_mappings[f]["transcript_id"] == f for f in features
        )
        if not features or num_transcripts < 0.5 * len(features):
            continue

        matrix_file = os.path.join(dirname, "matrix.mtx.gz")
        if not os.path.exists(matrix_file):
            continue
        totals = [0.0] * len(features)
        with gzip.open(matrix_file, "rt") as fh:
            header_seen = False
            for line in fh:
                if line.startswith("%"):
                    continue
                vals = line.split()
                if not header_seen:
                    header_seen = True  # rows, columns, entries
                    continue
                totals[int(vals[0]) - 1] += float(vals[2])
        logger.info("-transcript read counts taken from {}".format(dirname))
        return dict(zip(features, totals))

    logger.warning(
        "-no isoform matrix among the sparse matrix dirs: genes are named by class code, "
        "without read support"
    )
    return None


def parse_id_mappings(id_mappings_file):

    id_mappings = dict()
    # every transcript sharing a splice pattern, in file order: a pattern is named
    # from any of its isoforms, not only the last one id_mappings keeps for it
    splice_hash_to_transcript_ids = defaultdict(list)

    with open(id_mappings_file, "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            transcript_id = row["transcript_id"]
            transcript_splice_hash_code = row["transcript_splice_hash_code"]
            id_mappings[transcript_id] = row
            id_mappings[transcript_splice_hash_code] = row
            splice_hash_to_transcript_ids[transcript_splice_hash_code].append(
                transcript_id
            )

    return id_mappings, splice_hash_to_transcript_ids


def lookup_gene_name(feature_id, gff_compare_LRAA_id_to_REF_id_mapping, ref_id_to_gene_name):
    """gene name for a reference id, or for an LRAA id via gffcompare; None if neither"""

    if feature_id in ref_id_to_gene_name:
        return ref_id_to_gene_name[feature_id]

    if (
        gff_compare_LRAA_id_to_REF_id_mapping is not None
        and feature_id in gff_compare_LRAA_id_to_REF_id_mapping
    ):
        ensg_id, enst_id = gff_compare_LRAA_id_to_REF_id_mapping[feature_id]
        if ensg_id in ref_id_to_gene_name:
            return ref_id_to_gene_name[ensg_id]
        if enst_id in ref_id_to_gene_name:
            return ref_id_to_gene_name[enst_id]

    return None


def _gtf_attribute_regex(attribute):
    # the attribute starts the field or follows a ';', so gene_id never matches ref_gene_id
    return re.compile('(^|;)(\\s*{} \\")([^\\"]*)(\\")'.format(re.escape(attribute)))


def get_gtf_attribute(info, attribute):
    m = _gtf_attribute_regex(attribute).search(info)
    return m.group(3) if m else None


def set_gtf_attribute(info, attribute, value):
    return _gtf_attribute_regex(attribute).sub(
        lambda m: m.group(1) + m.group(2) + value + m.group(4), info, count=1
    )


def update_LRAA_gff_feature_ids(
    LRAA_gtf_filename, new_LRAA_gtf_filename, feature_ids_updated, revised_id_mappings
):

    num_fields_updated = 0

    with open(LRAA_gtf_filename, "rt") as fh:
        with open(new_LRAA_gtf_filename, "wt") as ofh:

            for line in fh:
                line = line.rstrip()
                vals = line.split("\t")
                if len(vals) < 9:
                    continue
                info = vals[8]
                # each attribute is read on its own: a reference GTF (the one quant_only
                # mode names its features from) can put others between them, e.g. gene_version
                gene_id = get_gtf_attribute(info, "gene_id")
                transcript_id = get_gtf_attribute(info, "transcript_id")

                if gene_id is not None and gene_id in feature_ids_updated:
                    info = set_gtf_attribute(
                        info, "gene_id", feature_ids_updated[gene_id]
                    )
                    num_fields_updated += 1

                if transcript_id is not None and transcript_id in feature_ids_updated:
                    info = set_gtf_attribute(
                        info, "transcript_id", feature_ids_updated[transcript_id]
                    )
                    num_fields_updated += 1

                vals[8] = info
                line = "\t".join(vals)

                if transcript_id is not None and transcript_id in revised_id_mappings:
                    new_transcript_splice_hash_code = revised_id_mappings[
                        transcript_id
                    ]["new_transcript_splice_hash_code"]
                    line += f' splice_pattern "{new_transcript_splice_hash_code}";'

                print(line, file=ofh)

    if num_fields_updated > 0:
        logger.info(
            "-updated {} feature ids in gtf file {}, generated output file {}".format(
                num_fields_updated, LRAA_gtf_filename, new_LRAA_gtf_filename
            )
        )

    else:
        logger.error(
            "-no feature ids were updated from gtf file {}  - something wrong here...".format(
                LRAA_gtf_filename
            )
        )
        sys.exit(1)

    return


def update_sparseM_feature_names(
    sparseM_dirname,
    gff_compare_LRAA_id_to_REF_id_mapping,
    ref_id_to_gene_name,
    id_mappings,
    splice_hash_to_transcript_ids,
    feature_ids_updated,
):

    features_file = os.path.join(sparseM_dirname, "features.tsv.gz")

    logger.info("-reassigning feature ids  {}".format(features_file))

    revised_features_file = features_file + ".revised"

    num_gene_names_added = 0

    with gzip.open(features_file, "rt") as fh:
        with open(revised_features_file, "wt") as ofh:
            for feature_id in fh:
                feature_id = feature_id.rstrip()
                gene_name = None
                if "^" in feature_id:
                    existing_gene_name = feature_id.split("^", 1)[0]
                    if existing_gene_name:
                        gene_name = existing_gene_name

                # a splice hash code is named from its member isoforms; the id
                # written out stays the hash code, named or not
                if gene_name is None:
                    if (
                        feature_id in id_mappings
                        and feature_id
                        == id_mappings[feature_id]["transcript_splice_hash_code"]
                    ):
                        # the representative isoform first (the last listed, as
                        # before), then the others in file order
                        representative_id = id_mappings[feature_id]["transcript_id"]
                        lookup_ids = [representative_id] + [
                            transcript_id
                            for transcript_id in splice_hash_to_transcript_ids[feature_id]
                            if transcript_id != representative_id
                        ]
                    else:
                        lookup_ids = [feature_id]

                    for lookup_id in lookup_ids:
                        gene_name = lookup_gene_name(
                            lookup_id,
                            gff_compare_LRAA_id_to_REF_id_mapping,
                            ref_id_to_gene_name,
                        )
                        if gene_name is not None:
                            break

                if gene_name is not None:
                    new_feature_id = combine_gene_name_and_id(gene_name, feature_id)
                    print(new_feature_id, file=ofh)
                    num_gene_names_added += 1
                    feature_ids_updated[feature_id] = new_feature_id
                else:
                    print(feature_id, file=ofh)  # no change

    if num_gene_names_added > 0:
        logger.info("- added {} gene names to feature ids".format(num_gene_names_added))
    else:
        logger.error(
            "-no gene names were assigned to feature ids... suggests a problem"
        )
        sys.exit(1)

    logger.info("-gzipping new features file: {}".format(revised_features_file))
    # gzip new features file.
    subprocess.check_call("gzip -f {}".format(revised_features_file), shell=True)
    revised_features_file += ".gz"

    os.rename(features_file, features_file + ".orig")
    os.rename(revised_features_file, features_file)

    return


def get_ref_gene_names(ref_gtf):

    logger.info(
        "-extracting gene_names and identifiers from reference gtf: {}".format(ref_gtf)
    )

    ref_id_to_gene_name = dict()

    with open(ref_gtf, "rt") as fh:
        for line in fh:
            vals = line.split("\t")
            if len(vals) < 8:
                continue
            info = vals[8]

            if vals[2] != "transcript":
                continue

            m = re.search(
                'gene_id \\"([^\\"]+)\\";.* transcript_id \\"([^\\"]+)\\";', info
            )
            if m:
                gene_id = m.group(1)
                transcript_id = m.group(2)
                gene_name = gene_id

                m2 = re.search(' gene_name "([^\\"]+)\\";', info)
                if m2:
                    gene_name = m2.group(1)

                    ref_id_to_gene_name[transcript_id] = gene_name
                    ref_id_to_gene_name[gene_id] = gene_name

    return ref_id_to_gene_name


if __name__ == "__main__":
    main()
