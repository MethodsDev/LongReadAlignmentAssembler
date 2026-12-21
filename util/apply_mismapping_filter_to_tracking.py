#!/usr/bin/env python3
# encoding: utf-8

"""Apply the alignment-mismapping filter's removals to a read tracking file.

Drops the tracking rows of the isoforms named in the filter log, re-splits reads they
shared over the read's surviving isoforms (same total), and leaves reads that had only
removed isoforms unassigned. The same per-read correction the filter applies to the
merged tracking (pylib/MismapTrackingResplit.py); a read's rows all lie in one contig
shard, so applying it to each shard's tracking gives the shard's slice of the corrected
merged tracking. Used by the single-cell shard matrix build (WDL sc_build_shard_sparse).

Stdlib only, so it runs in the lraa-sc image.
"""

import argparse
import logging
import os
import sys

sys.path.insert(
    0, os.path.sep.join([os.path.dirname(os.path.realpath(__file__)), "../pylib"])
)

import MismapTrackingResplit as MTR

logging.basicConfig(
    format="%(asctime)-15s %(levelname)s %(module)s: %(message)s", level=logging.INFO
)
logger = logging.getLogger()


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--filter_log", required=True,
                   help="<prefix>.mismapping_filter.log (first column: removed transcript_id)")
    p.add_argument("--tracking", required=True, help="input quant.tracking (plain or gz)")
    p.add_argument("--output", required=True,
                   help="corrected tracking (same compression as the input)")
    p.add_argument("--label", default="", help="label for the log line (e.g. shard name)")
    args = p.parse_args()

    if os.path.abspath(args.tracking) == os.path.abspath(args.output):
        p.error("--output must differ from --tracking")

    drop = MTR.read_drop_set_from_filter_log(args.filter_log)
    result = MTR.resplit_tracking(args.tracking, args.output, drop, sum_all_transcripts=False)
    MTR.log_summary(result, {}, label=args.label)


if __name__ == "__main__":
    main()
