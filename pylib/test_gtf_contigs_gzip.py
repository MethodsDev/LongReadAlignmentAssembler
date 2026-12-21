"""ChunkedRun._gtf_contigs reads a gzipped GTF.

LRAA.wdl with scattering = off hands the caller's --gtf to one chunked LRAA run as
given, and a .gtf.gz there crashed refuse_chunked_denovo_oversimplify (UnicodeDecodeError).
"""

import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import ChunkedRun

ROWS = "# header\nchrA\tx\texon\t1\t10\t.\t+\t.\tgene_id \"g\";\nchrM\tx\texon\t1\t10\t.\t+\t.\tgene_id \"m\";\n"


def test_plain_and_gzipped_gtf_give_the_same_contigs(tmp_path):
    plain = tmp_path / "a.gtf"
    plain.write_text(ROWS)
    gz = tmp_path / "a.gtf.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write(ROWS)
    assert ChunkedRun._gtf_contigs(str(plain)) == {"chrA", "chrM"}
    assert ChunkedRun._gtf_contigs(str(gz)) == {"chrA", "chrM"}
