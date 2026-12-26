"""ME_graph_sites_count_unspliced_TSS = "support_only": unspliced 5' ends add read
support to TSS sites called from spliced reads, each to its nearest site within half
the site window, and never make a site."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import LRAA_Globals
from GenomeFeature import TSS
from Splice_graph import Splice_graph


def test_default_is_support_only():
    assert LRAA_Globals.config["ME_graph_sites_count_unspliced_TSS"] == "support_only"


def test_unspliced_support_goes_to_nearest_site_within_half_window():
    D = LRAA_Globals.config["max_dist_between_alt_TSS_sites"] // 2
    a = TSS("chrT", 1000, 1000, "+", 6)
    b = TSS("chrT", 1100, 1100, "+", 8)
    sg = Splice_graph.__new__(Splice_graph)
    support = {1000 + D: 3.0,   # near a only
               1060: 2.0,       # near neither (D = 25 by default)
               1095: 4.0,       # near b
               990: 1.5}        # near a
    sg._add_unspliced_TSS_support("chrT", "+", [b, a], support)
    assert a.get_read_support() == 6 + 3.0 + 1.5
    assert b.get_read_support() == 8 + 4.0


def test_no_sites_means_no_support_and_no_new_site():
    sg = Splice_graph.__new__(Splice_graph)
    sites = []
    sg._add_unspliced_TSS_support("chrT", "+", sites, {500: 20.0})
    assert sites == []
