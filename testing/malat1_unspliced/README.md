# malat1_unspliced

Execution test for two unspliced, deeply sequenced genes, MALAT1 and NEAT1. MALAT1 is the harder one. It has one
sharp capped start, no introns and no polyA tail, so its reads end at A-rich spots inside the gene. Two sets of rules keep it in
the output, and this test guards both.

- **Junk junctions at extreme depth** (`normalize_junction_min_frac_of_depth`). Reads whose only rare
  junctions are unannotated and have no splice motif, or are in under 0.01% of the reads beside them, are
  left out of the thinned bam. Otherwise they crowd out the unspliced reads there.
- **The single-exon graph's rules** (`pylib/SEGraphRules.py`). A few junk spliced reads must not keep the
  unspliced reads out of that graph (`SE_graph_min_depth_ratio_over_spliced`), internally primed sites must not
  cut the gene into pieces that are then deleted, and an isoform with a called TSS is kept wherever its reads
  end.

`data/MALAT1.bam` is a 2.5% sample of the MALAT1 reads of the PacBio Kinnex 10x 3' PBMC library (56,204
reads, GRCh38 chr11:65,480,001-65,520,000; genomic = local + 65,480,000), without base qualities. It is still
about 40,000 reads deep, past the 20,000 at which the junction rule acts. `--num_total_reads` is 2.5% of the
library's, so reads per million are the library's own.

| case | reads and settings |
|---|---|
| `cap` | as sequenced; cap signature on |
| `nocap` | the untemplated 5' G's cut off (`strip_cap.py`); cap signature off |
| `nocap_undetermined` | as `nocap`, with LRAA left to decide, which so few peaks don't allow |
| `guided` | as `cap`, with the GENCODE v39 models as guide |
| `k562` | all MALAT1 reads of the PacBio Kinnex K562 library; cap signature on |
| `neat1` | the NEAT1 reads that LRAA kept from the PBMC library when thinning it to 1000x; cap signature on |
| `neat1_nocap` | the same, cap signature off |

The two NEAT1 cases fail without the single-exon graph's rules: spliced models then keep nearly all the
unspliced reads out of that graph. `data/NEAT1.thinned.bam` carries the weights of the thinning, and
`data/NEAT1.bam` holds the same reads without them (genomic = local + 65,418,000).

Each case expects single-exon models that begin at the gene's start, a called TSS, and hold at least 85% of its
reads (70% for `k562`, 20% for NEAT1, which has spliced isoforms and other starts). They end short of the annotated 3' end, as the reads do: nearly all are primed inside the gene.

    make -j4 test
