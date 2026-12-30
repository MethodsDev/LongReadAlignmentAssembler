# MALAT1 and NEAT1. MALAT1 is an unspliced, very deeply sequenced gene with one sharp capped start and no polyA tail.
# Guards the rules it needs (README.md): reads of junk junctions left out of the thinned bam at
# extreme depth, and the single-exon graph's rules. PBMC and K562 reads.

LRAA = ../../LRAA
# 2.5% of the library's 81,523,164 reads, so that reads per million are the library's
COMMON = --HiFi --min_mapping_quality 0 --min_mapping_quality_for_final_quant 0 --cpu_budget 2
MALAT1 = --num_total_reads 2038079 --genome ../data/MALAT1.fa
NEAT1 = --num_total_reads 81523164 --genome ../data/NEAT1.fa --bam ../data/NEAT1.bam \
        --bam_for_sg ../data/NEAT1.thinned.bam --no_norm --no_chunk

CASES = cap nocap nocap_undetermined guided k562 neat1 neat1_nocap

ARGS_cap = $(MALAT1) --bam ../data/MALAT1.bam --config_update ../data/cap_on.json
# the same reads without the untemplated 5' G's, in a library known to have no cap signature
ARGS_nocap = $(MALAT1) --bam ../nocap.bam --config_update ../data/cap_off.json
# ... and with LRAA left to decide, which these few peaks don't allow
ARGS_nocap_undetermined = $(MALAT1) --bam ../nocap.bam
ARGS_guided = $(MALAT1) --bam ../data/MALAT1.bam --config_update ../data/cap_on.json --gtf ../data/MALAT1.gtf
# all of K562's reads (PacBio), where the baseline is one G
ARGS_k562 = --num_total_reads 19911498 --genome ../data/K562.fa --bam ../data/K562.bam \
            --config_update ../data/cap_on_K562.json
ARGS_neat1 = $(NEAT1) --config_update ../data/cap_on.json
ARGS_neat1_nocap = $(NEAT1) --config_update ../data/cap_off.json

.PHONY: test clean $(addprefix check_,$(CASES))
.SECONDARY:

test: $(addprefix check_,$(CASES))

nocap.bam: data/MALAT1.bam strip_cap.py
	./strip_cap.py data/MALAT1.bam $@

run_%/done: nocap.bam
	rm -rf run_$*; mkdir -p run_$*
	cd run_$* && ../$(LRAA) $(ARGS_$*) --output_prefix out $(COMMON) > run.log 2>&1
	touch $@

$(addprefix check_,$(CASES)): check_%: run_%/done
	./check_malat1.py $* run_$*

clean:
	rm -rf $(addprefix run_,$(CASES)) nocap.bam nocap.bam.bai
