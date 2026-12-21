#!/usr/bin/env python3
# Checks that a refused LRAA-singlecell.wdl run stopped in its input check: the newest
# run under the -d dir has the check task's stderr with the expected message, and no
# LRAA call was started.
#
# usage: check_refused_run.py <miniwdl -d dir> <expected message>

import glob, os, sys

runs = sorted(d for d in glob.glob(os.path.join(sys.argv[1], "*_LRAA_singlecell_wf")) if os.path.isdir(d))
assert runs, f"no LRAA_singlecell_wf run under {sys.argv[1]}"
run = runs[-1]

stderr = os.path.join(run, "call-check_singlecell_wrapper_inputs", "stderr.txt")
assert os.path.exists(stderr), f"the input check did not run: no {stderr}"
text = open(stderr).read()
assert sys.argv[2] in text, f"the input check failed without the expected message: {text!r}"

calls = sorted(os.path.basename(p) for p in glob.glob(os.path.join(run, "call-*")))
assert calls == ["call-check_singlecell_wrapper_inputs"], f"calls started besides the check: {calls}"
print(f"OK: refused in the input check, no other call started ({run})")
