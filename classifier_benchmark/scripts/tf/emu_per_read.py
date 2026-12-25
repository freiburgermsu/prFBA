#!/usr/bin/env python
"""emu_per_read.py: Emu 3.6.2 on one-read samples (each FullLength16S query classified alone).

Emu estimates a community profile and, once a run holds more than 1,000 reads, drops every species
under 10 / n_reads of the reads (expectation_maximization_iterations: freq_thresh); a panel
of one read per organism therefore comes out mostly unclassified (out/emu_<panel>/).  Here
Emu's own functions are used unchanged: its minimap2 call (-ax map-ont -N 50 -p .9 -K 500M), its
CIGAR error model estimated from the panel's alignments, its log L(read|species), and its EM run
separately for each read (a one-read sample: freq_thresh = 1/2).  Output has the same layout as
Emu's read-assignment-distributions (rows = reads, columns = species taxids, P(species|read)).
Usage (TF, in ~/tf_runs/clfbench): emu_per_read.py PANEL THREADS
"""
import argparse
import os
import sys
from importlib.machinery import SourceFileLoader

import pandas as pd

EMU = os.path.expanduser("~/venvs/clf_emu/bin/emu")
emu = SourceFileLoader("emu_mod", EMU).load_module()
panel, threads = sys.argv[1], int(sys.argv[2])
fl = f"tools/queries/fl_{panel}.fasta"
out_dir = f"out/emu_per_read_{panel}"
os.makedirs(out_dir, exist_ok=True)
ns = argparse.Namespace(type="map-ont", threads=threads, N=50, K=500000000, mm2_forward_only=False,
                        keep_files=True, min_pid=0, min_align_len=0, max_align_len=2000, input_file=[fl],
                        output_dir=out_dir, min_abundance=0.0001, db="tools/emu/db", output_basename=None)
emu.args = ns
sam = emu.generate_alignments([fl], os.path.join(out_dir, f"fl_{panel}"), ns.db)
lpc, zero_locs, longest = emu.get_cigar_op_log_probabilities(sam)
log_p_rgs, unmapped, mapped, filtered = emu.log_prob_rgs_dict(sam, lpc, longest, zero_locs, ns)
rows = {}
for read, v in log_p_rgs.items():
    f_full, f_thr, p_sgr, _ = emu.expectation_maximization_iterations({read: v}, sorted(set(v[0])), .01,
                                                                       ns.min_abundance)
    rows[read] = {tid: d[read] for tid, d in p_sgr.items() if read in d}
df = pd.DataFrame.from_dict(rows, orient="index")
df.to_csv(os.path.join(out_dir, f"fl_{panel}_read-assignment-distributions.tsv"), sep="\t")
n_cls = int((df.notna().sum(1) > 0).sum()) if len(df) else 0
print(f"{panel}: mapped {len(mapped)}, unmapped {len(unmapped)}, filtered {len(filtered)}, "
      f"scored reads {len(log_p_rgs)}, classified {n_cls}", flush=True)
os.remove(sam)
