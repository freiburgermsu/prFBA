#!/usr/bin/env python
"""ATP on water + protons in the 84 replayed drafts, before and after MSATPCorrection. -> data/raw_draft.jsonl"""
import json, os, sys
import replay as R, gf_core as G
def one(uid):
    try:
        G.worker_init(); pa = G._W["pa"]; u = R.units()[uid]; b = R.draft(uid, u); raw = R.empty_atp(b.copy(), pa); G.atp_correct(b, u["template"])
        return {"unit": uid, "raw": raw, "corrected": R.empty_atp(b.copy(), pa)}
    except Exception as e: return {"unit": uid, "error": repr(e)}
if __name__ == "__main__":
    import multiprocessing as mp
    G.check_pins(); us = [json.loads(l)["unit"] for l in open("data/replay.jsonl")]
    with mp.get_context("spawn").Pool(8, maxtasksperchild=8) as p, open("data/raw_draft.jsonl", "w") as fh:
        for r in p.imap_unordered(one, us): fh.write(json.dumps(r) + "\n"); fh.flush()
