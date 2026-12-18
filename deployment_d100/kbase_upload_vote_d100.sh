#!/bin/bash
# Upload both CONSENSUS-VOTE depth-100 builds (BV-BRC PATRIC annotation only; the consensus vote
# is the official gene-content rule since 2026-12-16, and E3 prices every selection size, a single
# source genome included, since 2026-12-17) to KBase, into the SAME workspaces as the union
# builds:
#   A  codiffusion -> workspace 261948 ("codiffusion bioreactor")
#   B  EmilyKin    -> workspace 275568 ("EmilyKin prFBA synthetic genomes (depth 100)")
# Mode --new-version: each genome is saved as a NEW VERSION of the same-named (ASV md5) object.
# Version 1 = the 2026-11-04 mixed-annotation build, version 2 = the 2026-11-15 BV-BRC-only union
# build (GenomeSets codiffusion_synthetic_genomes_prFBA_d100_bvbrc = 261948/6468/1 and
# emilykin_synthetic_genomes_prFBA_d100_bvbrc = 275568/3758/1, which store every ref WITH its
# version and therefore keep resolving to those union genomes). --prior-upload-log is the UNION
# build's own kbase_upload_log.json, so the new versions are restricted to the objects that upload
# recorded. New GenomeSets (exact ws/obj/ver refs):
#   codiffusion_synthetic_genomes_prFBA_d100_vote, emilykin_synthetic_genomes_prFBA_d100_vote
# Resumable: re-run after an interruption; an ASV is done when its object's LATEST version carries
# this build's stamp (metadata genome_json_sha256 = sha256 of {asv}.json), and the GenomeSet is
# written only once every built genome is verified. Each build keeps its own kbase_upload_log.json.
#
# DRY_RUN: 1 (the DEFAULT) adds --dry-run, which still reads the token and the workspaces but saves
# nothing; ONLY DRY_RUN=0 writes to KBase. LOG=<path> redirects the log. GATE_WORKERS (default 4)
# sets the uploader's --gate-workers (its own default is 8; FM is shared). Launch (real upload):
#   systemd-run --user --unit=kbase-vote-d100-upload --collect -p MemoryMax=16G \
#     -E DRY_RUN=0 nice -n 10 bash <this tree>/deployment_d100/kbase_upload_vote_d100.sh
# To check the script itself without touching KBase at all: bash -n.
#
# Refusals (before anything is uploaded; review 2026-12-17):
#   * a build that is not a consensus-vote build, has failed ASVs, or was not priced as the text
#     below says (E3, --pfunc-min-n 1, rule tail p=E3(n>=1)): the GenomeSet description states
#     that pricing, so a kn or min_n > 1 build is refused rather than mis-described;
#   * DRY_RUN=0 with a build whose mapping_provenance.json records an uncommitted tree
#     (pipeline.git.clean false) or whose build commit is on no remote-tracking branch (not
#     pushed): KBase would cite that commit as the code of every object (upload_kbase_genomes.py
#     refuses the first case too). A dry run only warns.
set -u
PRFBA=$(dirname "$(dirname "$(realpath "${BASH_SOURCE[0]}")")")   # this script's own tree
cd "$PRFBA" || exit 2
PY=${PY:-/home/freiburger/Documents/py_venv/bin/python}
LOG=${LOG:-$PRFBA/deployment_d100/logs/kbase_upload_vote_d100.log}
DRY_RUN=${DRY_RUN:-1}
GATE_WORKERS=${GATE_WORKERS:-4}
case "$DRY_RUN" in
  0) DRY="" ;;                                   # the only value that uploads
  *) DRY="--dry-run" ;;
esac
mkdir -p "$(dirname "$LOG")"
exec >>"$LOG" 2>&1
CODIF=/home/freiburger/Documents/codiffusion_bioreactor
EK=/home/freiburger/Documents/EmilyKin
CG=$CODIF/synthetic_genomes_vote_bvbrc_d100
EG=$EK/synthetic_genomes_vote_bvbrc_d100
CG_PRIOR=$CODIF/synthetic_genomes_bvbrc_d100/kbase_upload_log.json      # the union build's log
EG_PRIOR=$EK/synthetic_genomes_bvbrc_d100/kbase_upload_log.json
CG_OLD="codiffusion_synthetic_genomes_prFBA_d100_bvbrc (261948/6468/1)"
EG_OLD="emilykin_synthetic_genomes_prFBA_d100_bvbrc (275568/3758/1)"
# the uploading tree, with '-dirty' when its tracked files differ from HEAD
HEAD=$(git describe --always --dirty 2>/dev/null || echo "?")

facts() {  # TAB-separated (the rule id and the estimator id themselves contain '|'):
           # built, n_asvs, abstained, vote applied, fallbacks, E3-priced features,
           # initial-p features, pricing errors, build commit, estimator id, rule id
           # -- read from the build's own files only; $2 = DRY_RUN, $3 = this tree (git)
  $PY - "$1" "$2" "$3" <<'EOF'
import json, os, subprocess, sys
d, dry, tree = sys.argv[1], sys.argv[2] != "0", sys.argv[3]
m = json.load(open(os.path.join(d, "synthetic_genome_manifest.json")))
meta = m["_meta"]
rule = meta.get("content") or ""
if not rule.startswith("VOTE|"):
    sys.exit(f"[kbase] {d} is not a consensus-vote build (_meta.content = {rule!r})")
if meta.get("failed"):
    sys.exit(f"[kbase] {d} has {meta['failed']} failed ASVs")
pf = meta.get("pfunc") or {}
if not (pf.get("estimator") == "E3" and str(pf.get("min_n")) == "1"
        and rule.endswith("|p=E3(n>=1)")):
    # the description below says E3 at every selection size: refuse anything else
    sys.exit(f"[kbase] {d}: the description states E3 pricing at every selection size "
             f"(--pfunc e3 --pfunc-min-n 1, rule tail p=E3(n>=1)), but the build has estimator "
             f"{pf.get('estimator')!r}, min_n {pf.get('min_n')!r}, rule {rule!r}")
b = [e for a, e in m.items() if not a.startswith("_") and e.get("status") == "built"]
cm = meta.get("content_meta") or {}
pricing = cm.get("pricing_feature_counts") or {}
e3f = int(pricing.get("e3", 0))
initf = sum(int(v) for k, v in pricing.items() if k != "e3")
fb = cm.get("not_applied_by_reason") or {}
fb_txt = ", ".join(f"{v} {k}" for k, v in sorted(fb.items())) or "none"
g = json.load(open(os.path.join(d, "mapping_provenance.json")))["pipeline"]["git"]
problems = []
if g.get("clean") is not True:
    n = len(g.get("uncommitted_pipeline_changes") or [])
    problems.append(f"built from an uncommitted tree (pipeline.git.clean {g.get('clean')!r}, "
                    f"{n} uncommitted pipeline file(s) in mapping_provenance.json)")
r = subprocess.run(["git", "-C", tree, "branch", "-r", "--contains", str(g.get("commit"))],
                   capture_output=True, text=True)
if r.returncode != 0 or not r.stdout.strip():
    problems.append(f"build commit {g.get('commit_short')} is on no remote-tracking branch of "
                    f"{tree} (not pushed, or unknown here)")
if problems:
    msg = f"{d}: " + "; ".join(problems) + (". KBase would cite that commit as the code of "
                                            "every object: commit and push, rebuild, then upload")
    if not dry:
        sys.exit(f"[kbase] REFUSED (DRY_RUN=0): {msg}")
    print(f"[kbase] WARNING (dry run; DRY_RUN=0 is refused): {msg}", file=sys.stderr)
built = g["commit_short"] + ("" if g.get("clean") else " plus the uncommitted working-tree "
                            "changes listed in mapping_provenance.json")
print("\t".join([f"{len(b):,}", f"{meta['n_asvs']:,}", f"{meta['abstain']:,}",
                  f"{int(cm.get('n_applied', 0)):,}", fb_txt, f"{e3f:,}", f"{initf:,}",
                  f"{int(cm.get('n_pricing_errors', 0)):,}", built,
                  meta["pfunc"]["estimator_id"], rule]))
EOF
}

desc() {  # dataset, build dir, facts, the GenomeSet this one supersedes
  local ds=$1 dir=$2 f=$3 old=$4
  local built n abst vote fb e3f initf perr bc est rule
  IFS=$'\t' read -r built n abst vote fb e3f initf perr bc est rule <<<"$f"
  echo "prFBA synthetic genomes for the $ds 16S ASVs at the depth-100 standard (100-hit alignment \
records), built from BV-BRC's own (PATRIC, RASTtk) annotation only, with CONSENSUS-VOTE gene \
content: $built of $n ASVs ($abst abstained: no BV-BRC reference passed the selection gates). \
Gene content: the vote decided the gene set of $vote genomes ($rule); the rest keep the \
exact-tie de-duplicated union gene set (not applied: $fb). Feature probabilities: E3 ($est) at \
every selection size, a single source genome included, priced $e3f features; $initf features \
E3 does not price keep the vote's initial probability (a voted function: the largest \
identity-weighted share q of the ASV's 16S neighbours whose PGFam set holds a family that donates \
it; an F2 function: k/n over the built source genomes); E3 raised an error for $perr genomes, \
which kept their initial probabilities. The union genomes (vote not applied) are priced as in the \
union build: E3, with k/n where E3 does not price. Each genome is a new version of the same-named object, and this \
set references those exact versions (ws/obj/ver). The earlier union build remains: GenomeSet \
$old still references its own versions of the same objects. Uploaded with prFBA $HEAD; genomes \
built with prFBA $bc. Selection = exact-tie de-duplicated union + P3 gene tie-break, taken \
unchanged from the union build's audit; see mapping_provenance.json / abstained_asvs.md in $dir."
}

echo "[kbase] start $(date -Is) prFBA $HEAD DRY_RUN=$DRY_RUN ${DRY:-(uploading for real)}"
for p in "$CG" "$EG" "$CG_PRIOR" "$EG_PRIOR"; do
  [ -e "$p" ] || { echo "[kbase] missing input $p"; echo "EXIT=1 $(date -Is)"; exit 1; }
done
CF=$(facts "$CG" "$DRY_RUN" "$PRFBA") || { echo "[kbase] refused or cannot read $CG: $CF"; echo "EXIT=1 $(date -Is)"; exit 1; }
EF=$(facts "$EG" "$DRY_RUN" "$PRFBA") || { echo "[kbase] refused or cannot read $EG: $EF"; echo "EXIT=1 $(date -Is)"; exit 1; }
C_DESC="$(desc "codiffusion bioreactor (V4-V5)" $CG "$CF" "$CG_OLD") \
The 20-hit build in this narrative is GenomeSet codiffusion_synthetic_genomes_prFBA_54d1150."
E_DESC="$(desc "EmilyKin" $EG "$EF" "$EG_OLD")"

echo "[kbase] A start $(date -Is)"
$PY upload_kbase_genomes.py --genome-dir $CG --ws-id 261948 --new-version \
    --prior-upload-log $CG_PRIOR --dataset-label "codiffusion bioreactor, V4-V5" \
    --genomeset-name codiffusion_synthetic_genomes_prFBA_d100_vote \
    --genomeset-description "$C_DESC" --gate-workers "$GATE_WORKERS" $DRY
rc_a=$?
echo "[kbase] A exit $rc_a $(date -Is)"
echo "[kbase] B start $(date -Is)"
$PY upload_kbase_genomes.py --genome-dir $EG --ws-id 275568 --new-version \
    --prior-upload-log $EG_PRIOR --dataset-label "EmilyKin" \
    --genomeset-name emilykin_synthetic_genomes_prFBA_d100_vote \
    --genomeset-description "$E_DESC" --gate-workers "$GATE_WORKERS" $DRY
rc_b=$?
echo "[kbase] B exit $rc_b $(date -Is)"
rc=0
{ [ $rc_a -eq 0 ] && [ $rc_b -eq 0 ]; } || rc=1
echo "EXIT=$rc $(date -Is)"
exit $rc
