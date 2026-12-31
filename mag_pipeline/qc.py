"""mag_pipeline.qc: CheckM2 / GUNC / CheckM1 wrappers, parsers, the per-iteration QC table and
the step-5 QC gate (DESIGN.md sections 5.2 and 5.3).

QC tools see MAG FASTAs with the ORIGINAL contig names (iter<k>/qc/input/<mag>.fa), exactly as
the rollout QC did; the pipeline name '<mag>|<contig>' is restored when GUNC's per-contig
output is read back (the audit joins on the original id, unique within a sample).

Resource notes (rollout ledger, 16 threads, 28 bins): CheckM2 ~200 s / 15 GB, GUNC ~480 s /
9 GB, CheckM1 ~360 s / 73 GB. CheckM1 never runs inside the loop, and only when FM has room
for it while keeping 40 GB free.
"""
from __future__ import annotations

import collections
import os
import secrets
import shutil
import subprocess

from . import common as C
from . import runs as RU

QC_COLUMNS = (
    "iteration", "mag", "n_contigs", "bp", "n50",
    "checkm2_model", "checkm2_completeness", "checkm2_contamination",
    "checkm2_general_completeness", "checkm2_specific_completeness",
    "gunc_pass", "gunc_css", "gunc_contamination_portion", "gunc_rrs", "gunc_level",
    "checkm1_completeness", "checkm1_contamination",
    "keep", "hq",
)
GATE = {"max_completeness_drop": 2.0, "max_contamination_rise": 1.0, "q_weight": 5.0}
CHECKM1_RAM_GB = 75            # measured with --pplacer_threads 4 (the rollout's setting)
CHECKM1_RAM_GB_1 = 20          # one pplacer thread: pplacer memory scales with its threads
KEEP_FREE_GB = 20             # FM's floor (CLAUDE.md; 40 before 2026-12-11)


# --------------------------------------------------------------------------- staging
def _staged_records(path):
    """The records stage_input writes for the bin FASTA `path`: (original contig id, sequence)
    (run_qc's staging check compares with the same records)."""
    return ((C.split_contig_name(nm)[1], s) for nm, _, s in C.read_fasta(path))


def stage_input(bins, out_dir, mags=None):
    """Write out_dir/<mag>.fa with original contig names for the given MAGs (all if None)."""
    os.makedirs(out_dir, exist_ok=True)
    wanted = set(mags) if mags is not None else None
    n = 0
    for f in C.list_fastas(bins):
        m = C.fasta_stem(f)
        if wanted is not None and m not in wanted:
            continue
        C.write_fasta(os.path.join(out_dir, f"{m}.fa"), _staged_records(f))
        n += 1
    return n


def _short_tmp():
    d = f"/tmp/ro_{secrets.token_hex(5)}"         # AF_UNIX socket path limit: keep it short
    os.makedirs(d, exist_ok=True)
    return d


def available_gb():
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1024 / 1024
    return 0.0


# ------------------------------------------------------------------------- runners
# The CheckM2 recipe: numbers that depend only on the input, not on the file system or the
# machine. Adopted by Andrew: the sorted listing on 2026-12-29 ~12:30 AM CST ("sorting checkm2
# results makes sense for the sake generating and storing reproducible numbers"), the L3 pin
# with the MAG pipeline follow-ups on 2026-12-30 ~7:07 PM CST. Evidence:
# analysis/ff_parity/checkm2_sort_2026-12-28 (listing order and TensorFlow switches) and
# analysis/ff_parity/diamond_ff_2026-12-29 (DIAMOND's L3-dependent search mode; E1: FF with the
# recipe = FM, E2: FM with the recipe = FM's stock run with the sorted listing).
#  1. tools/checkm2_sorted.py runs CheckM2 with every directory listing sorted: CheckM2 sends its
#     genomes to DIAMOND in chunks of 250 in os.listdir order, which depends on the file system.
#  2. TF_ENABLE_ONEDNN_OPTS=0 and ONEDNN_MAX_CPU_ISA=AVX2: the same TensorFlow kernels on AVX-512
#     and AVX2 machines.
#  3. tools/l3shim.c, preloaded into the whole CheckM2 process, makes sysconf report an L3 cache of
#     L3SHIM_BYTES (FM's 16 MB): DIAMOND 2.1.11 (--algo auto) picks its search mode from the L3
#     size, and the two modes find partly different best hits. On FM the pin changes nothing.
#  4. quality_report.tsv rows are sorted by Name, so the file itself is the same everywhere.
# checkm2_recipe.json beside the output records what ran. GUNC is not covered: its DIAMOND call
# passes --algo 0 already (the L3 size cannot choose its mode).
CHECKM2_RECIPE = 1
CHECKM2_WRAPPER = os.path.join(C.PKG, "tools", "checkm2_sorted.py")
L3SHIM_SOURCE = os.path.join(C.PKG, "tools", "l3shim.c")
L3SHIM_BYTES = 16 * 1024 * 1024
CHECKM2_RECIPE_ENV = {"TF_ENABLE_ONEDNN_OPTS": "0", "ONEDNN_MAX_CPU_ISA": "AVX2",
                      "L3SHIM_BYTES": str(L3SHIM_BYTES)}
CHECKM2_RECIPE_FILE = "checkm2_recipe.json"
L3SHIM_PROBE = 12345678           # a value no machine reports, to prove the shim is in effect
L3SHIM_CACHE = C._env("L3SHIM_CACHE", os.path.join(os.path.expanduser("~"), ".cache", "mag_pipeline"))
_L3SHIM = {}


def _getconf_l3(env=None):
    """sysconf(_SC_LEVEL3_CACHE_SIZE) as a dynamically linked program sees it (getconf), in
    bytes; with LD_PRELOAD=<shim> in env this shows whether the shim takes effect."""
    r = subprocess.run(["getconf", "LEVEL3_CACHE_SIZE"], capture_output=True, text=True,
                       env=env, timeout=60)
    if r.returncode != 0:
        raise RuntimeError(f"getconf LEVEL3_CACHE_SIZE failed ({r.returncode}): {r.stderr.strip()}")
    return int(r.stdout.strip() or 0)


def l3shim_library(cache_dir=None):
    """Path of tools/l3shim.c built for this machine (cached in L3SHIM_CACHE, default
    ~/.cache/mag_pipeline, keyed by the source's hash and the architecture), after checking that
    it takes effect: getconf must report L3SHIM_PROBE under it. Raises when it cannot be built or
    does not take effect, so CheckM2 never runs without the recipe."""
    sha = C.sha256_file(L3SHIM_SOURCE)
    d = cache_dir or L3SHIM_CACHE
    so = os.path.join(d, f"l3shim-{sha[:16]}-{os.uname().machine}.so")
    if _L3SHIM.get(so):
        return so
    if not os.path.isfile(so):
        cc = shutil.which("gcc") or shutil.which("cc")
        if not cc:
            raise RuntimeError("no C compiler (gcc or cc) to build the CheckM2 L3 shim "
                               f"{L3SHIM_SOURCE}")
        os.makedirs(d, exist_ok=True)
        tmp = f"{so}.tmp.{os.getpid()}"
        r = subprocess.run([cc, "-O2", "-shared", "-fPIC", "-o", tmp, L3SHIM_SOURCE, "-ldl"],
                           capture_output=True, text=True)
        if r.returncode != 0:
            if os.path.lexists(tmp):
                os.remove(tmp)
            raise RuntimeError(f"building the L3 shim failed ({r.returncode}): {r.stderr.strip()}")
        os.replace(tmp, so)
    got = _getconf_l3(dict(os.environ, LD_PRELOAD=so, L3SHIM_BYTES=str(L3SHIM_PROBE)))
    if got != L3SHIM_PROBE:
        raise RuntimeError(f"the L3 shim {so} does not take effect: getconf reported {got} "
                           f"under it, not {L3SHIM_PROBE}")
    _L3SHIM[so] = True
    return so


def _cpu_model():
    try:
        with open("/proc/cpuinfo") as fh:
            for line in fh:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return None


def sort_checkm2_report(report):
    """Sort quality_report.tsv's rows by Name in place (header first; atomic). Returns the
    number of rows."""
    with open(report) as fh:
        lines = fh.read().splitlines()
    if not lines:
        return 0
    header, rows = lines[0], [r for r in lines[1:] if r]
    name = header.split("\t").index("Name")
    rows.sort(key=lambda r: r.split("\t")[name])
    with C.atomic_open(report) as fh:
        fh.write("\n".join([header, *rows]) + "\n")
    return len(rows)


def run_checkm2(input_dir, out_dir, threads=16):
    """CheckM2 predict --allmodels (CPU only) under the CheckM2 recipe above. Returns the
    quality_report.tsv path; out_dir/checkm2_recipe.json records the recipe."""
    os.makedirs(out_dir, exist_ok=True)
    shim = l3shim_library()
    tmp = _short_tmp()
    preload = ":".join(p for p in (shim, os.environ.get("LD_PRELOAD")) if p)
    env = dict(os.environ, TMPDIR=tmp, OMP_NUM_THREADS=str(threads), CUDA_VISIBLE_DEVICES="-1",
               PATH=f"{C.CHECKM2_ENV}/bin:{os.environ['PATH']}", LD_PRELOAD=preload,
               **CHECKM2_RECIPE_ENV)
    report = os.path.join(out_dir, "out", "quality_report.tsv")
    try:
        C.run([os.path.join(C.CHECKM2_ENV, "bin", "python"), CHECKM2_WRAPPER, "predict",
               "--input", input_dir, "-x", "fa", "--output-directory",
               os.path.join(out_dir, "out"), "--threads", threads, "--database_path",
               C.CHECKM2_DB, "--tmpdir", tmp, "--allmodels", "--force"],
              log_path=os.path.join(out_dir, "checkm2.log"), env=env)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    n = sort_checkm2_report(report)
    C.write_json(os.path.join(out_dir, CHECKM2_RECIPE_FILE), {
        "recipe": CHECKM2_RECIPE,
        "wrapper": {"path": CHECKM2_WRAPPER, "sha256": C.sha256_file(CHECKM2_WRAPPER)},
        "l3shim": {"source": L3SHIM_SOURCE, "sha256": C.sha256_file(L3SHIM_SOURCE),
                   "library": shim, "pinned_bytes": L3SHIM_BYTES},
        "env": {**CHECKM2_RECIPE_ENV, "LD_PRELOAD": preload, "OMP_NUM_THREADS": str(threads),
                "CUDA_VISIBLE_DEVICES": "-1"},
        "machine": {"cpu_model": _cpu_model(), "l3_bytes": _getconf_l3(), "arch": os.uname().machine},
        "rows_sorted": True, "rows": n, "recorded": C.now_ct()})
    return report


def checkm2_recipe_state(out_dir):
    """(ok, why) of a CheckM2 output dir: ok when its checkm2_recipe.json records the current
    CHECKM2_RECIPE. Only the recipe number is compared, never paths, the shim's library location
    or machine.* (a record made from a code snapshot, or on a machine whose own L3 differs, is the
    same recipe). Outputs made before the recipe (1c4c896, 2026-12-30) have no record."""
    p = os.path.join(out_dir, CHECKM2_RECIPE_FILE)
    if not os.path.isfile(p):
        return False, f"no {CHECKM2_RECIPE_FILE} (made before the CheckM2 recipe)"
    try:
        rec = C.read_json(p)
    except (OSError, ValueError) as exc:
        return False, f"its {CHECKM2_RECIPE_FILE} is unreadable ({exc!r})"
    got = rec.get("recipe") if isinstance(rec, dict) else None
    if got != CHECKM2_RECIPE:
        return False, f"its {CHECKM2_RECIPE_FILE} records recipe {got!r}, not {CHECKM2_RECIPE}"
    return True, f"made under CheckM2 recipe {CHECKM2_RECIPE}"


class CheckM2RecipeError(RuntimeError):
    """A CheckM2 output made under another recipe (or before the recipe) that a record already used:
    it is neither reused (its numbers are not the recipe's) nor removed (it is that record's input)."""


# GUNC 1.1.1 joins all gene calls into one DIAMOND query in glob.glob(<input>/*.fa) order, which depends on the
# file system, and DIAMOND keeps one of two equal hits by query position (--max-target-seqs 1). tools/gunc_sorted.py
# runs GUNC's own main() with glob.glob sorted, so the order is the same everywhere (Andrew, 2026-12-30 10:51 PM CST,
# "7) yes"; analysis/ff_parity/gunc_order_2026-12-30/RESULT.md). GUNC passes DIAMOND --algo 0, so no L3 pin.
# gunc_recipe.json beside the output records it. It is recorded, not required on reuse: the stored GUNC outputs of
# runs made before it are in stock order, and whether to rescore them is a separate decision.
GUNC_RECIPE = 1
GUNC_WRAPPER = os.path.join(C.PKG, "tools", "gunc_sorted.py")
GUNC_RECIPE_FILE = "gunc_recipe.json"


def run_gunc(input_dir, out_dir, threads=16):
    """GUNC run with per-contig taxonomy (--contig_taxonomy_output --detailed_output), its input
    listing sorted (tools/gunc_sorted.py); out_dir/gunc_recipe.json records the recipe."""
    os.makedirs(out_dir, exist_ok=True)
    tmp = os.path.join(out_dir, "tmp")
    os.makedirs(tmp, exist_ok=True)
    env = dict(os.environ, PATH=f"{C.GUNC_ENV}/bin:{os.environ['PATH']}")
    try:
        C.run([os.path.join(C.GUNC_ENV, "bin", "python"), GUNC_WRAPPER, "run", "--input_dir",
               input_dir, "--file_suffix", ".fa", "--db_file", C.GUNC_DB, "--threads", threads,
               "--out_dir", out_dir, "--temp_dir", tmp, "--contig_taxonomy_output",
               "--detailed_output"],
              log_path=os.path.join(out_dir, "gunc.log"), env=env)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    C.write_json(os.path.join(out_dir, GUNC_RECIPE_FILE), {
        "recipe": GUNC_RECIPE,
        "wrapper": {"path": GUNC_WRAPPER, "sha256": C.sha256_file(GUNC_WRAPPER)},
        "listing_sorted": True, "threads": int(threads), "recorded": C.now_ct()})
    return out_dir


def run_checkm1(input_dir, out_dir, threads=16, force=False, pplacer_threads=1):
    """CheckM1 lineage_wf --reduced_tree, as the rollout ran it (placement does not depend on
    the pplacer thread count; memory does: ~73 GB with 4 pplacer threads, far less with 1).
    Refuses unless MemAvailable leaves 40 GB free."""
    ram = CHECKM1_RAM_GB_1 if pplacer_threads <= 1 else CHECKM1_RAM_GB
    need = ram + KEEP_FREE_GB
    if not force and available_gb() < need:
        raise RuntimeError(f"CheckM1 needs ~{ram} GB and FM must keep "
                           f"{KEEP_FREE_GB} GB free: {available_gb():.0f} GB available < {need}")
    os.makedirs(out_dir, exist_ok=True)
    tmp = _short_tmp()
    env = dict(os.environ, TMPDIR=tmp, CHECKM_DATA_PATH=C.CHECKM1_DATA,
               PATH=f"{C.CHECKM1_ENV}/bin:{os.environ['PATH']}")
    try:
        C.run(["checkm", "lineage_wf", "--reduced_tree", "-x", "fa", "-t", threads,
               "--pplacer_threads", str(int(pplacer_threads)), "--tab_table", "-f", os.path.join(out_dir, "qa.tsv"),
               "--tmpdir", tmp, input_dir, os.path.join(out_dir, "out")],
              log_path=os.path.join(out_dir, "checkm1.log"), env=env)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return os.path.join(out_dir, "qa.tsv")


def read_lineage_ms(path):
    """{bin id: the rest of its line} from a CheckM1 lineage.ms (tree marker file: bin id,
    number of marker sets, then UID, lineage, number of genomes and markers per set)."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            bid, rest = line.rstrip("\n").split("\t", 1)
            out[bid] = rest
    return out


def write_lineage_ms(path, lines):
    """lines: [(bin id, rest)] -> a lineage.ms CheckM1 reads as a tree marker file, so `qa`
    selects each bin's marker set from its line alone (not from the bin's content)."""
    with C.atomic_open(path) as fh:
        fh.write("# [Lineage Marker File]\n")
        for bid, rest in lines:
            fh.write(f"{bid}\t{rest}\n")


def run_checkm1_markers(input_dir, ms_path, out_dir, threads=16):
    """CheckM1 `analyze` + `qa` with a given lineage.ms (no tree placement, so no pplacer and
    little memory): scores bins with fixed marker sets."""
    os.makedirs(out_dir, exist_ok=True)
    tmp = _short_tmp()
    env = dict(os.environ, TMPDIR=tmp, CHECKM_DATA_PATH=C.CHECKM1_DATA,
               PATH=f"{C.CHECKM1_ENV}/bin:{os.environ['PATH']}")
    log = os.path.join(out_dir, "checkm1.log")
    an = os.path.join(out_dir, "out")
    try:
        C.run(["checkm", "analyze", "-x", "fa", "-t", threads, "--tmpdir", tmp, ms_path,
               input_dir, an], log_path=log, env=env)
        C.run(["checkm", "qa", "--tab_table", "-f", os.path.join(out_dir, "qa.tsv"), "-t", threads,
               "--tmpdir", tmp, ms_path, an], log_path=log, env=env)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return os.path.join(out_dir, "qa.tsv")


# -------------------------------------------------------------------------- parsers
def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def parse_checkm2(report):
    """{mag: {model, completeness, contamination, general_completeness,
    specific_completeness}} from an --allmodels quality_report.tsv (one Contamination
    column; Completeness_Model_Used names the model CheckM2 chose)."""
    out = {}
    for r in C.read_tsv(report):
        used = (r.get("Completeness_Model_Used") or "").lower()
        model = "specific" if "specific" in used else "general" if "general" in used else None
        gen, spe = _num(r.get("Completeness_General")), _num(r.get("Completeness_Specific"))
        if gen is None and spe is None and "Completeness" in r:   # run without --allmodels:
            comp = _num(r["Completeness"])        # the chosen model's value, whatever the model
        else:
            comp = spe if model == "specific" else gen
        out[r["Name"]] = {"model": model, "completeness": comp,
                          "contamination": _num(r.get("Contamination")),
                          "general_completeness": gen, "specific_completeness": spe}
    return out


def _gunc_table(gunc_dir):
    for f in sorted(os.listdir(gunc_dir)) if os.path.isdir(gunc_dir) else []:
        if f.endswith(".maxCSS_level.tsv"):
            return os.path.join(gunc_dir, f)
    return None


def _genome_key(name):
    return os.path.basename(str(name)).split(".fa")[0]


# GUNC 1.1.1 builds one row per genome and joins them with pd.concat: an unscorable genome's pass.GUNC is NaN, the
# rest bools, so the column is written as True/False/nan or, depending on the rows, as 1.0/0.0/nan (seen in a greedy
# pool, 2026-12-13); both codings are read, anything else is None
_GUNC_PASS = {"true": True, "1": True, "1.0": True, "false": False, "0": False, "0.0": False}


def parse_gunc(gunc_dir):
    """{mag: {pass, css, contamination_portion, rrs, level}} from GUNC's maxCSS table (pass: True, False, or None for
    an unscorable genome; bool- and float-coded columns alike, _GUNC_PASS)."""
    path = _gunc_table(gunc_dir)
    if not path:
        return {}
    out = {}
    for r in C.read_tsv(path):
        p = str(r.get("pass.GUNC", "")).strip().lower()
        out[_genome_key(r["genome"])] = {
            "pass": _GUNC_PASS.get(p),
            "css": _num(r.get("clade_separation_score")),
            "contamination_portion": _num(r.get("contamination_portion")),
            "rrs": _num(r.get("reference_representation_score")),
            "level": r.get("taxonomic_level") or None,
        }
    return out


def _contig_files(gunc_dir):
    """GUNC's --contig_taxonomy_output files (searched under gunc_dir)."""
    found = []
    for root, _, files in os.walk(gunc_dir):
        for f in files:
            if "contig" in f and f.endswith(".tsv") and "maxCSS" not in f:
                found.append(os.path.join(root, f))
    return sorted(found)


def gunc_contig_taxonomy(gunc_dir):
    """{original contig: {'level', 'n_genes', 'clade', 'clade_counts'}} at each genome's
    maxCSS level, from GUNC's per-contig assignment files; {} when absent."""
    levels = {g: v["level"] for g, v in parse_gunc(gunc_dir).items()}
    out = {}
    for path in _contig_files(gunc_dir):
        rows = C.read_tsv(path)
        if not rows:
            continue
        cols = rows[0].keys()
        ccol = next((c for c in ("contig", "contig_name", "contig_id") if c in cols), None)
        lcol = next((c for c in ("tax_level", "taxonomic_level", "level") if c in cols), None)
        acol = next((c for c in ("assignment", "clade", "taxon") if c in cols), None)
        ncol = next((c for c in ("count_of_genes_assigned", "n_genes", "count") if c in cols),
                    None)
        gcol = next((c for c in ("genome", "genome_name") if c in cols), None)
        if not (ccol and lcol and acol and ncol):
            C.log(f"unrecognised GUNC contig file {path}: columns {list(cols)}", "qc")
            continue
        fgenome = _genome_key(os.path.basename(path).split(".contig")[0])
        per = collections.defaultdict(collections.Counter)
        no_level = set()
        for r in rows:
            genome = _genome_key(r[gcol]) if gcol else fgenome
            lvl = levels.get(genome)
            if not lvl:              # no maxCSS level (no table, or no row): no per-contig
                no_level.add(genome)  # evidence; summing every level would mix them
                continue
            if r[lcol] != lvl:
                continue
            n = _num(r[ncol]) or 0
            per[r[ccol]][r[acol]] += n
        if no_level:
            C.log(f"GUNC contig file {path}: no maxCSS level for {sorted(no_level)}; "
                  f"its contigs get no GUNC evidence", "qc")
        for contig, cnt in per.items():
            tot = sum(cnt.values())
            clade, _ = cnt.most_common(1)[0]
            out[contig] = {"genome": fgenome, "level": levels.get(fgenome), "n_genes": tot,
                           "clade": clade, "clade_counts": dict(cnt)}
    return out


def parse_checkm1(qa):
    """{mag: {completeness, contamination}} from CheckM1 --tab_table output."""
    if not qa or not os.path.exists(qa):
        return {}
    return {r["Bin Id"]: {"completeness": _num(r.get("Completeness")),
                          "contamination": _num(r.get("Contamination"))}
            for r in C.read_tsv(qa) if "Bin Id" in r}


# ----------------------------------------------------------------------------- table
def _n50(lengths):
    tot, acc = sum(lengths), 0
    for L in sorted(lengths, reverse=True):
        acc += L
        if acc * 2 >= tot:
            return L
    return 0


def baseline_checkm1(run, bins, mags):
    """CheckM1 of the iteration-0 bins from the rollout's own QC (run.json inputs
    baseline_qc_dir/checkm1/qa.tsv, same settings as run_checkm1 with 4 pplacer threads), used
    only for MAGs whose contig set equals the baseline bin's (bins_src/<bin>.fa)."""
    inp = run.get("inputs") or {}
    if not inp.get("baseline_qc_dir"):
        return {}                     # no baseline given (never a qa.tsv relative to the cwd)
    qa = os.path.join(inp["baseline_qc_dir"], "checkm1", "qa.tsv")
    src = inp.get("bins_src")
    if not (os.path.exists(qa) and src and os.path.isdir(src)):
        return {}
    by_bin = parse_checkm1(qa)
    src_files = {C.fasta_stem(f): f for f in C.list_fastas(src)}
    out = {}
    for m in mags:
        b = m.split(C.MAG_SEP, 1)[-1]
        if b not in by_bin or b not in src_files:
            continue
        ours = {C.split_contig_name(n)[1] for n, _, _ in
                C.read_fasta(os.path.join(bins, f"{m}.fa"))}
        theirs = {n for n, _, _ in C.read_fasta(src_files[b])}
        if ours == theirs:
            out[m] = dict(by_bin[b], source="baseline")
    return out


def qc_rows(k, bins, qc_dir, mags=None, checkm1_extra=None):
    """QC_COLUMNS rows for the MAGs QC'd in qc_dir (CheckM2 required; GUNC/CheckM1 optional;
    checkm1_extra {mag: {completeness, contamination}} fills CheckM1 where qc_dir has none)."""
    c2 = parse_checkm2(os.path.join(qc_dir, "checkm2", "out", "quality_report.tsv"))
    gu = parse_gunc(os.path.join(qc_dir, "gunc"))
    c1 = {**(checkm1_extra or {}), **parse_checkm1(os.path.join(qc_dir, "checkm1", "qa.tsv"))}
    rows = []
    for m in sorted(mags if mags is not None else c2):
        lens = list(C.fasta_lengths(os.path.join(bins, f"{m}.fa")).values())
        a, g, b = c2.get(m) or {}, gu.get(m) or {}, c1.get(m) or {}
        comp, cont = a.get("completeness"), a.get("contamination")
        keep = (comp is not None and cont is not None and comp >= 50 and cont < 10
                and g.get("pass") is True)
        rows.append({
            "iteration": k, "mag": m, "n_contigs": len(lens), "bp": sum(lens), "n50": _n50(lens),
            "checkm2_model": a.get("model"), "checkm2_completeness": comp,
            "checkm2_contamination": cont,
            "checkm2_general_completeness": a.get("general_completeness"),
            "checkm2_specific_completeness": a.get("specific_completeness"),
            "gunc_pass": g.get("pass"), "gunc_css": g.get("css"),
            "gunc_contamination_portion": g.get("contamination_portion"),
            "gunc_rrs": g.get("rrs"), "gunc_level": g.get("level"),
            "checkm1_completeness": b.get("completeness"),
            "checkm1_contamination": b.get("contamination"),
            "keep": keep, "hq": bool(keep and comp >= 90 and cont < 5),
        })
    return rows


#: Andrew, 2026-12-24 1:09 AM CST ("the mild rule sounds fine to keep"): a kept MAG must also be at least 30% complete
#: by CheckM1, on top of keep's CheckM2 and GUNC limits (qc_rows). CheckM2 alone let fragments and probable phage DNA
#: through (refine-first pilot: 14 genomes at 53-68% by CheckM2 with almost no marker genes). It is applied where a
#: MAG's CheckM1 is known: refine's summary (keep_0, keep_final, hq_0, hq_final in final/refine_summary.tsv, through
#: checkm1_floor), which A1's credit, cluster_pool, novel_db and the holdout read. The iteration QC rows (qc.tsv,
#: mostly without CheckM1), recruit's keep_before/keep_after and the pooled greedy genomes keep the CheckM2 + GUNC
#: rule. None turns the floor off. (The strict option, 50% complete and under 10% contaminated by CheckM1, was not
#: chosen.)
KEEP_MIN_CHECKM1_COMPLETENESS = 30.0


def checkm1_floor(keep, hq, checkm1_completeness, floor=KEEP_MIN_CHECKM1_COMPLETENESS):
    """(keep, hq) of a MAG under the CheckM1 floor (KEEP_MIN_CHECKM1_COMPLETENESS). keep and hq are the CheckM2 +
    GUNC flags of qc_rows; a MAG that keep already fails, or floor None, is returned as is. A MAG that keep passes
    needs CheckM1 completeness >= floor: below it, (False, False). With no CheckM1 value (or NaN) keep is None,
    undecided, and so is a True hq: refine's summary before checkm1-final has run. Every reader of keep_final counts
    only '1'/'True' as kept, so an undecided MAG is not credited."""
    if keep is not True or floor is None:
        return keep, hq
    c = _num(checkm1_completeness)
    if c is None or c != c:
        return None, (None if hq else hq)
    if c < floor:
        return False, False
    return keep, hq


# ------------------------------------------------------- QC output stamps (review item 48)
QC_TOOLS = ("checkm2", "gunc", "checkm1")
QC_STAMP = "qc_input_stamp.json"   # qc/<tool>/QC_STAMP: the staging a finished run was made from


def _brief(names, n=5):
    names = list(names)
    return ", ".join(names[:n]) + (f" and {len(names) - n} more" if len(names) > n else "")


def _same_records(src, staged):
    """True when the staged FASTA holds exactly the records stage_input writes for the bin
    FASTA src (original contig ids and sequences, in order; line wrapping is not compared)."""
    if not os.path.isfile(staged):
        return False
    have = ((n, s) for n, _, s in C.read_fasta(staged))
    for rec in _staged_records(src):
        if next(have, None) != rec:
            return False
    return next(have, None) is None


def _staging_changes(bins, inp, mags):
    """(MAGs to (re)stage, staged files to remove) for inp to hold exactly <mag>.fa for each of
    mags with the records stage_input writes from bins: content is compared, not only names."""
    src = {C.fasta_stem(f): f for f in C.list_fastas(bins)}
    missing = [m for m in mags if m not in src]
    if missing:
        raise FileNotFoundError(f"no FASTA in {bins} for {_brief(missing)}")
    want = {f"{m}.fa" for m in mags}
    extra = ([f for f in C.list_fastas(inp) if os.path.basename(f) not in want]
             if os.path.isdir(inp) else [])
    return [m for m in mags if not _same_records(src[m], os.path.join(inp, f"{m}.fa"))], extra


def _qc_table(qd, tool):
    """The result table run_qc reads for `tool` under the qc dir qd; None when there is none."""
    d = os.path.join(qd, tool)
    if tool == "gunc":
        return _gunc_table(d)
    p = os.path.join(d, *(("out", "quality_report.tsv") if tool == "checkm2" else ("qa.tsv",)))
    return p if os.path.isfile(p) else None


def _set_diff(have, staged, label):
    have, staged = set(have), set(staged)
    out = [f"{len(have)} {label}, {len(staged)} staged"]
    if staged - have:
        out.append(f"missing {_brief(sorted(staged - have))}")
    if have - staged:
        out.append(f"not staged {_brief(sorted(have - staged))}")
    return "; ".join(out)


def _stampless_state(qd, tool, mags, restaged):
    """(current, why) of a tool output without QC_STAMP (made before stamps, e.g. the pilot's
    hand-run iteration-0 QC): current only when the MAG set of its table is the staged set and
    the staging did not change in this call (`restaged`: the staged files just changed)."""
    table = _qc_table(qd, tool)
    if table is None:
        return False, "no finished output (no result table, no input stamp)"
    try:
        got = sorted(parse_gunc(os.path.dirname(table)) if tool == "gunc" else
                     parse_checkm2(table) if tool == "checkm2" else parse_checkm1(table))
    except Exception as exc:                  # an unreadable table is no finished output
        return False, f"no input stamp, and its result table is unreadable ({exc!r})"
    if got != mags:
        return False, (f"no input stamp, and its MAG set differs from the staged set "
                       f"({_set_diff(got, mags, 'in its table')})")
    if restaged:
        return False, f"no input stamp, and the inputs were restaged just now ({_brief(restaged)})"
    return True, ("no input stamp (made before stamps); its MAG set is the staged set and the "
                  "staging is unchanged")


def _stamped_state(qd, tool, mags, digest):
    """(current, why) of a tool output with QC_STAMP: current when the stamp's MAG list and
    file hashes are those of the current staging (digest: {<mag>.fa: sha256})."""
    if _qc_table(qd, tool) is None:
        return False, "no finished output (its result table is missing)"
    try:
        st = C.read_json(os.path.join(qd, tool, QC_STAMP))
    except (OSError, ValueError):
        st = None
    if not isinstance(st, dict):
        return False, "its input stamp is unreadable"
    why = []
    if st.get("mags") != mags:
        why.append(f"MAG set: {_set_diff(st.get('mags') or [], mags, 'stamped')}")
    files = st.get("files") or {}
    changed = sorted(f for f, h in digest.items() if f in files and files[f] != h)
    if changed:
        why.append(f"content changed: {_brief(changed)}")
    if not why and files != digest:
        why.append("its file list differs")
    if why:
        return False, f"its input stamp differs from the staged inputs ({'; '.join(why)})"
    return True, "its input stamp matches the staged inputs"


def _remove_output(path):
    """Remove a stale or partial QC tool output, behind check_writable (a symlink is unlinked,
    never followed)."""
    C.check_writable(path)
    if os.path.isdir(path) and not os.path.islink(path):
        shutil.rmtree(path)
    else:
        os.remove(path)


def _run_tool(tool, inp, out, threads):
    if tool == "checkm2":
        return run_checkm2(inp, out, threads)
    if tool == "gunc":
        return run_gunc(inp, out, threads)
    return run_checkm1(inp, out, threads)


# Records of iteration k that used iter<k>/qc (DESIGN 5.1). Once one exists, qc/ is the record
# it used and run_qc refuses to restage it: the gate decided on the proposals' QC and then
# reverted a rejected proposal's bins FASTA, the audit read qc/gunc, and the pruning and every
# later gate read qc.tsv. The audit dir alone is no such record: clone_run hard-links its PAFs
# into a new run dir before that run's own QC.
QC_USED_BY = (("gate.json", "the QC gate"),
              (os.path.join("audit", "audit.json"), "the contig audit"),
              ("refine.json", "the pruning"))


def _refuse_restage(k, inp, stage, extra_files, used):
    """RuntimeError naming the records that used iter<k>/qc and how the staging would change
    (`stage`: MAGs asked for whose staged FASTA is missing or differs from the bins;
    `extra_files`: staged FASTAs of MAGs not asked for)."""
    gone = [m for m in stage if not os.path.lexists(os.path.join(inp, f"{m}.fa"))]
    changed = [m for m in stage if m not in gone]
    why = []
    if changed:
        why.append(f"the staged FASTA of {_brief(changed)} differs from iter{k}/bins"
                   + (f" (the gate reverts a rejected proposal after QC; the proposal is in "
                      f"iter{k}/rejected/bins)" if any(r == "gate.json" for r, _ in used) else ""))
    if gone:
        why.append(f"{_brief(gone)} asked for but not staged there")
    if extra_files:
        why.append(f"{_brief(sorted(C.fasta_stem(f) for f in extra_files))} staged there but "
                   f"not asked for")
    raise RuntimeError(
        f"iter{k}: {' and '.join(f'{what} has run' for _, what in used)} "
        f"({', '.join(f'iter{k}/{rel}' for rel, _ in used)}), so iter{k}/qc is the record "
        f"{'it' if len(used) == 1 else 'they'} used, and QC there is not restaged or rerun: "
        f"{'; '.join(why)}")


def run_qc(run_dir, k, *, mags=None, threads=16, gunc=True, checkm1=False):
    """QC for iteration k: stage inputs, CheckM2 (+ GUNC, + CheckM1 if asked), serially, then
    iter<k>/qc/qc.tsv.

    Reuse (review item 48): qc/input is compared with the bins by content, and only the files
    that differ are rewritten. Every tool run here leaves qc/<tool>/QC_STAMP once it finished:
    the staged MAG list and the sha256 of each staged file. An existing output is reused (for a
    tool not asked for: read) only when its stamp matches the current staging; one without a
    stamp (made before stamps, like the pilot's hand-run iteration-0 QC) only when the MAG set
    of its table is the staged set and the staging did not change. Any other output is removed
    (a stamp-less one before the staging changes, so a crash cannot leave it beside other
    inputs), so qc/ never holds an output of other inputs (the audit reads qc/gunc and refine
    qc/checkm1 directly); the tools asked for are then (re)run. Each case is logged.

    Once a record of iteration k has used qc/ (QC_USED_BY: gate.json, audit/audit.json,
    refine.json), a call that would restage (other bins content, or another MAG set) raises
    RuntimeError before anything is touched. A call with the same staging goes on as above: an
    output that does not match it (stamp, MAG set, unreadable table) is still removed, and
    rerun when asked for.

    CheckM2 outputs must also be of the current recipe (checkm2_recipe_state: its
    checkm2_recipe.json records CHECKM2_RECIPE). One that matches the staging but not the recipe
    is removed and rerun, unless a QC_USED_BY record exists: then CheckM2RecipeError is raised
    before anything is touched (the record decided on its numbers). GUNC's recipe record
    (gunc_recipe.json) is not required."""
    it = RU.iter_dir(run_dir, k)
    bins, qd = RU.bins_dir(run_dir, k), os.path.join(it, "qc")
    mags = sorted(set(RU.list_mags(bins) if mags is None else mags))
    inp = os.path.join(qd, "input")
    asked = {"checkm2": True, "gunc": gunc, "checkm1": checkm1}
    noted = set()

    def note(tool, current, why):
        noted.add(tool)
        if asked[tool]:
            C.log(f"iter{k}: {tool}: {'reused' if current else 'rerun'} ({why})", "qc")
        else:
            C.log(f"iter{k}: {tool}: {'read' if current else 'not read'} ({why}; {tool} not "
                  f"asked for){'' if current else '; output removed'}", "qc")

    stage, extra_files = _staging_changes(bins, inp, mags)
    restaged = sorted([f"{m}.fa" for m in stage] + [os.path.basename(f) for f in extra_files])
    used = [(rel, what) for rel, what in QC_USED_BY if os.path.exists(os.path.join(it, rel))]
    if restaged and used:       # qc/ is a record the gate, the audit or the pruning used
        _refuse_restage(k, inp, stage, extra_files, used)
    if restaged:
        for t in QC_TOOLS:      # stamp-less outputs go first, before the staging changes
            d = os.path.join(qd, t)
            if os.path.lexists(d) and not os.path.exists(os.path.join(d, QC_STAMP)):
                note(t, False, _stampless_state(qd, t, mags, restaged)[1])
                _remove_output(d)
        for f in extra_files:
            _remove_output(f)
        stage_input(bins, inp, stage)
        C.log(f"iter{k}: QC inputs restaged ({_brief(restaged)})", "qc")
    os.makedirs(inp, exist_ok=True)
    digest = None
    states = {}
    for t in QC_TOOLS:          # every state first: a refusal below must come before any removal
        d = os.path.join(qd, t)
        if not os.path.lexists(d):
            continue
        if os.path.exists(os.path.join(d, QC_STAMP)):
            if digest is None:
                digest = {f"{m}.fa": C.sha256_file(os.path.join(inp, f"{m}.fa")) for m in mags}
            current, why = _stamped_state(qd, t, mags, digest)
        else:
            current, why = _stampless_state(qd, t, mags, [])
        if current and t == "checkm2":
            ok, rwhy = checkm2_recipe_state(d)
            if not ok:
                if used:
                    raise CheckM2RecipeError(
                        f"iter{k}: qc/checkm2 matches the staged inputs but {rwhy}, and "
                        f"{' and '.join(f'{what} has run' for _, what in used)} "
                        f"({', '.join(f'iter{k}/{rel}' for rel, _ in used)}) on its numbers: it is "
                        f"neither reused nor removed. To move this run to the recipe, put a rescored "
                        f"output in its place (analysis/checkm2_rescore_2026-12-30)")
                current, why = False, f"{why}, but {rwhy}"
        states[t] = (current, why)
    for t, (current, why) in states.items():
        note(t, current, why)
        if not current:
            _remove_output(os.path.join(qd, t))
    for t in QC_TOOLS:
        d = os.path.join(qd, t)
        if not asked[t] or os.path.lexists(d):
            continue
        if t not in noted:
            C.log(f"iter{k}: {t}: run (no output yet)", "qc")
        if digest is None:
            digest = {f"{m}.fa": C.sha256_file(os.path.join(inp, f"{m}.fa")) for m in mags}
        _run_tool(t, inp, d, threads)
        C.write_json(os.path.join(d, QC_STAMP), {"tool": t, "created": C.now_ct(),
                                                  "mags": mags, "files": digest})
    extra = {}
    if k == 0 and not os.path.exists(os.path.join(qd, "checkm1", "qa.tsv")):
        extra = baseline_checkm1(RU.load_run(run_dir), bins, mags)
        if extra:
            C.log(f"iter0: CheckM1 for {len(extra)} MAGs from the rollout's baseline QC", "qc")
    rows = qc_rows(k, bins, qd, mags, checkm1_extra=extra)
    C.write_tsv(os.path.join(qd, "qc.tsv"), rows, QC_COLUMNS)
    C.log(f"iter{k}: QC table for {len(rows)} MAGs "
          f"({sum(1 for r in rows if r['keep'])} keep, {sum(1 for r in rows if r['hq'])} HQ)",
          "qc")
    return rows


def read_qc(run_dir, k):
    p = os.path.join(RU.iter_dir(run_dir, k), "qc", "qc.tsv")
    return {r["mag"]: r for r in C.read_tsv(p)} if os.path.exists(p) else {}


# ------------------------------------------------------------------------------ gate
def _model_completeness(row, model):
    """Completeness of CheckM2 model `model` in a QC row: its per-model column, else the row's
    checkm2_completeness only when CheckM2 chose that same model for the row (a report without
    per-model columns); None otherwise, so the gate never compares unlike models (DESIGN 5.2)."""
    model = model or None                          # '' (a qc.tsv cell) and None alike
    v = row.get(f"checkm2_{model}_completeness") if model else None
    v = _num(v) if v not in (None, "") else None
    if v is not None:
        return v
    if (row.get("checkm2_model") or None) == model:
        return _num(row.get("checkm2_completeness"))
    return None


def _bool(v):
    if isinstance(v, bool):
        return v
    return {"1": True, "True": True, "0": False, "False": False}.get(str(v))


def gate(prev, new, gate_params=None):
    """DESIGN 5.2. prev/new: QC rows (dicts, strings allowed) of the accepted version and the
    proposed one. Completeness is compared under the model CheckM2 chose for prev.
    Returns (accepted, detail)."""
    g = {**GATE, **(gate_params or {})}
    model = prev.get("checkm2_model") or None
    c0, c1 = _model_completeness(prev, model), _model_completeness(new, model)
    k0, k1 = _num(prev.get("checkm2_contamination")), _num(new.get("checkm2_contamination"))
    p0, p1 = _bool(prev.get("gunc_pass")), _bool(new.get("gunc_pass"))
    if None in (c0, c1, k0, k1):
        return False, {"reason": "missing CheckM2 values", "model": model}
    # deltas rounded to 6 digits before the limits: CheckM2 reports 2 decimals, and a raw float
    # difference exactly at a limit can land ~1e-15 past it (1.14 -> 2.14 is +1.0000000000000002)
    dcomp, dcont = round(c1 - c0, 6), round(k1 - k0, 6)
    dq = round(dcomp - g["q_weight"] * dcont, 6)
    reasons = []
    if dcont > g["max_contamination_rise"]:
        reasons.append(f"contamination +{dcont:.2f} > {g['max_contamination_rise']}")
    if p0 is True and p1 is False:
        reasons.append("GUNC pass True -> False")
    if dcomp < -g["max_completeness_drop"] and dq < 0:
        reasons.append(f"completeness {dcomp:.2f} < -{g['max_completeness_drop']} and "
                       f"Q {dq:.2f} < 0")
    detail = {"model": model, "d_completeness": round(dcomp, 3),
              "d_contamination": round(dcont, 3), "d_q": round(dq, 3),
              "gunc_pass": [p0, p1], "reason": "; ".join(reasons) or "accepted"}
    return not reasons, detail


# ------------------------------------------------------------------------------- CLI
def add_cli(sub):
    p = sub.add_parser("qc", help="CheckM2 (+GUNC, +CheckM1) for an iteration -> qc.tsv")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--iter", type=int, default=0)
    p.add_argument("--mags", nargs="*")
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--no-gunc", action="store_true")
    p.add_argument("--checkm1", action="store_true", help="also CheckM1 (~73 GB; iter0/final only)")
    p.set_defaults(fn=lambda a: run_qc(a.run_dir, a.iter, mags=a.mags or None,
                                       threads=a.threads, gunc=not a.no_gunc,
                                       checkm1=a.checkm1))
