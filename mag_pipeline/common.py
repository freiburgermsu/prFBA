"""mag_pipeline.common: paths, tool locations, naming, FASTA I/O, atomic writes, logging and
provenance shared by every stage of the MAG refinement pipeline.

The conventions here are frozen in DESIGN.md section 2; change them there first.

  * MAG id         '<sample>__<bin>' (e.g. 'R2A_B_H2O__maxbin2.Bin.033'); its FASTA is '<mag>.fa'.
  * contig name    '<mag>|<original contig id>' in every FASTA the pipeline writes, so a contig
                   keeps its origin when MAGs are pooled (the original id is the first word of
                   the source header).
  * unbinned contig '<sample>__unbinned|<original contig id>' (DESIGN.md section 2).
  * reference contig '<bvbrc genome id>|<accession>' in the reference DNA store.

Nothing here writes under FORBIDDEN_WRITE_ROOTS: every writer calls check_writable(), and an
in-place writer (one that does not replace the name atomically) passes in_place=True.
"""
from __future__ import annotations

import contextlib
import csv
import errno
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import time

PKG = os.path.dirname(os.path.abspath(__file__))
PRFBA = os.path.dirname(PKG)
if PRFBA not in sys.path:
    sys.path.insert(0, PRFBA)
DOCS = os.path.expanduser("~/Documents")


def _env(name, default):
    """MAGP_<NAME> overrides a default path (tests, other machines)."""
    return os.environ.get(f"MAGP_{name}", default)


# ------------------------------------------------------------------------------ tools
PYTHON = _env("PYTHON", os.path.join(DOCS, "py_venv/bin/python"))
MINIMAP2 = _env("MINIMAP2", os.path.join(
    DOCS, "EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2"))
SKANI = _env("SKANI", os.path.join(PRFBA, "bin/skani"))
ROLLOUT_LOCAL = os.path.join(DOCS, "salterns_rollout_local")
ROLLOUT = os.path.join(ROLLOUT_LOCAL, "rollout")
CHECKM2_ENV = _env("CHECKM2_ENV", os.path.join(ROLLOUT_LOCAL, "envs/checkm2"))
CHECKM2_DB = _env("CHECKM2_DB", os.path.join(
    ROLLOUT_LOCAL, "refdata/checkm2/CheckM2_database/uniref100.KO.1.dmnd"))
GUNC_ENV = _env("GUNC_ENV", os.path.join(ROLLOUT_LOCAL, "envs/bt_gunc"))
GUNC_DB = _env("GUNC_DB", os.path.join(ROLLOUT_LOCAL, "refdata/gunc/gunc_db_progenomes2.1.dmnd"))
CHECKM1_ENV = _env("CHECKM1_ENV", os.path.join(ROLLOUT_LOCAL, "envs/bt_checkm1"))
CHECKM1_DATA = _env("CHECKM1_DATA", os.path.join(ROLLOUT_LOCAL, "refdata/checkm1"))
BT_MAP_ENV = _env("BT_MAP_ENV", os.path.join(ROLLOUT_LOCAL, "envs/bt_map"))

# ------------------------------------------------------------------------- references
GTDB_SKANI_DB = _env("GTDB_SKANI_DB", os.path.join(PRFBA, "skani_db/skani_gtdb_r226-v0.3"))
GTDB_DB_NAME = "gtdb_r226"
GTDB_TAXONOMY = [os.path.join(PRFBA, "skani_db/gtdb_r226/bac120_taxonomy_r226.tsv.gz"),
                 os.path.join(PRFBA, "skani_db/gtdb_r226/ar53_taxonomy_r226.tsv.gz")]
ACC_MAP = _env("ACC_MAP", os.path.join(PRFBA, "reference_maps/gtdb_r226_acc_to_bvbrc.tsv.gz"))
SHARED_GENOME_CACHE = os.path.join(PRFBA, "bvbrc_cache/kbase_genome_cache")  # read-only here

# ------------------------------------------------------------------ pipeline storage
CACHE_ROOT = _env("CACHE", os.path.join(PKG, "cache"))
GENOME_CACHE = os.path.join(CACHE_ROOT, "genomes")        # {gid}.json source genome dicts
REF_CONTIGS = os.path.join(CACHE_ROOT, "ref_contigs")      # {gid}.fna + {gid}.json stamp
# a second reference DNA store, off unless MAGP_REF_CONTIGS_FETCH names a directory: refs.ensure_ref_contig reads
# REF_CONTIGS first, then this store, and writes the genomes it fetches here instead of into REF_CONTIGS. It is no
# REFDB source (refdb.SOURCES), so fetching a reference does not change the set steps 7-9 search (refine-first
# merge, Andrew 2026-12-28: new fetches go to a separate folder; one reference set for every sample).
REF_CONTIGS_FETCH = _env("REF_CONTIGS_FETCH", "")
RUNS_ROOT = _env("RUNS", os.path.join(PKG, "runs"))
# gene DNA and proteins of the source genomes (gene_seqs.py store, one per machine): every probabilistic
# genome the pipeline builds carries its genes' DNA (Andrew, 2026-12-10: "yes, add DNA to all generated
# probabilistic genomes"). An empty MAGP_GENE_SEQS_STORE turns it off (unit tests).
GENE_SEQS_STORE = _env("GENE_SEQS_STORE", "/mnt/hot/mag_gene_seqs")
# verified DNA versions of genomes built before that (analysis/gene_dna): <root>/<sample>/manifest.json
GENE_DNA_REBUILDS = _env("GENE_DNA_REBUILDS", "/mnt/hot/mag_genomes_dna")

# finished, shared state that other analyses read: never written by this pipeline
FORBIDDEN_WRITE_ROOTS = tuple(os.path.realpath(p) for p in (
    ROLLOUT,                                              # rollout/<S>/, qc/new/, mags_kept/
    os.path.join(PRFBA, "bvbrc_cache"),                   # shared BV-BRC cache
    os.path.join(DOCS, "salterns/reassembly_2026"),       # rollout_final, coasm_final, work/
    os.path.join(DOCS, "unassembled_nt_lca"),             # GPU campaign outputs
))


def physical_path(path):
    """`path` with its parent directory resolved as the OS resolves it (symlinks first, then
    '..'; os.path.abspath would collapse 'link/..' textually) and its own name kept: where a
    write that replaces the name (os.replace) lands."""
    return os.path.join(os.path.realpath(os.path.dirname(path) or "."), os.path.basename(path))


def check_writable(path, in_place=False):
    """Raise PermissionError if a write to `path` would land under a forbidden root. The path
    is judged physically through its parent directory (physical_path), so a symlink that an
    atomic writer replaces (os.replace on the link itself) is judged by where it lives, not by
    its target. An in-place writer (append mode, a copy or write onto the name) would follow
    such a link instead: it passes in_place=True, and a symlink at `path` is refused. Every
    writer in the package calls this; returns `path`."""
    parent = os.path.dirname(physical_path(path))
    for root in FORBIDDEN_WRITE_ROOTS:
        if parent == root or parent.startswith(root + os.sep):
            raise PermissionError(f"mag_pipeline never writes under {root}: {path}")
    if in_place and os.path.islink(path):
        raise PermissionError(f"refusing to write in place through symlink {path} "
                              f"(-> {os.readlink(path)})")
    return path


# ---------------------------------------------------------------------------- naming
SEP = "|"
MAG_SEP = "__"
UNBINNED = "unbinned"
FASTA_EXT = re.compile(r"\.(fa|fna|fasta)(\.gz)?$")


def mag_id(sample, bin_name):
    return f"{sample}{MAG_SEP}{bin_name}"


def contig_name(mag, contig):
    if SEP in mag:
        raise ValueError(f"MAG id may not contain {SEP!r}: {mag}")
    return f"{mag}{SEP}{contig}"


def split_contig_name(name):
    """'<mag>|<contig>' -> (mag, contig). The original contig id may itself contain '|'
    (it is everything after the first separator)."""
    mag, sep, contig = name.partition(SEP)
    if not sep or not mag or not contig:
        raise ValueError(f"not a pipeline contig name ('<mag>|<contig>'): {name!r}")
    return mag, contig


def fasta_stem(path):
    return FASTA_EXT.sub("", os.path.basename(path))


def list_fastas(directory):
    return sorted(os.path.join(directory, f) for f in os.listdir(directory)
                  if FASTA_EXT.search(f) and not f.startswith("."))


# --------------------------------------------------------------------------- file I/O
def open_text(path, mode="rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode.replace("t", "") if "b" in mode else mode)


def read_fasta(path):
    """Yield (name, description, sequence); name is the header's first word (it ends at any
    whitespace, a tab included). Sequence is upper-cased with all whitespace removed, inside
    lines too."""
    name, desc, chunks = None, "", []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, desc, "".join(chunks).upper()
                parts = line[1:].strip().split(None, 1)
                name = parts[0] if parts else ""
                desc = parts[1] if len(parts) > 1 else ""
                chunks = []
            else:
                chunks.append("".join(line.split()))
    if name is not None:
        yield name, desc, "".join(chunks).upper()


def fasta_lengths(path):
    return {n: len(s) for n, _, s in read_fasta(path)}


@contextlib.contextmanager
def atomic_open(path, mode="w"):
    """Write to '<path>.tmp.<pid>' and os.replace it onto path on success; on any error the
    temp file is removed and the target is left untouched. The check, the directory creation,
    the temp file and the replace all use one location, physical_path(path), so what is
    judged is what is written; the temp file is written in place, so a symlink sitting at its
    name is refused."""
    real = physical_path(path)
    check_writable(path)
    tmp = f"{real}.tmp.{os.getpid()}"
    check_writable(tmp, in_place=True)
    os.makedirs(os.path.dirname(real), exist_ok=True)
    try:
        if path.endswith(".gz") and "b" not in mode:
            fh = gzip.open(tmp, "wt", compresslevel=6)
        else:
            fh = open(tmp, mode)
        with fh:
            yield fh
        os.replace(tmp, real)
    except BaseException:
        with contextlib.suppress(OSError):
            os.remove(tmp)
        raise


def write_fasta(path, records, width=80):
    """records: iterable of (name, sequence) or (name, description, sequence)."""
    n = 0
    with atomic_open(path) as fh:
        for rec in records:
            name, seq = rec[0], rec[-1]
            desc = rec[1] if len(rec) == 3 and rec[1] else ""
            fh.write(f">{name}{' ' + desc if desc else ''}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")
            n += 1
    return n


def write_json(path, obj, indent=1):
    with atomic_open(path) as fh:
        json.dump(obj, fh, indent=indent, default=_json_default)
        fh.write("\n")
    return path


def _json_default(o):
    if hasattr(o, "item"):          # numpy scalars
        return o.item()
    if isinstance(o, (set, frozenset)):
        return sorted(o)
    raise TypeError(f"not JSON serializable: {type(o).__name__}")


def read_json(path):
    with open_text(path) as fh:
        return json.load(fh)


def _cell(v):
    if v is None:
        return ""
    if hasattr(v, "item") and not isinstance(v, (list, tuple, set, dict)):
        v = v.item()                 # numpy scalar -> Python (NumPy 2 repr is 'np.float64(..)')
    if isinstance(v, bool):
        return "1" if v else "0"
    if isinstance(v, float):
        return "" if v != v else repr(round(float(v), 6))
    if isinstance(v, (list, tuple, set)):
        return ";".join(str(x) for x in v)
    return str(v)


def write_tsv(path, rows, columns):
    """rows: iterable of dicts; columns: the frozen column order (extra keys are an error,
    missing keys are written empty)."""
    cols = list(columns)
    n = 0
    with atomic_open(path) as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            extra = set(r) - set(cols)
            if extra:
                raise KeyError(f"{path}: columns not in the schema: {sorted(extra)}")
            fh.write("\t".join(_cell(r.get(c)) for c in cols) + "\n")
            n += 1
    return n


def read_tsv(path):
    """Rows of a tab-separated table as dicts keyed by its header. Cells are taken verbatim
    (csv.QUOTE_NONE), the mirror of write_tsv, which writes cells raw: with csv's default
    quoting a cell starting with '"' would be unquoted, and an unbalanced one would swallow
    the rows after it."""
    with open_text(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))


# --------------------------------------------------------------------------- logging
def now_ct():
    """Local wall time; FM, TF and poplar clocks are America/Chicago (labelled CST/CDT)."""
    return time.strftime("%Y-%m-%d %H:%M:%S %Z")


def log(msg, stage=None):
    print(f"[magp {now_ct()}{' ' + stage if stage else ''}] {msg}", file=sys.stderr, flush=True)


def run(cmd, *, log_path=None, env=None, cwd=None, check=True, stage="run"):
    """subprocess.run with stderr (and stdout when log_path is given) appended to log_path.
    `stage` labels this call's log line (DESIGN.md section 2). The log is appended in place,
    so a symlink at log_path is refused (check_writable(in_place=True); the open does not
    follow one either, O_NOFOLLOW)."""
    log("run: " + " ".join(str(c) for c in cmd), stage)
    if log_path:
        check_writable(log_path, in_place=True)
        try:
            fd = os.open(log_path, os.O_WRONLY | os.O_APPEND | os.O_CREAT | os.O_NOFOLLOW,
                         0o666)
        except OSError as exc:
            if exc.errno == errno.ELOOP:
                raise PermissionError(f"refusing to append through symlink {log_path}") from exc
            raise
        with os.fdopen(fd, "a") as lh:
            r = subprocess.run([str(c) for c in cmd], stdout=lh, stderr=subprocess.STDOUT,
                               env=env, cwd=cwd)
    else:
        r = subprocess.run([str(c) for c in cmd], env=env, cwd=cwd)
    if check and r.returncode != 0:
        raise RuntimeError(f"command failed ({r.returncode}): {' '.join(map(str, cmd))}"
                           + (f"; see {log_path}" if log_path else ""))
    return r.returncode


# ------------------------------------------------------------------------ provenance
def sha256_file(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def file_stamp(path):
    """{path, sha256, size, mtime_ns} of an input or output file; None if it is missing."""
    if not path or not os.path.isfile(path):
        return None
    st = os.stat(path)
    return {"path": os.path.abspath(path), "sha256": sha256_file(path), "size": st.st_size,
            "mtime_ns": st.st_mtime_ns}


def _git(*args):
    try:
        r = subprocess.run(["git", "-C", PRFBA, *args], capture_output=True, text=True,
                           timeout=30)
        return r.stdout if r.returncode == 0 else None
    except Exception:
        return None


PRFBA_MODULES = ("mag_skani_hits.py", "select_references.py", "build_synthetic_genomes.py",
                 "prefetch_gene_families.py", "mag_read_lca.py",
                 "pfunc_estimator.py",        # imported by build_synthetic_genomes (build_for_asv)
                 "ncbi_taxdump.py")           # taxdump + retired taxids (merged.dmp) for all of them

# Modules outside prFBA that its modules import: hashed under 'external_modules' (no git status;
# they are not in prFBA's repository, so they do not set 'dirty'). build_synthetic_genomes.py
# puts _MERGE_DIR (~/Documents/codiffusion_bioreactor) on sys.path and imports
# bvbrc_to_kbase_genome, whose LocalGenomeConverter builds every synthetic genome.
EXTERNAL_MODULES = {
    "bvbrc_to_kbase_genome": _env("KB_CONVERTER", os.path.join(
        DOCS, "codiffusion_bioreactor", "bvbrc_to_kbase_genome.py")),
}


def _external_modules():
    """{module: {path, sha256}} for EXTERNAL_MODULES: the file this process imported when the
    module is loaded, else its expected path; sha256 'missing' when there is no such file."""
    out = {}
    for name, expected in EXTERNAL_MODULES.items():
        p = os.path.abspath(getattr(sys.modules.get(name), "__file__", None) or expected)
        out[name] = {"path": p, "sha256": sha256_file(p) if os.path.isfile(p) else "missing"}
    return out


def code_provenance(extra=()):
    """{git_head, dirty, files: {relpath: {sha256, git_status}}, external_modules: {module:
    {path, sha256}}} for the package's modules, the prFBA modules it imports and the modules
    outside prFBA those import. git_status is `git status --porcelain`'s code ('' = clean,
    '??' = untracked; untracked counts as dirty because no commit holds it)."""
    paths = sorted(os.path.join(PKG, f) for f in os.listdir(PKG) if f.endswith(".py"))
    paths += [os.path.join(PRFBA, f) for f in PRFBA_MODULES]
    paths += [os.path.abspath(p) for p in extra]
    head = _git("rev-parse", "HEAD")
    files, dirty = {}, False
    for p in paths:
        if not os.path.isfile(p):
            continue
        rel = os.path.relpath(p, PRFBA)
        st = _git("status", "--porcelain", "--", rel)
        code = None if st is None else (st.splitlines()[0][:2] if st.strip() else "")
        dirty = dirty or bool(code)
        files[rel] = {"sha256": sha256_file(p), "git_status": code}
    return {"git_head": head.strip() if head else None, "dirty": dirty, "files": files,
            "external_modules": _external_modules(), "recorded": now_ct()}


_TOOL_VERSIONS = {}


def tool_version(binary, *args):
    """First line of `<binary> <args>` (cached), e.g. tool_version(MINIMAP2, '--version')."""
    key = (binary, args)
    if key not in _TOOL_VERSIONS:
        try:
            r = subprocess.run([binary, *args], capture_output=True, text=True, timeout=60)
            out = (r.stdout or r.stderr).strip().splitlines()
            _TOOL_VERSIONS[key] = out[0] if out else None
        except Exception as exc:
            _TOOL_VERSIONS[key] = f"unavailable: {type(exc).__name__}"
    return _TOOL_VERSIONS[key]
