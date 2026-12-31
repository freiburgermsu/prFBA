#!/usr/bin/env python3
"""Stage the novel-organism database members (runs/novel_mag_db, classes C + B-self) in KBDL for Chris Henry's review.

Andrew 2026-12-08 ~10:20 AM CST: "go through building the novel organisms, running GTDB-tk if needed on FM, and then add
the novel organisms via KBDL for Chris to review."

This tool only UPLOADS and VERIFIES private GenomeArchive objects. Uploads are reversible (DELETE /objects/{id}).
It never submits KBDLBuildGenome and never calls /clearinghouse/*/register: KBDL dedups builds by content hash, so the
first build fixes the gene caller and the taxonomy for good, and that choice is left to Andrew and Chris.

  plan    -> <out>/kbdl/archive_plan.tsv: archives of <= 25 members, one class and one quality tier per archive (C
             first, then B-self; 'keep' = the pipeline's keep_final: CheckM2 completeness >= 50, contamination < 10,
             GUNC pass; 'low' = the rest), members sorted by genome_id, so a build can be limited to 'keep' archives. Each member is nmag_<sha[:16]>.fna, the byte-exact query FASTA; its sha256 is
             checked against the classes table. predicted_content_hash is KBDL's content hash
             (genome_normalize.render_canonical_fasta: '>' + first header token, upper-case sequence wrapped at 60, file
             order; sha256), so a later build can be checked member by member, as the wetland driver did.
  upload  -> deterministic .tar.xz per archive (<out>/kbdl/archives/). GET /objects/{sha} first, then POST /objects
             (GenomeArchive, private); the upload job's result must equal the local sha256. GET /objects/{id} must be a
             private GenomeArchive, and /files must list exactly the members, with their sizes. Then, per member,
             GET /objects/{predicted_content_hash}: 404 means KBDL has never built this assembly. Ledger:
             <out>/kbdl/ledger.json.
Token: read from stdin, never written anywhere. KBDL is reached through an ssh tunnel to poplar:8791 (--base).
  review  -> <out>/kbdl/review_manifest.tsv for Chris: class, quality, GTDB-Tk R232, species cluster, closest relative
             (B-self: the self-derived genome), and what a KBDL build against GTDB R232 would name it (KBDL's rule: top
             skani hit at ANI > 95, no AF gate, else 'unk').
  supersede -> <out>/kbdl/superseded.tsv: members of an earlier plan that left the database or changed class or tier
             (an addendum leaves the earlier archives as they are, so this table is what tells the reviewer).
Addendum (2026-12-31, Andrew's Q2 "upload an addendum"): plan --exclude-plan <old archive_plan.tsv> --prefix <new prefix>
plans only the members that the earlier archives lack; the earlier archives are never deleted or rewritten.
Usage: kbdl_novel_upload.py plan [--out O] [--exclude-plan OLD_PLAN --prefix P]
       kbdl_novel_upload.py upload [--out O] [--base http://localhost:18791] [--only NAME ...] < ~/.kbase/token
Pattern and checks follow MicrobiomeNotebooks/wetland/kbdl_build/kbdl_build_driver.py (pack_archive, ensure_uploaded,
verify_object).
"""
import argparse, csv, datetime, hashlib, io, json, lzma, os, sys, tarfile, time

OUT = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/novel_mag_db"
CLASSES = ("C", "B-self")
PER_ARCHIVE = 25
TAG = {"C": "C", "B-self": "Bself"}


def now():
    return datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z")


def read_fasta_records(path):
    hdr, seq, out = None, [], []
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if hdr is not None:
                out.append((hdr, "".join(seq)))
            h = line[1:].strip()
            hdr, seq = (h.split()[0] if h else ""), []
        elif hdr is not None:
            seq.append(line)
    if hdr is not None:
        out.append((hdr, "".join(seq)))
    return out


def kbdl_content_hash(path):
    lines = []
    for cid, s in read_fasta_records(path):
        lines.append(">" + cid)
        s = s.upper()
        lines += [s[i:i + 60] for i in range(0, len(s), 60)]
    text = "\n".join(lines)
    return hashlib.sha256(((text + "\n") if text else "").encode()).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def plan(out, exclude_plan=None, prefix="salterns_novel"):
    rows = list(csv.DictReader(open(os.path.join(out, "final", "classes.tsv")), delimiter="\t"))
    rows = [r for r in rows if r["class"] in CLASSES]
    by = {}
    for r in rows:
        by.setdefault(r["sha256"], r)
    if exclude_plan:                                     # an addendum: leave out members uploaded in an earlier plan
        done = {r["sha256"] for r in csv.DictReader(open(exclude_plan), delimiter="\t")}
        by = {s: r for s, r in by.items() if s not in done}
        if not by:
            raise SystemExit(f"every member is already in {exclude_plan}")
    plan_rows = []
    for cls, keep in ((c, k) for c in CLASSES for k in ("1", "0")):
        mem = sorted((r for r in by.values() if r["class"] == cls and r["keep"] == keep), key=lambda r: r["sha256"][:16])
        if not mem:
            continue
        n_arch = -(-len(mem) // PER_ARCHIVE)
        size = -(-len(mem) // n_arch)                    # even split, <= PER_ARCHIVE each
        for k in range(n_arch):
            name = f"{prefix}_{TAG[cls]}_{'keep' if keep == '1' else 'low'}_{k + 1:02d}"
            for r in mem[k * size:(k + 1) * size]:
                fa = os.path.join(out, "query_fasta", f"{r['sha256']}.fa")
                if sha256_file(fa) != r["sha256"]:
                    raise SystemExit(f"{fa}: sha256 differs from the classes table")
                recs = read_fasta_records(fa)
                ids = [c for c, _ in recs]
                if len(set(ids)) != len(ids) or any(not c for c in ids):
                    raise SystemExit(f"{fa}: empty or duplicate contig ids")
                plan_rows.append(dict(archive_name=name, cls=cls, keep=r["keep"], hq=r["hq"],
                                      checkm2_completeness=r["checkm2_completeness"],
                                      checkm2_contamination=r["checkm2_contamination"],
                                      genome_id=f"nmag_{r['sha256'][:16]}",
                                      member_name=f"nmag_{r['sha256'][:16]}.fna", sha256=r["sha256"],
                                      predicted_content_hash=kbdl_content_hash(fa), mag=r["mag"], sample=r["sample"],
                                      bp=sum(len(s) for _, s in recs), n_contigs=len(recs),
                                      size_bytes=os.path.getsize(fa)))
    assert len(plan_rows) == len(by) and len({p["member_name"] for p in plan_rows}) == len(plan_rows)
    d = os.path.join(out, "kbdl")
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, "archive_plan.tsv")
    with open(p + ".tmp", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(plan_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(plan_rows)
    os.replace(p + ".tmp", p)
    n = {}
    for r in plan_rows:
        n[r["archive_name"]] = n.get(r["archive_name"], 0) + 1
    print(f"[{now()}] {len(plan_rows)} members in {len(n)} archives: {n}")


def pack_archive(out, name, members):
    path = os.path.join(out, "kbdl", "archives", name + ".tar.xz")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    raw = io.BytesIO()
    with tarfile.open(fileobj=raw, mode="w", format=tarfile.GNU_FORMAT) as tf:
        for m in members:
            data = open(os.path.join(out, "query_fasta", m["sha256"] + ".fa"), "rb").read()
            assert hashlib.sha256(data).hexdigest() == m["sha256"]
            ti = tarfile.TarInfo(m["member_name"])
            ti.size, ti.mtime, ti.mode, ti.uid, ti.gid, ti.uname, ti.gname = len(data), 0, 0o644, 0, 0, "", ""
            tf.addfile(ti, io.BytesIO(data))
    xz = lzma.compress(raw.getvalue(), format=lzma.FORMAT_XZ, preset=6)
    with open(path + ".tmp", "wb") as fh:
        fh.write(xz)
    os.replace(path + ".tmp", path)
    return path, hashlib.sha256(xz).hexdigest()


def upload(out, base, only):
    import requests
    token = sys.stdin.read().strip()
    if not token:
        raise SystemExit("no token on stdin")
    S = requests.Session()
    S.headers["Authorization"] = f"Bearer {token}"
    S.headers["User-Agent"] = "prFBA-research-client/1.0"

    def get(path, timeout=120):
        for i in range(6):
            try:
                r = S.get(base + path, timeout=timeout)
            except requests.RequestException as e:
                print(f"  WARN GET {path}: {e!s:.120}; retry", flush=True)
                time.sleep(10 * 2 ** i)
                continue
            if r.status_code >= 500:
                time.sleep(10 * 2 ** i)
                continue
            return r
        raise SystemExit(f"GET {path}: giving up")

    r = get("/health")
    print(f"[{now()}] /health {r.status_code} {r.text[:120]}", flush=True)
    rows = list(csv.DictReader(open(os.path.join(out, "kbdl", "archive_plan.tsv")), delimiter="\t"))
    archives = {}
    for r_ in rows:
        archives.setdefault(r_["archive_name"], []).append(r_)
    lp = os.path.join(out, "kbdl", "ledger.json")
    ledger = json.load(open(lp)) if os.path.exists(lp) else {"archives": {}, "members": {}}

    def save():
        with open(lp + ".tmp", "w") as fh:
            json.dump(ledger, fh, indent=1, sort_keys=True)
        os.replace(lp + ".tmp", lp)

    for name, mem in archives.items():
        if only and name not in only:
            continue
        rec = ledger["archives"].get(name, {})
        if rec.get("state") == "verified":
            print(f"[{now()}] {name}: verified earlier ({rec['object_id'][:16]}...)", flush=True)
            continue
        path, sha = pack_archive(out, name, mem)
        if rec.get("object_id") and rec["object_id"] != sha:
            raise SystemExit(f"{name}: archive bytes changed since the last upload ({rec['object_id']} -> {sha})")
        rec.update(object_id=sha, path=path, bytes=os.path.getsize(path), members=len(mem), cls=mem[0]["cls"])
        r = get(f"/objects/{sha}")
        if r.status_code != 200:
            with open(path, "rb") as fh:
                r = S.post(base + "/objects", files={"file": (name + ".tar.xz", fh)}, timeout=1800,
                           data={"object_type": "GenomeArchive", "name": name, "visibility": "private",
                                 "transform": "none"})
            if r.status_code == 202:
                j = r.json()
                if j.get("expected_object_id") != sha:
                    raise SystemExit(f"{name}: expected_object_id {j.get('expected_object_id')} != local {sha}")
                rec["upload_job"] = j["job_id"]
                ledger["archives"][name] = rec
                save()
                while True:
                    st = get(f"/jobs/{j['job_id']}").json()
                    if st.get("state") in ("completed", "failed"):
                        break
                    time.sleep(5)
                if st["state"] == "failed":
                    raise SystemExit(f"{name}: upload job {j['job_id']} failed: {st.get('failure')}")
                res = get(f"/jobs/{j['job_id']}/result").json()
                if res.get("object_id") != sha:
                    raise SystemExit(f"{name}: upload result object_id {res.get('object_id')} != {sha}")
            elif r.status_code != 201:
                raise SystemExit(f"{name}: upload HTTP {r.status_code} {r.text[:300]}")
        o = get(f"/objects/{sha}")
        if o.status_code != 200:
            raise SystemExit(f"{name}: GET /objects -> {o.status_code}")
        o = o.json()
        if o.get("object_type") != "GenomeArchive" or o.get("visibility") != "private":
            raise SystemExit(f"{name}: object type/visibility {o.get('object_type')}/{o.get('visibility')}")
        files = {f["name"]: f.get("size_bytes") for f in get(f"/objects/{sha}/files").json()}
        want = {m["member_name"]: int(m["size_bytes"]) for m in mem}
        if files != want:
            raise SystemExit(f"{name}: file listing mismatch ({len(files)} listed vs {len(want)} expected)")
        rec.update(state="verified", verified=now())
        ledger["archives"][name] = rec
        for m in mem:
            c = get(f"/objects/{m['predicted_content_hash']}").status_code
            ledger["members"][m["genome_id"]] = dict(archive=name, predicted_content_hash=m["predicted_content_hash"],
                                                    already_in_kbdl=(c == 200), probe_status=c)
        save()
        known = sum(ledger["members"][m["genome_id"]]["already_in_kbdl"] for m in mem)
        print(f"[{now()}] {name}: verified {sha[:16]}... ({len(mem)} members, {rec['bytes']/1e6:.1f} MB); "
              f"members already built in KBDL: {known}", flush=True)
    n = sum(v.get("state") == "verified" for v in ledger["archives"].values())
    k = sum(v["already_in_kbdl"] for v in ledger["members"].values())
    print(f"[{now()}] done: {n}/{len(archives)} archives verified; {k} of {len(ledger['members'])} members already "
          f"built in KBDL", flush=True)


def supersede(out, old_plan, merge_actions=None):
    """<out>/kbdl/superseded.tsv: the members of an earlier plan that are no longer members, or whose class or quality
    tier changed. Their archives are left as they are (no DELETE); this table is what tells a reviewer (no HTTP)."""
    now_rows = {}
    for r in csv.DictReader(open(os.path.join(out, "final", "classes.tsv")), delimiter="\t"):
        now_rows.setdefault(r["sha256"], r)
    act = {}
    if merge_actions:                                    # genome_id -> merge action (e.g. withdraw, trim)
        act = {r["genome_id"]: r["merge_action"] for r in csv.DictReader(open(merge_actions), delimiter="\t")}
    rows = []
    for p in csv.DictReader(open(old_plan), delimiter="\t"):
        n = now_rows.get(p["sha256"])
        member = n is not None and n["class"] in CLASSES
        if member and n["class"] == p["cls"] and n["keep"] == p["keep"]:
            continue
        change = ("not a member now" if not member else
                  "; ".join(x for x in ((f"class {p['cls']} -> {n['class']}" if n["class"] != p["cls"] else ""),
                                        (f"keep {p['keep']} -> {n['keep']}" if n["keep"] != p["keep"] else "")) if x))
        rows.append(dict(genome_id=p["genome_id"], old_archive=p["archive_name"], sample=p["sample"], mag=p["mag"],
                         old_cls=p["cls"], old_keep=p["keep"], old_hq=p["hq"],
                         now_class=(n["class"] if n else ""), now_keep=(n["keep"] if n else ""),
                         now_hq=(n["hq"] if n else ""), merge_action=act.get(p["genome_id"], ""), change=change))
    d = os.path.join(out, "kbdl")
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, "superseded.tsv")
    fields = ["genome_id", "old_archive", "sample", "mag", "old_cls", "old_keep", "old_hq", "now_class", "now_keep",
              "now_hq", "merge_action", "change"]
    with open(path + ".tmp", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".tmp", path)
    n_out = sum(r["change"] == "not a member now" for r in rows)
    print(f"[{now()}] {path}: {len(rows)} rows ({n_out} no longer members, {len(rows) - n_out} changed)")
    return rows


def review(out):
    """<out>/kbdl/review_manifest.tsv: one row per uploaded member, for Chris's review (no HTTP)."""
    import glob
    plan_rows = list(csv.DictReader(open(os.path.join(out, "kbdl", "archive_plan.tsv")), delimiter="\t"))
    cls_rows = {r["sha256"]: r for r in csv.DictReader(open(os.path.join(out, "final", "classes.tsv")), delimiter="\t")}
    led = json.load(open(os.path.join(out, "kbdl", "ledger.json")))
    gt = {}
    for f in glob.glob(os.path.join(out, "gtdbtk", "gtdbtk.*.summary.tsv")):
        for r in csv.DictReader(open(f), delimiter="\t"):
            gt[r["user_genome"]] = r
    man = os.path.join(out, "db", "manifest.tsv")
    man = {r["genome_id"]: r for r in csv.DictReader(open(man), delimiter="\t")} if os.path.exists(man) else {}
    tax = {}
    for line in open(os.path.join(os.path.expanduser("~"), "Documents", "gtdbtk_data", "release232", "taxonomy",
                                  "gtdb_taxonomy.tsv")):
        acc, lin = line.rstrip("\n").split("\t")
        tax[acc[3:]] = lin
    rows = []
    for p in plan_rows:
        c, g = cls_rows[p["sha256"]], gt.get(p["genome_id"], {})
        kb = dict(kbdl_r232_top_hit="", kbdl_r232_top_ani="", kbdl_r232_top_af_query="", kbdl_r232_call="unk")
        hits = [r for r in csv.DictReader(open(os.path.join(out, "search_cache", "gtdb_r232", p["sha256"] + ".tsv")),
                                          delimiter="\t")
                if float(r["Align_fraction_query"]) > 15 or float(r["Align_fraction_ref"]) > 15]  # skani's default
        if hits:
            h = max(hits, key=lambda r: float(r["ANI"]))
            acc = "_".join(os.path.basename(h["Ref_file"]).split("_")[:2])
            kb = dict(kbdl_r232_top_hit=acc, kbdl_r232_top_ani=h["ANI"], kbdl_r232_top_af_query=h["Align_fraction_query"],
                      kbdl_r232_call=(tax.get(acc, "?").split(";")[-1] if float(h["ANI"]) > 95 else "unk"))
        lm = led["members"].get(p["genome_id"], {})
        rows.append(dict(
            genome_id=p["genome_id"], archive_name=p["archive_name"],
            archive_object_id=led["archives"].get(p["archive_name"], {}).get("object_id", ""),
            member_name=p["member_name"], cls=p["cls"], keep=p["keep"], hq=p["hq"], sample=p["sample"], mag=p["mag"],
            bp=p["bp"], n_contigs=p["n_contigs"], checkm2_completeness=p["checkm2_completeness"],
            checkm2_contamination=p["checkm2_contamination"],
            gtdbtk_r232=g.get("classification", ""), gtdbtk_method=g.get("classification_method", ""),
            gtdbtk_closest_ref=g.get("closest_genome_reference", ""), gtdbtk_closest_ani=g.get("closest_genome_ani", ""),
            gtdbtk_warnings=g.get("warnings", ""),
            species_cluster=man.get(p["genome_id"], {}).get("species_cluster", ""),
            is_representative=man.get(p["genome_id"], {}).get("is_representative", ""),
            best_relative=c["best_any_ref"], best_relative_db=c["best_any_db"], best_relative_ani=c["best_any_ani"],
            best_relative_af_query=c["best_any_af_query"], best_relative_self_derived=c["best_self_derived"],
            **kb, kbdl_content_hash=p["predicted_content_hash"],
            already_in_kbdl=lm.get("already_in_kbdl", "")))
    path = os.path.join(out, "kbdl", "review_manifest.tsv")
    with open(path + ".tmp", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".tmp", path)
    print(f"[{now()}] {path}: {len(rows)} rows; GTDB-Tk calls {sum(bool(r['gtdbtk_r232']) for r in rows)}; "
          f"KBDL R232 would name {sum(r['kbdl_r232_call'] != 'unk' for r in rows)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("action", choices=("plan", "upload", "review", "supersede"))
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--base", default="http://localhost:18791")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--exclude-plan", help="plan: leave out the members of this earlier archive_plan.tsv (an addendum)")
    ap.add_argument("--prefix", default="salterns_novel", help="plan: archive name prefix")
    ap.add_argument("--old-plan", help="supersede: the earlier archive_plan.tsv")
    ap.add_argument("--merge-actions", help="supersede: TSV with genome_id and merge_action columns")
    a = ap.parse_args()
    if a.action == "plan":
        plan(a.out, a.exclude_plan, a.prefix)
    elif a.action == "upload":
        upload(a.out, a.base, set(a.only or ()))
    elif a.action == "supersede":
        if not a.old_plan:
            raise SystemExit("supersede needs --old-plan")
        supersede(a.out, a.old_plan, a.merge_actions)
    else:
        review(a.out)
