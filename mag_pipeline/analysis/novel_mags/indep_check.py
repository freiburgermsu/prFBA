"""Disclosure check on the hit genomes provenance() calls independent (self_derived 0): is any from the
salterns study or site by another route than the declared rule's (a)-(c)? Reads each genome's BioSample
(NCBI efetch, which also serves SAMEA/SAMD) and flags: a BioProject, IMG or GOLD id of our 39 samples;
geo/title text naming South San Francisco or salt ponds; lat_lon within 0.5 degree of the ponds (37.50 N,
122.13 W). The declared rule is unchanged; this only reports. Output: runs/novel_mag_db/evidence/indep/."""
import csv, json, os, re, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", ".."))
from mag_pipeline import novel_db as N, common as C  # noqa: E402

OUT = os.path.join(N.OUT, "evidence", "indep")
man = list(csv.DictReader(open(N.SALTERNS_MANIFEST), delimiter="\t"))
OURS = {k: r["sample"] for r in man for k in (r["bioproject"], r["img"], r["gold"], r["srr"], r["biosample"]) if k}
SITE = re.compile(r"south san francisco|salt pond|saltern|san francisco bay|alviso|redwood city|newark, ca", re.I)


def field(text, name):
    m = re.search(rf'attribute_name="{name}"[^>]*>([^<]*)', text)
    return m.group(1) if m else ""


def near(latlon):
    m = re.match(r"\s*([\d.]+)\s*([NS])\s+([\d.]+)\s*([EW])", latlon or "")
    if not m:
        return False
    lat = float(m.group(1)) * (1 if m.group(2) == "N" else -1)
    lon = float(m.group(3)) * (1 if m.group(4) == "E" else -1)
    return abs(lat - 37.50) <= 0.5 and abs(lon + 122.13) <= 0.5


def main():
    os.makedirs(OUT, exist_ok=True)
    prov = N.read_provenance(N.OUT)
    rows = []
    for ref, p in sorted(prov.items()):
        if p["self_derived"] != "0":
            continue
        bs = p["biosample"]
        text = N._get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id={bs}") if bs else ""
        time.sleep(0.4)
        title = (re.search(r"<Title>([^<]*)", text) or [None, ""])[1]
        bp = ",".join(re.findall(r'target="bioproject"[^>]*label="([^"]+)"', text))
        geo, ll = field(text, "geo_loc_name"), field(text, "lat_lon")
        ids = set(re.findall(r"\b(?:PRJ[NED][A-Z]\d+|33000\d{5}|Gp\d{7}|SRR\d+|SAM[NED][A-Z]?\d+)\b", text))
        ours = sorted({OURS[i] for i in ids if i in OURS})
        flag = ("ours_id" if ours else "site_text" if SITE.search(" ".join((title, geo))) else
                "near" if near(ll) else "")
        rows.append(dict(ref=ref, biosample=bs, bioproject=bp, geo=geo, lat_lon=ll, title=title[:150],
                         ours=",".join(ours), flag=flag))
    C.write_tsv(os.path.join(OUT, "independent_refs.tsv"), rows,
                ("ref", "biosample", "bioproject", "geo", "lat_lon", "title", "ours", "flag"))
    import collections
    summ = dict(n=len(rows), flags=dict(collections.Counter(r["flag"] or "none" for r in rows)), created=C.now_ct())
    C.write_json(os.path.join(OUT, "summary.json"), summ)
    print(json.dumps(summ))


if __name__ == "__main__":
    main()
