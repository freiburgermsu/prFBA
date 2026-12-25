#!/usr/bin/env python
"""ModelSEEDTemplates#20: what does BV-BRC's own annotation call the proteins that NCBI (served by BV-BRC as 'RefSeq' features) names 'sodium-translocating
pyrophosphatase'? Distinct protein sequences of the first 3,000 such features (not a random sample), joined by sequence md5.  -> data/napase_names.json"""
import collections, json, time, urllib.parse, urllib.request
API = "https://www.bv-brc.org/api/genome_feature/"
def q(body):
    for k in range(4):
        try: return json.load(urllib.request.urlopen(urllib.request.Request(API, data=body.encode(), headers={"User-Agent": "python-urllib", "Accept": "application/json", "Content-Type": "application/rqlquery+x-www-form-urlencoded"}), timeout=180))
        except Exception as e: err = e; time.sleep(3 * (k + 1))
    raise err
name = "sodium-translocating pyrophosphatase"
A = q(f'and(eq(annotation,RefSeq),eq(feature_type,CDS),eq(product,%22{urllib.parse.quote(name)}%22))&select(product,aa_sequence_md5)&limit(3000)')
md = sorted({x["aa_sequence_md5"] for x in A if x.get("product") == name and x.get("aa_sequence_md5")}); print(len(A), "features", len(md), "distinct proteins"); N = {}
for i in range(0, len(md), 100):
    for x in q(f'and(eq(annotation,PATRIC),eq(feature_type,CDS),in(aa_sequence_md5,({",".join(md[i:i+100])})))&select(product,aa_sequence_md5)&limit(25000)'): N.setdefault(x["aa_sequence_md5"], collections.Counter())[x.get("product", "")] += 1
C = collections.Counter(v.most_common(1)[0][0] for v in N.values()); o = {"features": len(A), "distinct_proteins": len(md), "with_a_BVBRC_name": len(N), "BVBRC_names": dict(C.most_common())}
json.dump(o, open("data/napase_names.json", "w"), indent=1); print(json.dumps(o, indent=1)[:900])
