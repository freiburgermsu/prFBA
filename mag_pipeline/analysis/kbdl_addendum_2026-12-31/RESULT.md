# KBDL addendum for the rebuilt novel-MAG database (Q2): RESULT

Thursday 2026-12-31. The upload ran 10:15 to 10:20 AM CST, and the checks finished at 10:22 AM CST. Plan, fixed
before the upload: `PLAN.md` (10:13 AM CST).

## Answer

**Uploaded and verified.** All five checks pass.
- **The addendum:** 101 new members of the rebuilt novel-MAG database, in 6 private GenomeArchive objects in KBDL.
- **The 12-08 archives:** all 15 are still there and unchanged.
- **Builds:** KBDL had built none of the 101 before.
- **Not done:** no build, no register, no delete.
- **Supersession:** a table lists the 48 old members that left the set or changed tier, so that a build can skip them.
- **For Chris:** a draft note is ready for Andrew to send.

## What Andrew asked

12-30, about 10:39 PM CST, answering the cut-over questions in the leads session (prfba-80): "2). upload an addendum".
The question (8:43 PM) offered to leave the 15 private archives of 12-08 as they are, or to upload an addendum after the
rebuild (Q1 b). It added: "Either way, nothing is built or registered without you and Chris." Q1 was verified at about
10:05 AM CST today (`../novel_db_adopted_2026-12-30/RESULT.md`).

## What was uploaded

- **Members:** members of the rebuilt database (classes C and B-self, `runs/novel_mag_db_adopted/final/classes.tsv`)
  whose sha256 is not in the 12-08 plan.
  - The rebuilt set has 390 members: 289 were already in the 12-08 archives (byte-identical), and 101 are new.
  - The 101 come from 31 samples, 224 Mbp in all.
- **Archives:** the 12-08 rule unchanged. Archive names start with `salterns_novel_add20261231_`.

| Archive | Class | Tier | Members | MB |
|---|---|---|---:|---:|
| `..._C_keep_01` | C | keep | 18 | 11.0 |
| `..._C_keep_02` | C | keep | 18 | 11.0 |
| `..._C_low_01` | C | low | 14 | 7.7 |
| `..._Bself_keep_01` | B-self | keep | 23 | 13.6 |
| `..._Bself_keep_02` | B-self | keep | 22 | 13.8 |
| `..._Bself_low_01` | B-self | low | 6 | 3.6 |
| **All** | | | **101** | **60.7** |

- **Quality:** 81 are medium quality or better (CheckM2 completeness ≥ 50, contamination < 10, GUNC pass), and 3 are HQ.
- **GTDB-Tk 2.8.0 / R232**, from the merged taxonomy of the rebuild: 94 bacterial, 7 archaeal.

| Deepest rank | C | B-self | All |
|---|---:|---:|---:|
| species | 0 | 29 | 29 |
| genus | 33 | 17 | 50 |
| family | 9 | 4 | 13 |
| order | 3 | 0 | 3 |
| class | 2 | 0 | 2 |
| not placed (too few marker amino acids) | 3 | 1 | 4 |
| **All** | **50** | **51** | **101** |

- **GTDB-Tk warnings:** 15 members carry one. 10 are for multi-copy markers, 4 for too few marker amino acids, and 1 for
  an alignment fraction below 0.5. 8 of the 15 are in the low archives.
- **What a KBDL build against R232 would name them.** KBDL's rule is the top skani hit at ANI > 95, with no AF gate.
  - It would name 31, all B-self, and GTDB-Tk calls the same species for 29 of them.
  - The other 2: GTDB-Tk could not place one; for the other, the top hit covers 40.6% of the MAG.
  - The remaining 70, including all 50 class C, would be `unk`.

## Checks

| Check | Result | What was measured |
|---|---|---|
| A0, plan | PASS | 101 members in 6 archives. The set equals the rebuilt members minus the 12-08 plan, by sha256. None is in the 12-08 plan, and every FASTA's sha256 equals the classes table's. The default plan, run on a copy of the 12-08 inputs, reproduces the 12-08 `archive_plan.tsv` byte for byte. |
| A1, upload | PASS | 6 of 6 verified. The upload job's object id equals the local sha256, GET /objects is a private GenomeArchive, and /files lists exactly the members, with their sizes. |
| A2, 12-08 archives untouched | PASS | 15 of 15 answer 200: private GenomeArchive objects whose file lists equal the 12-08 plan. The sha256 of all 20 files in `runs/novel_mag_db/kbdl/` is the same before and after. |
| A3, already built (reported) | 0 of 101 | GET /objects/<content hash> answered 404 for all 101. The 15 GETs of A2 are the positive control for the route. |
| A4, writes and token | PASS | Outputs went only to `runs/novel_mag_db_adopted/kbdl/` and this folder. The code changes are the plan's tool changes. The token string is in no output file. |

- **Connection drops:** the server closed the connection during 5 job polls. The tool retried them, as on 12-08 (8 then).

## The supersession table

`evidence/superseded.tsv` has 48 rows: 12-08 members that left the set or changed tier. Their archives are left as
they are, because they are content-addressed and nothing about them is wrong.

| Change | Members |
|---|---:|
| no longer a member: the bin was withdrawn when the samples were refined again | 29 |
| no longer a member: the bin was trimmed, so its sequence and its id changed | 17 |
| keep 1 → 0 (CheckM1 completeness 15.4% and 18.6%, under the 30% floor of 12-24), still class C | 2 |

## What changed in the code

- `tools/kbdl_novel_upload.py`:
  - `plan --exclude-plan FILE --prefix NAME` plans only the members that an earlier plan lacks. The defaults give
    the 12-08 plan (check A0).
  - A new `supersede` action writes the supersession table.
  - `upload` and `review` are unchanged.
- `tests/test_kbdl_novel_upload.py`: 4 tests, with no network.
  - The default archive names are the 12-08 names.
  - An addendum plans only the new members.
  - An addendum with nothing new stops.
  - The supersession table lists members that left the set, changed tier, or changed class.

## What ran where

- **FM:** everything ran here, through two systemd user units.
  - `kbdl-addendum-upload` uploaded the archives.
  - `kbdl-addendum-verifyold` ran the read-only A2 check.
  - Both read the token on stdin (`StandardInput=file:`).
  - KBDL was reached through the ssh tunnel on the existing poplar master.
- **GPU:** nothing here has a GPU path (packing, HTTP).
- **FF and poplar:** no compute ran on either.
- **Workers:** both units have ended, and nothing of this job is left running.

## Files

- **Here (tracked, no object ids):** `PLAN.md`, `RESULT.md`/`RESULT.pdf`, `verify_old.py`,
  `evidence/result.json`, `evidence/a2_old_archives.json`, `evidence/superseded.tsv`.
- **`runs/novel_mag_db_adopted/kbdl/` (gitignored), with object ids:**
  - the plan: `archive_plan.tsv`, `archives/`;
  - the upload record: `ledger.json`, `upload.log`, `verify_old.log`;
  - for Chris: `review_manifest.tsv`, `superseded.tsv`, `NOTE_TO_CHRIS_ADDENDUM_DRAFT.md` (not sent);
  - checksums: `evidence/` (the old folder before and after, and A2 with ids).

## Open for Andrew

1. **The note to Chris:** read and send `NOTE_TO_CHRIS_ADDENDUM_DRAFT.md`, or tell me what to change. It asks one new
   question: should the 48 superseded members simply be skipped at build time, or should the 12-08 archives be
   replaced?
2. **Builds and registration:** they still wait on Andrew and Chris, as before.
