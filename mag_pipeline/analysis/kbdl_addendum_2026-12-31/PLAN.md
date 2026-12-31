# KBDL addendum for the rebuilt novel-MAG database (Q2): plan

Written 2026-12-31 at 10:13 AM CST (file time), before any upload. The criteria below are fixed from here on.

## What Andrew asked

- On 12-30 at about 10:39 PM CST, Andrew answered the cut-over questions, "2). upload an addendum", in the leads
  session's transcript (prfba-80).
- The question it answers: the 15 private KBDL archives of 12-08 hold the 335 members of the old database. Either leave
  them as they are, or upload an addendum after the rebuild (Q1 b). "Either way, nothing is built or registered without
  you and Chris."
- Q1 is done and verified: `analysis/novel_db_adopted_2026-12-30/RESULT.md`.

## What the addendum is

- **Members:** the members of the rebuilt database (`runs/novel_mag_db_adopted/final/classes.tsv`, classes C and
  B-self) whose sha256 is not in the 12-08 plan (`runs/novel_mag_db/kbdl/archive_plan.tsv`).
  - 390 members now: 289 were in the 12-08 archives, 101 are new.
  - The 101: C keep 36, C low 14, B-self keep 45, B-self low 6.
- **Archives:** the 12-08 rule unchanged. At most 25 members each; one class and one quality tier per archive; members
  sorted by genome id; the byte-exact query FASTA as `nmag_<sha256[:16]>.fna`; deterministic `.tar.xz`. The names
  carry `salterns_novel_add20261231_`, so they can't be mistaken for the 12-08 ones. That is 6 archives.
- **Visibility:** private GenomeArchive objects, as on 12-08.
- **Not done:** no KBDLBuildGenome, no `/clearinghouse/*/register`, no DELETE. The 12-08 archives are not touched:
  - the 17 trimmed and 29 withdrawn old members stay in them;
  - the two old members whose quality tier changed (keep 1 → 0, CheckM1 floor) stay in the keep archives.

  Instead, a supersession table lists all 48 for Chris's review.
- **Folder:** `runs/novel_mag_db_adopted/kbdl/` (gitignored). The old folder `runs/novel_mag_db/kbdl/` is read only.

## Tool

- `tools/kbdl_novel_upload.py plan` gets two options:
  - `--exclude-plan FILE`: leave out members whose sha256 is in FILE.
  - `--prefix NAME`: the archive name prefix. The default stays `salterns_novel`, so the 12-08 plan is reproduced
    exactly.
- A new `supersede` action writes `kbdl/superseded.tsv`. It has one row per 12-08 member that is no longer a member, or
  whose class or tier changed: old archive, genome id, old and new class and tier, and the merge action.
- `upload` and `review` are unchanged.
- **Token:** on stdin only, through a systemd unit's `StandardInput=file:`.
- **Network:** the existing ssh tunnel to poplar:8791.

## Checks (all must pass; nothing is relaxed afterward)

- **A0, plan:**
  - 101 members in 6 archives;
  - the member set equals (rebuilt members − 12-08 plan) by sha256, and no member is in the 12-08 plan;
  - every member FASTA's sha256 equals the classes table's;
  - running `plan` with the default prefix and no exclusion on a copy of the 12-08 inputs reproduces the 12-08
    `archive_plan.tsv` byte for byte.
- **A1, upload:** every addendum archive verifies:
  - the upload job's object id equals the local sha256;
  - GET /objects is a private GenomeArchive;
  - /files lists exactly the members, with their sizes.
- **A2, the 12-08 archives are untouched:**
  - GET /objects for each of the 15 12-08 object ids answers 200: a private GenomeArchive with the same file listing
    as on 12-08. These GETs are also the positive control for the probe route.
  - The sha256 of every file in `runs/novel_mag_db/kbdl/` is the same before and after.
- **A3, reported, not a pass condition:** how many of the 101 KBDL has already built (GET /objects/<content hash>:
  200 or 404). Expected: 0, as on 12-08.
- **A4, no writes outside** `runs/novel_mag_db_adopted/kbdl/` and this folder, and no token in any file: grep the
  outputs for the token string.

## Afterward

- A review manifest for the addendum: `review`, on the addendum plan.
- A draft note to Chris for Andrew to send (gitignored, next to the ledger). I don't send anything to Chris.
- `RESULT.md` and its PDF here. Object ids stay out of tracked files, because the repository is public.
