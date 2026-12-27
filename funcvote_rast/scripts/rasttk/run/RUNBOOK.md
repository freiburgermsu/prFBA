# Runbook: RAST function strings for the 84,741 unannotated representatives (local RASTtk on poplar)

**Andrew approved the full run on 2026-12-23; it ran from 9:43 AM to 2:33 PM CST in `$RASTTK_ROOT/full` (steps 2 to 5 as `full_chain.sh`) and is complete.** Step 6 is done too; the result is in `funcvote_rast/LOCAL_RASTTK_RUN_RESULT.md`. Rehearsed on 1,070 genomes (4.52 M CDS) on 2026-12-22; the driver was corrected and tested again on the same day. The scripts that tested failures are not in the repository; run such tests only inside a container.

| Step | Script | Processes | Expected time (full) | Leaves behind |
|---|---|---|---|---|
| 1 Job list | `jobs.py` | 1 | seconds | `jobs.parquet`, `jobs.parquet.count` |
| 2 Extract and translate | `extract.py` | 16 | about 21 min | `cds/` 9 GB, `prot/` 48 GB, `gen/` |
| 3 Pack | `pack.py` | 8 | 14 to 19 min, about 20 GB RAM | `packs.tsv`, `packs/` 104 GB (temporary) |
| 4 Annotate | `annotate.sh` | 16 containers | 3.2 to 3.4 h at a load of 200 to 280, about 5.5 h at 320 to 460 | `ann/` 13 GB |
| 5 Collect and check | `collect.py` | 8 | 10 to 18 min, about 28 GB RAM | `out/functions.parquet` 8 GB, `out/genomes.parquet` |

Times and sizes of the full run are extrapolated from the rehearsal and a second sample (load 185 to 280 on 336 threads). With 32 containers step 4 should take about 1.7 to 1.9 h, but 32 were never tested. No GPU path exists for any step.

## Before you start

- Code: copy this folder to `$RASTTK_ROOT/run/`. Set `RASTTK_ROOT`, `RASTTK_SCRATCH`, `RASTTK_PYTHON` and `KBDL_OBJECTS` first (see `../README.md`).
- Limits: all our work on poplar together stays at or under 160 running threads. `guard.sh N` checks that N more fit, and that memory and disks have room.
- Steps 2 to 5 are started with `bg` (defined below): detached from the SSH session, so a dropped connection does no harm. Don't use a tmux server that other jobs share.
- Don't end all login sessions of the account while step 4 runs: podman keeps its records in `/run/user`, which goes away with the last login.
- Type this block again in every new shell:

```bash
export RASTTK_ROOT RASTTK_SCRATCH RASTTK_PYTHON KBDL_OBJECTS
cd $RASTTK_ROOT/run
PY="nice -n 19 $RASTTK_PYTHON"
RUN=$RASTTK_ROOT/full            # every file of the run goes here
bg() { local L=$RUN/$1.log; shift; setsid nohup bash -c '"$@"; echo "exit code $? $(date "+%F %I:%M:%S %p %Z")"' _ "$@" >> $L 2>&1 < /dev/null & }
mkdir -p $RUN && ./guard.sh 16; echo "exit code $?"
grep -q 'set -o pipefail' patched/kmer_search.pl && grep -q patched/Kmers.pm pool.sh && grep -q implausible reduce.pl && [ -s tables.sha256 ] && echo "corrected driver" || echo "OLD DRIVER: do not start"
```

Every step ends with exit code 0 only if it is complete. `bg` writes `exit code N` as the last line of the step's log: wait for it (`tail -f $RUN/annotate.log`) before starting the next step. For every step: run the same command again to resume; finished work is kept.

## 1. Job list

```bash
$PY jobs.py ../plan/worklist/worklist.parquet $RUN/jobs.parquet --in-kbdl-only
```

Expect `84685 genomes 3217 archives; codes {11: 84337, 25: 233, 4: 115}` and `left out, not in KBDL: 56`. Compare these numbers: the later steps only notice a genome that disappears after this step.

**With the 56 genomes that are not in KBDL** (84,741 genomes, 3,218 archives): leave out `--in-kbdl-only`, then download them from NCBI (one at a time, a few minutes):

```bash
$PY fetch_fasta.py $RUN
```

Expect `genomes 56 | at NCBI in this version 56` and at the end `DONE 56 of 56 files`. On 2026-12-22 all 56 were there in exactly this version. A file is kept only if its accession, version and length are right.

**To shorten the list** (leave genomes out, or run only some of them), change `jobs.parquet` and its count together. Example: only the genomes that are not in KBDL.

```bash
$PY - $RUN <<'E'
import sys,pandas as pd; f=sys.argv[1]+"/jobs.parquet"; J=pd.read_parquet(f)
J=J[J.archive_oid=="local_fasta"]          # to leave genomes out: J=J[~J.genome_id.isin(["GCA_...","spire_mag_..."])]
J.to_parquet(f,index=False); open(f+".count","w").write(str(len(J))); print(len(J),"genomes")
E
```

If steps 2 and 3 have run already, run step 2 again. Step 3 then refuses because the plan has changed. Use a new RUN folder, or, when none of its containers is left, `rm -rf "${RUN:?}/packs.tsv" "${RUN:?}/packs" "${RUN:?}/ann"`.

**Genomes added later** (the 56, for example) get a RUN folder of their own. Adding them to a finished one changes the pack plan, and everything would be annotated again.

`code_fixes.tsv` holds the 7 corrected genetic codes (4 genomes to code 25, 3 back to code 11).

## 2. Extract and translate

```bash
./guard.sh 16 && bg extract $PY extract.py $RUN 16
```

- Check: the last line says `genomes with an error 0`. Errors are in the `error` column of `$RUN/gen/*.tsv`.
- It has no stop file; it takes about 20 minutes, so let it finish.
- An archive is done again if it had an error or if a genome, its code or its gene calls changed in `jobs.parquet`.
- `a worker process was killed`: usually memory. Run the same command again, with fewer processes if it repeats.

## 3. Pack

```bash
./guard.sh 8 && bg pack $PY pack.py $RUN 8
```

- Check: `missing 0`. Expect at most about 11,770 packs.
- It stops if a genome is missing from the extraction or was extracted with another code, and if `packs.tsv` belongs to another job list.

## 4. Annotate

```bash
bg annotate ./annotate.sh $RUN 16
```

- It first compares the k-mer tables with their recorded checksums (`tables.sha256`, 64 GB, about 1 min). `not starting` with exit code 7 means that a table or settings file is damaged or changed: don't go on, find out why.
- Progress: `ls $RUN/ann | grep -c 'tsv.gz$'` against `wc -l < $RUN/ann/all.txt`. With 16 containers expect about 60 packs a minute, or about 35 when poplar is very busy.
- **Stop:** `touch $RUN/ann/STOP`. Every container ends after its current pack, within about half a minute. Never send a signal instead.
- **Resume, or change the number of containers:** `rm $RUN/ann/STOP`, then the same command (with another number).
- **The limit of 160 threads** is watched all the time. If more than 160 of our threads are running for 5 minutes, the script sets STOP itself and says so in the log. Make room, then resume with fewer containers.
- Check: `DONE N of N packs, 0 without a result` and exit code 0. A pack that fails is tried once more in a second round. What is still missing is printed with its reason; the full list is `$RUN/ann/failed.txt`, the messages are in `$RUN/ann/fail/<pack>`.
- `implausible` means that almost no names came from the newer k-mer set (kmer_v2), or too many from the old one. In the rehearsal and in 136 odd genomes, kmer_v2 named 8.6 to 88% of the proteins of a pack and kmer_v1 0.5 to 5.6%. A pack fails if it has no kmer_v2 name (from 500 proteins), no kmer_v1 name (from 10,000 proteins), more than 20% kmer_v1 names (from 1,000 proteins), or 100 names or more of which most come from kmer_v1. Don't raise these limits without looking at the pack.
- A damaged pack file is written again with `$PY pack.py $RUN 8 --only p000123`; then run `annotate.sh` again.

**After a crash or a reboot:** run the same command again. It removes dead containers by itself; their temp files in RAM disappear with them. If `annotate.sh` itself is gone, its containers end by themselves within about 30 minutes. If it says that containers of an earlier start `still work`, do this:

```bash
touch $RUN/ann/STOP; sleep 60; rm $RUN/ann/STOP      # then the annotate.sh command again
```

If it still refuses after two tries, look at `../bin/pod ps --filter label=rasttk_packs=$(readlink -f $RUN/ann)`.

## 5. Collect and check

```bash
./guard.sh 8 && bg collect $PY collect.py $RUN 8
```

- Check: the last line says `COMPLETE` and the number of genomes from step 1 (exit code 0). It means: every pack returned exactly the planned proteins, no protein is there twice, the names are plausible, and every kept CDS of every genome has a row.
- `NOT COMPLETE`: the table is called `out/functions.partial.parquet`. Don't use it: a join would drop the missing CDS without a word. Packs without a good result are in `out/bad_packs.tsv`. Delete their results, then run steps 4 and 5 again:

```bash
cut -f1 "${RUN:?}/out/bad_packs.tsv" | while read -r p; do rm -f "${RUN:?}/ann/${p:?}.tsv.gz"; done
```

## 6. Clean up (only after COMPLETE)

```bash
rm -rf "${RUN:?}/packs" "${RUN:?}/ann/claim"
../bin/pod ps -a --filter label=rasttk_packs=$(readlink -f $RUN/ann)     # must list nothing
```

If a container is listed, run the `annotate.sh` command of step 4 once more: it removes dead containers of this RUN and ends at once when all packs are done.

Copy the results to FM and check them (on FM, with `SERVER` set to the ssh name of the server and `RASTTK_ROOT` to its path there):

```bash
D=~/prfba_funcvote/scale_plan/full; mkdir -p $D
rsync -a "$SERVER:$RASTTK_ROOT"/full/{jobs.parquet,jobs.parquet.count,packs.tsv,out,gen,cds} $D/
rsync -anc --itemize-changes "$SERVER:$RASTTK_ROOT"/full/{out,cds} $D/     # must list no file
```

Keep `jobs.parquet`, `cds/`, `gen/`, `packs.tsv`, `out/` and the logs. `ann/` can go once `out/functions.parquet` is copied elsewhere. Keep `prot/` (48 GB) only if the proteins will be annotated again.

## The result tables

- `out/functions.parquet`: `sha256` (32 raw bytes, sorted), `function` (null = no name), `stage` (`kmer_v2`, `kmer_v1` or null), `hits` (for `kmer_v2` the number of k-mer hits; for `kmer_v1` the hits of the best role minus those of the second-best, so don't compare the two). One row per distinct protein.
- `cds/<archive>.parquet`: `genome_id, contig, ordinal, begin, end, strand, partial_begin, partial_end, sha256`. One row per kept CDS. `ordinal` is KBDL's CDS number; for the genomes that were called again it is pyrodigal's order.
- `out/genomes.parquet`: counts per genome (named, hypothetical, blank, by stage), genetic code, `complete`.

```python
import pyarrow.parquet as pq
f = pq.read_table("out/functions.parquet"); c = pq.read_table("cds/<archive>.parquet")
t = c.join(f, "sha256", join_type="inner")      # genome -> function strings
```

A trap:

- Don't test sha256 values with pandas `isin` or as numpy `S32`: both drop closing zero bytes and lose 1 protein in 256. Use a join or merge, or `.hex()`.

## Known limits

- About 0.01 to 0.05% of the proteins change between a `kmer_v1` name and no name from one run to the next. Names from `kmer_v2` did not change.
- "named" in `genomes.parquet` includes strings such as `FIG003003: hypothetical protein`; only the exact `hypothetical protein` (and two spellings of it) counts as hypothetical.
- One name in the old k-mer set has two Windows quotes that break the JSON. `reduce.pl` turns them into plain apostrophes, which is also how the newer set spells it. Any other invalid byte stops the pack.
- For the 349 genomes called with pyrodigal here (405 with the 56 from NCBI), CDS that overlap RNA genes are not dropped (KBDL drops about 0.6 per genome).
- Four program files of the RASTtk image are replaced by copies with one changed line each (`patched/`, made by `patched/make.sh`). The originals can lose names and still report success.
- Some genomes on the list are doubtful, and nobody has decided whether they belong in the run: GCA_965263245.1 (labelled Mycoplasmatales, but 17.8 Mb with 26,866 CDS, so probably mostly foreign DNA), 5 more genomes with over 15,000 CDS, 63 code-11 genomes with a coding density under 0.6, and 497 SPIRE genomes without a classification. They do no harm to the other genomes.

## Annotating a small set of proteins (no KBDL genomes)

Used on 2026-12-24 for the 335 salterns MAGs (762,429 proteins, 39 packs, 2 minutes with 8 containers). Write `packs/` and `packs.tsv` in the format of `write()` in `pack.py` on FM, copy only those two to a new RUN folder on poplar (`umask 077` for unpublished data), then `./annotate.sh $RUN 8` and `$PY collect_packs.py $RUN`. Delete the RUN folder on poplar when the copy on FM is checked.
