# Plan: RAST function names for the 84,741 unannotated representatives

Written 2026-12-22. **Andrew approved it on 2026-12-23, and it finished that day at 2:33 PM CST: see `LOCAL_RASTTK_RUN_RESULT.md`.**

## Recommendation

**Run all 84,741 genomes on poplar with 16 containers, as soon as there is room for them. It takes about 4 to 7 hours, depending on how busy poplar is.**

- 85,121 of the clearinghouse's 278,055 representatives have no BV-BRC annotation, so PrGR cannot use them now.
- The run gives a RAST function name, or a blank, to every protein of these genomes: about 235 million proteins.
- It is the only local source for most of them.
- The names can serve the function-string vote, which needs no PGFams.
- Leaving genomes out saves little. Skipping the 15,273 that already have an annotated relative of the same species would save about 40 to 60 minutes.

## What you get

| Source | Genomes | Proteins (million) | Named | "Hypothetical protein" | Blank |
|---|---|---|---|---|---|
| SPIRE | 63,999 | 159.9 | 45% | 25% | 30% |
| GTDB r232 | 14,999 | 50.1 | 54% | 21% | 25% |
| AllTheBacteria | 4,116 | 20.7 | 64% | 21% | 15% |
| MGnify | 1,627 | 4.6 | 51% | 19% | 30% |
| **All** | **84,741** | **235.2** | **about 49%** | **about 23%** | **about 28%** |

The shares come from 1,485 genomes in three random samples. The samples' totals range from 47% to 52% named. MGnify and AllTheBacteria are the least certain, with only 5 and 3 archives.

- **Two tables:** one row per distinct protein (name, which step named it, k-mer hits) and one row per gene (genome, position, protein).
- **Agreement with BV-BRC:** 97.3% identical names on 40 BV-BRC genomes.
- **Repeat runs:** 0.01 to 0.05% of proteins switch between a name and a blank.

## What it does not give

- **No PGFams.** A genome without PGFams currently enters the PGFam vote unvoted and adds reactions silently. These genomes must stay out of that vote; they fit only the function-string vote.
- **No genus-specific names.** The step that fills most remaining blanks needs BV-BRC's genus databases, which we don't have. Only about 15,000 of the 85,121 genomes (18%) have such a database. They can be topped up later through the SEED server or with BV-BRC's files.
- **No proof that the names are right for novel genomes.** We can only show that they match what BV-BRC would say.
- **No permission to use them yet.** Names from outside BV-BRC stay out of the analyses until you set the bar for other annotation sources.

## How it runs

| Step | Processes | Time | Notes |
|---|---|---|---|
| Download 56 genomes that KBDL lacks | 1 | minutes | public NCBI assemblies; all 56 are available |
| Extract and translate the genes | 16 | 20 to 30 min | KBDL's gene calls; 405 genomes are called again, 348 of them with genetic code 4 or 25 |
| Pack the proteins, 20,000 to a file | 8 | 15 to 20 min | 104 GB, deleted afterwards |
| Annotate | 16 containers | 3.2 to 5.5 h | the slow end is for a machine as busy as tonight |
| Collect and check completeness | 8 | 10 to 20 min | fails unless every protein has a result |

- **Times** are scaled up from small samples (1.8% of the genomes). A pack took 14 s this afternoon, at a load of 200 to 280 on 336 threads, but 26 s this evening, at 320 to 460. With 32 containers the annotation might take about 2 to 3 hours; that wasn't tested.
- **Disk:** about 80 GB stays on `/scratch1`, or about 30 GB once the protein files are deleted.
- **CPU only:** RASTtk has no GPU version.
- **There should be room from about 6:00 AM CST on 12-23.** The panel rebuild is due to leave poplar by then, and the Bakta reruns will leave 16 threads free. On the evening of 12-22 our jobs used 151 to 183 threads, and our limit is 160.
- **It respects the limit by itself:** it refuses to start without room, and it stops cleanly if we stay above 160 for 5 minutes.
- **Stopping is safe:** each container finishes its current pack (under a minute), and the same command resumes.

Commands: `funcvote_rast/scripts/rasttk/run/RUNBOOK.md`.

## How it was tested

| Check | Result |
|---|---|
| 45 genomes derived again from the raw files with separate code | all 127,602 genes identical |
| The same 45 genomes run one by one with the simpler scripts | 19 of 127,602 names differ (0.015%), all name against blank |
| Final version, 126 genomes with a stop and a restart | complete; 26 of 221,609 repeated proteins differ (0.012%) |
| A program killed inside the container, 12 ways | 11 times noticed, and the pack was done again or reported as missing; once harmless |
| Damaged tables, full temporary disk | noticed every time |

- **A serious fault was found and fixed.** In the first version, if the main k-mer program died, a pack lost most of its names and still counted as complete. The standard RASTtk container has this flaw, so the older scripts here got the same fix.
- **Not tested:** 32 containers, and a reboot of poplar during the run.

## Genomes to treat with care

They cost little to annotate, but shouldn't be used without a check:

- **497 SPIRE genomes with no classification.** In the sample, a median of only 5% of their genes got a name, so many are probably not bacteria or archaea.
- **GCA_965263245.1:** 17.8 million bases, although it is labelled Mycoplasmatales. It is probably mostly foreign DNA (inferred).
- **5 more genomes with over 15,000 genes, and 63 with unusually few genes for their length.**
- **Left out already (380):** 112 SPIRE bins that don't look like bacteria or archaea, and 268 MGnify genomes that are exact copies of another genome (64 of one that BV-BRC has annotated, 204 of one on this list). The copies take over their twin's names.

## Decisions

1. **Start the run on the morning of 12-23?** I'd say yes, with 16 containers, as soon as the panel rebuild has left poplar.
2. **All 84,741 genomes?** I'd say yes, because a smaller set saves little time.
3. **Later, not needed to start:** the bar for using names from outside BV-BRC.
