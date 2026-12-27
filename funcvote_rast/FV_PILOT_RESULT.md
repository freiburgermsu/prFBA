# String-vote pilot: a vote on function strings against the PGFam vote

Written 2026-12-22, 1:48 AM CST. The scope was written before scoring.
**Exploratory:** it uses only the 263 benchmark groups already used for pilots, and decides nothing. The other cells of the benchmark are still unread for this question.

**Decision (Andrew, 2026-12-22, about 12:53 PM CST):** split multi-function strings into their single functions, and complete the function-string method so that it can replace the PGFam vote. The PGFam vote stays the default until the comparison on all groups, with models and flux, has been reported.

## Answer

**Voting on function strings predicts gene content slightly better than voting on PGFams,** in every version tested. The gain is small: about 0.01 F1, half of the 0.02 we treat as meaningful.

| Gene-content vote | EC F1 | Change (95% CI) | Reaction F1 | Change (95% CI) |
|---|---|---|---|---|
| **PGFam vote** (shipped) | 0.806 | – | 0.799 | – |
| Raw strings | 0.814 | +0.007 (0.007 to 0.009) | 0.808 | +0.010 (0.009 to 0.012) |
| Normalised strings | 0.814 | +0.008 (0.007 to 0.009) | 0.808 | +0.010 (0.009 to 0.012) |
| **Strings split into single functions** | **0.816** | **+0.010** (0.009 to 0.011) | **0.811** | **+0.012** (0.011 to 0.014) |
| Union of the selected genomes | 0.788 | −0.018 (−0.020 to −0.014) | 0.785 | −0.013 (−0.015 to −0.008) |

28,616 cases, 257 groups. The PGFam vote's own gain over the union is 0.018 on the same cases.

## Is it a fair comparison?

- **The truth favours strings:** it is read from the organism's own function strings. So the raw-string vote was also scored against the older truth, read from PGFams, which favours the PGFam vote. **It still wins there: 0.803 against 0.799, +0.005 (0.002 to 0.006).**
- **Both votes use the same relatives and weights.** All relatives had PGFams and strings, so the gain comes from the key alone.
- **The PGFam vote was reproduced exactly:** all 28,606 cases whose data had not changed since 12-11 give the same vote.

## What it says about the open choices

- **Which key?** Splitting multi-function strings is best, by about 0.002 over raw strings. Raw strings are simpler. Normalising changes almost nothing.
- **Functions without a PGFam that were never voted on** (added today): drop them. Adding them to the string vote costs 0.002 EC F1.
- **Where the gain is largest:** relatives with few PGFams. EC F1 rises 0.011 in the third of cases with the lowest PGFam share, and 0.004 in the highest.

## What it does not show

- **Reach.** No case here had a relative that only strings could use, so the main argument for strings, genomes outside BV-BRC, is still untested.
- **Models.** No metabolic model was built and no flux solved.
- **Pricing and selection** still use PGFams.

## Next

The full pre-declared test, on the 28,405 answered cases left unread and with metabolic models and Stage O. It needs three answers from Andrew: the key, dropping unvoted functions, and the margins. The pilot supports split strings, dropping them, and the drafted EC margin of 0.005.

CPU only (set arithmetic, about 5 minutes on FM). Code and output: `~/prfba_funcvote/fv_pilot/`.
