# executed by report_text.py
CSS = """
*{box-sizing:border-box} body{font:13px/1.45 system-ui,-apple-system,'Segoe UI',sans-serif;color:#191919;background:#fff;margin:24px auto;max-width:720px}
h1{font-size:23px;line-height:1.2;margin:0 0 4px} h2{font-size:16px;margin:22px 0 5px} h3{font-size:12.5px;margin:10px 0 3px} p{margin:5px 0} .meta{color:#666;font-size:11.5px;margin:0 0 9px}
.lead{background:#eef4fd;border-radius:8px;padding:9px 13px;margin:8px 0 10px} .lead p{margin:3px 0} ol,ul{margin:4px 0;padding-left:20px} li{margin:3px 0}
figure{margin:9px 0 6px} figcaption{font-size:12px;font-weight:600;margin-bottom:4px} .note{font-size:11px;color:#666} svg{max-width:100%;height:auto;display:block} svg text{font-family:system-ui,-apple-system,'Segoe UI',sans-serif}
table{border-collapse:collapse;width:100%;font-size:11px;margin:6px 0} th{text-align:left;font-weight:600;border-bottom:1.5px solid #999;padding:3px 6px;vertical-align:bottom} td{border-bottom:1px solid #e4e4e4;padding:3px 6px;vertical-align:top}
.num td:nth-child(n+3),.num th:nth-child(n+3){text-align:right;font-variant-numeric:tabular-nums} .ed td:nth-child(3){white-space:nowrap} .ed td:nth-child(4),.ed th:nth-child(4){text-align:right} code{font-size:.93em;background:#f4f4f4;padding:0 3px;border-radius:3px}
@media print{.np{break-before:page} @page{size:letter;margin:0.5in;@bottom-left{content:"ATP from nothing in panel models, December 24, 2026";font:8px system-ui,sans-serif;color:#888}@bottom-right{content:"Page " counter(page) " of " counter(pages);font:8px system-ui,sans-serif;color:#888}}
html{-webkit-print-color-adjust:exact;print-color-adjust:exact} body{margin:0;max-width:none} #p1{break-after:page} figure,tr,li{break-inside:avoid} h2,h3,figcaption{break-after:avoid} thead{display:table-header-group}
#p1{font-size:11.6px;line-height:1.38} #p1 h1{font-size:20px} #p1 h2{font-size:13.5px;margin:9px 0 2px} #p1 li{margin:2px 0} #p1 figure{margin:6px 0 2px} h2{margin-top:16px}}
"""
A = lambda s: f'<a href="#{s}" style="color:inherit">{s}</a>'
body = f"""
<section id="p1">
<h1>Why 18% of truth models make ATP from nothing, and the fix</h1>
<p class="meta">Executive summary · PrGR, panel-10k flux validation (slide 9) · December 21, 2026, updated December 24 · S1–S10: supporting pages</p>
<div class="lead">
<p><b>Cause:</b> the glucose gapfill added the energy loops. The gapfiller has a screen meant to keep them out, but in the ModelSEEDpy version the panel used, that screen switched itself off in every model we re-ran ({len(rep)} of {len(rep)}).</p>
<p><b>Fix:</b> with the screen repaired (fix 1), {O['A1g'][3] + O['A1p'][3]} of {len(nb)} rebuilt truth models make ATP from water and protons. The repair exposes two smaller bugs in the same code, so we wrote fixes 2 and 3. {TXT_TRIAL}</p>
</div>
<figure><figcaption>What each patch does to the leaky truth models (healthy models: S4)</figcaption>{fig_out}</figure>
<h2>Findings</h2>
<ol>
<li><b>The loops come from the glucose gapfill.</b> Raw drafts often leak too ({nraw} of the {len(rawd)} we re-ran), but the ATP correction that runs before gapfilling closes those loops: after it, {ncor} of {len(rawd)} leak. The risk climbs with the number of reactions gapfilling adds, from 0.5% of models in the lowest tenth to 28–40% in the top three ({A('S1')}).</li>
<li><b>The screen failed in healthy models too.</b> It looks for candidates that let the model make ATP, and blocks them. The ATP reaction itself was on the candidate list, so the screen blocked that and nothing else. This happened in all {len(rep)} models we re-ran, 24 of which make no free ATP; the 18% are the ones where a loop happened to be picked ({A('S2')}).</li>
<li><b>A few reactions running backwards carry most loops.</b> One, CMP nucleosidase (rxn00362), is in {pct(fam['families'][next(k for k in fam['families'] if 'rxn00362' in k)], NG)} of them. Nine mechanisms cover {pct(top9, NG)} ({A('S3')}).</li>
<li><b>Template edits alone are not enough.</b> {TXT_T}</li>
<li><b>Fix 1 was already upstream; fixes 2 and 3 were not.</b> Fix 1 was merged into ModelSEEDpy on December 1, but the panel, built December 20–21, used an October 27 version. Fix 2 catches failed solves, which had cost {failn} of {nA1} rebuilt models their growth. Fix 3 adds a small tolerance, because rounding error blocked thousands of harmless reactions in {pct(nrun, len(nb))} of them ({A('S5')}).</li>
<li><b>Slide 9:</b> {TXT_9}</li>
</ol>
<h2>Decisions for you</h2>
<ol>
{TXT_ASK}
</ol>
<h2>What you approved, and where it stands</h2>
<ul>
<li><b>Panel-10k rebuild: truth models done, predicted models running.</b> {TXT_REB}</li>
<li><b>Fixes upstream: submitted, no review yet, nothing merged.</b> ModelSEEDpy pull request 116 has fixes 2 and 3. ModelSEEDTemplates pull request {LINK['templates']} has {npr} of the 24 edits (the other {24 - npr} were already in 14 and 15; {A('S8')}), and {LINK['follow_up']}, opened December 24, has twelve more ({A('S10')}). We also corrected 14 (rxn13150 removed) and 20 (BV-BRC's name added).</li>
<li><b>EmilyKin model 96e917ee…: repaired</b> (125 ATP from nothing before, 0 now). No conclusion changes ({A('S9')}).</li>
</ul>
</section>

<h2 id="S1">S1. Where the 18% sits</h2>
<p>A truth model is built from an organism's own genome, then gapfilled to grow on glucose minimal medium. The gate gives it only water and protons and asks how much ATP it can hydrolyse; the right answer is zero. {c(NG)} of {c(N)} distinct truth models fail, all of them through ATP and none through biomass. {c(ext['atp_1000'])} reach the solver's flux limit of 1,000, which means an unlimited loop.</p>
<figure><figcaption>Models that needed more gapfilling leak more often, except in the top tenth</figcaption>{fig_dec}</figure>
{tbl(['Template', 'Truth models', 'Make ATP from nothing', 'Share'], [[n, c(ext['templates'][k]['n']), c(ext['templates'][k]['gated']), pct(ext['templates'][k]['gated'], ext['templates'][k]['n'], 1)] for n, k in (('Gram-negative', 'gramneg'), ('Gram-positive', 'grampos'), ('Archaea', 'archaea'))])}
<p>The top tenth is mostly Gram-negative, the group that leaks least. Of the panel's {c(PL['arm'])} prediction models, {c(PL['arm_leak'])} ({pct(PL['arm_leak'], PL['arm'], 1)}) also leak. The free ATP also inflated growth: the median growth rate on glucose is {ext['median_growth']['gated']:.2f} in the leaky models and {ext['median_growth']['passing']:.2f} in the others.</p>

<h2 id="S2">S2. Why the screen did nothing</h2>
<figure><figcaption>The screen as designed, and as it ran</figcaption>{fig_screen}</figure>
<p>The screen adds candidates in order of reliability until a test fails, then blocks the last one added. <code>ATPM_c0</code>, the reaction that measures ATP, has no ModelSEED ID, so it got a default penalty that almost nothing exceeds and was added near the very end. By then the loop reactions were already in. Blocking <code>ATPM_c0</code> made the test pass, and with no ATP drain left, every later test read zero.</p>
<ul>
<li><b>Evidence.</b> We re-ran the gapfill of {len(rep)} panel models (60 leaky, 24 passing) with every screen call recorded. All {len(rep)} gave the panel's own solution and the same gate value. In all {len(rep)}, <code>ATPM_c0</code> was the only thing blocked, out of 13,201 to 14,516 directions offered.</li>
<li><b>Origin.</b> Two changes had to meet. In October 2024 the screen began to offer reactions outside the template; in September 2025 the ATP reaction was named <code>ATPM_c0</code>, an ID the template lacks. A pipeline that uses the older name, <code>rxn00062_c0</code>, is protected, because that reaction is already in the draft and the main screen only offers directions the draft lacks. The new name reached our fork on March 11, 2026 and the screen change on March 14, so the defect has been complete there since then. No PyPI release has the defect.</li>
<li><b>Repair (fix 1).</b> The screen no longer offers test objectives, biomass or drains. It was written on November 18, 2026 (fork commit 311f720) and merged upstream on December 1 (cshenry/ModelSEEDpy pull request 110). The panel's pin, c2e31a0, is from October 27. EmilyKin had found and patched the same defect by October 21, but the panel's pin did not pick that up.</li>
{TXT_C13}
</ul>

<h2 id="S3">S3. What the loops are</h2>
<figure><figcaption>The commonest loop makes one ATP per turn and consumes nothing</figcaption>{fig_loop}
<p class="note">Orange: the wrong-way step that gapfilling added. Summed over its six reactions, this loop turns ADP, phosphate and a proton into ATP and water.</p></figure>
<p>CMP nucleosidase breaks CMP down. Running it backwards rebuilds CMP from two cheap parts, without the activated sugar (PRPP) that cells must pay for. Any route that later recovers energy from those parts then makes ATP for free. Most other mechanisms follow the same pattern: a one-way step allowed to run in reverse. The exception is rxn05939, which runs forwards and gains energy because it is written with one ferredoxin instead of two.</p>
<figure><figcaption>Mechanisms behind the {c(NG)} loops (one minimal loop per model)</figcaption>{fig_fam}</figure>
<p>Loops are short, mostly three to six reactions, and {c(1738)} of {c(NG)} are broken by blocking a single step. Each loop is counted once; 31 of the CMP loops also use one of the hydrolases. The database already marks a step as wrong-way in 626 loops (34%), but the templates allow it.</p>

<h2 id="S4" class="np">S4. Patches tested</h2>
<p>Each patch was tested by rebuilding panel models from their gene content with everything else unchanged. "Usable" means the model grows on glucose and makes no ATP from nothing.</p>
{T_arms}
<p>{TXT_T4}</p>
<p><b>Editing saved models without rebuilding</b> closes the loop in {c(rt['free'])} of {c(rt['n'])} models ({pct(rt['free'], rt['n'], 1)}), but only {c(rt['ok'])} ({pct(rt['ok'], rt['n'])}) still grow. {TXT_NG}</p>

<h2 id="S5">S5. Two follow-on bugs in the same code</h2>
<p>With the screen working, {failn} of {nA1} rebuilt models could not grow or failed to build: {300 - O['A1p'][1]} of the {O['A1p'][0]} that had been healthy and {300 - O['A1g'][1]} of the {O['A1g'][0]} leaky ones. Neither bug below involves an energy loop; both were hidden while the screen was off.</p>
<h3>Bug 2: a failed solve is taken as an answer</h3>
<p>After gapfilling, <code>run_test_conditions</code> re-tests the solution. If an ATP limit is exceeded, it blocks one more reaction and solves again. When that reaction was needed for growth, the second solve has no solution, but the code never checks and returns the solver's leftover values. The model then cannot grow, and ModelSEEDpy raises no error.</p>
<p><b>Fix 2</b> checks the second solve. If it fails, the reaction is reopened and another is tried. If no option is left, or after 10 rounds, the solution is kept as long as ATP on water and protons is zero, and the exceeded limits are recorded. Fix 2 recovered {resc} of {len(F2)} models: it found another reaction to block in {len(F2) - nkept}, and kept the solution above a limit in {nkept}. Those limits are heuristics (1.2 to 2 times the draft's own yield on each medium). The one most often exceeded is pyruvate with sulfite ({soft3} of {len(F2)} models): the sulfate-assimilation steps a cell needs also let it respire sulfite.</p>
<h3>Bug 3: exact ties block thousands of reactions</h3>
<p>A test fails when ATP is equal to or above its limit. Some models land exactly on a limit, for example 0.6 against 0.6, and rounding error then fails one harmless candidate after another. In {nrun} of {len(nb)} rebuilt models ({pct(nrun, len(nb))}) more than 2,000 directions were blocked, against about 400 normally.</p>
<p><b>Fix 3</b> adds a tolerance of one millionth. In {len(RUN)} affected models the median number blocked fell from {st.median(r['b1'] for r in RUN):,.0f} to {st.median(r['b8'] for r in RUN):,.0f}. {TXT_F3}</p>
<h3>All three together</h3>
<p>{TXT_T3}</p>
<p>Bugs 2 and 3 are still in upstream <code>main</code>; pull request 116 (December 22, open) fixes both and adds unit tests.</p>

<h2 id="S6">S6. What changes in the rebuilt models</h2>
{tbl(['Median per model (the 300 + 300 of S4)', 'Leaky: panel', 'Leaky: fix 1', 'Passing: panel', 'Passing: fix 1'], [
    ['Growth on glucose', f"{A1g['glc0']:.2f}", f"{A1g['glc']:.2f}", f"{A1p['glc0']:.2f}", f"{A1p['glc']:.2f}"],
    ['Reactions added by gapfilling', f"{A1g['new0']:.0f}", f"{A1g['new']:.0f}", f"{A1p['new0']:.0f}", f"{A1p['new']:.0f}"],
    ['Directions blocked by the screen', '1', f"{A1g['blocked']:.0f}", '1', f"{A1p['blocked']:.0f}"],
    ['Flux agreement with its panel version', '', f"{A1g['ruz']:.2f}", '', f"{A1p['ruz']:.2f}"],
    ['ATP per glucose with oxygen', 'unlimited', f"{med(YB, 'glc_o2', [u for u in YB if u in G]):.1f}", f"{med(YA, 'glc_o2', yp):.1f}", f"{med(YB, 'glc_o2', yp):.1f}"]], 'num2')}
<ul>
<li><b>Passing models change too.</b> Their fluxes agree with their own panel versions at a median of only {A1p['ruz']:.2f} (1 is identical), because their gapfills were also unscreened. Compared model by model, the typical one keeps {100 * PL['growth_ratio']['passing']:.0f}% of its growth.</li>
<li><b>Fix 3 changes fluxes, not growth.</b> In the {len(RUN)} affected models, median growth stays at {st.median(r['g8'] for r in RUN):.2f} (0.212 before, 0.215 after), but their fluxes agree with the version without fix 3 at a median of only {st.median(r['agree7'] for r in RUN if r['agree7'] is not None):.2f}.</li>
<li><b>The gate misses a few.</b> {sum(d['glc_o2'] > 38 for d in YA.values())} of {c(len(YA))} passing panel models make more than 38 ATP per glucose, a generous ceiling for respiration. After fix 1 the highest of {len(YB)} is {max(d['glc_o2'] for d in YB.values()):.1f}.</li>
<li><b>Cost.</b> A working screen takes longer: a median of about 3.6 minutes per gapfill with fix 1 on two busy machines, against about 40 seconds in the panel run.</li>
</ul>

<h2 id="S7">S7. Does slide 9 hold?</h2>
<p>{TXT_S7}</p>
<figure><figcaption>Flux agreement in the same organisms, before and after all three fixes</figcaption>{fig_head}</figure>
{tbl(['Arm', 'Scored: panel', 'Mean', 'Scored: rebuilt', 'Mean', 'Change in shared organisms (95% CI)'], [[ARMN[a], H(a, 'n0'), f"{H(a, 'mean0'):.3f}", H(a, 'n1'), f"{H(a, 'mean1'):.3f}", f"{H(a, 'diff'):+.3f} ({H(a, 'diff_ci')[0]:+.3f} to {H(a, 'diff_ci')[1]:+.3f})"] for a in ARMN], 'num2')}
<p>{TXT_S7B}</p>

<h2 id="S8">S8. Template edits proposed</h2>
<p>A second Claude agent checked each direction against Rhea, UniProt, BiGG (no entry found for 5) and the database's energies. It found no sign errors and no organism known to need a blocked direction. The current ModelSEED database (release 2.2.0) gives the same direction for 18 of the 24, is reversible for 2 (rxn13647, rxn05563) and has no direction for 4. The edits apply to all three v7 templates, where every one of these reactions is reversible today. "Loops" counts the loops that run through each reaction, and the pull requests are in ModelSEEDTemplates.</p>
{T_ed}
<p><b>Ferredoxin counts.</b> <code>rxn05939</code> and <code>rxn05937</code> should use two ferredoxins, like their duplicates; 54 loops exploit the mismatch in rxn05939. <code>rxn06990</code> has the same error and should change in the same edit, because correcting only rxn05937 opens a second route from NADPH to NADH. The edits tested in S4 left rxn06990 as it is. Open pull request 14 has the whole ferredoxin set, but it also carries 28 direction changes, 3 removals and about 100 other stoichiometry corrections that we did not test, so review it as a whole before merging.</p>
<p><b>Why edit templates if the screen works?</b> The screen can block any member of a loop, and it chooses without energy data: all 56,006 reactions load with no energy, because ModelSEEDpy looks for a field the current database does not have. It can therefore block a sound step and keep the wrong-way one. Closing wrong-way steps in the template removes that choice. Restoring the energies would help too, but we did not test it.</p>
{TXT_14}


<h2 id="S9">S9. Where else the defect reached</h2>
<p>The defect fires only when a pipeline names <code>ATPM_c0</code> as the ATP test, passes those tests to the gapfiller's screen, and runs a ModelSEEDpy version between the two changes and the fix.</p>
{tbl(['Pipeline', 'Exposed?', 'Outcome'], [
    ['PrGR flux validation: main run, low-coverage run, panel-10k', 'Yes', 'Leaky models built, then excluded by the gate (31 of 200 truths in the main run)'],
    ['PrGR region validation, Stage O and vote check', 'Yes', 'Gated. None of the 2,372 gapfilled models and none of the Stage O models leaks on complete medium; 121 of 1,020 models in the consensus-vote check on glucose do, and are excluded'],
    ['<code>deployment_d100/downstream_e3</code> (k/n against E3 study)', 'Yes; no gate until December 22', '<b>1 of 180 study models leaked; now repaired</b> (90 genomes, two builds each; EmilyKin ASV 96e917ee…, BV-BRC-only build). The loop is ATP synthase with chloride transport (rxn08233, rxn08234). None was uploaded'],
    ['MSCommunity ensemble vs union', 'Yes', '28 members dropped by the gate, 209 kept'],
    ['EmilyKin community models', 'Early rounds', 'Patched by October 21; no leak in the admitted models recounted'],
    ['Salterns scouting pilot (November 5)', 'Yes', 'Unknown; nothing delivered'],
    ['Salterns 2026 models', 'No', 'Built with the fix; 58 of 58 pass'],
    ['codiffusion, 3H11, salterns betaine models', 'No (older name, or the screen never ran)', 'No leak from this defect; the retired codiffusion v7 set leaks for another reason (no ATP tests)'],
    ['KBase ModelSEEDReconstruction', 'Probably not', 'Uses the older name; no KBase model was tested']])}

{S10}

<h2>Methods and limits</h2>
<ul>
<li>Every loop was recomputed from the saved model (all {c(NG)} matched the stored value) as the smallest set of fluxes that makes ATP. That is one loop per model, so a model may hold others.</li>
<li>Rebuilt samples were drawn at random: 300 leaky and 300 passing for fix 1, {len(sg)} and {len(sp)} for the other arms.</li>
<li>The root cause was re-tested by a second Claude agent with separately written code on 14 other models. All 11 leaky ones went to zero ATP once <code>ATPM_c0</code> was protected (two of them lost growth to bugs 2 and 3), and six rival explanations were ruled out.</li>
<li>{TXT_M}</li>
<li>The working screen also holds each model near its draft's own ATP yield, which lowers growth. Whether that is right for genomes with incomplete annotation was not tested.</li>
<li>Zero leaks in {len(nb)} rebuilt truth models still allows a panel-wide rate of up to about 1% (95% confidence). Keep the gate as a final check.</li>
<li>All steps ran on CPU on FM and TF; the gapfilling and flux solvers have no GPU path in our stack. Code and data: <code>~/Documents/prFBA/gem_flux_validation/atp_loops/</code>.</li>
</ul>
"""
html = f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>ATP from nothing in panel models</title><style>{CSS}.num2 td:nth-child(n+2),.num2 th:nth-child(n+2){{text-align:right;font-variant-numeric:tabular-nums}}</style></head><body>{body}</body></html>'
open(OUT + '.html', 'w').write(html)
with tempfile.TemporaryDirectory() as tmp:
    subprocess.run(['google-chrome', '--headless=new', '--no-sandbox', '--disable-gpu', '--no-pdf-header-footer', f'--user-data-dir={tmp}', '--window-size=720,1000', '--virtual-time-budget=4000', f'--print-to-pdf={OUT}.pdf', 'file://' + OUT.replace(' ', '%20') + '.html'], check=True, capture_output=True)
print(subprocess.run(['pdfinfo', OUT + '.pdf'], capture_output=True, text=True).stdout)
