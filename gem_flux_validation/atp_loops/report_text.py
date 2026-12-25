# executed by build_report.py (numbers and helpers come from there)
f1 = lambda x, d=1: f'{x:.{d}f}'; c = lambda n: f'{n:,}'
A1g, A1p = arms['A1:gated'], arms['A1:passing']
H = lambda a, k: hl[a][k]
ARMN = {'s16_fl_incl': 'Full-length 16S, source kept', 's16_fl_excl': 'Full-length 16S, source removed', 's16_v4_excl': 'V4 16S, source removed', 's16_fl_fmask': 'Full-length 16S, family masked'}
med = lambda D, k, U: st.median(D[u][k] for u in U)

# ---- figures
fig_out = outcome_bars([r for r in [
    ('Leaky models as built', *[len(cg), 0, 0, len(cg)]),
    ('Template edits on the saved model, no rebuild', rt['n'], rt['ok'], rt['free'] - rt['ok'], rt['n'] - rt['free']),
    ('Template edits, rebuilt, gapfiller unfixed', *O['A2g']),
    ('Fix 1: gapfiller screen repaired', *O['A1g']),
    ('Fix 1 + template edits', *O['A3g']),
    ("Fix 1 + fix 2", *O["A7g"])] if r[1]])
fig_dec = columns([100 * d['gated'] / d['n'] for d in ext['deciles']], [f"{d['lo']}–{d['hi']}" for d in ext['deciles']], w=720, h=190, xlabel='reactions added by gapfilling (tenths of the panel, about 1,000 models each)', ylabel='models that make ATP from nothing')
FN = [('CMP rebuilt from cytosine + ribose-5-P (rxn00362 backwards)', 'rxn00362'), ('NAD precursor rebuilt from AMP (rxn02154 backwards)', 'rxn02154'), ('Sugar and nucleoside hydrolases backwards (7 reactions)', 'Sugar'), ('Glucose-6-P antiporter backwards, against its symporter (rxn05563)', 'rxn05563'), ('Acetate reduced by PQQH2 (rxn00749 backwards)', 'rxn00749'), ('GAPDH that skips ATP, backwards (rxn23850)', 'rxn23850'), ('Ammonia oxidised by quinones (rxn13647, rxn13648 backwards)', 'rxn13647'), ('Two copies of one reaction, 1 vs 2 ferredoxins (rxn05939)', 'rxn05939'), ('Aspartate oxidase backwards (rxn08166)', 'rxn08166')]
fr = [(n, next(v for k, v in fam['families'].items() if key in k)) for n, key in FN]; fr.sort(key=lambda x: -x[1])
fig_fam = hbars([(n, v, '') for n, v in fr] + [('36 other small mechanisms' if False else 'All others', fam['families']['Other'], 'other')], lab=400, fmt=lambda v: f'{v:,} ({100 * v / fam["n"]:.0f}%)')
top9 = fam['n'] - fam['families']['Other']

d = arrow_defs()
# how the screen works / failed
b = d + t(0, 12, 'What the screen should do', 11, weight=600) + t(0, 112, 'What it did in the panel', 11, weight=600)
for y, L in ((22, [['Offer every candidate', 'direction (about 14,000)'], ['Maximise ATP hydrolysis', '(ATPM_c0) on water + H+'], ['ATP appears: block the', 'candidate that lets it'], ['Gapfill from what is left,', 're-test the solution']]), (122, [['Offer every candidate', 'and ATPM_c0 itself'], ['Maximise ATP hydrolysis', '(ATPM_c0) on water + H+'], ['ATP appears: block', 'ATPM_c0, nothing else'], ['Every later test reads 0', 'and passes; loops go in']])):
    for i, s in enumerate(L):
        bad = y > 100 and i in (0, 2, 3); b += box(i * 184, y, 160, 54, s, stroke=ORANGE if bad else '#c9ccd2', fill='#fff5ef' if bad else '#fafafa')
        if i < 3: b += line(i * 184 + 161, y + 27, i * 184 + 183, y + 27)
fig_screen = svg(720, 180, b, 'The ATP screen as designed and as it ran')
# the dominant loop
b = d; nodes = {'cyt': (20, 66, ['Cytosine +', 'ribose-5-P']), 'cmp': (210, 66, ['CMP']), 'cyd': (400, 66, ['Cytidine']), 'r1p': (590, 66, ['Cytosine +', 'ribose-1-P'])}
for k, (x, y, s) in nodes.items(): b += box(x, y, 110, 40, s, bold=1)
b += line(131, 86, 208, 86, ORANGE, 'ao', 2.5) + t(168, 54, 'rxn00362', 10, 'middle', weight=600) + t(168, 68, 'backwards', 10, 'middle')
b += line(321, 86, 398, 86) + t(360, 101, 'rxn01128', 10, 'middle') + line(511, 86, 588, 86) + t(550, 78, 'rxn01648', 10, 'middle')
b += f'<path d="M335 84q25 -48 50 -4" fill="none" stroke="#555" stroke-width="1.5" marker-end="url(#ah)"/>' + t(360, 40, 'ADP → ATP', 11, 'middle', weight=600) + t(360, 26, '(with rxn09562, rxn00239)', 10, 'middle', MUTED)
b += t(550, 58, '+ phosphate', 10, 'middle', MUTED)
b += f'<path d="M645 108v30h-570v-28" fill="none" stroke="#555" stroke-width="1.5" marker-end="url(#ah)"/>' + t(360, 153, 'rxn00778 turns ribose-1-P back into ribose-5-P, and cytosine is reused', 10.5, 'middle', MUTED)
fig_loop = svg(720, 160, b, 'The commonest loop')
rows_h = [(ARMN[a], H(a, 'both0'), H(a, 'both1'), f"{H(a, 'both0'):.3f} → {H(a, 'both1'):.3f} (n = {H(a, 'n_both')})") for a in ARMN]
fig_head = paired(rows_h, lo=0.4, hi=1.0)

tbl = lambda head, rows, cls='': f'<table class="{cls}"><thead><tr>' + ''.join(f'<th>{h}</th>' for h in head) + '</tr></thead><tbody>' + ''.join('<tr>' + ''.join(f'<td>{x}</td>' for x in r) + '</tr>' for r in rows) + '</tbody></table>'

def armrow(name, k, what):
    g, p = O[k + 'g'], O[k + 'p']; return [name, what, f'{g[0]}', f'{g[3]}', f'{g[1]}', f'{p[0]}', f'{p[3]}', f'{p[1]}']

T_arms = tbl(['Patch', 'What changes', 'Leaky models rebuilt', 'still leak', 'usable', 'Passing models rebuilt', 'leak', 'usable'], [
    armrow('Template edits only', 'A2', '24 directions and 2 ferredoxin counts; gapfiller as in the panel'),
    armrow('Fix 1', 'A1', 'ATPM_c0, biomass and drains are never offered to the screen'),
    armrow('Fix 1 + template edits', 'A3', 'both'),
    armrow('Whole newer ModelSEEDpy', 'A5', 'fork commit 311f720: fix 1 plus everything else changed since the pin'),
    armrow('Fix 1 + fix 2', 'A7', 'fix 2 on the models fix 1 lost')], 'num')
import json as _j, os as _o
LINK = _j.load(open('data/pr_links.json')) if _o.path.exists('data/pr_links.json') else {'templates': 'TBD'}
T_ed = tbl(['Reaction', 'What it is', 'Allow', 'Loops', 'Pull request'], [[e['rxn'], re.sub(r'\s*\(#\d+\)|; database.*$|\s*\(as ModelSEEDTemplates#15\)|: reverse.*$', '', e['why']), 'forward only' if e['allow'] == '>' else 'reverse only', c(e['loops']), '#' + LINK['templates'] if e['pr'] == 'none' else e['pr']] for e in sorted(edits['edits'], key=lambda e: -e['loops'])], 'ed')
npr = sum(e['pr'] == 'none' for e in edits['edits'])

exec(open('report_vars.py').read())
exec(open('report_body.py').read())
