"""Small static SVG helpers for the report (letter page, 720 px content width)."""
from html import escape as E
BLUE, ORANGE, GRAY, INK, MUTED, GRID = '#257de0', '#f47230', '#b9bcc2', '#191919', '#666666', '#e4e4e4'


def svg(w, h, body, label):
    return f'<svg viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" aria-label="{E(label)}">{body}</svg>'


def t(x, y, s, size=11, anchor='start', fill=INK, weight=400):
    return f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}" fill="{fill}" font-weight="{weight}">{E(str(s))}</text>'


def rbar(x, y, w, h, c, r=4):
    """bar growing right: square at the baseline, rounded at the data end"""
    if w <= 0.4: return ''
    r = min(r, w, h / 2)
    return f'<path d="M{x:.1f} {y:.1f}h{w - r:.1f}q{r} 0 {r} {r}v{h - 2 * r:.1f}q0 {r} {-r} {r}h{-(w - r):.1f}z" fill="{c}"/>'


def col(x, y0, w, h, c, r=4):
    if h <= 0.4: return ''
    r = min(r, h, w / 2)
    return f'<path d="M{x:.1f} {y0:.1f}v{-(h - r):.1f}q0 {-r} {r} {-r}h{w - 2 * r:.1f}q{r} 0 {r} {r}v{h - r:.1f}z" fill="{c}"/>'


def legend(items, x, y, size=11):
    out = ''
    for name, c in items:
        out += f'<rect x="{x}" y="{y - 9}" width="10" height="10" rx="2" fill="{c}"/>' + t(x + 15, y, name, size, fill=INK); x += 15 + 6.1 * len(name) * size / 11 + 18
    return out


def outcome_bars(rows, w=720, lab=292, rh=25, foot=None):
    """rows: (label, n, usable, nogrow, leak). Shares of n as one segmented bar with a 2 px gap."""
    top = 24; h = top + rh * len(rows) + 6; pw = w - lab - 58; b = legend([('no free ATP and grows', BLUE), ('no free ATP, no growth', GRAY), ('still makes free ATP', ORANGE)], 0, 12)
    for i, (name, n, a, g, l) in enumerate(rows):
        y = top + i * rh + 4; b += t(lab - 8, y + 12, name, 11, 'end'); x = lab
        for v, c in ((a, BLUE), (g, GRAY), (l, ORANGE)):
            bw = pw * v / n
            if v:
                ww = max(bw - 2, 1.5); b += f'<rect x="{x:.1f}" y="{y}" width="{ww:.1f}" height="16" rx="3" fill="{c}"/>'
                s = f'{100 * v / n:.0f}%'
                if bw > 30: b += t(x + 6, y + 12, s, 10.5, fill='#ffffff' if c == BLUE else INK, weight=600)
            x += bw
        b += t(lab + pw + 6, y + 12, f'n = {n:,}', 10, fill=MUTED)
    return svg(w, h, b, 'Outcome of each patch as share of models')


def columns(vals, labels, w=420, h=190, ymax=50, step=10, xlabel='', ylabel=''):
    l, r, tp, bt = 34, 6, 22, 40; pw, ph = w - l - r, h - tp - bt; b = t(0, 11, ylabel, 10.5, fill=MUTED)
    for g in range(0, ymax + 1, step):
        y = tp + ph * (1 - g / ymax); b += f'<line x1="{l}" x2="{w - r}" y1="{y:.1f}" y2="{y:.1f}" stroke="{GRID}"/>' + t(l - 5, y + 3.5, f'{g}%', 10, 'end', MUTED)
    bw = pw / len(vals); cw = min(24, bw - 6)
    for i, v in enumerate(vals):
        x = l + i * bw + (bw - cw) / 2; b += col(x, tp + ph, cw, ph * v / ymax, BLUE); b += t(x + cw / 2, tp + ph + 13, labels[i], 9.5, 'middle', MUTED)
        if i in (0, len(vals) // 2 - 1, vals.index(max(vals)), len(vals) - 1): b += t(x + cw / 2, tp + ph * (1 - v / ymax) - 4, f'{v:.0f}%' if v >= 1 else f'{v:.1f}%', 10, 'middle', INK, 600)
    return svg(w, h, b + t(l + pw / 2, h - 6, xlabel, 10.5, 'middle', MUTED), ylabel)


def hbars(rows, w=720, lab=430, rh=22, maxv=None, fmt=lambda v: f'{v:,}'):
    maxv = maxv or max(r[1] for r in rows); b = ''; pw = w - lab - 90
    for i, (name, v, note) in enumerate(rows):
        y = i * rh + 3; b += t(lab - 8, y + 12, name, 11, 'end') + rbar(lab, y, pw * v / maxv, 16, GRAY if note == 'other' else BLUE) + t(lab + pw * v / maxv + 6, y + 12, fmt(v), 10.5, fill=INK)
    return svg(w, rh * len(rows) + 4, b, 'bars')


def arrow_defs():
    return '<defs><marker id="ah" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="7" markerHeight="7" orient="auto"><path d="M0 0L8 4L0 8z" fill="#555"/></marker><marker id="ao" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="7" markerHeight="7" orient="auto"><path d="M0 0L8 4L0 8z" fill="#f47230"/></marker></defs>'


def box(x, y, w, h, lines, stroke='#c9ccd2', fill='#fafafa', size=10.5, bold=0):
    b = f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6" fill="{fill}" stroke="{stroke}"/>'
    y0 = y + h / 2 - (len(lines) - 1) * 6.6 + 3.8
    return b + ''.join(t(x + w / 2, y0 + i * 13.2, s, size, 'middle', INK, 600 if i < bold else 400) for i, s in enumerate(lines))


def line(x1, y1, x2, y2, c='#555', m='ah', w=1.5):
    return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}" marker-end="url(#{m})"/>'


def paired(rows, w=720, rh=34, lo=0.4, hi=1.0, lab=210, names=('panel as built', 'rebuilt with all three fixes')):
    """rows: (label, v0, v1, note)"""
    top = 26; ph = rh * len(rows); h = top + ph + 34; pw = w - lab - 150; X = lambda v: lab + pw * (v - lo) / (hi - lo); b = legend([(names[0], GRAY), (names[1], BLUE)], lab, 12)
    for k in range(int(round((hi - lo) / 0.1)) + 1):
        g = lo + 0.1 * k; b += f'<line x1="{X(g):.1f}" x2="{X(g):.1f}" y1="{top}" y2="{top + ph}" stroke="{GRID}"/>' + t(X(g), top + ph + 13, f'{g:.1f}', 10, 'middle', MUTED)
    for i, (n, a, c, note) in enumerate(rows):
        y = top + rh * i + rh / 2; b += t(lab - 10, y + 4, n, 11, 'end') + f'<line x1="{X(a):.1f}" x2="{X(c):.1f}" y1="{y}" y2="{y}" stroke="#c9ccd2" stroke-width="2"/>'
        for v, cc in ((a, GRAY), (c, BLUE)): b += f'<circle cx="{X(v):.1f}" cy="{y}" r="6" fill="{cc}" stroke="#fff" stroke-width="2"/>'
        b += t(w - 142, y + 4, note, 10.5, fill=INK)
    return svg(w, h, b + t(lab + pw / 2, h - 4, 'mean flux agreement with the true-genome model on glucose (1 = identical)', 10.5, 'middle', MUTED), 'paired agreement')
