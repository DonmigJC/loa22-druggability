#!/usr/bin/env python3
"""Verify round 1 landed, then apply round 2: delete Supplementary Methods S1,
renumber Methods S2 to S1, and repoint every manuscript cross-reference."""
import sys, re, copy
import docx
from docx.table import Table
from docx.text.paragraph import Paragraph
from manifest import ROUND1, ROUND2

PROBLEMS = []

def body_items(doc):
    out, ti = [], 0
    for ch in doc.element.body.iterchildren():
        if ch.tag.endswith('}p'):
            out.append(('P', Paragraph(ch, doc), None))
        elif ch.tag.endswith('}tbl'):
            out.append(('T', Table(ch, doc), ti)); ti += 1
    return out

def flat(doc):
    parts = [p.text for p in doc.paragraphs]
    for t in doc.tables:
        for r in t.rows:
            for c in r.cells:
                parts.append(c.text)
    return "\n".join(parts)

def para_replace(doc, old, new, tag):
    for p in doc.paragraphs:
        if old in p.text and p.runs:
            t = p.text; s = t.index(old); e = s + len(old)
            pos, spans = 0, []
            for i, r in enumerate(p.runs):
                a, b = pos, pos + len(r.text)
                if a < e and b > s: spans.append((i, a, b))
                pos = b
            f = spans[0][0]; head = p.runs[f].text[: s - spans[0][1]]
            li, ls, _ = spans[-1]; tail = p.runs[li].text[e - ls:]
            p.runs[f].text = head + new + (tail if li == f else '')
            for i, _a, _b in spans[1:]:
                p.runs[i].text = '' if i != li else tail
            return True
    PROBLEMS.append(f'{tag}: anchor not found -> {old[:70]}')
    return False

# ---------- 1. verify round 1 actually landed in the saved files ----------
txt = {'Manuscript': flat(docx.Document('ms37.docx')),
       'Supplement': flat(docx.Document('supp26.docx'))}
for e in ROUND1:
    if e['kind'] in ('text',):
        if e['old'] not in e['new'] and e['old'] in txt[e['doc']]:
            PROBLEMS.append(f"{e['id']}: round-1 OLD text still present in {e['doc']}")
        if e['new'] not in txt[e['doc']]:
            PROBLEMS.append(f"{e['id']}: round-1 NEW text missing from {e['doc']}")
if PROBLEMS:
    print('ROUND 1 VERIFICATION FAILED'); [print(' -', p) for p in PROBLEMS]; sys.exit(1)
print(f'Round 1 verified: {sum(1 for e in ROUND1 if e["kind"]=="text")} text edits present, old text gone.')

# ---------- 2. supplement: delete Methods S1 block ----------
sp = docx.Document('supp26.docx')
items = body_items(sp)
start = end = None
for i, (k, o, _) in enumerate(items):
    if k == 'P' and o.text.strip().startswith('Methods S1.'): start = i
    if k == 'P' and o.text.strip().startswith('Methods S2.'): end = i
assert start is not None and end is not None and end > start, 'Methods S1/S2 headings not located'
removed_p = removed_t = 0
for k, o, _idx in items[start:end]:
    el = o._element if k == 'P' else o._tbl
    el.getparent().remove(el)
    if k == 'P': removed_p += 1
    else: removed_t += 1
print(f'Deleted Methods S1: {removed_p} paragraphs and {removed_t} tables.')

# ---------- 3. supplement: renumber Methods S2 -> S1 ----------
renum = 0
if para_replace(sp, 'Methods S2. Extended computational methods',
                    'Methods S1. Extended computational methods', 'S7'):
    renum += 1
SUBS = ['S2.1 Computational environment',
        'S2.2 Structure validation, full output',
        'S2.3 Sequence alignment parameters',
        'S2.4 Receptor atom-type composition',
        'S2.5 Generative model architecture and run statistics',
        'S2.6 Convention used in the deposited score file',
        'S2.7 Decoy matching tolerances',
        'S2.8 Conformer generation for parameterization',
        'S2.9 Molecular dynamics, full parameter set',
        'S2.10 Trajectory analysis parameters',
        'S2.11 End-state free energy sampling']
for s in SUBS:
    if para_replace(sp, s, 'S1.' + s[3:], 'S7'):
        renum += 1
print(f'Renumbered {renum} headings (1 section + {renum-1} subsections).')

# ---------- 4. supplement: contents table ----------
t0 = sp.tables[0]
rows = {r.cells[0].text.strip(): r for r in t0.rows}
assert 'Methods S1' in rows and 'Methods S2' in rows, 'contents rows not found'
tr = rows['Methods S1']._tr; tr.getparent().remove(tr)          # drop literature-search row
cell = rows['Methods S2'].cells[0]
p = cell.paragraphs[0]
if p.runs:
    p.runs[0].text = 'Methods S1'
    for r in p.runs[1:]: r.text = ''
else:
    p.add_run('Methods S1')
print('Contents table updated.')
sp.save('supp_v27.docx')

# ---------- 5. manuscript cross-references ----------
ms = docx.Document('ms37.docx')
for e in ROUND2:
    if e['doc'] == 'Manuscript' and e['kind'] == 'text':
        para_replace(ms, e['old'], e['new'], e['id'])
ms.save('ms_v38.docx')

# ---------- 6. post-checks ----------
sv = flat(docx.Document('supp_v27.docx'))
mv = flat(docx.Document('ms_v38.docx'))
for probe, where in [('Literature search strategy', 'Supplement'),
                     ('Methods S2', 'Supplement'),
                     ('S2.1', 'Supplement'), ('S2.11', 'Supplement'),
                     ('Scopus', 'Supplement'),
                     ('Methods S2', 'Manuscript'),
                     ('literature search recorded', 'Manuscript')]:
    src = sv if where == 'Supplement' else mv
    if probe in src:
        PROBLEMS.append(f'{where} still contains "{probe}"')
for probe, where in [('Methods S1. Extended computational methods', 'Supplement'),
                     ('S1.1 Computational environment', 'Supplement'),
                     ('S1.11 End-state free energy sampling', 'Supplement'),
                     ('Supplementary Methods S1 gives the full parameter sets', 'Manuscript'),
                     ('Table S15', 'Supplement'), ('Figure S6', 'Supplement'),
                     ('Table S2', 'Supplement'), ('Figure S2', 'Supplement')]:
    src = sv if where == 'Supplement' else mv
    if probe not in src:
        PROBLEMS.append(f'{where} is missing "{probe}"')
if PROBLEMS:
    print('POST-CHECK FAILED'); [print(' -', p) for p in PROBLEMS]; sys.exit(1)
print('Round 2 applied and post-checked clean.')
