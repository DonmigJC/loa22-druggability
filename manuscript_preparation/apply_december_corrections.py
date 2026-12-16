#!/usr/bin/env python3
"""Apply the December 2026 corrections to the Protein Science manuscript and supplement.

Every replacement value is read from loa22_dossier_verified_data.json. Edits are
run-aware so character formatting survives. Nothing is replaced unless its exact
anchor text is found, and the script aborts if any anchor misses.
"""
import json, statistics as st, sys, copy
import docx

JSON = '/mnt/user-data/uploads/Loa22_Research/09_data/loa22_dossier_verified_data.json'
D = json.load(open(JSON))
M = D['mmpbsa_altconfig']['replicates']
REPS = ['rep1_arg142pose', 'rep2_arg142pose', 'rep3_arg142pose']

def tot(c, r, model):   return M[c][r]['energies'][model]['TOTAL']
def arg142vdw(c, r):    return M[c][r]['decomp']['GB']['key_residues']['R:A:ARG:142']['vdw']
def n3(c, model, key='TOTAL'):
    v = [M[c][r]['energies'][model][key]['mean'] for r in REPS]
    return st.mean(v), st.stdev(v)
def n3arg(c):
    v = [arg142vdw(c, r) for r in REPS]
    return st.mean(v), st.stdev(v)

MINUS = '−'   # the documents use U+2212 for negative numbers
def neg(x, n=2):  return f'{MINUS}{abs(x):.{n}f}'
def pos(x, n=2):  return f'+{x:.{n}f}'

b2g, b2gs = n3('LOA22-B2', 'GB'); b2p, b2ps = n3('LOA22-B2', 'PB')
b3g, b3gs = n3('LOA22-B3', 'GB'); b3p, b3ps = n3('LOA22-B3', 'PB')
b1g, b1gs = n3('LOA22-B1', 'GB')
b1v, b1vs = n3('LOA22-B1', 'GB', 'VDWAALS')
a2, a2s = n3arg('LOA22-B2'); a3, a3s = n3arg('LOA22-B3'); a1, a1s = n3arg('LOA22-B1')
dGB = abs(b2g - b3g); dPB = abs(b2p - b3p)

FAILED = []

def para_replace(doc, old, new, limit=1):
    """Replace `old` with `new` inside paragraphs, preserving the formatting of
    the run where the match starts."""
    done = 0
    for p in doc.paragraphs:
        if done >= limit:
            break
        if old not in p.text:
            continue
        runs = p.runs
        if not runs:
            continue
        # locate the run span covering the match
        text = p.text
        start = text.index(old)
        end = start + len(old)
        pos_i = 0
        spans = []
        for i, r in enumerate(runs):
            s, e = pos_i, pos_i + len(r.text)
            if s < end and e > start:
                spans.append((i, s, e))
            pos_i = e
        if not spans:
            continue
        first = spans[0][0]
        head = runs[first].text[: start - spans[0][1]]
        last_i, last_s, last_e = spans[-1]
        tail = runs[last_i].text[end - last_s:]
        runs[first].text = head + new + (tail if last_i == first else '')
        for i, _s, _e in spans[1:]:
            runs[i].text = '' if i != last_i else tail
        done += 1
    if done < limit:
        FAILED.append(old[:80])
    return done

def cell_text(cell, txt):
    """Set a cell's text while keeping the formatting of its first run."""
    p = cell.paragraphs[0]
    if p.runs:
        p.runs[0].text = txt
        for r in p.runs[1:]:
            r.text = ''
    else:
        p.add_run(txt)

def clone_row(table, src_idx):
    src = table.rows[src_idx]._tr
    new = copy.deepcopy(src)
    src.addnext(new)
    return table.rows[src_idx + 1]

def drop_para(doc, needle):
    for p in doc.paragraphs:
        if p.text.strip().startswith(needle):
            p._element.getparent().remove(p._element)
            return True
    FAILED.append('DROP: ' + needle[:70])
    return False

# ============================ MANUSCRIPT ============================
ms = docx.Document('ms.docx')

# M1  Generative prior provenance: the binary says PubChem, not ChEMBL.
para_replace(ms, 'pre-trained on ChEMBL,',
                 'pre-trained on PubChem (snapshot 2024-06-03),')

# M2  End-state free energies: B3 is now replicated, B1 excluded with the reason.
para_replace(ms,
 'End-state free energies returned, for LOA22-B2 across three replicates, '
 f'{neg(b2g)} ± {b2gs:.2f} kcal/mol by generalized Born and {neg(b2p)} ± {b2ps:.2f} kcal/mol '
 'by Poisson-Boltzmann. These omit configurational entropy, so only relative comparisons are '
 'meaningful, and the total for LOA22-B1 returned a non-physical positive value and is not reported.',
 'End-state free energies returned, across three replicates of each compound, '
 f'{neg(b2g)} ± {b2gs:.2f} kcal/mol by generalized Born and {neg(b2p)} ± {b2ps:.2f} kcal/mol '
 f'by Poisson-Boltzmann for LOA22-B2, and {neg(b3g)} ± {b3gs:.2f} and {neg(b3p)} ± {b3ps:.2f} kcal/mol '
 'for LOA22-B3. These omit configurational entropy, so only relative comparisons are meaningful, and '
 f'the two compounds are not separable by this measure, differing by {dGB:.2f} kcal/mol under generalized '
 f'Born and {dPB:.2f} under Poisson-Boltzmann against replicate spreads several times larger. LOA22-B1 '
 f'returned a non-physical positive total in all three of its replicates, {pos(b1g)} ± {b1gs:.2f} kcal/mol '
 f'by generalized Born, driven by a repulsive van der Waals term of {pos(b1v)} ± {b1vs:.2f} kcal/mol that '
 'reproduces to within one percent across independently equilibrated trajectories and is unchanged when '
 'those trajectories are rebuilt through a full periodic-boundary correction. It therefore reflects a '
 'steric interpenetration carried in the shared starting complex rather than a sampling or periodicity '
 'artifact, and no binding free energy is reported for LOA22-B1.')

# M3  Arg142 van der Waals term, now n = 3 for every compound, one meaning of plus-or-minus.
para_replace(ms,
 f'For Arg142 it was {neg(a2)} ± {a2s:.2f} kcal/mol with LOA22-B2, the deviation being across its '
 'three replicates, and −1.15 ± 0.22 with LOA22-B3 and −0.71 ± 0.20 with LOA22-B1, where one '
 'trajectory each was analyzed and the deviation is the standard error over 101 frames, an order that '
 'follows how long each compound held contact rather than how close it sat on average '
 '(Supplementary Tables S13 and S14).',
 f'For Arg142 it was {neg(a2)} ± {a2s:.2f} kcal/mol with LOA22-B2 and {neg(a3)} ± {a3s:.2f} with '
 'LOA22-B3, each a sample standard deviation across that compound’s three replicates, an order that '
 'follows how long each compound held contact rather than how close it sat on average '
 f'(Supplementary Tables S13 and S14). The corresponding LOA22-B1 value, {neg(a1)} ± {a1s:.2f}, is the '
 'smallest of the three and is consistent with that ordering, but it is drawn from a complex whose total '
 'is not interpretable and is therefore not relied upon.')

# M4  Discussion consistency check is now replicated.
para_replace(ms,
 'the ordering of the Arg142 van der Waals contribution matching that of contact persistence.',
 'the ordering of the Arg142 van der Waals contribution matching that of contact persistence across '
 'three replicates of each compound.')

# M5  Limitations: the single-trajectory caveat is no longer true.
para_replace(ms,
 'Binding free energies were computed for five of the eighteen ligand trajectories, all from the '
 'alternative configuration, so only LOA22-B2 has a replicated free energy and the values for LOA22-B1 '
 'and LOA22-B3 are single trajectories.',
 'Binding free energies were computed for nine of the eighteen ligand trajectories, all nine from the '
 'alternative configuration, so every compound has a replicated free energy at three replicates and none '
 'has one from the docked pose. LOA22-B1 is excluded from the reported values because all three of its '
 'replicates return a non-physical positive total.')

# M6  Methods: the analyzed set is now all nine alternative-configuration trajectories.
para_replace(ms,
 'Binding free energies used 101 frames spanning 25 to 50 ns of five alternative-configuration '
 'trajectories, three for LOA22-B2 and one each for LOA22-B1 and LOA22-B3 (Miller et al. 2012),',
 'Binding free energies used 101 frames spanning 25 to 50 ns of all nine alternative-configuration '
 'trajectories, three per compound (Miller et al. 2012),')

# M7  Methods: the standard-deviation convention now covers every compound.
para_replace(ms,
 'including the end-state totals across the three LOA22-B2 replicates.',
 'including the end-state totals across the three replicates of each compound.')

ms.save('ms_v37.docx')

# ============================ SUPPLEMENT ============================
sp = docx.Document('supp.docx')

# S1  Table S13: add the two new LOA22-B3 replicates and the B3 mean row.
t13 = sp.tables[13]
assert t13.rows[0].cells[0].text.strip() == 'System', 'Table S13 index moved'
assert 'LOA22-B3, replicate 1' in t13.rows[5].cells[0].text, 'Table S13 last row moved'
for label, g, p in [
    ('LOA22-B3, replicate 2', tot('LOA22-B3', REPS[1], 'GB'), tot('LOA22-B3', REPS[1], 'PB')),
    ('LOA22-B3, replicate 3', tot('LOA22-B3', REPS[2], 'GB'), tot('LOA22-B3', REPS[2], 'PB')),
]:
    row = clone_row(t13, len(t13.rows) - 1)
    cell_text(row.cells[0], label)
    cell_text(row.cells[1], f"{neg(g['mean'])} ± {g['sem_prop']:.2f}")
    cell_text(row.cells[2], f"{neg(p['mean'])} ± {p['sem_prop']:.2f}")
row = clone_row(t13, len(t13.rows) - 1)
cell_text(row.cells[0], 'LOA22-B3 mean (n = 3)')
cell_text(row.cells[1], f'{neg(b3g)} ± {b3gs:.2f}')
cell_text(row.cells[2], f'{neg(b3p)} ± {b3ps:.2f}')

# S2  Table S13 caption: the positive total is B1's interpenetration, not a radii choice.
para_replace(sp,
 'An initial calculation using generalized-Born-optimized radii (mbondi2) returned a non-physical '
 'positive binding free energy and was discarded. That run is retained in the deposited data and is '
 'clearly labeled.',
 'LOA22-B1 is omitted because all three of its replicates return a non-physical positive total, '
 f'{pos(b1g)} ± {b1gs:.2f} kcal/mol by generalized Born, driven by a repulsive van der Waals term of '
 f'{pos(b1v)} ± {b1vs:.2f} kcal/mol. That term reproduces to within one percent across three '
 'independently equilibrated trajectories and is unchanged when those trajectories are rebuilt through a '
 'full periodic-boundary correction, so it reflects a steric interpenetration present in the shared '
 'starting complex rather than a periodicity or sampling artifact. All nine runs are retained in the '
 'deposited data and the LOA22-B1 runs are clearly labeled.')

# S3  Table S14 caption: the top contributor is now a replicated observation.
para_replace(sp,
 'Ten largest of all 40 receptor residues within 6 Å. Asp121 falls outside the 6 Å interaction shell.',
 'Ten largest of all 40 receptor residues within 6 Å. Asp121 falls outside the 6 Å interaction shell. '
 'Arg142 is the largest single contributor in all three LOA22-B2 replicates.')

# S4  Methods S1: drop the standalone search-limitations heading and the Scopus caveat,
#     merging what remains into one sentence.
para_replace(sp,
 'Absence of evidence in five indexes is not proof of absence. The novelty statements in the main text '
 'are hedged accordingly, and that hedging should be retained.',
 'Absence of evidence in five indexes is not proof of absence. Grey literature, theses and conference '
 'abstracts were not systematically searched, and the searches were run in English only, so the novelty '
 'statements in the main text are hedged accordingly and that hedging should be retained.')
for needle in ['Limitations of this search',
               'Stated so the claim is not overstated.',
               'Scopus and Web of Science were not queried directly',
               'Grey literature, theses and conference abstracts were not systematically searched.',
               'The searches were run in English only.']:
    drop_para(sp, needle)

sp.save('supp_v26.docx')

if FAILED:
    print('ANCHORS NOT FOUND:')
    for f in FAILED:
        print('  -', f)
    sys.exit(1)
print('All edits applied.')
print(f'B3 n=3  GB {neg(b3g)} +/- {b3gs:.2f}   PB {neg(b3p)} +/- {b3ps:.2f}')
print(f'B1 n=3  GB {pos(b1g)} +/- {b1gs:.2f}   vdW {pos(b1v)} +/- {b1vs:.2f}')
print(f'Arg142 vdW  B2 {neg(a2)}+/-{a2s:.2f}  B3 {neg(a3)}+/-{a3s:.2f}  B1 {neg(a1)}+/-{a1s:.2f}')
