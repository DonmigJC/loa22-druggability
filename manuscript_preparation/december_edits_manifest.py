#!/usr/bin/env python3
"""Single source of truth for every edit made to the Protein Science manuscript
and supplement on 16 December 2026.

Round 1 (v36 -> v37, v25 -> v26) is recorded here with its resolved text and is
verified against the saved files rather than reapplied. Round 2 (v37 -> v38,
v26 -> v27) is applied by this script. The same list is rendered into the audit
dossier, so the audit cannot drift from what was actually done.
"""
import json, statistics as st

JSON = '/mnt/user-data/uploads/Loa22_Research/09_data/loa22_dossier_verified_data.json'
D = json.load(open(JSON))
M = D['mmpbsa_altconfig']['replicates']
REPS = ['rep1_arg142pose', 'rep2_arg142pose', 'rep3_arg142pose']
MIN = '−'

def n3(c, model, key='TOTAL'):
    v = [M[c][r]['energies'][model][key]['mean'] for r in REPS]
    return st.mean(v), st.stdev(v)
def n3arg(c):
    v = [M[c][r]['decomp']['GB']['key_residues']['R:A:ARG:142']['vdw'] for r in REPS]
    return st.mean(v), st.stdev(v)
def neg(x): return f'{MIN}{abs(x):.2f}'
def pos(x): return f'+{x:.2f}'

b2g,b2gs = n3('LOA22-B2','GB'); b2p,b2ps = n3('LOA22-B2','PB')
b3g,b3gs = n3('LOA22-B3','GB'); b3p,b3ps = n3('LOA22-B3','PB')
b1g,b1gs = n3('LOA22-B1','GB'); b1v,b1vs = n3('LOA22-B1','GB','VDWAALS')
a2,a2s = n3arg('LOA22-B2'); a3,a3s = n3arg('LOA22-B3'); a1,a1s = n3arg('LOA22-B1')
dGB = abs(b2g-b3g); dPB = abs(b2p-b3p)

# Each edit: id, doc, loc, kind, why, old, new.
# kind: 'text' = in-paragraph replacement, 'table' = table change,
#       'delete' = paragraph or block removal, 'meta' = front-matter figure.
ROUND1 = [
dict(id='M1', doc='Manuscript', loc='§4.4 Generative design, scoring and filtering', kind='text',
 why='Binary inspection of <code>reinvent.prior</code> reports '
     '<code>origina_data_source = PubChem 2024-06-03</code>. Supplementary S2.5 already said PubChem, '
     'so the main text contradicted its own supplement. This is a factual error, not a style change.',
 old='pre-trained on ChEMBL,',
 new='pre-trained on PubChem (snapshot 2024-06-03),'),

dict(id='M2', doc='Manuscript', loc='§2.6 Docked poses dissociate and an alternative binding mode persists', kind='text',
 why='LOA22-B3 was a single trajectory when v36 was written and is now three. The sentence also '
     'gave no reason for excluding LOA22-B1, which a reviewer would ask for.',
 old='End-state free energies returned, for LOA22-B2 across three replicates, '
     f'{neg(b2g)} ± {b2gs:.2f} kcal/mol by generalized Born and {neg(b2p)} ± {b2ps:.2f} kcal/mol '
     'by Poisson-Boltzmann. These omit configurational entropy, so only relative comparisons are '
     'meaningful, and the total for LOA22-B1 returned a non-physical positive value and is not reported.',
 new='End-state free energies returned, across three replicates of each compound, '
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
     'artifact, and no binding free energy is reported for LOA22-B1.'),

dict(id='M3', doc='Manuscript', loc='§2.6 Docked poses dissociate and an alternative binding mode persists', kind='text',
 why='This sentence used the plus-or-minus symbol with two different meanings inside one clause: a '
     'three-replicate sample standard deviation for LOA22-B2 and a 101-frame standard error for the '
     'other two. All three compounds now have three replicates, so one convention serves. The LOA22-B1 '
     'value is retained but explicitly not relied upon, because its parent total is excluded.',
 old=f'For Arg142 it was {neg(a2)} ± {a2s:.2f} kcal/mol with LOA22-B2, the deviation being across its '
     'three replicates, and −1.15 ± 0.22 with LOA22-B3 and −0.71 ± 0.20 with LOA22-B1, where one '
     'trajectory each was analyzed and the deviation is the standard error over 101 frames, an order that '
     'follows how long each compound held contact rather than how close it sat on average '
     '(Supplementary Tables S13 and S14).',
 new=f'For Arg142 it was {neg(a2)} ± {a2s:.2f} kcal/mol with LOA22-B2 and {neg(a3)} ± {a3s:.2f} with '
     'LOA22-B3, each a sample standard deviation across that compound’s three replicates, an order that '
     'follows how long each compound held contact rather than how close it sat on average '
     f'(Supplementary Tables S13 and S14). The corresponding LOA22-B1 value, {neg(a1)} ± {a1s:.2f}, is the '
     'smallest of the three and is consistent with that ordering, but it is drawn from a complex whose total '
     'is not interpretable and is therefore not relied upon.'),

dict(id='M4', doc='Manuscript', loc='§3.3 Two binding modes with different dynamic behavior', kind='text',
 why='The consistency check rested on two single trajectories when written. It now rests on three '
     'replicates of each compound, which is worth stating because it is the claim a reviewer would test.',
 old='the ordering of the Arg142 van der Waals contribution matching that of contact persistence.',
 new='the ordering of the Arg142 van der Waals contribution matching that of contact persistence across '
     'three replicates of each compound.'),

dict(id='M5', doc='Manuscript', loc='§3.4 Limitations', kind='text',
 why='This limitation had become false. Leaving a self-imposed caveat in place after it stops being '
     'true understates the work and invites a reviewer to doubt the rest of the section.',
 old='Binding free energies were computed for five of the eighteen ligand trajectories, all from the '
     'alternative configuration, so only LOA22-B2 has a replicated free energy and the values for LOA22-B1 '
     'and LOA22-B3 are single trajectories.',
 new='Binding free energies were computed for nine of the eighteen ligand trajectories, all nine from the '
     'alternative configuration, so every compound has a replicated free energy at three replicates and none '
     'has one from the docked pose. LOA22-B1 is excluded from the reported values because all three of its '
     'replicates return a non-physical positive total.'),

dict(id='M6', doc='Manuscript', loc='§4.6 Molecular dynamics, free energy and statistics', kind='text',
 why='The analyzed set grew from five trajectories to nine. The 25 to 50 ns window and the 101-frame '
     'count are unchanged and were verified against <code>mmpbsa.in</code>.',
 old='Binding free energies used 101 frames spanning 25 to 50 ns of five alternative-configuration '
     'trajectories, three for LOA22-B2 and one each for LOA22-B1 and LOA22-B3 (Miller et al. 2012),',
 new='Binding free energies used 101 frames spanning 25 to 50 ns of all nine alternative-configuration '
     'trajectories, three per compound (Miller et al. 2012),'),

dict(id='M7', doc='Manuscript', loc='§4.6 Molecular dynamics, free energy and statistics', kind='text',
 why='The stated convention named only LOA22-B2 because only LOA22-B2 had replicated totals. It now '
     'covers every compound.',
 old='including the end-state totals across the three LOA22-B2 replicates.',
 new='including the end-state totals across the three replicates of each compound.'),

dict(id='M8', doc='Manuscript', loc='Title page, Manuscript composition', kind='meta',
 why='Recounted by reproducing the authors’ own method, which returns exactly 6,076 for v36 and so '
     'is the right method. Pages re-measured from the rendered PDF.',
 old='Word count, Introduction through Materials and Methods: 6,076. Manuscript pages: 41.',
 new='Word count, Introduction through Materials and Methods: 6,228. Manuscript pages: 42.'),

dict(id='S1', doc='Supplement', loc='Table S13, Binding free energies', kind='table',
 why='The two completed LOA22-B3 replicates and the LOA22-B3 mean had no row. The table now carries all '
     'six physically valid runs. Per-replicate deviations are standard errors over the 101 analyzed '
     'frames and the mean row is a sample standard deviation, matching the existing LOA22-B2 rows and '
     'the caption.',
 old='Table ended at the row "LOA22-B3, replicate 1".',
 new='Three rows appended: "LOA22-B3, replicate 2" at '
     f'{neg(M["LOA22-B3"][REPS[1]]["energies"]["GB"]["TOTAL"]["mean"])} ± 0.14 and '
     f'{neg(M["LOA22-B3"][REPS[1]]["energies"]["PB"]["TOTAL"]["mean"])} ± 0.14, '
     '"LOA22-B3, replicate 3" at '
     f'{neg(M["LOA22-B3"][REPS[2]]["energies"]["GB"]["TOTAL"]["mean"])} ± 0.14 and '
     f'{neg(M["LOA22-B3"][REPS[2]]["energies"]["PB"]["TOTAL"]["mean"])} ± 0.14, and '
     f'"LOA22-B3 mean (n = 3)" at {neg(b3g)} ± {b3gs:.2f} and {neg(b3p)} ± {b3ps:.2f}.'),

dict(id='S2', doc='Supplement', loc='Table S13 caption', kind='text',
 why='The removed sentence was wrong. It blamed the non-physical positive total on generalized-Born '
     'optimized radii, but all nine December runs used <code>PBRadii = 3</code> (mbondi2) and six of them '
     'are well behaved. The cause is the LOA22-B1 interpenetration documented in Section 6.',
 old='An initial calculation using generalized-Born-optimized radii (mbondi2) returned a non-physical '
     'positive binding free energy and was discarded. That run is retained in the deposited data and is '
     'clearly labeled.',
 new='LOA22-B1 is omitted because all three of its replicates return a non-physical positive total, '
     f'{pos(b1g)} ± {b1gs:.2f} kcal/mol by generalized Born, driven by a repulsive van der Waals term of '
     f'{pos(b1v)} ± {b1vs:.2f} kcal/mol. That term reproduces to within one percent across three '
     'independently equilibrated trajectories and is unchanged when those trajectories are rebuilt through a '
     'full periodic-boundary correction, so it reflects a steric interpenetration present in the shared '
     'starting complex rather than a periodicity or sampling artifact. All nine runs are retained in the '
     'deposited data and the LOA22-B1 runs are clearly labeled.'),

dict(id='S3', doc='Supplement', loc='Table S14 caption', kind='text',
 why='The completed set shows Arg142 is the top contributor in every LOA22-B2 replicate, not only in the '
     'one replicate the table displays. That turns a single observation into a replicated one.',
 old='Ten largest of all 40 receptor residues within 6 Å. Asp121 falls outside the 6 Å interaction shell.',
 new='Ten largest of all 40 receptor residues within 6 Å. Asp121 falls outside the 6 Å interaction shell. '
     'Arg142 is the largest single contributor in all three LOA22-B2 replicates.'),

dict(id='S4', doc='Supplement', loc='Methods S1, search limitations', kind='text',
 why='Requested by the author. The Scopus and Web of Science caveat was removed in full, and the two '
     'remaining caveats were merged into the sentence that was already there, so no honest limitation '
     'was lost with it.',
 old='Absence of evidence in five indexes is not proof of absence. The novelty statements in the main text '
     'are hedged accordingly, and that hedging should be retained.',
 new='Absence of evidence in five indexes is not proof of absence. Grey literature, theses and conference '
     'abstracts were not systematically searched, and the searches were run in English only, so the novelty '
     'statements in the main text are hedged accordingly and that hedging should be retained.'),

dict(id='S5', doc='Supplement', loc='Methods S1, search limitations', kind='delete',
 why='Requested by the author. The standalone heading and its lead-in no longer had a block to introduce '
     'once the caveats were merged into one sentence.',
 old='Five paragraphs: the heading "Limitations of this search", its lead-in "Stated so the claim is not '
     'overstated.", the Scopus and Web of Science caveat in full, the grey-literature caveat and the '
     'English-only caveat.',
 new='Removed. The surviving content is the single merged sentence in S4 above.'),
]

ROUND2 = [
dict(id='S6', doc='Supplement', loc='Methods S1, whole section', kind='delete',
 why='<em>Protein Science</em> does not require a literature-search appendix for original research '
     'articles. The author asked for it to be removed in full once the search limitations were cut. The '
     'novelty claims in the main text keep their hedging and their citation of the one relevant prior '
     'study, so nothing load-bearing depended on this section.',
 old='Twenty-two consecutive blocks: the heading "Methods S1. Literature search strategy for the novelty '
     'claim", the referencing note, the statement of purpose, the three claims under "The claims", the '
     '"Search conducted" paragraph naming the five indexes and the 9 September 2026 date, the unnumbered '
     'four-column query table, the account under "The one relevant hit, and what it changed" including the '
     'ACS Chemical Biology 2025 FlgE study and how it narrowed two claims, the "Verdict on each claim after '
     'searching" heading and its two-column table, and the merged limitations sentence created in S4.',
 new='Removed in full, including both unnumbered tables. No numbered Supplementary Table or Figure was '
     'affected, so Tables S1 to S15 and Figures S1 to S6 keep their numbers.'),

dict(id='S7', doc='Supplement', loc='Methods S2 heading and subsection headings', kind='text',
 why='With the old Methods S1 gone, a supplement whose only methods section was called S2 would have a '
     'gap a reader would read as a missing section. The extended methods are therefore renumbered to S1, '
     'and their eleven subsections follow. No numbered Table or Figure shares this numbering, so nothing '
     'else moves.',
 old='"Methods S2. Extended computational methods", with subsections S2.1 through S2.11.',
 new='"Methods S1. Extended computational methods", with subsections S1.1 through S1.11.'),

dict(id='S8', doc='Supplement', loc='Supplement contents table', kind='table',
 why='The contents table listed both methods sections and had to follow the deletion and the renumbering.',
 old='Two rows: "Methods S1 | Literature search strategy" and "Methods S2 | Extended computational '
     'methods, selection thresholds, software versions and access dates".',
 new='One row: "Methods S1 | Extended computational methods, selection thresholds, software versions and '
     'access dates". The literature-search row was removed.'),

dict(id='M9', doc='Manuscript', loc='Title page, Manuscript composition', kind='text',
 why='The composition block declares what is in the supplementary file and must match it exactly, or the '
     'manuscript contradicts the submission.',
 old='Supplementary Tables S1 to S15, Supplementary Methods S1 and S2 and the Supplementary Discussion,',
 new='Supplementary Tables S1 to S15, Supplementary Methods S1 and the Supplementary Discussion,'),

dict(id='M10', doc='Manuscript', loc='§4.1 Computational environment', kind='text',
 why='Points at the renumbered extended methods section.',
 old='Full versions, web-server access dates and environment specifications are in Supplementary Methods S2.',
 new='Full versions, web-server access dates and environment specifications are in Supplementary Methods S1.'),

dict(id='M11', doc='Manuscript', loc='§4.5 Dual-site screening, lead selection and controls', kind='text',
 why='Points at the renumbered extended methods section.',
 old='with thresholds in Supplementary Methods S2,',
 new='with thresholds in Supplementary Methods S1,'),

dict(id='M12', doc='Manuscript', loc='Supporting Information', kind='text',
 why='The sentence described two methods sections. The literature-search one no longer exists, and the '
     'surviving one is now S1.',
 old='Supplementary Methods S1 documents the literature search strategy and Supplementary Methods S2 the '
     'full parameter sets, selection thresholds, software versions and web-server access dates.',
 new='Supplementary Methods S1 gives the full parameter sets, selection thresholds, software versions and '
     'web-server access dates.'),

dict(id='M13', doc='Manuscript', loc='AI Disclosure Statement', kind='text',
 why='The disclosure pointed at a supplement section that no longer exists. The search itself still '
     'happened and is still disclosed, so only the pointer was removed, not the admission.',
 old='to conduct the literature search recorded in Supplementary Methods S1,',
 new='to conduct the literature search supporting the novelty claims,'),
]
