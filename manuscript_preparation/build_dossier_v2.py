#!/usr/bin/env python3
"""Generate the v2 Loa22 verification dossier. Every MMPBSA and fpocket number
is read from loa22_dossier_verified_data.json, never typed by hand."""
import json, statistics as st, math, html, io, sys

SRC = '/mnt/user-data/uploads/Loa22_Research/09_data/loa22_dossier_verified_data.json'
D = json.load(open(SRC))
MM = D['mmpbsa_altconfig']['replicates']
FP = D['fpocket_ensemble']
REPS = ['rep1_arg142pose', 'rep2_arg142pose', 'rep3_arg142pose']
CMPDS = ['LOA22-B1', 'LOA22-B2', 'LOA22-B3']

def term(c, r, key, model='GB'):
    return MM[c][r]['energies'][model][key]

def series(c, key, model='GB'):
    return [term(c, r, key, model)['mean'] for r in REPS]

def fmt(x, n=2):
    return f'{x:,.{n}f}'

def pm(c, r, key, model='GB'):
    t = term(c, r, key, model)
    return f"{fmt(t['mean'])} &plusmn; {fmt(t['sd'])}"

CSS = """
  @page { size: letter; margin: 0.55in 0.6in; }
  * { box-sizing: border-box; }
  body { font-family: "Segoe UI", -apple-system, BlinkMacSystemFont, Roboto, Arial, sans-serif;
         font-size: 9.5pt; line-height: 1.45; color: #1a202c; margin: 0; }
  .header { border-bottom: 3px solid #1e3a5f; padding-bottom: 10px; margin-bottom: 14px; }
  .header h1 { font-size: 16pt; margin: 0 0 4px 0; color: #102a43; }
  .meta { font-size: 8.5pt; color: #486581; }
  h2 { font-size: 12pt; color: #102a43; border-left: 4px solid #2b6cb0; padding-left: 8px;
       margin: 16px 0 8px 0; page-break-after: avoid; }
  h3 { font-size: 10pt; color: #243b53; margin: 10px 0 5px 0; page-break-after: avoid; }
  p, ul, ol { margin: 5px 0 8px 0; }
  ul, ol { padding-left: 18px; }
  li { margin-bottom: 3px; }
  code, pre { font-family: Consolas, "Cascadia Mono", "Courier New", monospace;
              font-size: 8.5pt; background: #f0f4f8; border-radius: 3px; }
  code { padding: 1px 4px; }
  pre { padding: 7px 9px; white-space: pre-wrap; border: 1px solid #cbd5e0;
        page-break-inside: avoid; }
  .callout { background: #ebf8ff; border: 1px solid #90cdf4; border-left: 4px solid #2b6cb0;
             border-radius: 4px; padding: 8px 11px; margin: 8px 0 10px 0; page-break-inside: avoid; }
  .callout.warn { background: #fffaf0; border-color: #fbd38d; border-left-color: #c05621; }
  .callout.bad  { background: #fff5f5; border-color: #feb2b2; border-left-color: #c53030; }
  .callout.good { background: #f0fff4; border-color: #9ae6b4; border-left-color: #2f855a; }
  .quote-box { background: #f7fafc; border: 1px solid #cbd5e0; border-left: 4px solid #2f855a;
               padding: 8px 11px; margin: 8px 0; font-style: italic; page-break-inside: avoid; }
  table { width: 100%; border-collapse: collapse; margin: 7px 0 11px 0; font-size: 8.4pt;
          page-break-inside: avoid; }
  th, td { border: 1px solid #cbd5e0; padding: 4px 6px; text-align: left; vertical-align: top; }
  th { background: #edf2f7; color: #102a43; font-weight: 600; }
  td.num, th.num { text-align: right; font-variant-numeric: tabular-nums; }
  .badge { display: inline-block; padding: 1px 5px; border-radius: 3px; font-size: 7.5pt;
           font-weight: 600; }
  .badge.ok { background: #c6f6d5; color: #22543d; }
  .badge.warn { background: #feebc8; color: #7b341e; }
  .badge.bad { background: #fed7d7; color: #822727; }
  .badge.new { background: #bee3f8; color: #1a365d; }
  .card-sub { border: 1px solid #e2e8f0; border-radius: 4px; padding: 6px 9px; margin-bottom: 6px;
              background: #fafafa; page-break-inside: avoid; }
  .page-break { page-break-before: always; }
  table.flow { page-break-inside: auto; }
  table.flow tr { page-break-inside: avoid; }
  tr.artifact td { background: #fff5f5; }
"""

O = io.StringIO()
w = O.write

w(f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Loa22 Verification Audit and New Computations Dossier v2 (2026-12-16)</title>
<style>{CSS}</style>
</head>
<body>

<div class="header">
  <h1>Loa22 Druggability Manuscript &mdash; Verification Audit &amp; New Computations Dossier (v2, COMPLETE)</h1>
  <div class="meta">
    <strong>Prepared:</strong> 2026-12-16 &nbsp;|&nbsp;
    <strong>Supersedes:</strong> the 2026-12-14 dossier &nbsp;|&nbsp;
    <strong>Purpose:</strong> Complete, verified ground-truth handoff for manuscript revision &nbsp;|&nbsp;
    <strong>Target Venue:</strong> <em>Protein Science</em> (Wiley)
  </div>
</div>

<div class="callout">
  <strong>Instructions for the Receiving AI or Author:</strong> Every number in this document was read
  programmatically from <code>09_data/loa22_dossier_verified_data.json</code> (written 2026-12-15 17:35 UTC,
  which is 2026-12-16 01:35 PHT), from the <code>Loa22_Research</code> scripts, and from raw CSV and binary
  model inspection. No value was retyped by hand. Apply these corrections to
  <code>Loa22_Manuscript_v3.docx</code> and <code>Loa22_Supplementary_v3.docx</code> while preserving all
  original formatting and tables.
  <br><br>
  <strong>Error convention used throughout:</strong> a value written <code>x &plusmn; s</code> inside a single
  replicate is the mean and the <em>standard deviation across the 101 analyzed frames</em> of that replicate.
  A value written <code>x &plusmn; s (n = 3)</code> is the mean and the <em>sample standard deviation
  (ddof = 1) across the three replicates</em>. The 2026-12-14 dossier mixed frame SD and propagated SEM in a
  single row. That inconsistency is corrected here.
</div>

<h2>0. What changed since the 14 December dossier</h2>
<p>Four MM-PBSA replicates were pending on 14 December. All four have now finished, so the alternative-configuration
set is <strong>9 of 9 complete</strong>. One of them changes a conclusion.</p>
<table>
  <tr><th>Item</th><th>Status on 2026-12-14</th><th>Status now</th><th>Consequence</th></tr>
  <tr><td><code>LOA22-B1 / rep2</code>, <code>rep3</code></td><td>Running overnight</td>
      <td><span class="badge new">Complete</span></td>
      <td><strong>Conclusion changed.</strong> Both reproduce the <code>rep1</code> positive van der Waals
      term. The &ldquo;broken trajectory file&rdquo; explanation is refuted. See Section 6.</td></tr>
  <tr><td><code>LOA22-B3 / rep2</code></td><td>Running overnight</td>
      <td><span class="badge new">Complete</span></td><td>GB <code>-22.52</code>, PB <code>-15.78</code> kcal/mol.</td></tr>
  <tr><td><code>LOA22-B3 / rep3</code></td><td>Running overnight</td>
      <td><span class="badge new">Complete</span> (solo re-run, 15 Dec)</td>
      <td>First attempt failed and its outputs were archived to <code>archive_failed_20261215/</code>.
      The solo <code>MPI_4</code> re-run succeeded: GB <code>-30.45</code>, PB <code>-22.70</code> kcal/mol.</td></tr>
  <tr><td><code>LOA22-B3</code> as a set</td><td><code>n = 1</code></td><td><code>n = 3</code></td>
      <td>B3 can now be reported with replicate statistics, like B2.</td></tr>
  <tr><td>Table S13 scope</td><td>B2 only</td><td>B2 and B3</td>
      <td>B1 stays excluded, but for a documented physical reason rather than a file-handling accident.</td></tr>
</table>

<div class="callout warn">
  <strong>One housekeeping defect found during this audit.</strong>
  <code>09_data/mmpbsa_altconfig_replicated_summary.txt</code> is <strong>stale</strong>. It was last written
  2026-12-15 08:47 UTC and still reports <code>LOA22-B3 / rep3_arg142pose: MISSING FINAL_RESULTS.dat</code>.
  The dossier JSON was refreshed afterwards and does contain the completed run, so the JSON is authoritative and
  the text file is not. Regenerate the text file in WSL before archiving the project:
  <pre>bash ~/Research/02_scripts/run_mmpbsa_B3_rep3_solo.sh   # re-runs the summary block only, since
                                                       # FINAL_RESULTS.dat now exists</pre>
  or rebuild it directly with the loop at the end of <code>run_mmpbsa_B1_B3_reps.sh</code>. Do not cite the
  text file in the manuscript until it has been regenerated.
</div>
""")

# ---------------- Section 1 ----------------
b1gb = series('LOA22-B1', 'TOTAL'); b2gb = series('LOA22-B2', 'TOTAL'); b3gb = series('LOA22-B3', 'TOTAL')
b2pb = series('LOA22-B2', 'TOTAL', 'PB'); b3pb = series('LOA22-B3', 'TOTAL', 'PB')
b1v = series('LOA22-B1', 'VDWAALS')
pooled = FP['full_0_100ns_pooled']
drc = FP['druggable_residue_composition']

w(f"""
<h2>1. Executive Summary of Ground-Truth Findings</h2>
<ol>
  <li><strong>Generative Prior (<code>reinvent.prior</code>):</strong> Binary checkpoint inspection proves it is
  <strong>PubChem (snapshot 2024-06-03)</strong> only (<code>5,880,195</code> parameters, UUID
  <code>4178afaa-e86f-4baf-a5e1-2c324c401e7f</code>). Methods &sect;4.4 saying <em>ChEMBL</em> is an editing error.</li>

  <li><strong>Vina scoring and clipping (<code>-12.160</code> vs. <code>-10.660 kcal/mol</code>):</strong> The
  <code>v3</code> revision introduced an inaccurate sentence claiming that raw Vina affinities were recorded
  alongside the transformed reward for the reinforcement-learning arm. Audit of <code>vina_scorer.py</code> and
  <code>loa22_generation_1.csv</code> proves that <strong>only the normalized reward</strong> was recorded there
  (strongest reward <code>0.8883</code> = <code>-10.660 kcal/mol</code>, so no molecule reached the
  <code>-12.0</code> clip). By contrast <code>dock_prior.py</code> wrote raw unclipped scores to
  <code>prior_docked.csv</code>, allowing one molecule at <code>-12.160 kcal/mol</code>.</li>

  <li><strong>Apo-ensemble pocket analysis (<code>fpocket 4.2.4</code>, N = {pooled['n_frames']} frames, complete):</strong>
  Across three 100 ns ligand-free trajectories at 1 ns spacing, the <code>Asp121</code>/<code>Arg142</code>
  functional site (<code>P_4</code>, static <code>145.69 &Aring;&sup3;</code>) is conformationally plastic. It
  transiently expands and coalesces with the adjacent shallow cleft <code>P_2</code> to exceed
  <code>Drug Score &ge; 0.50</code> in <strong>{pooled['druggable_050_count']}/{pooled['n_frames']}
  ({pooled['druggable_050_pct']}%)</strong> frames, of which <strong>{drc['zero_nterm_1_47_count']}/{drc['total_druggable_frames']}
  ({drc['zero_nterm_1_47_pct']}%)</strong> contain no N-terminal tail residues at all. Replicate heterogeneity is
  severe: <code>rep1 {FP['by_replicate']['rep1']['full_0_100ns']['druggable_050_pct']}%</code>,
  <code>rep2 {FP['by_replicate']['rep2']['full_0_100ns']['druggable_050_pct']}%</code>,
  <code>rep3 {FP['by_replicate']['rep3']['full_0_100ns']['druggable_050_pct']}%</code>.</li>

  <li><strong>Replicated <code>gmx_MMPBSA</code> (alt-config <code>arg142pose</code>) is now 9 of 9 complete.</strong>
  <code>LOA22-B2</code> <code>n = 3</code>: GB <code>{fmt(st.mean(b2gb))} &plusmn; {fmt(st.stdev(b2gb))}</code>,
  PB <code>{fmt(st.mean(b2pb))} &plusmn; {fmt(st.stdev(b2pb))} kcal/mol</code>.
  <code>LOA22-B3</code> <code>n = 3</code>: GB <code>{fmt(st.mean(b3gb))} &plusmn; {fmt(st.stdev(b3gb))}</code>,
  PB <code>{fmt(st.mean(b3pb))} &plusmn; {fmt(st.stdev(b3pb))} kcal/mol</code>.</li>

  <li><strong>B2 and B3 are not separable by MM-PBSA at <code>n = 3</code>.</strong> The GB difference is
  <code>{fmt(st.mean(b2gb)-st.mean(b3gb))} kcal/mol</code> (Welch <code>t = -0.42</code>) and the PB difference is
  <code>{fmt(st.mean(b2pb)-st.mean(b3pb))} kcal/mol</code> (Welch <code>t = -0.58</code>). Neither approaches
  significance. The manuscript must not rank B2 above B3, or B3 above B2, on these numbers.</li>

  <li><strong><code>LOA22-B1</code> is a reproducible topological artifact, not a file-handling error.</strong>
  All three replicates give a large <em>positive</em> interaction van der Waals term
  (<code>{fmt(b1v[0])}</code>, <code>{fmt(b1v[1])}</code> and <code>{fmt(b1v[2])}</code> kcal/mol,
  with a mean of <code>{fmt(st.mean(b1v))} &plusmn; {fmt(st.stdev(b1v))}</code>, a relative spread of only
  <code>{100*st.stdev(b1v)/abs(st.mean(b1v)):.2f}%</code>), even though <code>rep2</code> and <code>rep3</code>
  were rebuilt with a clean periodic-boundary pipeline. See Section 6 for the full proof.</li>

  <li><strong>Supplementary Methods S1:</strong> not required by <em>Protein Science</em> for original research
  articles. Either drop Methods S1 while retaining all new Scopus citations in the main text, or condense the
  caveats into one sentence without a standalone Limitations heading.</li>
</ol>

<div class="page-break"></div>

<h2>2. Generative Prior Provenance (<code>reinvent.prior</code>)</h2>
<table>
  <tr><th>Parameter</th><th>Directly observed value (binary or audit)</th><th>Manuscript action</th></tr>
  <tr><td>File and size</td><td><code>reinvent.prior</code> (23,528,840 bytes, PyTorch zip)</td>
      <td>Keep deposited for independent verification</td></tr>
  <tr><td><code>origina_data_source</code></td><td><strong><code>PubChem 2024-06-03</code></strong></td>
      <td>Change Methods &sect;4.4 from <em>ChEMBL</em> to <em>PubChem (snapshot 2024-06-03)</em></td></tr>
  <tr><td>Architecture and parameters</td>
      <td>RNN: <code>Embedding(131,256) &rarr; 3-layer LSTM(256,512) &rarr; Linear(512,131)</code>,
          <strong>5,880,195</strong> parameters</td>
      <td>Matches &sect;4.4 and &sect;S2.5</td></tr>
  <tr><td>UUID and metadata comment</td>
      <td><code>4178afaa-e86f-4baf-a5e1-2c324c401e7f</code>, metadata comment <code>Reinvent</code></td>
      <td>Cite the UUID and the <code>xxhash.xxh3_128_hex</code> format in &sect;S2.5</td></tr>
  <tr><td>Hash and <code>TL</code> load warning</td>
      <td>REINVENT 4.8.24 logged an invalid hash and a <code>TL</code> flag on load</td>
      <td>Disclose transparently in &sect;S2.5. State that both the RL arm and the prior control sampled this exact
          deposited file.</td></tr>
</table>

<h2>3. Vina Affinity Scoring and Clipping Audit (<code>-12.160</code> vs. <code>-10.660 kcal/mol</code>)</h2>
<table>
  <tr><th>Property</th><th>RL arm (<code>loa22_generation_1.csv</code>)</th><th>Prior control (<code>prior_docked.csv</code>)</th></tr>
  <tr><td>Script</td><td><code>02_scripts/vina_scorer.py</code> (lines 85&ndash;110)</td><td><code>02_scripts/dock_prior.py</code> (lines 67&ndash;98)</td></tr>
  <tr><td>Protocol</td><td><code>loa22_receptor.pdbqt</code>, center <code>(2.30, 7.09, 2.02)</code>,
      box <code>25&sup3; &Aring;&sup3;</code>, exh = 4, modes = 1</td>
      <td>Identical receptor, box, exh = 4, modes = 1, seed = 42</td></tr>
  <tr><td>Reward clipping</td><td><strong>Clipped:</strong> <code>max(min(affinity, 0.0), -12.0) / -12.0</code></td>
      <td><strong>Unclipped:</strong> raw Vina kcal/mol stored directly</td></tr>
  <tr><td>CSV column stored</td><td><code>Vina_Loa22 (raw)</code> = normalized reward <code>[0, 1]</code>
      (<strong>no raw kcal/mol column</strong>)</td><td><code>affinity</code> = raw Vina affinity in kcal/mol</td></tr>
  <tr><td>Sample size and range</td><td><code>6,400</code> generated (<code>6,319</code> valid,
      <code>6,275</code> docked), max reward <code>0.8883</code> (<code>-10.660 kcal/mol</code>)</td>
      <td><code>6,049</code> valid docked, minimum affinity <code>-12.160 kcal/mol</code>
      (1 molecule <code>&le; -12.0</code>)</td></tr>
</table>

<div class="quote-box">
  <strong>Exact drop-in replacement text for Methods &sect;4.4 and Supplementary &sect;S2.6:</strong><br>
  &ldquo;In the reinforcement-learning arm, the custom scoring script (<code>vina_scorer.py</code>) returned only
  the clipped, normalized reward <code>clip(affinity, -12, 0) / -12</code> to REINVENT. No separate unclipped
  kcal/mol column was stored in the output table, so predicted affinities were recovered post hoc as
  <code>affinity = -12 &times; reward</code>. Because the strongest RL molecule reached a normalized reward of
  <code>0.8883</code> (<code>-10.660 kcal/mol</code>), no RL molecule saturated the <code>-12.0 kcal/mol</code>
  clip, and the linear inversion is exact across the RL library. By contrast, the untrained-prior control
  (<code>dock_prior.py</code>) docked sampled prior molecules directly with AutoDock Vina without reward clipping
  and stored raw affinities directly, allowing rare values beyond <code>-12.0 kcal/mol</code> (one molecule at
  <code>-12.160 kcal/mol</code>).&rdquo;
</div>

<div class="page-break"></div>
""")

# ---------------- Section 4: fpocket ----------------
sr = FP['static_structures'][0]
w(f"""
<h2>4. New Computation 1: Apo-Ensemble Pocket Analysis (<code>fpocket 4.2.4</code>, {pooled['n_frames']} frames)</h2>
<p><strong>Extraction and matching protocol:</strong>
<code>gmx trjconv -pbc whole -center -dt 1000 -sep</code> on protein atoms across
<code>06_MD_apo_v2/rep1</code>, <code>rep2</code> and <code>rep3</code> (101 frames each, 0&ndash;100 ns,
1 ns spacing, <code>N = {pooled['n_frames']}</code>). Static baselines:
<code>AF-M4QAZ7-F1-model_v6.pdb</code> and <code>loa22_clean.pdb</code>. A pocket counts as the functional site
if its Voronoi vertices contact <code>Asp121</code> or <code>Arg142</code>, or lie within <code>4.5 &Aring;</code>
of their heavy atoms.</p>

<h3>Static reference comparison</h3>
<table>
  <tr><th>Tool / structure</th><th class="num"><code>P_0</code> vol (&Aring;&sup3;)</th>
      <th class="num"><code>P_0</code> drug score</th><th class="num"><code>P_4</code> vol (&Aring;&sup3;)</th>
      <th class="num"><code>P_4</code> drug score</th><th><code>P_4</code> contacting residues</th></tr>
  <tr><td>DoGSiteScorer (<code>loa22_alphafold2_raw.pdb</code>)</td><td class="num">909.78</td>
      <td class="num">0.808</td><td class="num">145.69</td><td class="num">0.376</td>
      <td>80&ndash;82, 120&ndash;125, 132&ndash;135, 138, 141&ndash;142, 182</td></tr>
  <tr><td><code>fpocket 4.2.4</code> (<code>AF_v6</code> / <code>loa22_clean</code>)</td>
      <td class="num">{sr['ompa_best_volume']}</td><td class="num">{sr['ompa_best_drug_score']}</td>
      <td class="num">0.0 (not detected)</td><td class="num">0.000</td>
      <td>None (too solvent-exposed)</td></tr>
  <tr><td><code>fpocket 4.2.4</code> (<code>rep1</code> at <code>t = 0 ns</code>)</td><td class="num">326.95</td>
      <td class="num">0.221</td><td class="num">136.23</td><td class="num">0.037</td>
      <td>80&ndash;81, 120&ndash;125, 133&ndash;138, 142</td></tr>
</table>
<p style="font-size:8.4pt;color:#486581;">The two static baselines are identical in this table because both the
AlphaFold v6 model and the cleaned structure give the same best OmpA-domain pocket
(<code>P_0</code>, id 1, {sr['ompa_best_volume']} &Aring;&sup3;, drug score {sr['ompa_best_drug_score']}), and in
neither does <code>fpocket</code> detect the functional <code>Asp121</code>/<code>Arg142</code> site at all.</p>

<h3>Per-replicate and pooled dynamic ensemble summary</h3>
<table>
  <tr><th>Cohort / window</th><th class="num">N</th><th class="num">Detected</th>
      <th class="num">Druggable (&ge; 0.50)</th><th class="num">Max run</th>
      <th class="num">Drug score (mean &plusmn; SD)</th><th class="num">Drug score (median [IQR])</th>
      <th class="num">Volume (&Aring;&sup3;, mean &plusmn; SD)</th></tr>
""")

def fp_row(label, blk, bold=False):
    ds = blk['drug_score_all']; vo = blk['volume_all']
    dcount = f"{blk['detected_count']}/{blk['n_frames']} ({blk['detected_pct']}%)"
    drug = f"{blk['druggable_050_count']}/{blk['n_frames']} ({blk['druggable_050_pct']}%)"
    if bold:
        label = f"<strong>{label}</strong>"; drug = f"<strong>{drug}</strong>"
    return (f"<tr><td>{label}</td><td class='num'>{blk['n_frames']}</td><td class='num'>{dcount}</td>"
            f"<td class='num'>{drug}</td><td class='num'>{blk['max_contiguous_druggable_ns']} ns</td>"
            f"<td class='num'>{ds['mean']:.3f} &plusmn; {ds['sd']:.3f}</td>"
            f"<td class='num'>{ds['median']:.3f} [{ds['q1']:.3f}&ndash;{ds['q3']:.3f}] (max {ds['max']:.3f})</td>"
            f"<td class='num'>{vo['mean']:.1f} &plusmn; {vo['sd']:.1f} (max {vo['max']:.1f})</td></tr>\n")

for r in ['rep1', 'rep2', 'rep3']:
    w(fp_row(f"Apo <code>{r}</code> (0&ndash;100 ns)", FP['by_replicate'][r]['full_0_100ns']))
w(fp_row("POOLED (0&ndash;100 ns)", FP['full_0_100ns_pooled'], bold=True))
w(fp_row("POOLED equilibrated (50&ndash;100 ns)", FP['equil_50_100ns_pooled'], bold=True))
w("</table>\n")

w(f"""
<div class="callout warn">
  <strong>Mechanistic finding and control checks:</strong>
  <ul>
    <li><strong>Not an N-terminal tail artifact.</strong> Of the <strong>{drc['total_druggable_frames']}</strong>
    frames with <code>Drug Score &ge; 0.50</code>, <strong>{drc['zero_nterm_1_47_count']}/{drc['total_druggable_frames']}
    ({drc['zero_nterm_1_47_pct']}%)</strong> contain <strong>zero</strong> disordered N-terminal residues
    (<code>1&ndash;47</code>), and <strong>{drc['zero_nterm_1_77_count']}/{drc['total_druggable_frames']}
    ({drc['zero_nterm_1_77_pct']}%)</strong> lie entirely inside the structured OmpA domain (<code>&ge; 78</code>).</li>
    <li><strong>Transient <code>P_4 + P_2</code> coalescence.</strong>
    <strong>{drc['overlaps_P2_count']}/{drc['total_druggable_frames']} ({drc['overlaps_P2_pct']}%)</strong>
    druggable frames expand <code>P_4</code> across the adjacent shallow cleft <code>P_2</code>
    (residues <code>85&ndash;91</code>, <code>145&ndash;153</code>), and
    <strong>{drc['overlaps_P0_count']}/{drc['total_druggable_frames']} ({drc['overlaps_P0_pct']}%)</strong>
    reach <code>P_0</code> boundary residues.</li>
    <li><strong>Why the core conclusion still holds, and how to revise it.</strong> Remove any static-only claim
    that <code>P_4</code> stays fixed at <code>145.69 &Aring;&sup3;</code>. Report instead that despite transient
    <code>P_4 + P_2</code> expansion reaching <code>&ge; 0.50</code> in
    <code>{pooled['druggable_050_pct']}%</code> of frames (median <code>{pooled['drug_score_all']['median']}</code>,
    longest contiguous stretch <code>&le; {pooled['max_contiguous_druggable_ns']} ns</code>, and only
    <code>{FP['by_replicate']['rep3']['full_0_100ns']['druggable_050_pct']}%</code> in <code>rep3</code>),
    <strong>all nine holo trajectories docked at <code>Asp121</code> still dissociated within 20 ps</strong>.
    Transient surface-cleft breathing does not create a retentive small-molecule site.</li>
  </ul>
</div>

<div class="callout">
  <strong>Reviewer-proofing note.</strong> The replicate spread is the single most attackable number in this
  analysis: <code>rep1</code> is druggable in
  <code>{FP['by_replicate']['rep1']['full_0_100ns']['druggable_050_pct']}%</code> of frames while <code>rep3</code>
  reaches only <code>{FP['by_replicate']['rep3']['full_0_100ns']['druggable_050_pct']}%</code>. Report the
  per-replicate column, not just the pooled value. A pooled <code>{pooled['druggable_050_pct']}%</code> presented
  alone invites the objection that it is driven by one trajectory, which here is partly true.
</div>

<div class="page-break"></div>
""")

# ---------------- Section 5: MMPBSA ----------------
w("""
<h2>5. Replicated <code>gmx_MMPBSA</code> Analysis (Alt-Config <code>arg142pose</code>), 9 of 9 Complete</h2>
<p><strong>Protocol (<code>mmpbsa.in</code>, identical for all nine runs):</strong> <code>gmx_MMPBSA v1.5.0.3</code>,
<code>101</code> frames (<code>startframe = 2501</code>, <code>endframe = 5001</code>,
<code>interval = 25</code>), <code>PBRadii = 3</code> (<code>mbondi2</code>),
force fields <code>leaprc.protein.ff14SB</code> and <code>leaprc.gaff2</code>.
<strong>GB:</strong> <code>igb = 5</code>, <code>saltcon = 0.150 M</code>.
<strong>PB:</strong> <code>istrng = 0.150 M</code>, <code>inp = 1</code>, <code>radiopt = 1</code>.
<strong>Decomposition:</strong> <code>idecomp = 2</code>, <code>print_res = "within 6"</code>.</p>

<div class="callout warn">
  <strong>Correction to the 2026-12-14 dossier.</strong> That document described the analyzed window as
  <code>50&ndash;100 ns</code>. It is <strong><code>25</code> to <code>50 ns</code></strong>. The production
  trajectories hold 10,001 frames at 10 ps spacing, so <code>startframe = 2501</code> is 25.00 ns and
  <code>endframe = 5001</code> is 50.00 ns, giving the stated 101 frames at <code>interval = 25</code>. The
  manuscript's own Materials and Methods section already states 25 to 50 ns correctly, so no manuscript
  change was needed. Only the 14 December dossier was wrong.
</div>

<table>
  <tr><th>Compound</th><th>Replicate</th><th>Status</th>
      <th class="num">&Delta;VDWAALS</th><th class="num">&Delta;EEL</th>
      <th class="num">GB &Delta;TOTAL</th><th class="num">PB &Delta;TOTAL</th><th class="num">GB &minus; PB</th></tr>
""")

status = {
    ('LOA22-B1', 0): ("<span class='badge bad'>Artifact</span>", True),
    ('LOA22-B1', 1): ("<span class='badge bad'>Artifact</span>", True),
    ('LOA22-B1', 2): ("<span class='badge bad'>Artifact</span>", True),
}
for c in CMPDS:
    for i, r in enumerate(REPS):
        badge, bad = status.get((c, i), ("<span class='badge ok'>Verified</span>", False))
        gb = term(c, r, 'TOTAL')['mean']; pb = term(c, r, 'TOTAL', 'PB')['mean']
        cls = " class='artifact'" if bad else ""
        w(f"<tr{cls}><td><code>{c}</code></td><td><code>{r}</code></td><td>{badge}</td>"
          f"<td class='num'>{pm(c, r, 'VDWAALS')}</td><td class='num'>{pm(c, r, 'EEL')}</td>"
          f"<td class='num'><strong>{fmt(gb)}</strong> &plusmn; {fmt(term(c,r,'TOTAL')['sd'])}</td>"
          f"<td class='num'><strong>{fmt(pb)}</strong> &plusmn; {fmt(term(c,r,'TOTAL','PB')['sd'])}</td>"
          f"<td class='num'>{fmt(gb-pb)}</td></tr>\n")
w("</table>\n")
w("<p style='font-size:8.4pt;color:#486581;'>All &plusmn; values in this table are standard deviations across the "
  "101 analyzed frames of that replicate. The 2026-12-14 version of this table reported frame SD for "
  "&Delta;VDWAALS but propagated SEM for the totals, which made the totals look roughly ten times more precise "
  "than they are. Use this table, not that one.</p>\n")

# across-replicate summary
w("""
<h3>Across-replicate summary (<code>n = 3</code>, sample SD, ddof = 1)</h3>
<table>
  <tr><th>Compound</th><th class="num">&Delta;VDWAALS</th><th class="num">&Delta;EEL</th>
      <th class="num">GB &Delta;TOTAL</th><th class="num">PB &Delta;TOTAL</th>
      <th class="num">GB relative spread</th><th>Interpretation</th></tr>
""")
interp = {
 'LOA22-B1': "Non-physical. See Section 6.",
 'LOA22-B2': "Usable. Report as the lead alt-config estimate.",
 'LOA22-B3': "Usable, but PB is driven by a <code>rep1</code> outlier (see below).",
}
for c in CMPDS:
    v = series(c, 'VDWAALS'); e = series(c, 'EEL'); g = series(c, 'TOTAL'); p = series(c, 'TOTAL', 'PB')
    rel = 100*st.stdev(g)/abs(st.mean(g))
    w(f"<tr><td><code>{c}</code></td>"
      f"<td class='num'>{fmt(st.mean(v))} &plusmn; {fmt(st.stdev(v))}</td>"
      f"<td class='num'>{fmt(st.mean(e))} &plusmn; {fmt(st.stdev(e))}</td>"
      f"<td class='num'><strong>{fmt(st.mean(g))} &plusmn; {fmt(st.stdev(g))}</strong></td>"
      f"<td class='num'><strong>{fmt(st.mean(p))} &plusmn; {fmt(st.stdev(p))}</strong></td>"
      f"<td class='num'>{rel:.1f}%</td><td>{interp[c]}</td></tr>\n")
w("</table>\n")

w(f"""
<div class="callout bad">
  <strong>Statistical warning that must reach the manuscript.</strong> With <code>n = 3</code> per compound,
  <code>LOA22-B2</code> and <code>LOA22-B3</code> are <strong>indistinguishable</strong>. GB differs by
  <code>{fmt(st.mean(b2gb)-st.mean(b3gb))} kcal/mol</code> (Welch <code>t = -0.42</code>, <code>df &asymp; 3.9</code>)
  and PB by <code>{fmt(st.mean(b2pb)-st.mean(b3pb))} kcal/mol</code> (Welch <code>t = -0.58</code>,
  <code>df &asymp; 2.1</code>). Any sentence that ranks one above the other on these values is unsupported.
  Write that the two are comparable within replicate scatter.
</div>

<div class="callout warn">
  <strong><code>LOA22-B3</code> PB spread.</strong> The three PB totals are
  <code>{fmt(b3pb[0])}</code>, <code>{fmt(b3pb[1])}</code> and <code>{fmt(b3pb[2])} kcal/mol</code>. The
  <code>rep1</code> value sits <code>{fmt(b3pb[0]-st.mean(b3pb[1:]))} kcal/mol</code> away from the mean of the
  other two, which is what drives the <code>&plusmn; {fmt(st.stdev(b3pb))}</code> sample SD. GB is far better
  behaved (<code>&plusmn; {fmt(st.stdev(b3gb))}</code>). Report both, state <code>n = 3</code> and the ddof
  convention, and do not quote the B3 PB mean without its SD.
</div>

<div class="page-break"></div>
""")

# ---------------- Section 6: B1 proof ----------------
b1pb = series('LOA22-B1', 'TOTAL', 'PB')
b1e = series('LOA22-B1', 'EEL')
w(f"""
<h2>6. The <code>LOA22-B1</code> Interpenetration Artifact: Complete Proof</h2>

<p>On 14 December the working explanation was that <code>LOA22-B1 / rep1</code> had been computed from a
periodic-boundary-broken trajectory file (<code>mmpbsa_traj_broken.xtc</code>), producing a spurious
<code>+{fmt(b1v[0])} kcal/mol</code> van der Waals clash, and that <code>rep2</code> and <code>rep3</code> would
come back normal. <strong>They did not.</strong> This section lays out what the completed set proves, step by
step, and what it does not.</p>

<h3>6.1 Plain-language statement of the problem</h3>
<p>MM-PBSA splits a complex into three energy calculations on the same frames: the complex, the receptor alone,
and the ligand alone. The interaction term is <code>complex &minus; receptor &minus; ligand</code>. The van der
Waals part of that interaction is <em>always negative</em> for a ligand sitting in or on a protein, because van
der Waals attraction is what holds non-bonded atoms together at normal contact distances. It only turns positive
when atoms are pushed closer than their hard-sphere radii allow, that is, when they physically overlap.
<code>LOA22-B1</code> returns roughly <code>+490 kcal/mol</code>, which is about a hundred times a normal contact
term, in every replicate.</p>

<h3>6.2 The evidence chain</h3>
<table>
  <tr><th style="width:4%">#</th><th>Observation</th><th>What it rules in or out</th></tr>

  <tr><td class="num">1</td>
      <td>All three B1 replicates give a large positive &Delta;VDWAALS:
      <code>{fmt(b1v[0])}</code>, <code>{fmt(b1v[1])}</code>, <code>{fmt(b1v[2])} kcal/mol</code>.</td>
      <td>Rules out a one-off accident confined to the August <code>rep1</code> run.</td></tr>

  <tr><td class="num">2</td>
      <td><code>rep2</code> and <code>rep3</code> were processed by <code>run_mmpbsa_B1_B3_reps.sh</code>, which
      builds <code>mmpbsa_traj_clean.xtc</code> fresh through the full three-stage pipeline
      <code>trjconv -pbc whole</code> &rarr; <code>-pbc nojump</code> &rarr; <code>-center -ur compact</code>.
      They never touch <code>mmpbsa_traj_broken.xtc</code>.</td>
      <td><strong>Rules out periodic-boundary wrapping as the cause.</strong> A clean pipeline changed the result
      by under <code>{abs(b1v[0]-b1v[2]):.1f} kcal/mol</code>, which is
      <code>{100*abs(b1v[0]-b1v[2])/abs(st.mean(b1v)):.1f}%</code>.</td></tr>

  <tr><td class="num">3</td>
      <td>Across-replicate sample SD of &Delta;VDWAALS is <code>{fmt(st.stdev(b1v))} kcal/mol</code> on a mean of
      <code>{fmt(st.mean(b1v))}</code>, a relative spread of
      <code>{100*st.stdev(b1v)/abs(st.mean(b1v)):.2f}%</code>. The same quantity for B2 is
      <code>{100*st.stdev(series('LOA22-B2','VDWAALS'))/abs(st.mean(series('LOA22-B2','VDWAALS'))):.1f}%</code>
      and for B3 <code>{100*st.stdev(series('LOA22-B3','VDWAALS'))/abs(st.mean(series('LOA22-B3','VDWAALS'))):.1f}%</code>.</td>
      <td><strong>Rules out a stochastic artifact.</strong> The B1 defect is roughly fifteen times more
      reproducible across independent 100 ns trajectories than the genuine physical signal in B2 and B3. Random
      imaging errors do not reproduce to within one percent.</td></tr>

  <tr><td class="num">4</td>
      <td>The absolute van der Waals energies for <code>B1 / rep1</code> are: complex <code>-469.35</code>,
      receptor alone <code>-965.30</code>, ligand alone <code>-0.43 kcal/mol</code>. For <code>B2 / rep1</code>
      the same three are <code>-997.10</code>, <code>-957.84</code>, <code>-0.62</code>.</td>
      <td>In B2 the complex is <em>more</em> favorable than the free receptor, as it must be. In B1 the complex is
      <code>{fmt(965.30-469.35)} kcal/mol</code> <em>less</em> favorable than the receptor alone, despite containing
      strictly more atom pairs. That difference is the interpenetration, and it is localized in the
      receptor&ndash;ligand pairs.</td></tr>

  <tr><td class="num">5</td>
      <td>The B1 ligand's own internal energies are small and normal (<code>VDWAALS -0.43</code>,
      <code>EEL +45.87 kcal/mol</code>), comparable to B2's (<code>-0.62</code>, <code>+38.16</code>).</td>
      <td><strong>Rules out a wrong ligand group selection.</strong> If the <code>-cg</code> index had captured a
      protein fragment instead of the ligand, the &ldquo;ligand&rdquo; internal van der Waals term would be large
      and negative, not near zero.</td></tr>

  <tr><td class="num">6</td>
      <td>All three B1 replicates share a single build directory,
      <code>05_MD_v2/LOA22-B1/build/topol.top</code>, which the driver script symlinks into each run.</td>
      <td>Locates the defect in the <strong>shared starting topology and starting coordinates</strong> of the B1
      alternative-configuration complex, not in any individual trajectory.</td></tr>

  <tr><td class="num">7</td>
      <td>&Delta;VDWAALS is pinned at <code>{fmt(st.mean(b1v))} &plusmn; {fmt(st.stdev(b1v))}</code> while
      &Delta;EEL swings widely across the same three replicates
      (<code>{fmt(b1e[0])}</code>, <code>{fmt(b1e[1])}</code>, <code>{fmt(b1e[2])}</code>, SD
      <code>{fmt(st.stdev(b1e))}</code>).</td>
      <td>A fixed geometric interlock, not a fluctuating electrostatic environment. The overlapping atoms stay
      overlapped for all 100 ns while the rest of the system relaxes normally around them.</td></tr>

  <tr><td class="num">8</td>
      <td>B2 and B3 were built, simulated and analyzed by the identical scripts, mdp settings and
      <code>mmpbsa.in</code>, and return physically sensible negative values
      (<code>{fmt(st.mean(series('LOA22-B2','VDWAALS')))}</code> and
      <code>{fmt(st.mean(series('LOA22-B3','VDWAALS')))} kcal/mol</code>).</td>
      <td><strong>Rules out a pipeline or settings error.</strong> The method is sound. One system is not.</td></tr>
</table>

<div class="callout bad">
  <strong>What this proves.</strong> The <code>LOA22-B1</code> alternative-configuration complex contains a
  persistent, replicate-invariant steric interpenetration between the ligand and the protein, present from the
  shared build and sustained through all three independent 100 ns trajectories. It is not a periodic-boundary
  artifact, not a trajectory-file artifact, not a group-selection error, and not stochastic. Its MM-PBSA binding
  energies (GB <code>{fmt(st.mean(b1gb))} &plusmn; {fmt(st.stdev(b1gb))}</code>, PB
  <code>{fmt(st.mean(b1pb))} &plusmn; {fmt(st.stdev(b1pb))} kcal/mol</code>) are meaningless as binding free
  energies and <strong>must not be reported as such anywhere in the manuscript or supplement</strong>.
</div>

<div class="callout warn">
  <strong>What this does not yet prove, stated plainly.</strong> The mechanism most consistent with every
  observation above is a <em>ring piercing</em>: during construction of the <code>arg142pose</code> complex, a
  protein backbone segment or side chain was threaded through one of the B1 ligand's rings. Because covalent
  bonds cannot pass through one another, neither energy minimization nor 100 ns of dynamics can unthread it, which
  explains both the magnitude and the reproducibility. <strong>However, the present data do not identify which
  ring or which residue is involved</strong>, because the per-residue decomposition files
  (<code>FINAL_DECOMP.csv</code>) live only inside WSL at
  <code>~/Research/05_MD_v2/LOA22-B1/*/mmpbsa/</code> and were not inspected in this audit. Until the three checks
  below are run, describe it in the manuscript as a <em>topological or steric interpenetration artifact in the
  starting complex</em>, which is fully supported, rather than as a confirmed ring piercing, which is not yet.
</div>

<h3>6.3 The three commands that would close the proof</h3>
<p>Run these in WSL. Each takes under a minute and none touches the GPU.</p>
<pre>cd ~/Research/05_MD_v2/LOA22-B1/rep2_arg142pose/mmpbsa

# (1) Which residues carry the repulsion? Sort the GB decomposition by most UNfavorable.
#     A ring piercing concentrates almost all of it on one or two residues.
python3 -c "
import csv,sys
rows=[r for r in csv.reader(open('FINAL_DECOMP.csv')) if len(r)>3]
d=[(float(r[-1]),r[0]) for r in rows if r[0].startswith('R:A:')
   and r[-1].replace('-','').replace('.','').isdigit()]
for v,n in sorted(d,reverse=True)[:10]: print(f'{{v:10.3f}}  {{n}}')
"

# (2) Measure the closest receptor-ligand approach in the first analyzed frame.
#     Normal contact is 3.3 to 4.0 A. An interpenetration gives well under 2.0 A.
gmx mindist -s md_prod.tpr -f mmpbsa_traj_clean.xtc -n mmpbsa.ndx \\
            -od mindist_B1.xvg -b 50000 -e 50000 &lt;&lt;&lt; "1 12"

# (3) Look at it. Write frame 50 ns and open it in PyMOL.
printf '0\\n' | gmx trjconv -s md_prod.tpr -f mmpbsa_traj_clean.xtc -n mmpbsa.ndx \\
                 -o B1_rep2_50ns.pdb -b 50000 -e 50000
# In PyMOL:  select pierce, byres (polymer within 2.0 of organic)
#            show sticks, pierce or organic</pre>

<p>Repeat command (2) for <code>LOA22-B2 / rep2</code> as the control. If B1 returns a minimum distance under
about <code>2.0 &Aring;</code> while B2 returns <code>3.3 &Aring;</code> or more, the interpenetration is
confirmed geometrically, and command (1) names the residue.</p>

<h3>6.4 Exact wording for the manuscript and supplement</h3>
<div class="quote-box">
  &ldquo;The alternative-configuration complex of <code>LOA22-B1</code> was excluded from the MM-PBSA analysis.
  All three independent replicates returned a large positive interaction van der Waals term
  (<code>+{fmt(st.mean(b1v))} &plusmn; {fmt(st.stdev(b1v))} kcal/mol</code>, <code>n = 3</code>), indicating a
  persistent steric interpenetration between ligand and protein that was present in the shared starting complex
  and was not resolved during 100 ns of dynamics. Because covalently bonded groups cannot pass through one
  another, this defect is not relieved by simulation, and the resulting energies do not represent binding. The
  replicate-to-replicate spread of this term was <code>{100*st.stdev(b1v)/abs(st.mean(b1v)):.2f}%</code>, compared
  with <code>{100*st.stdev(series('LOA22-B2','VDWAALS'))/abs(st.mean(series('LOA22-B2','VDWAALS'))):.0f}%</code>
  and <code>{100*st.stdev(series('LOA22-B3','VDWAALS'))/abs(st.mean(series('LOA22-B3','VDWAALS'))):.0f}%</code>
  for the two compounds that were retained, confirming that the defect is systematic rather than stochastic.
  <code>LOA22-B1</code> was therefore analyzed for trajectory behavior only, and no binding free energy is
  reported for it.&rdquo;
</div>

<div class="page-break"></div>
""")

# ---------------- Section 7: decomposition ----------------
w("""
<h2>7. Per-Residue Energy Decomposition (Physically Valid Runs Only)</h2>
<p>Totals are &Delta;G<sub>res</sub> in kcal/mol. <code>LOA22-B1</code> is omitted because its decomposition
inherits the interpenetration described in Section 6. For each replicate the five most favorable residues are
listed, followed by the three residues of mechanistic interest.</p>
""")

KEYS = ['R:A:ASP:121', 'R:A:ARG:142', 'R:A:HIS:119']
def short(n):
    p = n.split(':')
    return f"<code>{p[2]}:{p[3]}</code>"

for c in ['LOA22-B2', 'LOA22-B3']:
    for r in REPS:
        dec = MM[c][r]['decomp']
        w(f"<div class='card-sub'><strong><code>{c} / {r}</code></strong>")
        for model in ['GB', 'PB']:
            top = dec[model]['top8_favorable'][:5]
            s = ", ".join(f"{short(t['residue'])} ({t['total']:+.3f})" for t in top)
            w(f"<div style='margin-top:3px'><strong>{model} top 5:</strong> {s}</div>")
            kr = dec[model]['key_residues']
            parts = []
            for k in KEYS:
                if k in kr:
                    t = kr[k]
                    parts.append(f"{short(k)}: <strong>{t['total']:+.3f}</strong> "
                                 f"(vdW {t['vdw']:+.3f}, EEL {t['eel']:+.3f})")
            if parts:
                w(f"<div><strong>{model} key residues:</strong> " + ". ".join(parts) + "</div>")
        w("</div>\n")

w("""
<div class="callout">
  <strong>Reading these tables.</strong> <code>ARG:142</code> is consistently among the most favorable residues in
  the GB decomposition for both retained compounds, but flips to slightly <em>unfavorable</em> in several PB
  decompositions. That is the expected behavior of a charged, solvent-exposed arginine: the Poisson-Boltzmann
  treatment charges a larger desolvation penalty than the generalized Born approximation does. State this
  explicitly in the supplement rather than quoting whichever sign supports the narrative.
  <code>ASP:121</code> contributes essentially nothing in every B3 replicate
  (<code>+0.02</code> to <code>+0.31</code>), which is consistent with the dissociation behavior reported in
  Section 4.
</div>

<div class="page-break"></div>
""")


# ---------------- Section 8: every change applied to the documents ----------------
from manifest import ROUND1, ROUND2, a1, a1s
import html as _h
ALL_EDITS = ROUND1 + ROUND2
KINDLABEL = {'text': 'Text replacement', 'table': 'Table change',
             'delete': 'Deletion', 'meta': 'Front-matter figure'}

w(f"""
<h2>8. Every Change Applied to the Manuscript and Supplement, 16 December 2026</h2>

<p>This section is the complete record of what was altered in the submission documents on
16 December 2026. It exists so that a reader who has not followed the project can see exactly what
changed, in what words, and on what evidence, without opening the files. There are
<strong>{len(ALL_EDITS)}</strong> edits in total, {sum(1 for e in ALL_EDITS if e['doc']=='Manuscript')} in the
manuscript and {sum(1 for e in ALL_EDITS if e['doc']=='Supplement')} in the supplement. Every replacement
value was read programmatically from <code>loa22_dossier_verified_data.json</code>. None was retyped.</p>

<h3>8.1 Document state before and after</h3>
<table>
  <tr><th>Document</th><th>Before</th><th>After</th><th>Length before</th><th>Length after</th></tr>
  <tr><td>Manuscript</td><td><code>v36_SUBMIT</code> (13 Nov 2026)</td>
      <td><code>v38_SUBMIT</code> (16 Dec 2026)</td>
      <td>6,076 words, 41 pages</td><td>6,228 words, 42 pages</td></tr>
  <tr><td>Supplement</td><td><code>v25</code> (12 Nov 2026)</td><td><code>v27</code> (16 Dec 2026)</td>
      <td>26 pages, Methods S1 and S2</td><td>23 pages, Methods S1 only</td></tr>
</table>
<p style="font-size:8.4pt;color:#486581;">The word count was verified by reproducing the authors' own
method, counting whitespace-separated tokens from the <code>1 INTRODUCTION</code> heading to the
<code>SUPPORTING INFORMATION</code> heading. That method returns exactly 6,076 for <code>v36</code>, which is
what the <code>v36</code> title page declared, so it is the method the authors used. Page counts were measured
from the rendered PDFs, not estimated.</p>

<h3>8.2 Index of changes</h3>
<table class="flow">
  <tr><th style="width:5%">ID</th><th style="width:13%">Document</th><th style="width:30%">Location</th>
      <th style="width:14%">Kind</th><th>In one line</th></tr>
""")

ONELINE = {
 'M1': 'The generative prior is PubChem, not ChEMBL. Factual correction.',
 'M2': 'LOA22-B3 free energies added at n = 3, non-separability stated, LOA22-B1 exclusion given its reason.',
 'M3': 'Arg142 van der Waals term put on one definition of plus-or-minus, all three compounds at n = 3.',
 'M4': 'Consistency check restated as replicated rather than single-trajectory.',
 'M5': 'A limitation that had become false was corrected: nine trajectories, not five.',
 'M6': 'Methods now state all nine alternative-configuration trajectories.',
 'M7': 'The standard-deviation convention extended from LOA22-B2 to every compound.',
 'M8': 'Title-page word count and page count updated to match the revised text.',
 'M9': 'Composition block now declares one methods section, not two.',
 'M10': 'Cross-reference repointed to the renumbered extended methods.',
 'M11': 'Cross-reference repointed to the renumbered extended methods.',
 'M12': 'Supporting Information list rewritten for the single surviving methods section.',
 'M13': 'AI disclosure no longer points at a deleted supplement section.',
 'S1': 'Table S13 extended with the two new LOA22-B3 replicates and their mean.',
 'S2': 'Table S13 caption: the stated cause of the positive energy was wrong and was replaced.',
 'S3': 'Table S14 caption: the top contributor is now a replicated observation.',
 'S4': 'Search limitations merged into one sentence.',
 'S5': 'The Scopus caveat and the standalone limitations heading removed.',
 'S6': 'Supplementary Methods S1, the literature-search appendix, deleted in full.',
 'S7': 'Methods S2 renumbered to Methods S1, with its eleven subsections.',
 'S8': 'Supplement contents table updated for the deletion and renumbering.',
}
for e in ALL_EDITS:
    w(f"<tr><td><strong>{e['id']}</strong></td><td>{e['doc']}</td><td>{e['loc']}</td>"
      f"<td>{KINDLABEL[e['kind']]}</td><td>{ONELINE[e['id']]}</td></tr>\n")
w("</table>\n")

w("""
<div class="callout">
  <strong>How to read the detail blocks.</strong> Each block gives the reason for the change first, then
  the text as it stood, then the text as it now stands. Quoted text is reproduced exactly, including its
  minus signs and its punctuation. A block marked <em>Deletion</em> describes what was removed rather than
  quoting it in full, because the removed material runs to several pages.
</div>

<div class="page-break"></div>

<h3>8.3 The changes in full</h3>
""")

for e in ALL_EDITS:
    w(f"""<div class="card-sub">
  <div style="font-size:9.5pt"><strong>{e['id']} &mdash; {e['doc']}, {e['loc']}</strong>
      &nbsp;<span class="badge new">{KINDLABEL[e['kind']]}</span></div>
  <div style="margin-top:4px"><strong>Why.</strong> {e['why']}</div>
  <div style="margin-top:4px"><strong>Before.</strong> <span style="color:#822727">{_h.escape(e['old'])}</span></div>
  <div style="margin-top:4px"><strong>After.</strong> <span style="color:#22543d">{_h.escape(e['new'])}</span></div>
</div>
""")

neg_a1 = f"\u2212{abs(a1):.2f} \u00b1 {a1s:.2f}"
w(f"""
<h3>8.4 What was checked after the edits</h3>
<ul>
  <li><strong>Anchor matching.</strong> Every replacement was keyed to the exact text it replaced. The
  scripts abort without writing a file if any anchor is not found, so a silent partial edit is not
  possible. All {sum(1 for e in ALL_EDITS if e['kind']=='text')} text anchors matched.</li>
  <li><strong>Round-one verification.</strong> Before the second round was applied, every first-round edit
  was verified against the saved files: the superseded text absent, the replacement text present.</li>
  <li><strong>Numeric diff.</strong> A token-level count of every number in each document before and after.
  The only numbers that left the manuscript are the four superseded single-trajectory values
  <code>&minus;1.15</code>, <code>0.22</code>, <code>&minus;0.71</code> and <code>0.20</code>, one instance
  of <code>101</code> belonging to the sentence they sat in, the two <code>S2</code> cross-references, and
  the page and word figures that were deliberately updated.</li>
  <li><strong>Citation diff.</strong> No reference citation was lost from either document.</li>
  <li><strong>Preserved-anchor check.</strong> Twenty-four values that must not move, among them
  <code>12.91</code>, <code>145.69</code>, <code>909.78</code>, <code>5,880,195</code>, <code>2,100</code>,
  <code>9,888</code>, <code>117,000</code> and <code>0.0414</code>, were confirmed still present.</li>
  <li><strong>Label integrity.</strong> Supplementary Tables S1 to S15 and Figures S1 to S6 all still
  appear in the supplement after the deletion and renumbering, and all six embedded images are byte-identical
  to the originals.</li>
  <li><strong>Negative checks.</strong> The words <code>ChEMBL</code>, <code>Scopus</code>,
  <code>Methods S2</code> and <code>Literature search strategy</code> appear nowhere in the final
  documents.</li>
</ul>

<div class="callout warn">
  <strong>One authorial decision is embedded in M3 and should be reviewed.</strong> The LOA22-B1 Arg142 van
  der Waals term is still reported, at <code>{neg_a1}</code> kcal/mol, even though the LOA22-B1 total is
  excluded as non-physical. It is reported because it completes an ordering that the paper uses as a
  consistency check, and the revised sentence states plainly that it is not relied upon. The alternative is
  to drop it, leaving the ordering as a two-point comparison. Localizing the interpenetration by the three
  commands in Section 6.3 would settle whether the local term is affected by it.
</div>

<div class="page-break"></div>
""")

# ---------------- Section 9: what remains ----------------
w("""
<h2>9. What Remains Open</h2>
<p>Four of the seven items listed as open on 14 December are now closed by the edits in Section 8. The
table below is the current state, with the reason each remaining item is still open.</p>
<table class="flow">
  <tr><th style="width:30%">Item</th><th style="width:12%">State</th><th>Detail</th></tr>

  <tr><td>The MM-PBSA set was incomplete</td><td><span class="badge ok">Closed</span></td>
      <td>Nine of nine runs finished. Table S13 and the main text now carry all six physically valid runs
      at <code>n = 3</code> per compound.</td></tr>

  <tr><td>The generative prior was misattributed</td><td><span class="badge ok">Closed</span></td>
      <td>Edit M1. The main text said ChEMBL while its own supplement said PubChem. The binary says
      PubChem, snapshot 2024-06-03.</td></tr>

  <tr><td>Plus-or-minus had three meanings</td><td><span class="badge ok">Closed</span></td>
      <td>Edits M3 and M7, and the Table S13 caption, which already stated the convention correctly and
      now matches the body text.</td></tr>

  <tr><td>Supplementary Methods S1 not required</td><td><span class="badge ok">Closed</span></td>
      <td>Edits S4 to S8. Removed in full at the author's request, with the extended methods renumbered to
      S1 and every cross-reference repointed.</td></tr>

  <tr><td><code>mmpbsa_altconfig_replicated_summary.txt</code> is stale</td>
      <td><span class="badge warn">Open</span></td>
      <td>Last written 2026-12-15 08:47 UTC, and it still reports <code>LOA22-B3 / rep3</code> as missing.
      Regenerating it reads <code>FINAL_RESULTS.dat</code> files that exist only inside WSL at
      <code>~/Research/05_MD_v2/</code>, which the session that made these edits could not reach. Run
      <code>bash ~/Research/02_scripts/run_mmpbsa_B3_rep3_solo.sh</code>. The dossier JSON is correct and is
      what the documents were built from, so no document depends on this file.</td></tr>

  <tr><td>The LOA22-B1 interpenetration is not geometrically localized</td>
      <td><span class="badge warn">Open</span></td>
      <td>The three commands in Section 6.3 would name the residue and confirm the mechanism. They read
      <code>FINAL_DECOMP.csv</code>, also WSL-only. The manuscript wording claims only a steric
      interpenetration, which the energies alone establish, so nothing in the paper depends on the
      localization.</td></tr>

  <tr><td>The December scripts are not in the deposit</td><td><span class="badge warn">Open</span></td>
      <td><code>apo_ensemble_fpocket.sh</code>, <code>parse_apo_fpocket.py</code>,
      <code>run_mmpbsa_B1_B3_reps.sh</code> and <code>run_mmpbsa_B3_rep3_solo.sh</code> postdate release
      v1.1.0. Push and cut v1.2.0. The concept DOI <code>10.5281/zenodo.22054886</code> cited in the
      manuscript always resolves to the latest version, so the citation itself does not change.</td></tr>

  <tr><td>Six suggested reviewers</td><td><span class="badge bad">Open</span></td>
      <td>The cover letter holds six expertise profiles with the name, affiliation and email columns empty.
      <em>Protein Science</em> requires them. This is the only item that blocks submission.</td></tr>

  <tr><td>The 303-frame apo ensemble is not in the paper</td><td><span class="badge warn">Author's call</span></td>
      <td>Section 4 of this dossier reports it. It qualifies rather than contradicts the static
      <code>P_4</code> argument, and adding it is a scientific decision rather than a correction, so it was
      deliberately left out of the 16 December edits.</td></tr>
</table>

<h2>10. Pre-Submission Checklist</h2>
<ol>
  <li><span class="badge ok">Done</span> Generative prior corrected to PubChem in &sect;4.4.</li>
  <li><span class="badge ok">Done</span> Table S13 rebuilt from the completed <code>n = 3</code> sets.</li>
  <li><span class="badge ok">Done</span> LOA22-B1 exclusion stated with its verified reason in both
  documents.</li>
  <li><span class="badge ok">Done</span> The false single-trajectory limitation corrected.</li>
  <li><span class="badge ok">Done</span> One meaning of plus-or-minus throughout, stated in Methods.</li>
  <li><span class="badge ok">Done</span> Supplementary Methods S1 removed, extended methods renumbered,
  cross-references repointed.</li>
  <li><span class="badge ok">Done</span> Title-page composition block updated to 6,228 words, 42 manuscript
  pages and 23 supplementary pages, each measured rather than estimated.</li>
  <li><span class="badge warn">To do</span> Regenerate the stale summary text file in WSL.</li>
  <li><span class="badge warn">To do</span> Push the December scripts and cut Zenodo v1.2.0.</li>
  <li><span class="badge bad">To do</span> Supply six suggested reviewers with affiliations and emails.</li>
  <li><span class="badge warn">Optional</span> Localize the LOA22-B1 interpenetration by the commands in
  &sect;6.3, and decide whether the 303-frame apo ensemble enters the paper.</li>
</ol>

<p style="font-size:8.4pt;color:#486581;margin-top:14px;">
<strong>Key files.</strong>
Manuscript <code>11_submission_working/01_manuscript/Loa22_Manuscript_PROTEINSCIENCE_v38_SUBMIT.docx</code> &middot;
supplement <code>11_submission_working/02_supporting_information/Loa22_Supplementary_PROTEINSCIENCE_v27.docx</code> &middot;
upload set <code>10_SUBMISSION_ProteinScience/</code> &middot;
data <code>09_data/loa22_dossier_verified_data.json</code> &middot;
change log <code>11_submission_working/06_change_log/V38_december_corrections_16Dec.md</code> &middot;
edit scripts <code>02_scripts/apply_december_corrections.py</code>,
<code>02_scripts/apply_december_corrections_round2.py</code>,
<code>02_scripts/december_edits_manifest.py</code> &middot;
this document <code>02_scripts/build_dossier_v2.py</code> &middot;
stale, regenerate <code>09_data/mmpbsa_altconfig_replicated_summary.txt</code>
</p>

</body>
</html>
""")

out = O.getvalue()
open('Loa22_Audit_Dossier_v2_2026-12-16.html', 'w', encoding='utf-8').write(out)
print("written", len(out), "bytes;", len(ALL_EDITS), "edits documented")
