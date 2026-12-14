# TCRen — structural evidence for T-cell recognition

[![PyPI](https://img.shields.io/pypi/v/tcren)](https://pypi.org/project/tcren/)
[![Tests](https://github.com/antigenomics/tcren/actions/workflows/tests.yml/badge.svg)](https://github.com/antigenomics/tcren/actions/workflows/tests.yml)
[![Documentation](https://github.com/antigenomics/tcren/actions/workflows/docs.yml/badge.svg)](https://docs.isalgo.dev/tcren/)
![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue)

[Get started](https://docs.isalgo.dev/tcren/getting-started.html) · [Guides](https://docs.isalgo.dev/tcren/) · [Screening](https://docs.isalgo.dev/tcren/screening.html) · [API](https://docs.isalgo.dev/tcren/modules.html) · [Gallery](https://docs.isalgo.dev/tcren/gallery.html)

TCRen 4.11.1 uses Native141226 for the directed TCR–peptide potential
(`tcren2` or `native141226`). Both MHC interfaces retain MJ. Select
`released_tcren2` (alias `native2026`) for the 4.10.0 matrix or
`original_tcren` for the archived Karnaukhov et al. table. The compatibility
name `karnaukhov2022` continues to select the May 2026 classic revision.
Recompute scores together when changing references. Previously fitted
calibrations and the optional EM model retain their original training sets.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/antigenomics/tcren/master/docs/_static/tcren-splash-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/antigenomics/tcren/master/docs/_static/tcren-splash-light.svg">
  <img alt="TCRen contact graphs branch into a statistical-potential route for peptide ranking and measured affinity, response and kinetic associations, and an ipTM–Betti–enrichment route for binder/non-binder and binder/mock ranking. Geometry, visualization and statistics support both routes." src="https://raw.githubusercontent.com/antigenomics/tcren/master/docs/_static/tcren-splash.png" width="100%">
</picture>

TCRen turns TCR–peptide–MHC structures into **contact-based scores, receptor
rankings and interpretable structural readouts**. It brings two approaches into
one Python library and command-line toolkit:

- **Residue statistical potentials** rank candidate epitopes for a fixed TCR and
  support studies of measured binding affinity, response magnitude and kinetics.
  Contact energies, structural alanine references and mechanical readouts retain
  their separate definitions.
- **ipTM + Betti fraction + contact enrichment** rank candidate receptors against
  one pMHC, including binder/non-binder and binder/mock comparisons. The default
  combines generator confidence with global contact organisation and local
  evidence calibrated against frozen mock structures.

Geometry, surface chemistry, contact attribution, molecular visualization and
matched statistics help explain both routes.

## Start with your question

| Question | Route | Worked guide |
|---|---|---|
| Rank epitopes for one receptor | `score` for fixed-template threading; `screen --task epitope` for separately modelled poses | [Epitope ranking](https://docs.isalgo.dev/tcren/ranking.html) |
| Rank a cohort of modelled receptors for one pMHC | `screen --task tcr`: ipTM, Betti fraction and enrichment | [Receptor screening](https://docs.isalgo.dev/tcren/screening.html) |
| Rank paired receptor sequence candidates on a fixed template | `score-receptors`: fixed-contact CDR3 or observed-junction threading | [Candidate receptor scoring](https://docs.isalgo.dev/tcren/prediction.html) |
| How do structural scores relate to affinity or response magnitude? | Join measured endpoints, then `evaluate --kind continuous` | [Matched evaluation](https://docs.isalgo.dev/tcren/evaluation.html) |
| How do contacts and mechanics relate to kinetics? | `md`, `mechanics`, then matched endpoint evaluation | [Dynamics and kinetics](https://docs.isalgo.dev/tcren/md-validation.html) |
| Explore contacts, their contributions and enrichment | `contacts`, `export`, frozen motif readouts and residue-level attribution | [Contact evidence](https://docs.isalgo.dev/tcren/motif-confidence.html) |
| Why does a model receive this score? | `features`, `surface`, `superimpose` and geometry diagnostics | [Inspect a model](https://docs.isalgo.dev/tcren/kit.html) |
| How can I render or compare the evidence? | PyMOL scenes, contact maps, `associate`, `evaluate` | [Visualization gallery](https://docs.isalgo.dev/tcren/gallery.html) |

## Install and rank a receptor cohort

```sh
pip install tcren

tcren screen -s models.tar.gz --task tcr \
  --confidence confidence.tsv -o scores.tsv
```

Native Windows is supported without WSL. Install with `python -m pip install tcren`;
ARDA automatically prepares its Windows MMseqs2 runtime on first annotation.
Source builds require the Microsoft C++ Build Tools. The Windows CI job builds
the source stack and checks annotation and contacts on the bundled 1AO7 fixture.

Bundled source snapshots build the compact two-field MHC protein reference offline. Use
`tcren build-mhc-ref --all-alleles` only for explicit full-vocabulary fine mapping.

Supply separately modelled candidate receptors for **one peptide and MHC
background**. `confidence.tsv` contains unique `complex.id`, `iptm` on [0,1] and
`plddt` on [0,100]; IDs match the structure stems. TCRen reads generator
confidence from metadata or this table. Annotation is batched internally, and
`-t 0` selects the allocated CPU budget by default.

Wheels include five native extensions. [ARDA](https://github.com/antigenomics/arda)
provides TCR annotation and its first-use reference/search setup; the compact MHC
reference is built offline from packaged source snapshots. The [installation tutorial](https://docs.isalgo.dev/tcren/getting-started.html)
covers raw structures, input formats and first-run setup.

For peptides threaded onto one fixed template:

```sh
tcren score -s template.pdb -c peptides.txt --potential tcren2 -o energies.csv
```

For separately modelled peptides, use `screen --task epitope`. Its structural
alanine reference truncates peptide side chains in three dimensions and rebuilds
contacts before combining the energy difference with ipTM. Fixed-template
threading and separately modelled poses are different protocols.

## Read the receptor score

```text
S = (1 - 0.41*q - 0.22*(1-q))*ipTM + 0.41*q*B + 0.22*(1-q)*M
```

| Component | Structural meaning |
|---|---|
| `ipTM` | Generator interface confidence |
| `B` | Recognition graph cycle fraction, β₁/E, over CDR:peptide, peptide:MHC and CDR:MHC contacts |
| `M` | All-six-CDR/peptide local contact-cycle evidence, calibrated against 2,056 whole mock graphs |
| `q` | Inclusive percentile of unlabelled cohort-mean pLDDT against five frozen reference means |

For local enrichment, `r` indexes a tested CDR or peptide residue. Its statistic
is `c_r = m_r - k_r`: physical atom-pair contacts minus distinct partner residues.
`a_r` separately counts distinct contacted atoms. The default includes observed
backbone and side-chain heavy atoms; side-chain-only counting is available for
separate contact diagnostics.
The diagram sketches two contacted side-chain atoms making four contacts to two
peptide residues. The three inspection insets reuse public 1AO7 examples.

The weights are shared across a cohort: `q = F_ref(mean(plddt)/100)`, using
the frozen five-cohort confidence CDF. Individual ipTM, Betti and enrichment
values still vary between models. The weights are nonnegative and sum to one. Mock histograms and compressed
whole-control calibration ship with the package; scoring fits no new parameters.
Missing active values use flagged frozen training imputation. Read `screen_score`,
component values, weights, missingness and availability reasons together.

**Cohort mean remains the default.** Models without TCR:peptide contacts receive
score **0**, `no_interface=true`, a retained reason and a CLI warning. Never replace
this zero with raw ipTM. They do not count towards the default 30-model
floor. For one structure, explicitly select a representative confidence context:

```sh
tcren screen -s model.pdb --task tcr --confidence confidence.tsv \
  --confidence-context nearest-plddt --min-cohort 1 -o score.tsv
```

`nearest-mean-plddt` uses a small same-pMHC set's observed mean. Both alternatives
report support and distance to the selected frozen representative. See
[confidence contexts](https://docs.isalgo.dev/tcren/motif-confidence.html).
Supplied MHC names retain their declared resolution, separately from sequence
representatives; exact allele identity is not a term in the default score.

**Interpretation.** These are structural rankings and measured-endpoint
associations. Statistical contact energy is not physical binding free energy;
the combined receptor score is development-selected and is not a calibrated
binding probability. Representative confidence bins approximate cohort context.
Keep matched populations, component readouts and every cohort gain or loss visible.
[Score definitions](https://docs.isalgo.dev/tcren/screening.html) and
[reference dependencies](https://docs.isalgo.dev/tcren/fit-free.html) give the full contracts.

## Native-reference ranking and docking diagnostics

Use `screen --method native387-v1` for the explicit receptor and epitope
formulas. Supply structures with generator confidence or a prepared feature
table. Receptor structure input also takes a contact-language reference.
Use `reference --show` to inspect the frozen crystal reference and
`contacts --typicality` for a size-conditioned contact diagnostic.
The Python `diagnose_docking` API reports missing contacts by chain and
lateral poses relative to the MHC groove. See the
[screening guide](https://docs.isalgo.dev/tcren/screening.html) and
[pose diagnostics](https://docs.isalgo.dev/tcren/features.html#pose-diagnostics).

## Explore an application or reproduce a comparison

| Example | What you can reproduce |
|---|---|
| [Confidence-motif score notebook](https://github.com/antigenomics/tcren/blob/master/notebooks/confidence_motif_score.ipynb) | Self-contained frozen-score example, components and confidence contexts |
| [TCRvdb frozen-score reproduction](https://github.com/antigenomics/tcren/blob/master/notebooks/tcrvdb_frozen_score_reproduction.ipynb) | Accepted-score replay and matched comparisons from a supplied retained input bundle |
| [TTD contact exploration](https://github.com/antigenomics/tcren/blob/master/notebooks/ttd_contact_exploration.ipynb) | Inspect supplied TTDPSFLGRY models: contact chemistry, energy attribution and frozen enrichment |
| [Contacts and interaction types](https://github.com/antigenomics/tcren/blob/master/notebooks/contact_thresholds_and_bondtypes.ipynb) | Atom/residue contacts and chemical interaction labels |
| [Canonical molecular figures](https://github.com/antigenomics/tcren/blob/master/notebooks/pymol_canonical_figures.ipynb) | Reusable PyMOL scenes and canonical views |
| [Surface topology](https://github.com/antigenomics/tcren/blob/master/notebooks/surface_topology.ipynb) | Geometry and receptor-free pMHC surface readouts |
| [CLI reproduction guide](https://docs.isalgo.dev/tcren/reproduction.html) | Raw coordinates → exported components → matched binary or continuous evaluation |

The TCRvdb input bundle is supplied separately and is not distributed with the
package. Frozen-feature replay and raw-coordinate reproduction are distinct
checks. Public structure notebooks document their reference-data prerequisites;
PyMOL examples additionally need the PyMOL executable. For scientific comparisons,
pin the installed artifact and reference identities, preserve original labels and
report exact membership alongside the metrics. [SOURCES](https://github.com/antigenomics/tcren/blob/master/SOURCES)
records the bundled parameter provenance.

## Runtime and batching

One public 1AO7 structure (4,848 coordinate records), exporting 143 feature
columns on an Apple M3 Max with one compute CPU and existing annotation
references, took **7.70 seconds**. The matched pre-optimization observation took
8.65 seconds; outputs were byte-identical. Each timing is one unprofiled run.
Sampled process-tree RSS was 1.12 GB after the change and can double-count shared
pages. [Recorded workload and reference hashes](https://github.com/antigenomics/tcren/blob/master/docs/_static/runtime-1ao7.json)
make the scope explicit.

Pass a whole cohort in one command. Annotation searches and coarse descriptor
workers use separate bounded phases; avoid an outer pool of all-core commands.
Reference acquisition/index construction is separate setup work. See
[performance](https://docs.isalgo.dev/tcren/performance.html) for CPU budgets,
measurement and memory guidance; this single-structure example does not estimate
cohort throughput.

## Documentation and development

- **Learn:** [installation and first run](https://docs.isalgo.dev/tcren/getting-started.html),
  [worked score notebook](https://docs.isalgo.dev/tcren/notebooks/confidence_motif_score.html).
- **Do a task:** [ranking](https://docs.isalgo.dev/tcren/ranking.html),
  [inspection](https://docs.isalgo.dev/tcren/kit.html), [reproduction](https://docs.isalgo.dev/tcren/reproduction.html).
- **Look up a definition:** [score contract](https://docs.isalgo.dev/tcren/screening.html),
  [features](https://docs.isalgo.dev/tcren/features.html), [API](https://docs.isalgo.dev/tcren/modules.html).
- **Understand the evidence:** [reference dependencies](https://docs.isalgo.dev/tcren/fit-free.html),
  [confidence contexts](https://docs.isalgo.dev/tcren/motif-confidence.html).

```sh
./setup.sh --tests
uv pip install -e ".[dev,docs]"
.venv/bin/ruff check src tests
source .venv/bin/activate
make -C docs html SPHINXOPTS=-W
```

[Changelog](https://github.com/antigenomics/tcren/blob/master/docs/CHANGELOG.md) ·
[API skill](https://github.com/antigenomics/tcren/blob/master/skills/tcren/SKILL.md) ·
[Editable splash source](https://github.com/antigenomics/tcren/blob/master/docs/_static/tcren-splash.tex)

## Build a cohort dashboard

Give TCRen one TSV per scoring cohort with `structure_id`, `structure_path`,
`iptm`, `plddt`, and `label`. Structure paths resolve relative to the TSV.
Use generator ipTM on [0, 1] and mean model pLDDT on [0, 100].

```sh
tcren dashboard import models.tsv --task tcr --label-kind binary -o dashboard
python -m http.server --bind 127.0.0.1 --directory dashboard
```

Use `--task epitope` to rank peptides for one receptor and
`--label-kind continuous` for numeric assay measurements. Open
`http://127.0.0.1:8000` to browse scores, molecular views, topography and
contact heatmaps. The bundle includes `scores.tsv` and works offline.
Labels are carried into the dashboard without affecting scores.

In the molecular view, switch between top and side projections and zoom with
the wheel, buttons, or slider. Enable depth fading to use the omitted axis
as opacity. Point outlines start off. Point color shows the model label
and shape identifies the chain role.

The structure selector shows the outcome label first, so it stays visible
when a long model name is clipped. Hover over a model in the list to see
its full name.

Highlight models in one reference group and choose **Add highlighted**
to save them across label or confidence filters. Use **Add random matches**
to sample without replacement and **Clear selection** to start over.
Color molecular overlays by model, label, ipTM or mean pLDDT.

In the table view, open **Compare multiple models**. The binary contrast
subtracts the label 0 cell mean from the label 1 cell mean where both
classes have data. For a numeric label, ipTM or pLDDT, the weighted map
averages the available products of cell value and the model's population
z-score among selected models with that score. Hover a cell for support.
Contact grids compare sequence positions within each facet and reference group.

Filter binary labels with the label menu or choose an inclusive range for
continuous labels. Pin a reference and use the bracket keys to step through
matching candidates in its group. Select a residue to list its heavy atoms
and interchain contacts. Select a contact to highlight both atom endpoints.
Heatmap headers show chain and author residue designations. Gray cells are
missing and hatching marks masked pairs.

The pinned [dashboard template](https://github.com/antigenomics/tcren-dashboard)
is bundled with TCRen. Retrieve and verify a separate copy with
`tcren dashboard bootstrap -o template`, or add `--source /path/to/assets`
to validate a local checkout of the pinned revision.
See the [browser guide](https://docs.isalgo.dev/tcren/complementarity.html).

## Extended contact browser

`tcren complementarity -s models.list -o browser --task tcr -t 4` exports
shared-frame residue/heavy-atom scenes and a local side/top overlay dashboard.
Use `--task epitope` to fix the receptor, `--origin apex` for an apex origin,
and `--legacy` for unchanged historical SVG output. Serve using
`python -m http.server --bind 127.0.0.1 --directory browser`.
See [the browser guide](https://docs.isalgo.dev/tcren/complementarity.html).

Metadata inputs (`--metadata structures.tsv --id-column id --path-column structure_path`)
preserve explicit structure identities. `tcren complementarity-views --exports browser -o views`
adds long topography and Cα/contact-facet tables in TSV.gz and Parquet, with summaries
and a standalone interactive table browser. `tcren complementarity-plot --tables views
--structure-id ID -o figures/ID` renders PNGs from those tables. Geometry is computed
once; table-derived JSON caches serve the same values to the browser.
The standalone dashboard uses one atom/bond/contact model for both projections
and both display levels. Residue mode references Cα atoms and counts the same
atom-contact witnesses; summaries and inspection distinguish global and visible
counts after filters. Matching Parquet and TSV.gz tables accompany JSON.gz scenes;
`tcren complementarity-summary browser` independently checks exported row counts
and contact-incidence sums. Per-structure summaries are also available in all
three formats. Explicit `--exclude-id` omissions retain their source identities.

## CPU budgets

`threads=0` selects the available physical cores, constrained by CPU affinity,
scheduler allocation and container quota. On a fully allocated 20-core/40-thread
host, automatic selection uses 20 workers. Use `1` for serial work; an explicit
positive count may use logical CPUs within the allocation.

## License

TCRen is distributed under the [ISALGO LAB Academic and Non-Commercial Research License, version 1.0](https://github.com/antigenomics/tcren/blob/master/LICENSE).
