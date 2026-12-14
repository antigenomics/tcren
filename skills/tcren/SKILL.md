---
name: tcren
description: Use TCRen to annotate TCR–pMHC structures, rank candidate receptors or peptides, export contact evidence, and reproduce structural analyses through its CLI.
---

# TCRen

TCRen 4.11.1 uses Native141226 for the directed TCR–peptide potential
(`tcren2` or `native141226`). Both MHC interfaces retain MJ. Select
`released_tcren2` (alias `native2026`) for the 4.10.0 matrix or
`original_tcren` for the archived Karnaukhov et al. table. The compatibility
name `karnaukhov2022` continues to select the May 2026 classic revision.
Recompute scores together when changing references. Previously fitted
calibrations and the optional EM model retain their original training sets.

Use the installed CLI or public API for calculations; keep dataset selection,
private identity maps and publication formatting in their owning projects.
Start with `tcren --help` and the chosen command's `--help`. Do not reconstruct
scoring formulas in notebooks or manuscript scripts.

## Extended contact browser

Use `tcren complementarity -s models.list -o browser --task tcr -t 4`, then
serve the output directory on localhost. `--task epitope` fixes the TCR framework;
TCR ranking fixes identical peptide/MHC groups. Side/top views inherit a common
reference origin: peptide COM/apex for TCR ranking, TCR variable-domain COM/CDR
apex for epitope ranking. One atom/bond/contact model owns both display levels;
residue mode resolves CA atoms and aggregates the same atom-pair witnesses.
Use global versus filtered counts explicitly; zoom and pan change neither.
Side z and top y camera offsets are independent. Fit visible nodes frames the
selected points; Reset camera returns to the shared molecular reference origin.
Neither action changes exported coordinates, alignment or contact counts.
Labels are capped at 250 per projection, with a visible omission count; peptide
and contacting nodes take priority. Every molecular point remains inspectable.
JSON.gz scenes, typed Parquet and matching TSV.gz tables share these definitions;
the dashboard is independent of vdjdb-web. Run
`tcren complementarity-summary browser` to check exported row counts and contact
incidence without recomputation; root summary JSON/TSV.gz/Parquet retain counts.
Use repeatable `--exclude-id` for explicit omissions; inspect `excluded.json`.
Inspect reference identity, RMSD, warnings and `errors.json`. Contact multiplicity
counts atom pairs, not binding evidence. `--legacy` invokes unchanged historical
SVG maps. See `docs/complementarity.rst` for definitions and limitations.

For metadata-directed inputs use `complementarity --metadata TABLE --id-column id
--path-column structure_path`; optional `--member-column member` addresses tar
members. Paths are relative to TABLE; IDs must be explicit, unique and nonempty.
Do not infer assay outcomes from path names. `complementarity-views --exports
VERIFIED_BROWSER -o NEW_VIEWS` writes typed long `topography_residues`,
`topography_cells` and `contact_heatmap` Parquet/TSV.gz partitions. Reuse frozen
scenes; never call the older surface command's independent frame for these views.
TCR ranking maps the variable-domain lower face; epitope ranking maps the peptide
upper face. Signed canonical z, sphere-envelope height and atom-center apex are
different quantities. Unknown KD and missing CA stay null. Facet order is alpha
CDR1/2/3, beta CDR3/2/1; loop residue order remains N→C. Contact masking uses original
heavy-atom witnesses. Contact-only heatmaps can have zero visible pairs; explicit no-contact messages
are distinct from absent facets and missing CA values. Inspect all-pair distances
and the source coordinates before interpreting empty contact maps. Short display
labels retain full join IDs; reference-group hash labels use eight characters
with full values/tooltips. Occupied grid boundaries require extent review.
Browser selection changes abort obsolete fetch/decompression. Project overviews
pass an AbortSignal to `loadScene(file, {signal})` and dispatch
`tcren:cancel-detail` on overview entry; cancellation is not a heap measurement.
Static `complementarity-plot --tables NEW_VIEWS --structure-id
ID -o NEW_FIGURES` and the single-structure table browser consume these exact
tables (browser JSON caches are read back from Parquet). Project Polars descriptors
must use the exported long tables, retain reference groups and labels separately,
and inspect every generated figure; no browser-side geometry or label-based fits.

## Choose the task

| Input and question | Command | Guide |
|---|---|---|
| One pMHC, candidate receptors | `screen` | [Screen contract](https://docs.isalgo.dev/tcren/screening.html) |
| One receptor, separately modelled peptides | `screen` | [Screen contract](https://docs.isalgo.dev/tcren/screening.html) |
| Candidate peptides threaded on one fixed template | `score` | [Getting started](https://docs.isalgo.dev/tcren/getting-started.html) |
| Existing structural epitope-energy/ipTM table | `rank-epitopes` | [Epitope ranking](https://docs.isalgo.dev/tcren/ranking.html) |
| Contacts, atom inventories or score attribution | `contacts` (`--atom-pairs all` for every heavy-atom pair, `--typicality` for the size-conditioned Native387 diagnostic), `export` | [Features](https://docs.isalgo.dev/tcren/features.html) |
| Shared-frame atom/residue views and overlays | `complementarity`, `complementarity-views`, `complementarity-plot` | [Complementarity](https://docs.isalgo.dev/tcren/complementarity.html) |
| Canonical placement and pMHC surface | `superimpose`, `surface` | [Inspection](https://docs.isalgo.dev/tcren/kit.html) |
| Recorded observations and matched comparisons | `evaluate`, `associate` | [Evaluation](https://docs.isalgo.dev/tcren/evaluation.html) |
| Dynamics and mechanical descriptors | `md`, `mechanics` | [MD](https://docs.isalgo.dev/tcren/md-validation.html) |

## Build a dashboard

Run `tcren dashboard import models.tsv --task tcr --label-kind binary -o dashboard`.
Use `--task epitope` for one receptor with varying modelled peptides, and
`--label-kind continuous` for numeric assay measurements. Supply one cohort
per TSV with `structure_id`, `structure_path`, `iptm`, `plddt`, and `label`.
IDs are unique, paths resolve relative to the TSV, and confidence ranges are
[0, 1] for ipTM and [0, 100] for pLDDT. Labels are displayed and exported.
The default `screen` scoring, cohort floor and diagnostics apply.

Serve the output with `python -m http.server --bind 127.0.0.1 --directory dashboard`.
Open the score table to inspect each model's molecular and table views.
The exported bundle includes model IDs, labels and derived structural data.
See the [browser guide](https://docs.isalgo.dev/tcren/complementarity.html).

Viewer-only changes ship as dashboard template releases. Deployments can
update their separately pinned viewer assets without upgrading TCRen.
The CLI owns preprocessing, analysis, and data exports.

The installed package includes the pinned viewer assets for offline imports.
The molecular viewer loads one group initially. Legacy ID-only bookmarks still
resolve through the full index and preserve the group when switching views.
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

Dashboard template v1.4.1 and later carry saved models between molecular
maps and topography/heatmaps in the same browser tab, within the same
dataset and reference group. Use **Add highlighted** once. Adding,
removing, or clearing saved models in either view updates the shared set.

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

Use `tcren dashboard bootstrap -o template` to fetch and verify that version.
Add `--source /path/to/assets` to verify and copy assets from a local checkout.

## Install and batch inputs

Use the repository `setup.sh` for development, with its `.venv`. Installed wheels
contain native kernels and unchanged source snapshots for offline preparation of
the compact two-field MHC protein reference. Use
`tcren build-mhc-ref --all-alleles` for explicit full-vocabulary fine mapping; ARDA owns
its TCR reference/search bootstrap. TCRen requests all receptor alleles for
structural fine mapping and records that full-reference identity; ARDA's default
major-allele repertoire searches remain separate. See [installation](https://docs.isalgo.dev/tcren/getting-started.html).

Structure inputs accept PDB/mmCIF, gzip, directories, tar.gz, globs and manifests.
Pass the whole query set in one call: annotation is batched internally. Use the
command's CPU budget (`-t 0` for all allocated CPUs where supported, `1` for serial,
positive N for a bound). Never launch one search process per structure or nest
an outer pool around the search engine. See [performance](https://docs.isalgo.dev/tcren/performance.html).

## Default TCR ranking

```sh
tcren screen -s models.tar.gz --confidence confidence.tsv -o scores.tsv
```

`confidence.tsv` has unique `complex.id`, `iptm` on [0,1], and `plddt` on [0,100].
Identifiers must match the input structure stems. Metadata can supply confidence;
TCRen does not calculate ipTM. Do not substitute experimental B factors for pLDDT.

The frozen rule is `S=(1-.41q-.22(1-q))*ipTM+.41q*B+.22(1-q)*M`:

- B: recognition graph beta1/E over CDR:peptide, peptide:MHC and CDR:MHC contacts.
- M: all-six-CDR/peptide local contact-cycle evidence calibrated against 2,056
  whole mock graphs. Frozen histograms and compressed calibration ship in the package.
- q: inclusive CDF of unlabelled cohort mean pLDDT/100 against five frozen means.

No query labels or score-time fit are used. Ambiguous outcome rows remain in
cohort context. Missing active values use flagged frozen imputation; changing
cohort composition can change weights. Coefficients were selected during labelled
development, so the score is not fit-free or a calibrated binding probability.

Read `screen_score`, `score_unavailable`, `missing_*`, component values and
`gate_q`/component weights together. Higher score ranks first. Zero-contact models
receive score 0 with `no_interface`, a retained reason and a CLI warning; never
replace that zero with raw ipTM. They do not count toward the default 30-model
floor. Flags report by default. `--weight` preserves the Betti:motif ratio while
changing the confidence weight. Epitope and legacy references have distinct rules.
Template status is context, not a new default coefficient selection.

APIs: `screen.screen_scores`, `contacts.motif.bundled_enrichment`,
`contacts.motif.contact_enrichment`. Reference equations and output fields live
in [screening](https://docs.isalgo.dev/tcren/screening.html), not in duplicated notebook code.

## Confidence context for individual complexes

The measured cohort mean remains default. The explicit `motif-confidence-proxy`
command offers frozen MHC allele-context lookup with support counts and a flagged
global fallback. See [confidence options](https://docs.isalgo.dev/tcren/motif-confidence.html) for
single-structure and small-set alternatives, their input requirements and limits.
For raw singleton structures use `screen --task tcr --confidence-context nearest-plddt
--min-cohort 1 --confidence confidence.tsv`; `nearest-mean-plddt` uses a small
same-pMHC set's observed mean. These modes select a frozen representative, report
observed support/distance and withhold when pLDDT is missing. They do not predict
an independently validated true cohort mean. Do not describe a representative allele match as experimental MHC identity.

## Structural and chemical conventions

CDR3 excludes conserved junction anchors. Preserve paired receptor, peptide and
MHC identities when joining results; an annotated sequence is not a binding label.
MHC role/groove annotation is needed by the graph; an exact allele name is not a
term in the default score. Sequence-equivalent allele names may be unresolved. Read [MHC identity](https://docs.isalgo.dev/tcren/mhc-annotation.html)
for supplied metadata, sequence support and ambiguity fields.

Use `screen --method native387-v1 --features TABLE --task tcr|epitope
--ranking-unit COLUMN` for the recorded within-unit formulas. Keep
`workflow_score` for formula reproduction and `screen_score` for the
zero-contact and cohort-floor policy.
For a single fixed-receptor peptide cohort, pass `--structures` and
`--task epitope`. Supply generator ipTM with `--confidence` or `metadata.tsv`.


For receptor structures, pass `--task tcr` and `--contact-reference` with
the packed development effects and ensemble coefficients. Use
`--ranking-unit` on the confidence table for multiple units. Keep the full
application batch together when reproducing contact-language values.

Inspect the versioned native energy, interface-size, geometry and contact
references with `tcren reference --show`. Record its digest with derived scores.

Use `scoring --delta --reference-mode structural` for peptide alanine truncation.
Add `--reference-side tcr` for the whole TCR or `--reference-side both` for both
independent references. Use `export --quantity receptor-reference --reference-mode structural` for
contacted receptor residues. These rebuild the contact map. Fixed-map virtual
substitution and the historical feature-table dPhi columns are different quantities.
Do not silently switch them during reproduction.

For per-interface energy, use `scoring` and retain `Phi_tcr_pep`,
`Phi_tcr_mhc` and `Phi_pep_mhc`. With `--delta`, record the reference
side, mode and exact output column. The peptide-reference `dPhi_peptide_sum`
and receptor-reference `dPhi_tcr_sum` sum different interfaces. Match the angle-zero
result to a static score computed with the same pose, potential and reference.
See [inspection](https://docs.isalgo.dev/tcren/kit.html) for the distinction
between `scoring`, fixed-template `score` and task-specific `screen`.

Chemical v2 flags are multi-label and use all atomic witnesses; the nearest
atom pair can hide other interactions. Hydrogen-bond flags are heavy-atom-compatible
contacts, not explicit-hydrogen/angle verification. Preserve backbone/side-chain
scope and count atom pairs, residue pairs and structures separately.

## Rotation, clashes and mechanics

Use the [docking geometry reference](https://docs.isalgo.dev/tcren/features.html#docking-geometry)
for angle definitions. TCRen crossing or scanning angle and incident angle or
pitch use TCRen landmarks. Check landmarks and frames before comparing them with
external angle definitions. `dock_torsion` is a separate quantity in radians.
An applied rotation or tilt is a displacement from a starting pose. Record the
fixed and moving partners, axis, pivot, sign, rotation order and translation.

Use the public API for contacts and scoring on each transformed structure.
Record clash criteria separately from contact cutoffs, and preserve the pose
before and after any displacement. Angular grids, elastic displacement and
Boltzmann reductions from exploratory projects are project-side analyses.
Verify installed commands before scripting. A rigid pMHC transform leaves its
internal peptide–MHC score constant. An angular score integral has the units
and interpretation of its stated model.

Use [mechanics](https://docs.isalgo.dev/tcren/md-validation.html) for the released
spring-network descriptors. Keep distinct partners, residue-graph cycles and
atom-contact multiplicity separate. Associate rupture work or retained contacts
with observed force-dependent lifetimes before interpreting a catch response.

## Reproduce and inspect

[Reproduction](https://docs.isalgo.dev/tcren/reproduction.html) owns CLI input/output provenance.
Record version, source/reference hashes, exact memberships and masks. Compare
scores and metrics on identical populations, retaining both gains and losses.
Raw-coordinate reproduction and frozen-table replay are distinct checks.

Join native confidence to the exact generated pose and retain model, rank and
seed identity where available. Treat independently generated poses as samples.
Apply the project’s declared representative or ensemble rule and keep one assay
observation per candidate. Record missing confidence, a measured zero-contact
interface and an unavailable structural descriptor separately. Build shortlist
metrics from ranked candidate rows and adjudicated outcomes at the requested
capacity, with filled slots, ties and unresolved calls accounted for.

Historical `recognize`, `assess`, Potts and fitted contact commands remain available
for their existing contracts; they are not the default screen. Read
[reference dependencies](https://docs.isalgo.dev/tcren/fit-free.html), [experimental ranking APIs](https://docs.isalgo.dev/tcren/experimental-ranking.html),
and the relevant module docs only when reproducing those methods. `SOURCES`
records bundled parameter identities. Preserve the original classic potential
separately from updated classic tables and rederived/full/LOO/LCO variants.

## Verify changes

Run focused `.venv/bin/python -m pytest`, then affected broader tests. Use
`.venv/bin/ruff check src tests` and, with the venv active,
`make -C docs html SPHINXOPTS=-W`. Rebuild after native-source changes and verify an
installed wheel outside the checkout. Scientific reproduction is separate from
unit tests; never infer a publication or dataset upload from local build success.
