Sequence-verified structure replay
==================================

``tcren.validation.replay.compare_replay`` compares Cα positions after explicit
sequence-based chain assignment. Supply literal sequences for roles A (TRA),
B (TRB), C (peptide) and D (MHC). It reports fits on all shared positions, TCR,
and MHC, measuring each component in each fit frame. MHC-fitted TCR RMSD retains
docking displacement; TCR-fitted TCR RMSD measures internal receptor agreement.
The all-position fit includes only declared shared query residues, not omitted
constant domains, beta-2 microglobulin or unresolved reference atoms.

The installed command requires full exact sequences by default. The older
Python API and repository script retain their historical defaults (up to four
missing terminal residues per chain, with reference extensions allowed).
``model_extended=True`` and
``reference_extended=True`` explicitly allow exact query spans in longer chains.
The terminal-missing budgets are stated separately. For a known substituted
reference, ``reference_spans`` can supply multiple exact segments per role with
``output_chain``, ``input_start``, ``output_start`` and ``length``. Starts are
zero-based sequence indices, not author residue numbers. The library checks
literal amino acids, overlap and unique role chains; it never chooses a
substitution alignment by structural RMSD. Omitted positions stay visible in
``spans[].input_indices`` and coverage counts.

``inspect_replay`` adds existing tcren geometry/contact diagnostics and explicit
user-declared RMSD alert thresholds. Findings require investigation rather than
silently repairing, filtering or ranking a model. An empty TCR–peptide contact
set is a finding even if global confidence is high. Contact counts cover whole
mapped output chains; exact RMSD coverage is a separate scope. Confidence must
come from the native predictor and must not be inferred from RMSD or native
experimental B factors.

Run ``tcren compare-replays --manifest comparisons.json --output report.json``.
The JSON manifest has a ``comparisons`` list with unique IDs and an ``alerts``
mapping. Each comparison supplies ``id``, ``reference``, ``model``, ``sequences``
and optional ``mapping`` keyword arguments. Relative paths resolve against the
manifest. Set ``reference_extended`` and ``reference_terminal_missing`` in
``mapping`` to permit declared extensions and terminal omissions. Include every
producer rank as its own comparison. Optional ``producer_rank`` and
``confidence_selected`` values are copied unchanged to the report.

An inventory-backed ``reference`` object can supply ``source`` and
``coordinate_sha256`` from the inventory. The source may be a PDB file, a gzip
PDB file or ``archive.tar.gz::member.pdb``. Any other inventory fields are
retained in the report. The SHA-256 must cover the decoded PDB text as reported
by ``diagnose_pdb_text``. Missing, ambiguous or changed references fail the
manifest before it writes a report.

Example alert
key ``MHC/TCR`` means fit on MHC and measure TCR. All values are in Å. Thresholds
must be predeclared for the intended diagnostic scope; there is no universal
unlike-method RMSD accuracy gate. Preserve every producer rank and distinguish
confidence-selected rank from post-hoc best agreement.

Prediction-to-prediction agreement measures reproducibility, not experimental
accuracy or affinity. Native comparisons require documented construct identity,
covered residues and template overlap. Different covered spans must not be
pooled into an apparently uniform accuracy ranking.

Geometry and ensemble review
----------------------------

The extreme interchain heavy-atom overlap guard defaults to 1 Å and records its
threshold separately. This conservative alarm catches impossible overlaps even
for a coordinate-identical replay. It is not comprehensive stereochemical
validation; ordinary steric clashes still require reviewing the raw distances.
The optional threshold must be positive and at most 2 Å, the diagnostic search
radius. Previously written reports retain their original diagnostic scope.

``replay_ensemble_consistency`` compares a small producer ensemble using pairwise
MHC-fitted TCR Cα RMSD and a mandatory declared threshold. Complete-linkage
clusters bound every within-cluster pair. It reports the unique largest cluster,
its fraction and whether the confidence-selected model belongs to it. Ties or a
selected model outside that cluster trigger review. A unique largest cluster need
not be a majority. No old or native coordinates enter clustering; agreement can
still be inaccurate. This diagnostic never replaces the producer-selected rank.

``validation.structures.same_atom_coordinates`` checks exact ordered heavy-atom
identity and unaligned coordinates while ignoring producer timestamps and other
CIF metadata. Use native ranking metadata to identify the selected sample, then
verify its atoms against the producer's copied top-model file. File-byte identity
alone can fail because those two writes may cross a timestamp boundary. Source
file hashes should still be retained for provenance.
