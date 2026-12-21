# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Beast2Py is pre-1.0. Releases are published to PyPI as
[`beast2py`](https://pypi.org/project/beast2py/) -- install a release with
`pip install beast2py` -- and each release is archived on Zenodo -- see
`CITATION.cff` and `.zenodo.json` for the concept DOI
10.5281/zenodo.23088756, which always resolves to the latest archived version,
with the per-version DOIs recorded in `CITATION.cff`. It is developed in the
open at https://github.com/ZengZichao/Beast2Py. Version numbers follow SemVer,
and a change to generated BEAST2 XML or to a validation check is treated as a
change to observed behaviour even if no API changes.

## [Unreleased]

### Changed

- **Documentation system standardized.** Added a bilingual documentation index
  at `docs/README.md`, standardized navigation and repository-relative links
  across the READMEs and `docs/`, updated the supported-version policy in
  `SECURITY.md` to 0.3.x, and recorded documentation and repository-content
  guidelines in `CONTRIBUTING.md`.

## [0.3.0] - 2026-12-20

### Added

- **Strict shared taxon space.** Beast2Py assembles every alignment and partition
  on one shared tree, so the parser now requires all of them to name exactly the
  same taxa. A configuration whose alignments disagree is rejected before any
  XML is written, with the offending alignment and partition named together with
  the taxa it is missing and the taxa it carries unexpectedly. The error also
  says that the shared tree's `TaxonSet` is the single common set and that
  alignments with different taxon sets belong in separate analyses. The same
  check runs in the writer for configurations built through the Python API,
  which bypasses the parser.

### Changed

- **Deprecated class and function aliases removed.** The old validation-error
  class name and the `gate2`-prefixed semantic-scope helpers are gone; use
  `Beast2ValidationError` and `semantic_check_scope_*`. Importing the old names
  now fails instead of warning.
- **CI checks the release-tag audit instead of skipping it.** The checkout used to
  be shallow, so the disclosed-defect registry skipped on every pull request; CI
  now fetches enough history for that audit to run.
- **The add-on examples are proven to run in CI.** The integration job installs
  pinned versions of the `BDSKY`, `NS` and `MODEL_SELECTION` packages, so the two
  add-on configurations are exercised rather than skipped.
- **Documentation states the taxon rule in the reader's words.** Both READMEs,
  both user manuals, both XML-format guides, both tutorials and the multi-partition
  examples say that all alignments and partitions must share one taxon set, show
  the error that reports missing and unexpected taxa, and recommend one analysis
  per taxon set.

### Fixed

- Version strings, example `tool_version` values and the regenerated
  `output_basic.xml`, fingerprint sidecar and methods paragraph now agree at
  0.3.0.

## [0.2.2] - 2026-12-19

### Added

- `beast2py prior-summary`, and `beast2py/trace.py` behind it: a tested reader for
  BEAST2 trace logs. It addresses columns by header name (`Sample` or
  `SampleRate`, and `mrca.age(<taxonset>)` resolved from a calibration name),
  applies a burn-in by count or fraction, reports median / 95% highest-density
  interval / initial-positive-sequence ESS / sample count per column, and with
  `--reference` the shift of a leave-one-out scenario against the full
  calibration set including the interval width ratio. It refuses a missing
  column, a non-numeric cell, a ragged row, duplicated sample ids (a
  concatenated file) and unequal chain lengths when pooling, and it labels a
  low-ESS row rather than dropping it. The archived leave-one-out table is
  recomputed from the raw logs by `tests/test_trace.py`, so every figure number
  is reproducible from the traces. This is prior-only arithmetic: it estimates no
  posterior, and both its help text and its output say so.
- The semantic check now states its own boundary. `DETECTABLE_CHECKS`,
  `NOT_DETECTABLE_CHECKS`, `NOT_DETECTABLE_LABELS` and `PRIOR_LAYERS` in
  `diagnostics.py` are the single source for what the static check decides and
  what it cannot see (effective-marginal-prior distortion, posterior dominance,
  MCMC non-convergence, insufficient data), rendered into the `generate`/`quick`
  semantic-check line, the full `diagnose` listing and the HTML report, and
  mirrored in both READMEs and both user manuals with the four-term vocabulary
  (specified marginal prior / effective marginal prior / joint effective prior /
  posterior).
- `tests/test_disclosed_regressions.py`: a registry of every defect disclosed in
  the release notes, each mapped to the tests that guard it, validated against
  the collected suite so a renamed or deleted regression case fails the registry.
- `.github/actions/setup-beast2`: the BEAST2 runtime install the CI integration
  job had inline, now shared with the release path.

### Changed

- The checks print their names, not numbers: `[OK] Config check passed`,
  `[OK] Structural check passed`, `[OK] Semantic check passed` and
  `[OK] BEAST2 live validation passed`. This is a change to visible output, so
  anything that matched the old numbered lines needs updating.
- `generate --diagnose` now writes `diagnostics/report.html` next to the output,
  together with the sensitivity XMLs, their manifest and the density plots. It
  used to write nothing, which made the flag look like a no-op.
- `diagnose` gains `--fail-on-conflict`: the command still exits 0 on a report
  that contains an error-severity conflict, unless the flag is given. The whole
  exit-code and verdict matrix is now Appendix A of both user manuals.
- `generate --output` is optional and falls back to `output.file`; with neither,
  the command exits 2 instead of inventing a name. `pipeline`, `methods` and
  `fingerprint` accept the same `-o/--output` spelling.
- Progress, warnings and errors go to standard error; data goes to standard
  output. `beast2py methods > methods.tex` therefore captures LaTeX only, and
  colour is used only when standard error is a terminal with `NO_COLOR` and
  `CLICOLOR=0` unset.
- `python -m beast2py` is the documented way to run without installing;
  `beast2py.main` was never a supported module entry point.
- The user documentation describes the software in the reader's language:
  the four checks are called config check, structural check, semantic check and
  BEAST2 live validation, and the feature groups are described as parity with
  beautier, capabilities beautier lacks, and integrated diagnostics, instead of
  numbered development labels.
- `mcmc.store_every` counts generations and defaults to
  `max(1, chain_length // 10)`; the manuals, the XML format guide and the
  example comments said "logged samples" and quoted `// 10000`.

- Repository maintenance: Dependabot's automated version-update PRs are disabled
  (`.github/dependabot.yml` removed), and the contributor and security pages no
  longer refer to it. The two `beast2_validate.sh` launchers are now committed
  with the executable bit set.
- The Release workflow requires a green suite before a tag is published, not
  version strings alone: `build` now needs a `test` job that installs BEAST2,
  runs the whole suite, and fails the release if any BEAST2 live-validation test
  skipped for want of a runtime.
- Documentation that described behaviour the code does not have: the English
  manuals promised a warning when only the prior means of a nested pair disagree
  (the detector reports an error only when the parent's interval is wholly
  younger, and deliberately not otherwise), and both manuals told readers to run
  a short chain and compare "tree-height posteriors" for the leave-one-out
  design. Those chains sample from the prior; the wording now says so and asks
  for a stated ESS criterion instead of an assumed-adequate chain length.
- The similarity report ships no threshold at all: the old
  `OVERLAP_RATIO_THRESHOLD = 0.15` / `OVERLAP_DISTANCE_THRESHOLD = 2.0` class
  constants are gone rather than kept as "historical names", and the manual and
  example configuration no longer show 0.15 as if it were a value with meaning.

### Fixed

- Documentation and examples that disagreed with the code: the fingerprint
  sample showed eleven keys (only `generate --fingerprint` writes `xml_digest`),
  the manuals advertised a `pip install -e ".[xml]"` extra that does not exist,
  the quick-start block ran `prior-summary` on log files the repository does not
  ship, the tutorial used `calibrations.yaml` before telling the reader to
  create it, the README linked to relative paths that break on PyPI, and the
  capability matrix cited BEAST2 logs without saying where they live or how to
  regenerate them.
- Release metadata is consistent at 0.2.1: `CITATION.cff` version and DOI
  (10.5281/zenodo.24339566), the README citation block, the Zenodo notes and the
  README/docs version strings. The changelog's `Unreleased` section sits above
  the released sections again.
- The example data statement now says what is true: taxon names and sequence
  lengths come from `Primates.nex`, the sequences themselves are randomly
  generated, and the alignments are not published empirical data.

- The CI lint check was red before any of this: the tree carried findings that
  `black --check .` and `flake8 beast2py tests` reject (unused imports, two
  locals computed and never read, lines over the 100-character limit), and the
  mypy ratchet sat at `MYPY_BASELINE: 20` while `mypy` reported 32 errors, so
  every run failed and the ratchet guarded nothing. The backlog is cleared --
  including `Optional` taxon sets compared with `<` and `&`, a stale `Optional`
  return on `_parse_calibration` (which always returns or raises), a `str`
  parameter rebound to `Path`, `plt.cm.tab10` outside the stubs and a
  heterogeneous parameter-range table -- and the baseline is now 0, with a test
  that fails if it is raised again.
- `use_originate` on a `CalibratedYule` point now has tests: `forParent="true"`
  is asserted in the emitted XML, the crown/stem truth table covers all sixteen
  combinations of node reading against taxon-set relation, and a stem reading of
  the root is refused by both builders.
- The READMEs recomputed their test counts from the collected suite, and a guard
  now fails if a documented count stops matching `pytest --collect-only`.
- The provenance placeholder check that lived only in the submission bundle's
  `verify.py` is now part of the suite: every calibration in `examples/` must
  carry a card with an allowed `source`, a `calibration_type`, notes long enough
  to explain how the boundary became the prior, and a DOI-bearing reference; no
  formal example may contain `TBD`, `placeholder` or `no source consulted`.
- Zenodo failed to archive v0.1.2 ("Extra metadata load failed"): the audit
  batch had moved `.zenodo.json`'s licence to the compound SPDX expression
  `MIT AND LGPL-2.1-only`, but Zenodo's licence vocabulary lists single
  licences only -- the expression is fine in text fields, not as the licence
  id. The archive metadata declares the package's own MIT licence in
  `license.id` again (the value v0.1.1 archived successfully with) and carries
  the full compound in `notes` as well as `description`; the release-integrity
  guard pins that arrangement and documents the constraint instead of
  rejecting the bare id. PyPI and the GitHub release are unaffected. The
  v0.1.2 record was published directly under the concept record as
  [10.5281/zenodo.23452749](https://doi.org/10.5281/zenodo.23452749) and is
  recorded in `CITATION.cff`.

## [0.2.1] - 2026-11-18

### Fixed — diagnostics (review items S01–S03, S07)

- Same-node and parent/child comparisons now block only on a hard-support
  conflict: zero-measure support overlap (endpoint contact included) is an
  error; separated 95% intervals on overlapping supports are reported as
  prior tension (warning), because the product density remains normalisable.
- Stem node identity is resolved in the two determinate cases: a monophyletic
  clade whose complement is a single taxon has its stem at the root, and two
  disjoint monophyletic clades covering every taxon are both stemmed at the
  root (same node). Other stem relations are `unchecked`, never silently
  independent.
- Calibrations with hyperpriors are compared as `unchecked` (the specified
  density is conditional on initial parameter values), and the duplicate
  signature now includes the hyperpriors.
- Distribution summaries distinguish interval kinds: uniform reports the
  shortest 95% window plus the full support at 100%; U-shaped beta is labelled
  a shortest-contiguous interval with a note that the true HDR is a union;
  the visualization shades only the reported interval.
- Monophyly-only calibrations (no age distribution) show "N/A — monophyly
  constraint only" in reports instead of a spurious age of zero.

### Fixed — model generation (C01–C13)

- Determined tip dates are no longer moved: a `TipDatesRandomWalker` is
  emitted only for tips explicitly declared under `tip_dates.uncertain`, one
  operator per tip with its own window.
- The coalescent-exponential `growthRate` gets a `RealRandomWalkOperator`
  (an additive proposal that crosses zero; the old ScaleOperator froze the
  default zero and could not change sign).
- Calibration hyperprior serialization reuses the full distribution builder
  (LogNormal `mean_in_real_space` is no longer dropped), hyperparameter
  supports are role-based (location parameters are unbounded and get a random
  walk; unknown targets are rejected), and boolean attributes go through
  strict coercion.
- `calibration_method` must match the tree prior: `calibrated_yule` with a
  plain yule prior (silently calibration-free XML) and MRCAPriors on top of a
  CalibratedYuleModel are parse-time errors.
- The MRCA age logger inherits `useOriginate`, so a stem calibration is logged
  at its stem node.
- `frequencies: {mode: fixed}` normalises to `estimate: false` (and conflicts
  with an explicit `estimate: true`) instead of silently estimating.
- `parameter_priors` now get the same distribution validation as calibration
  priors (unknown keys, required keys, ranges, strict booleans).
- A reused `data_id` must name identical content, taxa and data type, and an
  implicit parent redeclared explicitly is checked the same way.
- `linked_to` is mutually exclusive with any local model declaration (the
  partial field comparison could never be complete); a bare link is unchanged.
- A fixed clock rate is accepted as a legitimate absolute time scale (the
  "absolute time is not identifiable" rejection was backwards); a fixed-rate
  note is recorded instead.
- BDSKY `sampling_rate` is a non-negative rate without the artificial upper
  bound of 1 (rho remains the proportion).
- Gamma shape parameters are created only when there is more than one
  category.
- Sequence alphabets match BEAST2 2.7.8 (`Nucleotide.java`,
  `Aminoacid.java`): no `.`/`*` for DNA, no B/Z/U/O for protein, `X` accepted.

### Fixed — interfaces, gates and security (I01–I08, R06–R08)

- `Beast2Py.generate()` runs the structural check and the external BEAST2 check on an
  in-memory/temporary copy and writes the XML and companion artifacts only
  after every requested check passed; a failed external validation raises and
  leaves no files.
- `quick` (CLI and API) runs the same configuration-level calibration
  validation as the full parser, rejects non-positive chain lengths, and the
  quick calibration YAML parser keeps hyperpriors.
- Explicit `INVALID:` verdicts are never reclassified as "unavailable", so
  `--allow-unvalidated` cannot write a model BEAST2 already rejected.
- The structural check verifies prior coverage only within the posterior, rejects non-finite
  initial values, reports non-numeric bounds without crashing, and
  length-checks `value=`-spelled sequences.
- XML carrying DTD/entity constructs is refused before any Java validation
  runs; the shell and Java entry points independently reject DOCTYPE/ENTITY.
- Trace reading rejects duplicate headers, non-increasing or fractional
  sample ids, NaN/Inf values, and resolves node-age columns only by exact name
  or the complete `.taxonset` suffix. Combined multi-chain traces keep the
  chain boundary and report per-chain ESS only — no pooled single-chain ESS or
  convergence label.
- Sensitivity scenarios write disjoint logger file names and a
  `sensitivity_manifest.tsv` mapping scenario → seed → launch command.
- Snakemake/Nextflow outputs are templates: `rule all` is the default target,
  processes declare their file inputs, and the BEAST2 call carries the
  configured seed.
- The release workflow runs the suite under `shell: bash` with
  `set -euo pipefail`; the sdist ships `.zenodo.json` and the workflow/action
  files its tests read, and CI runs a test subset in the unpacked tree.

### Tests

- 46 new regression tests pin each fixed behaviour with independent answers
  (mathematical references, BEAST2 class semantics or mocked control flow).
  Suite: 624 collected (603 unit/semantic/release-integrity + 21 BEAST2
  integration), 623 passed + 1 environment skip.

## [0.2.0] - 2026-10-27

### Changed

- Calibration diagnostics are now structural and crown/stem-aware. The three
  blocking rules are same-node contradictions, nested temporal order and
  intersecting non-nested monophyly. Root + originate, tipsonly + originate and
  originate on a whole-ingroup taxon set are parse-time errors.
- Distribution similarity between independent clades is no longer a conflict.
  It is an opt-in descriptive report (`diagnostics.prior_similarity`) with an
  explicit, uncalibrated threshold; it carries no merge recommendation and
  never blocks the semantic check. Undecidable pairs are reported as `unchecked`.
- Beta (without offset), Poisson and OneOnX now raise distribution-usage
  warnings; `diagnostics.strict_distributions: true` turns them into errors.
  Beta + offset remains legal.
- All formal examples use explicitly synthetic calibration values and
  provenance cards. No literature-derived calibration values, DOIs, fossil
  ages, or third-party sequence data are redistributed with the repository.
- Sensitivity XMLs use the configured chain length and distinct seeds instead
  of a 1M-generation cap.
- Coverage: 36/36 declared capabilities have an external BEAST2 live-validation record; fixtures cover
  the 8 calibration distributions, 4 amino-acid matrices and
  coalescent_constant; a synthetic non-zero tip-date fixture covers the dated
  tip operator.
- The prior-only sensitivity and trace-summary workflow is exercised with
  synthetic inputs; no empirical dataset or archived run is bundled.

### Fixed

- ChiSquare `df` is emitted as an integer attribute, as BEAST2's
  IntegerParameter requires.
- CalibratedYule CalibrationPoint now writes `forParent` when use_originate is
  true.
- Birth-death supports `conditional_on_root`.
- The distribution-usage warning no longer treats a soft minimum prior as an
  error when its upper tail extends beyond the fossil's age bracket.

## [0.1.2] - 2026-10-18

Documentation-and-reporting release: no change to generated BEAST2 XML
semantics or validation rules. The CLI now prints the four-check scheme the
documentation describes, and `validate --beast2` fails closed the way
`generate --beast2-validate` already did. 0.1.1 became the first PyPI release,
published 2026-10-18. Tag and release
[v0.1.2](https://github.com/ZengZichao/Beast2Py/releases/tag/v0.1.2), published
2026-10-18.

### Changed

- Check numbering (2026-10-08, audit comment LANG-012): the CLI now prints the four
  named checks the documentation describes. The parse-time validation of the
  input -- the calibration provenance rules and the alignment character
  validation raised by `ConfigParser.parse` -- is labelled
  `Config check (parse-time, before the 3 generation checks)`, on both the passing and
  the failing path of `generate` and `quick`, while the three generation checks
  keep their existing `Structural check`, `Semantic check` and
  `BEAST2 live validation` lines: the denominator of the generation checks
  is three, and the config-check label says it runs first.
  `validate` keeps its two-level vocabulary and now names the mapping on every
  line (`Level 1/2 passed (structural check): …`,
  `Level 2/2 passed (BEAST2 live validation): …`,
  `Level 2/2 not run (BEAST2 live validation, …)`), so a
  `validate` log and a `generate` log can be read against the same naming.
  Labels and wording only: no exit code, no flag name and no check decision
  changed, and a config-check failure is still a `Configuration error` that exits 1
  and writes nothing.
- Documentation: the manuals, READMEs and architecture guides state the
  four-check scheme, and the release-environment note now records that
  MODEL_SELECTION -- which NS 1.2.0's `version.xml` declares as a dependency --
  was **not** installed there while BEAST2 live validation still passed, because BEAST2's
  `XMLParser` resolves the classes a file names and does not enforce add-on
  package dependencies at parse time. That is a statement about the parser, not
  a guarantee about a run.
- `--allow-unvalidated` help text on both `generate` and `validate` now states
  the symmetry explicitly: one flag name, one refusal (exit 2 when a requested
  BEAST2 check could not run), one opt-in downgrade.

### Fixed

- `tests/test_release_integrity.py` imported `tomllib`, which is stdlib only from
  Python 3.11, so the licence-classifiers guard errored on the 3.10 legs of the CI
  matrix the first time this branch ran there. The 3.11+ path still reads the parsed
  `pyproject.toml`; on 3.10 the guard falls back to a line-anchored scan that a real
  classifier entry -- a quoted string alone on its line -- trips and the explanatory
  comment does not.
- `validate --beast2` refuses with exit code 2 and a `Level 2/2 not run` report
  when BEAST2 is requested but cannot be reached, which is the same fail-closed
  behaviour `generate --beast2-validate` already had; `--allow-unvalidated` is
  the explicit structural-only opt-in that restores exit 0. Regression tests now
  pin the refusal from both the in-process CLI and a stripped environment with
  an empty `HOME`, a missing `JAVA_HOME` and an unusable `BEAST2_JAR`.
- CI: the BEAST2 `integration` job now also fetches the MODEL_SELECTION add-on
  that NS 1.2.0 declares as a dependency, best-effort like the BDSKY and NS
  fetches, with a comment explaining that the parse-time check does not enforce it.
  The matrix (two OSes x Python 3.10/3.11/3.12) and the black/flake8 check are
  unchanged.

### Added

- PyPI publication is live: 0.1.1 is available as
  [`beast2py`](https://pypi.org/project/beast2py/), uploaded by the
  repository's Release workflow through PyPI Trusted Publishing. The READMEs
  carry a PyPI badge and name `pip install beast2py` as the primary install
  path; the roadmap entry and the CHANGELOG header that said "not published on
  PyPI" are gone, CONTRIBUTING.md documents the now-enabled pipeline, and
  SECURITY.md notes that the published 0.1.x versions pin users, so an
  advisory must name the earliest affected version.
- Tests for the printed check names: the config check is asserted to precede the three
  generation checks in order, and both parse-time failure modes -- a provenance
  refusal and an illegal-character refusal -- are asserted to be reported as a
  config-check condition that exits 1 without writing and without running a generation
  check (`tests/test_cli.py`).
- Zenodo archiving is live: the concept DOI is
  [10.5281/zenodo.23088756](https://doi.org/10.5281/zenodo.23088756) and v0.1.1 is
  archived as [10.5281/zenodo.23088757](https://doi.org/10.5281/zenodo.23088757).
  Both DOIs are recorded in `CITATION.cff`; the READMEs (en/zh) carry a concept-DOI
  badge and updated citation guidance, and `CONTRIBUTING.md` documents the
  per-release archiving checks.

## [0.1.1] - 2026-10-02

Maintenance release: no change to generated BEAST2 XML semantics, validation
rules, or the Python API. Tag and release
[v0.1.1](https://github.com/ZengZichao/Beast2Py/releases/tag/v0.1.1), published
2026-10-02.

### Added

- A structured bug report issue form, a pull request template, and a changelog.
- A security disclosure policy (`SECURITY.md`) and a `CODEOWNERS` file naming the
  sole maintainer.
- The tag-to-release path is now fully automatic: when a tag push finds no
  existing GitHub release, the Release workflow creates one and attaches the
  built sdist and wheel.

### Changed

- CI checks: the lint check, the test matrix, the BEAST2 integration
  job that installs a real BEAST2 runtime, and the packaging job that builds a
  wheel and checks the bundled validator and console entry point.
- Repository security settings for dependency updates and secret scanning.
- Packaging metadata migrated to standards-based fields. The vendored BEAST2
  validation helper continues to ship as package data, and its LGPL-2.1 notice
  and licence text continue to ship with it.
- Documentation: contributor and security pages added. Documentation remains
  bilingual, so every `docs/*_en.md` change is mirrored in `docs/*_zh.md`.
- CI moved off the deprecated Node 20 runtime: the pinned `actions/checkout`,
  `actions/setup-python`, `actions/setup-java` and `codecov/codecov-action`
  are bumped to their current major versions across all three workflows.
  Major bumps stay excluded from Dependabot, so this was done deliberately
  and verified by the CI run.
- The opt-in PyPI publish job authenticates via Trusted Publishing (OIDC)
  instead of a stored `PYPI_API_TOKEN`: enabling publication now means
  registering the repository as a trusted publisher on pypi.org and setting
  the `PYPI_PUBLISH` variable, with no long-lived token to rotate. The
  publish action is pinned to a commit SHA.
- Version strings across docs, example configurations and docstrings updated
  to this release.

### Fixed

- `ConfigParser` hardcoded `"0.1.0"` as the default `metadata.tool_version`,
  bypassing `beast2py.__version__` (the declared single source of truth), so
  fingerprints kept a stale version suffix after any release bump. The default
  now reads `__version__`, and the committed basic-example XML, fingerprint
  sidecar and methods paragraph were regenerated with it.

## [0.1.0] - 2026-09-30

First public release. Tag and release
[v0.1.0](https://github.com/ZengZichao/Beast2Py/releases/tag/v0.1.0), published
2026-09-30.

### Added

- **YAML-driven BEAST2 XML generation.** Declarative YAML configurations produce
  BEAST2 XML through the `generate` and `quick` commands, the `beast2py`
  console entry point, and the `Beast2Py` Python API. Nothing is written to disk
  unless every validation check that ran has passed, and an existing output file
  is refused without `--force`.
- **Three-stage validation.** Structural XML checks (well-formedness, id/idref
  consistency, duplicate ids, initial values inside their bounds, sequence
  sanity, a `Prior` on every estimated parameter, an operator on every estimated
  state node, and no operator on a fixed parameter); calibration-prior conflict
  detection; and an optional headless BEAST2 `XMLParser` check behind
  `--beast2-validate` (`--beast2` for `validate`), which runs on a machine with
  BEAST2 2.7.x and JDK 17 or newer and reports a missing BEAST2 installation as
  unavailable rather than as a pass.
- **Calibration conflict detection.** Temporal consistency between nested clades
  including root calibrations, distribution overlap, and monophyly conflicts,
  reported by severity through the `diagnose` command and the API.
- **Prior sensitivity analysis.** Automatic generation of prior-only XML files so
  the marginal effect of each calibration point can be inspected.
- **Analysis fingerprints.** A deterministic identifier of the form
  `B2P-{sha256(config)[:12]}-{version}` with no date component, plus a separate
  data digest over the alignment content, so the same configuration and
  alignment yield the same bytes on any machine at any time.
- **Generated LaTeX methods descriptions.** A publication-ready methods paragraph
  produced from the configuration.
- **Pipeline generation.** Snakemake and Nextflow workflow files emitted from
  the same configuration.
- **Calibration provenance.** Each calibration point records its fossil source,
  reference DOI, and whether it is a hard or soft bound.
- **Diagnostics report.** An HTML report with density plots for the calibration
  distributions.
- **Bilingual documentation.** `README.md` / `README_zh.md` and five manuals in
  `docs/`, each with an English and a Chinese version, plus 19 example YAML
  configurations and example alignments under `examples/`.
- **Test suite.** Unit, semantic and release-integrity tests, plus 21 BEAST2
  integration tests that generate XML for every example configuration and check
  it against the real BEAST 2.7.8 parser. The integration tests skip, visibly
  under `pytest -rs`, when BEAST2 or JDK 17 is unavailable.
- **CI.** A GitHub Actions `CI` workflow running lint and tests on
  ubuntu-latest and macos-latest across Python 3.10, 3.11 and 3.12, an
  `integration` job that installs a real BEAST2 runtime, and a `packaging` job
  that builds a wheel and asserts the bundled validator and console entry point
  are present.
- **Machine-readable citation metadata** in `CITATION.cff` and a `.zenodo.json`
  describing the software for a later Zenodo submission.

### Known limitations at 0.1.0

- Verification is against BEAST2 v2.7.8 only. Other 2.7.x releases are expected
  to work but are untested; BEAST 2.6.x is not supported.
- `config_bd_skyline.yaml` and `config_nested_sampling.yaml` need the BDSKY and
  nested-sampling add-on packages. A green CI run does not by itself show that
  these two configurations cleared BEAST2 live validation, because a failed add-on
  download downgrades to a skip. Run `pytest tests -rs` to see which integration
  cases executed.
- No validation check can tell you whether a model answers your biological
  question. A model that initialises cleanly may still be the wrong model.

[Unreleased]: https://github.com/ZengZichao/Beast2Py/compare/v0.3.0...HEAD
[0.3.0]: https://github.com/ZengZichao/Beast2Py/releases/tag/v0.3.0
[0.2.2]: https://github.com/ZengZichao/Beast2Py/releases/tag/v0.2.2
[0.2.1]: https://github.com/ZengZichao/Beast2Py/releases/tag/v0.2.1
[0.2.0]: https://github.com/ZengZichao/Beast2Py/releases/tag/v0.2.0
[0.1.2]: https://github.com/ZengZichao/Beast2Py/releases/tag/v0.1.2
[0.1.1]: https://github.com/ZengZichao/Beast2Py/releases/tag/v0.1.1
[0.1.0]: https://github.com/ZengZichao/Beast2Py/releases/tag/v0.1.0
