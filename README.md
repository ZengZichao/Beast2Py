# Beast2Py

**A Python framework for reproducible divergence time estimation with automated calibration prior specification, validation, and diagnostics.**

English | [中文文档](https://github.com/ZengZichao/Beast2Py/blob/main/README_zh.md)

[![CI](https://github.com/ZengZichao/Beast2Py/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/ZengZichao/Beast2Py/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/beast2py)](https://pypi.org/project/beast2py/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23088756.svg)](https://doi.org/10.5281/zenodo.23088756)
[![License: MIT AND LGPL-2.1-only](https://img.shields.io/badge/License-MIT%20AND%20LGPL--2.1--only-yellow.svg)](https://github.com/ZengZichao/Beast2Py/blob/main/LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-blue.svg)](https://www.python.org/)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0001--6553--970X-a6ce39?logo=orcid&logoColor=white)](https://orcid.org/0000-0001-6553-970X)
[![BEAST2 2.7.x](https://img.shields.io/badge/BEAST2-2.7.x-orange.svg)](https://www.beast2.org/)

---

## Overview

Beast2Py is a Python framework for **standardizing, validating, and diagnosing node calibration priors in BEAST2 divergence time estimation**, and generating reproducible BEAST2 analysis configurations. It provides both a command-line interface (CLI) and a Python application programming interface (API), enabling researchers to generate complete BEAST2 XML files from human-readable YAML configurations, automatically detect calibration conflicts, perform prior sensitivity analysis, and produce reproducibility artifacts.

### Core Innovations

> Comparison baseline: BEAUti2 v2.7.8 (BEAST.app package) and beautier v2.6.15.

| Feature | Description |
|---------|-------------|
| **Calibration conflict detection** | Automatic detection of same-node contradictions, nested temporal inconsistencies, and intersecting non-nested monophyly constraints; crown/stem-aware and with explicit `unchecked` pairs, i.e. pairs the static detector cannot put in age order. Prior similarity (`prior_similarity`) is a separate, opt-in descriptive report, not a conflict |
| **Prior sensitivity analysis** | Automatic generation of "prior-only sampling" XMLs to evaluate the marginal impact of calibration priors. The analysis is prior-level only: those XMLs sample the prior, and Beast2Py neither runs nor reads a posterior |
| **Calibration provenance metadata** | Each calibration point records fossil source, reference DOI, and calibration type (`hard`/`soft` bound) |
| **Reproducibility framework** | YAML configuration versioning + analysis fingerprint + LaTeX methods description + Snakemake/Nextflow workflow template generation |

### Feature scope

The feature set is easiest to read in three groups:

- **Parity with beautier:** every feature the R package beautier supports
- **Capabilities beautier lacks:** all 13 entries of beautier's "Missing features/unsupported" list, counted down to the second level (the list has 10 top-level bullets; the *Clock models* bullet contributes its 2 sub-items and the *Tree priors* bullet its 3, so 8 + 2 + 3 = 13): distribution offset, two or more DNA alignments, two or more site/clock/tree models, two or more MRCA priors, shared site/clock/tree models, amino-acid alignments, hyper parameters, relaxed exponential clock, random local clock, Calibrated Yule, coalescent EBSP, Birth Death Skyline Serial, and initialization. Beyond those 13, Beast2Py also adds SYM, TIM and TVM nucleotide models
- **Integrated diagnostics and reproducibility:** seven diagnostic and reproducibility capabilities integrated at the configuration stage. A few of these exist in isolated form elsewhere (e.g., BEAUti2 v2.7+ ships an interactive methods-section viewer and a prior-distribution preview, and `beast -sampleFromPrior` runs prior-only sampling on any existing XML), but no other tool offers them as a single, scriptable, configuration-stage workflow

## Supported Features

- **Sequence data:** FASTA / NEXUS import (nucleotide and amino acid)
- **Substitution models:** JC69, HKY, TN93, GTR, SYM, TIM, TVM + amino acid models (WAG, JTT, Dayhoff, Blosum62, CPREV, MTREV)
- **Site models:** Gamma rate heterogeneity, Invariant sites, Gamma+I
- **Clock models:** Strict clock, UC Relaxed LogNormal (UCLN), UC Relaxed Exponential (UCE), Random Local Clock (RLC)
- **Tree priors:** Yule, CalibratedYule, Birth-Death, Coalescent (Constant/Exponential), Bayesian Skyline, EBSP; BD Skyline Serial (requires the [bdsky](https://github.com/BEAST2-Dev/bdsky) add-on package)
- **Calibration distributions:** Normal, LogNormal, Uniform, Exponential, Gamma, Beta, Laplace, InverseGamma, OneOnX, Poisson, ChiSquare
- **Multi-partition:** Several alignments (or codon-position `FilteredAlignment` subsets of one alignment) with independent or shared site and clock models (`linked_to`). All partitions are assembled on **one linked topology**: the parser refuses `tree: separate` and any per-partition tree id outright, and says why, because unlinked gene trees (`*BEAST` / StarDivergence-style analyses) are not implemented. That single tree has one taxon set, so **every alignment and partition must contain exactly the same taxon names**: a configuration whose alignments disagree is rejected with the missing and unexpected taxa listed, and alignments with different taxon sets belong in separate analyses
- **Multi MRCA priors:** Unlimited calibration points
- **Tip dates:** A `TraitSet` supports serially sampled data (`TipDatesRandomWalker` is emitted whenever the `tip_dates` block is enabled and at least one taxon carries a non-zero date, without needing a `tipsonly` calibration)
- **MCMC:** Standard MCMC + Nested Sampling MCMC (nested sampling requires the [NS](https://github.com/BEAST2-Dev/nested-sampling) add-on package)
- **Initialization:** RandomTree, UPGMA, User Newick
- **Hyperpriors:** Priors on the parameters of a calibration distribution
- **Strict configuration validation:** the parser rejects unknown keys, quoted booleans, ragged or duplicated alignments, mislabelled data types, out-of-domain priors and unidentifiable time scales at parse time, instead of silently applying a default

## Installation

### Prerequisites

- Python 3.10 or higher
- BEAST2 2.7.x. The generated XML targets the BEAST 2.7 `beast.base.*` namespace. Continuous integration validates against a **2.7.7** runtime on which a best-effort step upgrades the `BEAST.base` package to **2.7.8**; if that upgrade fails the job logs a warning and continues on 2.7.7, so a green run does not prove which version was in use (see [Validation](#validation)). Other 2.7.x releases are expected to work but have not been tested. BEAST 2.7.x class files require **JDK 17 or newer**
- JDK 17 or newer, only for the optional BEAST2 live validation (`--beast2-validate` / `validate --beast2`); everything else is pure Python

### Install from PyPI

```bash
pip install beast2py
```

### Install from source

```bash
git clone https://github.com/ZengZichao/Beast2Py.git
cd Beast2Py
pip install -e .
```

### Dependencies

```
pyyaml >= 6.0
biopython >= 1.80
numpy >= 1.20
scipy >= 1.8
matplotlib >= 3.5
defusedxml >= 0.7
```

## Quick Start

### CLI Usage

Every command in the first block below has been run from a clone of the repository
root. After installing — `pip install beast2py` from PyPI, or `pip install -e .` from a
clone — they are available as `beast2py …`; without installing, replace
`beast2py` with `python -m beast2py` (identical behaviour).

```bash
# Generate BEAST2 XML from a YAML configuration
beast2py generate --config examples/config_basic.yaml --output output_basic.xml -v

# Run calibration diagnostics (conflict detection + sensitivity + visualization)
beast2py diagnose --config examples/config_basic.yaml --report report.html --sensitivity --visualize

# Quick mode for a simple single-partition analysis
beast2py quick \
    --alignment examples/primates.fasta \
    --tree-prior yule \
    --subst-model hky \
    --clock-model strict \
    --calibration-yaml examples/calibrations.yaml \
    --chain-length 1000000 \
    --name quick_analysis \
    --output output_quick.xml

# Validate generated XML (structural check; add --beast2 for BEAST2 live validation)
beast2py validate --xml examples/output_basic.xml

# Generate LaTeX methods description
beast2py methods --config examples/config_basic.yaml --output methods.tex

# Generate analysis fingerprint
beast2py fingerprint --config examples/config_basic.yaml --output fingerprint.json

# Generate Snakemake/Nextflow pipeline
beast2py pipeline --config examples/config_basic.yaml --type snakemake --output-dir pipeline

# List all supported models
beast2py list-models
```

Reading prior-only runs back is the one command that needs input you have to
produce first, because the repository ships no BEAST2 log files:

```bash
# 1. Run the prior-only XMLs that `diagnose --sensitivity` wrote, or any XML
beast -sampleFromPrior output_basic.xml
# 2. Summarise the logs: median, 95% HPD, ESS, leave-one-out shift
beast2py prior-summary --trace full.log --reference loo.log --column treeHeight
```

`generate` and `quick` refuse to overwrite an existing `--output` unless `--force`
is given, and they write nothing unless every check that ran has passed
(see [Validation](#validation)). Commands print progress and diagnostics on
standard error and data on standard output, so `beast2py methods > methods.tex`
captures LaTeX only; colour is used only when standard error is a terminal and
`NO_COLOR`/`CLICOLOR=0` are unset.

### API Usage

```python
from beast2py.api import Beast2Py

# Create an API instance
b2p = Beast2Py()

# Generate XML from a YAML config file. When `output` is given, the same
# checks as the CLI run first, and the file is written only if they
# pass; an existing file is refused unless force=True.
xml_str = b2p.generate_xml("examples/config_basic.yaml", output="output_basic.xml")

# Run calibration diagnostics
report = b2p.diagnose("examples/config_basic.yaml", output_dir="diagnostics/", report_path="report.html")
for c in report.conflicts:
    print(f"[{c.severity}] {c.description}")

# Validate generated XML
result = b2p.validate_xml("output_basic.xml")
print(f"Valid: {result.is_valid}")

# Generate LaTeX methods description
methods = b2p.generate_methods("examples/config_basic.yaml", output="methods.tex")

# Generate analysis fingerprint
fingerprint = b2p.generate_fingerprint("examples/config_basic.yaml")
print(f"Analysis fingerprint: {fingerprint}")

# List all supported models
models = b2p.list_models()
print(models["substitution_models"])
```

`generate_xml()`, `quick_generate()` and the all-in-one `generate()` all take
`force=False`; a failed structural or semantic check raises `ValueError` and
leaves the output untouched. When BEAST2 live validation was requested and
BEAST2 cannot be reached, the call raises `Beast2UnavailableError`; when BEAST2
rejects the model it raises `Beast2ValidationError`. `Beast2UnavailableError`
is a subclass of `Beast2ValidationError`, which derives from `RuntimeError`, so
`except Beast2ValidationError` covers both and `except ValueError` keeps meaning
"a Beast2Py check refused this file".

## Documentation

Comprehensive documentation is available in the `docs/` directory:

- **[User Manual](https://github.com/ZengZichao/Beast2Py/blob/main/docs/user_manual_en.md)** — Complete handbook covering installation, the CLI/API, the configuration reference, diagnostics, and troubleshooting
- **[Architecture Guide](https://github.com/ZengZichao/Beast2Py/blob/main/docs/architecture_en.md)** — Detailed description of the layered architecture and module design
- **[Tutorial](https://github.com/ZengZichao/Beast2Py/blob/main/docs/tutorial_en.md)** — Step-by-step tutorial with example configurations
- **[Calibration Guide](https://github.com/ZengZichao/Beast2Py/blob/main/docs/calibration_guide_en.md)** — Guide to specifying calibration priors with provenance metadata
- **[XML Format Guide](https://github.com/ZengZichao/Beast2Py/blob/main/docs/xml_format_en.md)** — Description of the generated BEAST2 XML format
- **[Capability Coverage Matrix](https://github.com/ZengZichao/Beast2Py/blob/main/docs/capability_coverage.md)** — Row-by-row BEAST2 live-validation evidence for the 36 declared model capabilities (English only)

Each manual also carries a **strict validation** section listing every input the parser now rejects and the error message it produces.

## Example Configurations

The `examples/` directory holds **19** complete YAML configurations.
`tests/test_beast2_validation.py` generates XML for all 19 and checks each one
against the real BEAST 2.7.7 `XMLParser`, which parses *and* calls `initAndValidate()`
to initialise the model.
Their actual coverage is:

- **Substitution models:** 9 of the 13 supported models are exemplified — all seven nucleotide models (JC69, HKY, TN93, GTR, SYM, TIM, TVM) plus two of the six amino-acid matrices (WAG, JTT). `dayhoff`, `blosum62`, `cprev` and `mtrev` are supported but have no example
- **Clock models:** all four (strict, UCLN, UCE, RLC)
- **Tree priors:** 7 of the 8 supported priors — `coalescent_constant` has no example of its own
- **Calibration distributions:** 3 of the 11 supported distributions appear (lognormal, uniform, exponential)

| File | Scenario | Tree prior | Substitution model | Clock model | Calibrations | Special features |
|---|---|---|---|---|---|---|
| `config_basic.yaml` | Basic analysis | Yule | HKY+Γ4 | Strict | 1 | explicit `parameter_priors`, provenance; source of `output_basic.*` |
| `config_advanced.yaml` | Advanced multi-calibration | Birth-Death | GTR+Γ4+I / linked site model | UCLN + linked | 3 | codon partitions + site/clock linking + hyperpriors + `diagnostics` block |
| `config_subst_jc69.yaml` | Model comparison, JC69 | Yule | JC69+Γ4 | Strict | 1 | one analysis per candidate model |
| `config_subst_sym.yaml` | Model comparison, SYM | Birth-Death | SYM+Γ4 | UCLN | 2 | `rates` vector + `frequencies.mode: uniform` |
| `config_subst_tim.yaml` | Model comparison, TIM | Yule | TIM+Γ4 | Strict | 1 | named rates + `frequencies.mode: empirical` |
| `config_subst_models.yaml` | Model comparison, TVM | Yule | TVM+Γ4 | Strict | 1 | five named rate parameters |
| `config_aa_model.yaml` | Amino acid model | Birth-Death | WAG+Γ4 | UCLN | 2 | `aminoacid.fasta` + offset lognormal calibrations |
| `config_aa_jtt.yaml` | Amino acid model | Yule | JTT+Γ4+I | Strict | 2 | Gamma+I on protein data |
| `config_tip_dates.yaml` | Tip dates | Birth-Death | HKY | UCLN | 1 | `TraitSet`, `date-backward`, one date per taxon |
| `config_calibrated_yule.yaml` | CalibratedYule | CalibratedYule | HKY+Γ4 | Strict | 3 | `calibration_method` switching: the calibrations become `CalibrationPoint` children of CalibratedYuleModel; the root point is crown, since root + originate is rejected |
| `config_multi_partition.yaml` | Multi-partition | Birth-Death | HKY+Γ4 / GTR+Γ4 | UCLN + linked | 2 | `FilteredAlignment` codon partitioning, clock linking, one linked topology |
| `config_relaxed_clock.yaml` | Relaxed lognormal clock | Birth-Death | GTR+Γ4 | UCLN | 2 | bounded `ucld_mean` / `ucld_stdev` |
| `config_relaxed_exponential.yaml` | Relaxed exponential clock | Yule | GTR+Γ4 | UCE | 2 | UCE relaxed clock |
| `config_rlc.yaml` | Random local clock | Yule | HKY+Γ4 | RLC | 1 | indicator + rate state nodes |
| `config_skyline.yaml` | Bayesian Skyline | Bayesian Skyline | TN93+Γ4 | Strict | 1 | skyline population function |
| `config_coalescent_exponential.yaml` | Coalescent, exponential growth | Coalescent (exponential) | HKY+Γ4 | Strict | 1 | signed `growth_rate` |
| `config_ebsp.yaml` | EBSP | EBSP | HKY+Γ4 | Strict | 1 | Extended Bayesian Skyline Plot (BEAST 2.7 core package) |
| `config_bd_skyline.yaml` | BD Skyline Serial | BD Skyline Serial | HKY+Γ4 | Strict | 1 | requires the [bdsky](https://github.com/BEAST2-Dev/bdsky) add-on package |
| `config_nested_sampling.yaml` | Nested Sampling | Yule | HKY+Γ4 | Strict | 1 | NS MCMC (requires the [NS](https://github.com/BEAST2-Dev/nested-sampling) add-on package) |

In addition, `calibrations.yaml` provides a calibration-only YAML for the `quick` subcommand, and the example alignments `primates.fasta` (12 synthetic taxa × 898 bp) and `aminoacid.fasta` (10 synthetic taxa × 234 aa) are included. All sequences are randomly generated for testing; taxon labels are illustrative.

## Repository Structure

- `beast2py/` — Source code of the Beast2Py Python package (CLI, API, configuration parsing, XML generation, diagnostics, reproducibility, and validation modules)
- `examples/` — 19 example configurations, example alignments (FASTA), and example output artifacts
- `tests/` — Test suite (740 collected tests: 718 unit, semantic and release-integrity tests + 22 BEAST2 integration tests)
- `beast2py/tools/` — Headless BEAST2 validation helper bundled *inside* the package (`Beast2Validator.java` source plus the precompiled `classes/` and `launcher.jar`), shipped as `package-data` by `pyproject.toml`; the repository root keeps only a thin `beast2_validate.sh` wrapper
- `docs/` — User manual, architecture guide, tutorial, calibration guide, and XML format guide (Chinese and English), plus the capability coverage matrix (English only)
- `beast2_validate.sh` — Launcher script for headless BEAST2 validation (needs `BEAST.base.jar` and JDK 17 or newer; it auto-detects `~/.beast/2.7/BEAST.base/*/lib/BEAST.base.jar`, or set `BEAST2_JAR`)
- `pyproject.toml` — Package build and dependency configuration
- `.flake8` — Lint settings shared by local runs and CI, so `flake8 beast2py tests` behaves identically in both
- `.github/workflows/` — `ci.yml` (lint, test matrix, BEAST2 integration, packaging, and the aggregating `ci-gate` check that branch protection requires), `codeql.yml`, `release.yml`
- `.github/validate_workflows.py` — Structural check for the workflow files themselves, run as part of CI
- `CONTRIBUTING.md` — Development setup, the pre-commit checks CI enforces, and the release procedure
- `CHANGELOG.md` — Release history
- `SECURITY.md` — How to report a vulnerability privately

## Validation

`generate` and `quick` run four checks in sequence: a configuration check on the input, then
the three checks that judge the assembled XML. If any check that ran reports a failure, the
command exits non-zero and **writes no output file**. An existing output file needs `--force`,
otherwise it is refused, and the CLI warns when a sibling `.fingerprint.json` /
`.methods.tex` would be left stale. The checks are:

1. **Config check** — the calibration provenance rules and the alignment character validation
   raised while the YAML and FASTA are read. It runs before an XML string exists. A failure
   here prints `[ERROR] Config check failed: Configuration error: …`, exits 1, and never
   reaches the other checks.
2. **Structural check** — XML well-formedness and required elements, id/idref consistency,
   duplicate IDs, initial values inside their bounds, sequence sanity; plus confirmation
   that every estimated parameter carries a `Prior`. The operator invariants — an operator
   for every estimated state node, and none touching a fixed parameter — are enforced one
   step earlier, by the writer that builds the XML.
3. **Semantic check** — temporal consistency between nested clades (root calibrations
   included), same-node contradictions and intersecting non-nested monophyly conflicts; a
   pair that cannot be ordered from clade containment — a crown-calibrated parent against a
   stem-calibrated child — is reported as the status value `unchecked`, not as a pass; prior
   similarity is descriptive and off by default. When there is nothing to compare (fewer
   than two calibration points), the line says `nothing to compare` rather than `passed`.
4. **BEAST2 live validation** (optional, `--beast2-validate`) — the headless BEAST2
   `XMLParser` calls `initAndValidate()` on every object after parsing, so what is checked is
   whether the model can **complete initialisation**, not merely whether it parses.

Each check prints the question it answered (`Config check`, `Structural check`, `Semantic
check`, `BEAST2 live validation`) instead of a number, so a green line cannot be mistaken for
a different check. `diagnose` reports the same conflict detector and exits 0 even when the
report contains an error; pass `--fail-on-conflict` to make an error-severity conflict exit 1.
The full command-by-command exit-code table is in the
[manual](https://github.com/ZengZichao/Beast2Py/blob/main/docs/user_manual_en.md#appendix-a-exit-codes-and-verdicts).

**What validation does not prove:** none of the four checks can tell you whether
the model answers your biological question. A model that BEAST2 happily
initialises may still be the wrong model.

**The semantic check's boundary, stated as a list.** The semantic check reads the YAML, so
it decides things about the *specified marginal priors* and the taxon sets they attach to —
nothing else. It detects: an incompatible or duplicated pair of calibrations on
the same node; a nested pair whose parent prior is wholly younger than its child
prior; a set of monophyly declarations no rooted tree can satisfy; and a
semantically illegal combination (root + originate, tipsonly + originate, an
out-of-support or non-finite distribution parameter). It cannot detect, and a
passing semantic check therefore does not rule out:

1. **distortion of the effective marginal prior** — the tree prior, the
   topological constraints and the remaining calibrations can truncate or reshape
   a specified prior while no structural contradiction exists;
2. **posterior dominance** — deciding it needs the likelihood, i.e. matched
   posterior traces, which Beast2Py neither runs nor reads;
3. **MCMC non-convergence**, poor mixing or an inadequate ESS;
4. **insufficient data to inform a node** — a property of the alignment and the
   model, not of the configuration.

The four distributions these sentences turn on are distinct, and the manuals, the
CLI notice and the HTML report all use the same names for them: a *specified
marginal prior* is what the YAML says; an *effective marginal prior* is what a
node actually samples once the tree prior and the other calibrations act on it,
visible only from a prior-only run; a *joint effective prior* is the simultaneous
distribution of two or more node ages, which needs joint samples rather than a
pile of per-column marginals; a *posterior* is what the likelihood produces, and
Beast2Py produces no estimate of it. Items 1–4 are printed by `generate`, `quick`
and `diagnose` alongside the green semantic-check line and appear in the HTML report, so
the boundary cannot be read out of the output by editing the prose elsewhere.

BEAST2 live validation only runs where BEAST2 and JDK 17 are installed. If you ask for
`--beast2-validate` and BEAST2 cannot be found, generation stops with exit code 2 and
writes nothing, so a CI job that reads only the exit code never treats "BEAST2 missing" as
a pass. `--allow-unvalidated` restores the write-anyway behaviour, in which case the XML
must not be described as BEAST2-verified. The standalone `validate --beast2` refuses the
same way — exit code 2, with `Level 2/2 not run (BEAST2 live validation): …` — and accepts
the same `--allow-unvalidated` opt-in, so one missing runtime is never green in one command
and red in the other. `validate` keeps its own two-level vocabulary and prints the mapping:
Level 1/2 is the structural check and Level 2/2 is BEAST2 live validation.

BEAST2 live validation also does not police add-on package dependencies. `XMLParser` resolves and loads the classes a
file names and never consults an installed add-on's `version.xml`, so an XML that references
`nestedsampling.gss.NS` is resolved, loaded and initialised even when the `MODEL_SELECTION` package that NS
declares as a dependency is absent. That is a property of the parser rather than of any one
environment: the project-local runtime these results were verified on — BEAST 2.7.7 with its
bundled OpenJDK 17.0.3, `BDSKY` 1.5.1, `NS` 1.2.2 and `MODEL_SELECTION` 1.6.2, all under `tools/` —
does have `MODEL_SELECTION` installed, and CI installs the same three add-ons from pinned
archives. A green BEAST2 live validation still does not show that an arbitrary user's add-on
set is complete, so install `MODEL_SELECTION` before running a nested-sampling analysis.

Continuous integration runs BEAST2 live validation against a BEAST2 **2.7.7** runtime on which a best-effort step
upgrades the `BEAST.base` package to **2.7.8**. If the package download fails, the job logs a warning and
continues on 2.7.7, so a green run does not prove which version ran. What has actually been verified is the BEAST 2.7.7 /
2.7.8 band; other 2.7.x releases are untested. The `integration` job prints the version it
resolved, so the exact combination is visible in the run log rather than assumed.

The test suite comprises 740 collected tests (718 unit/semantic/release-integrity + 22 BEAST2
integration). The integration tests generate XML from all 19 example
configurations plus the `quick` path and the committed `output_basic.xml`, and
check each with the real BEAST2 parser and model initialisation. When the
BEAST2 jars or JDK 17 are missing, those tests simply skip instead of failing. Two of those cases additionally require the `BDSKY` and `NS` add-ons; CI installs `BDSKY` 1.5.1, `NS` 1.2.2 and `MODEL_SELECTION` 1.6.2 from pinned archives and fails the job if one is missing, so those two cases run rather than skip there. A local run without the add-on jars still skips them, so `pytest tests -rs` is what shows which integration cases actually executed.

## Reproducibility

Beast2Py generates the following reproducibility artifacts:

- **Analysis fingerprint** — deterministic identifier `B2P-{sha256(config)[:12]}-{version}` (e.g. `B2P-447f05c2ce86-0.3.0`). It contains **no date component**, so the same configuration plus the same alignment data yields the same bytes and the same identifier in any time zone and at any rerun time. Renaming the output file does not change the fingerprint; changing the sequence content, the tree setting, a crown/stem flag, a hyperprior, a parameter prior, a tip date or an operator weight does. `beast2py fingerprint -o` writes ten keys; `generate --fingerprint` adds an eleventh, `xml_digest`, because only that path also assembles the XML
- **Data digest** — besides the identifier, the XML comment carries a separate digest: 16 hex characters over the alignment *content*. The wall-clock generation time appears only in the `.fingerprint.json` sidecar file, never in the XML
- **Report and diagnostic artifacts** — `generate --diagnose` writes `diagnostics/report.html`, the N+1 sensitivity XMLs, their manifest and the calibration density plots next to the output; `diagnose --report` is the standalone entry point for the same report
- **LaTeX methods description** — Publication-ready methods paragraph
- **Snakemake/Nextflow workflow templates** — Reproducible workflow files (templates: review before running on a cluster)
- **Calibration provenance** — Fossil source, reference DOI, and calibration type for each calibration point

## Roadmap

- Support CladeAge-style calibrations (birth-death simulation-based calibration densities mapped to `cladeage.math.distributions.FossilPrior` XML)
- Automatic ESS/HPD parsing of prior-only logs with threshold alerts (Tracer-style ACT/ESS algorithms)
- BEAST2 run orchestration (pybeast-style isolated run directories, seed management, resume snapshots)
- Add automatic BEAST2 version checking
- BEAST2 v2.6.x namespace compatibility
- pirouette-style end-to-end validation (known tree → simulated alignments → injected conflicting calibrations → detector sensitivity check)
- Track the BEAST 3 / LPhy ecosystem transition and adapt accordingly

## Related Tools

Adjacent open-source tools in the BEAST2 ecosystem (see also the BEAST2 blog post "[10+ ways to generate BEAST XML](https://www.beast2.org/2018/03/09/10-ways-to-generate-beast-xml.html)"):

| Tool | Language | Scope |
|---|---|---|
| BEAUti2 (bundled with BEAST2) | Java/JavaFX | Graphical XML editor; v2.7+ includes an interactive methods-section viewer and a prior-distribution preview |
| [beautier](https://github.com/ropensci/beautier) / [babette](https://github.com/ropensci/babette) | R | Programmatic XML generation; the babette suite (beastier runner, mauricer package manager, tracerer ESS/HPD diagnostics) provides an end-to-end R workflow |
| [BEASTling](https://github.com/lmaurits/BEASTling) | Python | INI config → BEAST2 XML (linguistic/CLDF data; includes calibration-vs-monophyly constraint checks) |
| [beast2-xml (acorg)](https://github.com/acorg/beast2-xml) | Python | Command-line XML generator built on BEAUti templates (FASTA/FASTQ input) |
| [BEASTmasteR](https://github.com/nmatzke/BEASTmasteR) | R | NEXUS + Excel workbook → XML for fossil tip-dating / FBD |
| [LPhy](https://github.com/LinguaPhylo/linguaPhylo) / [LPhyBeast](https://github.com/LinguaPhylo/LPhyBeast) | Java | Probabilistic model specification language → BEAST XML (already targeting BEAST 3) |
| [pybeast](https://github.com/Wytamma/pybeast) / [beastiary](https://github.com/Wytamma/beastiary) | Python | BEAST2 run wrapper (run directories/seeds/resume) and live MCMC trace monitoring (ESS/HPD) |

Beast2Py's differentiator is that it integrates the following into a single configuration-stage pipeline: declarative YAML configuration, crown/stem-aware calibration conflict detection (same node, nested time order, intersecting non-nested monophyly, with explicit `unchecked` pairs), an opt-in descriptive prior-similarity report, automated leave-one-out prior-only XML generation, and calibration provenance cards, analysis fingerprint, methods description and pipeline generation.

## Third-party licenses

The compiled classes shipped under `beast2py/tools/classes/beast/pkgmgmt/` come from
[BEAST 2](https://github.com/CompEvol/beast2) v2.7.8 and are licensed under the **GNU LGPL v2.1**; the rest of
this package is MIT. The license text is in `beast2py/tools/LICENSE.BEAST2-LGPL-2.1.txt`, and
`beast2py/tools/NOTICE` records the provenance, the version, whether anything was modified, and how to obtain the full
corresponding source. `beast2py/tools/Beast2Validator.java` ships its source with the package, as LGPL-2.1
requires for that compilation unit.

## License

The package is MIT; the bundled BEAST2 package-management classes are LGPL-2.1 (see `beast2py/tools/NOTICE`). The SPDX identifier is `MIT AND LGPL-2.1-only`. See [LICENSE](https://github.com/ZengZichao/Beast2Py/blob/main/LICENSE) for details.

## Citation

If you use Beast2Py in your research, please cite the software:

> Zeng, Z. (2026). *Beast2Py: A Python framework for reproducible divergence time estimation with automated calibration prior specification, validation, and diagnostics*. Version 0.3.0. Zenodo. https://doi.org/10.5281/zenodo.25448533

Machine-readable citation metadata is available in [CITATION.cff](https://github.com/ZengZichao/Beast2Py/blob/main/CITATION.cff).

The repository is archived on Zenodo. The concept DOI
[10.5281/zenodo.23088756](https://doi.org/10.5281/zenodo.23088756) always resolves to
the latest archived version. Version DOIs are
[10.5281/zenodo.25448533](https://doi.org/10.5281/zenodo.25448533) for v0.3.0,
[10.5281/zenodo.25437499](https://doi.org/10.5281/zenodo.25437499) for v0.2.2,
[10.5281/zenodo.24339566](https://doi.org/10.5281/zenodo.24339566) for v0.2.1,
[10.5281/zenodo.23882583](https://doi.org/10.5281/zenodo.23882583) for v0.2.0,
[10.5281/zenodo.23452749](https://doi.org/10.5281/zenodo.23452749) for v0.1.2 and
[10.5281/zenodo.23088757](https://doi.org/10.5281/zenodo.23088757) for v0.1.1. Every
GitHub release is archived automatically and receives its own version DOI — cite the
concept DOI by default, or the version DOI when you need to pin a version.

## Development

```bash
git clone https://github.com/ZengZichao/Beast2Py.git
cd Beast2Py
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"

flake8 beast2py tests   # settings come from .flake8, same as CI
black --check .
pytest tests -v -rs
```

`main` is protected: the `ci-gate` check has to pass before anything can be merged, so a
pull request with a failing test, lint or packaging step cannot land. See
[CONTRIBUTING.md](https://github.com/ZengZichao/Beast2Py/blob/main/CONTRIBUTING.md) for the full checklist, including how to run the BEAST2
live validation locally and what to do if you change `beast2py/tools/Beast2Validator.java`.
To report a security problem, do not open an issue — see [SECURITY.md](https://github.com/ZengZichao/Beast2Py/blob/main/SECURITY.md).

## Author

**Zichao Zeng (曾子超)**
Email: zengzichao@sjtu.edu.cn
ORCID: [0000-0001-6553-970X](https://orcid.org/0000-0001-6553-970X)
