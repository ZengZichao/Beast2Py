# Contributing to Beast2Py

Thanks for reading this, and thank you if you are opening a pull request. Beast2Py
is used in real phylogenetic studies, so the bar for a change is that it is
correct, tested and honestly described.

## Before you start: this is a one-person project

Beast2Py is maintained by a single researcher. Two practical consequences:

- Responses are slow. Review usually takes days, sometimes weeks, and happens
  around a full-time job. An open PR is not ignored; it is queued.
- Small, well-scoped pull requests are far more likely to land than large ones. A
  focused change can be reviewed carefully; a sweeping refactor cannot, and will
  usually be asked to be split.

To discuss an approach before writing code, open an issue first. It costs little
and avoids a week of work in a direction that cannot be taken.

## Development setup

```bash
git clone https://github.com/ZengZichao/Beast2Py.git
cd Beast2Py
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
python -m pip install --upgrade pip
pip install -e ".[dev]"
```

The `dev` extra installs pytest, pytest-cov, flake8, black, mypy and types-PyYAML, all
pinned to exact versions. The pins are deliberate: these tools determine whether the CI checks
pass, so a silent minor bump must not be able to turn a green build red. Python 3.10
or newer is required. Everything except the optional BEAST2 live validation is
pure Python, so a plain virtualenv is enough. To confirm the install, run
`beast2py --version` and `beast2py list-models`; without the console script,
`python -m beast2py` is equivalent.

## Before you open a pull request

These mirror what CI enforces. `main` is protected, and the `ci-gate` check has to pass
before anything can merge, so a red local run is a red pull request.

1. Formatting and lint — both hard checks in CI.
   `.flake8`, so pass no command-line flags; the 100-column limit used to live only in
   the CI command and could not be reproduced locally.

   ```bash
   black --check .
   flake8 beast2py tests
   ```

2. The test suite. Keep `-rs`, which prints the reason for every skipped test.
   To match CI exactly, add coverage:

   ```bash
   pytest tests/ -v -rs --cov=beast2py
   ```

3. The workflow files, if you touched anything under `.github/workflows/`:

   ```bash
   python .github/validate_workflows.py
   ```

   This catches workflows that are valid YAML but that GitHub will not accept — most
   easily two jobs sharing a display name, which GitHub reports as a run with zero jobs
   under the file's path rather than under the workflow name.

4. Types. `mypy` checks `beast2py/` **and** `tests/` with `check_untyped_defs = true`, and it
   must report zero errors: the ratchet and its `MYPY_BASELINE` constant were removed together
   with the backlog they used to hide. A red run is a red pull request, so fix the types or
   leave the change out:

   ```bash
   mypy
   ```

5. The BEAST2 integration tests, if you have BEAST2 2.7.x and JDK 17 or newer.
   The 21 tests in `tests/test_beast2_validation.py` generate XML for all 19
   example configurations and check it against the real BEAST2 `XMLParser`.
   Without a BEAST2 install they skip rather than fail, so such a run proves
   nothing about BEAST2 live validation:

   ```bash
   pytest tests/test_beast2_validation.py -v -rs
   ```

## Running BEAST2 live validation locally

BEAST2 live validation parses and initialises the generated XML with the real BEAST2 parser. It
needs `BEAST.base.jar` from a BEAST2 2.7.x installation and a JDK 17 or newer;
BEAST 2.7 class files will not load on an older JDK.
`beast2py/beast2_validate.sh` finds the jar in this order:

1. `$BEAST2_JAR`, if that variable is set;
2. the newest `~/.beast/2.7/BEAST.base/*/lib/BEAST.base.jar`;
3. `tools/lib/BEAST.base.jar` or `lib/BEAST.base.jar` next to the script.

A normal BEAST2 install is therefore picked up with no configuration, and an
unusual one is handled by setting the variable explicitly, for example
`export BEAST2_JAR=/path/to/BEAST.base.jar`. The same check is reachable from the
CLI: `--beast2-validate` on `generate` and `quick`, `--beast2` on `validate`.

The script searches a list of candidate JDKs rather than trusting `java` on
`PATH`, because a macOS machine often has a stale Oracle 1.8 shim on `PATH` next
to a perfectly usable unlinked `openjdk@17`. Set `JAVA_HOME` to force a
particular JDK, and `BEAST2_VALIDATE_TRACE=1` to see which `java` was chosen.
Exit codes are 0 (all files valid), 1 (at least one invalid) and 2 (setup error:
jar or JDK missing or too old). If the jar cannot be found, generation stops
with exit code 2 and writes nothing; `--allow-unvalidated` overrides that, but
XML produced that way must not be described as BEAST2-verified. To run the script
alone: `bash beast2py/beast2_validate.sh examples/output_basic.xml`. The
`beast2_validate.sh` at the repository root is a thin wrapper that execs it.

## Important: the validator ships as precompiled bytecode

`beast2py/tools/` contains a Java source file **and committed `.class` files**:

- `beast2py/tools/classes/Beast2Validator.class` — compiled from
  `beast2py/tools/Beast2Validator.java` in this repository
- `beast2py/tools/classes/beast/pkgmgmt/*.class` — compiled from the BEAST 2
  v2.7.8 package-management sources, redistributed unmodified
- `beast2py/tools/launcher.jar` — a thin `Main-Class` wrapper

`beast2py/beast2_validate.sh` runs the committed `Beast2Validator.class` when it
is present, and only falls back to JDK single-file source mode when it is
absent. **If you edit `Beast2Validator.java` and do not recompile and commit the
class file, CI keeps validating with the stale bytecode and your change silently
does nothing.** Those same `.class` files are declared as package data in
`pyproject.toml` and `MANIFEST.in`, so a stale class file also ships in the wheel.
Recompile with a JDK 17+ and the BEAST2 base jar on the class path:

```bash
export BEAST2_JAR=~/.beast/2.7/BEAST.base/2.7.8/lib/BEAST.base.jar
javac -cp "$BEAST2_JAR" -d beast2py/tools/classes beast2py/tools/Beast2Validator.java
```

Then commit `beast2py/tools/classes/Beast2Validator.class` in the same commit as
the source change. A pull request that changes the Java source without the class
file will be sent back. Do not recompile, reformat or replace the
`beast/pkgmgmt/*.class` files: they are verbatim upstream bytecode under
LGPL-2.1, and `beast2py/tools/NOTICE` records their provenance, their unmodified
status and how to obtain the corresponding source.

## Pull request process

- Branch from `main`; do not push to `main`.
- One logical change per pull request. Unrelated cleanups, reformatting and
  behaviour changes in the same PR make it much harder to review.
- Commit messages follow the Conventional Commits style: a type prefix, then a
  short imperative summary, for example
  `fix(calibration): honour lower bound on lognormal offset`.
- Reference the issue in the body with `Closes #<n>`, and fill in the pull
  request template. In particular, paste the `pytest tests/ -rs` summary line
  and state whether the BEAST2 integration job actually ran or skipped.
- Add a test for any behaviour change. A change to XML generation should be
  checked against the real BEAST2 parser when you can run it, not only against a
  golden file.
- Update `CHANGELOG.md` under `## [Unreleased]` for anything a user would notice.

## Documentation standards

### Bilingual source documents

Every English user document has a paired Chinese counterpart: `README.md` and
`README_zh.md`, and every `docs/<topic>_en.md` with `docs/<topic>_zh.md`. A
change to one language without the matching change in the other is incomplete
and will be asked for. `docs/README.md` is the bilingual documentation index;
add or rename documents there and keep its links in sync.

`docs/capability_coverage.md` is deliberately monolingual. It is an evidence
matrix keyed to fixture paths, XML class names and archived BEAST2 live-validation
log names, so translating it would duplicate row numbers rather than add a
reader-facing Chinese document. It is referenced from both READMEs and from the
documentation index, and is exempt from the pairing rule.

### Structure and links

- Each document starts with a single H1 title and a navigation line linking the
  documentation index and the counterpart language.
- Use repository-relative links for files in this repository; reserve absolute
  URLs for external sites and DOIs.
- Put user instructions before reference detail, use simple headings, and keep
  code blocks fenced with the language where applicable.
- Use the current check names — config check, structural check, semantic check
  and BEAST2 live validation — rather than legacy numbered gate labels.
- When documenting a limitation, state it as precisely as the code does: the
  difference between "verified against the BEAST 2.7.7 runtime" and "expected
  to work on other 2.7.x releases", and between a check that ran and one that
  was skipped, is deliberate throughout this project.

### Accuracy and synchronization

Documentation describes the current release. Code and tests are authoritative
when prose disagrees with them, and the prose must be corrected in the same
change. The manuals carry a strict-validation section listing inputs the parser
rejects and the error messages it produces, which `tests/test_release_integrity.py`
checks in part. If you change a rejection message, a documented command or flag,
a version or DOI, or a count of tests or example configurations, update the
documentation in both languages and the relevant tests or metadata in the same
pull request. Run the documentation-sensitive checks before opening a PR:

```bash
pytest tests/test_release_integrity.py tests/test_gate2_boundary.py -q
```

### What does not belong in the repository

Development plans, roadmaps, review reports, fix reports, audit reports,
manuscripts, submission files and response letters are internal working material
and must not be committed to this repository. Keep them outside it. The
repository carries user-facing documentation (`README.md`, `README_zh.md`,
`docs/`), the changelog, and governance files (`CONTRIBUTING.md`, `SECURITY.md`,
`LICENSE`, `CITATION.cff`); it does not carry the process that produced them.
Evidence generated by running checks — BEAST2 logs, coverage output, validation
runs — is archived outside the repository for the same reason; see
`docs/capability_coverage.md`. `.gitignore` ignores common local names for these
internal documents, but every contributor must still verify `git status` and the
staged file list before committing or pushing.

## Licensing

Beast2Py itself is MIT (`LICENSE`), and your contribution is offered under the
same terms. The vendored BEAST2 package-management classes under
`beast2py/tools/` are LGPL-2.1-only, and the package is distributed as
`MIT AND LGPL-2.1-only`. Because of that:

- Do not add GPL-only or otherwise incompatible code.
- Do not add a new third-party binary, jar or `.class` file to the repository or
  the wheel without opening an issue first. New vendored material needs a
  provenance note, a licence decision and updates to `beast2py/tools/NOTICE` and
  `MANIFEST.in`, and that is a conversation, not a pull request.
- Do not copy code from BEAST2 into the MIT-licensed Python modules.

## A green CI run is not proof that the add-on cases ran

The CI workflow has six jobs. `lint` runs black, flake8, mypy and the workflow
validator. The `test` matrix covers ubuntu-latest and macos-latest on Python 3.10, 3.11,
3.12 and 3.13, and one ubuntu/3.12 leg additionally enforces branch coverage
(`--cov-branch --cov-fail-under=79`). An `integration` job installs a real BEAST2 runtime. A `packaging` job builds a
wheel and asserts that the bundled validator, the console entry point and the licence
metadata still work. A `workflow-templates` job installs `snakemake-minimal` and dry-runs the
Snakemake workflow plus the Nextflow template assertions, so a broken template is caught here
rather than by a user. Finally `ci-gate` aggregates those five and is the single check
that branch protection requires on `main`, so that changing the matrix never strands a pull
request waiting on a context name that no longer exists.

In the `integration` job, the two examples that need an add-on package —
`config_bd_skyline.yaml` (BDSKY) and `config_nested_sampling.yaml` (nested sampling) —
are supported by pinned BDSKY 1.5.1, NS 1.2.2 and MODEL_SELECTION 1.6.2 installs. A missing
package fails the job rather than downgrading the case to a skip, so a green run does execute
both. Check the integration log for the package list `beast -version` prints, or reproduce
locally with `pytest tests/test_beast2_validation.py -v -rs`.

Note also that the `integration` job installs a BEAST2 **2.7.7** runtime and then upgrades
only the `BEAST.base` package to 2.7.8. That upgrade is best-effort, so a green run does not
by itself prove 2.7.8 was the version in use. The job prints the version it resolved.

## Cutting a release

Pushing a `v*` tag runs `.github/workflows/release.yml`, which builds the sdist and wheel,
checks them, and attaches them to the GitHub release. Two jobs must pass before the build can publish: `verify`
refuses to proceed if the version strings disagree, and `test` installs a BEAST2 runtime
(the same `.github/actions/setup-beast2` the CI integration job uses), runs the whole suite,
and then fails the release if any BEAST2 live-validation case skipped for want of that runtime,
so the release workflow cannot publish over a failing test or over a green-looking run whose BEAST2
checks never ran. Before tagging, set the version in these four places:

1. `beast2py/__init__.py` — `__version__`, the single source of truth
2. `CITATION.cff` — `version`, and add `date-released`
3. `.zenodo.json` — `version`
4. the git tag itself, `vX.Y.Z`

Then move the `[Unreleased]` section of `CHANGELOG.md` under the new version heading,
commit, and tag:

```bash
git tag -a vX.Y.Z -m "vX.Y.Z"
git push origin main --tags
```

### Archiving a release on Zenodo

Archiving is live: the GitHub integration is enabled and every published release is
archived automatically. The concept DOI is
[10.5281/zenodo.23088756](https://doi.org/10.5281/zenodo.23088756) (it always resolves
to the latest archived version) and each version gets its own version-specific DOI
(v0.1.1 is [10.5281/zenodo.23088757](https://doi.org/10.5281/zenodo.23088757)).
After each release:

1. Confirm the new record appeared on Zenodo (the release job in `release.yml` does
   not wait for it; archiving usually lands within minutes of publishing).
2. Record the new version-specific DOI in `CITATION.cff` under `identifiers`.
3. The DOI badge in `README.md` and `README_zh.md` carries the concept DOI, so it
   needs no per-release update.

The badge and the citation guidance in the READMEs point at the concept DOI; cite the
version-specific DOI only when a version must be pinned.

### Publishing to PyPI

Enabled as of 2026-10-18. The repository is registered on pypi.org as a **trusted
publisher** for the project [`beast2py`](https://pypi.org/project/beast2py/)
(owner `ZengZichao`, repository `Beast2Py`, workflow `release.yml`, environment
`pypi`), and the repository variable `PYPI_PUBLISH` is set to `true`. Every `v*`
tag now builds, attaches to the GitHub release and uploads to PyPI in one run;
0.1.1 was the first PyPI release. To revoke, delete the variable and remove the
publisher entry on pypi.org.

Authentication is Trusted Publishing (OIDC): the job requests a short-lived `id-token`
and PyPI validates it against the trusted-publisher entry above. **No API token is
stored in the repository**, so there is no long-lived secret to rotate or leak.

The publish switch is a variable rather than a token because GitHub rejects an entire workflow
file if `secrets` appears in any `if` expression, at job level or step level. Only
`github`, `needs`, `vars` and `inputs` are available there — a variable keeps the
opt-in visible in the workflow file. The publish action itself
(`pypa/gh-action-pypi-publish`) is pinned to a commit SHA, since it sits on the
release path.

## Security issues

Do not open a public issue for a vulnerability. Follow the disclosure process in
[SECURITY.md](SECURITY.md).
