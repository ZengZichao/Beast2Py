"""Command-line interface for Beast2Py.

Provides subcommands for generating BEAST2 XML, running calibration diagnostics,
validating XML, generating methods descriptions, and creating pipeline files.

Four checks guard a generated file, and each user-visible line names the check
rather than a bare number: the config check (parse-time provenance and
alignment character validation) plus the three generation checks -- structural
checks, calibration conflicts ("semantic check"), and the optional BEAST2 parse
plus model initialisation ("BEAST2 live validation") -- that must all pass
before anything is written. ``generate`` and ``quick`` print the config check
and then the three generation checks; ``validate`` keeps its two-level wording
but names the check each level maps onto, since it reads an XML file and so has
no input question and no configuration to re-run the semantic check against.
The mapping is set out next to the ``GATE_0`` constant.

Usage:
    beast2py generate --config config.yaml --output output.xml
    beast2py diagnose --config config.yaml --report report.html
    beast2py quick --alignment input.fasta --output output.xml
    beast2py validate --xml output.xml
    beast2py methods --config config.yaml --output methods.tex
    beast2py pipeline --config config.yaml --type snakemake
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import List, Optional

from . import __version__
from .config import ConfigError, ConfigParser
from .models import (
    BEASTConfig,
    CalibrationMethod,
    CalibrationPoint,
    ClockModelConfig,
    ClockModelType,
    InitTreeType,
    MCMCConfig,
    Partition,
    RealParameter,
    SiteModelConfig,
    TreePriorType,
)
from .sequence import SequenceReader

# ============================================================================
# Color / formatting helpers
# ============================================================================


class Colors:
    """ANSI color codes for terminal output.

    The codes used to be emitted unconditionally, so redirecting the output to
    a file or a pipe produced escape sequences in the captured text. They are
    now blanked unless *stderr* -- the stream the log lines go to -- is a
    terminal, and ``NO_COLOR`` (per the no-color.org convention: present and
    non-empty) or ``CLICOLOR=0`` disables them as well.
    """

    RED = ""
    GREEN = ""
    YELLOW = ""
    BLUE = ""
    BOLD = ""
    RESET = ""


def _use_color() -> bool:
    """Decide once whether ANSI colour is appropriate for this process.

    Returns:
        True when stderr is a TTY and neither ``NO_COLOR`` nor ``CLICOLOR=0``
        asks for plain text.
    """
    if os.environ.get("NO_COLOR"):
        return False
    if os.environ.get("CLICOLOR") == "0":
        return False
    try:
        return bool(sys.stderr.isatty())
    except (AttributeError, ValueError):  # pragma: no cover - exotic streams
        return False


if _use_color():  # pragma: no branch - one of the two paths is taken once
    Colors.RED = "\033[91m"
    Colors.GREEN = "\033[92m"
    Colors.YELLOW = "\033[93m"
    Colors.BLUE = "\033[94m"
    Colors.BOLD = "\033[1m"
    Colors.RESET = "\033[0m"


def _info(msg: str) -> None:
    """Print an info message to stderr (logs never mix with data output)."""
    print(f"{Colors.BLUE}[INFO]{Colors.RESET} {msg}", file=sys.stderr)


def _success(msg: str) -> None:
    """Print a success message to stderr."""
    print(f"{Colors.GREEN}[OK]{Colors.RESET} {msg}", file=sys.stderr)


def _warn(msg: str) -> None:
    """Print a warning message."""
    print(f"{Colors.YELLOW}[WARN]{Colors.RESET} {msg}", file=sys.stderr)


def _error(msg: str) -> None:
    """Print an error message."""
    print(f"{Colors.RED}[ERROR]{Colors.RESET} {msg}", file=sys.stderr)


def _verbose(msg: str, verbose: bool) -> None:
    """Print a verbose message to stderr if verbose mode is enabled."""
    if verbose:
        print(f"  {Colors.BOLD}[verbose]{Colors.RESET} {msg}", file=sys.stderr)


def _debug_enabled(args: Optional[argparse.Namespace] = None) -> bool:
    """Return True when a full traceback should be printed.

    A traceback is a developer aid, not a user-facing error message: the CLI
    used to print one for every unexpected exception, which buried the one-line
    explanation and made ordinary configuration mistakes look like crashes.
    ``--debug`` (or ``BEAST2PY_DEBUG=1``) restores it on request.

    Args:
        args: Parsed arguments, when available.

    Returns:
        True when debug output was requested.
    """
    if args is not None and getattr(args, "debug", False):
        return True
    value = os.environ.get("BEAST2PY_DEBUG", "")
    return value.strip().lower() not in ("", "0", "false", "no")


# ============================================================================
# Gate vocabulary
# ============================================================================

# Four numbered checks stand between a YAML configuration and an XML file the
# user can hand to BEAST2, and the CLI prints exactly that numbering (audit
# comment LANG-012 asked the printed scheme and the manuscript's scheme to agree):
#
#   Gate 0  parse-time checks on the *input*: the calibration provenance rules
#           and the character validation of the alignment, both raised by
#           ``ConfigParser.parse`` while the YAML and FASTA are read.
#   Gate 1  structural checks on the assembled XML.
#   Gate 2  calibration conflict detection.
#   Gate 3  the optional BEAST2 parse plus model initialisation.
#
# The printed labels name what each check decides instead of printing a bare
# number: "Gate 2/3 passed" is opaque unless the reader already knows the
# scheme, and the two series (0-3 inside a run, 1/2 inside ``validate``) made it
# worse. Internal identifiers keep the Gate numbering -- it is the cheapest way
# to talk about the code -- while everything a user reads says which question
# was answered:
#
#   Gate 0 -> "Config check"            (YAML + alignment, before any XML)
#   Gate 1 -> "Structural check"        (ids, idrefs, priors, operators)
#   Gate 2 -> "Semantic check"          (calibration conflicts)
#   Gate 3 -> "BEAST2 live validation"  (parse + initAndValidate)
#
# ``validate`` keeps its two-level vocabulary because it reads an XML file
# rather than a YAML input and so has no config check to run: its
# well-formedness check lives inside Level 1, and each level names the
# generation check it maps onto.
GATE_0 = "Config check"
GATE_1 = "Structural check"
GATE_2 = "Semantic check"
GATE_3 = "BEAST2 live validation"


def _gate_0_passed(scope: str) -> None:
    """Announce that the parse-time checks ran and found nothing to report.

    ``scope`` names what actually reached a check. A full YAML configuration is
    put through the provenance rules and the alignment character validation by
    ``ConfigParser.parse``; quick mode has no YAML configuration to parse, so it
    reports the calibration provenance rules plus as much of the alignment as
    ``SequenceReader`` itself inspects. Naming which of the two ran keeps the
    green tick honest, the same way the generation gates that follow refuse to
    say "BEAST2 verified" when BEAST2 never ran.

    Args:
        scope: The sentence fragment naming the checks that passed.
    """
    _success(f"{GATE_0} passed: {scope}.")


# ============================================================================
# Subcommand: generate
# ============================================================================


def _validate_and_write(
    xml_str: str,
    output_path: str,
    config: BEASTConfig,
    beast2_validate: bool = False,
    beast2_optional: bool = False,
    beast2_path: str = "beast",
    force: bool = False,
    verbose: bool = False,
) -> int:
    """Run the three generation gates, then write the artifact.

    This helper is where Gates 1 to 3 live. Gate 0 -- the parse-time provenance
    and character validation done by ``ConfigParser.parse`` -- runs in the
    caller, before an XML string exists, and is reported there with the
    ``GATE_0`` label documented above. The four-check scheme, and why the
    denominators below read "/3" while the numbering runs 0 to 3, are both
    documented next to ``GATE_0``.

    The generation gates are, in order:

    1. Beast2Py's own structural checks (ids, idrefs, duplicate ids, sequence
       sanity, prior coverage).
    2. Calibration conflict detection, so a model that contradicts itself is
       not silently emitted.
    3. The optional BEAST2 check, which parses *and* initialises the model
       (``XMLParser`` calls ``initAndValidate`` on every object).

    Nothing is written until every gate that ran has passed, and a failed gate
    returns non-zero. Were the file written before the gates had run,
    ``generate`` would print "BEAST2 validation reported issues" and still exit
    0 with an invalid model on disk, and a pipeline keyed on exit codes would
    record that model as verified. The three outcomes are reported with
    distinct wording so that "[OK] structural checks passed" is never mistaken
    for "BEAST2 can run this analysis".

    Args:
        xml_str: The generated XML.
        output_path: Destination XML path.
        config: Parsed configuration, used for the conflict gate.
        beast2_validate: Whether to invoke the external BEAST2 check.
        beast2_optional: Downgrade an *unavailable* BEAST2 check from a hard
            stop to a warning. Only meaningful with ``beast2_validate``: asking
            for BEAST2 validation and then writing the file because BEAST2
            happens to be missing is a fail-open behaviour, so by default this
            exits 2 and writes nothing.
        beast2_path: BEAST2 executable or validation script.
        force: Overwrite an existing output file.
        verbose: Print per-gate detail.

    Returns:
        ``0`` when everything that ran passed, ``2`` when Gate 3 was asked for
        but BEAST2 could not be reached and ``--allow-unvalidated`` was not
        given, ``3`` when BEAST2 looked at the model and rejected it, and ``1``
        for any other failure. The CLI folds ``3`` into ``1`` (both mean "this
        file was not written and the model is wrong"); the Python API keeps them
        apart so it can raise :class:`~beast2py.api.Beast2ValidationError`
        instead of a generic ``ValueError``.
    """
    out_path = Path(output_path)

    if out_path.exists() and not force:
        _error(
            f"Refusing to overwrite existing file: {out_path}. Pass --force to replace "
            f"it. Silently truncating an output while leaving its sibling .fingerprint.json "
            f"or .methods.tex behind mixes two analyses in one name."
        )
        return 1

    # --- Gate 1: structural checks ---
    from .validator import XMLValidator

    result = XMLValidator.validate(xml_str, config=config)
    if result.errors:
        _error(f"{GATE_1} failed:")
        for err in result.errors:
            _error(f"  {err}")
        return 1
    for warning in result.warnings:
        _warn(f"  {warning}")
    _success(f"{GATE_1} passed: ids, idrefs, priors and operators are consistent.")
    _verbose(f"{GATE_1}: {len(result.errors)} errors, {len(result.warnings)} warnings", verbose)

    # --- Gate 2: structural calibration conflicts ---
    from .diagnostics import ConflictDetector, NOT_DETECTABLE_LABELS

    all_taxa = sorted(
        {
            taxon
            for alignment in getattr(config, "all_alignments", []) or []
            for taxon in alignment.taxa_names
        }
    )
    assessments = ConflictDetector.assess(
        config.calibrations,
        settings=getattr(config, "diagnostics", None),
        all_taxa=all_taxa or None,
    )
    conflicts = [conflict for assessment in assessments for conflict in assessment.conflicts]
    counts = ConflictDetector.summarize(assessments)
    hard = [c for c in conflicts if c.severity == "error"]
    soft = [c for c in conflicts if c.severity == "warning"]
    informational = [c for c in conflicts if c.severity not in ("error", "warning")]
    for conflict in soft:
        _warn(
            f"  [{conflict.conflict_type}] {conflict.calibration_a} <-> "
            f"{conflict.calibration_b}: {conflict.description}"
        )
    for conflict in informational:
        _info(
            f"  [{conflict.conflict_type}] {conflict.calibration_a} <-> "
            f"{conflict.calibration_b}: {conflict.description}"
        )
    if hard:
        _error(f"{GATE_2} failed: {len(hard)} calibration conflict(s):")
        for conflict in hard:
            _error(
                f"  [{conflict.conflict_type}] {conflict.calibration_a} <-> "
                f"{conflict.calibration_b}: {conflict.description}"
            )
            if conflict.recommendation:
                _error(f"    -> {conflict.recommendation}")
        return 1
    if counts["pairs"] == 0:
        # Zero comparisons is neither a pass nor a failure. Printing
        # "Semantic check passed (0 pairs assessed)" gave a green tick to a check that
        # had no work to do, which is the easiest kind of green to over-read.
        _info(
            f"{GATE_2}: nothing to compare ({len(config.calibrations)} calibration "
            f"point(s); the pair rules need at least 2). No structural conflict was "
            f"checked, so this is not a pass."
        )
    else:
        _success(
            f"{GATE_2} passed: no contradictory structural calibration conflicts "
            f"({counts['pairs']} pairs assessed: {counts['checked']} checked, "
            f"{counts['unchecked']} unchecked, {counts['not_applicable']} without an "
            "applicable relation). Unchecked pairs are not passes; prior similarity "
            "is descriptive and does not block this gate."
        )
    # A green static gate is the easiest thing in the pipeline to over-read, so
    # its boundary is printed with it rather than left to the manual.
    _info(
        f"{GATE_2} reads the specified marginal priors and their taxon sets only. "
        "It cannot rule out: " + "; ".join(NOT_DETECTABLE_LABELS) + "."
    )

    from .xml_writer import required_packages

    add_ons = required_packages(xml_str)
    if add_ons:
        _warn(
            "This XML requires BEAST2 add-on package(s): "
            + ", ".join(add_ons)
            + ". Their classes are not part of the core packages, so without them "
            "installed BEAST2 fails at start-up (it does not silently downgrade). "
            "Install them with `beast -pm` / the add-on manager before running."
        )

    # --- Gate 3: BEAST2 parse + initAndValidate (optional) ---
    if beast2_validate:
        import tempfile

        _info(f"{GATE_3}: parsing and initialising the model with BEAST2...")
        out_path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(
            "w", suffix=".xml", dir=str(out_path.parent), delete=False, encoding="utf-8"
        ) as handle:
            handle.write(xml_str)
            probe_path = handle.name
        try:
            success, output, status = XMLValidator.beast2_validation_status(
                probe_path, beast2_path=beast2_path
            )
        finally:
            Path(probe_path).unlink(missing_ok=True)
        if status == "unavailable":
            message = (
                f"{GATE_3} unavailable: no BEAST2 installation was found, so the model was "
                "checked structurally only. Install BEAST2 v2.7.x (or pass --beast2-path, "
                "or set BEAST2_JAR) before treating this XML as BEAST2-verified; pass "
                "--allow-unvalidated to write the file anyway."
            )
            if not beast2_optional:
                _error(message)
                print(output.strip())
                return 2
            _warn(message)
            print(output.strip())
        elif not success:
            _error(f"{GATE_3} failed: BEAST2 rejected the model.")
            print(output.strip())
            # 3, not 1: the API has to be able to tell "BEAST2 said no" from
            # "a Beast2Py check said no", and the CLI folds both into exit 1.
            return 3
        else:
            _success(f"{GATE_3} passed: BEAST2 parsed and initialised the model.")

    # --- All gates that ran have passed: write ---
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(xml_str, encoding="utf-8")
    _success(f"XML written to: {out_path}")
    return 0


def cmd_generate(args: argparse.Namespace) -> int:
    """Generate BEAST2 XML from a YAML configuration file.

    This is the primary command for creating BEAST2 XML files. It reads a
    YAML configuration, assembles the complete XML, optionally runs
    diagnostics, generates a fingerprint, and produces a methods description.

    Four numbered checks are reported, in the scheme documented next to
    ``GATE_0``: parsing the configuration *is* Gate 0 (the provenance rules and
    the character validation of the alignment are raised by ``ConfigParser.parse``
    before any XML exists), and the three generation gates that follow it are run
    by :func:`_validate_and_write`. A Gate 0 failure therefore exits 1 with a
    ``Configuration error`` line labelled as Gate 0 and writes nothing, exactly
    as it did before it had a number.
    """
    verbose = args.verbose
    config_path = args.config

    _info(f"Reading configuration: {config_path}")
    try:
        parser = ConfigParser()
        config = parser.parse(config_path)
    except ConfigError as e:
        _error(f"{GATE_0} failed: Configuration error: {e}")
        return 1
    except FileNotFoundError as e:
        _error(f"File not found: {e}")
        return 1
    _gate_0_passed("calibration provenance and alignment characters")

    # `-o` and `output.file` are two ways to name the same thing. Requiring
    # `-o` reported a missing flag before it reported a broken configuration;
    # falling back to a hard-coded "output.xml" would silently write a file the
    # author never named. Take either, and refuse only when neither exists.
    output_path = args.output or config.metadata.get("output_file")
    if not output_path:
        _error(
            "No output path: pass -o/--output on the command line, or declare "
            "output.file in the configuration. Beast2Py does not invent a file "
            "name, because writing one the author never named is how an "
            "analysis gets mistaken for another."
        )
        return 2

    _verbose(f"Analysis: {config.metadata.get('analysis_name', 'N/A')}", verbose)
    _verbose(f"Partitions: {len(config.partitions)}", verbose)
    _verbose(f"Calibrations: {len(config.calibrations)}", verbose)
    _verbose(f"Tree prior: {config.tree_prior_type.value}", verbose)

    if config.calibrations and config.initialization.tree_type == InitTreeType.UPGMA:
        _warn(
            "UPGMA starting trees have genetic-distance-scale heights, which are "
            "typically far below MRCA calibration ages; BEAST2 may fail to "
            "initialise. Consider initialization.tree_type: random."
        )

    # Generate XML
    _info("Generating BEAST2 XML...")
    from .xml_writer import XMLWriter

    try:
        writer = XMLWriter(config)
        xml_str = writer.generate_xml()
    except ConfigError as e:
        _error(f"{GATE_0} failed: Configuration error: {e}")
        return 1
    except Exception as e:
        # Assembly can fail on something other than a ValueError (a KeyError,
        # a TypeError from an unexpected value, an OSError while reading an
        # input). The boundary used to catch only ValueError, so every other
        # failure escaped to main() and printed a traceback. One readable line
        # -- with the exception type, so the bug is still identifiable -- and
        # the traceback only under --debug.
        _error(f"Model assembly failed: {type(e).__name__}: {e}")
        if _debug_enabled(args):
            import traceback

            traceback.print_exc()
        return 1

    if verbose:
        # Disclose the priors the writer supplied, so a run that relies on them
        # says so instead of leaving them to be found in the XML body.
        supplied = writer.default_priors
        _verbose(
            "Default priors supplied for: "
            + (", ".join(sorted(supplied)) if supplied else "(none)")
            + ". They are also listed in the XML header comment.",
            verbose,
        )

    # Validate, then write only if every gate that ran has passed
    status = _validate_and_write(
        xml_str,
        output_path,
        config,
        beast2_validate=args.beast2_validate,
        beast2_path=args.beast2_path,
        beast2_optional=getattr(args, "allow_unvalidated", False),
        force=getattr(args, "force", False),
        verbose=verbose,
    )
    if status != 0:
        # 3 means "BEAST2 rejected the model"; on the command line that is an
        # ordinary failure (1), and only the Python API distinguishes them.
        return 1 if status == 3 else status

    # Optional: Flag reproducibility siblings that are about to go stale: an overwritten
    # XML with an untouched .fingerprint.json / .methods.tex on disk mixes two
    # analyses under one name.
    if not (args.fingerprint and args.methods):
        for suffix in (".fingerprint.json", ".methods.tex"):
            stale = Path(output_path).with_suffix(suffix)
            if stale.exists():
                _warn(
                    f"{stale} belongs to an earlier run of this output and is not being "
                    f"refreshed. Pass --fingerprint --methods to regenerate it."
                )
    if args.fingerprint:
        _info("Generating analysis fingerprint...")
        from .reproducibility import FingerprintGenerator

        fp_path = str(Path(output_path).with_suffix(".fingerprint.json"))
        # Digest the file as it now sits on disk, so the sidecar describes the
        # artefact BEAST2 will be handed rather than the intent behind it.
        written_xml = Path(output_path).read_text(encoding="utf-8")
        FingerprintGenerator.write_fingerprint_file(config, fp_path, written_xml)
        fingerprint = FingerprintGenerator.generate_fingerprint(config)
        _success(f"Fingerprint: {fingerprint}")
        _success(f"Fingerprint file: {fp_path}")

    # Optional: Methods description
    if args.methods:
        _info("Generating methods description...")
        from .reproducibility import MethodsGenerator

        methods_text = MethodsGenerator.generate_methods(config)
        methods_path = str(Path(output_path).with_suffix(".methods.tex"))
        Path(methods_path).write_text(methods_text, encoding="utf-8")
        _success(f"Methods description: {methods_path}")

    # Optional: Diagnostics
    if args.diagnose:
        _info("Running calibration diagnostics...")
        diagnostics_dir = Path(output_path).parent / "diagnostics"
        # Render the same HTML report `beast2py diagnose` produces, through the
        # same ReportGenerator, so the tutorial's "produce the report" holds.
        # It lands beside the other diagnostics artefacts rather than next to
        # the XML, so `generate --diagnose` and `diagnose --report` cannot
        # overwrite each other's file unless the user points them at one path.
        _run_diagnostics(
            config,
            output_dir=str(diagnostics_dir),
            run_sensitivity=True,
            run_visualization=True,
            report_path=str(diagnostics_dir / "report.html"),
            verbose=verbose,
        )

    _success("Done!")
    return 0


# Public alias: the Python API (beast2py.api) routes its write path through this
# same gate helper, so the CLI and the library cannot disagree about what
# "validated" means (the helper used to cover only the CLI).
validate_and_write = _validate_and_write


# ============================================================================
# Subcommand: diagnose
# ============================================================================


def cmd_diagnose(args: argparse.Namespace) -> int:
    """Run calibration diagnostics on a configuration.

    Detects calibration conflicts, generates sensitivity analysis XMLs,
    creates distribution visualizations, and produces an HTML report.
    This is the core innovation command of Beast2Py.
    """
    verbose = args.verbose
    config_path = args.config

    _info(f"Reading configuration: {config_path}")
    try:
        parser = ConfigParser()
        config = parser.parse(config_path)
    except ConfigError as e:
        _error(f"Configuration error: {e}")
        return 1
    except FileNotFoundError as e:
        _error(f"File not found: {e}")
        return 1

    report_path = args.report
    output_dir = args.sensitivity_xml_dir or str(Path(report_path).parent / "diagnostics")

    has_error = _run_diagnostics(
        config,
        output_dir=output_dir,
        run_sensitivity=args.sensitivity,
        run_visualization=args.visualize,
        report_path=report_path,
        verbose=verbose,
    )

    if has_error and getattr(args, "fail_on_conflict", False):
        # Opt-in: `diagnose` is a reporting command, so its default exit code
        # stays 0 even when it reports an error-severity conflict. CI that wants
        # the report to gate a run passes this flag (exit 1, the same code
        # `generate` uses for a Gate 2 failure; 2 stays reserved for setup
        # errors).
        _error(
            "The semantic check (calibration conflicts) found error-severity conflicts; "
            "--fail-on-conflict turns that into exit code 1."
        )
        return 1

    _success("Diagnostics complete!")
    return 0


def _run_diagnostics(
    config: BEASTConfig,
    output_dir: str,
    run_sensitivity: bool,
    run_visualization: bool,
    report_path: Optional[str] = None,
    verbose: bool = False,
) -> bool:
    """Run the diagnostic workflow and print results.

    Args:
        config: The parsed configuration.
        output_dir: Directory for sensitivity XMLs and plots.
        run_sensitivity: Whether to emit leave-one-out XMLs.
        run_visualization: Whether to draw the distribution plot.
        report_path: Optional HTML report destination.
        verbose: Print per-section detail.

    Returns:
        True when at least one ``severity="error"`` conflict was reported, so
        the caller can decide whether that should be its exit code.
    """
    from .diagnostics import DiagnosticEngine, ReportGenerator, semantic_check_scope_lines

    _info("Running diagnostic engine...")
    report = DiagnosticEngine.run(
        config,
        output_dir=output_dir,
        run_sensitivity=run_sensitivity,
        run_visualization=run_visualization,
    )

    # Print conflicts.  Prior similarity is an informational, descriptive
    # entry; it is not counted as a conflict and never blocks generation.
    from .diagnostics import ConflictDetector

    counts = ConflictDetector.summarize(report.assessments)
    unchecked = [c for c in report.conflicts if c.conflict_type == "unchecked"]
    similarity = [c for c in report.conflicts if c.conflict_type == "prior_similarity"]
    structural = [
        c
        for c in report.conflicts
        if c.severity in ("error", "warning") and c.conflict_type != "unchecked"
    ]
    for c in structural:
        icon = "✗" if c.severity == "error" else "⚠"
        print(f"  {icon} [{c.conflict_type}] {c.calibration_a} ↔ {c.calibration_b}")
        print(f"    {c.description}")
        if c.recommendation:
            print(f"    → {c.recommendation}")
    if not structural and not unchecked:
        _success(
            f"No structural calibration conflicts detected "
            f"({counts['checked']} pairs checked, {counts['not_applicable']} "
            f"without an applicable relation)."
        )
    if unchecked:
        # "Nothing found" and "nothing checked" are different statements, and
        # only the first one deserves a green tick.
        _warn(
            f"{len(unchecked)} calibration pair(s) could NOT be checked "
            f"({', '.join(c.calibration_a + '/' + c.calibration_b for c in unchecked)}): "
            f"an undefined interval, an undecidable crown/stem relation, or a "
            f"non-monophyletic intersection has no comparable structural prediction."
        )
        for c in unchecked:
            print(f"  ○ [unchecked] {c.calibration_a} ↔ {c.calibration_b}")
            print(f"    {c.description}")
    if similarity:
        _info(
            f"{len(similarity)} pair(s) have similar specified marginal priors. "
            "This is descriptive only: independent clades may legitimately share "
            "a similar age prior; it is not evidence of redundancy, is not a "
            "conflict, and does not block the semantic check."
        )
        for c in similarity:
            print(f"  · [prior_similarity] {c.calibration_a} ↔ {c.calibration_b}")
            print(f"    {c.description}")

    # The report is where a reader decides what the green marks mean, so the
    # gate's boundary is stated in full here, not only in the manual.
    for line in semantic_check_scope_lines():
        print(line)

    # Print sensitivity info
    if report.sensitivity_xmls:
        _info(f"Generated {len(report.sensitivity_xmls)} sensitivity analysis XML files:")
        for x in report.sensitivity_xmls:
            print(f"  - {x}")
    # Print visualization info
    if report.visualization_file:
        _success(f"Visualization: {report.visualization_file}")
    if report.visualization_error:
        _warn(report.visualization_error)

    # Generate HTML report
    if report_path:
        _info(f"Generating HTML report: {report_path}")
        ReportGenerator.generate_report(
            config=config,
            conflicts=report.conflicts,
            summaries=report.summaries,
            sensitivity_xmls=report.sensitivity_xmls,
            visualization_file=report.visualization_file,
            output_file=report_path,
            assessments=report.assessments,
        )
        _success(f"Report written to: {report_path}")

    _verbose(f"Summaries: {len(report.summaries)} calibration points", verbose)

    return any(c.severity == "error" for c in report.conflicts)


# ============================================================================
# Subcommand: prior-summary
# ============================================================================


def cmd_prior_summary(args: argparse.Namespace) -> int:
    """Summarise what a prior-only BEAST2 run actually sampled.

    Decoupled from XML generation on purpose: this reads output files, and it
    reports the **effective marginal prior**.  It is not a posterior tool and
    refuses to describe itself as one -- the columns it prints are prior-only
    marginals, and relabelling them is exactly the mistake the terminology in
    the manual is written to prevent.
    """
    from .trace import (
        TraceFormatError,
        combine_traces,
        node_age_column,
        prior_shift,
        read_trace,
        summarise_column,
    )

    def _load(paths):
        traces = []
        for raw in paths:
            try:
                traces.append(
                    read_trace(
                        raw,
                        burn_in=args.burn_in,
                        burn_in_fraction=(
                            None if args.burn_in is not None else args.burn_in_fraction
                        ),
                    )
                )
            except (TraceFormatError, OSError) as error:
                _error(f"cannot read trace {raw}: {error}")
                return None
        try:
            return combine_traces(traces) if len(traces) > 1 else traces[0]
        except TraceFormatError as error:
            _error(str(error))
            return None

    trace = _load(args.trace)
    if trace is None:
        return 2

    columns = list(args.column or [])
    resolved: List[tuple] = []
    for name in columns:
        if name in trace.numeric_columns:
            resolved.append((name, name))
            continue
        try:
            resolved.append((name, node_age_column(trace, name)))
        except TraceFormatError as error:
            _error(str(error))
            return 2
    if not resolved:
        # Default to the columns a calibration sensitivity plot is drawn from:
        # tree height plus every logged node age.  Anything else (posterior and
        # likelihood columns of a prior-only run) would be printed as if it were
        # an estimate when it is a constant.
        defaults = [
            name
            for name in trace.numeric_columns
            if name == "treeHeight"
            or name.startswith("mrca.age(")
            or name.startswith("median.age(")
        ]
        resolved = [(name, name) for name in defaults]
    if not resolved:
        _error(
            "the trace logs no tree height or node-age column, so there is "
            "nothing to summarise; pass --column explicitly"
        )
        return 2

    reference = None
    if args.reference:
        reference = _load(args.reference)
        if reference is None:
            return 2

    #: One row per (scenario, column).  The shift fields appear only with
    #: --reference, so the column order is fixed here rather than taken from the
    #: first row, which would otherwise depend on whether a reference was given.
    header = [
        "scenario",
        "parameter",
        "median",
        "hpd_lower",
        "hpd_upper",
        "ess",
        "n",
        "converged",
        "reference_median",
        "median_shift",
        "reference_hpd_lower",
        "reference_hpd_upper",
        "interval_width_ratio",
    ]
    rows = []
    for requested, actual in resolved:
        summary = summarise_column(trace, actual, ess_minimum=args.ess_min)
        summary.column = requested
        summary.scenario = args.label or ""
        row = {key: value for key, value in summary.as_row().items()}
        if reference is not None:
            try:
                reference_column = (
                    actual
                    if actual in reference.numeric_columns
                    else node_age_column(reference, requested)
                )
            except TraceFormatError as error:
                _error(str(error))
                return 2
            shift = prior_shift(
                reference, trace, [reference_column], scenario_name=args.label or ""
            )[0]
            row.update(
                {
                    "reference_median": shift.reference_median,
                    "median_shift": shift.median_shift,
                    "reference_hpd_lower": shift.reference_lower,
                    "reference_hpd_upper": shift.reference_upper,
                    "interval_width_ratio": shift.interval_width_ratio,
                }
            )
        rows.append(row)

    lines = ["\t".join(header)]
    for row in rows:
        lines.append(
            "\t".join(
                (
                    ""
                    if name not in row or row[name] is None
                    else (f"{row[name]:.6g}" if isinstance(row[name], float) else str(row[name]))
                )
                for name in header
            )
        )
    text = "\n".join(lines)
    if args.out:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out).write_text(text + "\n", encoding="utf-8")
        _success(f"Wrote {len(rows)} row(s) to {args.out}")
    else:
        print(text)

    below = [row for row in rows if row.get("converged") is False]
    if below:
        _warn(
            f"{len(below)} column(s) are below the ESS criterion of "
            f"{args.ess_min:g}: report them as not converged rather than dropping "
            "them (a leave-one-out set that only shows its easy scenarios is a "
            "selected result, not a validation)."
        )
    _info(
        "These are prior-only marginals: they describe the effective marginal "
        "prior the calibration set induces, not a posterior, and they support no "
        "posterior-dominance claim."
    )
    return 0


# ============================================================================
# Subcommand: quick
# ============================================================================


def cmd_quick(args: argparse.Namespace) -> int:
    """Quick mode: generate XML from command-line arguments without a full YAML config.

    Supports single partition + single calibration point scenarios.
    For complex analyses, use the `generate` command with a YAML config file.

    The four-check scheme is the same as in :func:`cmd_generate`, including the
    Gate 0 label and the rule that a parse-time failure exits 1 and writes
    nothing. Quick mode assembles its configuration from arguments instead of
    reading a YAML file, so what Gate 0 covers is slightly different: the
    alignment is checked as far as ``SequenceReader`` takes it, and the
    calibration provenance rules are applied to the ``--calibration-yaml``
    points, which is what the printed Gate 0 line names. The three generation
    gates then run in :func:`_validate_and_write` exactly as they do for a full
    configuration.
    """
    verbose = args.verbose

    # Read alignment
    _info(f"Reading alignment: {args.alignment}")
    try:
        alignment = SequenceReader.read(
            args.alignment,
            format="auto",
            data_type=getattr(args, "data_type", "auto"),
            alignment_id="alignment",
        )
    except FileNotFoundError as e:
        _error(str(e))
        return 1
    except ValueError as e:
        # AlignmentError subclasses ValueError, so header/alphabet problems from
        # the reader land here with a message that already names the record.
        _error(f"{GATE_0} failed: the alignment could not be read: {e}")
        return 1

    _verbose(f"Taxa: {alignment.n_taxa}, Sites: {alignment.n_sites}", verbose)

    # Parse substitution model
    subst_type = args.subst_model.lower()
    if subst_type not in ConfigParser.VALID_SUBSTITUTION_MODELS:
        _error(
            f"Invalid substitution model: '{subst_type}' "
            f"(valid: {', '.join(sorted(ConfigParser.VALID_SUBSTITUTION_MODELS))})"
        )
        return 1
    subst_model = {"type": subst_type}

    # Parse gamma categories
    gamma_cats = args.gamma_categories or 0
    gamma_shape = None
    if gamma_cats > 0:
        gamma_shape = RealParameter(value=0.5, lower=0.0)

    site_model = SiteModelConfig(
        substitution_model=subst_model,
        gamma_categories=gamma_cats,
        gamma_shape=gamma_shape,
    )

    # Parse clock model
    clock_type_str = args.clock_model.lower()
    if clock_type_str not in ConfigParser.VALID_CLOCK_MODELS:
        _error(
            f"Invalid clock model: '{clock_type_str}' "
            f"(valid: {', '.join(sorted(ConfigParser.VALID_CLOCK_MODELS))})"
        )
        return 1
    clock_model = ClockModelConfig(type=ClockModelType(clock_type_str))

    # Build partition
    partition = Partition(
        id="alignment",
        alignment=alignment,
        site_model=site_model,
        clock_model=clock_model,
        tree="shared",
    )

    # Parse tree prior
    tp_type_str = args.tree_prior.lower()
    if tp_type_str not in ConfigParser.VALID_TREE_PRIORS:
        _error(
            f"Invalid tree prior: '{tp_type_str}' "
            f"(valid: {', '.join(sorted(ConfigParser.VALID_TREE_PRIORS))})"
        )
        return 1
    tree_prior_type = TreePriorType(tp_type_str)

    # Parse calibrations from YAML file
    calibrations: List[CalibrationPoint] = []
    if args.calibration_yaml:
        _info(f"Reading calibrations: {args.calibration_yaml}")
        try:
            calibrations = _parse_calibration_yaml(
                args.calibration_yaml, known_taxa=alignment.taxa_names
            )
        except ConfigError as e:
            # The alignment above reports its own problems cleanly; a calibration
            # file the user hand-typed can fail the same way.
            _error(f"{GATE_0} failed: Configuration error: {e}")
            return 1
        _verbose(f"Calibration points: {len(calibrations)}", verbose)

    # Parse MCMC
    mcmc = MCMCConfig(
        chain_length=args.chain_length,
        pre_burnin=args.pre_burnin,
    )
    from .api import _validate_quick_config, _validate_quick_inputs

    try:
        _validate_quick_inputs(mcmc, gamma_cats)
    except ValueError as e:
        _error(f"{GATE_0} failed: {e}")
        return 1

    # Build config
    metadata = {
        "analysis_name": args.name or "quick_analysis",
        "beast2_version": "2.7.8",
        "tool_version": __version__,
        "output_file": args.output,
    }

    config = BEASTConfig(
        metadata=metadata,
        partitions=[partition],
        tree_prior_type=tree_prior_type,
        tree_prior_params={},
        calibrations=calibrations,
        calibration_method=CalibrationMethod.MRCA_PRIOR,
        mcmc=mcmc,
    )
    # The same configuration-level validation the full parser runs, so quick
    # mode cannot accept a calibration the YAML path would reject.
    try:
        _validate_quick_config(config)
    except ConfigError as e:
        _error(f"{GATE_0} failed: Configuration error: {e}")
        return 1

    # Generate XML
    if args.calibration_yaml:
        _gate_0_passed("calibration provenance, and the alignment as far as the reader checks it")
    else:
        _gate_0_passed(
            "the alignment as far as the reader checks it; "
            "no --calibration-yaml was supplied, so no provenance was read"
        )
    _info("Generating BEAST2 XML...")
    from .xml_writer import XMLWriter

    try:
        writer = XMLWriter(config)
        xml_str = writer.generate_xml()
    except ConfigError as e:
        _error(f"{GATE_0} failed: Configuration error: {e}")
        return 1
    except Exception as e:
        # Same boundary as cmd_generate: one readable line, traceback only
        # under --debug / BEAST2PY_DEBUG.
        _error(f"Model assembly failed: {type(e).__name__}: {e}")
        if _debug_enabled(args):
            import traceback

            traceback.print_exc()
        return 1

    status = _validate_and_write(
        xml_str,
        args.output,
        config,
        force=getattr(args, "force", False),
        verbose=verbose,
    )
    if status != 0:
        return 1 if status == 3 else status

    _success("Done!")
    return 0


def _parse_calibration_yaml(yaml_path: str, known_taxa=None) -> List[CalibrationPoint]:
    """Parse a calibration-only YAML file.

    Expected format:
        - name: humanChimpMRCA
          taxa: ["human", "chimp"]
          monophyletic: true
          distribution:
            type: normal
            parameters: {mean: 6.0, sigma: 0.5}

    The parsing is delegated to :meth:`ConfigParser._parse_calibration` so the
    ``--calibration-yaml`` shortcut gets exactly the same checks as a full YAML
    configuration; a separate lenient copy would have accepted ``monophyletic:
    "false"`` (inverted by Python truthiness), an inverted ``uniform`` bound
    and an unknown distribution type, all silently.

    Args:
        yaml_path: Path to the YAML list.
        known_taxa: Taxon names of the analysis, or None to skip membership
            checking.

    Returns:
        List of validated CalibrationPoint objects.

    Raises:
        ConfigError: If the file is missing, is not valid YAML, is not a list,
            or contains an invalid entry.
    """
    import yaml

    try:
        with open(yaml_path, "r", encoding="utf-8") as f:
            raw = yaml.safe_load(f)
    except FileNotFoundError:
        raise ConfigError(f"Calibration file not found: {yaml_path}")
    except yaml.YAMLError as e:
        raise ConfigError(f"Invalid YAML in {yaml_path}: {e}")

    if not isinstance(raw, list):
        raise ConfigError("Calibration YAML must be a list of calibration points")

    parser = ConfigParser()
    errors: List[str] = []
    calibrations: List[CalibrationPoint] = []
    for index, cal_raw in enumerate(raw):
        cal = parser._parse_calibration(
            cal_raw,
            errors,
            set(known_taxa or ()),
            f"calibrations[{index}]",
            check_taxa=known_taxa is not None,
        )
        if cal is not None:
            calibrations.append(cal)
    if errors:
        raise ConfigError("; ".join(errors))
    return calibrations


# ============================================================================
# Subcommand: validate
# ============================================================================


def cmd_validate(args: argparse.Namespace) -> int:
    """Validate a BEAST2 XML file, reporting each level separately.

    Two levels are distinguished on purpose: Beast2Py's structural checks, and
    (optionally) BEAST2 parsing plus model initialisation. "BEAST2 could read
    this file" is not the same statement as "this model is what the user
    specified", and the old wording blurred them.

    Every line also names the gate it corresponds to in the four-check scheme
    documented next to ``GATE_0``, so a validate log and a generate log can be
    read against the same numbering:

    - ``Level 1/2`` is ``Gate 1``, the structural checks. XML well-formedness
      lives inside this level, and with it the closest thing a bare XML file has
      to ``Gate 0``, the parse-time check on an input file. ``validate`` reads
      XML rather than YAML, so it has no provenance question to answer and never
      prints a Gate 0 line.
    - ``Level 2/2`` is ``Gate 3``, the BEAST2 parse plus model initialisation.
      ``Gate 2`` -- calibration conflict detection -- needs the configuration
      that produced the XML, so this command cannot re-run it and says so in the
      --beast2 line rather than implying a full four-gate pass.

    The exit codes are:

    - ``0`` the checks that ran all passed,
    - ``1`` a check ran and failed,
    - ``2`` ``--beast2`` was asked for and the BEAST2 parse gate could not be
      run at all, so BEAST2 never looked at this file.

    That third case is the point of this command's contract. A requested check
    that did not happen is reported as a refusal, never as a pass: a CI job
    running ``validate --beast2`` on a machine without BEAST2 goes red rather
    than quietly green. ``--allow-unvalidated`` downgrades it back to a warning
    for callers that genuinely want structural-only reporting, which is the same
    exemption ``generate`` offers under the same flag name.

    The asymmetry with ``generate`` is deliberate and documented. ``generate``
    writes a file, so it gates: every check it was asked to run must pass before
    anything lands on disk. ``validate`` writes nothing, so it reports: without
    ``--beast2`` it is asking only the structural question, and passing that
    question is a complete and honest answer, so it exits ``0``. What it must not
    do is claim a BEAST2 verdict it never obtained, which is why ``--beast2`` on
    an unreachable BEAST2 installation exits ``2`` in both subcommands: the
    refusal is the same, and only the thing at risk differs.

    Args:
        args: Parsed command-line arguments.

    Returns:
        Process exit code; see above.
    """
    xml_path = args.xml
    _info(f"Validating XML: {xml_path}")

    from .validator import XMLValidator

    # Structural validation
    result = XMLValidator.validate_file(xml_path)

    if result.errors:
        _error(f"Level 1/2 ({GATE_1}) failed with {len(result.errors)} error(s):")
        for err in result.errors:
            _error(f"  {err}")
        if any(err.startswith("XML entity expansion is not allowed") for err in result.errors):
            # A refused XML bomb (or any entity/DTD construct) must not be
            # handed to the Java validator below: its parser is not a sandbox,
            # and running it would bypass the protection this gate exists for.
            _error(
                "Refusing to pass this XML to BEAST2: the safe parser already "
                "rejected it. Remove the DTD/entity constructs and validate again."
            )
            return 1
    else:
        _success(
            f"Level 1/2 passed ({GATE_1}): " "ids, idrefs, priors, bounds and XML well-formedness."
        )

    if result.warnings:
        _warn(f"{len(result.warnings)} warning(s):")
        for w in result.warnings:
            _warn(f"  {w}")

    # BEAST2 validation
    if args.beast2:
        _info(
            f"Level 2/2 ({GATE_3}): running BEAST2 on this file. The semantic check "
            "(calibration conflicts) is not re-checked here: it needs the YAML "
            "configuration that produced the XML."
        )
        beast2_path = args.beast2_path or "beast"
        success, output, status = XMLValidator.beast2_validation_status(xml_path, beast2_path)
        if status == "unavailable":
            message = (
                f"Level 2/2 not run ({GATE_3}): the check could not be started, because no "
                "BEAST2 installation or validator launcher was found. This XML has been "
                "checked structurally only, and has "
                "NOT been verified by BEAST2; install BEAST2 v2.7.x (or pass --beast2-path, "
                "or set BEAST2_JAR), or run again with --allow-unvalidated to accept a "
                "structural-only report. The same refusal makes generate exit 2."
            )
            detail = (output or "").strip()
            if not getattr(args, "allow_unvalidated", False):
                _error(message)
                if detail:
                    # Only the launcher's own English setup diagnostic reaches the
                    # user here: the reason the gate could not start is the whole
                    # report, and a raw JVM stack trace would bury it.
                    _error(f"  reason: {detail.splitlines()[-1]}")
                return 2
            _warn(message)
            if detail:
                print(detail)
        elif success:
            _success(
                f"Level 2/2 passed ({GATE_3}): BEAST2 parsed the XML and initialised "
                "every object (initAndValidate). This is a parse and object-"
                "initialisation check only: it does not guarantee a runnable "
                "finite-density initial state, which BEAST2 only establishes "
                "inside MCMC.run."
            )
        else:
            _error(f"Level 2/2 failed ({GATE_3}): BEAST2 rejected the model:")
            print(output)
            return 1

    return 0 if result.is_valid else 1


# ============================================================================
# Subcommand: methods
# ============================================================================


def cmd_methods(args: argparse.Namespace) -> int:
    """Generate a LaTeX-formatted methods description from a configuration.

    The methods description includes substitution model, clock model, tree prior,
    calibration points, MCMC settings, and the analysis fingerprint.
    """
    config_path = args.config
    _info(f"Reading configuration: {config_path}")

    try:
        parser = ConfigParser()
        config = parser.parse(config_path)
    except ConfigError as e:
        _error(f"Configuration error: {e}")
        return 1
    except FileNotFoundError as e:
        _error(f"File not found: {e}")
        return 1

    _info("Generating methods description...")
    from .reproducibility import MethodsGenerator

    methods_text = MethodsGenerator.generate_methods(config)

    output_path = args.output
    if output_path:
        output_dir = Path(output_path).parent
        output_dir.mkdir(parents=True, exist_ok=True)
        Path(output_path).write_text(methods_text, encoding="utf-8")
        _success(f"Methods description written to: {output_path}")
    else:
        # Print to stdout
        print()
        print(methods_text)
        print()

    return 0


# ============================================================================
# Subcommand: pipeline
# ============================================================================


def cmd_pipeline(args: argparse.Namespace) -> int:
    """Generate Snakemake or Nextflow pipeline files for reproducible analysis.

    The pipeline includes rules for XML generation, BEAST2 execution,
    diagnostics, and methods description generation.
    """
    config_path = args.config
    _info(f"Reading configuration: {config_path}")

    try:
        parser = ConfigParser()
        config = parser.parse(config_path)
    except ConfigError as e:
        _error(f"Configuration error: {e}")
        return 1
    except FileNotFoundError as e:
        _error(f"File not found: {e}")
        return 1

    output_dir = args.output_dir or "."
    os.makedirs(output_dir, exist_ok=True)

    from .reproducibility import PipelineGenerator

    pipeline_type = args.type.lower()

    # `--threads` overrides mcmc.threads in the emitted workflow. Resolve it
    # once, before any file is written, so a bad value cannot leave a half
    # generated pipeline directory behind.
    try:
        n_threads = PipelineGenerator.resolve_threads(getattr(args, "threads", None), config)
    except ValueError as e:
        _error(str(e))
        return 1

    if pipeline_type == "snakemake":
        _info("Generating Snakemake pipeline...")
        snakefile = PipelineGenerator.generate_snakemake(
            config,
            output_dir=output_dir,
            config_file=config_path,
            threads=n_threads,
        )
        _success(f"Snakefile written to: {snakefile}")

    elif pipeline_type == "nextflow":
        _info("Generating Nextflow pipeline...")
        nf_file = PipelineGenerator.generate_nextflow(
            config,
            output_dir=output_dir,
            config_file=config_path,
            threads=n_threads,
        )
        _success(f"Nextflow file written to: {nf_file}")

    elif pipeline_type == "both":
        _info("Generating Snakemake pipeline...")
        snakefile = PipelineGenerator.generate_snakemake(
            config,
            output_dir=output_dir,
            config_file=config_path,
            threads=n_threads,
        )
        _success(f"Snakefile written to: {snakefile}")

        _info("Generating Nextflow pipeline...")
        nf_file = PipelineGenerator.generate_nextflow(
            config,
            output_dir=output_dir,
            config_file=config_path,
            threads=n_threads,
        )
        _success(f"Nextflow file written to: {nf_file}")

    else:
        _error(f"Unknown pipeline type: {pipeline_type}. Use snakemake, nextflow, or both.")
        return 1

    _success("Done!")
    return 0


# ============================================================================
# Subcommand: fingerprint
# ============================================================================


def cmd_fingerprint(args: argparse.Namespace) -> int:
    """Generate an analysis fingerprint for reproducibility tracking.

    The fingerprint is a unique identifier based on the configuration hash,
    tool version, and generation timestamp.
    """
    config_path = args.config
    _info(f"Reading configuration: {config_path}")

    try:
        parser = ConfigParser()
        config = parser.parse(config_path)
    except ConfigError as e:
        _error(f"Configuration error: {e}")
        return 1
    except FileNotFoundError as e:
        _error(f"File not found: {e}")
        return 1

    from .reproducibility import FingerprintGenerator

    fingerprint = FingerprintGenerator.generate_fingerprint(config)
    fp_dict = FingerprintGenerator.generate_fingerprint_dict(config)

    _success(f"Fingerprint: {fingerprint}")
    print()

    if args.verbose:
        for k, v in fp_dict.items():
            print(f"  {k}: {v}")
        print()

    if args.output:
        FingerprintGenerator.write_fingerprint_file(config, args.output)
        _success(f"Fingerprint file written to: {args.output}")

    return 0


# ============================================================================
# Subcommand: list-models
# ============================================================================


def cmd_list_models(args: argparse.Namespace) -> int:
    """List all supported models (substitution, clock, tree prior, distributions)."""
    from .config import ConfigParser

    print(f"\n{Colors.BOLD}Beast2Py v{__version__} — Supported Models{Colors.RESET}\n")

    print(f"{Colors.BOLD}Substitution Models:{Colors.RESET}")
    for m in sorted(ConfigParser.VALID_SUBSTITUTION_MODELS):
        print(f"  - {m}")

    print(f"\n{Colors.BOLD}Clock Models:{Colors.RESET}")
    for m in sorted(ConfigParser.VALID_CLOCK_MODELS):
        print(f"  - {m}")

    print(f"\n{Colors.BOLD}Tree Priors:{Colors.RESET}")
    for m in sorted(ConfigParser.VALID_TREE_PRIORS):
        print(f"  - {m}")

    print(f"\n{Colors.BOLD}Calibration Distributions:{Colors.RESET}")
    for m in sorted(ConfigParser.VALID_DISTRIBUTIONS):
        print(f"  - {m}")

    print(f"\n{Colors.BOLD}Data Types:{Colors.RESET}")
    for m in sorted(ConfigParser.VALID_DATA_TYPES):
        print(f"  - {m}")

    print()
    return 0


# ============================================================================
# Argument parser construction
# ============================================================================


def build_parser() -> argparse.ArgumentParser:
    """Build the main argument parser with all subcommands.

    Returns:
        Configured ArgumentParser.
    """
    parser = argparse.ArgumentParser(
        prog="beast2py",
        description=(
            "Beast2Py: A Python framework for reproducible "
            "divergence time estimation with automated calibration prior "
            "specification, validation, and diagnostics."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  beast2py generate -c config.yaml -o output.xml\n"
            "  beast2py diagnose -c config.yaml --report report.html\n"
            "  beast2py quick -a input.fasta -o output.xml \\\n"
            "      --tree-prior yule --subst-model hky --clock-model strict \\\n"
            "      --calibration-yaml cals.yaml --chain-length 10000000\n"
            "  beast2py validate --xml output.xml\n"
            "  beast2py methods -c config.yaml -o methods.tex\n"
            "  beast2py pipeline -c config.yaml --type snakemake\n"
        ),
    )

    parser.add_argument(
        "-V",
        "--version",
        action="version",
        version=f"Beast2Py v{__version__}",
    )
    parser.add_argument(
        "--debug",
        action="store_true",
        help=(
            "Print a full traceback for unexpected errors (or set BEAST2PY_DEBUG=1). "
            "Without it, an unexpected failure is reported as a single line."
        ),
    )

    subparsers = parser.add_subparsers(
        dest="command",
        title="Available commands",
        metavar="<command>",
    )

    # --- generate ---
    p_gen = subparsers.add_parser(
        "generate",
        help="Generate BEAST2 XML from a YAML configuration file",
        description="Generate BEAST2 XML from a YAML configuration file.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_gen.add_argument("-c", "--config", required=True, help="YAML configuration file path")
    p_gen.add_argument(
        "-o",
        "--output",
        default=None,
        help=(
            "Output XML file path (default: output.file from the configuration). "
            "If neither is given, the command exits 2 instead of inventing a name."
        ),
    )
    p_gen.add_argument(
        "--diagnose",
        action="store_true",
        help="Also run calibration diagnostics",
    )
    p_gen.add_argument(
        "--fingerprint",
        action="store_true",
        help="Generate analysis fingerprint file",
    )
    p_gen.add_argument(
        "--methods",
        action="store_true",
        help="Generate LaTeX methods description",
    )
    p_gen.add_argument(
        "--beast2-validate",
        action="store_true",
        dest="beast2_validate",
        help=f"Run the BEAST2 live validation ({GATE_3}) before writing",
    )
    p_gen.add_argument(
        "--beast2-path",
        default="beast",
        dest="beast2_path",
        help="Path to BEAST2 executable (default: beast)",
    )
    p_gen.add_argument(
        "--allow-unvalidated",
        action="store_true",
        dest="allow_unvalidated",
        help="With --beast2-validate, write the XML even when BEAST2 is not "
        "installed. By default that case exits 2 and writes nothing, so a CI "
        "job cannot turn 'BEAST2 missing' into a green run. The flag of the "
        "same name on the validate subcommand is the identical exemption for "
        "the identical refusal: both stop an unavailable BEAST2 check from "
        "being reported as a pass.",
    )
    p_gen.add_argument(
        "--force",
        action="store_true",
        help="Overwrite the output file if it already exists",
    )
    p_gen.add_argument("-v", "--verbose", action="store_true", help="Verbose output")
    p_gen.set_defaults(func=cmd_generate)

    # --- diagnose ---
    p_diag = subparsers.add_parser(
        "diagnose",
        help="Run calibration diagnostics (conflict detection, sensitivity analysis)",
        description=(
            "Run calibration diagnostics: conflict detection, prior sensitivity "
            "analysis, distribution visualization, and HTML report generation. "
            "This is the core innovation of Beast2Py."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_diag.add_argument("-c", "--config", required=True, help="YAML configuration file path")
    p_diag.add_argument("--report", required=True, help="Output HTML report path")
    p_diag.add_argument(
        "--sensitivity",
        action="store_true",
        help="Generate prior sensitivity analysis XMLs",
    )
    p_diag.add_argument(
        "--visualize",
        action="store_true",
        help="Generate calibration distribution density plots",
    )
    p_diag.add_argument(
        "--sensitivity-xml-dir",
        default=None,
        dest="sensitivity_xml_dir",
        help="Output directory for sensitivity XMLs (default: <report_dir>/diagnostics)",
    )
    p_diag.add_argument(
        "--fail-on-conflict",
        action="store_true",
        dest="fail_on_conflict",
        help=(
            "Exit 1 when an error-severity calibration conflict is reported. Off by "
            "default: `diagnose` is a reporting command, so it exits 0 even when the "
            "report contains an error. Exit code 2 stays reserved for setup errors."
        ),
    )
    p_diag.add_argument("-v", "--verbose", action="store_true", help="Verbose output")
    p_diag.set_defaults(func=cmd_diagnose)

    # --- prior-summary ---
    p_prior = subparsers.add_parser(
        "prior-summary",
        help="Summarise prior-only BEAST2 traces: median, 95%% interval, ESS, leave-one-out shift",
        description=(
            "Read the .log files of BEAST2 runs that sampled from the prior and "
            "report each logged node's median, 95% highest-density interval and "
            "effective sample size; with --reference, also report how far a "
            "leave-one-out scenario moved the effective marginal prior relative "
            "to the full calibration set.\n\n"
            "This is the arithmetic behind the calibration-sensitivity figure, "
            "kept in the package so that a reported number can be recomputed. It "
            "reads traces only: it runs no MCMC, and it reports the effective "
            "marginal prior, never a posterior or posterior dominance.\n\n"
            "Example:\n"
            "  beast2py prior-summary --trace full.log --column treeHeight \\\n"
            "      --column cladeA --burn-in-fraction 0.1 --ess-min 200\n"
            "  beast2py prior-summary --trace loo.log --reference full.log \\\n"
            "      --label without_cladeA --out loo.tsv"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_prior.add_argument(
        "--trace",
        action="append",
        required=True,
        metavar="LOG",
        help="BEAST2 trace log; pass it more than once to pool independent runs "
        "of the same scenario (equal column sets and equal lengths are required)",
    )
    p_prior.add_argument(
        "--reference",
        action="append",
        metavar="LOG",
        help="Trace of the full-calibration run to compare against",
    )
    p_prior.add_argument(
        "--column",
        action="append",
        default=[],
        metavar="NAME",
        help="Column to summarise, by header name or calibration name "
        "(cladeA resolves to mrca.age(cladeA.taxonset)); repeatable. "
        "Default: tree height plus every logged node age",
    )
    p_prior.add_argument("--label", default="", help="Scenario label written into the output rows")
    burn = p_prior.add_mutually_exclusive_group()
    burn.add_argument(
        "--burn-in",
        type=int,
        default=None,
        help="Number of leading samples to discard",
    )
    burn.add_argument(
        "--burn-in-fraction",
        type=float,
        default=0.1,
        help="Fraction of logged samples to discard (default 0.1)",
    )
    p_prior.add_argument(
        "--ess-min",
        type=float,
        default=200.0,
        dest="ess_min",
        help="ESS criterion used only to label a row as not converged (default 200)",
    )
    p_prior.add_argument("--out", default=None, help="Write TSV here instead of stdout")
    p_prior.set_defaults(func=cmd_prior_summary)

    # --- quick ---
    p_quick = subparsers.add_parser(
        "quick",
        help="Quick mode: generate XML from command-line arguments (single partition)",
        description=(
            "Quick mode for single-partition + single-tree-prior analyses. "
            "Calibration points are specified via a separate YAML file. "
            "For complex configurations, use 'generate' with a full YAML config."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_quick.add_argument(
        "-a", "--alignment", required=True, help="Sequence file path (FASTA/NEXUS)"
    )
    p_quick.add_argument("-o", "--output", required=True, help="Output XML file path")
    p_quick.add_argument(
        "--data-type",
        default="auto",
        dest="data_type",
        choices=["auto", "nucleotide", "aminoacid"],
        help=(
            "Sequence type. 'auto' infers it from the residues present, which "
            "is what makes an amino-acid alignment work here at all (default: auto)"
        ),
    )
    p_quick.add_argument(
        "--tree-prior",
        default="yule",
        dest="tree_prior",
        type=str.lower,
        choices=sorted(ConfigParser.VALID_TREE_PRIORS),
        help="Tree prior type (default: yule)",
    )
    p_quick.add_argument(
        "--subst-model",
        default="hky",
        dest="subst_model",
        type=str.lower,
        choices=sorted(ConfigParser.VALID_SUBSTITUTION_MODELS),
        help="Substitution model (default: hky)",
    )
    p_quick.add_argument(
        "--clock-model",
        default="strict",
        dest="clock_model",
        type=str.lower,
        choices=sorted(ConfigParser.VALID_CLOCK_MODELS),
        help="Clock model (default: strict)",
    )
    p_quick.add_argument(
        "--gamma-categories",
        type=int,
        default=0,
        dest="gamma_categories",
        help="Number of gamma rate categories (default: 0 = no gamma)",
    )
    p_quick.add_argument(
        "--calibration-yaml",
        default=None,
        dest="calibration_yaml",
        help="YAML file with calibration points",
    )
    p_quick.add_argument(
        "--chain-length",
        type=int,
        default=10000000,
        dest="chain_length",
        help="MCMC chain length (default: 10000000)",
    )
    p_quick.add_argument(
        "--pre-burnin",
        type=int,
        default=0,
        dest="pre_burnin",
        help="MCMC pre-burnin (default: 0)",
    )
    p_quick.add_argument("--name", default=None, help="Analysis name")
    p_quick.add_argument(
        "--force",
        action="store_true",
        help="Overwrite the output file if it already exists",
    )
    p_quick.add_argument("-v", "--verbose", action="store_true", help="Verbose output")
    p_quick.set_defaults(func=cmd_quick)

    # --- validate ---
    p_val = subparsers.add_parser(
        "validate",
        help="Validate a BEAST2 XML file",
        description=(
            "Validate a BEAST2 XML file for structural correctness and ID "
            "consistency. Without --beast2 only those structural checks run, and "
            "passing them exits 0: this subcommand reports what it checked rather "
            "than gating a write the way generate does. With --beast2 the file is "
            "also parsed and initialised by BEAST2 v2.7.x, and if BEAST2 cannot be "
            "reached the command exits 2 rather than reporting a verdict it never "
            "obtained -- use --allow-unvalidated to accept a structural-only report "
            "in that case. The two levels map onto generate's checks and are printed "
            "with that mapping: Level 1/2 is the structural check, Level 2/2 is "
            "BEAST2 live validation; the semantic check (calibration conflicts) "
            "needs the YAML configuration and is not re-derived from the "
            "XML, and the config check has no counterpart for a "
            "bare XML file because its well-formedness half runs inside Level 1."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_val.add_argument("--xml", required=True, help="XML file to validate")
    p_val.add_argument(
        "--beast2",
        action="store_true",
        help=f"Also run the BEAST2 live validation ({GATE_3}) "
        "(Level 2/2 here, --beast2-validate for generate)",
    )
    p_val.add_argument(
        "--beast2-path",
        default="beast",
        dest="beast2_path",
        help="Path to BEAST2 executable (default: beast)",
    )
    p_val.add_argument(
        "--allow-unvalidated",
        action="store_true",
        dest="allow_unvalidated",
        help="With --beast2, report a structural-only pass as success even when "
        "BEAST2 cannot be reached. By default that case exits 2, so a CI job "
        "cannot turn 'BEAST2 missing' into a green run. This is the same "
        "exemption, under the same flag name, that generate offers for its "
        "BEAST2 live validation: both turn the identical refusal into an "
        "opt-in warning.",
    )
    p_val.set_defaults(func=cmd_validate)

    # --- methods ---
    p_methods = subparsers.add_parser(
        "methods",
        help="Generate a LaTeX methods description",
        description="Generate a LaTeX-formatted methods description from a YAML configuration.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_methods.add_argument("-c", "--config", required=True, help="YAML configuration file path")
    p_methods.add_argument(
        "-o",
        "--output",
        default=None,
        help="Output file path (default: print to stdout)",
    )
    p_methods.set_defaults(func=cmd_methods)

    # --- pipeline ---
    p_pipe = subparsers.add_parser(
        "pipeline",
        help="Generate Snakemake or Nextflow pipeline files",
        description="Generate reproducible pipeline files (Snakemake or Nextflow).",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_pipe.add_argument("-c", "--config", required=True, help="YAML configuration file path")
    p_pipe.add_argument(
        "--type",
        default="snakemake",
        choices=["snakemake", "nextflow", "both"],
        help="Pipeline type (default: snakemake)",
    )
    p_pipe.add_argument(
        "--output-dir",
        default=".",
        dest="output_dir",
        help="Output directory (default: current directory)",
    )
    p_pipe.add_argument(
        "--threads",
        type=int,
        default=None,
        help=(
            "BEAST2 thread count written into the generated workflow as "
            "`beast -threads N`. Overrides mcmc.threads from the YAML; with "
            "neither set the default is 4. Must be a positive integer."
        ),
    )
    p_pipe.set_defaults(func=cmd_pipeline)

    # --- fingerprint ---
    p_fp = subparsers.add_parser(
        "fingerprint",
        help="Generate an analysis fingerprint",
        description="Generate a unique analysis fingerprint for reproducibility tracking.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_fp.add_argument("-c", "--config", required=True, help="YAML configuration file path")
    p_fp.add_argument(
        "-o",
        "--output",
        default=None,
        help="Output JSON file path (default: print to stdout only)",
    )
    p_fp.add_argument("-v", "--verbose", action="store_true", help="Show detailed fingerprint info")
    p_fp.set_defaults(func=cmd_fingerprint)

    # --- list-models ---
    p_lm = subparsers.add_parser(
        "list-models",
        help="List all supported models",
        description=(
            "List all supported substitution models, clock models, "
            "tree priors, and distributions."
        ),
    )
    p_lm.set_defaults(func=cmd_list_models)

    return parser


# ============================================================================
# Main entry point
# ============================================================================


def main(argv: Optional[List[str]] = None) -> int:
    """Main CLI entry point.

    Args:
        argv: Command-line arguments (default: sys.argv[1:]).

    Returns:
        Exit code (0 for success, non-zero for error).
    """
    parser = build_parser()

    if argv is None:
        argv = sys.argv[1:]

    # No command provided. Help goes to stderr and the exit code is 2, the
    # argparse convention for a usage error (it used to print to stdout and
    # exit 0, so `beast2py > /dev/null || echo failed` looked like success).
    if not argv:
        parser.print_help(sys.stderr)
        return 2

    args = parser.parse_args(argv)

    # Dispatch to subcommand handler
    if hasattr(args, "func"):
        try:
            return args.func(args)
        except KeyboardInterrupt:
            _error("Interrupted by user.")
            return 130
        except Exception as e:
            # One readable line by default. A traceback is a developer aid and
            # used to be printed for every unexpected exception, which buried
            # the message; --debug / BEAST2PY_DEBUG=1 restores it.
            _error(f"Unexpected error: {type(e).__name__}: {e}")
            if _debug_enabled(args):
                import traceback

                traceback.print_exc()
            return 1
    else:
        parser.print_help(sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
