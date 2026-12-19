"""Contract tests for the public API surface in :mod:`beast2py.api`.

``api.py`` is the entry point the README recommends, and it had no dedicated
tests: the CLI exercised the same code paths but asserted on printed text, so a
change to what the API *returns* (or which exception it raises) could pass the
suite unnoticed. These tests assert the API directly, and each one compares
against the same source of truth the CLI uses rather than against a second
implementation.
"""

from __future__ import annotations

import os
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from beast2py import api as api_module
from beast2py.api import (
    Beast2Py,
    Beast2UnavailableError,
    Beast2ValidationError,
    diagnose,
    generate_fingerprint,
    generate_methods,
    generate_pipeline,
    generate_xml,
    list_models,
    parse_config,
    quick_generate,
    read_sequence,
    validate_xml,
)
from beast2py.config import ConfigError, ConfigParser
from beast2py.models import BEASTConfig, Sequence
from beast2py.xml_writer import XMLWriter

from .conftest import EXAMPLES_DIR, TEST_FASTA

EXAMPLE_CONFIGS = sorted(EXAMPLES_DIR.glob("config_*.yaml"))


class TestGenerateXMLParity:
    """The API must not be a second implementation of the writer."""

    @pytest.mark.parametrize("config_path", EXAMPLE_CONFIGS, ids=lambda p: p.stem)
    def test_api_and_writer_produce_the_same_bytes(self, config_path: Path):
        """Same input, same file content -- byte for byte.

        The XML embeds a fingerprint comment that deliberately contains no
        timestamp, so "identical" is a fair requirement here; the sidecar
        carries the only non-deterministic field.
        """
        config = ConfigParser().parse(config_path)
        direct = XMLWriter(config).generate_xml()
        assert Beast2Py().generate_xml(str(config_path)) == direct

    def test_writing_to_a_file_matches_the_string(self, tmp_path):
        out = tmp_path / "out.xml"
        text = generate_xml(str(EXAMPLES_DIR / "config_basic.yaml"), output=str(out))
        assert out.read_text(encoding="utf-8") == text

    def test_a_gate_failure_writes_nothing(self, tmp_path):
        """A refused file must not exist on disk.

        Writing first and validating afterwards leaves an XML that never passed
        the gates, which is exactly how an invalid model reaches a cluster.
        """
        broken = tmp_path / "broken.yaml"
        broken.write_text(
            """alignments:
  - {id: a, file: missing.fasta, data_type: nucleotide}
partitions:
  - id: a
    site_model: {substitution_model: {type: hky}}
    clock_model: {type: strict}
    tree: shared
tree_prior: {type: yule}
mcmc: {chain_length: 1000}
output: {file: out.xml}
""",
            encoding="utf-8",
        )
        out = tmp_path / "out.xml"
        with pytest.raises((ConfigError, FileNotFoundError, ValueError)):
            Beast2Py().generate_xml(str(broken), output=str(out))
        assert not out.exists()

    def test_existing_output_requires_force(self, tmp_path):
        out = tmp_path / "out.xml"
        out.write_text("keep me", encoding="utf-8")
        with pytest.raises(ValueError):
            Beast2Py().generate_xml(str(EXAMPLES_DIR / "config_basic.yaml"), output=str(out))
        assert out.read_text(encoding="utf-8") == "keep me"


class TestQuickGenerate:
    def test_quick_mode_writes_a_parseable_xml(self, tmp_path):
        fasta = tmp_path / "test.fasta"
        fasta.write_text(TEST_FASTA, encoding="utf-8")
        out = tmp_path / "quick.xml"
        text = quick_generate(str(fasta), output=str(out), chain_length=1000)
        root = ET.fromstring(text)
        assert root.tag == "beast"
        assert out.is_file()

    def test_an_inferred_data_type_is_used(self, tmp_path):
        """`data_type="auto"` must reach the same detector the CLI uses."""
        fasta = tmp_path / "test.fasta"
        fasta.write_text(TEST_FASTA, encoding="utf-8")
        text = quick_generate(str(fasta), output=str(tmp_path / "q.xml"), chain_length=1000)
        assert "nucleotide" in text.lower()


class TestValidateXML:
    def test_structural_findings_are_returned_not_printed(self):
        config = ConfigParser().parse(EXAMPLES_DIR / "config_basic.yaml")
        xml = XMLWriter(config).generate_xml()
        result = validate_xml(xml)
        assert result.errors == []
        assert hasattr(result, "warnings")

    def test_a_broken_idref_is_reported(self):
        result = validate_xml(
            '<beast version="2.7"><run id="mcmc" spec="MCMC">'
            '<state id="state"><parameter idref="nowhere"/></state></run></beast>'
        )
        assert result.errors, "an unresolvable idref must be an error"


class TestDiagnose:
    def test_diagnose_returns_a_report(self, tmp_path):
        # ``output_dir`` defaults to "diagnostics" relative to the working
        # directory, so the test names it explicitly instead of leaving a
        # diagnostics/ tree in the repository root.
        report = diagnose(
            str(EXAMPLES_DIR / "config_basic.yaml"),
            output_dir=str(tmp_path / "diagnostics"),
            report_path=None,
        )
        assert hasattr(report, "summaries")
        assert hasattr(report, "conflicts")
        assert (tmp_path / "diagnostics").is_dir()

    def test_generate_fingerprint_and_methods_are_strings(self):
        fingerprint = generate_fingerprint(str(EXAMPLES_DIR / "config_basic.yaml"))
        assert fingerprint.startswith("B2P-")
        methods = generate_methods(str(EXAMPLES_DIR / "config_basic.yaml"))
        assert "Divergence times were estimated" in methods
        assert methods.strip(), "methods.tex must not be empty"


class TestPipelineAPI:
    @pytest.mark.parametrize("kind", ["snakemake", "nextflow"])
    def test_each_template_is_written_with_its_inputs(self, tmp_path, kind):
        result = generate_pipeline(
            str(EXAMPLES_DIR / "config_basic.yaml"),
            output_dir=str(tmp_path / kind),
            pipeline_type=kind,
        )
        path = result[0] if isinstance(result, tuple) else result
        assert os.path.isfile(path)
        content = Path(path).read_text(encoding="utf-8")
        assert "primates.fasta" in content or "config_basic.yaml" in content


class TestSmallContracts:
    def test_parse_config_returns_a_config(self):
        assert isinstance(parse_config(str(EXAMPLES_DIR / "config_basic.yaml")), BEASTConfig)

    def test_parse_config_accepts_a_path_object(self):
        assert isinstance(parse_config(EXAMPLES_DIR / "config_basic.yaml"), BEASTConfig)

    def test_list_models_has_the_documented_sections(self):
        models = list_models()
        assert {"substitution_models", "clock_models", "tree_priors"} <= set(models)

    def test_read_sequence_returns_taxon_names_and_data(self):
        alignment = read_sequence(str(EXAMPLES_DIR / "primates.fasta"))
        assert alignment.taxa_names
        assert all(isinstance(s, Sequence) for s in alignment.sequences)
        assert set(alignment.taxa_names) == {s.taxon for s in alignment.sequences}

    def test_public_names_are_exported(self):
        # ``__all__`` keeps the deprecated ``Beast2GateError`` spelling; resolving
        # it necessarily warns, which is the point of the alias and not a failure
        # of this completeness check.
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            for name in api_module.__all__:
                assert hasattr(api_module, name), name

    def test_the_old_exception_name_is_a_deprecated_alias(self):
        """``Beast2GateError`` still resolves to the very same class."""
        import beast2py

        with pytest.warns(DeprecationWarning, match="Beast2GateError is deprecated"):
            from_api = api_module.Beast2GateError
        assert from_api is Beast2ValidationError
        with pytest.warns(DeprecationWarning, match="Beast2GateError is deprecated"):
            from_root = beast2py.Beast2GateError
        assert from_root is Beast2ValidationError

        # The replacement keeps the status contract the CLI switches on.
        assert Beast2ValidationError("x").status == "failed"
        assert Beast2UnavailableError("x").status == "unavailable"
        assert issubclass(Beast2UnavailableError, Beast2ValidationError)


class TestGateExceptions:
    def test_generate_without_beast2_raises_unavailable(self, tmp_path, monkeypatch):
        from beast2py import validator as validator_module

        monkeypatch.setattr(
            validator_module.XMLValidator,
            "beast2_validation_status",
            staticmethod(lambda *a, **k: (False, "SETUP-ERROR: none", "unavailable")),
        )
        with pytest.raises(Beast2UnavailableError):
            Beast2Py().generate(
                str(EXAMPLES_DIR / "config_basic.yaml"),
                output=str(tmp_path / "a.xml"),
                beast2_validate=True,
            )

    def test_allow_unvalidated_records_the_status(self, tmp_path, monkeypatch):
        from beast2py import validator as validator_module

        monkeypatch.setattr(
            validator_module.XMLValidator,
            "beast2_validation_status",
            staticmethod(lambda *a, **k: (False, "SETUP-ERROR: none", "unavailable")),
        )
        result = Beast2Py().generate(
            str(EXAMPLES_DIR / "config_basic.yaml"),
            output=str(tmp_path / "b.xml"),
            beast2_validate=True,
            allow_unvalidated=True,
        )
        assert result["beast2_validation"]["status"] == "unavailable"
        assert (tmp_path / "b.xml").is_file()

    def test_rejection_raises_validation_error(self, tmp_path, monkeypatch):
        from beast2py import validator as validator_module

        monkeypatch.setattr(
            validator_module.XMLValidator,
            "beast2_validation_status",
            staticmethod(lambda *a, **k: (False, "INVALID: x  bad", "failed")),
        )
        with pytest.raises(Beast2ValidationError):
            Beast2Py().generate(
                str(EXAMPLES_DIR / "config_basic.yaml"),
                output=str(tmp_path / "c.xml"),
                beast2_validate=True,
            )
