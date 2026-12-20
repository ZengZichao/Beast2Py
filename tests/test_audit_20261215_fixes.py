"""Regression tests for the 2026-12-15 audit's code-side findings.

Each test names the finding it guards (``AUD-0NN``) so a reader can go from a
failure to the audit note. The file is deliberately separate from the older
``test_review_a_fixes.py``: that file records the previous review, and mixing
two audits in one module makes it impossible to tell which finding a later
deletion belonged to.
"""

from __future__ import annotations

import math
import os
import subprocess
import sys
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

import beast2py
from beast2py.api import (
    Beast2Py,
    Beast2UnavailableError,
    Beast2ValidationError,
    generate_pipeline,
)
from beast2py.config import ConfigError, ConfigParser
from beast2py.diagnostics import ConflictDetector
from beast2py.main import main
from beast2py.model import ModelBuilder, _estimate_calibration_age
from beast2py.models import (
    CalibrationPoint,
    ClockModelConfig,
    ClockModelType,
    DistributionConfig,
    RealParameter,
    default_store_every,
)
from beast2py.reproducibility import FingerprintGenerator, PipelineGenerator
from beast2py.xml_writer import XMLWriter, required_packages

from .conftest import EXAMPLES_DIR, TEST_FASTA, TEST_MULTI_CAL_YAML

# The smallest CalibratedYule configuration that parses: one crown calibration,
# a `calibrated_yule` tree prior and the matching calibration method.
_CYULE_BASE = """
metadata:
  analysis_name: "cyule"
alignments:
  - id: "alignment"
    file: "test.fasta"
    data_type: "nucleotide"
partitions:
  - id: "alignment"
    site_model:
      substitution_model:
        type: "hky"
    clock_model:
      type: "strict"
    tree: "shared"
tree_prior:
  type: "calibrated_yule"
calibration_method: "calibrated_yule"
calibrations:
  - name: "calA"
    taxa: ["taxonA", "taxonB"]
    monophyletic: true
    distribution:
      type: "normal"
      parameters: {mean: 5.0, sigma: 0.5}
mcmc:
  chain_length: 10000
output:
  file: "out.xml"
"""


def _write_config(tmp_path: Path, text: str, name: str = "config.yaml") -> Path:
    """Write a configuration and its alignment into ``tmp_path``.

    Args:
        tmp_path: Temporary directory.
        text: YAML body.
        name: File name for the configuration.

    Returns:
        The configuration path.
    """
    (tmp_path / "test.fasta").write_text(TEST_FASTA, encoding="utf-8")
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def _cyule(tmp_path: Path, *, calibration: str, extra: str = "") -> Path:
    """Write a CalibratedYule configuration with one replaced calibration block.

    Args:
        tmp_path: Temporary directory.
        calibration: YAML body of the ``calibrations`` list item.
        extra: Extra top-level YAML appended to the document.

    Returns:
        The configuration path.
    """
    text = _CYULE_BASE.replace(
        """  - name: "calA"
    taxa: ["taxonA", "taxonB"]
    monophyletic: true
    distribution:
      type: "normal"
      parameters: {mean: 5.0, sigma: 0.5}""",
        calibration,
    )
    return _write_config(tmp_path, text + extra)


# ---------------------------------------------------------------------------
# AUD-004/006/007/008/009: CalibratedYule used to accept settings it cannot
# express, and then either failed inside BEAST2 or silently ignored the flag.
# ---------------------------------------------------------------------------


class TestCalibratedYuleCapabilities:
    def test_a_single_crown_calibration_is_accepted(self, tmp_path):
        """The control: the capability checks must not reject valid input."""
        path = _cyule(
            tmp_path,
            calibration="""  - name: "calA"
    taxa: ["taxonA", "taxonB"]
    monophyletic: true
    distribution:
      type: "normal"
      parameters: {mean: 5.0, sigma: 0.5}""",
        )
        config = ConfigParser().parse(path)
        assert len(config.calibrations) == 1

    def test_no_calibration_is_rejected(self, tmp_path):
        """CalibratedYuleInitialTree requires a calibration input (AUD-008)."""
        text = _CYULE_BASE.replace(
            """calibrations:
  - name: "calA"
    taxa: ["taxonA", "taxonB"]
    monophyletic: true
    distribution:
      type: "normal"
      parameters: {mean: 5.0, sigma: 0.5}""",
            "calibrations: []",
        )
        with pytest.raises(ConfigError, match="at least one calibration point"):
            ConfigParser().parse(_write_config(tmp_path, text))

    def test_tipsonly_is_rejected(self, tmp_path):
        """CalibrationPoint has no tipsonly input; the flag used to be dropped."""
        path = _cyule(
            tmp_path,
            calibration="""  - name: "calA"
    taxa: ["taxonA", "taxonB"]
    monophyletic: true
    tipsonly: true
    distribution:
      type: "normal"
      parameters: {mean: 5.0, sigma: 0.5}""",
        )
        with pytest.raises(ConfigError, match="tipsonly"):
            ConfigParser().parse(path)

    def test_non_monophyletic_is_rejected(self, tmp_path):
        """A soft calibration would be hardened into a hard constraint."""
        path = _cyule(
            tmp_path,
            calibration="""  - name: "calA"
    taxa: ["taxonA", "taxonB"]
    monophyletic: false
    distribution:
      type: "normal"
      parameters: {mean: 5.0, sigma: 0.5}""",
        )
        with pytest.raises(ConfigError, match="monophyletic"):
            ConfigParser().parse(path)

    def test_a_stem_calibration_among_several_is_rejected(self, tmp_path):
        """CalibratedYuleModel raises for a stem plus any second point (AUD-006)."""
        path = _cyule(
            tmp_path,
            calibration="""  - name: "calA"
    taxa: ["taxonA", "taxonB"]
    monophyletic: true
    use_originate: true
    distribution:
      type: "normal"
      parameters: {mean: 5.0, sigma: 0.5}
  - name: "rootCal"
    taxa: null
    monophyletic: true
    distribution:
      type: "normal"
      parameters: {mean: 20.0, sigma: 1.0}""",
        )
        with pytest.raises(ConfigError, match="single calibration"):
            ConfigParser().parse(path)

    def test_tip_dates_are_rejected(self, tmp_path):
        """CalibratedYuleInitialTree overwrites the tip heights (AUD-009)."""
        path = _cyule(
            tmp_path,
            calibration="""  - name: "calA"
    taxa: ["taxonA", "taxonB"]
    monophyletic: true
    distribution:
      type: "normal"
      parameters: {mean: 5.0, sigma: 0.5}""",
            extra="""
tip_dates:
  enabled: true
  trait_name: "date-backward"
  units: "year"
""",
        )
        with pytest.raises(ConfigError, match="tip_dates"):
            ConfigParser().parse(path)


# ---------------------------------------------------------------------------
# AUD-001: CalibrationPoint's input is `parentOf`, not `forParent`.
# ---------------------------------------------------------------------------


class TestStemCalibrationReachesBeast2:
    def test_calibrated_yule_emits_parentOf(self, tmp_path):
        path = _cyule(
            tmp_path,
            calibration="""  - name: "calA"
    taxa: ["taxonA", "taxonB"]
    monophyletic: true
    use_originate: true
    distribution:
      type: "normal"
      parameters: {mean: 5.0, sigma: 0.5}""",
        )
        xml = XMLWriter(ConfigParser().parse(path)).generate_xml()
        assert 'parentOf="true"' in xml
        assert "forParent" not in xml


# ---------------------------------------------------------------------------
# AUD-002: the temporal-impossibility test must be one-sided.
# ---------------------------------------------------------------------------


class TestTemporalImpossibility:
    @staticmethod
    def _pair(parent_bounds, child_bounds):
        parent = CalibrationPoint(
            name="parent",
            taxa=["A", "B"],
            monophyletic=True,
            distribution=DistributionConfig(
                type="uniform",
                parameters={"lower": parent_bounds[0], "upper": parent_bounds[1]},
            ),
        )
        child = CalibrationPoint(
            name="child",
            taxa=["A"],
            monophyletic=True,
            distribution=DistributionConfig(
                type="uniform",
                parameters={"lower": child_bounds[0], "upper": child_bounds[1]},
            ),
        )
        return parent, child

    def test_a_nested_child_inside_the_parent_window_is_not_an_error(self):
        """The regression: [20, 30] parent with a [5, 7] child is perfectly valid.

        The old test was symmetric (``min(upper) <= max(lower)``), so every
        overlapping pair -- including this one, where the parent is older
        everywhere -- was reported as temporally impossible.
        """
        parent, child = self._pair((20.0, 30.0), (5.0, 7.0))
        conflicts = ConflictDetector.detect_conflicts([parent, child], all_taxa=["A", "B"])
        assert not [c for c in conflicts if c.conflict_type == "temporal"], conflicts

    def test_a_genuinely_impossible_pair_is_still_an_error(self):
        """Non-vacuity: parent [0, 10] with child [20, 30] cannot be ordered."""
        parent, child = self._pair((0.0, 10.0), (20.0, 30.0))
        conflicts = ConflictDetector.detect_conflicts([parent, child], all_taxa=["A", "B"])
        assert [c for c in conflicts if c.conflict_type == "temporal"], conflicts

    def test_touching_supports_are_an_error(self):
        """The zero-measure case (parent upper == child lower) stays an error."""
        parent, child = self._pair((0.0, 10.0), (10.0, 20.0))
        conflicts = ConflictDetector.detect_conflicts([parent, child], all_taxa=["A", "B"])
        assert [c for c in conflicts if c.conflict_type == "temporal"], conflicts


# ---------------------------------------------------------------------------
# AUD-003: every partition must share one taxon space.
# ---------------------------------------------------------------------------


class TestSharedTaxonSpace:
    @staticmethod
    def _config(*, second_alignment: bool = True, second_partition: bool = True) -> str:
        alignments = "  - {id: a, file: a.fasta, data_type: nucleotide}\n"
        if second_alignment:
            alignments += "  - {id: b, file: b.fasta, data_type: nucleotide}\n"
        partitions = (
            "  - id: a\n"
            "    site_model: {substitution_model: {type: hky}}\n"
            "    clock_model: {type: strict}\n"
            "    tree: shared\n"
        )
        if second_partition:
            partitions += (
                "  - id: b\n"
                "    site_model: {substitution_model: {type: hky}}\n"
                "    clock_model: {type: strict}\n"
                "    tree: shared\n"
            )
        return (
            f"alignments:\n{alignments}"
            f"partitions:\n{partitions}"
            "tree_prior: {type: yule}\n"
            "mcmc: {chain_length: 10000}\n"
            "output: {file: out.xml}\n"
        )

    def _write(self, tmp_path, first: str, second: str, **kwargs):
        (tmp_path / "a.fasta").write_text(first, encoding="utf-8")
        (tmp_path / "b.fasta").write_text(second, encoding="utf-8")
        path = tmp_path / "config.yaml"
        path.write_text(self._config(**kwargs), encoding="utf-8")
        return path

    def test_partitions_with_different_taxa_are_rejected(self, tmp_path):
        path = self._write(
            tmp_path,
            TEST_FASTA,
            ">taxonX\nACGTACGTACGTACGT\n>taxonY\nACGTACGTACGTACGA\n",
        )
        with pytest.raises(ConfigError, match="share a taxon set"):
            ConfigParser().parse(path)

    def test_the_same_taxa_in_a_different_order_is_accepted(self, tmp_path):
        reordered = """>taxonD
ACGAACGTACGTAAGTTTTGCAAGGCATCGATCGGA
>taxonB
ACGTACGTACGTAAGTTTTGCAAGGCATCGATCGGA
>taxonA
ACGTACGTACGTACGTTTTGCAAGGCATCGATCGGG
>taxonC
ACGAACGTACGTAAGTTTTGCAAGGCATCGATCGGG
"""
        config = ConfigParser().parse(self._write(tmp_path, TEST_FASTA, reordered))
        root = ET.fromstring(XMLWriter(config).generate_xml())
        tree_taxonset = next(
            e for e in root.iter() if e.tag == "taxonset" and e.get("id") == "tree.taxonset"
        )
        assert {child.get("id") for child in tree_taxonset} == {
            "taxonA",
            "taxonB",
            "taxonC",
            "taxonD",
        }
        assert not [child for child in tree_taxonset if child.get("idref")]

    def test_missing_taxa_are_named_in_the_error(self, tmp_path):
        short = TEST_FASTA.replace(">taxonD\nACGAACGTACGTAAGTTTTGCAAGGCATCGATCGGA\n", "")
        path = self._write(tmp_path, TEST_FASTA, short)
        with pytest.raises(ConfigError) as excinfo:
            ConfigParser().parse(path)
        message = str(excinfo.value)
        assert "share a taxon set" in message
        assert "missing taxonD" in message
        assert "one shared tree" in message

    def test_extra_taxa_are_named_in_the_error(self, tmp_path):
        extra = TEST_FASTA + ">taxonE\nACGTACGTACGTAAGTTTTGCAAGGCATCGATCGGG\n"
        path = self._write(tmp_path, TEST_FASTA, extra)
        with pytest.raises(ConfigError) as excinfo:
            ConfigParser().parse(path)
        message = str(excinfo.value)
        assert "share a taxon set" in message
        assert "unexpected taxonE" in message
        assert "one shared tree" in message

    def test_an_unpartitioned_alignment_is_checked_too(self, tmp_path):
        path = self._write(
            tmp_path,
            TEST_FASTA,
            ">taxonX\nACGTACGTACGTACGT\n>taxonY\nACGTACGTACGTACGA\n",
            second_partition=False,
        )
        with pytest.raises(ConfigError, match="alignment 'b'.*missing taxonA"):
            ConfigParser().parse(path)


# ---------------------------------------------------------------------------
# AUD-005/010/017: clock-model XML the review found wrong or crashing.
# ---------------------------------------------------------------------------


class TestClockModelXML:
    def test_rlc_estimates_the_mean_rate(self):
        """RandomLocalClockModel's clock.rate used to be pinned to a constant."""
        cm = ClockModelConfig(type=ClockModelType.RLC)
        elem, state_nodes = ModelBuilder.build_clock_model("alignment", cm, "tree", 4)
        assert "clock.rate" in [child.get("name") for child in elem.findall("parameter")]
        assert any("clockRate" in node[0] for node in state_nodes), state_nodes

    def test_ucln_multiplier_has_mean_one(self):
        """M=1.0 in log space is a mean of e, which BEAST2 warns about."""
        cm = ClockModelConfig(
            type=ClockModelType.UCLN,
            ucld_mean=RealParameter(value=1.0),
            ucld_stdev=RealParameter(value=0.3),
        )
        elem, _ = ModelBuilder.build_clock_model("alignment", cm, "tree", 4)
        assert elem.get("normalize") is None
        distr = elem.find("distr")
        assert distr is not None
        assert distr.get("meanInRealSpace") == "true"
        m_value = next(p for p in distr.findall("parameter") if p.get("name") == "M")
        assert m_value.get("estimate") == "false", (
            "M is a constant that is never in the state or moved by an operator; "
            "leaving estimate=true described a sampled parameter that does not exist"
        )

    def test_a_fixed_stdev_without_an_upper_bound_does_not_crash(self):
        """format_number(None) raised TypeError for a fixed, unbounded S (AUD-017)."""
        cm = ClockModelConfig(
            type=ClockModelType.UCLN,
            ucld_mean=RealParameter(value=1.0),
            ucld_stdev=RealParameter(value=0.3, lower=0.0, estimate=False),
        )
        elem, _ = ModelBuilder.build_clock_model("alignment", cm, "tree", 4)
        distr = elem.find("distr")
        assert distr is not None
        s_value = next(p for p in distr.findall("parameter") if p.get("name") == "S")
        assert s_value.get("estimate") == "false"
        assert s_value.get("upper") is None


# ---------------------------------------------------------------------------
# AUD-011: the starting root height must come from the age scale, not from a
# location parameter read as an age in Ma.
# ---------------------------------------------------------------------------


class TestStartingRootHeight:
    def test_lognormal_start_is_above_the_median(self):
        dist = DistributionConfig(type="lognormal", parameters={"M": 3.0, "S": 1.0})
        age = _estimate_calibration_age(dist)
        assert age > 20.0, "e^3 ~ 20 Ma is the median; the start must be older"
        assert age <= 5.0 * 20.09 * 1.01, "the heavy tail is capped"

    def test_beta_with_offset_uses_its_support(self):
        dist = DistributionConfig(type="beta", parameters={"alpha": 2.0, "beta": 2.0}, offset=10.0)
        assert _estimate_calibration_age(dist) > 10.0

    def test_a_missing_distribution_is_zero(self):
        assert _estimate_calibration_age(None) == 0.0


# ---------------------------------------------------------------------------
# AUD-012/030: the fingerprint must identify the analysis only.
# ---------------------------------------------------------------------------


class TestFingerprintCanonicality:
    @staticmethod
    def _hash(tmp_path: Path, body: str) -> str:
        (tmp_path / "test.fasta").write_text(TEST_FASTA, encoding="utf-8")
        path = tmp_path / "config.yaml"
        path.write_text(TEST_MULTI_CAL_YAML.replace('type: "hky"', body), encoding="utf-8")
        return FingerprintGenerator.config_hash(ConfigParser().parse(path))

    def test_model_name_case_does_not_change_the_digest(self, tmp_path):
        lower = self._hash(tmp_path, 'type: "hky"')
        upper = self._hash(tmp_path, 'type: "HKY"')
        assert lower == upper

    def test_numeric_spelling_does_not_change_the_digest(self, tmp_path):
        as_float = self._hash(tmp_path, 'type: "hky"')
        config_path = _write_config(
            tmp_path,
            TEST_MULTI_CAL_YAML.replace(
                "parameters: {mean: 5.0, sigma: 0.5}",
                "parameters: {mean: 5, sigma: 0.5}",
            ),
        )
        assert FingerprintGenerator.config_hash(ConfigParser().parse(config_path)) == as_float

    def test_embed_fingerprint_switch_does_not_change_the_digest(self, tmp_path):
        enabled = _write_config(tmp_path, TEST_MULTI_CAL_YAML + "  embed_fingerprint: true\n")
        disabled = _write_config(
            tmp_path, TEST_MULTI_CAL_YAML + "  embed_fingerprint: false\n", "off.yaml"
        )
        assert FingerprintGenerator.config_hash(
            ConfigParser().parse(enabled)
        ) == FingerprintGenerator.config_hash(ConfigParser().parse(disabled))

    def test_the_yaml_cannot_choose_the_version_suffix(self, tmp_path):
        """A declared tool_version used to rewrite both suffix and digest (AUD-030)."""
        honest = _write_config(
            tmp_path,
            TEST_MULTI_CAL_YAML.replace(
                'analysis_description: "Test with multiple calibrations"',
                f'analysis_description: "x"\n  tool_version: "{beast2py.__version__}"',
            ),
        )
        forged = _write_config(
            tmp_path,
            TEST_MULTI_CAL_YAML.replace(
                'analysis_description: "Test with multiple calibrations"',
                'analysis_description: "x"\n  tool_version: "9.9.9"',
            ),
            "forged.yaml",
        )
        honest_cfg = ConfigParser().parse(honest)
        forged_cfg = ConfigParser().parse(forged)
        assert FingerprintGenerator.generate_fingerprint(
            honest_cfg
        ) == FingerprintGenerator.generate_fingerprint(forged_cfg)
        assert beast2py.__version__ in FingerprintGenerator.generate_fingerprint(forged_cfg)
        sidecar = FingerprintGenerator.generate_fingerprint_dict(forged_cfg)
        assert sidecar["tool_version"] == beast2py.__version__
        assert sidecar["declared_tool_version"] == "9.9.9"


# ---------------------------------------------------------------------------
# AUD-013: storeEvery counts generations.
# ---------------------------------------------------------------------------


class TestStoreEvery:
    def test_the_default_is_ten_checkpoints(self):
        assert default_store_every(1_000_000) == 100_000
        assert default_store_every(1) == 1

    def test_the_generated_xml_uses_the_rule(self, tmp_path):
        path = _write_config(tmp_path, TEST_MULTI_CAL_YAML)
        config = ConfigParser().parse(path)
        xml = XMLWriter(config).generate_xml()
        exec_elem = ET.fromstring(xml).find("run")
        assert exec_elem is not None
        assert exec_elem.get("storeEvery") == str(max(1, 100000 // 10))


# ---------------------------------------------------------------------------
# AUD-014: the validator must distinguish "did not run" from "rejected".
# ---------------------------------------------------------------------------


class TestValidatorAvailability:
    def test_a_missing_main_class_is_a_setup_error_not_a_verdict(self):
        from beast2py.validator import XMLValidator

        success, output, status = XMLValidator.beast2_validation_status(
            str(EXAMPLES_DIR / "output_basic.xml"),
            beast2_path=str(EXAMPLES_DIR / ".." / "beast2_validate.sh"),
            timeout=60,
        )
        # Either BEAST2 is installed (a real verdict) or it is not, in which case
        # the status must say so instead of reporting "failed".
        assert status in {"passed", "failed", "unavailable"}
        if status == "unavailable":
            assert not success
            assert "SETUP-ERROR" in output or "unavailable" in output.lower()

    def test_the_jar_carries_the_validator_class(self):
        import zipfile

        jar = Path(beast2py.__file__).parent / "tools" / "launcher.jar"
        with zipfile.ZipFile(jar) as archive:
            assert "Beast2Validator.class" in archive.namelist(), (
                "the class must ship inside launcher.jar so a JRE-only host can run "
                "the gate without tools/classes"
            )


# ---------------------------------------------------------------------------
# AUD-015/016: pipeline templates must be runnable from their own directory.
# ---------------------------------------------------------------------------


class TestPipelineTemplates:
    def test_snakemake_stages_the_config_and_the_alignment(self, tmp_path):
        config_path = EXAMPLES_DIR / "config_basic.yaml"
        config = ConfigParser().parse(config_path)
        output_dir = tmp_path / "pipeline"
        snakefile = PipelineGenerator.generate_snakemake(
            config, output_dir=output_dir, config_file=str(config_path)
        )
        content = Path(snakefile).read_text()
        assert 'configfile: "config_basic.yaml"' in content
        assert (output_dir / "config_basic.yaml").is_file()
        assert (output_dir / "primates.fasta").is_file()

    def test_nextflow_publishes_and_takes_the_sequences(self, tmp_path):
        config_path = EXAMPLES_DIR / "config_basic.yaml"
        config = ConfigParser().parse(config_path)
        output_dir = tmp_path / "pipeline"
        main_nf = PipelineGenerator.generate_nextflow(
            config, output_dir=output_dir, config_file=str(config_path)
        )
        content = Path(main_nf).read_text()
        assert 'params.outdir = "results"' in content
        assert content.count("publishDir") >= 4
        assert "params.sequences" in content
        assert "path sequences" in content
        assert (output_dir / "primates.fasta").is_file()

    def test_generate_pipeline_api_writes_a_workflow(self, tmp_path):
        path = generate_pipeline(
            str(EXAMPLES_DIR / "config_basic.yaml"),
            output_dir=str(tmp_path / "pipe"),
            pipeline_type="snakemake",
        )
        assert isinstance(path, str), path
        assert os.path.isfile(path)


# ---------------------------------------------------------------------------
# AUD-018/019: the API and CLI exception contracts.
# ---------------------------------------------------------------------------


class TestExceptionContracts:
    def test_config_error_is_a_value_error(self):
        assert issubclass(ConfigError, ValueError)

    def test_unavailable_beast2_raises_its_own_type(self, tmp_path, monkeypatch):
        from beast2py import validator as validator_module

        monkeypatch.setattr(
            validator_module.XMLValidator,
            "beast2_validation_status",
            staticmethod(lambda *a, **k: (False, "SETUP-ERROR: no BEAST2", "unavailable")),
        )
        out = tmp_path / "out.xml"
        with pytest.raises(Beast2UnavailableError) as caught:
            Beast2Py().generate_xml(
                str(EXAMPLES_DIR / "config_basic.yaml"),
                output=str(out),
                beast2_validate=True,
            )
        assert caught.value.status == "unavailable"
        assert not out.exists(), "an unvalidated file must not be written"

    def test_rejected_model_raises_the_validation_type(self, tmp_path, monkeypatch):
        from beast2py import validator as validator_module

        monkeypatch.setattr(
            validator_module.XMLValidator,
            "beast2_validation_status",
            staticmethod(lambda *a, **k: (False, "INVALID: x  bad", "failed")),
        )
        with pytest.raises(Beast2ValidationError):
            Beast2Py().generate_xml(
                str(EXAMPLES_DIR / "config_basic.yaml"),
                output=str(tmp_path / "out.xml"),
                beast2_validate=True,
            )

    def test_allow_unvalidated_accepts_a_structural_only_pass(self, tmp_path, monkeypatch):
        from beast2py import validator as validator_module

        monkeypatch.setattr(
            validator_module.XMLValidator,
            "beast2_validation_status",
            staticmethod(lambda *a, **k: (False, "SETUP-ERROR: no BEAST2", "unavailable")),
        )
        out = tmp_path / "out.xml"
        Beast2Py().generate_xml(
            str(EXAMPLES_DIR / "config_basic.yaml"),
            output=str(out),
            beast2_validate=True,
            allow_unvalidated=True,
        )
        assert out.is_file()

    def test_an_unexpected_assembly_error_is_one_line(self, tmp_path, monkeypatch, capsys):
        """A KeyError used to escape to main() and print a traceback (AUD-019)."""
        import beast2py.xml_writer as writer_module

        def boom(self):
            raise KeyError("kappa")

        monkeypatch.setattr(writer_module.XMLWriter, "generate_xml", boom)
        config = _write_config(tmp_path, TEST_MULTI_CAL_YAML)
        ret = main(["generate", "-c", str(config), "-o", str(tmp_path / "out.xml")])
        captured = capsys.readouterr()
        assert ret == 1
        assert "Model assembly failed: KeyError" in captured.err
        assert "Traceback" not in captured.err

    def test_debug_restores_the_traceback(self, tmp_path, monkeypatch, capsys):
        import beast2py.xml_writer as writer_module

        def boom(self):
            raise KeyError("kappa")

        monkeypatch.setattr(writer_module.XMLWriter, "generate_xml", boom)
        config = _write_config(tmp_path, TEST_MULTI_CAL_YAML)
        ret = main(["--debug", "generate", "-c", str(config), "-o", str(tmp_path / "out.xml")])
        captured = capsys.readouterr()
        assert ret == 1
        assert "Traceback" in captured.err


# ---------------------------------------------------------------------------
# AUD-020/026: default priors are disclosed, and the sidecar keeps its keys.
# ---------------------------------------------------------------------------


class TestDefaultPriorDisclosure:
    def test_the_xml_header_lists_the_supplied_priors(self):
        config = ConfigParser().parse(EXAMPLES_DIR / "config_basic.yaml")
        writer = XMLWriter(config)
        xml = writer.generate_xml()
        assert "Default priors supplied by Beast2Py" in xml
        for prior_id in writer.default_priors:
            assert prior_id in xml

    def test_generate_verbose_lists_them(self, capsys):
        ret = main(
            [
                "generate",
                "-c",
                str(EXAMPLES_DIR / "config_basic.yaml"),
                "-o",
                str(Path(os.environ.get("TMPDIR", "/tmp")) / "aud020.xml"),
                "-v",
                "--force",
            ]
        )
        captured = capsys.readouterr()
        assert ret == 0, captured.err
        assert "Default priors supplied for" in captured.err


# ---------------------------------------------------------------------------
# AUD-022/028: the semantic check has three states and diagnose can gate on it.
# ---------------------------------------------------------------------------


class TestSemanticTriState:
    def test_one_calibration_reports_nothing_to_compare(self, tmp_path, capsys):
        path = _write_config(tmp_path, TEST_CONFIG_ONE_CAL)
        out = tmp_path / "out.xml"
        assert main(["generate", "-c", str(path), "-o", str(out)]) == 0
        captured = capsys.readouterr()
        assert "nothing to compare" in captured.err
        assert "Semantic check passed" not in captured.err

    def test_two_calibrations_report_a_pass(self, tmp_path, capsys):
        path = _write_config(tmp_path, TEST_MULTI_CAL_YAML)
        out = tmp_path / "out.xml"
        assert main(["generate", "-c", str(path), "-o", str(out)]) == 0
        captured = capsys.readouterr()
        assert "Semantic check passed" in captured.err

    def test_diagnose_defaults_to_zero_even_with_an_error(self, tmp_path, capsys):
        path = _write_config(tmp_path, IMPOSSIBLE_CAL_YAML)
        report = tmp_path / "report.html"
        ret = main(["diagnose", "-c", str(path), "--report", str(report)])
        assert ret == 0, capsys.readouterr().err

    def test_fail_on_conflict_turns_the_error_into_exit_one(self, tmp_path, capsys):
        path = _write_config(tmp_path, IMPOSSIBLE_CAL_YAML)
        report = tmp_path / "report.html"
        ret = main(["diagnose", "-c", str(path), "--report", str(report), "--fail-on-conflict"])
        assert ret == 1, capsys.readouterr().err


# ---------------------------------------------------------------------------
# AUD-023: methods.tex must name the node a calibration attaches to.
# ---------------------------------------------------------------------------


class TestMethodsNodeWording:
    @staticmethod
    def _methods(tmp_path: Path, calibration: str, name: str = "cal.yaml") -> str:
        text = _CYULE_BASE.replace(
            """  - name: "calA"
    taxa: ["taxonA", "taxonB"]
    monophyletic: true
    distribution:
      type: "normal"
      parameters: {mean: 5.0, sigma: 0.5}""",
            calibration,
        )
        path = _write_config(tmp_path, text, name)
        from beast2py.reproducibility import MethodsGenerator

        return MethodsGenerator.generate_methods(ConfigParser().parse(path))

    def test_a_crown_calibration_says_crown(self, tmp_path):
        assert "crown age (MRCA)" in self._methods(
            tmp_path,
            """  - name: "calA"
    taxa: ["taxonA", "taxonB"]
    monophyletic: true
    distribution:
      type: "normal"
      parameters: {mean: 5.0, sigma: 0.5}""",
        )

    def test_a_root_calibration_says_root(self, tmp_path):
        text = self._methods(
            tmp_path,
            """  - name: "rootCal"
    taxa: null
    monophyletic: true
    distribution:
      type: "normal"
      parameters: {mean: 20.0, sigma: 1.0}""",
        )
        assert "the age of the root" in text
        assert "MRCA of all taxa" not in text


# ---------------------------------------------------------------------------
# AUD-024/043: the uniform min/max alias is normalised with a warning.
# ---------------------------------------------------------------------------


class TestUniformAlias:
    def test_min_max_are_normalised_with_a_deprecation_warning(self, tmp_path):
        text = TEST_CONFIG_ONE_CAL.replace(
            "parameters: {mean: 10.0, sigma: 1.0}",
            "parameters: {min: 1.0, max: 2.0}\n      # uniform",
        ).replace('type: "normal"', 'type: "uniform"')
        path = _write_config(tmp_path, text)
        with pytest.warns(DeprecationWarning, match="deprecated"):
            config = ConfigParser().parse(path)
        distribution = config.calibrations[0].distribution
        assert distribution is not None
        params = distribution.parameters
        assert params == {"lower": 1.0, "upper": 2.0}

    def test_declaring_both_spellings_is_an_error(self, tmp_path):
        text = TEST_CONFIG_ONE_CAL.replace(
            "parameters: {mean: 10.0, sigma: 1.0}",
            "parameters: {min: 1.0, max: 2.0, lower: 0.0}",
        ).replace('type: "normal"', 'type: "uniform"')
        with pytest.raises(ConfigError, match="deprecated alias"):
            ConfigParser().parse(_write_config(tmp_path, text))


# ---------------------------------------------------------------------------
# AUD-050: add-on detection reads spec attributes, not the whole document.
# ---------------------------------------------------------------------------


class TestAddOnDetection:
    def test_an_id_that_merely_looks_like_a_package_is_not_an_add_on(self):
        xml = '<beast><data id="bdsky.p1"/><logger id="nestedsampling.x"/></beast>'
        assert required_packages(xml) == []

    def test_a_real_add_on_spec_is_detected(self):
        xml = '<beast><distribution spec="bdsky.math.RateShift" id="x"/></beast>'
        assert required_packages(xml) == ["bdsky"]


# ---------------------------------------------------------------------------
# AUD-052/054/055: CLI entry points.
# ---------------------------------------------------------------------------


class TestCLIEntryPoints:
    def test_python_dash_m_runs_the_same_entry_point(self):
        root = Path(beast2py.__file__).parent.parent
        proc = subprocess.run(
            [sys.executable, "-m", "beast2py", "list-models"],
            cwd=str(root),
            capture_output=True,
            text=True,
            env={**os.environ, "PYTHONPATH": str(root)},
        )
        assert proc.returncode == 0, proc.stderr
        assert "Substitution Models" in proc.stdout

    def test_output_falls_back_to_the_configured_file(self, tmp_path):
        config = _write_config(tmp_path, TEST_MULTI_CAL_YAML)
        cwd = os.getcwd()
        try:
            os.chdir(tmp_path)
            assert main(["generate", "-c", str(config)]) == 0
            assert (tmp_path / "test_multi_cal.xml").is_file()
        finally:
            os.chdir(cwd)

    def test_a_config_without_an_output_file_asks_for_one(self, tmp_path, capsys):
        text = TEST_MULTI_CAL_YAML.replace('\noutput:\n  file: "test_multi_cal.xml"\n', "\n")
        config = _write_config(tmp_path, text)
        assert main(["generate", "-c", str(config)]) == 2
        captured = capsys.readouterr()
        assert "No output path" in captured.err

    def test_an_invalid_quick_model_fails_at_parse_time(self, tmp_path):
        fasta = tmp_path / "test.fasta"
        fasta.write_text(TEST_FASTA, encoding="utf-8")
        with pytest.raises(SystemExit) as caught:
            main(
                [
                    "quick",
                    "-a",
                    str(fasta),
                    "-o",
                    str(tmp_path / "out.xml"),
                    "--subst-model",
                    "hkyx",
                ]
            )
        assert caught.value.code == 2

    def test_an_upper_case_model_name_is_still_accepted(self, tmp_path):
        fasta = tmp_path / "test.fasta"
        fasta.write_text(TEST_FASTA, encoding="utf-8")
        out = tmp_path / "out.xml"
        assert (
            main(["quick", "-a", str(fasta), "-o", str(out), "--subst-model", "HKY"]) == 0
        ), "type=str.lower must keep the documented upper-case spelling usable"


# ---------------------------------------------------------------------------
# AUD-053: unknown keys get a suggestion.
# ---------------------------------------------------------------------------


class TestUnknownKeySuggestion:
    def test_a_typo_names_the_nearest_legal_key(self, tmp_path):
        text = TEST_MULTI_CAL_YAML.replace(
            'analysis_description: "Test with multiple calibrations"',
            'analysis_descriptin: "typo"',
        )
        path = _write_config(tmp_path, text)
        with pytest.raises(ConfigError) as caught:
            ConfigParser().parse(path)
        assert "Did you mean" in str(caught.value)
        assert "analysis_description" in str(caught.value)


# ---------------------------------------------------------------------------
# AUD-029: logs go to stderr, so stdout stays machine-readable.
# ---------------------------------------------------------------------------


class TestStreamSeparation:
    def test_generate_writes_nothing_to_stdout(self, tmp_path, capsys):
        path = _write_config(tmp_path, TEST_MULTI_CAL_YAML)
        out = tmp_path / "out.xml"
        assert main(["generate", "-c", str(path), "-o", str(out)]) == 0
        captured = capsys.readouterr()
        assert captured.out == ""
        assert "XML written to" in captured.err


# ---------------------------------------------------------------------------
# AUD-040: the filtered alignment's spec is asserted, not just its presence.
# ---------------------------------------------------------------------------


class TestFilteredAlignmentSpec:
    def test_a_filtered_partition_uses_the_qualified_spec(self, tmp_path):
        """A filter must produce FilteredAlignment, not a bare <data>.

        The mutation the review found surviving: changing the ``spec`` of the
        filtered branch to any other class name broke nothing, because no test
        asserted it.
        """
        (tmp_path / "test.fasta").write_text(TEST_FASTA, encoding="utf-8")
        path = tmp_path / "config.yaml"
        path.write_text(
            """alignments:
  - {id: a, file: test.fasta, data_type: nucleotide, filter: "1-10"}
partitions:
  - id: a
    site_model: {substitution_model: {type: hky}}
    clock_model: {type: strict}
    tree: shared
tree_prior: {type: yule}
mcmc: {chain_length: 10000}
output: {file: out.xml}
""",
            encoding="utf-8",
        )
        config = ConfigParser().parse(path)
        root = ET.fromstring(XMLWriter(config).generate_xml())
        specs = [data.get("spec") for data in root.findall("data")]
        assert "beast.base.evolution.alignment.FilteredAlignment" in specs, specs
        assert not [spec for spec in specs if spec and spec.endswith(".Alignment")], specs


# ---------------------------------------------------------------------------
# AUD-034/035: the API surface and the fallback sequence readers.
# ---------------------------------------------------------------------------


class TestAPIParity:
    @pytest.mark.parametrize("name", ["config_basic.yaml", "config_multi_partition.yaml"])
    def test_the_api_produces_the_same_bytes_as_the_writer(self, name):
        config_path = EXAMPLES_DIR / name
        config = ConfigParser().parse(config_path)
        direct = XMLWriter(config).generate_xml()
        assert Beast2Py().generate_xml(str(config_path)) == direct

    def test_read_sequence_matches_the_reader(self):
        from beast2py.sequence import SequenceReader

        api_alignment = Beast2Py().read_sequence(str(EXAMPLES_DIR / "primates.fasta"))
        direct = SequenceReader.read(str(EXAMPLES_DIR / "primates.fasta"))
        assert api_alignment.taxa_names == direct.taxa_names


class TestSimpleSequenceReaders:
    def test_the_simple_fasta_reader_agrees_with_biopython(self, tmp_path):
        fasta = tmp_path / "test.fasta"
        fasta.write_text(TEST_FASTA, encoding="utf-8")
        from beast2py.sequence import SequenceReader

        bio = SequenceReader._read_fasta(str(fasta))
        simple = SequenceReader._read_fasta_simple(str(fasta))
        assert [s.taxon for s in bio] == [s.taxon for s in simple]
        assert [s.sequence for s in bio] == [s.sequence for s in simple]

    def test_the_simple_nexus_reader_uppercases_residues(self, tmp_path):
        nexus = tmp_path / "test.nex"
        nexus.write_text(
            "#NEXUS\nBEGIN DATA;\n  DIMENSIONS NTAX=2 NCHAR=4;\n"
            "  FORMAT DATATYPE=DNA MISSING=? GAP=-;\n"
            "  MATRIX\n  a acgt\n  b ACGT\n  ;\nEND;\n",
            encoding="utf-8",
        )
        from beast2py.sequence import SequenceReader

        sequences = SequenceReader._read_nexus_simple(str(nexus))
        assert {s.taxon for s in sequences} == {"a", "b"}
        assert {s.sequence for s in sequences} == {"ACGT"}


_TEST_CONFIG_ONE_CAL = """
metadata:
  analysis_name: "one_cal"
alignments:
  - id: "alignment"
    file: "test.fasta"
    data_type: "nucleotide"
partitions:
  - id: "alignment"
    site_model:
      substitution_model:
        type: "hky"
    clock_model:
      type: "strict"
    tree: "shared"
tree_prior:
  type: "yule"
calibrations:
  - name: "rootCal"
    taxa: null
    monophyletic: true
    distribution:
      type: "normal"
      parameters: {mean: 10.0, sigma: 1.0}
mcmc:
  chain_length: 100000
output:
  file: "test_output.xml"
"""

TEST_CONFIG_ONE_CAL = _TEST_CONFIG_ONE_CAL

# Parent support [0, 10] with a nested clade at [20, 30]: no age ordering can
# satisfy both, which is what the semantic check reports as an error.
IMPOSSIBLE_CAL_YAML = """
metadata:
  analysis_name: "impossible"
alignments:
  - id: "alignment"
    file: "test.fasta"
    data_type: "nucleotide"
partitions:
  - id: "alignment"
    site_model:
      substitution_model:
        type: "hky"
    clock_model:
      type: "strict"
    tree: "shared"
tree_prior:
  type: "yule"
calibrations:
  - name: "youngParent"
    taxa: ["taxonA", "taxonB"]
    monophyletic: true
    distribution:
      type: "uniform"
      parameters: {lower: 0.0, upper: 10.0}
  - name: "oldChild"
    taxa: ["taxonA"]
    monophyletic: true
    distribution:
      type: "uniform"
      parameters: {lower: 20.0, upper: 30.0}
mcmc:
  chain_length: 100000
output:
  file: "test_output.xml"
"""


# ---------------------------------------------------------------------------
# AUD-037: the validator's failure modes are reachable, so they are tested.
# ---------------------------------------------------------------------------


class TestValidatorFailureModes:
    @staticmethod
    def _status(tmp_path: Path, body: str, timeout: float = 30.0):
        """Run a fake validator script through the real subprocess path.

        Args:
            tmp_path: Temporary directory.
            body: Shell body of the fake validator.
            timeout: Seconds to allow.

        Returns:
            The ``(success, output, status)`` triple.
        """
        from beast2py.validator import XMLValidator

        script = tmp_path / "fake_validate.sh"
        script.write_text("#!/usr/bin/env bash\n" + body, encoding="utf-8")
        script.chmod(0o755)
        xml = tmp_path / "model.xml"
        xml.write_text(
            '<beast version="2.7"><run id="mcmc" spec="MCMC"/></beast>', encoding="utf-8"
        )
        return XMLValidator.beast2_validation_status(str(xml), str(script), timeout=timeout)

    def test_a_valid_model_passes(self, tmp_path):
        success, output, status = self._status(tmp_path, 'echo "VALID: model.xml"\n')
        assert (success, status) == (True, "passed"), output

    def test_a_rejected_model_fails(self, tmp_path):
        success, output, status = self._status(
            tmp_path, 'echo "INVALID: model.xml  bad" >&2\nexit 1\n'
        )
        assert (success, status) == (False, "failed"), output

    def test_a_setup_error_is_unavailable_not_failed(self, tmp_path):
        success, output, status = self._status(
            tmp_path, 'echo "SETUP-ERROR: no BEAST2" >&2\nexit 2\n'
        )
        assert (success, status) == (False, "unavailable"), output

    def test_a_hung_validator_times_out_as_unavailable(self, tmp_path):
        """The timeout branch used to be unreachable, hence untested."""
        success, output, status = self._status(tmp_path, "sleep 30\n", timeout=0.5)
        assert (success, status) == (False, "unavailable"), output
        assert "timed out" in output.lower()


# ---------------------------------------------------------------------------
# AUD-043: warnings that no test guarded.
# ---------------------------------------------------------------------------


class TestNonFiniteParameterWarning:
    """A non-finite calibration parameter is warned about, never kept silently.

    ``lognormal.M`` is deliberately exempt from the range checks in
    ``_validate_distribution`` (it is a log-scale mean, so every finite real is
    admissible), which makes the finiteness guard in
    ``_validate_calibration_distribution_usage`` the only line of defence on
    that path. BEAST2 itself accepts ``inf``/``nan`` and only fails -- or
    samples an improper density -- after the run has started.
    """

    @staticmethod
    def _path(tmp_path: Path, value: str, *, strict: bool = False) -> Path:
        """Write a one-calibration config whose prior has a non-finite ``M``.

        Args:
            tmp_path: Temporary directory.
            value: YAML spelling of the value (``.inf``, ``-.inf``, ``.nan``).
            strict: Whether to enable ``diagnostics.strict_distributions``.

        Returns:
            The configuration path.
        """
        text = TEST_CONFIG_ONE_CAL.replace(
            '      type: "normal"\n      parameters: {mean: 10.0, sigma: 1.0}',
            f'      type: "lognormal"\n      parameters: {{M: {value}, S: 1.0}}',
        )
        assert 'type: "lognormal"' in text, "the fixture no longer matches the swap"
        if strict:
            text += "diagnostics:\n  strict_distributions: true\n"
        return _write_config(tmp_path, text)

    @pytest.mark.parametrize(
        ("value", "shown", "check"),
        [
            (".inf", "inf", math.isinf),
            ("-.inf", "-inf", math.isinf),
            (".nan", "nan", math.isnan),
        ],
    )
    def test_a_non_finite_parameter_warns_and_is_named(self, tmp_path, value, shown, check):
        """The message names the calibration, the parameter and the value."""
        path = self._path(tmp_path, value)
        with pytest.warns(UserWarning, match="is not finite") as record:
            config = ConfigParser().parse(path)
        messages = [str(item.message) for item in record]
        hit = [m for m in messages if "is not finite" in m]
        assert len(hit) == 1, messages
        message = hit[0]
        assert "Calibration 'rootCal'" in message
        assert f"lognormal.M = {shown}" in message
        assert "sample an improper density" in message
        # Warned, not sanitised: the value is still what the author wrote, so a
        # reader of the warning can fix the config rather than debug a default.
        distribution = config.calibrations[0].distribution
        assert distribution is not None
        assert check(distribution.parameters["M"])

    def test_a_finite_parameter_stays_silent(self, tmp_path):
        """The guard must not fire on ordinary numbers (the trigger condition)."""
        path = self._path(tmp_path, "2.0")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            ConfigParser().parse(path)
        assert [str(w.message) for w in caught if "is not finite" in str(w.message)] == []

    def test_strict_distributions_turns_the_warning_into_an_error(self, tmp_path):
        """``strict_distributions`` is the documented escalation of this warning."""
        path = self._path(tmp_path, ".inf", strict=True)
        with pytest.raises(ConfigError, match="lognormal.M = inf is not finite"):
            ConfigParser().parse(path)


class TestFastaHeaderTruncationWarning:
    """A header description is dropped from the taxon name, with a warning.

    BEAST2 resolves taxa by name and a name with spaces cannot be written into
    Newick unquoted, so Biopython (and the fallback parser) keep only the first
    word. The shortening is silent by nature, which is exactly why it has to be
    reported: the logs and trees will use names that do not appear in the file.
    """

    HEADERED = (
        ">taxonA mitochondrial sequence\n"
        "ACGTACGTACGTACGTTTTGCAAGGCATCGATCGGG\n"
        ">taxonB nuclear sequence\n"
        "ACGTACGTACGTAAGTTTTGCAAGGCATCGATCGGA\n"
    )

    def test_described_headers_warn_and_the_names_are_the_first_word(self, tmp_path):
        from beast2py.sequence import SequenceReader

        fasta = tmp_path / "described.fasta"
        fasta.write_text(self.HEADERED, encoding="utf-8")
        with pytest.warns(UserWarning, match=r"FASTA header\(s\) carry a description") as record:
            alignment = SequenceReader.read(fasta, data_type="nucleotide")
        messages = [str(item.message) for item in record]
        hit = [m for m in messages if "FASTA header(s) carry a description" in m]
        assert len(hit) == 1, messages
        message = hit[0]
        assert message.startswith("2 FASTA header(s)")
        assert "truncated to their first word" in message
        assert "'taxonA' (from 'taxonA mitochondrial sequence')" in message
        assert "Logs and trees will use the shortened names." in message
        # The warning is about a real shortening: the taxon names are the first
        # word, not the full header the file carries.
        assert [seq.taxon for seq in alignment.sequences] == ["taxonA", "taxonB"]

    def test_a_bare_header_does_not_warn(self, tmp_path):
        """The trigger condition: no description, no warning."""
        from beast2py.sequence import SequenceReader

        fasta = tmp_path / "bare.fasta"
        fasta.write_text(TEST_FASTA, encoding="utf-8")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            alignment = SequenceReader.read(fasta, data_type="nucleotide")
        assert [str(w.message) for w in caught if "FASTA header" in str(w.message)] == []
        assert [seq.taxon for seq in alignment.sequences] == [
            "taxonA",
            "taxonB",
            "taxonC",
            "taxonD",
        ]
