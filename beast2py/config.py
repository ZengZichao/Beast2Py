"""Configuration file parsing and validation for Beast2Py.

Parses YAML configuration files, validates parameters, fills defaults,
and constructs BEASTConfig objects.

Validation is deliberately *fail-closed*: a key that is not understood, a
value that is not a boolean, a ragged alignment or a malformed calibration
raises :class:`ConfigError` instead of silently falling back to a default.
Silent fallback is the single largest source of wrong-but-valid XML: the file
still parses, the model still initialises, and the analysis is nevertheless
answering a question nobody asked it.
"""

from __future__ import annotations

import hashlib
import math
import os
import warnings
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple, Union

import yaml

from . import __version__
from .models import (
    BEASTConfig,
    CalibrationMethod,
    CalibrationPoint,
    ClockModelConfig,
    ClockModelType,
    DEFAULT_BEAST2_THREADS,
    DistributionConfig,
    HyperpriorConfig,
    InitializationConfig,
    InitTreeType,
    LoggerConfig,
    MCMCConfig,
    MCMCType,
    Partition,
    Provenance,
    RealParameter,
    SiteModelConfig,
    STORE_EVERY_CHAIN_DIVISOR,
    TipDatesConfig,
    TreePriorType,
    default_store_every,
    validate_threads,
)
from .registry import ModelRegistry
from .utils import as_number, as_strict_bool


class ConfigError(ValueError):
    """Configuration parsing or validation error.

    Subclasses :class:`ValueError` so that the ``except ValueError`` handlers
    the APIs and the CLI already use keep catching it, while callers can still
    distinguish "the configuration is wrong" from a programming defect.  The
    other user-facing error types in this package (``AlignmentError``,
    ``TraceFormatError``) already follow the same pattern.
    """

    pass


# Sections whose keys are enumerated exhaustively. Any key not listed here is a
# configuration error (: a typo such as ``gamma_categorys`` used to
# be silently replaced by its default).
KNOWN_KEYS: Dict[str, Set[str]] = {
    "": {
        "metadata",
        "alignments",
        "partitions",
        "tree_prior",
        "calibrations",
        "calibration_method",
        "parameter_priors",
        "priors",
        "mcmc",
        "loggers",
        "tip_dates",
        "initialization",
        "operator_weights",
        "diagnostics",
        "output",
    },
    "metadata": {
        "analysis_name",
        "analysis_description",
        "author",
        "date",
        "beast2_version",
        "tool_version",
        "output_file",
        "embed_fingerprint",
    },
    "alignment": {
        "id",
        "file",
        "format",
        "data_type",
        "filter",
        "data_id",
    },
    "partition": {"id", "site_model", "clock_model", "tree"},
    "site_model": {
        "substitution_model",
        "gamma_categories",
        "gamma_shape",
        "proportion_invariant",
        "linked_to",
    },
    "clock_model": {
        "type",
        "clock_rate",
        "ucld_mean",
        "ucld_stdev",
        "linked_to",
    },
    "parameter": {"value", "lower", "upper", "dimension", "estimate", "mode"},
    "tree_prior": {
        "type",
        "birth_rate",
        "death_rate",
        "sampling_rate",
        "sample_probability",
        "conditional_on_root",
        "pop_size",
        "growth_rate",
        "pop_sizes",
        "group_sizes",
        "rho",
    },
    "calibration": {
        "name",
        "taxa",
        "monophyletic",
        "distribution",
        "use_originate",
        "tipsonly",
        "provenance",
    },
    "distribution": {"type", "parameters", "offset", "hyperpriors"},
    "provenance": {
        "source",
        "reference",
        "calibration_type",
        "original_age_min",
        "original_age_max",
        "notes",
    },
    "hyperprior": {"type", "parameters", "offset"},
    "mcmc": {
        "chain_length",
        "pre_burnin",
        "store_every",
        "sample_from_prior",
        "type",
        "particle_count",
        "sub_chain_length",
        "seed",
        "threads",
    },
    "loggers": {"trace_log", "tree_log", "screen_log"},
    "logger": {"file_name", "log_every"},
    "tip_dates": {"enabled", "trait_name", "units", "dates", "file", "uncertain"},
    "initialization": {"tree_type", "newick_file"},
    "diagnostics": {
        # Prior similarity is descriptive only and is off by default.  The old
        # `overlap_measure`/`overlap_threshold` keys are still accepted as
        # aliases so existing files parse, but they no longer create a
        # conflict or a Gate 2 failure.
        "prior_similarity",
        "similarity_measure",
        "similarity_threshold",
        "overlap_measure",
        "overlap_threshold",
        "relative_overlap_threshold",
        "strict_distributions",
    },
    "parameter_prior": {"parameter", "distribution"},
    "output": {"file", "embed_fingerprint"},
}

VALID_TRAIT_NAMES = {"date-forward", "date-backward"}
VALID_DATE_UNITS = {"year", "month", "day", "coordinate"}


class _RegistryNames:
    """A live read-only view over a :class:`ModelRegistry` name table.

    A plain ``frozenset(registry._distributions)`` would snapshot the table when
    this module is first imported, so a later ``register_*`` call still would not
    be visible to the config validator -- which is the bug being fixed. Membership
    and iteration resolve against the registry on every use instead of caching a
    copy of the name table.

    Args:
        table: Attribute name on ``ModelRegistry`` holding the dict to mirror.
    """

    __slots__ = ("_table",)

    def __init__(self, table: str) -> None:
        self._table = table

    def _names(self):
        return getattr(ModelRegistry, self._table).keys()

    def __contains__(self, item) -> bool:
        return item in self._names()

    def __iter__(self):
        return iter(self._names())

    def __len__(self) -> int:
        return len(self._names())

    def __repr__(self) -> str:
        return f"_RegistryNames({sorted(self._names())!r})"


class ConfigParser:
    """Parse and validate YAML configuration files."""

    # Supported model type sets.
    #
    # Substitution models and calibration distributions are *derived from
    # ModelRegistry* rather than repeated here. They used to be a second,
    # hard-coded copy of the same names, which made the advertised extension
    # points dead: `ModelRegistry.register_substitution_model("mygtr", ...)`
    # taught the registry but every config still failed with "invalid
    # substitution model", while the registration leaked into later analyses in
    # the same process.
    VALID_SUBSTITUTION_MODELS = _RegistryNames("_substitution_models")
    VALID_CLOCK_MODELS = {"strict", "ucln", "uce", "rlc"}
    VALID_TREE_PRIORS = {
        "yule",
        "calibrated_yule",
        "birth_death",
        "coalescent_constant",
        "coalescent_exponential",
        "bayesian_skyline",
        "ebsp",
        "bd_skyline_serial",
    }
    VALID_DISTRIBUTIONS = _RegistryNames("_distributions")
    VALID_DATA_TYPES = {"nucleotide", "aminoacid"}
    # Provenance *values* decide behaviour, not just documentation: an
    # unrecognised ``calibration_type`` used to fall through to the soft branch,
    # turning a hard-bound error into a warning a notebook or a discarded stderr
    # can swallow whole.  Both are therefore whitelisted like the key names.
    VALID_CALIBRATION_TYPES = {"soft", "hard"}
    VALID_PROVENANCE_SOURCES = {"fossil", "biogeographic", "secondary", "other"}

    # Parameters a distribution cannot be sampled without.  BEAST2 fills in its
    # own defaults for anything it does not receive, so a missing required key
    # silently changes which prior is fitted.
    DISTRIBUTION_REQUIRED = {
        "normal": {"mean", "sigma"},
        "lognormal": {"M", "S"},
        "uniform": {"lower", "upper"},
        "exponential": {"mean"},
        "gamma": {"alpha", "beta"},
        "beta": {"alpha", "beta"},
        "laplace": {"mu", "scale"},
        "inverse_gamma": {"alpha", "beta"},
        "poisson": {"lambda"},
        "chi_square": {"dof"},
        "one_on_x": set(),
    }
    # Keys accepted on top of the registry's parameter names: real BEAST2
    # boolean attributes and the Gamma parameterisation attribute.  The
    # ``min``/``max`` spelling of a Uniform's bounds is *not* listed: it is
    # normalised to ``lower``/``upper`` (with a DeprecationWarning) before this
    # whitelist is applied, so "whitelisted" and "understood" mean the same
    # thing here.
    DISTRIBUTION_EXTRA_KEYS = {
        "lognormal": {"mean_in_real_space"},
        "uniform": set(),
        # Gamma selects its parameterisation with a mode *attribute*
        # (Gamma.java:22-31); build_distribution serialises it explicitly.
        "gamma": {"mode"},
        "inverse_gamma": {"mode"},
    }

    @staticmethod
    def _norm_name(value: Any) -> Any:
        """Fold a model/prior name to lower case with surrounding space removed.

        Substitution models, clock models, distributions and tree priors are
        all matched case-insensitively, so a name resolves to the same key
        however it is capitalised. Authors should not have to guess which rule
        applies.

        Args:
            value: The configured name; non-strings pass through untouched.

        Returns:
            The normalised name, or ``value`` when it is not a string.
        """
        return value.strip().lower() if isinstance(value, str) else value

    @staticmethod
    def _canonical_name(value: Any, names, field: str, where: str) -> str:
        """Fold a user-typed model/distribution name onto the tool's own key.

        Every named choice in a configuration file is meant to be matched
        case-insensitively, but three call sites compared the raw string against
        a lower-case name table: ``type: Strict`` was refused for the clock while
        ``type: HKY`` was accepted for the site model, and the calibration
        distributions a reader copies straight out of Supplementary Table S1
        (``Normal``, ``LogNormal``, ``ChiSquare``) all failed.  Separators are
        ignored so the printed forms ``OneOnX`` / ``InverseGamma`` / ``ChiSquare``
        resolve to ``one_on_x`` / ``inverse_gamma`` / ``chi_square``.

        Args:
            value: The configured name.
            names: Iterable of canonical names to resolve against.
            field: Name used in the error message.
            where: Location used in the error message.

        Returns:
            The canonical key, so downstream lookups keep seeing lower-case names.

        Raises:
            ConfigError: If no canonical name matches, listing the valid ones.
        """
        if not isinstance(value, str):
            raise ConfigError(f"{where}: {field} must be a string, got {value!r}")
        folded = "".join(ch for ch in value if ch not in " _-").lower()
        for name in names:
            if "".join(ch for ch in name if ch not in " _-").lower() == folded:
                return name
        raise ConfigError(
            f"{where}: invalid {field} '{value}' " f"(valid: {', '.join(sorted(names))})"
        )

    @staticmethod
    def _parse_enum(enum_cls, value: Any, field: str) -> Any:
        """Parse an enum value, raising ConfigError with the list of valid
        options instead of a bare ValueError when the value is invalid.

        Matching is case-insensitive so that every named choice in a config
        file follows the same rule."""
        try:
            return enum_cls(value)
        except ValueError:
            pass
        if isinstance(value, str):
            wanted = value.strip().lower()
            for member in enum_cls:
                if isinstance(member.value, str) and member.value.lower() == wanted:
                    return member
            valid = ", ".join(m.value for m in enum_cls)
            raise ConfigError(f"Invalid {field}: '{value}' (valid: {valid})")

    def __init__(self, base_dir: Optional[str] = None):
        """Initialize the config parser.

        Args:
            base_dir: Base directory for resolving relative file paths.
        """
        self.base_dir = Path(base_dir) if base_dir else Path.cwd()
        # Set for configurations whose time axis rests on a fixed clock rate
        # alone; entry points may surface it as a notice.  Never a rejection:
        # a fixed rate with known units is a legitimate absolute scale.
        self._time_scale_note: Optional[str] = None

    # -- key checking -------------------------------------------------------

    @staticmethod
    def _check_keys(raw: Dict[str, Any], section: str, where: str) -> None:
        """Reject unknown keys in a configuration section.

        Args:
            raw: The mapping to check.
            section: Key into :data:`KNOWN_KEYS` naming the section.
            where: Human-readable location used in the error message.

        Raises:
            ConfigError: If any key is not part of the section's schema.
        """
        known = KNOWN_KEYS.get(section)
        if known is None or not isinstance(raw, dict):
            return
        unknown = [k for k in raw if k not in known]
        if unknown:
            # "unknown key typo_key" leaves the author to diff the key list by
            # eye. Suggest the nearest legal spellings (difflib, cutoff 0.6,
            # at most two) after the full list, which is kept because users and
            # tests read it to check what the section accepts.
            import difflib

            suggestions = []
            for key in sorted(map(str, unknown)):
                matches = difflib.get_close_matches(key, sorted(known), n=2, cutoff=0.6)
                if matches:
                    suggestions.append(f"'{key}' -> {', '.join(repr(m) for m in matches)}")
            hint = f" Did you mean: {'; '.join(suggestions)}?" if suggestions else ""
            raise ConfigError(
                f"{where}: unknown key(s) {', '.join(sorted(map(str, unknown)))}. "
                f"Allowed keys for this section: {', '.join(sorted(known))}.{hint} "
                f"Beast2Py refuses unknown keys rather than silently applying a "
                f"default, because a typo in a model or MCMC setting changes the "
                f"analysis without changing the XML's validity."
            )

    @staticmethod
    def _as_bool(raw: Dict[str, Any], key: str, default: bool, where: str) -> bool:
        """Read a boolean from a mapping with strict coercion.

        Args:
            raw: The mapping to read.
            key: Key name.
            default: Value used when the key is absent.
            where: Location used in error messages.

        Returns:
            The boolean value.

        Raises:
            ConfigError: If the value is present but not a boolean.
        """
        if key not in raw or raw[key] is None:
            return default
        try:
            return as_strict_bool(raw[key], f"{where}.{key}")
        except ValueError as exc:
            raise ConfigError(str(exc)) from exc

    @staticmethod
    def _as_num(raw: Dict[str, Any], key: str, where: str, default: Optional[float] = None):
        """Read a number from a mapping, rejecting booleans and stray strings.

        Args:
            raw: The mapping to read.
            key: Key name.
            where: Location used in error messages.
            default: Returned when the key is absent; ``None`` means "absent".

        Returns:
            The float value, or ``default``.

        Raises:
            ConfigError: If the value is not a finite number.
        """
        if key not in raw or raw[key] is None:
            return default
        try:
            value = as_number(raw[key], f"{where}.{key}")
        except ValueError as exc:
            raise ConfigError(str(exc)) from exc
        # The docstring always promised to reject non-finite numbers but never
        # did, so `kappa: .inf` escaped as a raw ValueError from a later int()
        # cast and reached the user as a Python traceback.
        if not math.isfinite(value):
            raise ConfigError(f"'{where}.{key}' must be a finite number, got {raw[key]!r}")
        return value

    def parse(self, config_path: Union[str, os.PathLike]) -> BEASTConfig:
        """Parse a YAML configuration file and return a BEASTConfig object.

        Args:
            config_path: Path to the YAML configuration file.

        Returns:
            A BEASTConfig object.

        Raises:
            ConfigError: If the configuration is invalid.
        """
        resolved = Path(config_path)
        if not resolved.is_absolute():
            resolved = self.base_dir / resolved

        if not resolved.exists():
            raise ConfigError(f"Configuration file not found: {resolved}")

        try:
            with open(resolved, "r", encoding="utf-8") as f:
                raw = yaml.safe_load(f)
        except yaml.YAMLError as e:
            raise ConfigError(f"Invalid YAML in {resolved}: {e}")

        if not isinstance(raw, dict):
            raise ConfigError("Configuration root must be a mapping")

        # Set base dir to config file's directory for resolving relative paths
        self.base_dir = resolved.parent

        return self._build_config(raw)

    def parse_dict(self, raw: Dict[str, Any]) -> BEASTConfig:
        """Parse a configuration dictionary directly.

        Args:
            raw: Configuration dictionary.

        Returns:
            A BEASTConfig object.
        """
        return self._build_config(raw)

    def _build_config(self, raw: Dict[str, Any]) -> BEASTConfig:
        """Build a BEASTConfig from a raw dictionary."""
        errors: List[str] = []
        self._check_keys(raw, "", "Configuration")

        # --- Metadata ---
        metadata = dict(raw.get("metadata", {}) or {})
        self._check_keys(metadata, "metadata", "metadata")
        if not metadata.get("analysis_name"):
            metadata["analysis_name"] = "unnamed_analysis"
        metadata.setdefault("beast2_version", "2.7.8")
        # Single source of truth is beast2py.__version__ (pyproject.toml); this
        # used to be a hardcoded literal, which silently kept stamping 0.1.0
        # into fingerprints after any release bump.
        metadata.setdefault("tool_version", __version__)

        # --- Alignments and Partitions ---
        alignments_raw = raw.get("alignments", [])
        partitions_raw = raw.get("partitions", [])

        if not alignments_raw:
            errors.append("At least one alignment must be specified")
        if not partitions_raw:
            errors.append("At least one partition must be specified")

        if errors:
            raise ConfigError("; ".join(errors))

        # Read sequence files
        from .sequence import AlignmentError, SequenceReader, validate_alignment

        alignments: Dict[str, Any] = {}
        # Ids that were auto-registered as the unfiltered parent of a filtered
        # alignment.  A later *explicit* declaration of one of these is the
        # author naming that source, not a duplicate.
        implicit_alignment_ids: Set[str] = set()
        for index, aln_raw in enumerate(alignments_raw):
            where = f"alignments[{index}]"
            if not isinstance(aln_raw, dict) or "id" not in aln_raw:
                raise ConfigError(f"{where}: each alignment must be a mapping with an 'id'")
            self._check_keys(aln_raw, "alignment", where)
            aln_id = aln_raw["id"]
            aln_file = aln_raw.get("file", "")
            aln_format = aln_raw.get("format", "auto")
            aln_data_type = aln_raw.get("data_type", "nucleotide")
            aln_filter = aln_raw.get("filter")

            if aln_data_type not in self.VALID_DATA_TYPES:
                raise ConfigError(
                    f"Alignment '{aln_id}': invalid data_type '{aln_data_type}' "
                    f"(valid: {', '.join(sorted(self.VALID_DATA_TYPES))})"
                )

            # Resolve file path
            if aln_file:
                aln_path = Path(aln_file)
                if not aln_path.is_absolute():
                    aln_path = self.base_dir / aln_path
                if not aln_path.exists():
                    raise ConfigError(f"Alignment '{aln_id}': file not found: {aln_path}")
                base_id = aln_raw.get("data_id") or f"{aln_id}.unfiltered"
                try:
                    base_alignment = SequenceReader.read(
                        str(aln_path),
                        format=aln_format,
                        data_type=aln_data_type,
                        filter=None,
                        # Without a filter the file *is* the alignment, so it
                        # keeps the declared id.
                        alignment_id=base_id if aln_filter else aln_id,
                    )
                except AlignmentError as exc:
                    raise ConfigError(f"Alignment '{aln_id}': {exc}") from exc
                base_alignment.source_file = str(aln_path)
                # Compareability checks run on the real data, before any filter.
                try:
                    validate_alignment(base_alignment)
                except AlignmentError as exc:
                    raise ConfigError(str(exc)) from exc

                if aln_filter:
                    # An alignment declaring both a file and a filter is a
                    # FilteredAlignment over that file. The unfiltered source is
                    # registered under its own id so the filter never points at
                    # itself and the sequence data is not dropped.
                    if base_id == aln_id:
                        raise ConfigError(
                            f"Alignment '{aln_id}': data_id must differ from the alignment's "
                            f"own id when a filter is declared"
                        )
                    from .models import Alignment as AlignmentModel

                    if base_id in alignments:
                        # Reusing an existing data_id is only legal when the
                        # declared source is the same alignment: two different
                        # files behind one id would silently analyse the first
                        # file twice.
                        self._check_same_source_alignment(
                            alignments[base_id], base_alignment, base_id, aln_id
                        )
                    else:
                        alignments[base_id] = base_alignment
                        implicit_alignment_ids.add(base_id)
                    alignment = AlignmentModel(
                        id=aln_id,
                        data_type=base_alignment.data_type,
                        sequences=base_alignment.sequences,
                        filter=aln_filter,
                        observed_characters=base_alignment.observed_characters,
                    )
                    alignment.data_id = base_id
                    self._validate_filter_sites(alignment, aln_filter, aln_id)
                else:
                    alignment = base_alignment
            else:
                # Alignment without file: a FilteredAlignment over a base one
                if aln_filter:
                    base_id = aln_raw.get("data_id", "")
                    if not base_id:
                        raise ConfigError(
                            f"Alignment '{aln_id}': 'filter' requires 'data_id' naming the "
                            f"source alignment; without it the filter would reference itself"
                        )
                    if base_id == aln_id:
                        raise ConfigError(
                            f"Alignment '{aln_id}': 'data_id' must name a different alignment"
                        )
                    if base_id not in alignments:
                        raise ConfigError(
                            f"Alignment '{aln_id}': 'data_id' references unknown alignment "
                            f"'{base_id}' (declare the source alignment before its filter)"
                        )
                    from .models import Alignment as AlignmentModel

                    base_aln = alignments[base_id]
                    alignment = AlignmentModel(
                        id=aln_id,
                        data_type=base_aln.data_type,
                        sequences=base_aln.sequences,
                        filter=aln_filter,
                        observed_characters=base_aln.observed_characters,
                    )
                    self._validate_filter_sites(alignment, aln_filter, aln_id)
                else:
                    raise ConfigError(f"Alignment '{aln_id}': no file or filter specified")

            explicit_data_id = aln_raw.get("data_id")
            if explicit_data_id is not None:
                alignment.data_id = explicit_data_id
            # Otherwise keep the data_id the branch above already resolved: a
            # file+filter alignment owns an implicit unfiltered parent, and
            # clobbering it with None deferred the failure to generation, where
            # it surfaced as an unrelated "no matching alignment found".

            if aln_id in alignments and aln_id not in implicit_alignment_ids:
                raise ConfigError(f"Duplicate alignment id: {aln_id}")
            if aln_id in implicit_alignment_ids:
                # An implicit parent (created by a filtered alignment's
                # data_id) is being re-declared explicitly: the content must
                # be the same alignment, or the id now points at other data.
                self._check_same_source_alignment(alignments[aln_id], alignment, aln_id, aln_id)
            # An implicit parent may be re-declared explicitly further down the
            # list; declaration order must not decide whether the config is
            # valid.
            implicit_alignment_ids.discard(aln_id)
            alignments[aln_id] = alignment

        # --- Partitions ---
        partitions: List[Partition] = []
        partition_ids: Set[str] = set()
        for index, p_raw in enumerate(partitions_raw):
            where = f"partitions[{index}]"
            if not isinstance(p_raw, dict) or "id" not in p_raw:
                raise ConfigError(f"{where}: each partition must be a mapping with an 'id'")
            self._check_keys(p_raw, "partition", where)
            p_id = p_raw["id"]
            if p_id in partition_ids:
                raise ConfigError(f"Duplicate partition ID: {p_id}")
            partition_ids.add(p_id)

            if p_id not in alignments:
                raise ConfigError(f"Partition '{p_id}': no matching alignment found")

            alignment = alignments[p_id]

            # A second partition reusing the same sites would count them in the
            # likelihood twice, which raises the posterior to a power instead of
            # sharpening it. Enforced after the loop by
            # _validate_partition_site_coverage, which needs every partition
            # present before it can compare coverage pairwise.
            site_model = self._parse_site_model(
                p_raw.get("site_model", {}) or {}, errors, p_id, alignment
            )
            clock_model = self._parse_clock_model(p_raw.get("clock_model", {}) or {}, errors, p_id)

            tree_ref = p_raw.get("tree", "shared")
            self._validate_tree_ref(tree_ref, p_id, partition_ids)

            partitions.append(
                Partition(
                    id=p_id,
                    alignment=alignment,
                    site_model=site_model,
                    clock_model=clock_model,
                    tree=tree_ref,
                )
            )

        self._validate_partition_site_coverage(partitions, alignments)
        self._validate_shared_taxon_space(alignments, partitions)

        # Validate linked_to references
        for p in partitions:
            if p.clock_model.linked_to:
                if p.clock_model.linked_to not in partition_ids:
                    errors.append(
                        f"Partition '{p.id}': clock_model.linked_to references "
                        f"non-existent partition '{p.clock_model.linked_to}'"
                    )
                elif p.clock_model.linked_to == p.id:
                    errors.append(
                        f"Partition '{p.id}': clock_model.linked_to must "
                        f"reference another partition"
                    )
            if p.site_model.linked_to:
                if p.site_model.linked_to not in partition_ids:
                    errors.append(
                        f"Partition '{p.id}': site_model.linked_to references "
                        f"non-existent partition '{p.site_model.linked_to}'"
                    )
                elif p.site_model.linked_to == p.id:
                    errors.append(
                        f"Partition '{p.id}': site_model.linked_to must reference another partition"
                    )

        self._validate_linked_model_consistency(partitions, partitions_raw, errors)

        if errors:
            raise ConfigError("; ".join(errors))
        # --- Tree Prior ---
        tp_raw = raw.get("tree_prior", {}) or {}
        self._check_keys(tp_raw, "tree_prior", "tree_prior")
        tp_type_str = ConfigParser._norm_name(tp_raw.get("type", "yule"))
        if tp_type_str not in self.VALID_TREE_PRIORS:
            raise ConfigError(
                f"Invalid tree_prior type: {tp_type_str} "
                f"(valid: {', '.join(sorted(self.VALID_TREE_PRIORS))})"
            )

        tree_prior_type = TreePriorType(tp_type_str)
        tree_prior_params = {k: v for k, v in tp_raw.items() if k != "type"}
        if "conditional_on_root" in tree_prior_params:
            tree_prior_params["conditional_on_root"] = self._as_bool(
                tree_prior_params, "conditional_on_root", False, "tree_prior"
            )
            if tree_prior_type != TreePriorType.BIRTH_DEATH:
                raise ConfigError(
                    "tree_prior.conditional_on_root is only meaningful for the "
                    "birth_death prior (BirthDeathGernhard08Model)"
                )
        self._validate_tree_prior_params(tree_prior_type, tree_prior_params)

        # --- Calibrations ---
        cals_raw = raw.get("calibrations", []) or []
        calibrations: List[CalibrationPoint] = []
        all_taxa: Set[str] = set()
        for aln in alignments.values():
            all_taxa.update(aln.taxa_names)

        for cal_index, cal_raw in enumerate(cals_raw):
            parsed = self._parse_calibration(
                cal_raw, errors, all_taxa, f"calibrations[{cal_index}]"
            )
            # Calibration names become XML ids, so a repeat only surfaced much
            # later as "Duplicate XML ids generated: X, X.age, X.distr, ..."
            # with advice about renaming taxa -- sending the author to the wrong
            # place for what is a repeated `name:`.
            clash = [c.name for c in calibrations if c.name == parsed.name]
            if clash:
                raise ConfigError(
                    f"Duplicate calibration name: '{parsed.name}' is declared "
                    f"{len(clash) + 1} times (calibrations[{cal_index}]). Give every "
                    f"calibration a distinct 'name:'; the taxa may stay the same."
                )
            calibrations.append(parsed)

        # --- Calibration method ---
        cal_method_str = raw.get("calibration_method", "mrca_prior")
        calibration_method = ConfigParser._parse_enum(
            CalibrationMethod, cal_method_str, "calibration_method"
        )
        # The method must match the tree prior actually in force, otherwise
        # the calibrations can vanish entirely (e.g. calibrated_yule method
        # with a plain yule prior produces a Yule model with no MRCAPrior and
        # no CalibrationPoint) or be double-counted (MRCAPriors on top of a
        # CalibratedYuleModel's own CalibrationPoints).
        if (
            calibration_method == CalibrationMethod.CALIBRATED_YULE
            and tree_prior_type != TreePriorType.CALIBRATED_YULE
        ):
            raise ConfigError(
                "calibration_method: calibrated_yule requires tree_prior.type: "
                "calibrated_yule: the CalibratedYuleModel is itself a tree prior "
                "that carries the calibration points. With "
                f"tree_prior.type: {tree_prior_type.value} the calibration "
                "density would be silently absent from the model."
            )
        if (
            calibration_method == CalibrationMethod.MRCA_PRIOR
            and tree_prior_type == TreePriorType.CALIBRATED_YULE
        ):
            raise ConfigError(
                "tree_prior.type: calibrated_yule already carries its calibrations "
                "as CalibrationPoint children; calibration_method must be "
                "calibrated_yule here. With mrca_prior the node ages would be "
                "constrained twice (CalibrationPoints plus MRCAPriors)."
            )

        # --- Parameter priors ---
        parameter_priors = raw.get("parameter_priors", raw.get("priors", [])) or []
        for pp_index, pp in enumerate(parameter_priors):
            if not isinstance(pp, dict):
                raise ConfigError(f"parameter_priors[{pp_index}]: must be a mapping")
            self._check_keys(pp, "parameter_prior", f"parameter_priors[{pp_index}]")
            self._check_keys(
                pp.get("distribution", {}) or {},
                "distribution",
                f"parameter_priors[{pp_index}].distribution",
            )
            if "parameter" not in pp:
                raise ConfigError(f"parameter_priors[{pp_index}]: missing 'parameter'")
            # The same validation the calibration distributions get: unknown
            # keys are rejected instead of dropped, required keys are
            # enforced, numeric ranges are checked, and boolean flags go
            # through strict boolean coercion.
            pp_dist_raw = pp.get("distribution", {}) or {}
            pp_type = ConfigParser._norm_name(pp_dist_raw.get("type", ""))
            if pp_type:
                pp_params = dict(pp_dist_raw.get("parameters", {}) or {})
                pp_offset = float(self._as_num(pp_dist_raw, "offset", "distribution", 0.0) or 0.0)
                self._validate_distribution(
                    DistributionConfig(type=pp_type, parameters=pp_params, offset=pp_offset),
                    f"parameter_priors[{pp_index}] ({pp.get('parameter')})",
                )

        # --- Time scale.  With no calibration and an estimated clock rate the
        # node heights are only identifiable in expected-substitutions units:
        # that is a limitation of what the configuration can express, stated
        # here for the report, not an error to reject.  A fixed clock rate
        # with known units (substitutions per site per time unit) supplies the
        # absolute scale by itself, and tip dates or node calibrations supply
        # it too — so none of these combinations is refused.
        fixed_clock = all(
            (p.clock_model.clock_rate is not None and not p.clock_model.clock_rate.estimate)
            or p.clock_model.linked_to
            for p in partitions
        ) and any(p.clock_model.clock_rate is not None for p in partitions)
        if fixed_clock and not calibrations:
            self._time_scale_note = (
                "clock rate fixed and no node calibration supplied: the analysis "
                "is calibrated by the fixed clock rate alone; if its units are "
                "not substitutions per site per absolute time unit, node ages "
                "are in expected-substitution units"
            )

        # --- MCMC ---
        mcmc_raw = raw.get("mcmc", {}) or {}
        self._check_keys(mcmc_raw, "mcmc", "mcmc")
        mcmc = self._parse_mcmc(mcmc_raw)

        # --- Loggers ---
        loggers_raw = raw.get("loggers", {}) or {}
        self._check_keys(loggers_raw, "loggers", "loggers")
        for logger_name in ("trace_log", "tree_log", "screen_log"):
            if logger_name in loggers_raw:
                self._check_keys(loggers_raw[logger_name], "logger", f"loggers.{logger_name}")
        loggers = LoggerConfig(
            trace_log=dict(
                loggers_raw.get("trace_log", {"file_name": "output.$(seed).log", "log_every": 1000})
            ),
            tree_log=dict(
                loggers_raw.get(
                    "tree_log", {"file_name": "output.$(seed).trees", "log_every": 1000}
                )
            ),
            screen_log=dict(loggers_raw.get("screen_log", {"log_every": 10000})),
        )

        # --- Tip dates ---
        tip_dates = None
        td_raw = raw.get("tip_dates", {}) or {}
        self._check_keys(td_raw, "tip_dates", "tip_dates")
        if self._as_bool(td_raw, "enabled", False, "tip_dates"):
            tip_dates = self._parse_tip_dates(td_raw, partitions)

        # --- Initialization ---
        init_raw = raw.get("initialization", {}) or {}
        self._check_keys(init_raw, "initialization", "initialization")
        init_type_str = init_raw.get("tree_type", "random")
        parsed_init_type = ConfigParser._parse_enum(
            InitTreeType, init_type_str, "initialization.tree_type"
        )
        newick_path = init_raw.get("newick_file")
        newick_digest = None
        if newick_path:
            # Resolve like every other file in a config, and fail here rather
            # than at XML assembly with a bare FileNotFoundError traceback.
            candidate = Path(newick_path)
            if not candidate.is_absolute():
                candidate = self.base_dir / candidate
            if not candidate.exists():
                raise ConfigError(f"initialization.newick_file: file not found: {candidate}")
            newick_bytes = candidate.read_bytes()
            newick_path = str(candidate)
            # The starting tree is written into the XML, so it is part of the
            # analysis; only its type used to reach the fingerprint, letting two
            # different topologies share one identity.
            newick_digest = hashlib.sha256(newick_bytes).hexdigest()
        initialization = InitializationConfig(
            tree_type=parsed_init_type,
            newick_file=newick_path,
            newick_digest=newick_digest,
        )

        # --- Operator weights ---
        operator_weights = raw.get("operator_weights", {}) or {}

        # --- Diagnostics ---
        # Prior similarity is a descriptive, opt-in measure.  The old
        # `overlap_*` keys are accepted as aliases but never create a
        # conflict: two independent clades may legitimately share a similar
        # age prior, so similarity is not evidence of redundancy and must not
        # block generation.
        diag_raw = raw.get("diagnostics", {}) or {}
        self._check_keys(diag_raw, "diagnostics", "diagnostics")
        diagnostics = dict(diag_raw)
        legacy_keys = {
            "overlap_measure",
            "overlap_threshold",
            "relative_overlap_threshold",
        }
        if legacy_keys & set(diagnostics) and "prior_similarity" not in diagnostics:
            diagnostics["prior_similarity"] = True
        diagnostics["prior_similarity"] = self._as_bool(
            diagnostics, "prior_similarity", False, "diagnostics"
        )
        measure = str(diagnostics.get("similarity_measure", "relative")).lower()
        if measure not in ("relative", "absolute", "both"):
            raise ConfigError(
                "diagnostics.similarity_measure must be relative, absolute or both, "
                f"got {diagnostics.get('similarity_measure')!r}"
            )
        diagnostics["similarity_measure"] = measure
        # Legacy thresholds: retained for parsing, but remapped to the new
        # single similarity threshold.  `relative_overlap_threshold` is the
        # dimensionless ratio; `overlap_threshold` was in time units.
        if "similarity_threshold" not in diagnostics:
            if "relative_overlap_threshold" in diagnostics:
                diagnostics["similarity_threshold"] = self._as_num(
                    diagnostics, "relative_overlap_threshold", "diagnostics"
                )
                diagnostics["similarity_measure"] = "relative"
            elif "overlap_threshold" in diagnostics:
                diagnostics["similarity_threshold"] = self._as_num(
                    diagnostics, "overlap_threshold", "diagnostics"
                )
                diagnostics["similarity_measure"] = "absolute"
        if "similarity_threshold" in diagnostics:
            diagnostics["similarity_threshold"] = self._as_num(
                diagnostics, "similarity_threshold", "diagnostics"
            )
            if diagnostics["similarity_threshold"] <= 0:
                raise ConfigError("diagnostics.similarity_threshold must be > 0")
        elif diagnostics["prior_similarity"]:
            raise ConfigError(
                "diagnostics.prior_similarity is enabled but no "
                "diagnostics.similarity_threshold is given. The tool ships no "
                "calibrated default: choose a threshold explicitly, report its "
                "sensitivity, and treat the output as descriptive."
            )
        diagnostics["strict_distributions"] = self._as_bool(
            diagnostics, "strict_distributions", False, "diagnostics"
        )

        # --- Output ---
        output_raw = raw.get("output", {}) or {}
        self._check_keys(output_raw, "output", "output")
        # `None` when the configuration does not name an output file. This used
        # to default to "output.xml", which made `output.file` look declared
        # even when it was not, so a CLI that falls back to it would silently
        # write output.xml. The CLI now requires `-o` or an explicit
        # `output.file`, and names both in the error.
        metadata["output_file"] = output_raw.get("file")
        metadata["embed_fingerprint"] = self._as_bool(
            output_raw, "embed_fingerprint", True, "output"
        )

        if errors:
            raise ConfigError("; ".join(errors))

        config = BEASTConfig(
            metadata=metadata,
            partitions=partitions,
            all_alignments=list(alignments.values()),
            tree_prior_type=tree_prior_type,
            tree_prior_params=tree_prior_params,
            calibrations=calibrations,
            calibration_method=calibration_method,
            parameter_priors=parameter_priors,
            mcmc=mcmc,
            loggers=loggers,
            tip_dates=tip_dates,
            initialization=initialization,
            operator_weights=operator_weights,
            diagnostics=diagnostics,
        )
        self._validate_calibration_provenance(config)
        self._validate_calibration_node_semantics(config)
        self._validate_calibration_distribution_usage(config)
        self._validate_calibrated_yule_capabilities(config)
        return config

    # -- section helpers ----------------------------------------------------

    def _validate_tree_ref(self, tree_ref: Any, partition_id: str, known_ids: Set[str]) -> None:
        """Reject tree settings the generator cannot honour.

        ``tree: separate`` (and any partition-specific tree) was
        parsed, stored and then never read, so multi-locus analyses wanting
        *unlinked* topologies silently produced a fully linked single-tree
        analysis. Rather than keep that fail-open middle ground, the setting is
        now refused at parse time until per-partition trees are implemented.

        Args:
            tree_ref: Value of the partition's ``tree`` key.
            partition_id: Partition being validated.
            known_ids: Partition ids seen so far.

        Raises:
            ConfigError: If the requested tree is not the shared tree.
        """
        if tree_ref == "shared":
            return
        raise ConfigError(
            f"Partition '{partition_id}': tree: {tree_ref!r} requests a tree other than the "
            f"shared one, but Beast2Py assembles every partition on a single linked topology "
            f"(per-partition / unlinked trees are not implemented). Silently falling back to "
            f"the shared tree would turn an intended *BEAST-style multi-locus analysis into "
            f"a fully linked one, so this is an error. Remove the 'tree' key to analyse the "
            f"shared topology, or run one analysis per independent partition."
        )

    def _resolve_effective_sites(self, alignment, alignments):
        """Map an alignment to (source key, root-relative 1-based site set).

        Walks the ``data_id`` chain to the file-backed root, then replays every
        filter along the way in the coordinate space it actually applies to, so
        chained filters are compared against the sites they really keep.

        Args:
            alignment: The alignment a partition refers to.
            alignments: All parsed alignments, keyed by id.

        Returns:
            Tuple of a source key identifying the underlying sequence data and
            the set of *root-relative* site positions it contributes.
        """
        chain = []
        cur = alignment
        seen = set()
        while True:
            chain.append(cur)
            parent_id = getattr(cur, "data_id", None)
            if not parent_id or parent_id in seen or parent_id not in alignments:
                break
            seen.add(cur.id)
            cur = alignments[parent_id]
        chain.reverse()
        root = chain[0]

        sites = list(range(1, root.n_sites + 1))
        for stage in chain[1:]:
            expr = getattr(stage, "filter", None)
            if not expr:
                continue
            picked = ConfigParser.resolve_filter_sites(expr, len(sites), stage.id)
            sites = sorted(sites[i - 1] for i in picked if i - 1 < len(sites))
        source_key = getattr(root, "source_file", None) or root.id
        return source_key, set(sites)

    def _validate_partition_site_coverage(self, partitions, alignments) -> None:
        """Reject partitions that feed the same site into the likelihood twice.

        a comment here claimed this was already rejected, but no
        code implemented it, so copying one 898-site alignment into two
        partitions produced a working XML whose posterior is the true posterior
        squared -- over-confident, not sharper.

        Args:
            partitions: All parsed partitions.
            alignments: All parsed alignments.

        Raises:
            ConfigError: If two partitions cover a common site.
        """
        effective = {}
        for p in partitions:
            aln = alignments.get(p.id)
            if aln is None:
                continue
            effective[p.id] = self._resolve_effective_sites(aln, alignments)

        ids = sorted(effective)
        for i in range(len(ids)):
            for j in range(i + 1, len(ids)):
                a, b = ids[i], ids[j]
                (src_a, sites_a), (src_b, sites_b) = effective[a], effective[b]
                if src_a != src_b:
                    continue
                shared = sites_a & sites_b
                if shared:
                    sample = ", ".join(str(s) for s in sorted(shared)[:5])
                    raise ConfigError(
                        f"Partitions '{a}' and '{b}' both draw on the same sequence "
                        f"data ({src_a}) and share {len(shared)} site(s) (e.g. {sample}). "
                        f"Every site may enter the likelihood exactly once: duplicated "
                        f"or overlapping partitions raise the posterior to a power rather "
                        f"than sharpening it. Carve the source into disjoint subsets with "
                        f"'filter' (e.g. codon positions '1::3,2::3' and '3::3')."
                    )

    def _check_same_source_alignment(
        self,
        registered,
        declared,
        data_id: str,
        aln_id: str,
    ) -> None:
        """Reject a reused ``data_id`` that names different sequence data.

        The first registration of a ``data_id`` wins today, so a second file
        declared under the same id would have its data silently replaced by
        the first file's.  Content, taxa and data type must all agree.
        """
        problems = []
        if registered.data_type != declared.data_type:
            problems.append(
                f"data type {declared.data_type.value} vs already-registered "
                f"{registered.data_type.value}"
            )
        if registered.taxa_names != declared.taxa_names:
            problems.append("different taxon names or order")
        registered_seqs = {s.taxon: s.sequence for s in registered.sequences}
        declared_seqs = {s.taxon: s.sequence for s in declared.sequences}
        if registered_seqs != declared_seqs:
            problems.append("different sequence content")
        if problems:
            raise ConfigError(
                f"Alignment '{aln_id}': data_id '{data_id}' is already registered "
                f"for other sequence data ({'; '.join(problems)}). A data_id must "
                f"name one alignment: choose a distinct data_id, or point both "
                f"alignments at the same file."
            )

    def _validate_linked_model_consistency(self, partitions, partitions_raw, errors) -> None:
        """Enforce the contract that ``linked_to`` replaces the whole model.

        When a partition links its site or clock model to another partition the
        generator skips building its own model entirely, so a partial
        comparison of *some* declared fields could never be complete: any
        declared field the comparison forgot would be discarded without a
        word.  The reliable contract is therefore mutual exclusion —
        ``linked_to`` plus any other model key is a configuration error — and
        the documented style "link and declare nothing else" stays legal.

        Args:
            partitions: All parsed partitions.
            partitions_raw: The raw ``partitions`` list, for declared-key checks.
            errors: Accumulator list, extended in place.
        """
        raw_by_id = {r["id"]: r for r in partitions_raw if isinstance(r, dict) and "id" in r}

        for p in partitions:
            raw = raw_by_id.get(p.id, {})
            raw_sm = raw.get("site_model", {}) or {}
            raw_cm = raw.get("clock_model", {}) or {}

            sm_link = raw_sm.get("linked_to")
            if sm_link and sm_link in raw_by_id:
                extras = sorted(key for key in raw_sm if key != "linked_to")
                if extras:
                    errors.append(
                        f"Partition '{p.id}': site_model.linked_to '{sm_link}' "
                        f"replaces this partition's whole site model, so declaring "
                        f"{', '.join(extras)} alongside is not allowed: those "
                        f"settings would be silently discarded. Remove them, or "
                        f"drop the link and declare the model explicitly."
                    )

            cm_link = raw_cm.get("linked_to")
            if cm_link and cm_link in raw_by_id:
                extras = sorted(key for key in raw_cm if key != "linked_to")
                if extras:
                    errors.append(
                        f"Partition '{p.id}': clock_model.linked_to '{cm_link}' "
                        f"replaces this partition's whole clock model, so declaring "
                        f"{', '.join(extras)} alongside is not allowed: those "
                        f"settings would be silently discarded. Remove them, or "
                        f"drop the link and declare the model explicitly."
                    )

    @staticmethod
    def parse_filter_terms(expr: str, n_sites: int, aln_id: str) -> List[range]:
        """Parse a BEAST2 filter expression into 1-based inclusive ranges.

        Grammar (as implemented by FilteredAlignment.parseFilterSpec): a
        comma-separated list of singletons ``N``, ranges ``from-to`` with an
        optional ``\\step`` suffix, or iterators ``from:to:step`` where an empty
        ``to`` means "last site".

        Args:
            expr: The BEAST2 filter expression.
            n_sites: Site count the expression is validated against.
            aln_id: Alignment id used in error messages.

        Returns:
            List of ``range`` objects (upper bound exclusive) over 1-based
            site positions.

        Raises:
            ConfigError: If a term is malformed or addresses absent sites.
        """
        spans: List[range] = []
        for raw_token in expr.split(","):
            token = raw_token.strip()
            if not token:
                continue
            step = 1
            try:
                if "\\" in token:
                    head, tail = token.split("\\", 1)
                    step = int(tail)
                else:
                    head = token
                if "-" in head:
                    parts = head.split("-")
                    start = int(parts[0]) if parts[0] else 1
                    end = int(parts[1]) if len(parts) > 1 and parts[1] else n_sites
                elif head.count(":") >= 2:
                    parts = head.split(":")
                    start = int(parts[0]) if parts[0] else 1
                    end = int(parts[1]) if parts[1] else n_sites
                    step = int(parts[2]) if len(parts) > 2 and parts[2] else 1
                elif head.isdigit():
                    start = end = int(head)
                else:
                    raise ValueError
            except ValueError:
                raise ConfigError(
                    f"Alignment '{aln_id}': unparsable filter term '{raw_token}' in '{expr}'. "
                    f"Expected a site number, a 'from-to[\\step]' range, or a "
                    f"'from:to:step' iterator (empty parts take their defaults)."
                )
            if step < 1:
                raise ConfigError(f"Alignment '{aln_id}': filter step must be >= 1: '{expr}'")
            if start < 1 or end > n_sites or start > end:
                raise ConfigError(
                    f"Alignment '{aln_id}': filter '{expr}' addresses sites {start}-{end} "
                    f"outside a {n_sites}-site alignment"
                )
            spans.append(range(start, end + 1, step))
        return spans

    @classmethod
    def resolve_filter_sites(cls, expr: str, n_sites: int, aln_id: str) -> Set[int]:
        """Materialise the set of 1-based site positions a filter selects.

        Used both to validate an expression and, crucially, to compare the
        coverage of two partitions over a shared source alignment.
        """
        sites: Set[int] = set()
        for span in cls.parse_filter_terms(expr, n_sites, aln_id):
            sites.update(span)
        return sites

    def _validate_filter_sites(self, alignment, expr: str, aln_id: str) -> None:
        """Check a FilteredAlignment expression selects at least one site.

        Args:
            alignment: The filtered alignment (sequences come from its source).
            expr: The BEAST2 filter expression.
            aln_id: Alignment id for error messages.

        Raises:
            ConfigError: If the expression is malformed or selects no sites.
        """
        if not self.resolve_filter_sites(expr, alignment.n_sites, aln_id):
            raise ConfigError(
                f"Alignment '{aln_id}': filter '{expr}' selects no sites from a "
                f"{alignment.n_sites}-site alignment"
            )

    def _validate_tree_prior_params(self, tp_type: TreePriorType, params: Dict[str, Any]) -> None:
        """Range-check tree-prior parameters against their definitions.

        a birth-death prior with death_rate > birth_rate produced a
        ``birthDiffRate`` state node below its own lower bound and a
        ``relativeDeathRate`` above its upper bound, which BEAST2 rejects at
        run time while the generator exited 0.

        Args:
            tp_type: The tree prior type.
            params: Raw (unconverted) tree prior parameters.

        Raises:
            ConfigError: If a parameter is outside its defined domain.
        """

        def value_of(key: str, default: float) -> float:
            raw = params.get(key, default)
            if isinstance(raw, dict):
                return ConfigParser._num_or_default(raw, "value", f"tree_prior.{key}", default)
            try:
                return as_number(raw, f"tree_prior.{key}")
            except ValueError as exc:
                raise ConfigError(str(exc)) from exc

        if tp_type == TreePriorType.BIRTH_DEATH:
            birth = value_of("birth_rate", 1.0)
            death = value_of("death_rate", 0.5)
            if birth <= 0:
                raise ConfigError(
                    f"tree_prior.birth_rate: {birth} must be > 0 for a birth-death prior"
                )
            if death < 0:
                raise ConfigError(
                    f"tree_prior.death_rate: {death} must be >= 0 for a birth-death prior"
                )
            if death >= birth:
                raise ConfigError(
                    f"tree_prior: death_rate ({death}) must be smaller than birth_rate "
                    f"({birth}) for the BirthDeathGernhard08Model, whose parameters are "
                    f"birth - death (>= 0) and death / birth (< 1). A super-critical "
                    f"process (death >= birth) needs the BDSKY add-on "
                    f"(tree_prior.type: bd_skyline_serial), which parameterises "
                    f"birth, death and sampling rates separately."
                )
            sampling = value_of("sample_probability", value_of("sampling_rate", 1.0))
            if not 0.0 < sampling <= 1.0:
                raise ConfigError(
                    f"tree_prior.sample_probability: {sampling} must lie in (0, 1] "
                    f"(it is a sampling probability)"
                )
        if tp_type == TreePriorType.BD_SKYLINE_SERIAL:
            # (lower bound, upper bound, is the lower bound exclusive)
            for key, lo, hi, excl in (
                # A zero speciation rate makes the diversification process
                # degenerate, so birth_rate excludes 0. The others legitimately
                # take 0: death_rate 0 is pure birth, and BDSKY can parameterise
                # sampling through rho *or* sampling_rate, leaving the other at 0.
                ("birth_rate", 0.0, None, True),
                ("death_rate", 0.0, None, False),
                # BDSKY's samplingRate is a rate with time dimension, not a
                # proportion: it has no upper bound at 1 (rho is the
                # proportion input, below).  A change of time units changes
                # its legitimate values, so only non-negativity is enforced.
                ("sampling_rate", 0.0, None, False),
                ("rho", 0.0, 1.0, False),
            ):
                if key not in params:
                    continue
                val = value_of(key, 0.1)
                below = val <= lo if excl else val < lo
                if below or (hi is not None and val > hi):
                    bound = "inf" if hi is None else hi
                    interval = f"({lo}, {bound}]" if excl else f"[{lo}, {bound}]"
                    raise ConfigError(f"tree_prior.{key}: {val} must lie in {interval}")
        if tp_type == TreePriorType.COALESCENT_CONSTANT:
            if value_of("pop_size", 1.0) <= 0:
                raise ConfigError("tree_prior.pop_size must be > 0")
        if tp_type == TreePriorType.COALESCENT_EXPONENTIAL:
            if value_of("pop_size", 1.0) <= 0:
                raise ConfigError("tree_prior.pop_size must be > 0")
        if tp_type in (TreePriorType.YULE, TreePriorType.CALIBRATED_YULE):
            if value_of("birth_rate", 1.0) <= 0:
                raise ConfigError("tree_prior.birth_rate must be > 0")

    def _parse_tip_dates(
        self, td_raw: Dict[str, Any], partitions: List[Partition]
    ) -> TipDatesConfig:
        """Parse and validate a ``tip_dates`` block.

        Missing taxa are rejected rather than silently treated as
        contemporaneous samples, and an unrecognised ``trait_name`` is an
        error instead of producing valid-but-not-used XML.

        Args:
            td_raw: The raw tip_dates mapping.
            partitions: Parsed partitions, used to enumerate tip names.

        Returns:
            A validated TipDatesConfig.

        Raises:
            ConfigError: On an unknown trait name, unknown units, unknown or
                missing tip names, or non-numeric dates.
        """
        trait_name = td_raw.get("trait_name", "date-forward")
        if trait_name not in VALID_TRAIT_NAMES:
            raise ConfigError(
                f"tip_dates.trait_name: {trait_name!r} is not a name BEAST2 reads as a "
                f"date trait (valid: {', '.join(sorted(VALID_TRAIT_NAMES))}). Any other "
                f"trait is carried through the analysis without ever dating the tips."
            )
        units = td_raw.get("units", "year")
        if units not in VALID_DATE_UNITS:
            raise ConfigError(
                f"tip_dates.units: {units!r} invalid (valid: {', '.join(sorted(VALID_DATE_UNITS))})"
            )

        dates: Dict[str, float] = {}
        raw_dates = td_raw.get("dates", {}) or {}
        if not isinstance(raw_dates, dict):
            raise ConfigError("tip_dates.dates must be a mapping of taxon name to date")
        for taxon, value in raw_dates.items():
            dates[str(taxon)] = self._as_num({"d": value}, "d", f"tip_dates.dates.{taxon}")

        csv_file = td_raw.get("file")
        if csv_file:
            path = Path(csv_file)
            if not path.is_absolute():
                path = self.base_dir / path
            if not path.exists():
                raise ConfigError(f"tip_dates.file not found: {path}")
            dates.update(self._read_tip_date_csv(path))

        if not dates:
            raise ConfigError("tip_dates is enabled but no dates were supplied")

        all_taxa: Set[str] = set()
        for part in partitions:
            all_taxa.update(part.alignment.taxa_names)
        unknown = sorted(set(dates) - all_taxa)
        if unknown:
            raise ConfigError(
                f"tip_dates.dates names taxa absent from the alignments: {', '.join(unknown)}"
            )
        missing = sorted(all_taxa - set(dates))
        if missing:
            raise ConfigError(
                f"tip_dates.dates covers {len(dates)} of {len(all_taxa)} taxa; these are "
                f"missing: {', '.join(missing)}. BEAST2 treats an undated tip as sampled at "
                f"time zero, which silently turns those lineages into contemporaneous "
                f"samples. Supply a date for every tip, or disable tip_dates."
            )

        # Explicitly uncertain sampling dates: only these tips are given a
        # TipDatesRandomWalker.  A mapping gives one proposal window per taxon
        # (in the same units as the dates); a plain list uses a default window.
        uncertain: Dict[str, float] = {}
        raw_uncertain = td_raw.get("uncertain") or {}
        if isinstance(raw_uncertain, dict):
            entries: List[Tuple[str, Any]] = [
                (str(taxon), window) for taxon, window in raw_uncertain.items()
            ]
        elif isinstance(raw_uncertain, list):
            entries = [(str(taxon), 1.0) for taxon in raw_uncertain]
        else:
            raise ConfigError(
                "tip_dates.uncertain must be a mapping of taxon name to proposal "
                "window, or a list of taxon names"
            )
        for taxon, window in entries:
            taxon = str(taxon)
            if taxon not in dates:
                raise ConfigError(
                    f"tip_dates.uncertain names {taxon!r}, which has no entry in "
                    f"tip_dates.dates; only dated tips can be estimated"
                )
            window_value = self._as_num({"w": window}, "w", f"tip_dates.uncertain.{taxon}")
            if window_value <= 0:
                raise ConfigError(
                    f"tip_dates.uncertain.{taxon}: window must be > 0, got {window_value}"
                )
            uncertain[taxon] = window_value

        return TipDatesConfig(
            enabled=True,
            trait_name=trait_name,
            units=units,
            dates=dates,
            file=csv_file,
            uncertain=uncertain,
        )

    @staticmethod
    def _read_tip_date_csv(path: Path) -> Dict[str, float]:
        """Read a two-column taxon,date CSV of the BEAUti TipDateTree shape.

        Args:
            path: CSV path; a header line is skipped when non-numeric.

        Returns:
            Mapping of taxon name to numeric date.

        Raises:
            ConfigError: If a data row is unparsable.
        """
        import csv

        dates: Dict[str, float] = {}
        with open(path, newline="", encoding="utf-8") as handle:
            for row_index, row in enumerate(csv.reader(handle)):
                if not row:
                    continue
                if len(row) < 2:
                    raise ConfigError(f"{path}: row {row_index + 1} needs at least 2 columns")
                try:
                    dates[row[0].strip()] = float(row[1])
                except ValueError:
                    if row_index == 0:
                        continue  # header
                    raise ConfigError(
                        f"{path}: row {row_index + 1}: {row[1]!r} is not a numeric date"
                    )
        return dates

    def _validate_calibration_node_semantics(self, config: BEASTConfig) -> None:
        """Reject stem semantics that refer to a node that does not exist.

        A non-null taxon list that contains every alignment taxon also
        resolves to the root: MRCA(all taxa) = root.  Such a calibration has no
        parent (stem) node, exactly like ``taxa: null``.  The parser can only
        detect this once all alignments are known, which is here.

        Args:
            config: The assembled configuration.

        Raises:
            ConfigError: If a whole-ingroup calibration requests a stem node.
        """
        all_taxa = {
            taxon
            for alignment in getattr(config, "all_alignments", []) or []
            for taxon in alignment.taxa_names
        }
        if not all_taxa:
            return
        for cal in config.calibrations:
            if cal.taxa is None or not cal.use_originate:
                continue
            if set(cal.taxa) == all_taxa:
                raise ConfigError(
                    f"Calibration '{cal.name}': use_originate: true, but its taxon "
                    f"set contains every taxon in the analysis, so MRCA(taxa) is "
                    f"the root and has no parent (stem) node. Remove "
                    f"use_originate, or restrict the taxon set to a non-root clade."
                )

    def _validate_calibrated_yule_capabilities(self, config: BEASTConfig) -> None:
        """Reject settings CalibratedYuleModel cannot express.

        ``CalibratedYuleModel`` puts the calibration density inside the tree
        prior, and that model supports a strictly smaller feature set than an
        ``MRCAPrior``.  Every combination below used to be accepted, written to
        XML, and then either failed inside BEAST2 or -- worse -- ran while
        silently ignoring part of the configuration:

        * zero calibration points -- ``CalibratedYuleInitialTree.calibrations``
          is ``Validate.REQUIRED``, so the XML fails at initialisation;
        * ``tipsonly: true`` -- ``CalibrationPoint`` has no ``tipsonly`` input,
          so the sampling-time prior was dropped and the density attached to a
          tip of height 0;
        * ``monophyletic: false`` -- the model returns ``-inf`` for any
          non-monophyletic draw, i.e. the flag silently hardened into a hard
          constraint, the opposite of what BEAST2 does with an ``MRCAPrior``;
        * more than one calibration when any of them is a stem calibration --
          ``CalibratedYuleModel`` raises "calibration on parent for more than
          one clade";
        * ``tip_dates`` -- ``CalibratedYuleInitialTree`` overwrites the tip
          heights with a contemporaneous starting tree, so the dates are
          ignored without any BEAST2 warning.

        Args:
            config: The assembled configuration.

        Raises:
            ConfigError: For any of the combinations above.
        """
        if config.calibration_method != CalibrationMethod.CALIBRATED_YULE:
            return

        where = "calibration_method: calibrated_yule"
        if not config.calibrations:
            raise ConfigError(
                f"{where} requires at least one calibration point: "
                f"CalibratedYuleModel carries the calibration densities itself, and "
                f"BEAST2 refuses to initialise the starting tree when the list is "
                f"empty ('At least one input of name calibrations must be "
                f"specified'). Add a calibration, or use tree_prior.type: yule / "
                f"birth_death with calibration_method: mrca_prior."
            )

        for cal in config.calibrations:
            if cal.tipsonly:
                raise ConfigError(
                    f"{where} does not support tipsonly: true (calibration "
                    f"'{cal.name}'). CalibrationPoint has no tipsonly input, so the "
                    f"sampling-time prior used to be dropped and the density was "
                    f"attached to a tip of height 0, which makes the starting "
                    f"likelihood -inf. Use calibration_method: mrca_prior with "
                    f"tipsonly: true, or use tip_dates for sampling times."
                )
            if not cal.monophyletic:
                raise ConfigError(
                    f"{where} does not support monophyletic: false (calibration "
                    f"'{cal.name}'): CalibratedYuleModel returns -inf for any "
                    f"non-monophyletic draw, so the flag would be silently hardened "
                    f"into a hard constraint -- the opposite of what BEAST2 does with "
                    f"an MRCAPrior, which ignores such a calibration. Set "
                    f"monophyletic: true, or use calibration_method: mrca_prior to "
                    f"keep the soft behaviour."
                )

        stem = [cal.name for cal in config.calibrations if cal.use_originate]
        if len(config.calibrations) > 1 and stem:
            raise ConfigError(
                f"{where} supports a stem calibration (use_originate: true) only "
                f"when it is the single calibration point, but calibrations "
                f"{', '.join(stem)} request a stem and {len(config.calibrations)} "
                f"calibration points are declared: CalibratedYuleModel raises "
                f"'Sorry, not implemented: calibration on parent for more than one "
                f"clade'. Use crown calibrations (remove use_originate), keep a "
                f"single stem calibration, or switch to calibration_method: "
                f"mrca_prior."
            )

        tip_dates = getattr(config, "tip_dates", None)
        if tip_dates is not None and getattr(tip_dates, "enabled", False):
            raise ConfigError(
                f"{where} cannot be combined with tip_dates: BEAST2's "
                f"CalibratedYuleInitialTree replaces the tip heights with a "
                f"contemporaneous starting tree, so the sampling dates are "
                f"silently ignored (BEAST2 does not warn about it). Use "
                f"tree_prior.type: birth_death with calibration_method: "
                f"mrca_prior for tip-dated analyses."
            )

    def _validate_shared_taxon_space(
        self, alignments: Dict[str, Any], partitions: List[Partition]
    ) -> None:
        """Require every alignment and partition to share one taxon set.

        Beast2Py emits a single linked tree for the whole analysis, so the tree's
        TaxonSet is one set of taxon names, not one per alignment. Alignments
        with different taxon sets therefore used to be accepted at parse time
        and only fail inside BEAST2 ("Could not find sequence ... in the
        alignment"), long after the configuration was called valid.  The check
        compares the taxon *names* as sets, because that is exactly what BEAST2
        resolves; order and count alone are not enough.

        Every declared alignment is checked, including one that no partition
        uses: it still contributes a ``<data>`` element and its sequences must
        belong to the shared tree.

        Args:
            alignments: Parsed alignments keyed by id, in declaration order.
            partitions: The parsed partitions, in declaration order.

        Raises:
            ConfigError: When any alignment disagrees with the reference set.
        """
        if not alignments:
            return
        reference_id = next(iter(alignments))
        reference_taxa = set(alignments[reference_id].taxa_names)
        partitions_by_alignment: Dict[str, List[str]] = {}
        for part in partitions:
            partitions_by_alignment.setdefault(part.alignment.id, []).append(part.id)

        problems: List[str] = []
        for aln_id, alignment in alignments.items():
            if aln_id == reference_id:
                continue
            taxa = set(alignment.taxa_names)
            if taxa == reference_taxa:
                continue
            missing = sorted(reference_taxa - taxa)
            extra = sorted(taxa - reference_taxa)
            detail = []
            if missing:
                detail.append(f"missing {', '.join(missing)}")
            if extra:
                detail.append(f"unexpected {', '.join(extra)}")
            used = partitions_by_alignment.get(aln_id, [])
            suffix = f" (partition {', '.join(repr(p) for p in used)})" if used else ""
            problems.append(f"alignment '{aln_id}'{suffix} has {'; '.join(detail)}")
        if not problems:
            return

        raise ConfigError(
            "Alignments do not share a taxon set: "
            + "; ".join(problems)
            + f". The reference alignment '{reference_id}' has "
            + f"[{', '.join(sorted(reference_taxa))}]. Beast2Py assembles every "
            "alignment and partition on one shared tree, so that tree's TaxonSet "
            "is this single common taxon set and cannot be chosen per alignment; "
            "BEAST2 would otherwise reject the analysis later with 'Could not "
            "find sequence ... in the alignment'. Give every alignment exactly "
            "the same taxon names, or run one analysis per taxon set."
        )

    def _validate_calibration_distribution_usage(self, config: BEASTConfig) -> None:
        """Check whether a distribution is appropriate for a node age.

        The check is about the *use* of the distribution, not whether BEAST2
        can parse it.  A Beta without offset lives on [0, 1], which on a Ma
        axis is a one-million-year window at the present; Poisson is discrete
        and has no continuous density on a divergence-time axis; OneOnX is
        improper and its mean/quantiles do not exist.  All three are legal
        BEAST2 priors and are reported as warnings by default; projects that
        declare ``diagnostics.strict_distributions: true`` turn them into
        errors.  Beta + offset and all ordinary continuous age priors pass
        without comment.

        Args:
            config: The assembled configuration, including its diagnostics
                block and calibrations.

        Raises:
            ConfigError: In strict mode, for a distribution the project does
                not accept as a node-age prior.
        """
        import math

        strict = bool((config.diagnostics or {}).get("strict_distributions", False))
        for cal in config.calibrations:
            dist = cal.distribution
            if dist is None or cal.tipsonly:
                continue
            for key, value in (dist.parameters or {}).items():
                if isinstance(value, bool):
                    continue
                try:
                    numeric = float(value)
                except (TypeError, ValueError):
                    continue
                if not math.isfinite(numeric):
                    message = (
                        f"Calibration '{cal.name}': {dist.type}.{key} = {value!r} is "
                        f"not finite. BEAST2 will accept the value and then fail or "
                        f"sample an improper density."
                    )
                    if strict:
                        raise ConfigError(message)
                    warnings.warn(message, stacklevel=2)

            dt = dist.type.lower()
            problem = None
            if dt == "beta" and float(dist.offset or 0.0) == 0.0:
                problem = (
                    "Beta without offset has support [0, 1] in the current time "
                    "unit (Ma here unless the whole analysis uses another unit). "
                    "That is a one-Ma window at the present, usually not the "
                    "intended node-age prior. A Beta with an offset o has support "
                    "[o, o+1]; use a distribution whose support matches the fossil "
                    "evidence, or state explicitly why a [0, 1] Ma window is meant."
                )
            elif dt == "poisson":
                problem = (
                    "Poisson is a discrete count distribution. BEAST2 accepts it as "
                    "a node-age prior, but a divergence time in Ma is continuous, so "
                    "the density is a point mass on integer ages. Use it only if a "
                    "discrete time model is intended and documented."
                )
            elif dt == "one_on_x":
                problem = (
                    "OneOnX is an improper prior (density proportional to 1/x) whose "
                    "mean and quantiles are undefined. It can be parsed, but its "
                    "effective prior cannot be summarised and calibration checks "
                    "report it as unchecked. Prefer a proper age prior."
                )
            if problem:
                message = f"Calibration '{cal.name}': {problem}"
                if strict:
                    raise ConfigError(message)
                warnings.warn(message, stacklevel=2)

    def _validate_calibration_provenance(self, config: BEASTConfig) -> None:
        """Cross-check recorded fossil ages against the prior that is used.

        ``provenance.original_age_min/max`` were parsed and stored
        but never compared with the distribution's support, so a calibration
        recorded as ">= 5.5 Ma" could carry a prior with ~98% of its mass below
        the fossil's age without any complaint.

        Args:
            config: The assembled configuration.

        Raises:
            ConfigError: If the prior's 95% interval lies wholly outside the
                recorded fossil range.
        """
        from .utils import compute_distribution_stats

        for cal in config.calibrations:
            prov = cal.provenance
            if prov is None or cal.distribution is None:
                continue
            if prov.original_age_min is None and prov.original_age_max is None:
                continue
            # A *soft* bound is allowed to put most of its mass outside the
            # fossil range: that is precisely the BEAST2 convention (e.g. a
            # lognormal whose 2.5% quantile sits at the hard minimum). Only a
            # calibration declared "hard" must actually contain the evidence it
            # cites, so soft cases are reported as warnings, not errors.
            hard = str(prov.calibration_type).lower() == "hard"
            try:
                stats = compute_distribution_stats(
                    cal.distribution.type, cal.distribution.parameters, cal.distribution.offset
                )
            except ValueError:
                continue  # improper distributions (OneOnX) are already excluded
            lo, hi = stats["hpd_lower"], stats["hpd_upper"]
            # An offset distribution is a minimum-style prior: the fossil gives
            # a lower bound, and the divergence is allowed to be older than the
            # fossil's own age bracket.  Checking the maximum side against a
            # bracket that is itself the fossil's age would flag the intended
            # soft upper tail as an error, so only the minimum side is used
            # here.  Distributions without an offset keep both checks.
            minimum_style = float(cal.distribution.offset or 0.0) > 0.0
            problem = None
            if prov.original_age_min is not None and hi < float(prov.original_age_min):
                problem = (
                    f"provenance records an original minimum age of "
                    f"{prov.original_age_min} but the 95% interval of the "
                    f"{cal.distribution.type} prior is [{lo:.3g}, {hi:.3g}], i.e. entirely "
                    f"younger than the fossil"
                )
            elif (
                not minimum_style
                and prov.original_age_max is not None
                and lo > float(prov.original_age_max)
            ):
                problem = (
                    f"provenance records an original maximum age of "
                    f"{prov.original_age_max} but the 95% interval of the "
                    f"{cal.distribution.type} prior is [{lo:.3g}, {hi:.3g}], i.e. entirely "
                    f"older than the fossil"
                )
            if problem:
                message = f"Calibration '{cal.name}': {problem}."
                if hard:
                    raise ConfigError(
                        message + " A hard-bound calibration must contain the age it claims to "
                        "enforce; either change calibration_type to soft (with a "
                        "soft-bound distribution) or move the prior."
                    )
                warnings.warn(
                    message + " Acceptable for a soft bound (the fossil minimum is imposed "
                    "softly), but the recorded range and the prior should be "
                    "explained together in the methods text.",
                    stacklevel=2,
                )

    def _parse_site_model(
        self,
        sm_raw: Dict[str, Any],
        errors: List[str],
        partition_id: str,
        alignment: Any = None,
    ) -> SiteModelConfig:
        """Parse site model configuration.

        Args:
            sm_raw: Raw ``site_model`` mapping.
            errors: Accumulator for recoverable messages.
            partition_id: Partition being parsed.
            alignment: Parsed alignment, used for the data-type / model-family
                cross-check.

        Returns:
            A SiteModelConfig.

        Raises:
            ConfigError: On unknown keys, an unknown model, or an inconsistent
                data type / alphabet / model family triple.
        """
        self._check_keys(sm_raw, "site_model", f"Partition '{partition_id}': site_model")
        subst_raw = sm_raw.get("substitution_model", {}) or {}
        if not isinstance(subst_raw, dict):
            raise ConfigError(f"Partition '{partition_id}': substitution_model must be a mapping")

        # Validate substitution model type
        sm_type = self._canonical_name(
            subst_raw.get("type", "hky"),
            self.VALID_SUBSTITUTION_MODELS,
            "substitution model",
            f"Partition '{partition_id}'",
        )

        # Validate substitution-model keys against the registry's parameter list
        from .registry import ModelRegistry

        model_spec = ModelRegistry.get_substitution_model(sm_type) or {}
        allowed = {"type", "rates", "frequencies"} | set(model_spec.get("params", {}))
        unknown = sorted(set(subst_raw) - allowed)
        if unknown:
            raise ConfigError(
                f"Partition '{partition_id}': substitution_model '{sm_type}' has unknown "
                f"key(s) {', '.join(unknown)} (allowed: {', '.join(sorted(allowed))})"
            )
        for key, val in subst_raw.items():
            if isinstance(val, dict):
                where_param = f"Partition '{partition_id}': substitution_model.{key}"
                self._check_keys(val, "parameter", where_param)
                # Only the key names were checked, so `kappa: {value: .inf}`
                # survived parsing and blew up during XML assembly as a raw
                # "cannot convert float infinity to integer" traceback.
                if (
                    "value" in val
                    and val["value"] is not None
                    and not isinstance(val["value"], str)
                ):
                    try:
                        num = as_number(val["value"], f"{where_param}.value")
                    except ValueError as exc:
                        raise ConfigError(str(exc)) from exc
                    self._finite(where_param, num)
                    self._check_bound(where_param, num, val.get("lower"), val.get("upper"))
        # A rates vector is only meaningful where all six exchangeabilities are
        # free; catching it here turns "the generator raised later, or worse
        # ignored it" into a parse-time message naming the model.
        if "rates" in subst_raw and sm_type not in ("gtr", "sym"):
            raise ConfigError(
                f"Partition '{partition_id}': substitution_model '{sm_type}' has no free "
                f"rateAC..rateGT vector; only gtr and sym accept 'rates'. Use the model's "
                f"own named rate parameters (kappa for hky, kappa1/kappa2 for tn93, "
                f"rateAG/rateCT/rateTransversions1-2 for tim, rateAC/AT/CG/GT/"
                f"rateTransitions for tvm)."
            )

        # --- Three-way cross-check: declared data type x model family x the
        # alphabet actually observed in the alignment ---
        if model_spec.get("is_aminoacid") and (
            alignment is None or alignment.data_type.value != "aminoacid"
        ):
            raise ConfigError(
                f"Partition '{partition_id}': model '{sm_type}' is an amino-acid "
                f"substitution model (a 20 x 20 exchangeability matrix) and is undefined on "
                f"{'' if alignment is None else alignment.data_type.value} data. Set the "
                f"alignment's data_type to aminoacid or choose a nucleotide model."
            )
        if not model_spec.get("is_aminoacid") and alignment is not None:
            if alignment.data_type.value == "aminoacid":
                raise ConfigError(
                    f"Partition '{partition_id}': model '{sm_type}' is a nucleotide model "
                    f"(its parameters such as kappa are transition/transversion ratios, which "
                    f"have no meaning for 20-state amino-acid data) but the alignment is "
                    f"declared aminoacid. Use WAG/JTT/Dayhoff/Blosum62/CPREV/MTREV."
                )
        if alignment is not None and alignment.data_type.value == "aminoacid":
            observed = set(alignment.observed_characters or "")
            nucleotide_only = {"A", "C", "G", "T", "U"}
            if observed and observed <= nucleotide_only:
                raise ConfigError(
                    f"Partition '{partition_id}': the alignment is declared aminoacid but only "
                    f"contains the characters {''.join(sorted(observed))}, i.e. a nucleotide "
                    f"alphabet. Either data_type is wrong or the wrong file was referenced."
                )

        # Parse gamma categories
        gamma_cats = self._as_num(sm_raw, "gamma_categories", f"'{partition_id}'.site_model", 0)
        if gamma_cats != int(gamma_cats) or int(gamma_cats) < 0 or int(gamma_cats) > 100:
            raise ConfigError(
                f"Partition '{partition_id}': gamma_categories must be a non-negative integer, "
                f"got {sm_raw.get('gamma_categories')!r}"
            )
        gamma_cats = int(gamma_cats)
        if "gamma_shape" in sm_raw and gamma_cats <= 1:
            raise ConfigError(
                f"Partition '{partition_id}': gamma_shape was supplied but "
                f"gamma_categories is {gamma_cats}. SiteModel.java documents the shape input "
                f"as 'Ignored if gammaCategoryCount 1 or less', so an estimated shape would "
                f"be a pure prior random walk that contributes nothing to the likelihood "
                f"while still appearing as a column in the trace."
            )

        # Parse gamma shape: only meaningful when there is more than one
        # category. SiteModel.java documents the shape input as 'Ignored if
        # gammaCategoryCount 1 or less', so with a single category no shape
        # parameter is created at all — an estimated one would be a pure
        # prior random walk contributing nothing to the likelihood.
        gamma_shape = None
        if gamma_cats > 1:
            gs_raw = sm_raw.get("gamma_shape")
            if gs_raw:
                gamma_shape = self._parse_real_parameter(gs_raw, f"'{partition_id}'.gamma_shape")
            else:
                gamma_shape = RealParameter(value=0.5, lower=0.0, upper=None)

        # Parse proportion invariant
        prop_inv = None
        pi_raw = sm_raw.get("proportion_invariant")
        if pi_raw:
            prop_inv = self._parse_real_parameter(pi_raw, f"'{partition_id}'.proportion_invariant")

        return SiteModelConfig(
            substitution_model=subst_raw,
            gamma_categories=gamma_cats,
            gamma_shape=gamma_shape,
            proportion_invariant=prop_inv,
            linked_to=sm_raw.get("linked_to"),
        )

    def _parse_clock_model(
        self,
        cm_raw: Dict[str, Any],
        errors: List[str],
        partition_id: str,
    ) -> ClockModelConfig:
        """Parse clock model configuration."""
        self._check_keys(cm_raw, "clock_model", f"Partition '{partition_id}': clock_model")
        cm_type_str = self._canonical_name(
            cm_raw.get("type", "strict"),
            self.VALID_CLOCK_MODELS,
            "clock model",
            f"Partition '{partition_id}'",
        )

        prefix = f"Partition '{partition_id}': clock_model"
        clock_rate = None
        if "clock_rate" in cm_raw:
            clock_rate = self._parse_real_parameter(cm_raw["clock_rate"], f"{prefix}.clock_rate")

        ucld_mean = None
        ucld_stdev = None
        if cm_type_str in ("ucln", "uce"):
            if "ucld_mean" in cm_raw:
                ucld_mean = self._parse_real_parameter(cm_raw["ucld_mean"], f"{prefix}.ucld_mean")
            if "ucld_stdev" in cm_raw:
                ucld_stdev = self._parse_real_parameter(
                    cm_raw["ucld_stdev"], f"{prefix}.ucld_stdev"
                )
        else:
            for stray in ("ucld_mean", "ucld_stdev"):
                if stray in cm_raw:
                    raise ConfigError(
                        f"{prefix}.{stray} only applies to the ucln/uce clocks; the "
                        f"{cm_type_str} clock has no such parameter"
                    )

        linked_to = cm_raw.get("linked_to")

        return ClockModelConfig(
            type=ClockModelType(cm_type_str),
            clock_rate=clock_rate,
            ucld_mean=ucld_mean,
            ucld_stdev=ucld_stdev,
            linked_to=linked_to,
        )

    def _parse_calibration(
        self,
        cal_raw: Dict[str, Any],
        errors: List[str],
        all_taxa: set,
        where: str,
        check_taxa: bool = True,
    ) -> CalibrationPoint:
        """Parse a calibration point.

        Args:
            cal_raw: Raw calibration mapping.
            errors: Accumulator for recoverable messages.
            all_taxa: Taxon names present across the alignments.
            where: Location used in error messages.
            check_taxa: Whether to verify taxon membership. Standalone
                calibration files are parsed before any alignment is known, so
                they pass ``False`` and get the check later.

        Returns:
            A validated CalibrationPoint. It never returns ``None``: every
            rejected calibration raises, so a caller may use the result without
            re-checking it.

        Raises:
            ConfigError: On any structural, boolean, taxon or distribution
                problem, including an inverted ``uniform`` bound.
        """
        if not isinstance(cal_raw, dict):
            raise ConfigError(f"{where}: must be a mapping")
        self._check_keys(cal_raw, "calibration", where)
        name = cal_raw.get("name", "")
        if not name:
            raise ConfigError(f"{where}: missing 'name'")

        taxa = cal_raw.get("taxa")
        if taxa is not None and check_taxa:
            unknown = [t for t in taxa if t not in all_taxa]
            if unknown:
                raise ConfigError(
                    f"Calibration '{name}': taxon(s) {', '.join(map(str, unknown))} not found "
                    f"in any alignment"
                )

        monophyletic = self._as_bool(cal_raw, "monophyletic", True, where)
        use_originate = self._as_bool(cal_raw, "use_originate", False, where)
        tipsonly = self._as_bool(cal_raw, "tipsonly", False, where)

        # Crown/stem semantics.  MRCAPrior resolves use_originate=true to
        # parent(MRCA(taxa)); the root has no parent, so root + originate is
        # not a stem calibration, it is undefined.  Silently dropping the
        # flag (the old behaviour when taxa was null) produced XML that
        # calibrated a different node than the YAML described.
        if taxa is None and use_originate:
            raise ConfigError(
                f"Calibration '{name}': use_originate: true requires a taxon set, "
                f"but this calibration has taxa: null and therefore refers to the "
                f"root. The root has no parent (stem) node, so 'root + originate' "
                f"is undefined. Remove use_originate or calibrate a non-root clade."
            )
        if tipsonly and use_originate:
            raise ConfigError(
                f"Calibration '{name}': use_originate cannot be combined with "
                f"tipsonly: true. A tip date is attached to a tip, which has no "
                f"stem node; BEAST2's TipDatesRandomWalker handles the tip date."
            )
        if tipsonly and taxa is None:
            raise ConfigError(
                f"Calibration '{name}': tipsonly: true requires a taxon list of "
                f"tips; taxa: null refers to the root, not to a tip."
            )
        if use_originate and taxa is not None and len(set(taxa)) < 2:
            raise ConfigError(
                f"Calibration '{name}': use_originate: true requires at least two "
                f"taxa; a single taxon has no clade MRCA whose parent could be "
                f"calibrated."
            )

        # Parse distribution
        dist = None
        dist_raw = cal_raw.get("distribution")
        hp_raw: Dict[str, Any] = {}
        if dist_raw:
            if not isinstance(dist_raw, dict):
                raise ConfigError(f"Calibration '{name}': distribution must be a mapping")
            self._check_keys(dist_raw, "distribution", f"Calibration '{name}': distribution")
            dist_type = self._canonical_name(
                dist_raw.get("type", ""),
                self.VALID_DISTRIBUTIONS,
                "distribution type",
                f"Calibration '{name}'",
            )
            parameters = dict(dist_raw.get("parameters", {}) or {})
            offset = self._as_num(dist_raw, "offset", f"Calibration '{name}'", 0.0) or 0.0
            dist = DistributionConfig(type=dist_type, parameters=parameters, offset=float(offset))
            self._validate_distribution(dist, f"Calibration '{name}'")
            hp_raw = dist_raw.get("hyperpriors", {}) or {}

        # Parse provenance
        provenance = None
        prov_raw = cal_raw.get("provenance")
        if prov_raw:
            if not isinstance(prov_raw, dict):
                raise ConfigError(f"Calibration '{name}': provenance must be a mapping")
            self._check_keys(prov_raw, "provenance", f"Calibration '{name}': provenance")
            # Values are folded and whitelisted exactly like the key names. An
            # unrecognised ``calibration_type`` used to reach the soft branch, so
            # the hard-bound check -- the one that *stops* a file being written --
            # was reachable only by accident of spelling.
            prov_where = f"Calibration '{name}': provenance"
            source_raw = prov_raw.get("source", "")
            source = (
                self._canonical_name(
                    source_raw, self.VALID_PROVENANCE_SOURCES, "source", prov_where
                )
                if str(source_raw or "") != ""
                else ""
            )
            type_raw = prov_raw.get("calibration_type", "soft")
            calibration_type = self._canonical_name(
                type_raw, self.VALID_CALIBRATION_TYPES, "calibration_type", prov_where
            )
            provenance = Provenance(
                source=source,
                reference=prov_raw.get("reference", ""),
                calibration_type=calibration_type,
                original_age_min=self._as_num(
                    prov_raw, "original_age_min", f"Calibration '{name}': provenance"
                ),
                original_age_max=self._as_num(
                    prov_raw, "original_age_max", f"Calibration '{name}': provenance"
                ),
                notes=str(prov_raw.get("notes", "") or ""),
            )
            if provenance.original_age_min is not None and provenance.original_age_max is not None:
                if provenance.original_age_min > provenance.original_age_max:
                    raise ConfigError(
                        f"Calibration '{name}': provenance.original_age_min "
                        f"({provenance.original_age_min}) exceeds original_age_max "
                        f"({provenance.original_age_max})"
                    )

        # Parse hyperpriors
        hyperpriors = self._parse_distribution_hyperpriors(dist, hp_raw, name)

        return CalibrationPoint(
            name=name,
            taxa=taxa,
            monophyletic=monophyletic,
            distribution=dist,
            use_originate=use_originate,
            tipsonly=tipsonly,
            provenance=provenance,
            hyperpriors=hyperpriors,
        )

    def _parse_distribution_hyperpriors(
        self,
        dist: Optional[DistributionConfig],
        hp_raw: Dict[str, Any],
        name: str,
    ) -> Dict[str, HyperpriorConfig]:
        """Parse a calibration distribution's ``hyperpriors`` block.

        Shared by the full configuration path and the calibration-only YAML
        used by ``quick`` mode, so a hyperprior accepted in one is accepted in
        the other.
        """
        hyperpriors: Dict[str, HyperpriorConfig] = {}
        for param_name, hp_config in (hp_raw or {}).items():
            where_hp = f"Calibration '{name}': hyperpriors.{param_name}"
            if not isinstance(hp_config, dict):
                raise ConfigError(f"{where_hp}: must be a mapping")
            self._check_keys(hp_config, "hyperprior", where_hp)
            hp_type = self._canonical_name(
                hp_config.get("type", "uniform"),
                self.VALID_DISTRIBUTIONS,
                "distribution type",
                where_hp,
            )
            if param_name not in (dist.parameters if dist else {}):
                raise ConfigError(
                    f"{where_hp}: '{param_name}' is not a parameter of the "
                    f"{dist.type if dist else 'absent'} distribution"
                )
            hp_dist = DistributionConfig(
                type=hp_type,
                parameters=dict(hp_config.get("parameters", {}) or {}),
                offset=float(self._as_num(hp_config, "offset", where_hp, 0.0) or 0.0),
            )
            self._validate_distribution(hp_dist, f"Calibration '{name}' hyperprior {param_name}")
            hyperpriors[param_name] = HyperpriorConfig(
                type=hp_type, parameters=hp_dist.parameters, offset=hp_dist.offset
            )
        return hyperpriors

    def _validate_distribution(self, dist: DistributionConfig, where: str) -> None:
        """Range-check a parametric distribution.

        ``uniform {lower: 20, upper: 5}`` produced a Uniform whose
        density is undefined (zero) everywhere, with exit code 0.

        Args:
            dist: The parsed distribution configuration.
            where: Location used in error messages.

        Raises:
            ConfigError: If a parameter is outside its admissible domain.
        """
        params = dist.parameters

        # ---- legacy aliases ------------------------------------------------
        # ``min``/``max`` were whitelisted for ``uniform`` but the required-key
        # check rejected them first, so the documented spelling could never be
        # used and the fallback below was dead code.  They are accepted and
        # normalised here instead, with a deprecation warning, so a config that
        # used them keeps working and states which spelling to migrate to.
        if dist.type == "uniform":
            for alias, canonical_key in (("min", "lower"), ("max", "upper")):
                if alias not in params:
                    continue
                value = params.pop(alias)
                if canonical_key in params:
                    raise ConfigError(
                        f"{where}: uniform declares both '{canonical_key}' and its "
                        f"deprecated alias '{alias}'; keep only '{canonical_key}'."
                    )
                params[canonical_key] = value
                warnings.warn(
                    f"{where}: uniform parameter '{alias}' is deprecated; use "
                    f"'{canonical_key}' instead. The alias is accepted for "
                    f"compatibility and will be removed in a future release.",
                    DeprecationWarning,
                    stacklevel=2,
                )

        # ---- parameter key closure  ---------------------------
        # Unknown and missing keys used to pass straight through: `Sdeg: 0.4`
        # emitted a LogNormal carrying only M, BEAST2 then sampled its own
        # default S=1.0, and every gate -- BEAST2 included -- stayed green on
        # a different prior than the one the user wrote.
        from .registry import ModelRegistry

        registry_spec = ModelRegistry.get_distribution_spec(dist.type) or {}
        canonical = set(registry_spec.get("params", {})) | set(registry_spec.get("bool_attrs", {}))
        allowed = canonical | self.DISTRIBUTION_EXTRA_KEYS.get(dist.type, set())
        unknown = set(params) - allowed
        if unknown:
            raise ConfigError(
                f"{where}: {dist.type} accepts "
                f"{sorted(canonical) or 'no parameters'}, but got unrecognised "
                f"key(s) {sorted(unknown)}. An unknown key is dropped without a "
                f"word and BEAST2 substitutes its own default, so the prior that "
                f"gets sampled is not the prior you wrote."
            )
        missing = self.DISTRIBUTION_REQUIRED.get(dist.type, set()) - set(params)
        if missing:
            raise ConfigError(
                f"{where}: {dist.type} is missing required "
                f"parameter(s) {sorted(missing)}; BEAST2 would silently fall back "
                f"to its own defaults and sample a different prior."
            )

        # ``None`` means "any finite real"; a pair is an inclusive lower bound
        # and an optional upper bound.
        ranges: Dict[str, Dict[str, Optional[Tuple[float, Optional[float]]]]] = {
            "normal": {"mean": None, "sigma": (0.0, None)},
            "lognormal": {"S": (0.0, None)},  # M is a log-scale mean: any real value
            "uniform": {"lower": None, "upper": None},
            "exponential": {"mean": (0.0, None)},
            "gamma": {"alpha": (0.0, None), "beta": (0.0, None)},
            "beta": {"alpha": (0.0, None), "beta": (0.0, None)},
            "laplace": {"mu": None, "scale": (0.0, None)},
            "inverse_gamma": {"alpha": (0.0, None), "beta": (0.0, None)},
            "poisson": {"lambda": (0.0, None)},
            "chi_square": {"dof": (0.0, None)},
            "one_on_x": {},
        }
        spec = ranges[dist.type]

        for key, range_spec in spec.items():
            if key not in params:
                continue
            try:
                val = as_number(params[key], f"{where}: {key}")
            except ValueError as exc:
                raise ConfigError(str(exc)) from exc
            if range_spec is None:
                continue
            lo, hi = range_spec
            if lo is not None and val <= lo:
                raise ConfigError(f"{where}: {dist.type}.{key} = {val} must be > {lo}")
            if hi is not None and val >= hi:
                raise ConfigError(f"{where}: {dist.type}.{key} = {val} must be < {hi}")
        if dist.type == "uniform":
            lower = params.get("lower", params.get("min"))
            upper = params.get("upper", params.get("max"))
            if lower is None or upper is None:
                raise ConfigError(f"{where}: uniform requires both 'lower' and 'upper'")
            lo = as_number(lower, f"'{where}'.uniform.lower")
            hi = as_number(upper, f"'{where}'.uniform.upper")
            if lo + dist.offset >= hi + dist.offset:
                raise ConfigError(
                    f"{where}: uniform lower ({lo}) must be strictly below "
                    f"upper ({hi}); as given, the density is zero on the whole support."
                )
        if dist.type == "chi_square":
            dof = params.get("dof")
            if dof is not None:
                value = as_number(dof, f"'{where}'.chi_square.dof")
                if value != int(value):
                    raise ConfigError(
                        f"{where}: chi_square.dof = {value} must be an "
                        f"integer; BEAST2's ChiSquare takes an IntegerParameter."
                    )
        if dist.type == "lognormal":
            for flag in ("mean_in_real_space",):
                if flag in params:
                    try:
                        params[flag] = as_strict_bool(params[flag], f"'{where}'.{flag}")
                    except ValueError as exc:
                        raise ConfigError(str(exc)) from exc
            # M is the *log*-scale mean (median = exp(M)) unless
            # meanInRealSpace is set, in which case BEAST2 rescales it and M must
            # be a positive real-space mean.
            if params.get("mean_in_real_space") and "M" in params:
                if as_number(params["M"], f"'{where}'.lognormal.M") <= 0:
                    raise ConfigError(
                        f"{where}: lognormal M must be > 0 when "
                        f"mean_in_real_space is true (M is then the real-space mean). "
                        f"With mean_in_real_space false, M is the log-scale mean and any "
                        f"real value is valid."
                    )

    @staticmethod
    def _num_or_default(raw: Dict[str, Any], key: str, where: str, default: float) -> float:
        """Read a number, substituting *default* only when the key is absent.

        ``x or default`` also swallows 0 and None, which silently overrode an
        author's explicit value and made the range guards that follow it
        unreachable -- an explicit ``0`` never reached them, because the default
        had already been substituted for it.  Defaulting therefore happens only
        when the key is absent.

        Args:
            raw: The mapping to read.
            key: The key to read.
            where: Location used in error messages.
            default: Value used when ``key`` is not present at all.

        Returns:
            The parsed number, or ``default``.

        Raises:
            ConfigError: If the value is not a finite number.
        """
        if key not in raw or raw[key] is None:
            return default
        value = as_number(raw[key], f"'{where}.{key}'")
        if not math.isfinite(value):
            raise ConfigError(f"'{where}.{key}' must be a finite number, got {raw[key]!r}")
        return value

    def _int_or_default(self, raw: Dict[str, Any], key: str, where: str, default: int) -> int:
        """Integer form of :meth:`_num_or_default`."""
        return int(self._num_or_default(raw, key, where, default))

    def _parse_mcmc(self, mcmc_raw: Dict[str, Any]) -> MCMCConfig:
        """Parse MCMC configuration.

        Args:
            mcmc_raw: Raw ``mcmc`` mapping.

        Returns:
            A validated MCMCConfig.

        Raises:
            ConfigError: On non-positive lengths, an inverted burn-in, or a
                non-boolean ``sample_from_prior``.
        """
        mcmc_type_str = mcmc_raw.get("type", "standard")
        # `int(x or DEFAULT)` maps an explicit 0/None back to the default, which
        # made every "<= 0" guard below unreachable: `chain_length: 0` produced a
        # silently 10^7-state chain. Default only on *absence*.
        chain_length = self._int_or_default(mcmc_raw, "chain_length", "mcmc", 10000000)
        pre_burnin = self._int_or_default(mcmc_raw, "pre_burnin", "mcmc", 0)
        if "store_every" in mcmc_raw:
            store_every = self._int_or_default(mcmc_raw, "store_every", "mcmc", 0)
        else:
            # Single documented default, shared with `quick`, the Python API
            # and the MCMCConfig dataclass via models.default_store_every().
            # MCMC.java counts storeEvery in *generations* (it checkpoints when
            # `(sampleNr + 1) % storeEvery == 0` while `sampleNr` walks the
            # generations) and the loggers' logEvery plays no part, so scaling
            # with the chain length gives about ten evenly spaced checkpoints
            # whatever the chain length.
            store_every = default_store_every(chain_length)
        particle_count = self._int_or_default(mcmc_raw, "particle_count", "mcmc", 1)
        sub_chain_length = self._int_or_default(mcmc_raw, "sub_chain_length", "mcmc", 10000)
        if chain_length <= 0:
            raise ConfigError(f"mcmc.chain_length must be > 0, got {chain_length}")
        if pre_burnin < 0:
            raise ConfigError(f"mcmc.pre_burnin must be >= 0, got {pre_burnin}")
        if pre_burnin >= chain_length:
            raise ConfigError(
                f"mcmc.pre_burnin ({pre_burnin}) must be smaller than chain_length "
                f"({chain_length}); otherwise the chain never samples."
            )
        if store_every == 0:
            raise ConfigError(
                "mcmc.store_every = 0 is not a valid interval. Use a positive number of "
                "generations to checkpoint every N generations, or -1 to disable "
                "checkpointing; 0 is neither, and would be written into the XML as "
                'storeEvery="0".'
            )
        if store_every < -1:
            raise ConfigError(
                f"mcmc.store_every = {store_every} is not a valid interval; use a positive "
                f"number of generations, or -1 to disable checkpointing. Omit the key to get "
                f"the documented default for this chain length, max(1, chain_length // "
                f"{STORE_EVERY_CHAIN_DIVISOR}) = {default_store_every(chain_length)}."
            )
        if store_every == -1:
            # Legal but reported: the validator warns that the chain cannot be
            # resumed, which is what complained about.
            pass
        if particle_count < 1:
            raise ConfigError(f"mcmc.particle_count must be >= 1, got {particle_count}")
        if sub_chain_length < 1:
            raise ConfigError(f"mcmc.sub_chain_length must be >= 1, got {sub_chain_length}")
        seed_raw = mcmc_raw.get("seed", 1)
        seed = self._int_or_default({"seed": seed_raw}, "seed", "mcmc", 1)
        if seed < 1:
            raise ConfigError(f"mcmc.seed must be >= 1, got {seed}")
        # Thread count for the *generated* pipelines (`beast -threads N`). It is
        # a scheduling knob, not part of the analysis, so it reaches the
        # Snakefile/Nextflow emitters but is excluded from the fingerprint;
        # models.MCMCConfig.threads documents the split.
        threads_raw = mcmc_raw.get("threads", DEFAULT_BEAST2_THREADS)
        threads = self._int_or_default(
            {"threads": threads_raw}, "threads", "mcmc", DEFAULT_BEAST2_THREADS
        )
        try:
            threads = validate_threads(threads, where="mcmc.threads")
        except ValueError as exc:
            raise ConfigError(str(exc))
        return MCMCConfig(
            chain_length=chain_length,
            pre_burnin=pre_burnin,
            store_every=store_every,
            sample_from_prior=self._as_bool(mcmc_raw, "sample_from_prior", False, "mcmc"),
            mcmc_type=ConfigParser._parse_enum(MCMCType, mcmc_type_str, "mcmc.type"),
            particle_count=particle_count,
            sub_chain_length=sub_chain_length,
            seed=seed,
            threads=threads,
        )

    def _parse_real_parameter(self, raw: Any, where: str = "parameter") -> RealParameter:
        """Parse a RealParameter from raw config (dict or scalar).

        Args:
            raw: A mapping with value/lower/upper/dimension/estimate, or a bare
                number.
            where: Location used in error messages.

        Returns:
            A RealParameter whose ``estimate`` flag and both bounds are honoured.

        Raises:
            ConfigError: On unknown keys, non-boolean ``estimate``, non-numeric
                bounds, or a value outside ``[lower, upper]``.
        """
        self._check_keys(raw, "parameter", where)
        if isinstance(raw, dict):
            value = raw.get("value", 1.0)
            lower = self._as_num(raw, "lower", where)
            upper = self._as_num(raw, "upper", where)
            dimension = int(self._as_num(raw, "dimension", where, 1) or 1)
            estimate = self._as_bool(raw, "estimate", True, where)
            if dimension < 1:
                raise ConfigError(f"{where}.dimension must be >= 1, got {dimension}")
            if isinstance(value, str):
                tokens = value.split()
                if len(tokens) > 1:
                    try:
                        numeric = [
                            self._finite(where, as_number(tok, f"{where}.value")) for tok in tokens
                        ]
                    except ValueError as exc:
                        raise ConfigError(str(exc)) from exc
                    if dimension == 1:
                        dimension = len(numeric)
                    if len(numeric) != dimension:
                        raise ConfigError(
                            f"{where}: value lists {len(numeric)} entries but dimension is "
                            f"{dimension}"
                        )
                    for num in numeric:
                        self._check_bound(where, num, lower, upper)
                else:
                    num = self._finite(where, as_number(tokens[0], f"{where}.value"))
                    self._check_bound(where, num, lower, upper)
                    value = num
            elif value is not None:
                num = self._finite(where, as_number(value, f"{where}.value"))
                self._check_bound(where, num, lower, upper)
                value = num
            return RealParameter(
                value=value, lower=lower, upper=upper, dimension=dimension, estimate=estimate
            )
        return RealParameter(value=self._finite(where, as_number(raw, where)), estimate=True)

    @staticmethod
    def _finite(where: str, value: float) -> float:
        """Reject NaN/inf before it reaches XML attribute or int() conversion.

        Args:
            where: Location used in error messages.
            value: Candidate number.

        Returns:
            ``value`` unchanged.

        Raises:
            ConfigError: If the number is not finite.
        """
        if not math.isfinite(value):
            raise ConfigError(f"{where}: must be a finite number, got {value!r}")
        return value

    @staticmethod
    def _check_bound(where: str, value: float, lower: Optional[float], upper: Optional[float]):
        """Assert an initial value respects the parameter's bounds.

        Args:
            where: Location used in error messages.
            value: Candidate initial value.
            lower: Lower bound or None.
            upper: Upper bound or None.

        Raises:
            ConfigError: If the bounds are inverted or exclude the value.
        """
        if lower is not None and upper is not None and lower >= upper:
            raise ConfigError(f"{where}: lower ({lower}) must be strictly below upper ({upper})")
        if lower is not None and value < lower:
            raise ConfigError(
                f"{where}: value {value} is below its lower bound {lower}; BEAST2 rejects "
                f"an initial state outside the parameter's domain"
            )
        if upper is not None and value > upper:
            raise ConfigError(
                f"{where}: value {value} is above its upper bound {upper}; BEAST2 rejects "
                f"an initial state outside the parameter's domain"
            )
