"""Data model definitions for Beast2Py.

This module defines all dataclasses used throughout the tool, representing
alignments, partitions, calibrations, models, and configuration objects.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional, Union

# Metadata keys that document an analysis without describing it. They are kept
# out of the fingerprint so that crediting a co-author or updating a prose
# summary cannot make one analysis look like two.
NON_SCIENCE_METADATA = frozenset(
    {"author", "date", "output_file", "analysis_description", "description", "notes"}
)


def _running_version() -> str:
    """Return the package version, imported lazily to avoid a circular import.

    Returns:
        ``beast2py.__version__``.
    """
    from . import __version__

    return __version__


class DataType(Enum):
    """Sequence data type."""

    NUCLEOTIDE = "nucleotide"
    AMINOACID = "aminoacid"


class TreePriorType(Enum):
    """Tree prior model types."""

    YULE = "yule"
    CALIBRATED_YULE = "calibrated_yule"
    BIRTH_DEATH = "birth_death"
    COALESCENT_CONSTANT = "coalescent_constant"
    COALESCENT_EXPONENTIAL = "coalescent_exponential"
    BAYESIAN_SKYLINE = "bayesian_skyline"
    EBSP = "ebsp"
    BD_SKYLINE_SERIAL = "bd_skyline_serial"


class ClockModelType(Enum):
    """Clock model types."""

    STRICT = "strict"
    UCLN = "ucln"  # UC Relaxed LogNormal
    UCE = "uce"  # UC Relaxed Exponential
    RLC = "rlc"  # Random Local Clock


class MCMCType(Enum):
    """MCMC run types."""

    STANDARD = "standard"
    NESTED_SAMPLING = "nested_sampling"


class CalibrationMethod(Enum):
    """Calibration method selection."""

    MRCA_PRIOR = "mrca_prior"
    CALIBRATED_YULE = "calibrated_yule"


class InitTreeType(Enum):
    """Initial tree generation strategy."""

    RANDOM = "random"
    UPGMA = "upgma"
    NEWICK = "newick"


@dataclass
class Sequence:
    """A single sequence entry."""

    taxon: str
    sequence: str


@dataclass
class Alignment:
    """A sequence alignment.

    Attributes:
        id: Alignment identifier.
        data_type: Nucleotide or amino acid.
        sequences: List of Sequence objects.
        filter: Optional FilteredAlignment filter expression (e.g. "3::3").
        data_id: Source alignment ID for a filtered alignment.
        source_file: Path the alignment was read from, if any.
        observed_characters: Non-gap characters actually present in the data,
            filled in by ``sequence.validate_alignment`` so the generator can
            cross-check the declared data type against the model family.
    """

    id: str
    data_type: DataType
    sequences: List[Sequence]
    filter: Optional[str] = None
    data_id: Optional[str] = None
    source_file: Optional[str] = None
    observed_characters: Optional[str] = None

    @property
    def taxa_names(self) -> List[str]:
        """Return list of taxon names."""
        return [seq.taxon for seq in self.sequences]

    @property
    def n_taxa(self) -> int:
        """Return number of taxa."""
        return len(self.sequences)

    @property
    def site_lengths(self) -> List[int]:
        """Return the length of every sequence, in file order."""
        return [len(seq.sequence) for seq in self.sequences]

    @property
    def n_sites(self) -> int:
        """Return number of sites.

        Raises:
            ValueError: If the alignment is ragged. Reporting the first
                sequence's length for ragged data made the printed and
                fingerprinted site count disagree with the file.
        """
        lengths = set(self.site_lengths)
        if not lengths:
            return 0
        if len(lengths) > 1:
            raise ValueError(
                f"Alignment '{self.id}' is ragged: sequence lengths are "
                f"{sorted(lengths)}. Use site_lengths after validating the alignment."
            )
        return lengths.pop()

    def content_digest(self) -> str:
        """Return a SHA-256 digest prefix of the alignment's *content*.

        Taxon names and sequence characters both feed the digest, so two
        datasets of the same shape but different sites produce different
        fingerprints.

        Returns:
            First 16 hex characters of the digest.
        """
        import hashlib

        hasher = hashlib.sha256()
        for seq in sorted(self.sequences, key=lambda s: s.taxon):
            hasher.update(seq.taxon.encode("utf-8"))
            hasher.update(b"\0")
            hasher.update(seq.sequence.encode("utf-8"))
            hasher.update(b"\0")
        return hasher.hexdigest()[:16]


@dataclass
class RealParameter:
    """A real-valued parameter with optional bounds.

    Attributes:
        value: Parameter value (float or space-separated string for multi-dim).
        lower: Lower bound.
        upper: Upper bound.
        dimension: Parameter dimension.
        estimate: Whether to estimate this parameter.
    """

    value: Union[float, str] = 1.0
    lower: Optional[float] = None
    upper: Optional[float] = None
    dimension: int = 1
    estimate: bool = True


@dataclass
class DistributionConfig:
    """Configuration for a calibration distribution.

    Attributes:
        type: Distribution type name (normal, lognormal, uniform, etc.).
        parameters: Distribution-specific parameters.
        offset: Offset for the distribution (default 0.0).
    """

    type: str
    parameters: Dict[str, Union[float, bool, str]] = field(default_factory=dict)
    offset: float = 0.0


@dataclass
class HyperpriorConfig:
    """Hyperprior configuration for a distribution parameter.

    Attributes:
        type: Distribution type for the hyperprior.
        parameters: Parameters for the hyperprior distribution.
        offset: Offset for the hyperprior distribution.
    """

    type: str
    parameters: Dict[str, Union[float, bool, str]] = field(default_factory=dict)
    offset: float = 0.0


@dataclass
class Provenance:
    """Calibration provenance metadata (core innovation).

    Attributes:
        source: Source type, one of ``fossil``, ``biogeographic``, ``secondary``
            or ``other``; the parser whitelists it, as it whitelists the key names.
        reference: DOI or URL reference.
        calibration_type: ``soft`` or ``hard``, likewise whitelisted at parse time.
            Only ``hard`` turns a contradicted fossil range into an error, so an
            unrecognised spelling used to downgrade the check to a warning.
        original_age_min: Original minimum age.
        original_age_max: Original maximum age.
        notes: Free-text notes.
    """

    source: str = ""
    reference: str = ""
    calibration_type: str = "soft"
    original_age_min: Optional[float] = None
    original_age_max: Optional[float] = None
    notes: str = ""


@dataclass
class CalibrationPoint:
    """A node calibration point.

    Attributes:
        name: Calibration point name (used as ID).
        taxa: List of taxon names, or None for all taxa (root).
        monophyletic: Whether to enforce monophyly.
        distribution: Calibration distribution configuration.
        use_originate: Whether to use the originate (stem) node.
        tipsonly: Whether this is a tip-date calibration.
        provenance: Provenance metadata.
        hyperpriors: Hyperprior configurations keyed by parameter name.
    """

    name: str
    taxa: Optional[List[str]]
    monophyletic: bool = True
    distribution: Optional[DistributionConfig] = None
    use_originate: bool = False
    tipsonly: bool = False
    provenance: Optional[Provenance] = None
    hyperpriors: Dict[str, HyperpriorConfig] = field(default_factory=dict)


@dataclass
class SiteModelConfig:
    """Site model configuration.

    Attributes:
        substitution_model: Dict with 'type' and model-specific parameters.
        gamma_categories: Number of gamma rate categories (0 = no gamma).
        gamma_shape: Gamma shape parameter.
        proportion_invariant: Proportion of invariant sites.
        linked_to: Partition ID whose site model is shared, or None.
    """

    substitution_model: Dict[str, Any]
    gamma_categories: int = 0
    gamma_shape: Optional[RealParameter] = None
    proportion_invariant: Optional[RealParameter] = None
    linked_to: Optional[str] = None


@dataclass
class ClockModelConfig:
    """Clock model configuration.

    Attributes:
        type: Clock model type.
        clock_rate: Clock rate parameter.
        ucld_mean: UCLD mean parameter (for relaxed clocks).
        ucld_stdev: UCLD stdev parameter (for relaxed clocks).
        linked_to: Partition ID to share clock model with, or None.
    """

    type: ClockModelType = ClockModelType.STRICT
    clock_rate: Optional[RealParameter] = None
    ucld_mean: Optional[RealParameter] = None
    ucld_stdev: Optional[RealParameter] = None
    linked_to: Optional[str] = None


@dataclass
class Partition:
    """A partition combining alignment, site model, and clock model.

    Attributes:
        id: Partition identifier.
        alignment: Alignment object.
        site_model: Site model configuration.
        clock_model: Clock model configuration.
        tree: Tree sharing setting. Only ``"shared"`` is supported today:
            Beast2Py assembles one linked topology for all partitions, and the
            parser rejects any other value instead of silently ignoring it.
            Per-partition unlinked trees are on the roadmap.
    """

    id: str
    alignment: Alignment
    site_model: SiteModelConfig
    clock_model: ClockModelConfig
    tree: str = "shared"


# Divisor behind the single documented default for ``MCMCConfig.store_every``.
# BEAST2 counts ``storeEvery`` in *generations*: ``MCMC.java`` iterates
# ``for (long sampleNr = -burnIn; sampleNr <= chainLength; sampleNr++)`` and
# checkpoints when ``(sampleNr + 1) % storeEvery == 0``, so a chain of 10^7 with
# ``storeEvery="1000"`` writes 10^4 full state checkpoints -- and ``storeEvery``
# has nothing to do with the loggers' ``logEvery`` (the earlier comment here
# claimed the loggers thinned the trace "by 1000", which is the misreading that
# produced the wrong default).  Dividing the chain length by 10 gives about ten
# evenly spaced ``.xml.state`` checkpoints whatever the chain length.
# See :func:`default_store_every`.
STORE_EVERY_CHAIN_DIVISOR = 10


# Thread count baked into the generated pipelines when neither the config nor
# the command line says otherwise. It matches the value the Snakefile and
# Nextflow templates used to hard-code, so an untouched configuration still
# emits the same workflow text it always did.
DEFAULT_BEAST2_THREADS = 4


def validate_threads(threads: Any, where: str = "threads") -> int:
    """Return ``threads`` as a positive integer, or raise ``ValueError``.

    The number is handed straight to ``beast -threads N`` by the generated
    Snakemake and Nextflow workflows, which accept only a positive thread
    count. Accepting ``0``, a negative, a fractional or a non-numeric value
    would emit a workflow that fails on the cluster node instead of telling the
    author at generation time.

    Args:
        threads: The candidate value. ``bool`` is refused even though it is an
            ``int`` subclass, because ``threads: true`` in YAML is a typo.
        where: Field name used in the message.

    Returns:
        The value as an ``int``.

    Raises:
        ValueError: If the value is not a whole number >= 1.
    """
    if isinstance(threads, bool):
        raise ValueError(f"{where} must be a positive integer, got {threads!r}")
    if isinstance(threads, float) and not threads.is_integer():
        raise ValueError(f"{where} must be a whole number of threads, got {threads!r}")
    try:
        value = int(threads)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{where} must be a positive integer, got {threads!r}") from exc
    if value < 1:
        raise ValueError(f"{where} must be >= 1, got {value}")
    return value


def default_store_every(chain_length: int) -> int:
    """Return the one documented default ``store_every`` for ``chain_length``.

    Every entry point is expected to route through this function -- the YAML
    parser, ``beast2py quick``, :meth:`beast2py.api.Beast2Py.quick_generate` and
    the ``MCMCConfig`` dataclass default -- because three different defaults used
    to be in play (``10000`` in the dataclass, ``chain_length // 10000`` in the
    parser, ``"10000 by default"`` in an error message), and the same chain
    length therefore got a different ``storeEvery`` depending on how the XML was
    produced.

    Args:
        chain_length: Number of MCMC generations.

    Returns:
        ``max(1, chain_length // STORE_EVERY_CHAIN_DIVISOR)``, i.e. roughly ten
        evenly spaced checkpoints per chain. The floor of 1 is what stops a
        chain shorter than the divisor from producing ``storeEvery="0"``,
        which BEAST2 rejects and the validator flags.
    """
    return max(1, int(chain_length) // STORE_EVERY_CHAIN_DIVISOR)


@dataclass
class MCMCConfig:
    """MCMC run configuration.

    Attributes:
        chain_length: Number of MCMC generations.
        pre_burnin: Pre-burnin length.
        store_every: State storage interval **in generations** (MCMC.java
            checkpoints when ``(sampleNr + 1) % storeEvery == 0``, where
            ``sampleNr`` counts generations, not logged samples; the loggers'
            ``logEvery`` is unrelated); 0 or -1 disables checkpointing. ``None``
            -- the default -- means "use the one documented rule",
            :func:`default_store_every`, which resolves to
            ``max(1, chain_length // 10)`` in ``__post_init__`` so that every
            construction path agrees.
        sample_from_prior: Whether to sample from prior only.
        mcmc_type: Standard or nested sampling.
        particle_count: NS particle count.
        sub_chain_length: NS sub-chain length.
        seed: RNG seed written to the XML, so log file names built from the
            ``$(seed)`` macro and the run itself are reproducible.
        threads: BEAST2 worker threads requested by the *generated* Snakemake
            and Nextflow workflows (``beast -threads N``). It schedules the run
            and does not change the posterior, so it is deliberately kept out
            of the fingerprint -- see :meth:`BEASTConfig.to_dict`.
    """

    chain_length: int = 10000000
    pre_burnin: int = 0
    store_every: Optional[int] = None
    sample_from_prior: bool = False
    mcmc_type: MCMCType = MCMCType.STANDARD
    particle_count: int = 1
    sub_chain_length: int = 10000
    seed: int = 1
    threads: int = DEFAULT_BEAST2_THREADS

    def __post_init__(self) -> None:
        """Resolve ``store_every=None`` and check ``threads``.

        The store interval is a function of ``chain_length``, so it cannot be a
        static dataclass default. Resolving it here -- rather than in each
        caller -- is what keeps the ``generate`` parser, ``beast2py quick``, the
        Python API and hand-built configs writing the same ``storeEvery`` for
        the same chain length (CODE-007).
        """
        if self.store_every is None:
            self.store_every = default_store_every(self.chain_length)
        self.threads = validate_threads(self.threads, where="mcmc.threads")


@dataclass
class LoggerConfig:
    """Logger configuration.

    Attributes:
        trace_log: Trace log file name and log interval.
        tree_log: Tree log file name and log interval.
        screen_log: Screen log interval.
    """

    trace_log: Dict[str, Any] = field(
        default_factory=lambda: {"file_name": "output.$(seed).log", "log_every": 1000}
    )
    tree_log: Dict[str, Any] = field(
        default_factory=lambda: {"file_name": "output.$(seed).trees", "log_every": 1000}
    )
    screen_log: Dict[str, Any] = field(default_factory=lambda: {"log_every": 10000})


@dataclass
class TipDatesConfig:
    """Tip dates (TraitSet) configuration.

    Attributes:
        enabled: Whether tip dates are enabled.
        trait_name: Trait name (date-forward or date-backward).
        units: Time units (year, month, day).
        dates: Dict mapping taxon name to date value.  These are *observed*
            sampling times: without an entry in ``uncertain`` they are fixed
            data and no operator ever moves them.
        file: Optional CSV file with tip dates.
        uncertain: Dict mapping a taxon name to the proposal window (in the
            same units as the dates) for tips whose sampling date is itself
            to be estimated.  Only these tips get a TipDatesRandomWalker;
            this is an explicit opt-in, because moving a date that is actually
            known observation data changes the model being sampled.
    """

    enabled: bool = False
    trait_name: str = "date-forward"
    units: str = "year"
    dates: Dict[str, float] = field(default_factory=dict)
    file: Optional[str] = None
    uncertain: Dict[str, float] = field(default_factory=dict)


@dataclass
class InitializationConfig:
    """Initial tree configuration.

    Attributes:
        tree_type: Initialization strategy (random, upgma, newick).
        newick_file: Path to Newick tree file (for tree_type=newick).
    """

    tree_type: InitTreeType = InitTreeType.RANDOM
    newick_file: Optional[str] = None
    # SHA-256 of the starting-tree file's bytes. Only the *type* of initial tree
    # used to reach the fingerprint, so two analyses seeded with completely
    # different user topologies shared one identity.
    newick_digest: Optional[str] = None


@dataclass
class BEASTConfig:
    """Complete BEAST2 analysis configuration.

    This is the top-level configuration object that aggregates all sub-configurations.

    Attributes:
        metadata: Analysis metadata dict.
        partitions: List of Partition objects.
        tree_prior_type: Tree prior type.
        tree_prior_params: Tree prior parameters.
        calibrations: List of calibration points.
        calibration_method: Calibration method (mrca_prior or calibrated_yule).
        parameter_priors: List of parameter prior configurations.
        mcmc: MCMC configuration.
        loggers: Logger configuration.
        tip_dates: Tip dates configuration.
        initialization: Initialization configuration.
        operator_weights: Operator weight overrides.
    """

    metadata: Dict[str, Any]
    partitions: List[Partition]
    tree_prior_type: TreePriorType
    tree_prior_params: Dict[str, Any]
    calibrations: List[CalibrationPoint]
    all_alignments: List[Alignment] = field(default_factory=list)
    calibration_method: CalibrationMethod = CalibrationMethod.MRCA_PRIOR
    parameter_priors: List[Dict[str, Any]] = field(default_factory=list)
    mcmc: MCMCConfig = field(default_factory=MCMCConfig)
    loggers: LoggerConfig = field(default_factory=LoggerConfig)
    tip_dates: Optional[TipDatesConfig] = None
    initialization: InitializationConfig = field(default_factory=InitializationConfig)
    operator_weights: Dict[str, float] = field(default_factory=dict)
    diagnostics: Dict[str, Any] = field(default_factory=dict)

    def to_canonical_dict(self) -> Dict[str, Any]:
        """Return :meth:`to_dict` with spelling-only differences normalised away.

        ``to_dict`` anchors the *literal input*: ``hky`` and ``HKY``,
        ``kappa: 2`` and ``kappa: 2.0``, and ``embed_fingerprint: true|false``
        all produced different fingerprints even though the first two pairs
        generate byte-identical XML and the third only adds or omits a comment.
        A fingerprint that changes when nothing about the analysis does cannot
        be used to detect a change in the analysis.

        The normalisation is a fixed point of the values the shipped examples
        already use, so it does not re-label existing analyses by itself:

        * model / distribution names are lower-cased (the parser already treats
          them case-insensitively);
        * numeric parameter values are compared as floats (``2`` == ``2.0``);
        * a calibration's taxon list is sorted (it is a set of taxa);
        * display-only switches are pinned to their default, and
          ``metadata.tool_version`` is pinned to the running package version so
          a YAML cannot choose the identifier suffix or perturb the digest.

        Returns:
            A JSON-compatible dict suitable for hashing.
        """
        data = self.to_dict()

        def _numeric(value: Any) -> Any:
            if isinstance(value, bool):
                return value
            if isinstance(value, int):
                return float(value)
            return value

        def _canonical_param(param: Any) -> Any:
            if isinstance(param, dict):
                return {
                    key: (_numeric(val) if key in ("value", "lower", "upper") else val)
                    for key, val in param.items()
                }
            return _numeric(param)

        def _canonical_parameters(params: Any) -> Any:
            if isinstance(params, dict):
                return {key: _numeric(val) for key, val in params.items()}
            return params

        metadata = data.get("metadata") or {}
        metadata["tool_version"] = _running_version()
        # `embed_fingerprint` only decides whether a comment is written; it
        # cannot change the model, so it must not change the identity.
        if "embed_fingerprint" in metadata:
            metadata["embed_fingerprint"] = True

        for part in data.get("partitions") or []:
            site_model = part.get("site_model") or {}
            substitution = site_model.get("substitution_model")
            if isinstance(substitution, dict):
                substitution = {
                    key: _canonical_param(val) if isinstance(val, dict) else val
                    for key, val in substitution.items()
                }
                if isinstance(substitution.get("type"), str):
                    substitution["type"] = substitution["type"].lower()
                site_model["substitution_model"] = substitution
            for key in ("gamma_shape", "proportion_invariant"):
                site_model[key] = _canonical_param(site_model.get(key))
            clock = part.get("clock_model") or {}
            for key in ("clock_rate", "ucld_mean", "ucld_stdev"):
                clock[key] = _canonical_param(clock.get(key))

        for cal in data.get("calibrations") or []:
            taxa = cal.get("taxa")
            if isinstance(taxa, list):
                cal["taxa"] = sorted(taxa)
            dist = cal.get("distribution")
            if isinstance(dist, dict):
                if isinstance(dist.get("type"), str):
                    dist["type"] = dist["type"].lower()
                dist["parameters"] = _canonical_parameters(dist.get("parameters"))
            for hyper in (cal.get("hyperpriors") or {}).values():
                if isinstance(hyper, dict):
                    if isinstance(hyper.get("type"), str):
                        hyper["type"] = hyper["type"].lower()
                    hyper["parameters"] = _canonical_parameters(hyper.get("parameters"))

        for prior in data.get("parameter_priors") or []:
            dist = (prior or {}).get("distribution")
            if isinstance(dist, dict):
                if isinstance(dist.get("type"), str):
                    dist["type"] = dist["type"].lower()
                dist["parameters"] = _canonical_parameters(dist.get("parameters"))

        return data

    def to_dict(self) -> Dict[str, Any]:
        """Serialize the *scientific* content of the config for fingerprinting.

        Everything that changes the analysis must change the fingerprint, and
        nothing that does not may. Accordingly the alignment content digest,
        per-partition tree reference, calibration stem/crown and tipsonly
        flags, hyperpriors, explicit parameter priors and tip dates are all
        included, while the output file name is excluded.

        Returns:
            A JSON-compatible dict.
        """
        import json

        def _default(obj: Any) -> Any:
            if isinstance(obj, Enum):
                return obj.value
            if hasattr(obj, "__dict__"):
                return {k: v for k, v in obj.__dict__.items()}
            return str(obj)

        # Only the fields that describe the *analysis* identify it. The
        # documentary ones (who ran it, when, prose about it) used to change the
        # fingerprint, contradicting this module's own "deliberately contains no
        # calendar date" claim and splitting one analysis across several ids.
        metadata = {k: v for k, v in self.metadata.items() if k not in NON_SCIENCE_METADATA}

        def _param_repr(param: Any) -> Any:
            if param is None:
                return None
            if hasattr(param, "__dict__"):
                return dict(param.__dict__)
            return param

        return json.loads(
            json.dumps(
                {
                    "metadata": metadata,
                    "partitions": [
                        {
                            "id": p.id,
                            "alignment_id": p.alignment.id,
                            "data_type": p.alignment.data_type.value,
                            "n_taxa": p.alignment.n_taxa,
                            "n_sites": p.alignment.n_sites,
                            "alignment_digest": p.alignment.content_digest(),
                            "filter": p.alignment.filter,
                            "tree": p.tree,
                            "site_model": {
                                "substitution_model": p.site_model.substitution_model,
                                "gamma_categories": p.site_model.gamma_categories,
                                "gamma_shape": _param_repr(p.site_model.gamma_shape),
                                "proportion_invariant": _param_repr(
                                    p.site_model.proportion_invariant
                                ),
                                "linked_to": p.site_model.linked_to,
                            },
                            "clock_model": {
                                "type": p.clock_model.type.value,
                                "clock_rate": _param_repr(p.clock_model.clock_rate),
                                "ucld_mean": _param_repr(p.clock_model.ucld_mean),
                                "ucld_stdev": _param_repr(p.clock_model.ucld_stdev),
                                "linked_to": p.clock_model.linked_to,
                            },
                        }
                        for p in self.partitions
                    ],
                    "tree_prior_type": self.tree_prior_type.value,
                    "tree_prior_params": self.tree_prior_params,
                    "calibrations": [
                        {
                            "name": c.name,
                            "taxa": c.taxa,
                            "monophyletic": c.monophyletic,
                            "use_originate": c.use_originate,
                            "tipsonly": c.tipsonly,
                            "distribution": c.distribution.__dict__ if c.distribution else None,
                            "hyperpriors": {
                                key: hp.__dict__ for key, hp in sorted(c.hyperpriors.items())
                            },
                            "provenance": c.provenance.__dict__ if c.provenance else None,
                        }
                        for c in self.calibrations
                    ],
                    "calibration_method": self.calibration_method.value,
                    "parameter_priors": self.parameter_priors,
                    # `mcmc.threads` is excluded on purpose: it schedules the run
                    # (`beast -threads N` in the generated workflows) without
                    # changing the posterior, and this method's own rule is that
                    # nothing which cannot change the analysis may change the
                    # fingerprint. Leaving it in would have re-labelled every
                    # analysis published before the knob existed.
                    "mcmc": {k: v for k, v in self.mcmc.__dict__.items() if k != "threads"},
                    "loggers": {
                        "trace_log": self.loggers.trace_log,
                        "tree_log": self.loggers.tree_log,
                        "screen_log": self.loggers.screen_log,
                    },
                    "tip_dates": self.tip_dates.__dict__ if self.tip_dates else None,
                    "init_tree_type": self.initialization.tree_type.value,
                    "init_tree_newick_digest": self.initialization.newick_digest,
                    "operator_weights": self.operator_weights,
                },
                default=_default,
                sort_keys=True,
            )
        )
