"""Beast2Py: A Python framework for reproducible divergence time
estimation with automated calibration prior specification, validation, and diagnostics.

Beast2Py provides two calling modes:

1. **CLI mode**: Use the ``beast2py`` command-line tool::

       beast2py generate --config config.yaml --output output.xml
       beast2py diagnose --config config.yaml --report report.html

2. **API mode**: Import Beast2Py as a Python library::

       from beast2py.api import Beast2Py

       b2p = Beast2Py()
       xml = b2p.generate_xml("config.yaml", output="output.xml")
       report = b2p.diagnose("config.yaml", report_path="report.html")

Both modes provide identical functionality. The API is recommended for
programmatic use, pipeline integration, and Jupyter notebook workflows.
"""

import warnings
from typing import Any

__version__ = "0.2.2"
__author__ = "曾子超 (Zichao Zeng)"
__email__ = "zengzichao@sjtu.edu.cn"
__orcid__ = "0000-0001-6553-970X"
__license__ = "MIT AND LGPL-2.1-only"

# Convenience imports for common API usage
from .api import (
    Beast2Py,
    Beast2UnavailableError,
    Beast2ValidationError,
    generate_xml,
    quick_generate,
    diagnose,
    validate_xml,
    generate_fingerprint,
    generate_methods,
    generate_pipeline,
    list_models,
    parse_config,
    read_sequence,
)

# Re-export key types for type hints
from .models import (
    Alignment,
    BEASTConfig,
    CalibrationMethod,
    CalibrationPoint,
    ClockModelConfig,
    ClockModelType,
    DataType,
    DistributionConfig,
    HyperpriorConfig,
    InitTreeType,
    InitializationConfig,
    LoggerConfig,
    MCMCConfig,
    MCMCType,
    NON_SCIENCE_METADATA,
    Partition,
    Provenance,
    RealParameter,
    Sequence,
    SiteModelConfig,
    TipDatesConfig,
    TreePriorType,
)

__all__ = [
    # API class
    "Beast2Py",
    # API exceptions
    "Beast2GateError",
    "Beast2UnavailableError",
    "Beast2ValidationError",
    # Module-level API functions
    "generate_xml",
    "quick_generate",
    "diagnose",
    "validate_xml",
    "generate_fingerprint",
    "generate_methods",
    "generate_pipeline",
    "list_models",
    "parse_config",
    "read_sequence",
    # Configuration types
    "Alignment",
    "BEASTConfig",
    "CalibrationMethod",
    "CalibrationPoint",
    "ClockModelConfig",
    "ClockModelType",
    "DataType",
    "DistributionConfig",
    "HyperpriorConfig",
    "InitTreeType",
    "InitializationConfig",
    "LoggerConfig",
    "MCMCConfig",
    "MCMCType",
    "NON_SCIENCE_METADATA",
    "Partition",
    "Provenance",
    "RealParameter",
    "Sequence",
    "SiteModelConfig",
    "TipDatesConfig",
    "TreePriorType",
]

_DEPRECATED_NAMES = {"Beast2GateError": "Beast2ValidationError"}
"""Old public spellings kept importable, mapped to their replacement.

``from beast2py import Beast2GateError`` still works and returns the very same
class, but emits a ``DeprecationWarning`` so callers migrate to the name that
matches what the tool actually does.
"""


def __getattr__(name: str) -> Any:
    """Resolve a deprecated public spelling (PEP 562).

    Args:
        name: Attribute looked up on this module.

    Returns:
        The object the deprecated name refers to.

    Raises:
        AttributeError: For any other missing attribute.
    """
    target = _DEPRECATED_NAMES.get(name)
    if target is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    warnings.warn(
        f"{__name__}.{name} is deprecated; use {target} instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    return globals()[target]
