"""Exception hierarchy for ampliconflow."""


class AmpliconflowError(Exception):
    """Base class for all ampliconflow errors."""


class ConfigError(AmpliconflowError):
    """Invalid or missing configuration."""


class SourceError(AmpliconflowError):
    """Data source (local/ENA/SRA) failure."""


class QcError(AmpliconflowError):
    """QC checking failure."""


class EngineNotAvailable(AmpliconflowError):
    """A required analysis engine (vsearch/dada2/cutadapt) is missing."""


class EngineError(AmpliconflowError):
    """An analysis engine ran but failed (non-zero exit)."""
