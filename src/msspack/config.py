from __future__ import annotations

from pathlib import Path

from .config_errors import ConfigError
from .config_loading import load_sections, read_config_data
from .config_models import (
    BuscoConfig,
    DatabasesConfig,
    FunctionalAnnotationConfig,
    FunctionalAnnotationConsistencyConfig,
    InputsConfig,
    MSSPackConfig,
    OrganelleConfig,
    PipelineConfig,
    PlotsConfig,
    ProjectConfig,
    ReferenceConfig,
    SampleConfig,
    StCommentConfig,
    SubmissionConfig,
    SubmitterConfig,
    ToolsConfig,
)
from .config_validation import validate_config

__all__ = [
    "ConfigError",
    "BuscoConfig",
    "DatabasesConfig",
    "FunctionalAnnotationConsistencyConfig",
    "FunctionalAnnotationConfig",
    "InputsConfig",
    "MSSPackConfig",
    "OrganelleConfig",
    "PipelineConfig",
    "PlotsConfig",
    "ProjectConfig",
    "ReferenceConfig",
    "SampleConfig",
    "StCommentConfig",
    "SubmissionConfig",
    "SubmitterConfig",
    "ToolsConfig",
    "load_config",
]


def load_config(path: str | Path) -> MSSPackConfig:
    config_path = Path(path).expanduser().resolve()
    data = read_config_data(config_path)
    try:
        config = MSSPackConfig(base_dir=config_path.parent, **load_sections(data))
        validate_config(config)
    except ConfigError as exc:
        raise ConfigError(f"Invalid config in {config_path}: {exc}") from exc
    return config
