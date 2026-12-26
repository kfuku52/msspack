from __future__ import annotations

import hashlib
import threading
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path

from .config_errors import ConfigError
from .config_loading import _read_config_data_with_bytes, load_sections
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
    config, _ = _load_config(Path(path).expanduser().resolve())
    return config


def _load_config(config_path: Path) -> tuple[MSSPackConfig, bytes]:
    data, raw = _read_config_data_with_bytes(config_path)
    try:
        config = MSSPackConfig(base_dir=config_path.parent, **load_sections(data))
        validate_config(config)
    except ConfigError as exc:
        raise ConfigError(f"Invalid config in {config_path}: {exc}") from exc
    return config, raw


@dataclass(frozen=True)
class WriterConfig:
    """Bind the caller's path, its target and the output to one TOML read."""

    source: Path
    path: Path
    config: MSSPackConfig = field(repr=False)
    root: Path
    raw: bytes = field(repr=False)

    @property
    def sha256(self) -> str:
        return hashlib.sha256(self.raw).hexdigest()

    def check(self) -> None:
        message = (
            f"Project config or output changed during the command ({self.source}). "
            "Check the file and rerun."
        )
        try:
            if (
                self.source.resolve() == self.path
                and self.config.output_dir.resolve() == self.root
                and self.path.is_file()
                and self.path.read_bytes() == self.raw
            ):
                return
        except (OSError, RuntimeError) as exc:
            raise ConfigError(f"{message} {exc}") from exc
        raise ConfigError(message)


# Match the output lock's thread ownership. Ordinary load_config calls always read disk.
_local = threading.local()


def active_writer() -> WriterConfig | None:
    return getattr(_local, "writer", None)


@contextmanager
def writing_config(path: str | Path) -> Iterator[WriterConfig]:
    """Reuse the outer writer's settings before a nested command can select a lock."""
    source = Path(path).expanduser().absolute()
    previous = active_writer()
    if previous is not None and previous.source == source:
        previous.check()
        yield previous
        return
    resolved = source.resolve()
    config, raw = _load_config(resolved)
    writer = WriterConfig(source, resolved, config, config.output_dir.resolve(), raw)
    _local.writer = writer
    try:
        yield writer
    finally:
        _local.writer = previous
