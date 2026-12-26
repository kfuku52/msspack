from __future__ import annotations

import hashlib
import threading
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path

from .config_errors import ConfigError
from .config_loading import _read_config_bytes, _read_config_data_with_bytes, load_sections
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
from .utils import (
    MSSPackError,
    expand_path,
    expand_user_path,
    is_broad_directory,
    resolve_path,
    resolve_user_path,
)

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
    config, _ = _load_config(resolve_user_path(path))
    return config


def _load_config(config_path: Path) -> tuple[MSSPackConfig, bytes]:
    data, raw = _read_config_data_with_bytes(config_path)
    try:
        config = MSSPackConfig(base_dir=config_path.parent, **load_sections(data))
        # Check required paths before a writer can create a lock or manifest.
        # Default output validation resolves build itself before the project name.
        for key, value in (
            ("project.output_dir", config.project.output_dir or "build"),
            ("inputs.fasta", config.inputs.fasta),
            ("inputs.gff", config.inputs.gff),
        ):
            try:
                expand_path(value, config.base_dir)
            except MSSPackError as exc:
                raise ConfigError(f"{key}: {exc}") from exc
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
                and _read_config_bytes(self.path) == self.raw
            ):
                return
        except (ConfigError, FileNotFoundError, NotADirectoryError) as exc:
            raise ConfigError(message) from exc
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
    source = expand_user_path(path).absolute()
    previous = active_writer()
    if previous is not None and previous.source == source:
        previous.check()
        yield previous
        return
    resolved = resolve_path(source)
    config, raw = _load_config(resolved)
    root = resolve_path(config.output_dir)
    if is_broad_directory(root):
        raise ConfigError(
            f"Invalid project.output_dir in {resolved}: unsafe broad directory target: {root}. "
            "Choose a dedicated subdirectory."
        )
    writer = WriterConfig(source, resolved, config, root, raw)
    _local.writer = writer
    try:
        yield writer
    finally:
        _local.writer = previous
