from __future__ import annotations

import math
import os
import stat
import tomllib
from pathlib import Path
from typing import Any

from .config_errors import ConfigError
from .config_models import (
    BuscoConfig,
    DatabasesConfig,
    FunctionalAnnotationConfig,
    FunctionalAnnotationConsistencyConfig,
    FunctionalAnnotationTaxonomyConfig,
    InputsConfig,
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
    TrnaOverride,
)
from .config_validation import ensure_no_control_characters

ExpectedType = type[Any] | tuple[type[Any], ...]


SECTION_TYPES: dict[str, dict[str, ExpectedType]] = {
    "project": {"name": str, "output_dir": str, "approvals": dict},
    "inputs": {"fasta": str, "gff": str, "exclude_contigs": list},
    "sample": {
        "locus_tag": str,
        "locus_tag_digits": int,
        "locus_tag_number_prefix": str,
        "scientific_name": str,
        "strain": str,
        "isolate": str,
        "tissue_type": str,
        "isolation_source": str,
        "geo_loc_name": str,
        "collection_date": str,
        "sex": str,
        "linkage_evidence": str,
        "genetic_code": str,
    },
    "submission": {
        "datatype": str,
        "hold_date": str,
        "bioproject": str,
        "biosample": str,
        "sra": (str, list),
        "keywords": (str, list),
    },
    "submitter": {
        "ab_name": (str, list),
        "contact": str,
        "institute": str,
        "department": str,
        "country": str,
        "state": str,
        "city": str,
        "street": str,
        "zip": str,
        "phone": str,
        "email": str,
    },
    "reference": {
        "title": str,
        "ab_name": (str, list),
        "year": int,
        "status": str,
    },
    "st_comment": {
        "tagset_id": str,
        "assembly_method": str,
        "assembly_name": str,
        "genome_coverage": str,
        "sequencing_technology": str,
    },
    "pipeline": {
        "retain_utr_features": bool,
        "omit_redundant_mrna": bool,
        "run_gapjust": bool,
        "gapjust_gap_len": int,
        "gapjust_min": int,
        "gapjust_max": int,
        "gap_assembly": str,
        "infer_complete": bool,
        "feature_with_gap": str,
        "min_assembly_gap": int,
        "min_artificial_intron_size": int,
        "coordinate_duplicate_policy": str,
        "replace_product_patterns": (str, list),
        "replace_product_with": str,
        "validate_with_parser": bool,
        "validate_with_transchecker": bool,
        "validate_in_parallel": bool,
    },
    "plots": {
        "coordinate_duplicate_limit": int,
    },
    "tools": {
        "cache_dir": str,
        "java": str,
        "gff3sort": str,
        "java_heap": str,
    },
    "databases": {
        "root": str,
        "lock_poll_seconds": (int, float),
        "lock_timeout_seconds": (int, float),
        "lock_heartbeat_seconds": (int, float),
        "lock_stale_seconds": (int, float),
    },
    "busco": {
        "command": str,
        "run_cds": bool,
        "run_genome": bool,
        "mode": str,
        "cds_mode": str,
        "lineage_dataset": str,
        "auto_lineage": bool,
        "auto_lineage_scope": str,
        "threads": int,
        "download_path": str,
        "offline": bool,
        "force": bool,
        "opt_out_run_stats": bool,
    },
    "functional_annotation": {
        "enabled": bool,
        "diamond_command": str,
        "hmmscan_command": str,
        "hmmpress_command": str,
        "rpsblast_command": str,
        "rpsbproc_command": str,
        "threads": int,
        "sensitivity": str,
        "evalue": (int, float),
        "max_target_seqs": int,
        "min_bitscore": (int, float),
        "min_identity": (int, float),
        "min_query_coverage": (int, float),
        "min_subject_coverage": (int, float),
        "near_top_bitscore_ratio": (int, float),
        "min_token_score": (int, float),
        "overwrite_existing": bool,
        "swissprot_enabled": bool,
        "swissprot_fasta": str,
        "swissprot_url": str,
        "swissprot_weight": (int, float),
        "uniref90_enabled": bool,
        "uniref90_fasta": str,
        "uniref90_url": str,
        "uniref90_taxon_id": int,
        "uniref90_weight": (int, float),
        "reference_proteins": str,
        "reference_name": str,
        "reference_weight": (int, float),
        "pfam_enabled": bool,
        "pfam_hmm": str,
        "pfam_url": str,
        "pfam_max_i_evalue": (int, float),
        "pfam_min_domain_coverage": (int, float),
        "cdd_enabled": bool,
        "cdd_database": str,
        "cdd_url": str,
        "cdd_data_dir": str,
        "cdd_data_url": str,
        "cdd_evalue": (int, float),
        "taxonomy": dict,
        "consistency": dict,
    },
}

FUNCTIONAL_ANNOTATION_TAXONOMY_TYPES: dict[str, ExpectedType] = {
    "enabled": bool,
    "target_taxon_id": int,
    "resolve_scientific_name": bool,
    "offline": bool,
    "busco_crosscheck": bool,
    "strict": bool,
    "distant_specificity_identity": (int, float),
}

FUNCTIONAL_ANNOTATION_CONSISTENCY_TYPES: dict[str, ExpectedType] = {
    "enabled": bool,
    "harmonize_safe_equivalents": bool,
    "auto_resolve_conflicts": bool,
    "near_identical_identity": (int, float),
    "near_identical_coverage": (int, float),
    "family_identity": (int, float),
    "family_coverage": (int, float),
    "broad_identity": (int, float),
    "broad_coverage": (int, float),
    "evalue": (int, float),
    "name_similarity_threshold": (int, float),
    "source_pair_min_pairs": int,
}


def _type_label(expected: ExpectedType) -> str:
    if isinstance(expected, tuple):
        return " or ".join(item.__name__ for item in expected)
    return expected.__name__


def _validate_value_type(value: Any, expected: ExpectedType, key_path: str) -> None:
    if isinstance(value, float) and not math.isfinite(value):
        raise ConfigError(f"Config value '{key_path}' must be finite")
    # bool subclasses int, but configuration numeric fields must reject it.
    numeric_bool = isinstance(value, bool) and (
        expected is int
        or expected is float
        or (isinstance(expected, tuple) and any(item in (int, float) for item in expected))
    )
    if numeric_bool or not isinstance(value, expected):
        raise ConfigError(
            f"Config value '{key_path}' must be {_type_label(expected)}, "
            f"got {type(value).__name__}"
        )
    if isinstance(value, str):
        ensure_no_control_characters(value, f"Config value '{key_path}'")
    elif isinstance(value, list):
        for index, item in enumerate(value):
            _validate_value_type(item, str, f"{key_path}[{index}]")


def _validate_table(
    values: dict[str, Any], schema: dict[str, ExpectedType], section_name: str,
) -> None:
    unknown = sorted(set(values) - set(schema))
    if unknown:
        for key in unknown:
            ensure_no_control_characters(key, f"Key in '{section_name}'")
        dotted = ", ".join(f"{section_name}.{key}" for key in unknown)
        raise ConfigError(f"Unknown config key(s): {dotted}")
    for key, value in values.items():
        _validate_value_type(value, schema[key], f"{section_name}.{key}")


def _validate_raw_config(data: dict[str, Any]) -> None:
    unknown_sections = sorted(set(data) - set(SECTION_TYPES) - {"organelles"})
    if unknown_sections:
        for name in unknown_sections:
            ensure_no_control_characters(name, "Config section name")
        raise ConfigError(f"Unknown config section(s): {', '.join(unknown_sections)}")
    for section_name, values in data.items():
        if section_name == "organelles":
            _validate_organelle_tables(values)
            continue
        if not isinstance(values, dict):
            raise ConfigError(f"Section '{section_name}' must be a table/object")
        _validate_table(values, SECTION_TYPES[section_name], section_name)
        if section_name == "functional_annotation":
            for key, schema in (
                ("taxonomy", FUNCTIONAL_ANNOTATION_TAXONOMY_TYPES),
                ("consistency", FUNCTIONAL_ANNOTATION_CONSISTENCY_TYPES),
            ):
                if key in values:
                    _validate_table(values[key], schema, f"{section_name}.{key}")


def _validate_organelle_tables(value: object) -> None:
    if not isinstance(value, list):
        raise ConfigError("Config 'organelles' must be an array of tables ([[organelles]])")
    schema: dict[str, ExpectedType] = {
        "name": str, "organelle": str, "fasta": str, "gff": str, "genbank": str,
        "genetic_code": str, "topology": dict, "completeness": dict, "assessment_json": str,
        "st_comment": dict, "ff_definition": dict, "omit_features": list, "trna_overrides": dict,
    }
    for index, table in enumerate(value):
        section_name = f"organelles[{index}]"
        if not isinstance(table, dict):
            raise ConfigError(f"{section_name} must be a table")
        for key in ("name", "organelle"):
            require(table, key, section_name)
        _validate_table(table, schema, section_name)
        for key, item in table.items():
            if not isinstance(item, dict):
                continue
            key_path = f"{section_name}.{key}"
            if key == "st_comment":
                _validate_table(item, SECTION_TYPES["st_comment"], key_path)
                continue
            for tag, entry in item.items():
                ensure_no_control_characters(tag, f"Key in '{key_path}'")
                path = f"{key_path}.{tag}"
                if key != "trna_overrides":
                    _validate_value_type(entry, str, path)
                elif not isinstance(entry, dict) or set(entry) != {"gene", "product"}:
                    raise ConfigError(f"{path} must contain exactly 'gene' and 'product'")
                else:
                    for field, text in entry.items():
                        _validate_value_type(text, str, f"{path}.{field}")


def require(mapping: dict[str, Any], key: str, section: str) -> Any:
    if key not in mapping:
        raise ConfigError(f"Missing required key '{section}.{key}'")
    return mapping[key]


def listify(value: Any) -> list[str]:
    if value is None:
        return []
    if isinstance(value, list):
        return [str(item) for item in value]
    return [str(value)]


def section(data: dict[str, Any], name: str) -> dict[str, Any]:
    value = data.get(name, {})
    if isinstance(value, dict):
        return value
    raise ConfigError(f"Section '{name}' must be a table/object")


def load_project_config(data: dict[str, Any]) -> ProjectConfig:
    return ProjectConfig(
        name=str(require(data, "name", "project")),
        output_dir=data.get("output_dir"),
        approvals=data.get("approvals", {}),
    )


def load_inputs_config(data: dict[str, Any]) -> InputsConfig:
    return InputsConfig(
        fasta=str(require(data, "fasta", "inputs")),
        gff=str(require(data, "gff", "inputs")),
        exclude_contigs=list(data.get("exclude_contigs", [])),
    )


def load_sample_config(data: dict[str, Any]) -> SampleConfig:
    return SampleConfig(
        locus_tag=str(require(data, "locus_tag", "sample")),
        locus_tag_digits=int(data.get("locus_tag_digits", 6)),
        locus_tag_number_prefix=str(data.get("locus_tag_number_prefix", "")),
        scientific_name=str(require(data, "scientific_name", "sample")),
        strain=str(data.get("strain", "")),
        isolate=str(data.get("isolate", "")),
        tissue_type=str(data.get("tissue_type", "")),
        isolation_source=str(data.get("isolation_source", "")),
        geo_loc_name=str(data.get("geo_loc_name", "")),
        collection_date=str(data.get("collection_date", "")),
        sex=str(data.get("sex", "")),
        linkage_evidence=str(data.get("linkage_evidence", "paired-ends")),
        genetic_code=str(data.get("genetic_code", "1")),
    )


def load_submission_config(data: dict[str, Any]) -> SubmissionConfig:
    return SubmissionConfig(
        datatype=str(data.get("datatype", "WGS")),
        hold_date=str(data.get("hold_date", "")),
        bioproject=str(require(data, "bioproject", "submission")),
        biosample=str(require(data, "biosample", "submission")),
        sra=listify(data.get("sra", [])),
        keywords=listify(data.get("keywords", ["WGS"])),
    )


def load_submitter_config(data: dict[str, Any]) -> SubmitterConfig:
    return SubmitterConfig(
        ab_name=listify(require(data, "ab_name", "submitter")),
        contact=str(require(data, "contact", "submitter")),
        institute=str(require(data, "institute", "submitter")),
        department=str(require(data, "department", "submitter")),
        country=str(require(data, "country", "submitter")),
        state=str(require(data, "state", "submitter")),
        city=str(require(data, "city", "submitter")),
        street=str(require(data, "street", "submitter")),
        zip=str(require(data, "zip", "submitter")),
        phone=str(require(data, "phone", "submitter")),
        email=str(require(data, "email", "submitter")),
    )


def load_reference_config(data: dict[str, Any]) -> ReferenceConfig:
    return ReferenceConfig(
        title=str(require(data, "title", "reference")),
        ab_name=listify(require(data, "ab_name", "reference")),
        year=int(require(data, "year", "reference")),
        status=str(data.get("status", "Unpublished")),
    )


def load_st_comment_config(data: dict[str, Any]) -> StCommentConfig:
    return StCommentConfig(**data)


def load_organelle_config(data: dict[str, Any]) -> OrganelleConfig:
    values = data.copy()
    if "st_comment" in values:
        values["st_comment"] = load_st_comment_config(values["st_comment"])
    if "trna_overrides" in values:
        values["trna_overrides"] = {
            tag: TrnaOverride(**override) for tag, override in values["trna_overrides"].items()
        }
    return OrganelleConfig(**values)


def load_pipeline_config(data: dict[str, Any]) -> PipelineConfig:
    return PipelineConfig(**{
        **data, "replace_product_patterns": listify(data.get("replace_product_patterns")),
    })


def load_plots_config(data: dict[str, Any]) -> PlotsConfig:
    return PlotsConfig(**data)


def load_tools_config(data: dict[str, Any]) -> ToolsConfig:
    return ToolsConfig(**data)


def _float_settings(
    data: dict[str, Any], schema: dict[str, ExpectedType], section_name: str,
) -> dict[str, Any]:
    """Keep integer TOML literals in measurement fields normalized to floats."""
    values = data.copy()
    for key, value in data.items():
        if schema[key] == (int, float):
            try:
                values[key] = float(value)
            except OverflowError as exc:
                raise ConfigError(
                    f"Config value '{section_name}.{key}' must fit in a finite float"
                ) from exc
    return values


def load_databases_config(data: dict[str, Any]) -> DatabasesConfig:
    return DatabasesConfig(**_float_settings(data, SECTION_TYPES["databases"], "databases"))


def load_busco_config(data: dict[str, Any]) -> BuscoConfig:
    return BuscoConfig(**data)


def load_functional_annotation_config(data: dict[str, Any]) -> FunctionalAnnotationConfig:
    values = _float_settings(data, SECTION_TYPES["functional_annotation"], "functional_annotation")
    values["taxonomy"] = FunctionalAnnotationTaxonomyConfig(
        **_float_settings(
            values.get("taxonomy", {}), FUNCTIONAL_ANNOTATION_TAXONOMY_TYPES,
            "functional_annotation.taxonomy",
        )
    )
    values["consistency"] = FunctionalAnnotationConsistencyConfig(
        **_float_settings(
            values.get("consistency", {}), FUNCTIONAL_ANNOTATION_CONSISTENCY_TYPES,
            "functional_annotation.consistency",
        )
    )
    return FunctionalAnnotationConfig(**values)


def read_config_data(config_path: Path) -> dict[str, Any]:
    data, _ = _read_config_data_with_bytes(config_path)
    return data


def _read_config_bytes(config_path: Path) -> bytes:
    def require_regular(info: os.stat_result) -> None:
        if not stat.S_ISREG(info.st_mode):
            raise ConfigError(f"Project config must be a regular file: {config_path}")

    def opener(name: str, flags: int) -> int:
        # A pipe could replace the file between stat and open.
        return os.open(name, flags | getattr(os, "O_NONBLOCK", 0))

    require_regular(config_path.stat())
    with open(config_path, "rb", opener=opener) as handle:
        require_regular(os.fstat(handle.fileno()))
        return handle.read()


def _read_config_data_with_bytes(config_path: Path) -> tuple[dict[str, Any], bytes]:
    """Keep the original bytes for provenance and parse with universal newlines."""
    try:
        raw = _read_config_bytes(config_path)
        text = raw.decode("utf-8").replace("\r\n", "\n").replace("\r", "\n")
    except OSError as exc:
        raise ConfigError(f"Could not read config file {config_path}: {exc}") from exc
    except UnicodeDecodeError as exc:
        raise ConfigError(f"Invalid UTF-8 in {config_path} at byte {exc.start}") from exc
    try:
        payload: object = tomllib.loads(text)
    except tomllib.TOMLDecodeError as exc:
        raise ConfigError(f"Invalid TOML in {config_path}: {exc}") from exc
    except RecursionError as exc:
        raise ConfigError(f"Invalid TOML in {config_path}: nesting is too deep") from exc
    except (ValueError, OverflowError) as exc:
        raise ConfigError(f"Invalid TOML in {config_path}: number exceeds parser limits") from exc
    if not isinstance(payload, dict):
        raise ConfigError(f"TOML root must be a table in {config_path}")
    return payload, raw


def load_sections(data: dict[str, Any]) -> dict[str, Any]:
    _validate_raw_config(data)
    return {
        "project": load_project_config(section(data, "project")),
        "inputs": load_inputs_config(section(data, "inputs")),
        "sample": load_sample_config(section(data, "sample")),
        "submission": load_submission_config(section(data, "submission")),
        "submitter": load_submitter_config(section(data, "submitter")),
        "reference": load_reference_config(section(data, "reference")),
        "st_comment": load_st_comment_config(section(data, "st_comment")),
        "pipeline": load_pipeline_config(section(data, "pipeline")),
        "plots": load_plots_config(section(data, "plots")),
        "tools": load_tools_config(section(data, "tools")),
        "organelles": [load_organelle_config(item) for item in data.get("organelles", [])],
        "databases": load_databases_config(section(data, "databases")),
        "busco": load_busco_config(section(data, "busco")),
        "functional_annotation": load_functional_annotation_config(
            section(data, "functional_annotation")
        ),
    }
