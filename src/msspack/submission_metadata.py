"""Date format and metadata checks for grouped genome MSS entries."""
from __future__ import annotations

import re
from collections.abc import Iterator
from dataclasses import dataclass, field
from datetime import date
from typing import TYPE_CHECKING

from .utils import MSSPackError

if TYPE_CHECKING:
    from .submission_review import _Block

WarningRow = tuple[str, str, str, str, str, str]
_ASSEMBLY = ("Assembly Name", "Genome Coverage", "Sequencing Technology")
_SOURCE = ("strain", "isolate", "organelle", "ff_definition")
METADATA_FEATURES = {
    **dict.fromkeys(_ASSEMBLY, "ST_COMMENT"),
    "strain": "source", "isolate": "source", "hold_date": "DATE",
}


def _valid_hold_date(value: str) -> bool:
    if not re.fullmatch(r"[0-9]{8}", value):
        return False
    try:
        date.fromisoformat(value)
    except ValueError:
        return False
    return True


def date_warnings(entry: str, block: _Block, *, repeated: bool = False) -> Iterator[WarningRow]:
    dates = block.qualifiers.get("hold_date", [])
    if block.feature != "DATE" and not dates:
        return
    if entry != "COMMON" or block.feature != "DATE":
        yield ("misplaced_hold_date", entry, block.feature, "", block.location,
               "Use DATE/hold_date only in COMMON")
    if repeated or len(dates) != 1 or not _valid_hold_date(dates[0]):
        yield ("invalid_hold_date", entry, block.feature, "", block.location,
               "Supply only one DATE with one real YYYYMMDD calendar date (8 ASCII digits) or omit DATE")


def _assembly_fields(block: _Block) -> tuple[str, ...]:
    if block.feature == "ST_COMMENT":
        if block.value("tagset_id").strip() == "Genome-Assembly-Data":
            return _ASSEMBLY
        # The WGS review also accepts a bare Genome Coverage comment.
        if "tagset_id" not in block.qualifiers and "Genome Coverage" in block.qualifiers:
            return ("Genome Coverage",)
    return ()


def metadata_ambiguities(entry: str, blocks: list[_Block]) -> Iterator[WarningRow]:
    """Do not silently select the first or last of competing review values."""
    assembly_seen = False
    for block in blocks:
        keys: tuple[str, ...]
        if fields := _assembly_fields(block):
            if assembly_seen:
                yield ("ambiguous_metadata", entry, block.feature, "", block.location,
                       "Use one Genome-Assembly-Data comment per entry or COMMON header")
            assembly_seen = True
            keys = ("tagset_id", *fields)
        elif block.feature == "ST_COMMENT":
            keys = ("tagset_id",)
        elif block.feature == "source":
            keys = _SOURCE
        elif block.feature == "DATATYPE":
            keys = ("type",)
        else:
            continue
        for key in keys:
            if len(block.qualifiers.get(key, ())) > 1:
                yield ("ambiguous_metadata", entry, block.feature, "", block.location,
                       f"Supply only one {key} on this {block.feature}")


def expectations(isolate: str | None, strain: str | None, hold_date: str | None) -> dict[str, str]:
    expected = {}
    for name, value in (("isolate", isolate), ("strain", strain)):
        if value is not None:
            if not value.strip():
                raise MSSPackError(f"--expected-{name} requires a nonempty value")
            expected[name] = value.strip()
    if hold_date is not None:
        if not _valid_hold_date(hold_date):
            raise MSSPackError("--expected-hold-date requires a valid YYYYMMDD date")
        expected["hold_date"] = hold_date
    return expected


def _display(value: str) -> str:
    return repr(value) if value else "<missing>"


@dataclass(slots=True)
class MetadataReview:
    """Keep one example entry per distinct effective value, including absence."""

    common: dict[str, str] = field(default_factory=dict)
    common_circular: bool = False
    observed: dict[str, dict[str, str]] = field(default_factory=dict)
    missing_coverage: list[str] = field(default_factory=list)

    def observe_entry(
        self, entry: str, blocks: list[_Block], *, is_wgs: bool = False,
    ) -> tuple[_Block, dict[str, str], bool] | None:
        """Record effective metadata even when only comparing a companion."""
        values = self.common.copy()
        circular = self.common_circular
        sources = [block for block in blocks if block.feature == "source"]
        source = sources[0] if len(sources) == 1 else None
        keys: tuple[str, ...]
        for block in blocks:
            if block.feature == "ST_COMMENT":
                keys = _assembly_fields(block)
            elif block is source:
                keys = _SOURCE
            elif block.feature == "DATE":
                keys = ("hold_date",)
            elif block.feature == "TOPOLOGY":
                circular = block.qualifiers.get("circular") == [""]
                continue
            else:
                continue
            for key in keys:
                if key in block.qualifiers:
                    values[key] = block.value(key).strip()
        if entry == "COMMON":
            self.common, self.common_circular = values, circular
            return None
        if is_wgs and not values.get("Genome Coverage"):
            self.missing_coverage.append(entry)

        if source is None:
            return None
        for key in METADATA_FEATURES:
            examples = self.observed.setdefault(key, {})
            examples.setdefault(values.get(key, ""), entry)

        return source, values, circular

    def review_entry(self, entry: str, blocks: list[_Block], *, is_wgs: bool = False) -> Iterator[WarningRow]:
        observed = self.observe_entry(entry, blocks, is_wgs=is_wgs)
        if observed is None:
            return
        source, values, circular = observed
        if not values.get("organelle"):
            return
        definition = values.get("ff_definition", "")
        if circular and re.search(r"\bdraft\b", definition, re.IGNORECASE):
            yield ("circular_organelle_draft_definition", entry, "source", source.value("locus_tag"),
                   source.location, f"ff_definition={definition}. Check the draft wording and topology. "
                   "Circularity alone does not establish completeness.")
        for block in blocks:
            if block.feature == "tRNA":
                gene = block.value("gene")
                if re.fullmatch(r"trn(?:[A-Z]|fM)-[ACGTU]{3}", gene):
                    yield ("organelle_trna_gene_suffix", entry, "tRNA", block.value("locus_tag"),
                           block.location, f"gene={gene}. Check whether to omit the anticodon suffix.")

    def warnings(self, expected: dict[str, str]) -> Iterator[WarningRow]:
        for key, examples in self.observed.items():
            first = next(iter(examples))
            field_name = key.lower().replace(" ", "_")
            for value, entry in examples.items():
                if value != first:
                    yield (f"inconsistent_{field_name}", entry, METADATA_FEATURES[key], "", "",
                           f"{key} is {_display(value)}, compared with {_display(first)} at {examples[first]}")
                if key in expected and value != expected[key]:
                    yield (f"unexpected_{field_name}", entry, METADATA_FEATURES[key], "", "",
                           f"{key} is {_display(value)}, expected {_display(expected[key])}")

    def compare(self, companion: MetadataReview) -> Iterator[WarningRow]:
        """The caller explicitly identified both files as belonging to one assembly."""
        def describe(examples: dict[str, str]) -> str:
            return ", ".join(f"{entry}={_display(value)}" for value, entry in examples.items())

        for key, primary in self.observed.items():
            other = companion.observed.get(key)
            if not other or primary.keys() == other.keys():
                continue
            field_name = key.lower().replace(" ", "_")
            entry = next(
                entry for examples, opposite in ((other, primary), (primary, other))
                for value, entry in examples.items() if value not in opposite
            )
            yield (f"companion_{field_name}_mismatch", entry, METADATA_FEATURES[key], "", "",
                   f"{key} differs between primary ({describe(primary)}) and companion ({describe(other)})")
