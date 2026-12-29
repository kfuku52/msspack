"""Conservative wording edits for an explicitly requested final ANN copy."""
from __future__ import annotations

import re

from .product_names import (
    DOMAIN_MODEL_PATTERN,
    HYPOTHETICAL_PRODUCT,
    LOCALIZATION_COMPONENT,
    LOCALIZATION_PATTERN,
    LOCUS_IDENTIFIER_PATTERN,
    PLANT_LOCUS_PATTERN,
)

# Review also flags arbitrary PREFIX_12345 strings. Those can be real names.
_PLANT = rf"(?:{PLANT_LOCUS_PATTERN})(?:-like)?"
_PLANT_GROUP = rf"{_PLANT}(?:/{_PLANT})*"
_DRAFT = r"(?:selmodraft|rcom)_\d{5,}(?:-like)?"
_LOCUS = re.compile(LOCUS_IDENTIFIER_PATTERN, re.I)
_UNCERTAINTY = r"(?:putative|predicted|probable|possible|candidate|potential|likely)"
_ROMAN = r"(?=[ivxlcdm])m{0,3}(?:cm|cd|d?c{0,3})(?:xc|xl|l?x{0,3})(?:ix|iv|v?i{0,3})(?![a-z])"
# These labels can disappear in a generic fallback. A symbol such as Nad5
# or AtABC1 is not a simple isoform index, even inside parentheses.
_INDEX = rf"(?:[ax]?\d+|[a-z]|{_ROMAN})"
_ISOFORM = rf"isoform(?:(?:\s+|[-_])?{_INDEX}|\s+\({_INDEX}\))"
_EXTENT = r"(?:partial|fragment)"
_LABEL = rf"(?:{_ISOFORM}|{_UNCERTAINTY}|{LOCALIZATION_PATTERN}|{_EXTENT})"
_SEPARATOR = r"(?:,\s*|\s+)"
_SUFFIX = re.compile(rf"(?:^|{_SEPARATOR})(?:{_LABEL}|\({_LABEL}(?:{_SEPARATOR}{_LABEL})*\))$", re.I)
# Only complete names and parsed suffixes reach this check. Count each
# localization separately, including the components of a slash-separated label.
_LABEL_KINDS = (
    re.compile(r"\bisoform", re.I),
    re.compile(r"\bmember", re.I),
    re.compile(rf"\b{_UNCERTAINTY}\b", re.I),
    re.compile(rf"\b{LOCALIZATION_COMPONENT}\b", re.I),
)
_EXTENT_MARKER = re.compile(rf"\b(?:{_EXTENT}|full ?length|complete|truncated)\b", re.I)

_SYMBOL = r"At(?:ABC|MIF)\d+"
_LEADING = re.compile(
    rf"(?P<modifier>(?:{_UNCERTAINTY}\s+)?){_PLANT_GROUP}(?:{_SEPARATOR}|/(?={_SYMBOL}(?:,|$)))", re.I,
)
_ID = rf"(?:{_DRAFT}|{_PLANT_GROUP})"
_TRAILING = re.compile(rf"(?:^|{_SEPARATOR}|\s+-\s+)(?:{_ID}|\({_ID}\)|\[{_ID}\]),?$", re.I)
_PLANT_LABEL = rf"(?:{_PLANT_GROUP}|\({_PLANT_GROUP}\)|\[{_PLANT_GROUP}\])"
_PLANT_RUN = re.compile(rf"(?:^|{_SEPARATOR})(?:{_PLANT_LABEL}{_SEPARATOR})+", re.I)
_TERMINUS = r"(?:[nc]-terminal|\([nc]-terminal(?: fragment)?\))"
_CLASS = r"(?:domain|family|superfamily)"
_STATE = r"(?:hypothetical|unknown|uncharacteri[sz]ed|unnamed)"
_GENERIC_MODIFIER = re.compile(
    rf"(?P<extent>{_EXTENT})|(?P<uncertainty>{_UNCERTAINTY})|(?P<conserved>conserved)|(?P<state>{_STATE})"
)
_GENERIC_NOUN = re.compile(
    rf"(?:(?P<before>{_TERMINUS}) )?(?P<head>(?:{_CLASS}|domain-containing)(?: protein)?|"
    rf"(?:{_ISOFORM} )?protein(?: (?:product|of unknown function|{_CLASS}))?|product|homolog(?:ue)?)"
    rf"(?:,? (?P<after>{_TERMINUS}))?"
)


def _designation(member: str) -> str:
    """A bare or parenthesized designation following a supported name."""
    value = rf"{member}(?:-like)?"
    return rf"(?:{value}|\({value}\))"


def _named_member(member: str) -> str:
    """Also accept the normalizer's '<member>-like protein' ending."""
    return rf"(?:{_designation(member)}|{member}-like protein)"


# Each name has one member slot. The evolutionary wording normalizer can
# express similarity to the class ("kinase-like protein 2") or the member
# ("kinase 2-like protein"). Neither licenses another member or protein.
_MEMBER = rf"(?!(?:{_EXTENT}|isoform|member|subunit))[a-z]*\d[a-z0-9]*"
_MARKED_MEMBER = rf"(?:member\s+)?{_MEMBER}"
_MEMBER_SUFFIX = rf"(?:\s+{_designation(_MARKED_MEMBER)})?"
_GREEK = (r"alpha|beta|gamma|delta|epsilon|zeta|eta|theta|iota|kappa|lambda|mu|nu|xi|"
          r"omicron|pi|rho|sigma|tau|upsilon|phi|chi|psi|omega")
_LETTER = rf"(?:{_GREEK}|[a-z]|{_ROMAN})"
_DESIGNATOR = rf"(?:{_MEMBER}|{_LETTER}(?:-\d+[a-z]?)?)"
_MARKED_DESIGNATOR = rf"(?:member )?{_DESIGNATOR}"
_UNIT = rf"(?:{_DESIGNATOR}|(?:{_GREEK}) \d+[a-z]?)"

# A relationship to a locus can look like a functional description. Match
# the entire nominal phrase, including the words *before* the head noun.
_MODIFIER = re.compile(rf"^(?:{_UNCERTAINTY}|conserved|similar to|related to) ", re.I)
_RESIDUE = r"(?:serine/threonine|tyrosine|serine|threonine)"
_KINASE = rf"(?:inactive )?(?:(?:protein )?(?:{_RESIDUE} )?|{_RESIDUE} protein )kinase"
_FUNCTION = (
    rf"(?:ATPase|{_KINASE}|(?:ubiquitin )?ligase|transferase|"
    r"(?:ABC )?transporter|receptor|channel|enzyme|(?:malate|cellulose|ATP) synthase|"
    r"glutathione S-transferase|(?:ATP-dependent|DNA) helicase|NADH dehydrogenase)"
)
_PROTEIN_CLASS = (
    r"(?:14-3-3|membrane|uncharacterized mitochondrial|F-box(?:/kelch-repeat)?|DNA-binding|"
    r"zinc finger|(?:pentatricopeptide|TPR|hexapeptide) repeat-containing)"
)
_COMPLEX = (
    rf"(?:{_FUNCTION}|ATP synthase F[01]|DNA-directed RNA polymerase {_ROMAN}|"
    r"signal peptidase complex catalytic|tRNA \(adenine\(\d+\)-N\(\d+\)\)-methyltransferase non-catalytic)"
)
_MODEL = rf"(?:{DOMAIN_MODEL_PATTERN}|DUF\d+)"
_FAMILY = rf"(?:ABC|(?:UDP-)?glycosyltransferase|{_MODEL}|{_FUNCTION}) family(?: \d+)?"
_PROTEIN = rf"(?:{_PROTEIN_CLASS}|{_FAMILY})"
_CLASS_NAME = re.compile(rf"{_FUNCTION}|{_PROTEIN} protein|(?:{_FUNCTION}|{_PROTEIN})-like protein", re.I)
_MEMBER_END = re.compile(rf" {_named_member(_MARKED_DESIGNATOR)}$", re.I)
_MEMBER_CLASS = re.compile(
    rf"(?:{_FUNCTION}|mechanosensitive ion channel|DNA repair|(?:small|large) ribosomal subunit) protein", re.I,
)
_FAMILY_CLASS = re.compile(
    rf"{_FAMILY}|{_FUNCTION} (?:{_LETTER} family|(?:sub)?family {_LETTER})", re.I,
)
# "Subunit" is a noun, but "subunit-like" needs its own noun before the ID.
_SUBUNIT_NAME = re.compile(
    rf"{_COMPLEX} (?:subunit {_named_member(_UNIT)}"
    rf"|{_designation(_UNIT)} subunit(?:-like protein)?|{_LETTER} subunit {_named_member(_MEMBER)})", re.I,
)
_OTHER_NAME = re.compile(
    r"DNA 5'-3' helicase FANCJ|glyceraldehyde-3-phosphate dehydrogenase [AB]|"
    rf"cytochrome P450 \(CYP\) superfamily protein|{_SYMBOL}", re.I,
)

# A domain head alone doesn't make its preceding words a name. For example,
# "binds kinase" describes a relationship, while "tyrosine kinase" names a class.
_DOMAIN_TYPES = (
    _MODEL, _FUNCTION, _PROTEIN_CLASS,
    r"ClfA|PspC|RcsF|PH|KOW|EGF|D15|RNase [a-z]|MCP signaling|ETX/MTX2|LPXTG-anchor|solute-binding",
    r"ABC|X|Ig|KH|LIM|RRM|GATA|B3|SH[23]|myb/SANT|BTB/POZ|rhodanese|EF-hand|transmembrane helix|helix-turn-helix",
    r"(?:DNA|RNA)(?: recognition motif|[ -]binding)|reverse transcriptase",
    r"(?:[CH]\d+(?:[CH]\d*)+(?:-type)? )?(?:zinc|RING) finger|zinc finger [CH]\d+(?:[CH]\d*)+-type",
    r"ABC\d+ atypical kinase|pre-mRNA processing factor \d+ \([a-z]+\d+\)",
    rf"(?:{_SYMBOL}, ?(?:{_UNCERTAINTY} )?)?LRR",
    r"(?:ankyrin|WD40|TPR)(?: repeat)?|leucine-rich repeat|HMG \(high mobility group\) box|bZIP transcription factor",
    r"casparian strip membrane protein|plant-specific B3-DNA binding",
)
_DOMAIN_HEAD = r"(?:-like)? domain(?:-containing)? protein"
_DOMAIN_END = _DOMAIN_HEAD + _MEMBER_SUFFIX
_DOMAIN = re.compile(rf"(?:{'|'.join(_DOMAIN_TYPES)}){_DOMAIN_END}", re.I)

# Without an ID, a repeated phrase can stand alone or follow a named repeat.
# The derived protein already has a member before the comma.
_DOMAIN_PHRASE = r"\bdomain-containing\s+protein\b"
_DOMAIN_NOUN = r"(?:nodulin|malectin|cyclin|capsid)"
_WORDING_ONLY = re.compile(
    rf"{_DOMAIN_PHRASE}{_MEMBER_SUFFIX}|"
    rf"(?:{_DOMAIN_NOUN}|(?=[a-z]){_MEMBER} repeat){_DOMAIN_END}|"
    rf"retrotransposon-derived protein (?=[a-z]){_MEMBER}, ?[nc]-terminal {_DOMAIN_NOUN}{_DOMAIN_HEAD}", re.I,
)
# Match whole adjectives. A shared ending does not identify a domain.
_SYMBOL_DOMAIN = re.compile(
    rf"(?:zinc-rich|mixed-case) (?-i:[A-Z][a-z]+[A-Z][a-zA-Z]*){_DOMAIN_END}", re.I,
)

# Wording edits can only shorten the terminal phrase. The descriptor, member
# and labels are outside the replacement, even for an unfamiliar domain.
_REPEATED = re.compile(
    rf"({_DOMAIN_PHRASE})(?:{_SEPARATOR}{_DOMAIN_PHRASE})+(?={_MEMBER_SUFFIX}$)", re.I,
)
_LIKE_DOMAIN = re.compile(
    rf"(?<=[\w)])(-like\s+domain)-containing(?=\s+protein{_MEMBER_SUFFIX}$)", re.I,
)


def _split_labels(value: str) -> tuple[str, str]:
    """Separate complete label groups, leaving their spelling and order intact."""
    name = value.rstrip()
    while suffix := _SUFFIX.search(name):
        base = name[:suffix.start()]
        # "unknown fragment" is a noun phrase, not two standalone labels.
        if re.fullmatch(rf"\s+{_EXTENT}", suffix[0], re.I) and re.search(rf"\b{_STATE}$", base, re.I):
            break
        name = base
    return name, value[len(name):]


def _conflicting_labels(product: str, *, fallback: bool) -> bool:
    """Check the whole input, including each component of a slash-separated location."""
    labels = re.sub(r"[-_\s]+", " ", product.casefold())
    if any(len(pattern.findall(labels)) > 1 for pattern in _LABEL_KINDS):
        return True
    if len(set(re.findall(r"\b([nc]) terminal\b", labels))) > 1:
        return True
    extents = _EXTENT_MARKER.findall(labels)
    # Identical extent labels are harmless only when no labels will be retained.
    return len(extents) > 1 and (not fallback or len(set(extents)) > 1)


def _generic_description(name: str) -> tuple[str, str, str] | None:
    """Consume each modifier kind once, then require a complete generic remainder."""
    remainder = name.casefold()
    modifiers: dict[str, str] = {}
    while remainder:
        word, _, rest = remainder.partition(" ")
        label = _GENERIC_MODIFIER.fullmatch(word)
        if not label or not label.lastgroup:
            break
        kind = label.lastgroup
        # A standalone state is generic. "Unknown fragment" is ambiguous.
        if kind in modifiers or (not rest and kind in {"extent", "uncertainty"}):
            return None
        modifiers[kind] = word
        remainder = rest
    adjectives = " ".join(modifiers[kind] for kind in ("conserved", "state") if kind in modifiers)
    if not remainder or re.fullmatch(_TERMINUS, remainder):
        return "", remainder.strip("()"), adjectives
    match = _GENERIC_NOUN.fullmatch(remainder)
    if not match or (match["before"] and match["after"]):
        return None
    end = (match["before"] or match["after"] or "").strip("()")
    return match["head"], end, adjectives


def _generic_only(name: str) -> bool:
    """A run of plant IDs may interrupt one description or separate two echoes."""
    # Never join a bare isoform marker to a designation across a locus.
    parts = [part for part in _PLANT_RUN.split(name) if part]
    if any(re.search(r"\bisoform$", part, re.I) for part in parts):
        return False
    joined = " ".join(parts)
    if _LOCUS.search(joined):
        return False
    if not joined or _generic_description(joined):
        return True
    if len(parts) != 2:
        return False
    prefix, ending = map(_generic_description, parts)
    if not prefix or not ending or not ending[0].endswith("protein"):
        return False
    # A bare "protein" may introduce a longer generic description. Otherwise
    # class and terminus must agree, as must any adjectives present on both.
    head, end, adjectives = prefix
    other_head, other_end, other_adjectives = ending
    if adjectives and other_adjectives and adjectives != other_adjectives:
        return False
    return prefix == ("protein", "", "") or (head == other_head and end == other_end)


def _complete_name(name: str, *, has_locus: bool, suffix: str) -> bool:
    """Check a normalized copy. All modifiers and designations stay in the ANN."""
    normalized = " ".join(name.split())
    base = _MODIFIER.sub("", normalized)
    if _DOMAIN.fullmatch(base):
        # A domain and its member may independently carry "-like".
        return True
    if not has_locus:
        # Do not accept arbitrary text before a repairable ending. It may
        # contain another localization, a label instead of a name, or a target.
        if _WORDING_ONLY.fullmatch(base):
            return True
        return (base != normalized and _SYMBOL_DOMAIN.fullmatch(base) is not None
                and not any(pattern.search(base + suffix) for pattern in _LABEL_KINDS))
    if base.casefold().count("-like") > 1:
        return False
    if _CLASS_NAME.fullmatch(base) or _SUBUNIT_NAME.fullmatch(base) or _OTHER_NAME.fullmatch(base):
        return True
    # Peel at most one member. A family number is not itself a member,
    # and an explicit member marker is required after a bare family.
    if not (member := _MEMBER_END.search(base)):
        return False
    head = base[:member.start()]
    if _CLASS_NAME.fullmatch(head) or _MEMBER_CLASS.fullmatch(head):
        return True
    return "member " in member[0].casefold() and bool(_FAMILY_CLASS.fullmatch(head))


def _without_loci(name: str, suffix: str) -> tuple[str, str] | None:
    """Propose a name and its labels for checking, or an empty name for the fallback."""
    while trailing := _TRAILING.search(name):
        name, labels = _split_labels(name[:trailing.start()])
        suffix = labels + suffix

    # An isoform designation can itself look like a locus. Never remove it.
    if _LOCUS.search(suffix):
        return None
    name = _REPEATED.sub(r"\1", name)
    if _generic_only(" ".join(name.split())):
        return "", suffix

    if leading := _LEADING.match(name):
        name = leading["modifier"] + name[leading.end():]
    elif echo := _PLANT_RUN.search(name):
        ending = " ".join(name[echo.end():].split()).casefold()
        name, labels = _split_labels(name[:echo.start()])
        if not (_generic_description(ending) and ending.endswith("protein")
                and " ".join(name.split()).casefold().endswith(" " + ending)):
            return None
        name = _REPEATED.sub(r"\1", name)
        suffix = labels + suffix
    if _LOCUS.search(name) or _LOCUS.search(suffix):
        return None
    return name, suffix


def fix_cds_product(product: str) -> str:
    """Return the original text unless a specific repair applies."""
    original = " ".join(product.split())
    has_locus = _LOCUS.search(original) is not None
    if not has_locus and "domain-containing protein" not in original.casefold():
        return product
    if "-like-like" in original.casefold():
        return product

    body = product.strip()
    name, suffix = _split_labels(body)
    if has_locus:
        retained = _without_loci(name, suffix)
        if retained is None:
            return product
        name, suffix = retained
    else:
        name = _REPEATED.sub(r"\1", name)
    fallback = has_locus and not name
    if not fallback and not _complete_name(name, has_locus=has_locus, suffix=suffix):
        return product
    if _conflicting_labels(original, fallback=fallback):
        return product
    repaired = HYPOTHETICAL_PRODUCT if fallback else _LIKE_DOMAIN.sub(r"\1", name) + suffix
    return product.replace(body, repaired, 1)
