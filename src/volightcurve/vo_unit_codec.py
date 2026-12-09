"""Single codec for VO / Astropy unit strings ↔ internal unitless ``None``.

**Internal model** (``PhotCal``, photcal dicts, table metadata):
``None`` means dimensionless / unitless.

**VOTable wire** (IVOA VOUnits 1.1, REC 2023-12-15): ``1`` denotes dimensionless. The
empty string is NOT a valid unit string in 1.1, so it is never written. An absent or
unknown unit is written as no ``unit`` attribute at all. On read, ``1``, the empty string
(files of earlier versions), the Astropy ``---`` sentinel and a dimensionless ``Unit`` all
map to ``None``.

**Astropy quirk:** a dimensionless ``Param(unit="1")`` is serialised as ``unit="---"`` and
re-read as ``UnrecognizedUnit(---)``. Ingest maps that sentinel back to ``None``; export
post-processes ``unit="---"`` to ``VO_DIMENSIONLESS_WIRE``.

``inspect_unit_string`` reports what a unit string breaks in VOUnits 1.1 (informative, it
never raises); the codec itself does not reject unit strings.
"""

from __future__ import annotations

import re
import warnings
from dataclasses import dataclass, field
from typing import Any

import astropy.units as u

# VOUnits 1.1: "1" = dimensionless. Change only here for file export/import.
VO_DIMENSIONLESS_WIRE = "1"

# Astropy VOTable stand-in for an empty unit attribute (not a physical unit).
_ASTROPY_EMPTY_UNIT_SENTINELS = frozenset({"---"})

_UNIT_ATTR_EMPTY_SENTINEL_RE = re.compile(
    rb'\bunit\s*=\s*([\'"])---\1',
    flags=re.IGNORECASE,
)


def is_dimensionless_wire(value: Any) -> bool:
    """Returns whether a wire/Astropy unit value means dimensionless.

    Args:
        value: ``None``, string, or Astropy unit instance from a PARAM/FIELD.

    Returns:
        bool: ``True`` for unitless / empty / Astropy ``---`` sentinel.
    """
    if value is None:
        return True
    if isinstance(value, u.UnitBase):
        if isinstance(value, u.UnrecognizedUnit):
            return str(value).strip() in _ASTROPY_EMPTY_UNIT_SENTINELS
        try:
            return value.is_equivalent(u.dimensionless_unscaled) and (
                value == u.dimensionless_unscaled
                or str(value).strip() in ("", "1")
            )
        except (ValueError, u.UnitsError, u.UnitTypeError):
            return False
    text = str(value).strip()
    if text in ("", VO_DIMENSIONLESS_WIRE) or text in _ASTROPY_EMPTY_UNIT_SENTINELS:
        return True
    return False


def to_internal(value: Any) -> str | None:
    """Maps a file/Astropy/UI unit value to internal storage.

    Args:
        value: Raw unit from VOTable, metadata, or UI.

    Returns:
        str or None: Non-empty unit label, or ``None`` when dimensionless.
    """
    if is_dimensionless_wire(value):
        return None
    if isinstance(value, u.UnitBase):
        try:
            if value.is_equivalent(u.dimensionless_unscaled) and (
                value == u.dimensionless_unscaled
            ):
                return None
            return value.to_string("vounit")
        except (ValueError, u.UnitsError, u.UnitTypeError):
            text = str(value).strip()
            return text or None
    text = str(value).strip()
    return text or None


def parse_unit_text(text: str) -> u.UnitBase:
    """Parses unit text given in Python: generic syntax first, VOUnit for quoted symbols.

    Text that the generic Astropy syntax reads is parsed as before. Text with a quoted
    symbol, such as ``'electron'.s**-1`` (VOUnits 1.1, section 2.11; the Gaia DR4 flux
    unit), is read in the VOUnit syntax. Other text is not tried in VOUnit, which in
    some Astropy versions accepts any word as a new unit.

    Args:
        text (str): Unit text (internal form, not empty).

    Returns:
        astropy.units.UnitBase: The parsed unit.

    Raises:
        ValueError: When the text parses in neither syntax. Astropy refuses a quoted
            unit whose name was already defined by an unquoted one in the same
            process (docs/known_issues.md, issue 5).
    """
    text = str(text).strip()
    try:
        return u.Unit(text)
    except (ValueError, TypeError) as generic_error:
        if "'" not in text:
            raise ValueError(f"{text!r} is not a valid unit: {generic_error}") from generic_error
    try:
        return u.Unit(text, format="vounit")
    except (ValueError, TypeError) as vounit_error:
        raise ValueError(f"{text!r} is not a valid unit: {vounit_error}") from vounit_error


_PLAIN_UNIT_WORD_RE = re.compile(r"^[A-Za-z_]\w*$")


def _vounit_standard_names():
    """Returns the unit names of the VOUnit standard as Astropy knows them.

    Read from ``astropy.units.format.VOUnit._units`` (private, present in Astropy 6.1.7
    and 8.0.3). Custom units defined while parsing files are not in it.

    Returns:
        collections.abc.Container or None: The names; ``None`` when this Astropy has
            no such table (nothing is quoted then, as before).
    """
    try:
        from astropy.units.format import VOUnit

        names = VOUnit._units
    except (ImportError, AttributeError):
        return None
    return names if hasattr(names, "__contains__") else None


def _vounit_base_text(base: u.UnitBase) -> tuple[str | None, bool]:
    """Returns the VOUnit text of one base unit and whether it had to be quoted.

    A base whose name is not a VOUnit standard unit, but which Astropy itself knows
    (``electron``), is quoted (VOUnits 1.1, section 2.11). Astropy may write such a
    base unquoted: a custom unit defined by an unquoted ``electron`` in a file, or,
    in Astropy 8, its own electron once a custom unit of that name exists. Only a
    plain word is quoted; other text is left as before (``%`` is left to Astropy,
    an unknown word such as ``foo`` stays unquoted, as its zero-point text does).
    The checks use the generic parser, which adds nothing to the VOUnit parser
    (docs/known_issues.md, issue 5).

    Args:
        base (astropy.units.UnitBase): One base of a unit.

    Returns:
        tuple: ``(text, quoted)``; ``(None, False)`` when the base cannot be written.
    """
    try:
        text = base.to_string("vounit")
    except (ValueError, u.UnitsError):
        text = None
    if text is not None and text.startswith("'"):
        return text, False
    standard = _vounit_standard_names()
    if standard is None or (text is not None and text in standard):
        return text, False
    word = base.to_string()
    if isinstance(base, u.PrefixUnit):
        return _quoted_prefixed_base(base, word, text)
    if _PLAIN_UNIT_WORD_RE.match(word):
        try:
            u.Unit(word)
        except (ValueError, TypeError):
            return text, False
        return f"'{word}'", True
    return text, False


# Prefixes VOUnit accepts in front of a quoted unit (Astropy's pattern for quoted units).
_QUOTED_UNIT_PREFIXES = frozenset("YZEPTGMkhdcmunpfazy")


def _quoted_prefixed_base(base: u.PrefixUnit, word: str, text: str | None) -> tuple[str | None, bool]:
    """Writes a prefixed unit outside VOUnit with the prefix before the quotes.

    ``nmgy`` (nanomaggy) becomes ``n'mgy'``, which VOUnit reads as 1e-9 ``'mgy'``;
    a quoted ``'nmgy'`` would lose the prefix. A prefix VOUnit does not accept there
    leaves the base as it was.

    Args:
        base (astropy.units.PrefixUnit): The prefixed base.
        word (str): Its name in the generic syntax.
        text (str, optional): Its VOUnit text, when Astropy gave one.

    Returns:
        tuple: ``(text, quoted)`` as for ``_vounit_base_text``.
    """
    represents = base.represents
    if len(represents.bases) != 1 or represents.powers[0] != 1:
        return text, False
    root_word = represents.bases[0].to_string()
    if not _PLAIN_UNIT_WORD_RE.match(root_word) or not word.endswith(root_word):
        return text, False
    prefix = word[: -len(root_word)]
    if prefix not in _QUOTED_UNIT_PREFIXES:
        return text, False
    return f"{prefix}'{root_word}'", True


def quoted_vounit_text(unit: u.UnitBase) -> str | None:
    """Returns VOUnit text for a unit with a base VOUnit does not know, quoting that base.

    ``electron / s`` becomes ``'electron'.s**-1`` (the Gaia DR4 spelling). Used by the
    writer for a FIELD and for the zero point of its PhotCal alike, so both carry the
    same text.

    Args:
        unit (astropy.units.UnitBase): The unit to write.

    Returns:
        str or None: The quoted text; ``None`` when no base needs quoting, or the unit
            has a scale factor or a non-integer power (left to Astropy, as before).
    """
    if isinstance(unit, u.UnrecognizedUnit):
        return None
    try:
        bases, powers, scale = unit.bases, unit.powers, unit.scale
    except AttributeError:
        return None
    parts = []
    any_quoted = False
    for base, power in zip(bases, powers):
        text, quoted = _vounit_base_text(base)
        if text is None:
            return None
        any_quoted = any_quoted or quoted
        if power != int(power):
            return None
        parts.append(text if power == 1 else f"{text}**{int(power)}")
    if not any_quoted or scale != 1 or not parts:
        return None
    return ".".join(parts)


def quoted_vounit_text_from_text(text: str | None) -> str | None:
    """Returns the quoted VOUnit form of unit text whose unit needs a quoted base.

    The text is read in the generic Astropy syntax (``electron / s``, ``electron.s-1``
    and ``electron s-1`` all read as Astropy's electron per second). Text that does not
    read there, or whose unit needs no quoting, gives ``None``: the caller keeps it
    as it is.

    Args:
        text (str, optional): Unit text.

    Returns:
        str or None: The quoted text, or ``None``.
    """
    if text is None or not str(text).strip():
        return None
    try:
        unit = u.Unit(str(text).strip())
    except (ValueError, TypeError):
        return None
    return quoted_vounit_text(unit)


def to_wire(internal: str | None) -> str:
    """Maps internal storage to the VOTable ``unit`` attribute string.

    Args:
        internal (str, optional): Internal unit (``None`` = dimensionless). A caller that
            has an absent or unknown unit writes no ``unit`` attribute and does not call
            this function.

    Returns:
        str: Wire token; ``VO_DIMENSIONLESS_WIRE`` (``1``) when unitless.
    """
    if internal is None or str(internal).strip() == "":
        return VO_DIMENSIONLESS_WIRE
    return str(internal).strip()


def to_display(internal: str | None) -> str:
    """Maps internal storage to a UI label (never ``None`` or ``---``).

    Args:
        internal (str, optional): Internal unit.

    Returns:
        str: British English display label.
    """
    if internal is None or str(internal).strip() == "":
        return "dimensionless"
    text = str(internal).strip()
    if text in _ASTROPY_EMPTY_UNIT_SENTINELS:
        return "dimensionless"
    return text


def rewrite_astropy_empty_unit_attributes(xml_payload: bytes) -> bytes:
    """Rewrites Astropy ``unit="---"`` attributes to ``VO_DIMENSIONLESS_WIRE`` (``1``).

    Call after ``VOTableFile.to_xml`` so on-disk VOTables carry the VOUnits 1.1
    token for dimensionless quantities.

    Args:
        xml_payload (bytes): Serialised VOTable XML.

    Returns:
        bytes: XML with empty-unit sentinels normalised.
    """
    if not xml_payload:
        return xml_payload
    wire = VO_DIMENSIONLESS_WIRE.encode("ascii")
    replacement = b'unit="' + wire + b'"'

    def _replace(match: re.Match[bytes]) -> bytes:
        return replacement

    return _UNIT_ATTR_EMPTY_SENTINEL_RE.sub(_replace, xml_payload)


_RESERVED_UNIT_WORDS = frozenset({"unknown"})


@dataclass
class UnitReport:
    """Findings about one unit string against VOUnits 1.1.

    Attributes:
        unit (str or None): The text that was inspected.
        errors (list[str]): Breaches of the VOUnits 1.1 syntax or reserved words.
        notes (list[str]): Informative remarks (for example a unit outside the VOUnits
            table, which the standard allows).
    """

    unit: str | None
    errors: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        """Returns whether the unit string has no error (notes do not count).

        Returns:
            bool: ``True`` when ``errors`` is empty.
        """
        return not self.errors


def inspect_unit_string(value: str | None) -> UnitReport:
    """Reports what a unit string breaks in VOUnits 1.1. Never raises.

    ``None`` (no unit declared) is fine. The checks: empty string or the Astropy ``---``
    sentinel, the reserved word ``unknown``, whitespace, ``*`` used as a product sign, a
    string Astropy cannot parse, and (as a note, not an error) a unit that is not in the
    VOUnits table, such as ``electron``.

    Args:
        value (str, optional): Unit text as found on the wire or in metadata.

    Returns:
        UnitReport: Errors and notes; both empty for a clean unit.
    """
    report = UnitReport(unit=value)
    if value is None:
        return report
    text = str(value)
    if text == "" or text.strip() in _ASTROPY_EMPTY_UNIT_SENTINELS:
        report.errors.append(
            "an empty unit string is not valid in VOUnits 1.1: write '1' for "
            "dimensionless and no unit attribute when the unit is unknown"
        )
        return report
    if text.strip().lower() in _RESERVED_UNIT_WORDS:
        report.errors.append(
            f"{text!r} is a reserved word in VOUnits 1.1: write no unit attribute "
            "when the unit is unknown"
        )
        return report
    if re.search(r"\s", text):
        report.errors.append(
            "whitespace is not allowed in a VOUnits 1.1 unit string; the product sign is '.'"
        )
    # "**" is the VOUnits 1.1 power operator (s**-1); only a lone "*" is a product sign.
    if "*" in text.replace("**", ""):
        report.errors.append("'*' is not a product sign in VOUnits 1.1; use '.'")
    if report.errors:
        return report
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            u.Unit(text, format="vounit")
        except (ValueError, TypeError) as exc:
            report.errors.append(f"cannot be parsed as a VOUnits 1.1 unit: {exc}")
    for item in caught:
        if issubclass(item.category, u.UnitsWarning):
            report.notes.append(str(item.message).strip())
    return report
