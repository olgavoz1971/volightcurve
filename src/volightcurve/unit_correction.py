"""Recovery: quotes electron-like units in a VOTable before Astropy reads any unit.

**Why this runs before reading.** Astropy keeps the units it meets outside the VOUnits
table in one registry for the whole process. An unquoted ``electron`` (``electron.s-1``)
read once makes Astropy refuse the quoted ``'electron'`` (Gaia DR4 writes
``'electron'.s**-1``) for the rest of the process (docs/known_issues.md, issue 5).
Rewriting the text after Astropy has parsed it is too late, so the raw bytes are
corrected first.

**What is corrected.** In the ``unit`` attribute of every FIELD and PARAM, a unit that
Astropy knows by name but that the VOUnits table does not hold is quoted, as VOUnits 1.1
(IVOA Recommendation 2023-12-15, section 2.11) permits for such units: ``electron.s-1``,
``electron/s`` and ``electron s-1`` become ``'electron'.s**-1``. In Astropy 6.1.7 and
8.0.3 these units are ``electron``, ``DN``, ``mgy`` (maggy, also with a prefix:
``nmgy`` becomes ``n'mgy'``), ``dex``, ``deg_C``; ``%`` is not a word and is left as is.
The rule is the writer's (``vo_unit_codec.quoted_vounit_text_from_text``), so a column
and its zero point given with the same unit are corrected to the same text. Units in the
VOUnits table, text Astropy does not read (``e-/s``), unknown words (``foo``), a unit
with a scale factor or a non-integer power are left as they are. The text is read with
the generic Astropy syntax, which does not touch the VOUnit registry.

**What is not corrected.** A VOTable whose ``version`` is earlier than 1.4: its units
are in the CDS syntax, which has no quoted units, and Astropy does not register unknown
CDS units (checked in Astropy 6.1.7 and 8.0.3). A file without a ``version`` attribute
is read by Astropy as 1.4 and is corrected. Only the ``unit`` attributes change; every
other byte stays as it was. Text inside XML comments is not touched.

This is a deliberate exception to "ingest as declared": it changes the spelling, not
the unit, and every change is recorded (``VOLightCurve.unit_corrections``) and reported
by ``VOLightCurve.calibration_problems()``. ``read_lightcurve(..., correct_units=False)``
reads the file without it.
"""

from __future__ import annotations

import re
from xml.sax.saxutils import unescape

from volightcurve.vo_unit_codec import quoted_vounit_text_from_text

_XML_ENTITIES = {"&apos;": "'", "&quot;": '"'}

_TAG_RE = re.compile(
    rb"<(/?)(?:[A-Za-z_][\w.-]*:)?(VOTABLE|GROUP|FIELD|PARAM)\b"
    rb"((?:[^>\"']|\"[^\"]*\"|'[^']*')*)>"
)
_COMMENT_RE = re.compile(rb"<!--.*?-->", re.DOTALL)
_ATTR_RE_TEMPLATE = rb"(?<![\w.:-])%s\s*=\s*(\"([^\"]*)\"|'([^']*)')"
_UNIT_ATTR_RE = re.compile(_ATTR_RE_TEMPLATE % rb"unit")


def _attribute(attributes: bytes, name: bytes) -> str | None:
    """Returns the unescaped value of one attribute of a start tag, or ``None``."""
    match = re.search(_ATTR_RE_TEMPLATE % re.escape(name), attributes)
    if match is None:
        return None
    raw = match.group(2) if match.group(2) is not None else match.group(3)
    return unescape(raw.decode("utf-8", errors="replace"), _XML_ENTITIES)


def _reads_units_as_vounit(version: str | None) -> bool:
    """Returns whether Astropy reads the units of a VOTable with this version as VOUnit.

    VOTable 1.4 and later use VOUnit, earlier versions CDS. A missing or unreadable
    version is read as VOUnit (Astropy takes a file without a version for 1.4).
    """
    if version is None:
        return True
    try:
        major_minor = tuple(int(part) for part in version.strip().split(".")[:2])
    except ValueError:
        return True
    return major_minor >= (1, 4)


def _escaped(text: str) -> bytes:
    """Escapes a unit text for an XML attribute (quotes as ``&apos;``, as Astropy writes)."""
    return (
        text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
        .replace('"', "&quot;").replace("'", "&apos;")
    ).encode("utf-8")


def correct_votable_units(payload: bytes) -> tuple[bytes, list[dict]]:
    """Quotes electron-like units in the FIELD and PARAM ``unit`` attributes of a VOTable.

    Args:
        payload (bytes): Raw VOTable content, before any parse.

    Returns:
        tuple: ``(corrected_payload, changes)``. Each change is a dict with
            ``element`` (``"FIELD"`` or ``"PARAM"``), ``name``, ``ID``, ``group`` (the
            ``ID`` of the innermost enclosing GROUP, ``None`` outside a GROUP), ``old``
            and ``new`` (unit texts). No change gives the payload unchanged and ``[]``.
    """
    comments = [match.span() for match in _COMMENT_RE.finditer(payload)]

    def in_comment(position: int) -> bool:
        return any(start <= position < end for start, end in comments)

    groups: list[str | None] = []
    changes: list[dict] = []
    edits: list[tuple[int, int, bytes]] = []
    for match in _TAG_RE.finditer(payload):
        if in_comment(match.start()):
            continue
        closing, element, attributes = match.group(1), match.group(2).decode(), match.group(3)
        self_closing = attributes.rstrip().endswith(b"/")
        if element == "VOTABLE":
            if not closing and not _reads_units_as_vounit(_attribute(attributes, b"version")):
                return payload, []
            continue
        if element == "GROUP":
            if closing:
                if groups:
                    groups.pop()
            elif not self_closing:
                groups.append(_attribute(attributes, b"ID"))
            continue
        if closing:
            continue
        unit_match = _UNIT_ATTR_RE.search(attributes)
        if unit_match is None:
            continue
        value_group = 2 if unit_match.group(2) is not None else 3
        raw = unit_match.group(value_group)
        old = unescape(raw.decode("utf-8", errors="replace"), _XML_ENTITIES)
        new = quoted_vounit_text_from_text(old)
        if new is None or new == old:
            continue
        start = match.start(3) + unit_match.start(value_group)
        end = match.start(3) + unit_match.end(value_group)
        edits.append((start, end, _escaped(new)))
        changes.append({
            "element": element,
            "name": _attribute(attributes, b"name"),
            "ID": _attribute(attributes, b"ID"),
            "group": groups[-1] if groups else None,
            "old": old,
            "new": new,
        })
    if not edits:
        return payload, []
    parts = []
    position = 0
    for start, end, replacement in edits:
        parts.append(payload[position:start])
        parts.append(replacement)
        position = end
    parts.append(payload[position:])
    return b"".join(parts), changes


def unit_correction_sentence(change: dict) -> str:
    """Describes one correction in a sentence for ``calibration_problems``.

    Args:
        change (dict): One entry of ``correct_votable_units``.

    Returns:
        str: The sentence.
    """
    label = change.get("name") or change.get("ID") or "(no name)"
    where = f" in GROUP {change['group']!r}" if change.get("element") == "PARAM" and change.get("group") else ""
    return (
        f"The unit {change['old']!r} of {change['element']} {label!r}{where} was read as "
        f"{change['new']!r}: a unit outside the VOUnits table may be written in quotes "
        "(VOUnits 1.1, section 2.11). The file should carry the quoted form; read "
        "unquoted, it makes Astropy refuse the quoted unit for the rest of the process."
    )
