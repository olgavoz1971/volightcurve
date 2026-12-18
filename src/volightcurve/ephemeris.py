"""Adds an ephemeris (period and epoch) to a VOTable written by someone else.

The file of an archive must stay as the archive issued it. So the PARAMs are inserted
as text into the first TABLE, and every other byte is kept. They have the same names,
UCDs and descriptions as the ones ``write_vo_lightcurve`` writes.
"""

from __future__ import annotations

import io
import re
from decimal import Decimal
from xml.sax.saxutils import escape, quoteattr

from astropy.io.votable import parse

from volightcurve.votable_writer import ephemeris_description

_TABLE_START = re.compile(rb"<TABLE[\s>]")
_FIRST_CHILD = re.compile(rb"<(?:FIELD|PARAM|GROUP)[\s>/]")
_ORIGINS = {"MJD-origin": "2400000.5", "JD-origin": "0"}


def _time_reference(table, vot) -> tuple[str | None, Decimal | None]:
    """The TIMESYS ID and origin of the first time column, or ``(None, None)``.

    Args:
        table: First ``astropy.io.votable.tree.TableElement``.
        vot: The parsed file.

    Returns:
        tuple: ``TIMESYS/@ID`` and ``timeorigin`` as a Decimal; ``None`` when unknown.

    Raises:
        ValueError: When the time column is not in days.
    """
    for field in table.fields:
        if not (field.ucd or "").split(";")[0] == "time.epoch":
            continue
        if field.unit is not None and str(field.unit) != "d":
            raise ValueError(f"The time column {field.name!r} is in {field.unit}, not in days.")
        timesys = vot.get_timesys_by_id(field.ref) if field.ref else None
        if timesys is None or timesys.timeorigin is None:
            return None, None
        origin = timesys.timeorigin
        return timesys.ID, Decimal(_ORIGINS.get(str(origin), repr(float(origin))))
    return None, None


def _param(name: str, value: str, ucd: str, description: str, ref: str | None, indent: bytes) -> bytes:
    """One PARAM element as text."""
    ref_attribute = f" ref={quoteattr(ref)}" if ref else ""
    text = (
        f'<PARAM datatype="double" name={quoteattr(name)}{ref_attribute} ucd="{ucd}" unit="d" '
        f"value={quoteattr(value)}>\n"
        f"{indent.decode()} <DESCRIPTION>{escape(description)}</DESCRIPTION>\n"
        f"{indent.decode()}</PARAM>\n"
    )
    return text.encode("utf-8") + indent


def add_ephemeris_params(
    payload: bytes,
    *,
    period_days: float | None = None,
    epoch_jd: float | None = None,
    period_note: str | None = None,
    epoch_note: str | None = None,
    epoch_converted: bool = True,
) -> bytes:
    """Adds ``period`` and ``epoch`` PARAMs to the first TABLE of a VOTable.

    The epoch is given as a full Julian Date and written in the time system of the
    table: the ``timeorigin`` of the TIMESYS of the first ``time.epoch`` column is
    subtracted exactly, and the PARAM refers to that TIMESYS. Time scale and reference
    position are not converted: give ``epoch_converted=False`` when they may differ, and
    the PARAM has no ``ref`` and its description says so. Without such a TIMESYS the
    full Julian Date is written, and the description says so. A name the table already
    uses gets the suffix ``_added``.

    Args:
        payload (bytes): The VOTable.
        period_days (float, optional): Period in days.
        epoch_jd (float, optional): Epoch of the ephemeris, full Julian Date.
        period_note (str, optional): Where the period comes from.
        epoch_note (str, optional): Where the epoch comes from.
        epoch_converted (bool): The epoch is already in the time scale and reference
            position of the table.

    Returns:
        bytes: The same file with the PARAMs; unchanged when both values are ``None``.

    Raises:
        ValueError: When the file has no TABLE with FIELDs, or its time column is not in days.
    """
    if period_days is None and epoch_jd is None:
        return payload
    vot = parse(io.BytesIO(payload), verify="ignore")
    tables = list(vot.iter_tables())
    if not tables:
        raise ValueError("The VOTable has no TABLE.")
    table = tables[0]
    used = {param.name for param in table.params}
    start = _TABLE_START.search(payload)
    child = _FIRST_CHILD.search(payload, start.end()) if start else None
    if child is None:
        raise ValueError("The first TABLE has no FIELD, PARAM or GROUP to put the ephemeris before.")
    line_start = payload.rfind(b"\n", 0, child.start()) + 1
    indent = payload[line_start:child.start()]
    if indent.strip():
        indent = b""

    def free(name):
        return name if name not in used else f"{name}_added"

    added = b""
    if period_days is not None:
        added += _param(
            free("period"), repr(float(period_days)), "src.var;time.period",
            ephemeris_description("period", period_note), None, indent,
        )
    if epoch_jd is not None:
        timesys_id, origin = _time_reference(table, vot)
        epoch = Decimal(repr(float(epoch_jd)))
        if origin is None:
            value = epoch
            note = " ".join(filter(None, [
                "Full Julian Date: the time column of the table has no TIMESYS with a timeorigin.",
                epoch_note,
            ]))
        else:
            value, note = epoch - origin, epoch_note
        in_table_time = origin is not None and epoch_converted
        added += _param(
            free("epoch"), format(value, "f"), "time.epoch",
            ephemeris_description("epoch", note, table_time=in_table_time, origin=origin),
            timesys_id if in_table_time else None, indent,
        )
    result = payload[:child.start()] + added + payload[child.start():]
    parse(io.BytesIO(result), verify="ignore")  # the result must still be a VOTable
    return result
