"""Measurements a test declares, as a plugin does (ticket "Proposed annotation", step 2d).

For tests whose subject is not the annotation (units, time systems, IDs, ...): the writer
needs every flux and magnitude column to be the value of a measurement, and builds none by
itself. The test states them here from the column UCDs. Not a rule of the package.
"""

from __future__ import annotations

from volightcurve import Measurement
from volightcurve.measurement import FLUX, MAG, OF_VALUE_ROLES, TIME, role_of_ucd


def _ucd(table, name: str) -> str:
    return str((getattr(table[name].info, "meta", None) or {}).get("ucd") or "")


def declared_measurements(table) -> list[Measurement]:
    """One measurement per flux or magnitude column, with its errors and the time.

    An error, systematic error or ratio goes with the value whose UCD begins with the
    second word of its own UCD (proposal 3.2). The table must have exactly one time column.

    Raises:
        ValueError: When the table has not exactly one time column, or a measurement
            breaks the rules (two values of one kind share their errors).
    """
    roles = {name: role_of_ucd(_ucd(table, name)) for name in table.colnames}
    times = [name for name, role in roles.items() if role == TIME]
    if len(times) != 1:
        raise ValueError(f"declared_measurements needs exactly one time column, got {times}.")
    measurements = []
    for value, role in roles.items():
        if role not in (FLUX, MAG):
            continue
        first = _ucd(table, value).split(";")[0]
        members = {value: _ucd(table, value)}
        for name, other in roles.items():
            words = _ucd(table, name).split(";")
            if other in OF_VALUE_ROLES and len(words) > 1 and (first == words[1] or first.startswith(words[1] + ".")):
                members[name] = _ucd(table, name)
        members[times[0]] = _ucd(table, times[0])
        measurement = Measurement(members)
        if measurement.problems():
            raise ValueError(f"declared_measurements: {measurement.problems()}")
        measurements.append(measurement)
    return measurements


TEST_BAND = "test band"  # a filter name a test gives; not a real passband


def declared(table, calibrations: dict | None = None) -> dict:
    """The writer arguments ``measurements`` and ``calibrations`` for a test table.

    The measurements come from ``declared_measurements``. Each value whose calibrations
    name no passband gets the filter name ``TEST_BAND``: on its calibrations, or on a new
    one when it has none (the writer needs a passband: ticket, decision D).
    """
    from volightcurve import PhotDM

    measurements = declared_measurements(table)
    calibrations = dict(calibrations or {})
    for measurement in measurements:
        for value in measurement.values():
            photdms = calibrations.get(value) or []
            if not photdms:
                calibrations[value] = [PhotDM(photometry_filter=None)]
                calibrations[value][0].filter_name = TEST_BAND
                continue
            for photdm in photdms:
                if not (photdm.filter_id or photdm.filter_name):
                    photdm.filter_name = TEST_BAND
    return {"measurements": measurements, "calibrations": calibrations}
