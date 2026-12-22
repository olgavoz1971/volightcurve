"""Client questions about calibrated values: which calibrations, which flags, which ways to Jy.

Ticket "Proposed annotation", step 4b. A column may have several calibrations
(proposal 3.3) and every way to a flux in Jy is listed: the client chooses, nothing is
chosen for it. Every conversion returns the value and its error, when the measurement has
an error member (decision of 2026-12-22).

Ways to a flux in Jy for a column (in this order):

1. ``as_is``: the column is already a flux density (a unit equivalent to Jy);
2. ``linear``: a ``LinearFlux`` calibration of the column with its zero-point flux in a
   unit of Jy (PhotDM 1.1, 3.7: the column is the measurement m);
3. ``magnitude``: the column is a magnitude, and one of its ``Pogson`` or ``Asinh``
   calibrations has its zero-point flux in a unit of Jy;
4. ``through_magnitude``: the column is a flux; a ``Pogson`` or ``Asinh`` calibration of
   it gives a magnitude, and a calibration in Jy of a magnitude member of the same
   measurement converts that magnitude (the proposal, 3.3, "Two calibrations for one
   flux").

A way is listed only when ``conversion_problems`` finds nothing against it.
"""

from __future__ import annotations

from dataclasses import dataclass

import astropy.units as u

from volightcurve.measurement import ERROR, FLAG, FLUX, MAG, role_of_ucd
from volightcurve.photcal_check import PhotCalError

AS_IS = "as_is"
LINEAR = "linear"
MAGNITUDE = "magnitude"
THROUGH_MAGNITUDE = "through_magnitude"


@dataclass(frozen=True, eq=False)
class WayToJy:
    """One way from a column to a flux in Jy.

    Attributes:
        column (str): The column converted.
        kind (str): ``as_is``, ``linear``, ``magnitude`` or ``through_magnitude``.
        calibrations (tuple): The ``PhotDM`` objects used, in the order they are applied.
        via (str or None): The magnitude column whose calibration ends a
            ``through_magnitude`` way.
        label (str): Text that names the way (the identifiers of the calibrations).
    """

    column: str
    kind: str
    calibrations: tuple = ()
    via: str | None = None
    label: str = ""


@dataclass(frozen=True)
class Calibrated:
    """A calibrated column: values, their errors and the way they were obtained.

    Attributes:
        value (astropy.units.Quantity): The calibrated values.
        error (astropy.units.Quantity or None): Their errors; ``None`` when the
            measurement has no error member for the column.
        way (WayToJy): The way used.
    """

    value: u.Quantity
    error: u.Quantity | None
    way: WayToJy


def _ucd(volc, column: str) -> str:
    return str((getattr(volc.table[column].info, "meta", None) or {}).get("ucd") or "")


def _role(volc, column: str) -> str | None:
    """The role of a value column: from its measurement, else from its FIELD UCD."""
    for measurement in volc.measurements:
        if column in measurement.members:
            return measurement.role(column)
    return role_of_ucd(_ucd(volc, column))


def _name(photdm, column: str, index: int) -> str:
    photcal = photdm.photcal
    identifier = getattr(photcal, "identifier", None) if photcal is not None else None
    return identifier or getattr(photdm, "source_group_id", None) or f"calibration {index + 1} of {column}"


def _type(photdm) -> str | None:
    return None if photdm.photcal is None else photdm.photcal.zero_point.type_word


def _f0_in_jy(photdm) -> bool:
    zp_flux = None if photdm.photcal is None else photdm.photcal.zero_point.zp_flux
    unit = getattr(zp_flux, "unit", None)
    return unit is not None and unit.is_equivalent(u.Jy)


def calibrations_of(volc, column: str) -> list[dict]:
    """Lists all calibrations of a column, in file order.

    Args:
        volc (VOLightCurve): The light curve.
        column (str): A column of the table.

    Returns:
        list[dict]: One dict per calibration with ``zero_point_type``, ``identifier``
            (``photCalIdentifier``), ``group_id`` (the GROUP ``ID`` the reader saw, else
            ``None``), ``description`` and ``photdm``.

    Raises:
        KeyError: When ``column`` is not a column of the table.
    """
    if column not in volc.table.colnames:
        raise KeyError(f"No column {column!r} in the table.")
    records = []
    for photdm in volc.calibrations.get(column) or []:
        photcal = photdm.photcal
        records.append(
            {
                "zero_point_type": _type(photdm),
                "identifier": getattr(photcal, "identifier", None) if photcal is not None else None,
                "group_id": getattr(photdm, "source_group_id", None),
                "description": getattr(photcal, "description", None) if photcal is not None else None,
                "photdm": photdm,
            }
        )
    return records


def flags_of(volc, column: str) -> list[str]:
    """Lists the flag members of the measurements of a column; what a flag means is the client's.

    Args:
        volc (VOLightCurve): The light curve.
        column (str): A column of the table.

    Returns:
        list[str]: Flag columns (role ``meta.code.qual``), in measurement order, once each.
    """
    if column not in volc.table.colnames:
        raise KeyError(f"No column {column!r} in the table.")
    flags: list[str] = []
    for measurement in volc.measurements:
        if column in measurement.members:
            flags += [name for name in measurement.columns(FLAG) if name not in flags]
    return flags


def _error_of(volc, column: str) -> str | None:
    """The error member of a column in its measurement, if any."""
    for measurement in volc.measurements:
        if column not in measurement.members:
            continue
        for name in measurement.columns(ERROR):
            if measurement.owner_of(name) == column:
                return name
    return None


def ways_to_jy(volc, column: str) -> list[WayToJy]:
    """Lists every way from a column to a flux in Jy (module docstring).

    Args:
        volc (VOLightCurve): The light curve.
        column (str): A flux or magnitude column.

    Returns:
        list[WayToJy]: All ways; empty when there is none.
    """
    if column not in volc.table.colnames:
        raise KeyError(f"No column {column!r} in the table.")
    unit = volc.table[column].unit
    role = _role(volc, column)
    ways: list[WayToJy] = []
    if role == FLUX and unit is not None and unit.is_equivalent(u.Jy):
        ways.append(WayToJy(column, AS_IS, label=f"{column} is already a flux density ({unit})"))
    for index, photdm in enumerate(volc.calibrations.get(column) or []):
        name, kind = _name(photdm, column, index), _type(photdm)
        if photdm.photcal is None:
            continue
        if kind == "LinearFlux":
            if _f0_in_jy(photdm) and not photdm.photcal.conversion_problems(mag_unit=unit, mag_column_has_no_unit=unit is None):
                ways.append(WayToJy(column, LINEAR, (photdm,), label=f"LinearFlux {name}"))
        elif kind in ("Pogson", "Asinh") and role == MAG and _f0_in_jy(photdm):
            if not photdm.photcal.conversion_problems(mag_unit=unit, mag_column_has_no_unit=unit is None):
                ways.append(WayToJy(column, MAGNITUDE, (photdm,), label=f"{kind} {name}"))
        elif kind in ("Pogson", "Asinh") and role == FLUX:
            if photdm.photcal.conversion_problems(flux_unit=unit, flux_column_has_no_unit=unit is None):
                continue
            magnitude_unit = photdm.photcal.zero_point.zp_mag.unit
            for magnitude in _magnitudes_with(volc, column):
                for second_index, second in enumerate(volc.calibrations.get(magnitude) or []):
                    second_kind = _type(second)
                    if second_kind not in ("Pogson", "Asinh") or not _f0_in_jy(second):
                        continue
                    if second.photcal.conversion_problems(mag_unit=magnitude_unit):
                        continue
                    ways.append(
                        WayToJy(
                            column,
                            THROUGH_MAGNITUDE,
                            (photdm, second),
                            via=magnitude,
                            label=(
                                f"{kind} {name} to a magnitude, then {second_kind} "
                                f"{_name(second, magnitude, second_index)} of {magnitude}"
                            ),
                        )
                    )
    return ways


def _magnitudes_with(volc, column: str) -> list[str]:
    """Magnitude members of the measurements of a flux column."""
    names: list[str] = []
    for measurement in volc.measurements:
        if column in measurement.values():
            names += [name for name in measurement.columns(MAG) if name not in names]
    return names


def to_jy(volc, column: str, way: WayToJy | str | None = None) -> Calibrated:
    """Converts a column to a flux in Jy, with its error.

    Args:
        volc (VOLightCurve): The light curve.
        column (str): A flux or magnitude column.
        way (WayToJy or str, optional): A way from ``ways_to_jy``, or its label. Without
            it, the only way is used.

    Returns:
        Calibrated: Values and errors in Jy, and the way used.

    Raises:
        PhotCalError: When there is no way, or several and none was chosen (they are
            listed), or the way given is not one of this column.
    """
    ways = ways_to_jy(volc, column)
    if way is None:
        if not ways:
            raise PhotCalError(
                [f"There is no way from column {column!r} to a flux in Jy; "
                 f"VOLightCurve.calibrations_of({column!r}) and conversion_problems tell why."]
            )
        if len(ways) > 1:
            raise PhotCalError(
                [f"Column {column!r} has {len(ways)} ways to a flux in Jy; choose one:"]
                + [f"- {item.label}" for item in ways]
            )
        chosen = ways[0]
    else:
        label = way if isinstance(way, str) else way.label
        matching = [item for item in ways if item.label == label]
        if not matching:
            raise PhotCalError([f"{label!r} is not a way from column {column!r} to a flux in Jy."])
        chosen = matching[0]
    values = volc.table[column].quantity
    error_column = _error_of(volc, column)
    errors = None if error_column is None else volc.table[error_column].quantity
    if chosen.kind == AS_IS:
        value, error = values, errors
    elif chosen.kind in (LINEAR, MAGNITUDE):
        photcal = chosen.calibrations[0].photcal
        value = photcal.mag_to_flux(values)
        error = None if errors is None else photcal.mag_err_to_flux_err(values, errors)
    else:
        first, second = (photdm.photcal for photdm in chosen.calibrations)
        magnitudes = first.flux_to_mag(values)
        value = second.mag_to_flux(magnitudes)
        error = None
        if errors is not None:
            error = second.mag_err_to_flux_err(magnitudes, first.flux_err_to_mag_err(values, errors))
    return Calibrated(value.to(u.Jy), None if error is None else error.to(u.Jy), chosen)
