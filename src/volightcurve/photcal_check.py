"""Readiness of a photometric calibration for magnitude↔flux conversion.

Inspect reports problems and does not insert default zero points. Conversion
methods raise :class:`PhotCalError` with the same sentences.
"""

from __future__ import annotations

import astropy.units as u

from volightcurve.vo_unit_codec import parse_unit_text


class PhotCalError(ValueError):
    """Calibration cannot support a magnitude↔flux conversion.

    Args:
        problems (list[str]): Specific reasons. Joined into the exception text.
    """

    def __init__(self, problems: list[str]):
        self.problems = [str(item) for item in problems if str(item).strip()]
        if not self.problems:
            self.problems = ["Photometric calibration cannot convert magnitude and flux."]
        super().__init__("\n".join(self.problems))


def _as_unit(value) -> u.Unit | None:
    """Parses a unit text or Quantity unit (generic syntax; VOUnit for quoted symbols).

    Args:
        value: Unit string, ``astropy.units.Unit``, or ``None``.

    Returns:
        astropy.units.Unit or None: ``None`` when the text is not a unit.
    """
    if value is None:
        return u.dimensionless_unscaled
    if isinstance(value, u.UnitBase):
        return value
    text = str(value).strip()
    if text in ("", "---"):
        return u.dimensionless_unscaled
    try:
        return parse_unit_text(text)
    except (ValueError, TypeError, u.UnitsError, u.UnitTypeError):
        return None


def inspect_conversion_photcal(
    *,
    zp_flux,
    zp_mag,
    zp_flux_unit=None,
    zp_mag_unit=None,
    flux_unit=None,
    mag_unit=None,
    zp_flux_unit_unparsed: bool = False,
    zp_mag_unit_unparsed: bool = False,
    flux_column_has_no_unit: bool = False,
    mag_column_has_no_unit: bool = False,
) -> list[str]:
    """Lists why this calibration cannot convert magnitude and flux.

    A missing flux-column unit is not treated as dimensionless. Magnitude-only
    curves often have no flux unit yet, and that must not be reported as a
    mismatch against a real zero-point unit such as Jy.

    Args:
        zp_flux: Zero-point flux number, or ``None`` when absent.
        zp_mag: Zero-point magnitude number, or ``None`` when absent.
        zp_flux_unit: Zero-point flux unit text. Empty means dimensionless.
        zp_mag_unit: Zero-point magnitude unit text. Empty means ``mag``.
        flux_unit: Flux column unit when the column exists. ``None`` skips
            the column comparison.
        mag_unit: Magnitude column unit when a magnitude Quantity is being
            converted. ``None`` skips that comparison.
        zp_flux_unit_unparsed (bool): The flux unit text was kept but is not
            a unit.
        zp_mag_unit_unparsed (bool): The magnitude unit text was kept but is
            not a unit.
        flux_column_has_no_unit (bool): The flux column being converted carries no unit.
            Unlike ``flux_unit=None`` (skip the comparison), this reports the missing
            unit, because the conversion cannot proceed without one. No unit is assumed.
        mag_column_has_no_unit (bool): The same for the magnitude column being converted.

    Returns:
        list[str]: Empty when conversion may proceed.
    """
    problems: list[str] = []
    if zp_flux is None:
        problems.append(
            "Zero-point flux (zp_flux) is missing, so magnitude and flux "
            "cannot be converted."
        )
    if zp_mag is None:
        problems.append(
            "Zero-point magnitude (zp_mag) is missing, so magnitude and flux "
            "cannot be converted."
        )

    flux_zp_unit = None
    if zp_flux_unit_unparsed or (
        zp_flux_unit not in (None, "") and _as_unit(zp_flux_unit) is None
    ):
        problems.append(
            f"Zero-point flux unit ({zp_flux_unit}) is not a valid unit."
        )
    else:
        flux_zp_unit = _as_unit(zp_flux_unit)

    mag_zp_unit = None
    if zp_mag_unit_unparsed or (
        zp_mag_unit not in (None, "") and _as_unit(zp_mag_unit) is None
    ):
        problems.append(
            f"Zero-point magnitude unit ({zp_mag_unit}) is not a valid unit."
        )
    else:
        mag_zp_unit = u.mag if zp_mag_unit in (None, "") else _as_unit(zp_mag_unit)

    if flux_column_has_no_unit:
        problems.append(
            "The flux column has no unit while the zero-point flux unit is "
            f"{zp_flux_unit or 'dimensionless'}. Nothing is assumed: declare the unit "
            "of the column (for example dimensionless) before converting."
        )
    if mag_column_has_no_unit:
        problems.append(
            "The magnitude column has no unit while the zero-point magnitude unit is "
            f"{zp_mag_unit or 'mag'}. Nothing is assumed: declare the unit of the "
            "column before converting."
        )

    # Without a zero-point flux and its unit there is nothing to compare with.
    no_zero_point_flux = zp_flux is None and zp_flux_unit in (None, "")
    if flux_unit is not None and flux_zp_unit is not None and not no_zero_point_flux:
        column = _as_unit(flux_unit)
        if column is None:
            problems.append(
                f"Flux column unit ({flux_unit}) is not a valid unit, so it "
                "cannot be compared with the zero-point flux unit."
            )
        elif not column.is_equivalent(flux_zp_unit):
            problems.append(
                f"Flux column unit ({flux_unit}) is not equivalent to the "
                f"zero-point flux unit ({zp_flux_unit or 'dimensionless'})."
            )

    if mag_unit is not None and mag_zp_unit is not None:
        column = _as_unit(mag_unit)
        if column is None:
            problems.append(
                f"Magnitude unit ({mag_unit}) is not a valid unit, so it "
                "cannot be compared with the zero-point magnitude unit."
            )
        elif not column.is_equivalent(mag_zp_unit):
            problems.append(
                f"Magnitude unit ({mag_unit}) is not equivalent to the "
                f"zero-point magnitude unit ({zp_mag_unit or 'mag'})."
            )
    return problems


def inspect_linear_flux_photcal(
    *,
    zp_flux,
    zp_flux_unit=None,
    zp_flux_unit_unparsed: bool = False,
    reference,
    reference_unit=None,
    reference_unit_unparsed: bool = False,
    reference_unit_missing: bool = False,
    measurement_unit=None,
    flux_unit=None,
    measurement_column_has_no_unit: bool = False,
    flux_column_has_no_unit: bool = False,
) -> list[str]:
    """Lists why a linear zero point cannot convert (PhotDM 1.1, section 3.7).

    ``f = f0 * m / mR``: the measurement ``m`` (the calibrated column) must be in a unit
    of the measurement of reference mR (``referenceMagnitude``), and a flux ``f`` in a
    unit of the zero-point flux f0. mR may be absent: PhotDM's default is 1 in the unit of
    the measurement; a flux alone then cannot be converted back.

    Args:
        zp_flux: Zero-point flux number f0, or ``None``.
        zp_flux_unit: Its unit text.
        zp_flux_unit_unparsed (bool): The flux unit text is not a unit.
        reference: The measurement of reference mR, or ``None``.
        reference_unit: Its unit text.
        reference_unit_unparsed (bool): The reference unit text is not a unit.
        reference_unit_missing (bool): mR is declared without a unit.
        measurement_unit: Unit of the measurement being converted; ``None`` skips.
        flux_unit: Unit of a flux being converted back; ``None`` skips.
        measurement_column_has_no_unit (bool): The measurement column has no unit.
        flux_column_has_no_unit (bool): The flux being converted back has no unit.

    Returns:
        list[str]: Empty when the conversion may proceed.
    """
    problems: list[str] = []
    if zp_flux is None:
        problems.append("Zero-point flux (zp_flux) is missing, so the linear calibration converts nothing.")
    f0_unit = None
    if zp_flux_unit_unparsed or (zp_flux_unit not in (None, "") and _as_unit(zp_flux_unit) is None):
        problems.append(f"Zero-point flux unit ({zp_flux_unit}) is not a valid unit.")
    else:
        f0_unit = _as_unit(zp_flux_unit)
    reference_q_unit = None
    if reference_unit_missing:
        problems.append(
            "The measurement of reference (referenceMagnitude) of the linear calibration has "
            "no unit; it must have the unit of the calibrated column (PhotDM 1.1, 3.7)."
        )
    elif reference_unit_unparsed or (reference_unit not in (None, "") and _as_unit(reference_unit) is None):
        problems.append(f"Unit of the measurement of reference ({reference_unit}) is not a valid unit.")
    elif reference is not None:
        reference_q_unit = _as_unit(reference_unit)
    if measurement_column_has_no_unit:
        problems.append(
            "The calibrated column has no unit. Nothing is assumed: declare its unit before converting."
        )
    if flux_column_has_no_unit:
        problems.append("The flux has no unit. Nothing is assumed: declare its unit before converting.")
    if measurement_unit is not None and reference_q_unit is not None:
        column = _as_unit(measurement_unit)
        if column is None:
            problems.append(f"Column unit ({measurement_unit}) is not a valid unit.")
        elif not column.is_equivalent(reference_q_unit):
            problems.append(
                f"Column unit ({measurement_unit}) is not equivalent to the unit of the "
                f"measurement of reference ({reference_unit})."
            )
    if flux_unit is not None:
        if reference is None:
            problems.append(
                "The linear calibration has no measurement of reference (referenceMagnitude), "
                "so a flux cannot be converted back: the unit of the result is unknown."
            )
        column = _as_unit(flux_unit)
        if column is None:
            problems.append(f"Flux unit ({flux_unit}) is not a valid unit.")
        elif f0_unit is not None and zp_flux is not None and not column.is_equivalent(f0_unit):
            problems.append(
                f"Flux unit ({flux_unit}) is not equivalent to the zero-point flux unit "
                f"({zp_flux_unit or 'dimensionless'})."
            )
    return problems
