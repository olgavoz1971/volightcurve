"""Table of SUGGESTED values for data that declare nothing (plain data, never applied here).

The library never writes these values on its own. A host UI or an agent shows them, with
the reason, and the user applies, edits or ignores them through an explicit action. They
replace the old ``photcal_defaults`` constants (module removed).

The values (agreed in Ticket 32): for observers' files with calibrated magnitudes,
Vega magnitudes and a relative flux without a physical unit (a magnitude-0 star has flux
1), and for hand-made legacy data a heliocentric UTC time with origin 0.

``suggested_error_pairs`` guesses from column names which error belongs to which column. It
is not a VO way (``docs/conventions.md``, section 4).
"""

from __future__ import annotations

import re

from volightcurve.column_links import AMBIGUOUS, columns_in_group, error_link
from volightcurve.columns import get_error_colnames, get_flux_colnames, get_mag_colnames

# Why each suggestion exists, for display next to the value.
SUGGESTION_REASONS: dict[str, str] = {
    "refposition": "Hand-made legacy data are usually heliocentric.",
    "timescale": "Hand-made legacy data are usually in UTC.",
    "timeorigin": "Legacy times are usually full Julian Dates, so the origin is 0.",
    "magnitude_system": "Observers' magnitudes are usually on the Vega scale.",
    "zp_mag": "Reference magnitude 0: a magnitude-0 star has relative flux 1.",
    "zp_mag_unit": "Magnitudes are in mag.",
    "zp_flux": (
        "Relative flux: a magnitude-0 star has flux 1, comparable only within this "
        "light curve; no physical calibration is claimed."
    ),
    "zp_flux_unit": "Relative flux has no physical unit (dimensionless, written as 1).",
}

_TIME_SYSTEM = {"refposition": "HELIOCENTER", "timescale": "UTC", "timeorigin": 0.0}
_CALIBRATION = {
    "magnitude_system": "Vega",
    "zp_mag": 0.0,
    "zp_mag_unit": "mag",
    "zp_flux": 1.0,
    "zp_flux_unit": None,
}


def suggested_time_system() -> dict:
    """Returns the suggested time system for legacy data (a new dict each call).

    Returns:
        dict: ``refposition``, ``timescale`` and ``timeorigin`` with their suggested values.
    """
    return dict(_TIME_SYSTEM)


def suggested_calibration() -> dict:
    """Returns the suggested calibration for observers' files (a new dict each call).

    ``zp_flux_unit`` is ``None``, which means dimensionless (relative flux).

    Returns:
        dict: ``magnitude_system``, ``zp_mag``, ``zp_mag_unit``, ``zp_flux`` and
            ``zp_flux_unit`` with their suggested values.
    """
    return dict(_CALIBRATION)


def suggestions_for_missing(volc) -> dict:
    """Lists the suggestions for exactly the fields a curve leaves absent. Changes nothing.

    Args:
        volc (VOLightCurve): The curve to look at.

    Returns:
        dict: ``time_system`` (suggested values for the absent ``TimeSys`` fields) and
            ``calibration`` (column name to the suggested values for the absent
            calibration fields of each flux and magnitude column). Empty parts are omitted.
    """
    result: dict = {}
    timesys = volc.timesys
    time_missing = {
        key: value
        for key, value in _TIME_SYSTEM.items()
        if getattr(timesys, key) is None
    }
    if time_missing:
        result["time_system"] = time_missing
    calibration: dict = {}
    for column in volc.get_flux_colnames() + volc.get_mag_colnames():
        if len(volc.calibrations.get(column) or []) > 1:
            continue  # it has calibrations; which one to use is the client's choice
        photdm = volc.calibration_of(column)
        photcal = photdm.photcal if photdm is not None else None
        current = {
            "magnitude_system": None if photcal is None else photcal.mag_sys,
            "zp_mag": None if photcal is None else photcal.zp_mag,
            "zp_flux": None if photcal is None else photcal.zp_flux,
        }
        absent = {key: _CALIBRATION[key] for key, value in current.items() if value is None}
        if "zp_mag" in absent:
            absent["zp_mag_unit"] = _CALIBRATION["zp_mag_unit"]
        if "zp_flux" in absent:
            absent["zp_flux_unit"] = _CALIBRATION["zp_flux_unit"]
        if absent:
            calibration[column] = absent
    if calibration:
        result["calibration"] = calibration
    return result


# Words that make a column name the name of an error.
_ERROR_WORDS = ("uncertainty", "uncert", "error", "sigma", "err", "unc")


def _names_without_error_word(name: str) -> set[str]:
    """Lists what is left of a column name without one error word.

    Upper and lower case and the separators do not count: ``af_flux_error``, ``AF_FLUX_ERR``
    and ``af_fluxerr`` all give ``af flux``. A leading ``e_`` is an error word too (VizieR).

    Args:
        name (str): Column name.

    Returns:
        set[str]: Possible names of the value column (words joined by a space); empty when
            the name has no error word.
    """
    words = _words(name)
    found = set()
    for index, word in enumerate(words):
        if word in _ERROR_WORDS or (index == 0 and word == "e"):
            found.add(" ".join(words[:index] + words[index + 1 :]))
            continue
        for part in _ERROR_WORDS:
            for rest in (word.removesuffix(part), word.removeprefix(part)):
                if rest != word:
                    found.add(" ".join(words[:index] + [rest] + words[index + 1 :]))
    return found - {""}


def _words(name: str) -> list[str]:
    """Splits a column name into lower-case words at every other character."""
    return [word for word in re.split(r"[^a-z0-9]+", name.lower()) if word]


def suggested_error_pairs(volc) -> dict[str, dict]:
    """Suggests from the column names which error belongs to which column. Changes nothing.

    Looks only at flux and magnitude columns whose ``error_link`` is ambiguous: the file does
    not say which error belongs to them. An error is suggested when its name is the name of
    the column plus an error word (``af_flux`` and ``af_flux_error``). When several errors fit
    a column, or an error fits several columns, nothing is suggested for them.

    Args:
        volc (VOLightCurve): The curve to look at.

    Returns:
        dict: Column name to ``{"error": error column name, "problem": why the file does not
            say it, "reason": why this error is suggested}``.
    """
    result: dict[str, dict] = {}
    for base_ucd, values in (
        ("phot.flux", get_flux_colnames(volc.table)),
        ("phot.mag", get_mag_colnames(volc.table)),
    ):
        links = {name: error_link(volc, name) for name in values}
        unclear = [name for name, link in links.items() if link.how == AMBIGUOUS]
        errors = get_error_colnames(volc.table, base_ucd=base_ucd)
        fits: dict[str, list[str]] = {}
        for value in unclear:
            group = columns_in_group(volc, value)
            # The errors the column can have: those of its group, else those in no group.
            candidates = [name for name in errors if name in group] or [
                name for name in errors if not volc.calibrations.get(name)
            ]
            stem = " ".join(_words(value))
            fits[value] = [name for name in candidates if stem in _names_without_error_word(name)]
        for value, names in fits.items():
            if len(names) != 1 or sum(names[0] in other for other in fits.values()) != 1:
                continue
            result[value] = {
                "error": names[0],
                "problem": links[value].reason,
                "reason": f"The name {names[0]!r} is {value!r} with a word for an error.",
            }
    return result
