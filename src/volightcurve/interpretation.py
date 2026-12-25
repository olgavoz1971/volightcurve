"""Interpretation (part B): bringing data that are not VO-compliant into the core model.

Everything here uses column names, ``#`` comments, ``KEY=value`` conventions or positions,
that is, evidence the file carries only in a loose form. Nothing is invented: a value that
no evidence supports stays absent (``None``). The strict core in ``lightcurve.py`` does not
import this module at import time; it calls it lazily from the tolerant reading path.

The old private names stay importable from ``volightcurve.lightcurve`` for one release.
"""

from __future__ import annotations

import logging
import re

from typing import TYPE_CHECKING

import astropy.units as u

from volightcurve.columns import (
    DEFAULT_LABEL_UCD,
    _column_ucd,
    _holds_one_value_per_row,
    _is_per_row_stamp,
    get_label_colnames,
)
from volightcurve.model import PhotCal, PhotDM, PhotometryFilter

if TYPE_CHECKING:
    from astropy.table import Table

    from volightcurve.lightcurve import VOLightCurve

logger = logging.getLogger(__name__)

# Part B: everything here guesses from names, comments or conventions. Underscore names
# are internal.
__all__ = [
    "apply_non_votable_heuristics",
    "is_magnitude_phot_column",
    "add_interpretation_note",
    "interpretation_sentences",
]


_INTERPRETATION_SENTENCE = re.compile(
    r"Interpreted from the file, not declared in it \([^)]*\): .*?\.(?= Interpreted from the file|\s*$)",
    re.DOTALL,
)


def interpretation_sentences(description: str | None) -> list[str]:
    """Extracts the interpretation sentences from a table description.

    Args:
        description (str, optional): Table description, possibly with source text before
            the sentences.

    Returns:
        list[str]: The sentences written by ``add_interpretation_note``, in order.
    """
    return _INTERPRETATION_SENTENCE.findall(str(description or ""))


def add_interpretation_note(table, how: str, items: list[str]) -> None:
    """Records what interpretation did as one plain sentence in the table description.

    The sentence is appended to ``table.meta["description"]`` (the VOTable table
    DESCRIPTION; the text formats re-emit it as a comment line). It carries no
    ``KEY = value`` pattern, so a later read does not take it for a calibration keyword.
    A sentence already present is not added twice.

    Args:
        table (astropy.table.Table): Table whose description receives the sentence.
        how (str): Where the evidence came from, for example ``"from column names"``.
        items (list[str]): What was set, one short phrase each; nothing is written when empty.
    """
    if not items:
        return
    sentence = f"Interpreted from the file, not declared in it ({how}): {'; '.join(items)}."
    if table.meta is None:
        table.meta = {}
    current = str(table.meta.get("description") or "").strip()
    if sentence in current:
        return
    table.meta["description"] = f"{current} {sentence}".strip()


def is_magnitude_phot_column(table: "Table", colname: str = "phot") -> bool:
    """Detects whether a ``phot`` column holds magnitudes rather than flux.

    Uses column unit and UCD metadata following VO photometry conventions.
    When unit and UCD are both absent (ambiguous non-VO ``phot``), defaults to
    **magnitude** (a guess, recorded by the caller in the table description).

    Args:
        table (astropy.table.Table): Source table.
        colname (str): Photometry column name.

    Returns:
        bool: True when the column represents magnitudes.
    """
    if colname not in table.colnames:
        return False
    col = table[colname]
    if col.unit is not None:
        try:
            if col.unit.is_equivalent(u.mag):
                col.unit.to(u.mag)
                return True
        except (u.UnitsError, u.UnitTypeError, TypeError, ValueError):
            pass
    ucd = (col.info.meta or {}).get("ucd", "")
    if "phot.mag" in ucd:
        return True
    if "phot.flux" in ucd:
        return False
    # Non-magnitude unit present (e.g. Jy) ⇒ flux.
    if col.unit is not None:
        return False
    # Ambiguous bare ``phot`` (no unit, no UCD) ⇒ magnitude.
    return True


def _promote_to_vo_standards(table):
    """Heuristically assigns Unified Content Descriptors (UCDs) and physical units to table columns.

    This function scans column names for common patterns (e.g., 'mag', 'flux', 'time')
    and assigns UCDs, and units for ``mag`` and time columns, without renaming
    columns. A flux column without a unit is never given one. Every assignment is
    logged as a warning and recorded as a sentence in the table description
    (``add_interpretation_note``).

    Args:
        table (astropy.table.Table): The table to process.

    Returns:
        astropy.table.Table: The table with updated column units and UCD metadata.
    """
    promoted: list[str] = []
    for colname in table.colnames:
        col = table[colname]
        name_low = colname.lower()
        if not col.unit:
            if 'mag' in name_low:
                col.unit = u.mag
                promoted.append(f"column {colname} was given the unit mag")
            elif 'flux' in name_low:
                # A flux column without a unit stays without a unit: the
                # physical unit is never guessed (it may be normalised flux).
                pass
            elif any(k in name_low for k in ['time', 'jd', 'mjd']):
                col.unit = u.d
                promoted.append(f"column {colname} was given the unit d")

        if not col.info.meta or not col.info.meta.get('ucd'):
            if col.info.meta is None:
                col.info.meta = {}
            if name_low == 'phot':
                is_mag_phot = is_magnitude_phot_column(table, colname)
                ucd = 'phot.mag' if is_mag_phot else 'phot.flux;em.opt'
                if is_mag_phot and not col.unit:
                    col.unit = u.mag
            elif 'mag' in name_low:
                ucd = 'phot.mag'
            elif 'flux' in name_low:
                ucd = 'phot.flux'
            elif any(k in name_low for k in ['time', 'jd', 'mjd']):
                ucd = 'time.epoch'
            else:
                continue

            if any(k in name_low for k in ['err', 'uncert', 'sigma']) and name_low != 'phot':
                ucd = f"stat.error;{ucd}"
            col.info.meta['ucd'] = ucd
            promoted.append(f"column {colname} was given the UCD {ucd}")
    if promoted:
        add_interpretation_note(table, "from column names", promoted)
        logger.warning(
            "Column roles/units were assigned from column names, not from the "
            "file: %s",
            "; ".join(promoted),
        )
    return table


_ERROR_NAME_PARTS = ("err", "uncert", "sigma")
# Names of an error that do not say whether it is of a flux or of a magnitude.
_BARE_ERROR_NAMES = frozenset(
    {"err", "error", "errors", "sigma", "uncert", "uncertainty", "phot_err", "phot_error"}
)


def _photometry_kind(table, name: str) -> str | None:
    """Tells from the UCD, else from the name, what a photometry column is.

    Args:
        table (astropy.table.Table): The table.
        name (str): Column name.

    Returns:
        str or None: ``"mag"``, ``"flux"``, or ``None`` when it is neither.
    """
    ucd, name_low = _column_ucd(table, name), name.lower()
    if ucd:
        return "mag" if "phot.mag" in ucd else "flux" if "phot.flux" in ucd else None
    if name_low == "phot":
        return "mag" if is_magnitude_phot_column(table, name) else "flux"
    return "mag" if "mag" in name_low else "flux" if "flux" in name_low else None


def _mark_error_with_unclear_name(table) -> None:
    """Marks the only error column when its name does not say what it belongs to.

    For files that are not VOTables. Two cases from observers' files:

    - a bare name: ``jd mag err``. The error gets the kind of the photometry column;
    - ``jd phot flux_error``: ``phot`` is read as a magnitude, so ``flux_error`` is its error
      in spite of the name.

    Done only when the table has one photometry column and one error column, and the error
    is numeric, has no declared UCD and no unit that contradicts a magnitude. A magnitude
    error without a unit gets the unit mag; the unit of a flux is never guessed. The guess is
    recorded in the table description. Must run before ``_promote_to_vo_standards``, which
    would read ``flux_error`` as a flux error and ``err`` as nothing.

    Args:
        table (astropy.table.Table): Table to change in place.
    """
    errors, values = [], []
    for name in table.colnames:
        ucd, name_low = _column_ucd(table, name), name.lower()
        if "stat.error" in ucd or any(part in name_low for part in _ERROR_NAME_PARTS):
            errors.append(name)
        elif any(part in f"{name_low} {ucd}" for part in ("mag", "flux", "phot")):
            values.append(name)
    if len(errors) != 1 or len(values) != 1:
        return
    error, value = errors[0], values[0]
    kind = _photometry_kind(table, value)
    name_low, column = error.lower(), table[error]
    flux_error_of_phot = name_low == "flux_error" and value.lower() == "phot" and kind == "mag"
    if kind is None or not (name_low in _BARE_ERROR_NAMES or flux_error_of_phot):
        return
    if _column_ucd(table, error) or column.dtype.kind not in "iuf":
        return
    if kind == "mag":
        if column.unit is not None and column.unit != u.mag:
            return
        column.unit = u.mag
        item = f"column {error} was taken as the magnitude error of {value}, with the unit mag"
    else:
        item = f"column {error} was taken as the flux error of {value}"
    column.info.meta = {**(column.info.meta or {}), "ucd": f"stat.error;phot.{kind}"}
    add_interpretation_note(table, "from column names", [item])


def _pickup_jd0_from_table(table):
    """Parses metadata comments to locate the time origin value (JD0).

    Searches the table comments for patterns like "JD0 = value".

    Args:
        table (astropy.table.Table): The table to scan.

    Returns:
        float or None: The parsed JD0 value if found, or ``None`` otherwise.
    """
    jd0_pattern = re.compile(r"JD0\s*=\s*([+-]?\d*\.?\d+)")
    for line in table.meta.get('comments', []):
        match = jd0_pattern.search(line.upper())
        if match: return float(match.group(1))
    return None


def _pickup_period_from_table(table):
    """Parses ``PERIOD=`` from comment metadata (folding period in days).

    Args:
        table (astropy.table.Table): The table to scan.

    Returns:
        float or None: Period in days if a matching comment line exists.
    """
    pattern = re.compile(
        r"PERIOD\s*=\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)",
        re.IGNORECASE,
    )
    for line in table.meta.get("comments", []):
        match = pattern.search(line)
        if match:
            return float(match.group(1))
    return None


def _pickup_epoch_from_table(table):
    """Parses ``EPOCH=`` from comment metadata (same time scale as the time column).

    The value is stored in ``table.meta['epoch']`` and converted to absolute JD when
    packing transport JSON (respecting ``JD0`` / TIMESYS, same as VOTable PARAMs).

    Args:
        table (astropy.table.Table): The table to scan.

    Returns:
        float or None: Epoch coordinate if a matching comment line exists.
    """
    pattern = re.compile(
        r"EPOCH\s*=\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)",
        re.IGNORECASE,
    )
    for line in table.meta.get("comments", []):
        match = pattern.search(line)
        if match:
            return float(match.group(1))
    return None


_DAT_METADATA_COMMENT = re.compile(
    r"(?:JD0|MAG0|PERIOD|EPOCH|FILTER|BAND|ZP_FLUX|ZP_MAG|MAG_SYS)\s*=",
    re.IGNORECASE,
)


def _is_dat_metadata_comment_line(line: str) -> bool:
    """Return True when a ``#`` comment line carries ``KEY=value`` metadata, not column names.

    Args:
        line (str): One entry from ``table.meta['comments']`` (without leading ``#``).

    Returns:
        bool: True for first-class calibration assignments.
    """
    from volightcurve.io_keywords import is_metadata_assignment_line

    text = line.strip().lstrip("#").strip()
    return is_metadata_assignment_line(text) or bool(_DAT_METADATA_COMMENT.search(text))


def _pickup_filter_from_table(table):
    """Scans the table comments for filter/band identification.

    Matches comments containing patterns like: FILTER=Gaia/GAIA3.G or BAND = r.

    Args:
        table (astropy.table.Table): The table to scan.

    Returns:
        str or None: Filter or band identifier if found.
    """
    filter_pattern = re.compile(
        r"(?:FILTER|BAND)\s*=\s*(\S+)",
        re.IGNORECASE,
    )

    for line in table.meta.get("comments", []):
        match = filter_pattern.search(line)
        if match:
            return match.group(1).strip()

    return None


def _recover_lc_colnames(table):
    """Strictly renames columns for unlabelled 'colN' tables based on comments or positional fallback.

    Uses the same header-selection rules as ``read_dat_table`` (``docs/io_contract.md``
    §4b). Otherwise applies a rigid positional fallback: column 1 becomes
    ``obs_time``, column 2 ``mag``, column 3 ``mag_err``.

    Args:
        table (astropy.table.Table): The table whose columns are to be renamed.

    Returns:
        astropy.table.Table: The renamed table.
    """
    from volightcurve.io_dat import resolve_dat_column_names, select_dat_header_names

    comments = table.meta.get('comments', []) or []
    num_cols = len(table.colnames)
    generic_cols = any(
        re.match(r"^col\d+$", name, re.IGNORECASE) for name in table.colnames
    )
    broken_header = "=" in table.colnames
    if not generic_cols and not broken_header:
        return table

    found_header = select_dat_header_names(comments, num_cols)
    if found_header is not None:
        found_header, _ = resolve_dat_column_names(
            found_header, num_cols, first_data_line_no=0
        )

    # Apply names
    renamed: list[str] = []
    for i, colname in enumerate(table.colnames):
        if found_header:
            new_name = found_header[i]
        elif generic_cols or broken_header:
            # RIGID POSITIONAL FALLBACK
            if i == 0:
                new_name = 'obs_time'
            elif i == 1:
                new_name = 'mag'
            elif i == 2:
                new_name = 'mag_err'
            else:
                new_name = f'col{i + 1}'
        else:
            continue

        if colname != new_name:
            table.rename_column(colname, new_name)
            renamed.append(f"column {colname} was named {new_name}")
    add_interpretation_note(
        table, "from the header comment" if found_header else "from column positions", renamed
    )
    return table


def guess_label_colnames(table: "Table") -> list[str]:
    """Guesses the per-epoch label column when the table declares none.

    Returns the declared label column when there is one. Otherwise returns the leftmost
    column with no UCD, skipping columns that are unique on almost every row
    (observation dates) and columns that hold an array in each row. A column whose
    UCD the file declares (``stat.snr``, ``meta.code.qual``, ``pos.eq.ra``, ...) says
    what it is, so it is never guessed to be the label. This is a guess from column
    position. See ``docs/io_contract.md`` §8.

    Args:
        table (astropy.table.Table): Product or file table.

    Returns:
        list of str: Zero or one column name.
    """
    declared = get_label_colnames(table)
    if declared:
        return declared
    for name in table.colnames:
        if (
            not _column_ucd(table, name)
            and _holds_one_value_per_row(table, name)
            and not _is_per_row_stamp(table, name)
        ):
            return [name]
    return []


def assign_label_column_ucd(table: "Table") -> str | None:
    """Marks the guessed label column with the label UCD when it has no UCD.

    Does not rename the column. A column with any UCD is left unchanged: a declared
    UCD is never overwritten. Only a column with no UCD (``.dat``, CSV) gets
    ``meta.id``, so the guess is written into a VOTable export and found again, as a
    declared label, when that file is read. See ``docs/io_contract.md`` §8.

    Args:
        table (astropy.table.Table): Product table after role promotion.

    Returns:
        str or None: Name of the column that received the UCD, ``None`` when nothing
            was assigned.
    """
    names = guess_label_colnames(table)
    if not names:
        return None
    name = names[0]
    if _column_ucd(table, name):
        return None
    column = table[name]
    if column.info.meta is None:
        column.info.meta = {}
    column.info.meta["ucd"] = DEFAULT_LABEL_UCD
    return name


def _interpret_votable(volc: "VOLightCurve") -> None:
    """Interpretation step for a VOTable: what the file did not declare.

    Promotes column UCDs, marks a label column, and picks a time origin from comments
    or metadata keywords when the file declares none. Each guess is recorded as a
    sentence in the table DESCRIPTION.

    Args:
        volc (VOLightCurve): Instance whose declared metadata has been read.
    """
    volc.table = _promote_to_vo_standards(volc.table)
    label = assign_label_column_ucd(volc.table)
    if label:
        add_interpretation_note(
            volc.table,
            "from the column values",
            [f"column {label} was marked as the label column"],
        )
    if volc.timesys.timeorigin is None:
        volc.timesys.timeorigin = _pickup_jd0_from_table(volc.table)
        if volc.timesys.timeorigin is not None:
            add_interpretation_note(
                volc.table,
                "from comments or metadata keywords",
                [f"time origin {volc.timesys.timeorigin}"],
            )
    upgrade_votable(volc)


def upgrade_votable(volc: "VOLightCurve", *, declared_only: bool = False) -> None:
    """Upgrades a light curve read from a VOTable to the proposed annotation.

    A file with ``measure`` groups keeps them. A file without (the Note's annotation,
    decision A of the ticket) gets its measurements from the photcal groups and the
    column UCDs; a group with one flux and one magnitude gives one measurement of both
    (proposal 3.2). The crowded groups are recorded first (``pairing_problems``). Then
    errors, signal-to-noise ratios, times and flags lose their calibrations
    (``keep_calibrations_of_values_only``).

    Args:
        volc (VOLightCurve): The light curve as read.
        declared_only (bool, optional): Pair only what the file declares, never the only
            candidate of the table (strict reading). Defaults to False.
    """
    if not volc.measurements:
        from volightcurve.column_links import crowded_groups, measurements_from_links

        how = "from the photcal groups and the column UCDs"
        if declared_only:
            how = "from the photcal groups and the column UCDs, declared links only"
        volc.pairing_problems = list(crowded_groups(volc).items())
        volc.measurements, built = measurements_from_links(
            volc, how, join_flux_and_mag=True, declared_only=declared_only
        )
        volc.measurements_from = "photcal_groups" if volc.measurements else None
        add_interpretation_note(volc.table, how, built)
    keep_calibrations_of_values_only(volc)


def keep_calibrations_of_values_only(volc: "VOLightCurve") -> None:
    """Takes the calibrations off errors, signal-to-noise ratios, times and flags.

    A file that follows the Note links an error to its value through the PHOTCAL group
    (the error references the group with ``ref``, or is listed in it). The reader uses
    that link once, to build the measurements; afterwards the measurement ties the error
    to its value, and a calibration belongs to values (proposal 3.3). The role is the
    column's FIELD UCD. A column of any other role, or without a UCD, keeps its
    calibrations.

    Args:
        volc (VOLightCurve): The light curve, after its measurements were built.
    """
    from volightcurve.measurement import ERROR, FLAG, SNR, SYS_ERROR, TIME, role_of_ucd

    # Proposal 3.3: "Writers SHOULD NOT list errors, signal-to-noise ratios, times or
    # flags in a PHOTCAL group".
    not_calibrated = (ERROR, SYS_ERROR, SNR, TIME, FLAG)
    removed = []
    for name in list(volc.calibrations):
        if name not in volc.table.colnames:
            continue
        ucd = str((getattr(volc.table[name].info, "meta", None) or {}).get("ucd") or "")
        role = role_of_ucd(ucd)
        if role not in not_calibrated:
            continue
        del volc.calibrations[name]
        removed.append(name)
        if role in (TIME, FLAG):
            # The Note accepts an error in the group, not a time or a flag: said as before.
            volc.pairing_problems = list(getattr(volc, "pairing_problems", None) or []) + [(
                name,
                f"Column {name!r} has a calibration but is not a flux or magnitude column, "
                f"nor the error or signal-to-noise ratio of one (UCD {ucd!r}); the "
                "calibration was not kept.",
            )]
    if removed:
        add_interpretation_note(
            volc.table,
            "from the proposed annotation: a PHOTCAL group calibrates values (proposal 3.3)",
            [f"calibration not kept for column {name}" for name in removed],
        )


def interpret(volc: "VOLightCurve", *, source: str) -> None:
    """Single entry point of all guessing. The core calls only this function.

    For a strict instance only the upgrade of a VOTable, from declared links only
    (``upgrade_votable``). Otherwise runs the VOTable step or the non-VOTable step.

    Args:
        volc (VOLightCurve): Instance with ``table`` assigned.
        source (str): ``"votable"`` for a table read from a VOTable, ``"table"`` for any
            other tabular input (ECSV, ASCII, an Astropy table).

    Raises:
        ValueError: When ``source`` is neither ``"votable"`` nor ``"table"``.
    """
    if source not in ("votable", "table"):
        raise ValueError(f"Unknown interpretation source {source!r}; use 'votable' or 'table'.")
    if volc.strict:
        if source == "votable":
            upgrade_votable(volc, declared_only=True)
        return
    if source == "votable":
        _interpret_votable(volc)
    else:
        apply_non_votable_heuristics(volc)


def apply_non_votable_heuristics(volc: "VOLightCurve") -> None:
    """Apply column promotion and comment/flat-meta calibration for non-VOTable tables.

    Mutates ``volc.table``, ``volc.timesys``, and ``volc.calibrations`` in place.
    Uses the shared Ticket 8 vocabulary (``JD0``, ``ZP_*``, ``FILTER``, …) from
    ``#`` comments and flat ECSV ``meta`` keys. A declared ``MAG0`` or
    ``ZP_MAG`` is stored as the magnitude zero point. A missing ``ZP_FLUX``
    stays missing.

    Args:
        volc (VOLightCurve): Parsed instance with ``table`` already assigned.
    """
    from volightcurve.io_keywords import (
        KEY_EFFECTIVE_WAVELENGTH,
        KEY_EFFECTIVE_WAVELENGTH_UNIT,
        KEY_EPOCH,
        KEY_FILTER,
        KEY_FILTER_NAME,
        KEY_JD0,
        KEY_MAG_SYS,
        KEY_PERIOD,
        KEY_ZP_FLUX,
        KEY_ZP_FLUX_UNIT,
        KEY_ZP_MAG,
        KEY_ZP_MAG_UNIT,
    )
    from volightcurve.io_meta import merge_calibration_sources

    volc.table = _recover_lc_colnames(volc.table)
    _mark_error_with_unclear_name(volc.table)
    volc.table = _promote_to_vo_standards(volc.table)
    if volc.table.meta is None:
        volc.table.meta = {}

    calibration = merge_calibration_sources(
        (volc.table.meta or {}).get("comments"),
        volc.table.meta,
    )
    from volightcurve.io_keywords import KEY_SENTINEL
    from volightcurve.io_meta import apply_declared_sentinels, coerce_censored_tokens

    sentinels = list(calibration.get(KEY_SENTINEL) or [])
    if sentinels:
        volc.table.meta[KEY_SENTINEL] = sentinels
    coerce_censored_tokens(volc.table)
    apply_declared_sentinels(volc.table, sentinels)

    read_items: list[str] = []
    if KEY_JD0 in calibration:
        volc.timesys.timeorigin = float(calibration[KEY_JD0])
    else:
        volc.timesys.timeorigin = _pickup_jd0_from_table(volc.table)
    if volc.timesys.timeorigin is not None:
        read_items.append(f"time origin {volc.timesys.timeorigin}")

    if KEY_PERIOD in calibration:
        volc.table.meta["period"] = float(calibration[KEY_PERIOD])
    else:
        period = _pickup_period_from_table(volc.table)
        if period is not None:
            volc.table.meta["period"] = period
    if volc.table.meta.get("period") is not None:
        read_items.append(f"period {volc.table.meta['period']}")

    if KEY_EPOCH in calibration:
        volc.table.meta["epoch"] = float(calibration[KEY_EPOCH])
    else:
        epoch = _pickup_epoch_from_table(volc.table)
        if epoch is not None:
            volc.table.meta["epoch"] = epoch
    if volc.table.meta.get("epoch") is not None:
        read_items.append(f"epoch {volc.table.meta['epoch']}")

    heur_filter_text = calibration.get(KEY_FILTER) or _pickup_filter_from_table(volc.table)
    heur_filter_id = None
    heur_filter_label = None
    if heur_filter_text:
        volc.table.meta["filter"] = heur_filter_text
        if "/" in str(heur_filter_text):
            # Looks like a Filter Profile Service code (Facility/Subcategory.Band).
            heur_filter_id = heur_filter_text
            read_items.append(f"filter identifier {heur_filter_text}")
        else:
            # A bare band label (V, g, Red) is a name, not a unique service code.
            heur_filter_label = str(heur_filter_text)
            read_items.append(f"filter name {heur_filter_text}")
    if KEY_FILTER_NAME in calibration:
        volc.table.meta["filter_name"] = str(calibration[KEY_FILTER_NAME])
        read_items.append(f"filter name {calibration[KEY_FILTER_NAME]}")

    has_zp_mag = KEY_ZP_MAG in calibration
    has_zp_flux = KEY_ZP_FLUX in calibration
    build_photcal = has_zp_mag or has_zp_flux
    if has_zp_mag:
        read_items.append(f"zero-point magnitude {calibration[KEY_ZP_MAG]}")
    if has_zp_flux:
        read_items.append(f"zero-point flux {calibration[KEY_ZP_FLUX]}")
    if build_photcal and calibration.get(KEY_MAG_SYS):
        read_items.append(f"magnitude system {calibration[KEY_MAG_SYS]}")
    if calibration.get(KEY_EFFECTIVE_WAVELENGTH) is not None:
        read_items.append(f"effective wavelength {calibration[KEY_EFFECTIVE_WAVELENGTH]}")
    if build_photcal:
        zp_mag = float(calibration[KEY_ZP_MAG]) if has_zp_mag else None
        zp_mag_unit = calibration.get(KEY_ZP_MAG_UNIT) or "mag"
        mag_sys = calibration.get(KEY_MAG_SYS) or None
        if has_zp_flux:
            zp_flux = float(calibration[KEY_ZP_FLUX])
            zp_flux_unit = calibration.get(KEY_ZP_FLUX_UNIT)
        else:
            zp_flux = None
            zp_flux_unit = None
    else:
        zp_mag = zp_flux = zp_flux_unit = zp_mag_unit = mag_sys = None

    spectral_location = calibration.get(KEY_EFFECTIVE_WAVELENGTH)
    spectral_unit = calibration.get(KEY_EFFECTIVE_WAVELENGTH_UNIT)

    heur_filter_name = heur_filter_label
    if KEY_FILTER_NAME in calibration:
        heur_filter_name = str(calibration[KEY_FILTER_NAME])

    def new_calibration():
        new_filter = PhotometryFilter(
            filter_id=heur_filter_id,
            name=heur_filter_name,
            spectral_location=spectral_location,
            spectral_location_unit=spectral_unit,
        )
        photcal = None
        if build_photcal:
            photcal = PhotCal(
                zp_flux=zp_flux,
                zp_flux_unit=zp_flux_unit,
                zp_mag=zp_mag,
                zp_mag_unit=zp_mag_unit,
                mag_sys=mag_sys,
                photometry_filter=new_filter,
            )
        return PhotDM(photcal=photcal, photometry_filter=new_filter)

    # One calibration for all photometry columns of the file: the keywords are the
    # file's, not a column's (ticket "Proposed annotation", decision H).
    shared = None
    for colname in volc.get_flux_colnames() + volc.get_mag_colnames():
        photdm = volc.calibration_of(colname)
        if photdm is None:
            if shared is None:
                shared = new_calibration()
            volc.calibrations[colname] = [shared]
        else:
            photcal = new_calibration().photcal
            if heur_filter_id and not photdm.filter_id:
                photdm.filter_id = heur_filter_id
            if heur_filter_name and not photdm.filter_name:
                photdm.filter_name = heur_filter_name
            if build_photcal:
                if photdm.photcal is None:
                    if photdm.filter is not None:
                        photcal.photometry_filter = photdm.filter
                    photdm.photcal = photcal
                else:
                    if has_zp_mag:
                        photdm.mag0 = zp_mag
                    if has_zp_flux:
                        photdm.photcal.zp_flux = zp_flux

    add_interpretation_note(volc.table, "from comments or metadata keywords", read_items)
    from volightcurve.column_links import measurements_from_links

    how = "from column names and the table's layout"
    from volightcurve.column_links import crowded_groups

    crowded = list(crowded_groups(volc).items())
    volc.measurements, built = measurements_from_links(volc, how)
    volc.measurements_from = "column_names" if volc.measurements else None
    # As before the pairing was kept: crowded groups only matter without measurements.
    volc.pairing_problems = [] if volc.measurements else crowded
    add_interpretation_note(volc.table, how, built)
    keep_calibrations_of_values_only(volc)
    label = assign_label_column_ucd(volc.table)
    if label:
        add_interpretation_note(
            volc.table, "from the column values", [f"column {label} was marked as the label column"]
        )


def _mag0_declared_in_comments(table) -> bool:
    """Return True when a ``MAG0=`` assignment appears in table comment metadata.

    Args:
        table (astropy.table.Table): Table with optional ``meta['comments']``.

    Returns:
        bool: True when legacy ``MAG0`` is present in comments.
    """
    pattern = re.compile(r"MAG0\s*=\s*([+-]?\d*\.?\d+)")
    for line in table.meta.get("comments", []):
        if pattern.search(line.upper()):
            return True
    return False
