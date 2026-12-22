"""Which columns of a light curve belong together, from what the file declares.

One check only: a light curve read with ``measure`` groups (proposal 3.2) is linked by
its measurements; any other by photcal groups and UCDs (the Note and our convention),
as a fallback. Never by column names: a guess from names is not made here
(``interpretation``, ``suggestions``). The rules, whether each is an IVOA rule or
our convention, and their sources are in ``docs/conventions.md``, section 3.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

from volightcurve.columns import (
    get_error_colnames,
    get_flux_colnames,
    get_mag_colnames,
    get_time_colnames,
)

if TYPE_CHECKING:
    from volightcurve.lightcurve import VOLightCurve

# Values of ``ColumnLink.how``.
SAME_GROUP = "same_group"  # in the measure group, or else the photcal group, of the value
ONLY_ONE = "only_one"  # the only candidate of the table
NONE = "none"  # there is nothing to link
AMBIGUOUS = "ambiguous"  # the file does not say which column it is


@dataclass(frozen=True)
class ColumnLink:
    """The column that belongs to a value column, or why none is known.

    Attributes:
        column (str or None): Linked column name; ``None`` when ``how`` is ``NONE`` or
            ``AMBIGUOUS``.
        how (str): ``SAME_GROUP``, ``ONLY_ONE``, ``NONE`` or ``AMBIGUOUS``.
        reason (str): One sentence to show to a user.
    """

    column: str | None
    how: str
    reason: str


def columns_in_group(volc: "VOLightCurve", column: str) -> list[str]:
    """Lists the columns in the photcal groups of a column, itself included.

    Two columns are in one group when ``volc.calibrations`` gives them the same ``PhotDM``
    object. Equal calibrations in two groups stay two groups. A column with several
    calibrations is in several groups: the columns of all of them are listed.

    Args:
        volc (VOLightCurve): The light curve.
        column (str): Column name.

    Returns:
        list[str]: Column names in table order; empty when the column is in no group.

    Raises:
        KeyError: When ``column`` is not a column of the table.
    """
    _require_column(volc, column)
    own = volc.calibrations.get(column) or []
    if not own:
        return []
    return [
        name for name in volc.table.colnames
        if any(other is photdm for other in volc.calibrations.get(name) or [] for photdm in own)
    ]


def _from_measure_groups(volc: "VOLightCurve") -> bool:
    """Tells whether the light curve was read with ``measure`` groups (proposal 3.2)."""
    return getattr(volc, "measurements_from", None) == "measure_groups"


def _measurement_of(volc: "VOLightCurve", column: str):
    """The measurement whose value is ``column``, or a ``ColumnLink`` saying why none."""
    found = [measurement for measurement in volc.measurements if column in measurement.values()]
    if len(found) == 1:
        return found[0]
    if not found:
        return ColumnLink(None, NONE, f"{column!r} is the value of no measure group.")
    return ColumnLink(
        None, AMBIGUOUS, f"{column!r} is the value of {len(found)} measure groups."
    )


def _measure_error_link(volc: "VOLightCurve", column: str) -> ColumnLink:
    """The statistical error of a value, by its measure group (proposal 3.2)."""
    from volightcurve.measurement import ERROR

    measurement = _measurement_of(volc, column)
    if isinstance(measurement, ColumnLink):
        return measurement
    errors = [name for name in measurement.columns(ERROR) if measurement.owner_of(name) == column]
    if len(errors) == 1:
        return ColumnLink(
            errors[0], SAME_GROUP, f"{errors[0]!r} is the error of {column!r} in its measure group."
        )
    if not errors:
        return ColumnLink(None, NONE, f"The measure group of {column!r} gives it no error.")
    return ColumnLink(
        None, AMBIGUOUS, f"The measure group of {column!r} gives it {_count(errors, 'error')}."
    )


def _measure_time_link(volc: "VOLightCurve", column: str) -> ColumnLink:
    """The time of a value, by its measure group: its one time, or the one marked meta.main."""
    from volightcurve.measurement import TIME

    measurement = _measurement_of(volc, column)
    if isinstance(measurement, ColumnLink):
        return measurement
    times = measurement.columns(TIME)
    main = [name for name in times if "meta.main" in measurement.members[name].split(";")[1:]]
    if len(times) == 1 or len(main) == 1:
        time = times[0] if len(times) == 1 else main[0]
        return ColumnLink(time, SAME_GROUP, f"{time!r} is the time of {column!r} in its measure group.")
    if not times:
        return ColumnLink(None, NONE, f"The measure group of {column!r} has no time.")
    return ColumnLink(
        None,
        AMBIGUOUS,
        f"The measure group of {column!r} has {_count(times, 'time')} and none is marked meta.main.",
    )


def error_link(volc: "VOLightCurve", column: str) -> ColumnLink:
    """Finds the error column of a flux or magnitude column.

    A light curve read with ``measure`` groups: the error that its measure group gives
    the value (proposal 3.2); nothing else is tried. Otherwise (fallback): the error of
    the same kind in the same photcal group. An error in no group is taken when the
    table has exactly one value and one error of that kind. An error in another group
    is never taken.

    Args:
        volc (VOLightCurve): The light curve.
        column (str): Flux or magnitude column name.

    Returns:
        ColumnLink: The error column, or why none is known.

    Raises:
        KeyError: When ``column`` is not a column of the table.
        ValueError: When it is not a flux or magnitude column (by UCD).
    """
    kind, values, errors = _value_kind(volc, column)
    if _from_measure_groups(volc):
        return _measure_error_link(volc, column)
    group = columns_in_group(volc, column)
    group_errors = [name for name in errors if name in group]
    if group_errors:
        group_values = [name for name in values if name in group]
        if len(group_values) == 1 and len(group_errors) == 1:
            return ColumnLink(
                group_errors[0],
                SAME_GROUP,
                f"{group_errors[0]!r} is the {kind} error in the photcal group of {column!r}.",
            )
        return ColumnLink(
            None,
            AMBIGUOUS,
            f"The photcal group of {column!r} has {_count(group_values, kind)} and "
            f"{_count(group_errors, kind + ' error')}, so the file does not say which "
            "error belongs to which column.",
        )
    if not errors:
        return ColumnLink(None, NONE, f"The table has no {kind} error column.")
    free_errors = [name for name in errors if not volc.calibrations.get(name)]
    if not free_errors:
        return ColumnLink(
            None,
            NONE,
            f"No {kind} error is linked to {column!r}: "
            f"{_count(errors, kind + ' error')} in another photcal group.",
        )
    if len(values) == 1 and len(errors) == 1:
        return ColumnLink(
            errors[0],
            ONLY_ONE,
            f"{column!r} and {errors[0]!r} are the only {kind} column and the only {kind} "
            "error of the table.",
        )
    return ColumnLink(
        None,
        AMBIGUOUS,
        f"No {kind} error is linked to {column!r}, and the table has "
        f"{_count(values, kind)} and {_count(errors, kind + ' error')}, so the file does "
        "not say which error belongs to which column.",
    )


def time_link(volc: "VOLightCurve", column: str) -> ColumnLink:
    """Finds the time column of a flux or magnitude column.

    A light curve read with ``measure`` groups: the time of the value's measure group,
    or the one marked ``meta.main`` there (proposal 3.2); nothing else is tried.
    Otherwise (fallback): the one time column in the same photcal group; when the group
    has none, the only time column of the table. Several candidates are never resolved
    by order.

    Args:
        volc (VOLightCurve): The light curve.
        column (str): Flux or magnitude column name.

    Returns:
        ColumnLink: The time column, or why none is known.

    Raises:
        KeyError: When ``column`` is not a column of the table.
        ValueError: When it is not a flux or magnitude column (by UCD).
    """
    _value_kind(volc, column)
    if _from_measure_groups(volc):
        return _measure_time_link(volc, column)
    times = get_time_colnames(volc.table)
    group = columns_in_group(volc, column)
    group_times = [name for name in times if name in group]
    if len(group_times) == 1:
        return ColumnLink(
            group_times[0],
            SAME_GROUP,
            f"{group_times[0]!r} is the time column in the photcal group of {column!r}.",
        )
    if group_times:
        return ColumnLink(
            None,
            AMBIGUOUS,
            f"The photcal group of {column!r} has {_count(group_times, 'time')}, so the "
            "file does not say which one belongs to it.",
        )
    if not times:
        return ColumnLink(None, NONE, "The table has no time column.")
    if len(times) == 1:
        return ColumnLink(times[0], ONLY_ONE, f"{times[0]!r} is the only time column of the table.")
    return ColumnLink(
        None,
        AMBIGUOUS,
        f"The table has {_count(times, 'time')}, and none is linked to {column!r}.",
    )


def crowded_groups(volc: "VOLightCurve") -> dict[str, str]:
    """Finds photcal groups with two values or two errors of the same kind.

    Such a group does not say which error belongs to which value (rule 3.2 of
    ``docs/conventions.md``). Two values are reported also when the group has no error.

    Args:
        volc (VOLightCurve): The light curve.

    Returns:
        dict[str, str]: Each value and error column of the kind in question to one
            sentence about its group.
    """
    findings: dict[str, str] = {}
    for kind, base_ucd, values in (
        ("flux", "phot.flux", get_flux_colnames(volc.table)),
        ("magnitude", "phot.mag", get_mag_colnames(volc.table)),
    ):
        errors = get_error_colnames(volc.table, base_ucd=base_ucd)
        for column in values + errors:
            group = columns_in_group(volc, column)
            group_values = [name for name in values if name in group]
            group_errors = [name for name in errors if name in group]
            if len(group_values) < 2 and len(group_errors) < 2:
                continue
            found = [
                _count(names, what)
                for names, what in ((group_values, kind), (group_errors, f"{kind} error"))
                if names
            ]
            findings[column] = (
                f"The photcal group of {column!r} has {' and '.join(found)}. It should have at "
                f"most one {kind} and one {kind} error, so that each error belongs to one column."
            )
    return findings


def measurements_from_links(volc: "VOLightCurve", how: str) -> tuple[list, list[str]]:
    """Builds one measurement per flux or magnitude column from today's pairing.

    For light curves read without ``measure`` groups (ticket "Proposed annotation",
    decisions A and H). Each value column gets its error (``error_link``) and its time
    (``time_link``), each only when the link is ``SAME_GROUP`` or ``ONLY_ONE``. A flux
    and a magnitude column are never joined into one measurement: nothing says they
    are one value. The role UCDs are the column UCDs. An ambiguous error is left out;
    a value without a time gets no measurement (proposal 3.2: a time is required). The
    measurements are guesses: each says so in its ``description``.

    Args:
        volc (VOLightCurve): The light curve.
        how (str): How the pairing was found, for the description (e.g. "from column
            names and the table's layout").

    Returns:
        tuple: ``(measurements, sentences)``: the ``Measurement`` objects, and one
            phrase per value column, for ``add_interpretation_note``.
    """
    from volightcurve.measurement import Measurement

    def ucd_of(name):
        meta = getattr(volc.table[name].info, "meta", None) or {}
        return str(meta.get("ucd") or "")

    measurements, sentences = [], []
    for value in [n for n in volc.table.colnames if n in get_flux_colnames(volc.table) + get_mag_colnames(volc.table)]:
        members = {value: ucd_of(value)}
        count = len(volc.calibrations.get(value) or [])
        if count > 1:
            sentences.append(
                f"no measurement for column {value} (it has {count} calibrations, and "
                "without a measure group the file does not say which error and time go with it)"
            )
            continue
        time = time_link(volc, value)
        if time.how not in (SAME_GROUP, ONLY_ONE):
            sentences.append(f"no measurement for column {value} ({time.reason.rstrip('.')})")
            continue
        error = error_link(volc, value)
        if error.how in (SAME_GROUP, ONLY_ONE):
            members[error.column] = ucd_of(error.column)
        members[time.column] = ucd_of(time.column)
        measurement = Measurement(
            members,
            description=f"Built by the reader {how}: {', '.join(members)}.",
        )
        problems = measurement.problems()
        if problems:
            sentences.append(f"no measurement for column {value} ({' '.join(problems).rstrip('.')})")
            continue
        measurements.append(measurement)
        sentence = f"measurement of {value} built with {', '.join(members)}"
        if error.how == AMBIGUOUS:
            sentence += f", without an error ({error.reason.rstrip('.')})"
        sentences.append(sentence)
    return measurements, sentences


def _require_column(volc: "VOLightCurve", column: str) -> None:
    """Raises ``KeyError`` when the table has no such column."""
    if column not in volc.table.colnames:
        raise KeyError(f"No column {column!r} in the table.")


def _value_kind(volc: "VOLightCurve", column: str) -> tuple[str, list[str], list[str]]:
    """Returns the kind of a value column with all values and errors of that kind.

    Args:
        volc (VOLightCurve): The light curve.
        column (str): Column name.

    Returns:
        tuple: ``("flux" or "magnitude", value columns, error columns)``.

    Raises:
        KeyError: When ``column`` is not a column of the table.
        ValueError: When it is not a flux or magnitude column (by UCD).
    """
    _require_column(volc, column)
    for kind, base_ucd, values in (
        ("magnitude", "phot.mag", get_mag_colnames(volc.table)),
        ("flux", "phot.flux", get_flux_colnames(volc.table)),
    ):
        if column in values:
            return kind, values, get_error_colnames(volc.table, base_ucd=base_ucd)
    raise ValueError(f"{column!r} is not a flux or magnitude column.")


def _count(names: list[str], what: str) -> str:
    """Names the columns with their number, as in ``2 flux columns ('a', 'b')``."""
    plural = "column" if len(names) == 1 else "columns"
    return f"{len(names)} {what} {plural} ({', '.join(repr(name) for name in names)})"
