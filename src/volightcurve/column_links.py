"""Which columns of a light curve belong together, from what the file declares.

After reading, a light curve is linked by its measurements only (proposal 3.2): the
reader upgrades every input to them (``measurements_from_links``). The pairing by
photcal groups and UCDs (the Note and our convention) is made once, there. Never by
column names: a guess from names is not made here (``interpretation``,
``suggestions``). The rules, whether each is an IVOA rule or our convention, and their
sources are in ``docs/conventions.md``, section 3.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

from volightcurve.columns import (
    get_error_colnames,
    get_flux_colnames,
    get_mag_colnames,
    get_time_colnames,
    is_snr_column,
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


def _in_no_measurement(volc: "VOLightCurve", names: list[str]) -> list[str]:
    """The columns of ``names`` that no measurement holds."""
    held = {name for measurement in volc.measurements for name in measurement.members}
    return [name for name in names if name not in held]


def _measure_error_link(volc: "VOLightCurve", column: str) -> ColumnLink:
    """The statistical error of a value, by its measurement (proposal 3.2).

    When no measurement gives the value an error but the table has errors of its kind
    that no measurement holds, the file does not say which one is its error: ``AMBIGUOUS``.
    """
    from volightcurve.measurement import ERROR

    kind, _values, errors = _value_kind(volc, column)
    measurement = _measurement_of(volc, column)
    if not isinstance(measurement, ColumnLink):
        found = [
            name for name in measurement.columns(ERROR)
            if measurement.owner_of(name) == column and name in volc.table.colnames
        ]
        if len(found) == 1:
            return ColumnLink(
                found[0], SAME_GROUP, f"{found[0]!r} is the error of {column!r} in its measure group."
            )
        if found:
            return ColumnLink(
                None, AMBIGUOUS, f"The measure group of {column!r} gives it {_count(found, 'error')}."
            )
    where = (
        measurement.reason if isinstance(measurement, ColumnLink)
        else f"The measure group of {column!r} gives it no error."
    )
    free = _in_no_measurement(volc, errors)
    if free:
        return ColumnLink(
            None,
            AMBIGUOUS,
            f"{where} The table has {_count(free, kind + ' error')} in no measurement, so the "
            "file does not say which error belongs to it.",
        )
    if not errors:
        return ColumnLink(None, NONE, f"The table has no {kind} error column.")
    return ColumnLink(None, NONE, where)


def _measure_time_link(volc: "VOLightCurve", column: str) -> ColumnLink:
    """The time of a value, by its measurement: its one time, or the one marked meta.main.

    A value in no measurement while the table has time columns: ``AMBIGUOUS``.
    """
    from volightcurve.measurement import TIME

    measurement = _measurement_of(volc, column)
    if isinstance(measurement, ColumnLink):
        times = get_time_colnames(volc.table)
        if times and measurement.how == NONE:
            return ColumnLink(
                None,
                AMBIGUOUS,
                f"{measurement.reason} The table has {_count(times, 'time')}, so the file "
                "does not say which one belongs to it.",
            )
        return measurement
    times = [name for name in measurement.columns(TIME) if name in volc.table.colnames]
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

    The error that the measurement of the value gives it (proposal 3.2). A value in no
    measurement, or whose measurement gives no error, has none; how the reader paired
    the columns is said in the table description.

    Args:
        volc (VOLightCurve): The light curve.
        column (str): Flux or magnitude column name.

    Returns:
        ColumnLink: The error column, or why none is known.

    Raises:
        KeyError: When ``column`` is not a column of the table.
        ValueError: When it is not a flux or magnitude column (by UCD).
    """
    _value_kind(volc, column)
    return _measure_error_link(volc, column)


def _group_error_link(volc: "VOLightCurve", column: str) -> ColumnLink:
    """The error by the photcal groups, for the upgrade (``measurements_from_links``).

    The error of the same kind in the same photcal group. An error in no group is taken
    when the table has exactly one value and one error of that kind (``ONLY_ONE``). An
    error in another group is never taken.
    """
    kind, values, errors = _value_kind(volc, column)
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

    The time of the value's measurement, or the one marked ``meta.main`` there
    (proposal 3.2). A value in no measurement has none.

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
    return _measure_time_link(volc, column)


def _group_time_link(volc: "VOLightCurve", column: str) -> ColumnLink:
    """The time by the photcal groups, for the upgrade (``measurements_from_links``).

    The one time column in the same photcal group; when the group has none, the only
    time column of the table (``ONLY_ONE``). Several candidates are never resolved by
    order.
    """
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


def measurements_from_links(
    volc: "VOLightCurve", how: str, *, join_flux_and_mag: bool = False, declared_only: bool = False
) -> tuple[list, list[str]]:
    """Builds the measurements of a light curve read without ``measure`` groups.

    The upgrade of the reader (ticket "Proposed annotation", decisions A and H): each
    flux or magnitude column gets its error and its time by the photcal groups and the
    UCDs (``SAME_GROUP``), or as the only candidate of the table (``ONLY_ONE``), and the
    one signal-to-noise ratio of its kind listed in its photcal group. A value
    with several calibrations gets no measurement: without a measure group the file
    does not say which error and time go with it. A value without a time gets no
    measurement (proposal 3.2: a time is required); an ambiguous error is left out. The
    role UCDs are the column UCDs. Each measurement says in its ``description`` that the
    reader built it.

    Args:
        volc (VOLightCurve): The light curve, with its calibrations as read.
        how (str): How the pairing was found, for the description (e.g. "from column
            names and the table's layout").
        join_flux_and_mag (bool, optional): A photcal group with exactly one flux and one
            magnitude, each with no other calibration, gives one measurement holding both:
            values that can be computed from each other by their calibration are one
            measurement (proposal 3.2). For the Note's PHOTCAL groups. Defaults to False:
            each value gets its own measurement.
        declared_only (bool, optional): Take only what the file declares (``SAME_GROUP``),
            never the only candidate of the table, except the table's one time column
            when it references a TIMESYS: that is the declared time axis. For strict
            reading. Defaults to False.

    Returns:
        tuple: ``(measurements, sentences)``: the ``Measurement`` objects, and one
            phrase per measurement or value column, for ``add_interpretation_note``.
    """
    from volightcurve.measurement import Measurement

    def ucd_of(name):
        meta = getattr(volc.table[name].info, "meta", None) or {}
        return str(meta.get("ucd") or "")

    accepted = (SAME_GROUP,) if declared_only else (SAME_GROUP, ONLY_ONE)
    # The table's one time column with a TIMESYS reference is its declared time axis.
    times = get_time_colnames(volc.table)
    field_refs = getattr(volc, "field_timesys_ref", None) or {}
    declared_axes = set(times) if len(times) == 1 and field_refs.get(times[0]) else set()

    def not_taken(link):
        if link.how == ONLY_ONE:
            return f"not declared: {link.reason.rstrip('.')}"
        return link.reason.rstrip(".")

    fluxes, mags = get_flux_colnames(volc.table), get_mag_colnames(volc.table)
    values = [name for name in volc.table.colnames if name in fluxes + mags]
    measurements, sentences, done = [], [], set()
    for value in values:
        if value in done:
            continue
        count = len(volc.calibrations.get(value) or [])
        if count > 1:
            sentences.append(
                f"no measurement for column {value} (it has {count} calibrations, and "
                "without a measure group the file does not say which error and time go with it)"
            )
            continue
        partners = [value]
        if join_flux_and_mag and count == 1:
            group = columns_in_group(volc, value)
            in_group = [name for name in values if name in group]
            if (
                len([name for name in in_group if name in fluxes]) == 1
                and len([name for name in in_group if name in mags]) == 1
                and all(len(volc.calibrations.get(name) or []) == 1 for name in in_group)
            ):
                partners = in_group
        done.update(partners)
        label = " and ".join(partners)
        time = _group_time_link(volc, partners[0])
        if declared_only and time.how == ONLY_ONE and time.column in declared_axes:
            time = ColumnLink(
                time.column,
                SAME_GROUP,
                f"{time.column!r} is the one time column of the table, with a TIMESYS reference.",
            )
        if time.how not in accepted:
            sentences.append(f"no measurement for column {label} ({not_taken(time)})")
            continue
        members = {}
        missing = []
        for name in partners:
            members[name] = ucd_of(name)
            error = _group_error_link(volc, name)
            if error.how in accepted:
                members[error.column] = ucd_of(error.column)
            elif error.how != NONE:
                missing.append(f"{name} without an error ({not_taken(error)})")
            # The signal-to-noise ratio of the value, listed in its photcal group (Gaia DR4
            # g_flux_over_error): the one there whose second UCD word is the value's kind.
            base = "phot.flux" if name in fluxes else "phot.mag"
            ratios = [
                other for other in columns_in_group(volc, name)
                if is_snr_column(volc.table, other)
                and ucd_of(other).split(";")[1:2] and ucd_of(other).split(";")[1].strip().startswith(base)
            ]
            if len(ratios) == 1:
                members[ratios[0]] = ucd_of(ratios[0])
            elif ratios:
                missing.append(
                    f"{name} without a signal-to-noise ratio (its photcal group has "
                    f"{_count(ratios, 'signal-to-noise')})"
                )
        members[time.column] = ucd_of(time.column)
        measurement = Measurement(
            members,
            description=f"Built by the reader {how}: {', '.join(members)}.",
        )
        problems = measurement.problems()
        if problems:
            sentences.append(f"no measurement for column {label} ({' '.join(problems).rstrip('.')})")
            continue
        measurements.append(measurement)
        sentence = f"measurement of {label} built with {', '.join(members)}"
        if missing:
            sentence += ", " + "; ".join(missing)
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
