"""The ``VOLightCurve`` class: one lightcurve table with its declared VO metadata.

The former single module was split by responsibility; the old import paths still work
for one release through ``__getattr__`` at the end of this file:

* ``volightcurve.model``: ``PhotometryFilter``, ``PhotCal``, ``PhotDM``, ``CooSys``,
  ``TimeSys``.
* ``volightcurve.votable_reader``: extraction of declared metadata (PhotDM, TIMESYS,
  COOSYS, INFO) from the GAVO metadata tree.
* ``volightcurve.columns``: column discovery by UCD and column roles.
* ``volightcurve.column_links``: which error and time belong to a value column.
* ``volightcurve.votable_writer``: ``write_vo_lightcurve`` and its helpers.
* ``volightcurve.interpretation``: everything that guesses.
"""

import io
import numpy as np
import astropy.units as u
from astropy.table import Table
from astropy.io.votable import is_votable
from astropy.io import ascii

import logging

from volightcurve.photcal_check import PhotCalError


from volightcurve.column_links import (
    ColumnLink,
    columns_in_group,
    crowded_groups,
    error_link,
    time_link,
)
from volightcurve.columns import (
    DEFAULT_LABEL_UCD,
    DEFAULT_TIME_EPOCH_UCD,
    LABEL_UCD_FRAGMENTS,
    assign_photometry_column_semantics,
    column_main_role,
    find_columns_by_ucd,
    get_error_colnames,
    get_flux_colnames,
    get_label_colnames,
    get_mag_colnames,
    get_time_colnames,
    is_flux_column,
    is_mag_column,
    list_label_candidates,
    print_col_ucd,
    is_snr_column,
)
from volightcurve.measurement import Measurement
from volightcurve.model import CooSys, PhotCal, PhotDM, PhotometryFilter, TimeSys
from volightcurve.votable_reader import (
    _apply_gavo_votable_metadata,
    _clean_text,
    _declared_infos,
    _gavo_votable_metadata_tree,
    _list_votable_table_ids,
    _read_votable_payload,
    extract_coosys,
    extract_photdm,
    extract_timesys,
)
from volightcurve.votable_writer import (
    _unit_text_for_check,
    write_vo_lightcurve,
)

logger = logging.getLogger(__name__)

# The strict core: what a file declares. Interpretation (guesses from names, comments or
# conventions) lives in ``volightcurve.interpretation`` and is not listed here.
__all__ = [
    "VOLightCurve",
    "PhotCal",
    "PhotDM",
    "PhotometryFilter",
    "CooSys",
    "TimeSys",
    "extract_photdm",
    "extract_timesys",
    "extract_coosys",
    "write_vo_lightcurve",
    "find_columns_by_ucd",
    "get_time_colnames",
    "get_mag_colnames",
    "get_flux_colnames",
    "get_error_colnames",
    "get_label_colnames",
    "list_label_candidates",
    "is_mag_column",
    "is_flux_column",
    "column_main_role",
    "assign_photometry_column_semantics",
    "print_col_ucd",
    "DEFAULT_TIME_EPOCH_UCD",
    "DEFAULT_LABEL_UCD",
    "LABEL_UCD_FRAGMENTS",
]


def _origin_of_offsets(values, timesys):
    """Returns, per value, the time origin to add (0 for a full Julian Date).

    Args:
        values (numpy.ndarray): Offsets from ``timesys.timeorigin`` or full Julian Dates.
        timesys (TimeSys): Time system of the values.

    Returns:
        numpy.ndarray: Origin for each value; ``0.0`` where the value is already a full
            Julian Date (at or above ``TIME_OFFSET_ABSOLUTE_JD_THRESHOLD``) or not finite.

    Raises:
        ValueError: When the time origin is not declared although a value is an offset.
    """
    from volightcurve.time_reference import TIME_OFFSET_ABSOLUTE_JD_THRESHOLD

    is_offset = np.isfinite(values) & (values < TIME_OFFSET_ABSOLUTE_JD_THRESHOLD)
    if is_offset.any() and timesys.timeorigin is None:
        raise ValueError(
            "The time origin (TIMESYS timeorigin) is not declared, so time offsets "
            "cannot be converted to absolute Julian Date; it is not assumed."
        )
    return np.where(is_offset, float(timesys.timeorigin or 0.0), 0.0)


def _jd_from_offsets(values, timesys):
    """Returns absolute Julian Dates (floats) for time values and their time system.

    The declared time origin is added to every offset; nothing else is done and no time
    scale is needed, because adding the origin does not depend on the scale.

    Args:
        values (numpy.ndarray): Offsets from ``timesys.timeorigin`` or full Julian Dates.
        timesys (TimeSys): Time system of the values.

    Returns:
        numpy.ndarray: Julian Dates, float64.

    Raises:
        ValueError: When the time origin is not declared although a value is an offset.
    """
    values = np.asarray(values, dtype=float)
    return _origin_of_offsets(values, timesys) + values


# IVOA timescale vocabulary (http://www.ivoa.net/rdf/timescale, 2019-03-15), term UNKNOWN:
# "Unknown or unavailable timescale. This value indicates clients cannot transform the times
# reliably. This is to be used for simulated data, free-running clocks, or data for which
# information on the time scale has been lost."
# Astropy (Time Scale section, note on ``local``): "The local time scale is meant for
# free-running clocks or simulation times (i.e., to represent a time without a properly defined
# scale). This means it cannot be converted to any other time scale, and arithmetic is possible
# only with Time instances with scale local and with TimeDelta instances with scale local or
# None." The two say the same, so a declared UNKNOWN is read as Astropy ``local``.
IVOA_UNKNOWN_TIMESCALE = "UNKNOWN"
ASTROPY_SCALE_FOR_UNKNOWN = "local"
# IVOA refposition vocabulary (http://www.ivoa.net/rdf/refposition, 2019-03-15), term UNKNOWN:
# "The times cannot be transformed to a different reference position reliably."
IVOA_UNKNOWN_REFPOSITION = "UNKNOWN"


def astropy_time_scale(timescale) -> str:
    """Returns the Astropy time scale for a declared TIMESYS timescale.

    The IVOA term ``UNKNOWN`` becomes Astropy ``local`` (a time without a properly defined
    scale, which cannot be converted to another scale). Any other value is lowercased and must
    be an Astropy time scale. Nothing is assumed for an undeclared scale.

    Args:
        timescale (str or None): Declared ``TIMESYS`` timescale.

    Returns:
        str: Astropy time scale name.

    Raises:
        ValueError: When the time scale is not declared or has no Astropy counterpart.
    """
    from astropy.time import Time

    if timescale is None:
        raise ValueError("The time scale (TIMESYS timescale) is not declared; it is not assumed.")
    declared = str(timescale).strip()
    if declared.upper() == IVOA_UNKNOWN_TIMESCALE:
        return ASTROPY_SCALE_FOR_UNKNOWN
    scale = declared.lower()
    if scale not in Time.SCALES:
        raise ValueError(
            f"The declared time scale {timescale!r} is not an Astropy time scale "
            f"({', '.join(Time.SCALES)}) and not the IVOA term {IVOA_UNKNOWN_TIMESCALE}."
        )
    return scale


def _time_from_offsets(values, timesys):
    """Builds an Astropy ``Time`` from time values and the time system that governs them.

    Origin and value stay in two parts, so no precision is lost. A ``Time`` carries a time
    scale, so the scale must be declared. Nothing is assumed. A declared ``UNKNOWN`` gives
    Astropy scale ``local``: the times can be plotted, subtracted and folded, but not
    converted to another scale.

    Args:
        values (numpy.ndarray): Offsets from ``timesys.timeorigin`` or full Julian Dates.
        timesys (TimeSys): Time system of the values.

    Returns:
        astropy.time.Time: Times, ``format="jd"``, in the declared time scale.

    Raises:
        ValueError: When the time scale is not declared or is not an Astropy time scale,
            or the time origin is not declared although a value is an offset.
    """
    from astropy.time import Time

    scale = astropy_time_scale(timesys.timescale)
    values = np.asarray(values, dtype=float)
    return Time(_origin_of_offsets(values, timesys), values, format="jd", scale=scale)


class VOLightCurve:
    """Represents a Virtual Observatory (VO) lightcurve container.

    Encapulates an Astropy Table containing timing and photometric observations,
    along with associated coordinate system, time system, and photometric calibration
    metadata mapped to specific columns. It supports files in both VOTable and ASCII
    heuristic formats.

    Time: a time column holds offsets from ``timesys.timeorigin``. Get absolute times with
    ``get_observation_times`` (Astropy ``Time``), ``get_observation_jd`` or
    ``get_observation_mjd`` (float arrays). The source of the data (TESS, Gaia, ZTF, ...)
    never decides a time shift; only the declared time system does.
    """

    def __init__(
        self,
        file_path,
        *,
        table_id: str | int | None = None,
        strict: bool = False,
        correct_units: bool = True,
    ):
        """Initialises a VOLightCurve instance and ingests the specified data file.

        Args:
            file_path (str or file-like object): Path to the input file or an active file-like stream.
            table_id (str or int, optional): When the VOTable embeds multiple ``TABLE``
                elements, selects one by Astropy table ``ID``, name, or zero-based index.
            strict (bool, optional): ``True`` reads only what a VOTable declares: no column
                roles from names, no ``JD0`` from comments, and a file that is not a VOTable
                is rejected. Used to validate issued products. Defaults to ``False``
                (tolerant: the interpretation module runs on what the file carries loosely).
            correct_units (bool, optional): ``True`` (default) quotes electron-like units
                (``electron.s-1`` becomes ``'electron'.s**-1``) in the VOTable bytes before
                Astropy reads any unit; see ``unit_correction``. An unquoted ``electron``
                read by Astropy makes it refuse the quoted one (Gaia DR4) for the rest of
                the process. The changes are kept in ``unit_corrections`` and reported by
                ``calibration_problems``. Applies in strict mode too.

        Raises:
            ValueError: In strict mode, when the file is not a VOTable.
        """
        self.strict = bool(strict)
        self.correct_units = bool(correct_units)
        # Unit texts quoted before reading (unit_correction.correct_votable_units).
        self.unit_corrections: list[dict] = []
        self.file_path = file_path
        self.table = None
        self.timesys = TimeSys()
        self.timesys_by_id: dict[str, TimeSys] = {}
        self.field_timesys_ref: dict[str, str] = {}
        self.param_timesys_ref: dict[str, str | None] = {}
        self.coosys = None
        # Column name -> its calibrations (list of PhotDM); a column may have several
        self.calibrations: dict[str, list[PhotDM]] = {}
        # Measurements (``measure`` GROUPs); see volightcurve.measurement
        self.measurements: list[Measurement] = []
        # Where the measurements came from: "measure_groups" (the file declares them),
        # "photcal_groups" (built by the reader from a VOTable without measure groups),
        # "column_names" (built from a non-VOTable file); None when set otherwise
        self.measurements_from: str | None = None
        # (label, sentence) for members of measure GROUPs that could not be read
        self.measure_group_problems: list[tuple[str, str]] = []
        self.votable_description: str | None = None  # VOTABLE-level DESCRIPTION
        self.infos: list[dict] = []  # INFO elements as the file declared them
        self._table_id = table_id

        self._ingest(file_path, table_id=table_id)

    def _ingest_votable(self, payload: bytes, *, table_id: str | int | None = None) -> None:
        """Ingests a confirmed VOTable byte payload into table and VO metadata.

        Table rows come from Astropy; TIMESYS, COOSYS, and PhotDM (including
        standard ``PARAMref`` resolution) come from GAVO metadata walkers on a
        parse that skips ``<DATA>`` row consumption.

        Args:
            payload (bytes): Raw VOTable content.
            table_id (str or int, optional): Selects one table when several are present.

        Raises:
            ValueError: When multiple tables are present and ``table_id`` is omitted.
        """
        import astropy.io.votable as vot

        table_ids = _list_votable_table_ids(payload)
        if len(table_ids) > 1 and table_id is None:
            names = ", ".join(str(item) for item in table_ids)
            raise ValueError(
                f"Multiple VOTable tables found ({names}). "
                "Pass table_id= to VOLightCurve to select one lightcurve table."
            )

        read_kwargs: dict = {"format": "votable"}
        if table_id is not None:
            read_kwargs["table_id"] = table_id
        self.table = Table.read(io.BytesIO(payload), **read_kwargs)

        astro_tree = vot.parse(io.BytesIO(payload))
        if table_id is not None:
            if isinstance(table_id, int):
                selected_table = astro_tree.get_table_by_index(table_id)
            else:
                selected_table = astro_tree.get_table_by_id(table_id)
        else:
            selected_table = astro_tree.get_first_table()
        for param in selected_table.params:
            if param.name:
                self.table.meta[param.name] = param.value
        self.votable_description = _clean_text(astro_tree.description)
        self.infos = _declared_infos(astro_tree, selected_table)

        gavo_tree = _gavo_votable_metadata_tree(payload)
        _apply_gavo_votable_metadata(self, gavo_tree, selected_table)

        from volightcurve.interpretation import interpret

        interpret(self, source="votable")

    @classmethod
    def from_table(cls, table):
        """Build a ``VOLightCurve`` from an already parsed Astropy table.

        Applies the same non-VOTable heuristics as file ingest (column promotion,
        ``.dat`` comment metadata, PhotDM stubs).

        Args:
            table (astropy.table.Table): Tabular lightcurve data.

        Returns:
            VOLightCurve: Instance with ``table``, ``timesys``, and ``calibrations`` populated.
        """
        instance = cls.__new__(cls)
        instance.file_path = None
        instance.table = table
        instance.timesys = TimeSys()
        instance.timesys_by_id = {}
        instance.field_timesys_ref = {}
        instance.param_timesys_ref = {}
        instance.coosys = None
        instance.calibrations = {}
        instance.measurements = []
        instance.measurements_from = None
        instance.measure_group_problems = []
        instance.correct_units = False
        instance.unit_corrections = []
        instance.votable_description = None
        instance.infos = []
        instance._table_id = None
        instance.strict = False
        from volightcurve.interpretation import interpret

        interpret(instance, source="table")
        return instance

    def _ingest(self, file_path, *, table_id: str | int | None = None):
        """Main ingestion flow that loads and processes the input file.

        VOTable products: one byte read, Astropy for table data and TABLE PARAM
        values, GAVO metadata parse (no BINARY row decode) for TIMESYS, COOSYS,
        and PhotDM including ``PARAMref``. Non-VOTable inputs fall back to generic
        tabular or heuristic ASCII parsing.

        Args:
            file_path (str or file-like object): Path to the input file or an active file-like stream.
            table_id (str or int, optional): Selects one embedded VOTable table.
        """
        if hasattr(file_path, "seek"):
            file_path.seek(0)

        if is_votable(file_path):
            payload = _read_votable_payload(file_path)
            if self.correct_units:
                # Before Astropy reads any unit: see unit_correction (known issue 5).
                from volightcurve.unit_correction import correct_votable_units

                payload, self.unit_corrections = correct_votable_units(payload)
                for change in self.unit_corrections:
                    logger.info(
                        "Unit of %s %r corrected on reading: %r -> %r",
                        change["element"], change["name"] or change["ID"], change["old"], change["new"],
                    )
            self._ingest_votable(payload, table_id=table_id)
            return

        if self.strict:
            raise ValueError(
                "Strict mode reads VOTable files only; this file is not a VOTable."
            )

        from volightcurve.interpretation import interpret, _recover_lc_colnames

        try:
            if hasattr(file_path, "seek"):
                file_path.seek(0)
            self.table = Table.read(file_path)
            logger.info(
                "Read %s with Table.read; file is not a VOTable.",
                file_path,
            )

        except Exception:
            logger.warning("Standard read failed, trying heuristic ASCII...")
            if hasattr(file_path, "seek"):
                file_path.seek(0)
            self.table = ascii.read(file_path)
            self.table = _recover_lc_colnames(self.table)

        interpret(self, source="table")

    def calibration_of(self, column: str) -> PhotDM | None:
        """Gives the one calibration of a column, for code that needs exactly one.

        Args:
            column (str): Column name.

        Returns:
            PhotDM or None: The calibration; ``None`` when the column has none.

        Raises:
            ValueError: When the column has several calibrations: nothing is chosen
                here (``calibrations`` lists them).
        """
        photdms = self.calibrations.get(column) or []
        if len(photdms) > 1:
            raise ValueError(
                f"Column {column!r} has {len(photdms)} calibrations; this call needs one. "
                "None is chosen here: see VOLightCurve.calibrations."
            )
        return photdms[0] if photdms else None

    def __repr__(self):
        return f"<VOLightCurve: {len(self.table)} rows, {sum(len(v) for v in self.calibrations.values())} PhotCals, jd0={self.jd0}>"

    def __getitem__(self, key):
        """Allows row/column indexing directly on the underlying Astropy Table.

        Args:
            key (str or int or slice): Key to access columns or rows in the table.

        Returns:
            astropy.table.Column or astropy.table.Row or astropy.table.Table: The requested data.
        """
        return self.table[key]

    def __getattr__(self, name):
        """Allows direct attribute access delegate to the underlying Astropy Table.

        This enables accessing table properties such as 'colnames', 'meta', 'row_groups', etc.
        directly on the VOLightCurve instance.

        Args:
            name (str): The name of the attribute.

        Returns:
            Any: The attribute value from the underlying table.

        Raises:
            AttributeError: If 'table' is not yet initialized or the attribute is not found.
        """
        # Avoid infinite recursion if table isn't initialized yet
        if name == "table":
            raise AttributeError("Table not yet initialized")

        try:
            return getattr(self.table, name)
        except AttributeError:
            raise AttributeError(f"'{self.__class__.__name__}' object has no attribute '{name}'")

    def __len__(self):
        """Returns the number of rows in the underlying table.

        Returns:
            int: The row count of the table.
        """
        return len(self.table)

    @property
    def jd0(self):
        """Gets the reference time origin (JD0) from the time system metadata.

        Returns:
            float: The reference time origin value.
        """
        # Yes, I realise that I ought to have a set of timesys connected to time columns,
        # but I'm too lazy to implement this (yet)
        return self.timesys.jd0

    def check_units(self) -> dict:
        """Checks every unit on the product against VOUnits 1.1 (informative, never raises).

        Covers the table columns and the declared photcal PARAM units (zero-point flux,
        zero-point magnitude, effective wavelength). A column without a unit and a
        calibration without a declared unit are fine in themselves. The exception is a
        flux or magnitude column that has a calibration but no unit: that column cannot
        be converted, so it is reported under ``column:<name>`` (no unit is assumed).
        Only findings are returned.

        Returns:
            dict[str, UnitReport]: ``column:<name>`` or ``photcal:<column>:<PARAM name>``
                to the report; empty when every declared unit is clean.
        """
        from volightcurve.vo_unit_codec import UnitReport, inspect_unit_string

        findings: dict = {}

        def add(key, text):
            report = inspect_unit_string(text)
            if report.errors or report.notes:
                findings[key] = report

        for name in self.table.colnames:
            unit = self.table[name].unit
            if unit is None:
                if any(photdm.photcal is not None for photdm in self.calibrations.get(name) or []):
                    kind = "magnitude" if name in self.get_mag_colnames() else "flux"
                    if name in self.get_mag_colnames() or name in self.get_flux_colnames():
                        findings[f"column:{name}"] = UnitReport(
                            unit=None,
                            errors=[
                                f"the {kind} column has a calibration but no unit, so it "
                                "cannot be converted; declare its unit (nothing is assumed)"
                            ],
                        )
                continue
            add(f"column:{name}", _unit_text_for_check(unit))
        for column, photdm in (
            (column, photdm) for column, photdms in self.calibrations.items() for photdm in photdms
        ):
            photcal = photdm.photcal
            if photcal is not None:
                if photcal.zp_flux is not None and photcal.zero_point._zp_flux_unit_text is not None:
                    add(f"photcal:{column}:zeroPointFlux", photcal.zero_point._zp_flux_unit_text)
                if photcal.zp_mag is not None and photcal.zero_point._zp_mag_unit_text is not None:
                    add(f"photcal:{column}:referenceMagnitude", photcal.zero_point._zp_mag_unit_text)
            spectral = photdm.filter.spectral_location if photdm.filter is not None else None
            if spectral is not None and getattr(spectral, "unit", None) is not None:
                add(f"photcal:{column}:effectiveWavelength", _unit_text_for_check(spectral.unit))
        return findings

    def conversion_problems(self, column: str) -> list[str]:
        """Lists why a flux or magnitude column cannot be converted. Never raises on data.

        Does not insert default zero points. Use before a conversion to ask the user for
        what is missing.

        Args:
            column (str): Name of a flux or magnitude column of the table.

        Returns:
            list[str]: Empty when the conversion may proceed; otherwise one sentence per
                missing or inconsistent item.

        Raises:
            KeyError: When ``column`` is not a column of the table.
        """
        if column not in self.table.colnames:
            raise KeyError(f"No column {column!r} in the table.")
        photdms = self.calibrations.get(column) or []
        if len(photdms) > 1:
            return [
                f"Column {column!r} has {len(photdms)} calibrations; a conversion needs one "
                "(VOLightCurve.calibrations lists them)."
            ]
        photdm = photdms[0] if photdms else None
        if photdm is None or photdm.photcal is None:
            return [f"Column {column!r} has no photometric calibration (photcal)."]
        unit = self.table[column].unit
        # A linear zero point calibrates the column as PhotDM's measurement m (3.7).
        linear = photdm.photcal.zero_point.type_word == "LinearFlux"
        if linear or column in self.get_mag_colnames():
            return photdm.photcal.conversion_problems(
                mag_unit=unit, mag_column_has_no_unit=unit is None
            )
        return photdm.photcal.conversion_problems(
            flux_unit=unit, flux_column_has_no_unit=unit is None
        )

    def calibrations_of(self, column: str) -> list[dict]:
        """Lists all calibrations of a column (type, identifier, group ID, description).

        See ``ways_to_jy.calibrations_of``.
        """
        from volightcurve.ways_to_jy import calibrations_of

        return calibrations_of(self, column)

    def flags_of(self, column: str) -> list[str]:
        """Lists the flag members of the measurements of a column; the client decides what they mean.

        See ``ways_to_jy.flags_of``.
        """
        from volightcurve.ways_to_jy import flags_of

        return flags_of(self, column)

    def ways_to_jy(self, column: str) -> list:
        """Lists every way from a column to a flux in Jy (``WayToJy``); nothing is chosen.

        See ``ways_to_jy.ways_to_jy``.
        """
        from volightcurve.ways_to_jy import ways_to_jy

        return ways_to_jy(self, column)

    def to_jy(self, column: str, way=None):
        """Converts a column to a flux in Jy with its error (``Calibrated``).

        Without ``way`` the only way is used; with several ways it raises and lists them.
        See ``ways_to_jy.to_jy``.
        """
        from volightcurve.ways_to_jy import to_jy

        return to_jy(self, column, way)

    def calibration_problems(self) -> dict[str, list[str]]:
        """Checks every declared calibration link of the product. Never raises on data.

        The check a provider (or an agent) calls on purpose before shipping a light
        curve. It reads what is declared and repairs nothing; reading a file never runs
        it. For every column named in ``calibrations`` (each link from a column to a
        ``PhotCal``) it reports:

        - a link to a column that is not in the table (names must match exactly, as
          every other call looks them up);
        - a link to a column that is neither a flux or magnitude column, nor the error
          of one, nor a signal-to-noise ratio (by UCD);
        - a signal-to-noise ratio with a unit;
        - a link without a ``PhotCal``;
        - everything ``conversion_problems`` reports for the column: missing zero
          points, a zero-point unit that does not parse, a column without a unit, a
          column unit not equivalent to the zero-point unit (``Jy`` and ``mJy`` are
          equivalent). An error column is judged with the units of the kind it is
          the error of.

        It also reports, under the label of the GROUP (``"measure GROUP 'id'"``) or of
        the first value, what breaks the rules of a measurement
        (``Measurement.problems``) and the members of ``measure`` GROUPs that could not
        be read (``measure_group_problems``).

        A column with several calibrations (several PhotCal GROUPs, or a GROUP and a
        ``FIELD/@ref`` to another) is no problem: the links add up (our proposal,
        sections 3.2 and 3.3).

        Without measurements, or with measurements the reader built from a VOTable's
        photcal groups, it also reports a photcal group with two values or two errors of the same kind
        (flux or magnitude), under each of these columns: the group then does not say
        which error belongs to which value. This is our convention, not an IVOA rule
        (``docs/conventions.md``, rule 3.2).

        It also reports every unit the reader corrected (``unit_corrections``): an
        electron-like unit written without quotes (``electron.s-1``), read as
        ``'electron'.s**-1``. A FIELD is reported under its column, a zero point under
        each column its PhotCal GROUP calibrates, any other PARAM under
        ``"PARAM <name>"``.

        A flux or magnitude column without any calibration is not reported:
        uncalibrated photometry is allowed.

        Returns:
            dict[str, list[str]]: Column name (as linked) to its problems, one sentence
                each; only columns with problems. Empty when every link can be used.
        """
        flux_like = set(self.get_flux_colnames()) | set(self.get_flux_error_colnames())
        mag_like = set(self.get_mag_colnames()) | set(self.get_mag_error_colnames())
        findings: dict[str, list[str]] = {}
        for column, photdm in (
            (column, photdm) for column, photdms in self.calibrations.items() for photdm in (photdms or [None])
        ):
            if column not in self.table.colnames:
                same_but_case = [name for name in self.table.colnames if name.lower() == str(column).lower()]
                hint = f" (the table has {same_but_case[0]!r}; names must match exactly)" if same_but_case else ""
                findings[column] = [
                    f"A calibration is linked to column {column!r}, which is not in the table{hint}."
                ]  # once per column, also when it has several calibrations
                continue
            if photdm is None or photdm.photcal is None:
                findings.setdefault(column, []).append(
                    f"Column {column!r} is linked to no photometric calibration (photcal)."
                )
                continue
            unit = self.table[column].unit
            linear = photdm.photcal.zero_point.type_word == "LinearFlux"  # the column is PhotDM's m
            if column in mag_like or (linear and column in flux_like):
                problems = photdm.photcal.conversion_problems(
                    mag_unit=unit, mag_column_has_no_unit=unit is None
                )
            elif column in flux_like:
                problems = photdm.photcal.conversion_problems(
                    flux_unit=unit, flux_column_has_no_unit=unit is None
                )
            elif is_snr_column(self.table, column):
                problems = []
                if unit is not None and unit != u.dimensionless_unscaled:
                    problems = [f"Column {column!r} is a signal-to-noise ratio (UCD stat.snr) but has the unit {unit}."]
            else:
                ucd = (self.table[column].info.meta or {}).get("ucd")
                problems = [
                    f"Column {column!r} has a calibration but is not a flux or magnitude "
                    f"column, nor the error or signal-to-noise ratio of one (UCD {ucd!r})."
                ]
            if problems:
                findings.setdefault(column, []).extend(problems)
        for measurement in self.measurements:
            label = (
                f"measure GROUP {measurement.group_id!r}" if measurement.group_id
                else f"measurement of {', '.join(measurement.values()) or '(no value)'}"
            )
            for problem in measurement.problems():
                findings.setdefault(label, []).append(problem)
        for label, problem in getattr(self, "measure_group_problems", None) or []:
            findings.setdefault(label, []).append(problem)
        # Old-style pairing only: with declared measurements the pairing is theirs, and
        # one photcal group may calibrate several values (ticket "Proposed annotation").
        if not self.measurements or self.measurements_from == "photcal_groups":
            for column, message in crowded_groups(self).items():
                findings.setdefault(column, []).append(message)
        corrections = getattr(self, "unit_corrections", None) or []
        if corrections:
            from volightcurve.unit_correction import unit_correction_sentence

            for change in corrections:
                label = change.get("name") or change.get("ID")
                if change["element"] == "FIELD":
                    keys = [label]
                else:
                    keys = [
                        column for column, photdms in self.calibrations.items()
                        if change.get("group") is not None
                        and any(getattr(photdm, "source_group_id", None) == change["group"] for photdm in photdms)
                    ] or [f"PARAM {label}"]
                for key in keys:
                    findings.setdefault(key, []).append(unit_correction_sentence(change))
        return findings

    def time_problems(self) -> list[str]:
        """Lists what is missing in the time description. Never raises on data.

        Offsets (values below the absolute-JD threshold) need a declared time origin to
        become absolute Julian Dates. The time scale and the reference position are
        reported when they are not declared, and when they are declared ``UNKNOWN`` (the
        times then cannot be converted or corrected).

        Returns:
            list[str]: Empty when the time description is complete; otherwise one sentence
                per missing or UNKNOWN item.
        """
        from volightcurve.time_reference import TIME_OFFSET_ABSOLUTE_JD_THRESHOLD

        problems: list[str] = []
        time_cols = self.get_time_colnames()
        if not time_cols:
            problems.append("No observation time column was found.")
        timesys = self.timesys
        if timesys.timeorigin is None:
            has_offsets = False
            for name in time_cols:
                values = np.asarray(self.table[name], dtype=float)
                finite = values[np.isfinite(values)]
                if finite.size and float(np.min(finite)) < TIME_OFFSET_ABSOLUTE_JD_THRESHOLD:
                    has_offsets = True
            if has_offsets:
                problems.append(
                    "The time origin (TIMESYS timeorigin) is not declared, so time "
                    "offsets cannot be converted to absolute Julian Date "
                    "(get_observation_times needs it)."
                )
        if timesys.timescale is None:
            problems.append("The time scale (TIMESYS timescale) is not declared.")
        elif str(timesys.timescale).strip().upper() == IVOA_UNKNOWN_TIMESCALE:
            problems.append(
                "The time scale is declared UNKNOWN: times are read with Astropy scale 'local' "
                "and cannot be converted to another time scale."
            )
        if timesys.refposition is None:
            problems.append("The time reference position (TIMESYS refposition) is not declared.")
        elif str(timesys.refposition).strip().upper() == IVOA_UNKNOWN_REFPOSITION:
            problems.append(
                "The time reference position is declared UNKNOWN: times cannot be corrected to "
                "another reference position (for example barycentric)."
            )
        return problems

    def add_flux_column_from_mag(self, mag_col_name, new_col_name=None):
        """Generates and adds a new flux column converted from the specified magnitude column.

        Uses the ``PhotCal`` of the column. Nothing is filled in: a missing or unusable
        calibration raises. Ask ``conversion_problems`` first to learn what is missing.
        The new column gets the same calibration and joins the measurement of the source
        column (see ``_add_derived_value``).

        Args:
            mag_col_name (str): The name of the source magnitude column in the table.
            new_col_name (str, optional): The name for the newly created flux column.
                Defaults to None (which yields 'flux_from_<mag_col_name>').

        Returns:
            str: The name of the newly added flux column.

        Raises:
            PhotCalError: When the column has no calibration, or the zero points or units
                cannot support the conversion.
        """
        colname_out = new_col_name or f"flux_from_{mag_col_name}"
        problems = self.conversion_problems(mag_col_name)
        if problems:
            raise PhotCalError(problems)
        photdm = self.calibration_of(mag_col_name)
        flux = photdm.photcal.mag_to_flux(self.table[mag_col_name])

        # Physical equivalence: flux density is power/area/frequency (or wavelength).
        ucd = 'phot.flux'
        if hasattr(flux, 'unit') and flux.unit is not None:
            u_flux_nu = u.W / (u.m ** 2 * u.Hz)
            u_flux_lam = u.W / (u.m ** 2 * u.m)
            if any(flux.unit.is_equivalent(ref_unit) for ref_unit in (u_flux_nu, u_flux_lam)):
                ucd = 'phot.flux.density'

        self.table[colname_out] = flux
        self.table[colname_out].info.meta = {'ucd': ucd}
        self.calibrations[colname_out] = [photdm]
        self._add_derived_value(mag_col_name, colname_out, ucd)
        return colname_out

    def add_mag_column_from_flux(self, flux_col_name, new_col_name=None):
        """Generates and adds a new magnitude column converted from the specified flux column.

        Uses the ``PhotCal`` of the column. Nothing is filled in: a missing or unusable
        calibration raises. Ask ``conversion_problems`` first to learn what is missing.
        The new column gets the same calibration and joins the measurement of the source
        column (see ``_add_derived_value``).

        Args:
            flux_col_name (str): The name of the source flux column in the table.
            new_col_name (str, optional): The name for the newly created magnitude column.
                Defaults to None (which yields 'mag_from_<flux_col_name>').

        Returns:
            str: The name of the newly added magnitude column.

        Raises:
            PhotCalError: When the column has no calibration, or the zero points or units
                cannot support the conversion.
        """
        colname_out = new_col_name or f"mag_from_{flux_col_name}"
        problems = self.conversion_problems(flux_col_name)
        if problems:
            raise PhotCalError(problems)
        photdm = self.calibration_of(flux_col_name)
        mag = photdm.photcal.flux_to_mag(self.table[flux_col_name])
        self.table[colname_out] = mag
        self.table[colname_out].info.meta = {'ucd': 'phot.mag'}
        self.calibrations[colname_out] = [photdm]
        self._add_derived_value(flux_col_name, colname_out, 'phot.mag')
        return colname_out

    def _add_derived_value(self, source: str, column: str, ucd: str) -> None:
        """Adds a column converted from ``source`` to the measurements.

        The converted column is the same value as ``source``, so it joins the
        measurement of ``source`` (proposal 3.2: one value, given as a flux and as a
        magnitude). When that measurement already has a member of the same role, the
        column gets its own measurement with the time members of ``source``. A source
        that is the value of no measurement changes nothing. No error is added: the
        converted column has no error column.

        Args:
            source (str): The column converted from.
            column (str): The new column.
            ucd (str): Role UCD of the new column.
        """
        from dataclasses import replace

        from volightcurve.measurement import TIME, role_of_ucd

        role = role_of_ucd(ucd)
        for index, measurement in enumerate(self.measurements):
            if source not in measurement.values():
                continue
            if not measurement.columns(role):
                self.measurements[index] = replace(
                    measurement, members={**measurement.members, column: ucd}
                )
            else:
                times = {name: measurement.members[name] for name in measurement.columns(TIME)}
                self.measurements.append(Measurement({column: ucd, **times}))
            return

    def derive_mag_error(self, mag_col_name):
        """Derives the uncertainty of a magnitude column from its own calibration group.

        For a file that gives a magnitude but no magnitude error, the error is derived
        from the columns of the same PHOTCAL group as the magnitude (the columns
        sharing its ``PhotDM``). Without checking one source against another:

        1. a signal-to-noise column, through the zero point's ``snr_to_mag_err``. A
           provider that gives one (Gaia DR4 ``g_flux_over_error``) hints with it how
           magnitude errors are meant to be computed. It is recognised by UCD, never
           by name: the first UCD word is ``stat.snr``, the column is in the
           magnitude's calibration group, and it has no unit or a dimensionless one;
        2. otherwise a flux column and its flux error column, through the zero
           point's ``flux_err_to_mag_err``.

        When the file has ``measure`` groups (proposal 3.2), the sources come from
        the measure group whose value is the magnitude instead: a flux value of that
        group is the same measurement given as a flux (proposal 3.2), and its error
        is carried over (proposal 3.5, "Derive a missing magnitude error"). There the
        flux's own error comes first and its signal-to-noise ratio is used only when
        the flux has no error ("or 1.0857 / SNR when only the ratio is given"). The
        magnitude's calibration group gives the zero point's scale, as before.

        The zero point's scale decides the formula (Pogson today; an asinh scale
        refuses). The table is not changed: the caller decides what to do with the
        returned column. Its description says how it was derived and where the
        first-order formula fails.

        Args:
            mag_col_name (str): Magnitude column name.

        Returns:
            astropy.table.Column: ``<mag_col_name>_error``, in mag, with UCD
                ``stat.error;`` followed by the magnitude's UCD. Missing inputs, a flux
                or ratio of zero or less give NaN.

        Raises:
            ValueError: When the column is not a magnitude column, has no calibration
                group, the group has no usable source, the source is ambiguous, or the
                signal-to-noise column has a unit.
            NotImplementedError: When the zero point's scale cannot derive it.
        """
        from astropy.table import Column

        from volightcurve.columns import _column_ucd

        if mag_col_name not in self.table.colnames or not is_mag_column(self.table, mag_col_name):
            raise ValueError(f"{mag_col_name!r} is not a magnitude column.")
        photdm = self.calibration_of(mag_col_name)
        if photdm is None or photdm.photcal is None:
            raise ValueError(
                f"{mag_col_name!r} has no calibration group, so no column is known to "
                "belong to it."
            )
        def values(name):
            column = self.table[name]
            data = np.ma.filled(np.ma.asarray(column, dtype=float), np.nan)
            return data * column.unit if column.unit is not None else data

        def check_snr_unit(snr):
            unit = self.table[snr].unit
            if unit is not None and not (
                unit.is_equivalent(u.dimensionless_unscaled)
                and unit.to(u.dimensionless_unscaled) == 1.0
            ):
                raise ValueError(
                    f"{snr!r} is marked as a signal-to-noise ratio (UCD stat.snr) but has "
                    f"the unit {unit}; a signal-to-noise ratio has none."
                )

        zero_point = photdm.photcal.zero_point
        if getattr(self, "measurements_from", None) == "measure_groups":
            sigma, source = self._mag_error_from_measure_group(
                mag_col_name, zero_point, values, check_snr_unit
            )
            return self._derived_mag_error_column(mag_col_name, zero_point, sigma, source)

        group = self.columns_in_group(mag_col_name)
        fluxes = [name for name in self.get_flux_colnames() if name in group]
        flux_errors = [name for name in self.get_flux_error_colnames() if name in group]
        snrs = [
            name
            for name in group
            if is_snr_column(self.table, name)
        ]

        if snrs:
            if len(snrs) > 1:
                raise ValueError(
                    f"The calibration group of {mag_col_name!r} has several "
                    f"signal-to-noise columns ({snrs}), so the source is ambiguous."
                )
            snr = snrs[0]
            check_snr_unit(snr)
            sigma = zero_point.snr_to_mag_err(values(snr))
            source = (
                f"from {snr} (the signal-to-noise ratio of the same calibration group): "
                f"2.5/ln(10) / {snr}"
            )
        elif flux_errors and fluxes:
            if len(fluxes) > 1 or len(flux_errors) > 1:
                raise ValueError(
                    f"The calibration group of {mag_col_name!r} has several flux or flux "
                    f"error columns ({fluxes + flux_errors}), so the source is ambiguous."
                )
            flux, flux_error = fluxes[0], flux_errors[0]
            sigma = zero_point.flux_err_to_mag_err(values(flux), values(flux_error))
            source = (
                f"from {flux_error} and {flux} (the flux and flux error of the same "
                f"calibration group): 2.5/ln(10) * {flux_error} / {flux}"
            )
        else:
            raise ValueError(
                f"The calibration group of {mag_col_name!r} has no signal-to-noise column "
                "and no flux error with its flux, so no magnitude error can be derived."
            )
        return self._derived_mag_error_column(mag_col_name, zero_point, sigma, source)

    def _mag_error_from_measure_group(self, mag_col_name, zero_point, values, check_snr_unit):
        """Finds the source of a magnitude error in the magnitude's measure group.

        Proposal 3.5, "Derive a missing magnitude error": the flux value of the same
        group is the same measurement, so its error is carried over; its
        signal-to-noise ratio only when the flux has no error. An error or ratio
        belongs to a member by its UCD (proposal 3.2, ``Measurement.owner_of``).

        Returns:
            tuple: ``(sigma, source)``, the error as a Quantity in mag and the
                sentence naming its source.

        Raises:
            ValueError: When the magnitude is the value of no or several measure
                groups, the group has no flux value, or the flux has neither one
                error nor one signal-to-noise ratio.
        """
        from volightcurve.measurement import ERROR, FLUX, SNR

        found = [m for m in self.measurements if mag_col_name in m.columns("mag")]
        if len(found) != 1:
            raise ValueError(
                f"{mag_col_name!r} is the magnitude of {len(found)} measure groups; "
                "a magnitude error is derived only within its one measure group."
            )
        measurement = found[0]
        fluxes = measurement.columns(FLUX)
        if len(fluxes) != 1:
            raise ValueError(
                f"The measure group of {mag_col_name!r} has no flux value, so no "
                "magnitude error can be derived."
            )
        flux = fluxes[0]
        errors = [n for n in measurement.columns(ERROR) if measurement.owner_of(n) == flux]
        snrs = [n for n in measurement.columns(SNR) if measurement.owner_of(n) == flux]
        if len(errors) > 1 or len(snrs) > 1:
            raise ValueError(
                f"The flux {flux!r} in the measure group of {mag_col_name!r} has several "
                f"errors or signal-to-noise ratios ({errors + snrs}), so the source is ambiguous."
            )
        if errors:
            error = errors[0]
            sigma = zero_point.flux_err_to_mag_err(values(flux), values(error))
            return sigma, (
                f"from {error} and {flux} (the flux error and the flux of the same "
                f"measure group): 2.5/ln(10) * {error} / {flux}"
            )
        if snrs:
            snr = snrs[0]
            check_snr_unit(snr)
            sigma = zero_point.snr_to_mag_err(values(snr))
            return sigma, (
                f"from {snr} (the signal-to-noise ratio of {flux}, in the same measure "
                f"group): 2.5/ln(10) / {snr}"
            )
        raise ValueError(
            f"The flux {flux!r} in the measure group of {mag_col_name!r} has no error and "
            "no signal-to-noise ratio, so no magnitude error can be derived."
        )

    def _derived_mag_error_column(self, mag_col_name, zero_point, sigma, source):
        """Builds the derived magnitude error column (see ``derive_mag_error``)."""
        from astropy.table import Column

        from volightcurve.columns import _column_ucd

        mag_ucd = _column_ucd(self.table, mag_col_name) or "phot.mag"
        description = (
            f"Uncertainty of {mag_col_name}, derived by volightcurve {source}. "
            f"First-order error propagation for the scale of the zero point "
            f"({zero_point.dmtype}). It holds for small relative flux errors (high "
            "signal-to-noise ratio). At low signal-to-noise the magnitude interval is "
            "asymmetric (at SNR 10: +0.114 and -0.103 mag around the 0.109 mag given "
            "here), and at SNR of a few or less the value means little. A flux or "
            "ratio of zero or less gives no value."
        )
        return Column(
            data=np.asarray(sigma.to_value(u.mag), dtype=float),
            name=f"{mag_col_name}_error",
            unit=u.mag,
            description=description,
            meta={"ucd": f"stat.error;{mag_ucd}"},
        )

    def get_observation_times(self, column=None):
        """Returns the observation times of a time column as an Astropy ``Time``.

        The only supported way to obtain absolute times from a product. The column holds
        offsets from the declared ``TIMESYS`` time origin, so the origin is added here. The
        source (TESS, Gaia, ZTF, ...) never decides a shift: only the declared time origin and
        time scale do, whatever the archive's native convention. A value at or above
        ``TIME_OFFSET_ABSOLUTE_JD_THRESHOLD`` is taken as a full Julian Date, as on ingest.
        Origin and values are kept in two parts, so no precision is lost.

        The reference position (``BARYCENTER``, ``HELIOCENTER``, ...) is not part of an
        Astropy ``Time``; read it from ``self.timesys.refposition`` and report it.

        Args:
            column (str, optional): Time column name. Defaults to the first column found by
                ``get_time_colnames``.

        A declared time scale ``UNKNOWN`` (IVOA vocabulary) gives Astropy scale ``local``:
        such times can be plotted, subtracted and folded, but not converted to another scale.

        Returns:
            astropy.time.Time: Times in the declared time scale, ``format="jd"``. A
                non-finite value stays non-finite.

        Raises:
            ValueError: When there is no time column, the time origin is not declared for an
                offset, the time scale is not declared, or it is neither an Astropy time scale
                nor ``UNKNOWN``.
        """
        name, timesys = self._time_column_and_system(column)
        return _time_from_offsets(np.asarray(self.table[name], dtype=float), timesys)

    def _time_column_and_system(self, column=None):
        """Resolves a time column and the ``TIMESYS`` that governs it.

        Args:
            column (str, optional): Time column name. Defaults to the first time column.

        Returns:
            tuple[str, TimeSys]: Column name and its time system.

        Raises:
            ValueError: When there is no time column, ``column`` is not one, or its
                ``TIMESYS`` reference is unknown or ambiguous.
        """
        from volightcurve.time_reference import resolve_observation_timesys

        time_cols = self.get_time_colnames()
        if not time_cols:
            raise ValueError("No observation time column (UCD time.epoch) was found.")
        name = time_cols[0] if column is None else column
        if name not in time_cols:
            raise ValueError(f"{name!r} is not a time column; time columns: {time_cols}.")
        ref_id = (self.field_timesys_ref or {}).get(name)
        if ref_id:
            timesys = self.timesys_by_id.get(ref_id)
            if timesys is None:
                raise ValueError(f"Time column {name!r} references unknown TIMESYS {ref_id!r}.")
        else:
            timesys = resolve_observation_timesys(self)
        return name, timesys

    def get_observation_jd(self, column=None):
        """Returns the observation times as absolute Julian Dates, plain floats.

        The declared ``TIMESYS`` time origin is added to the column offsets, nothing else
        (the source never decides a shift). No time scale is needed for the number; the scale
        is in ``timesys.timescale`` and ``time_problems()`` reports it when it is missing. A
        float64 Julian Date resolves about 40 microseconds; use ``get_observation_times`` when
        that matters.

        Args:
            column (str, optional): Time column name. Defaults to the first time column.

        Returns:
            numpy.ndarray: Julian Dates, float64.

        Raises:
            ValueError: When there is no time column, or the time origin is not declared for
                an offset.
        """
        name, timesys = self._time_column_and_system(column)
        return _jd_from_offsets(self.table[name], timesys)

    def get_observation_mjd(self, column=None):
        """Returns the observation times as Modified Julian Dates, plain floats.

        The declared ``TIMESYS`` time origin is added to the column offsets, nothing else
        (the source never decides a shift); then ``JD_TO_MJD`` is subtracted. No time scale is
        needed for the number; see ``timesys.timescale`` and ``time_problems()``.

        Args:
            column (str, optional): Time column name. Defaults to the first time column.

        Returns:
            numpy.ndarray: Modified Julian Dates, float64.

        Raises:
            ValueError: As ``get_observation_jd``.
        """
        from volightcurve.time_reference import JD_TO_MJD

        return self.get_observation_jd(column) - JD_TO_MJD

    def _epoch_and_system(self):
        """Returns the raw folding epoch and the ``TIMESYS`` that governs it.

        Returns:
            tuple[float, TimeSys] or None: ``None`` when the product declares no epoch.

        Raises:
            ValueError: When the time system of the epoch is ambiguous or unknown.
        """
        from volightcurve.time_reference import resolve_timesys_for_table_param

        raw = self.table.meta.get("epoch")
        if raw is None:
            return None
        return float(raw), resolve_timesys_for_table_param(self, "epoch")

    def get_epoch_time(self):
        """Returns the folding epoch of the product as an Astropy ``Time``, or ``None``.

        The epoch is the table PARAM ``epoch`` (``table.meta["epoch"]``). Like a time column
        it is an offset from the declared ``TIMESYS`` time origin (the PARAM's own ``ref``,
        else the system of the time column); the declared origin is added, nothing else. The
        source of the data never decides a shift. A value at or above
        ``TIME_OFFSET_ABSOLUTE_JD_THRESHOLD`` is taken as a full Julian Date.

        Returns:
            astropy.time.Time or None: Scalar epoch in the declared time scale, ``None``
                when the product declares no epoch.

        Raises:
            ValueError: When the time system of the epoch is ambiguous or unknown, its time
                scale is not declared, or its time origin is not declared for an offset.
        """
        found = self._epoch_and_system()
        if found is None:
            return None
        raw, timesys = found
        return _time_from_offsets(np.asarray(raw), timesys)

    def get_epoch_jd(self):
        """Returns the folding epoch as an absolute Julian Date, or ``None``.

        The declared time origin is added, nothing else. No time scale is needed for the
        number (see ``timesys.timescale`` and ``time_problems()``).

        Returns:
            float or None: Julian Date; ``None`` when the product declares no epoch.

        Raises:
            ValueError: When the time system of the epoch is ambiguous or unknown, or its
                time origin is not declared for an offset.
        """
        found = self._epoch_and_system()
        if found is None:
            return None
        raw, timesys = found
        return float(_jd_from_offsets(np.asarray(raw), timesys))

    def get_epoch_mjd(self):
        """Returns the folding epoch as an absolute Modified Julian Date, or ``None``.

        The declared time origin is added, nothing else; then ``JD_TO_MJD`` is subtracted. No
        time scale is needed for the number.

        Returns:
            float or None: Modified Julian Date; ``None`` when the product declares no epoch.

        Raises:
            ValueError: As ``get_epoch_jd``.
        """
        from volightcurve.time_reference import JD_TO_MJD

        jd = self.get_epoch_jd()
        return None if jd is None else jd - JD_TO_MJD

    def get_time_colnames(self):
        """Retrieves list of table column names containing time data.

        Returns:
            list of str: Column names associated with time coordinate standards.
        """
        return get_time_colnames(self.table)

    def get_mag_colnames(self):
        """Retrieves list of table column names containing primary magnitudes.

        Returns:
            list of str: Column names containing magnitude data.
        """
        return get_mag_colnames(self.table)

    def get_flux_colnames(self):
        """Retrieves list of table column names containing primary fluxes.

        Returns:
            list of str: Column names containing flux data.
        """
        return get_flux_colnames(self.table)

    def get_mag_error_colnames(self):
        """Retrieves list of table column names containing magnitude statistical errors.

        Returns:
            list of str: Column names representing statistical errors on magnitudes.
        """
        return get_error_colnames(self.table, base_ucd='phot.mag')

    def get_flux_error_colnames(self):
        """Retrieves list of table column names containing flux statistical errors.

        Returns:
            list of str: Column names representing statistical errors on fluxes.
        """
        return get_error_colnames(self.table, base_ucd='phot.flux')

    def columns_in_group(self, column: str) -> list[str]:
        """Lists the columns in the photcal group of a column, itself included.

        Args:
            column (str): Column name.

        Returns:
            list[str]: Column names in table order; empty when the column is in no group.
        """
        return columns_in_group(self, column)

    def error_link(self, column: str) -> ColumnLink:
        """Finds the error column of a flux or magnitude column (``docs/conventions.md``).

        Args:
            column (str): Flux or magnitude column name.

        Returns:
            ColumnLink: The error column, or why none is known.
        """
        return error_link(self, column)

    def time_link(self, column: str) -> ColumnLink:
        """Finds the time column of a flux or magnitude column (``docs/conventions.md``).

        Args:
            column (str): Flux or magnitude column name.

        Returns:
            ColumnLink: The time column, or why none is known.
        """
        return time_link(self, column)

    def get_label_colnames(self):
        """Returns the designated per-epoch label column, if any.

        Returns:
            list of str: Zero or one column name. See ``get_label_colnames``.
        """
        return get_label_colnames(self.table)

    def list_label_candidates(self):
        """Lists every column that may serve as the per-epoch label.

        Returns:
            list of str: Candidate column names in table order; the first is the
                default label. See ``list_label_candidates``.
        """
        return list_label_candidates(self.table)

    def write_votable(
        self,
        output_stream_or_path,
        table_name: str,
        refposition: str | None = None,
        timescale: str | None = None,
        timeorigin: float | None = None,
        votable_description: str | None = None,
        creator: str | None = None,
        table_description: str | None = None,
        ra: float | None = None,
        dec: float | None = None,
        period: float | None = None,
        epoch: float | None = None,
        binary: bool = True,
        coosys_id: str = "system",
        coosys_system: str | None = None,
        coosys_epoch: float | str | None = None,
        publication_id: str | None = None,
    ):
        """Writes this lightcurve to a compliant IVOA VOTable XML file.

        Time system, calibration and measurements come from this instance
        (``timesys``, ``calibrations`` and ``measurements``). ``refposition``, ``timescale``
        and ``timeorigin`` override the instance values when given. Refer to
        `write_vo_lightcurve` for detailed argument descriptions.
        """
        if refposition is None:
            refposition = self.timesys.refposition
        if timescale is None:
            timescale = self.timesys.timescale
        if timeorigin is None:
            timeorigin = self.timesys.timeorigin
        write_kwargs = dict(
            output_stream_or_path=output_stream_or_path,
            table_data=self.table,
            table_name=table_name,
            refposition=refposition,
            timescale=timescale,
            timeorigin=timeorigin,
            votable_description=votable_description,
            creator=creator,
            table_description=table_description,
            ra=ra,
            dec=dec,
            period=period,
            epoch=epoch,
            binary=binary,
        )
        write_kwargs["calibrations"] = self.calibrations
        write_kwargs["measurements"] = self.measurements
        if self.coosys is not None:
            write_kwargs.update(
                coosys_id=self.coosys.coosys_id,
                coosys_system=self.coosys.system,
                coosys_epoch=self.coosys.epoch,
            )
        elif coosys_system is not None:
            write_kwargs.update(
                coosys_id=coosys_id,
                coosys_system=coosys_system,
                coosys_epoch=coosys_epoch,
            )
        if publication_id is not None:
            write_kwargs["publication_id"] = publication_id
        return write_vo_lightcurve(**write_kwargs)


def main():
    """Main execution block to test and demonstrate ingestion and conversion functionality."""
    for filename in [
        # 'data/lc_tess_HD182144_TIC_406949643_sector__40_author__SPOC_methods__pdcsap.vot',
        'data/lc_tess_HD182144_TIC_406949643_sector__40_author__SPOC_methods__pdcsap.ecsv'
        # 'data/OGLE-SMC-CEP-0325-I.vot',
        # 'data/6009363278148078848-G.vot',
        # 'data/AY_Lac-R.vot',
        # 'data/g2_jk.vot',
        # 'data/my_g3.vot',
        # 'data/ASas19pm.dat'
    ]:
        logger.info('Ingesting %s', filename)
        lc = VOLightCurve(file_path=filename)
        print_col_ucd(lc)
        logger.info('%s', lc.calibrations)
        logger.info('%s', lc.timesys)
        logger.info('time columns: %s', get_time_colnames(lc))
        logger.info('flux columns: %s', get_flux_colnames(lc))
        logger.info('mag columns: %s', get_mag_colnames(lc))

        logger.info('%s', lc[0])
        logger.info('All flux columns. Convert into magnitudes')
        for colname in lc.get_flux_colnames():
            out_colname = f'magnitude_from_{colname}'
            logger.info('flux:%s --> mag:%s', colname, out_colname)
            lc.add_mag_column_from_flux(colname, out_colname)
            logger.info('%s', lc[out_colname, colname][0])
        logger.info('All magnitude columns. Convert into flux')
        for colname in lc.get_mag_colnames():
            out_colname = f'flux_from_{colname}'
            logger.info('mag:%s --> flux:%s', colname, out_colname)
            lc.add_flux_column_from_mag(colname, out_colname)
            logger.info('%s', lc[out_colname, colname][0])


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()


_MOVED_TO_INTERPRETATION = frozenset(
    {
        "_promote_to_vo_standards",
        "_pickup_jd0_from_table",
        "_pickup_period_from_table",
        "_pickup_epoch_from_table",
        "_pickup_filter_from_table",
        "_DAT_METADATA_COMMENT",
        "_is_dat_metadata_comment_line",
        "_recover_lc_colnames",
        "apply_non_votable_heuristics",
        "_mag0_declared_in_comments",
        "assign_label_column_ucd",
        "guess_label_colnames",
        "is_magnitude_phot_column",
    }
)


_MOVED_TO_SPLIT_MODULES = {
    "volightcurve.model": (
        "PhotometryFilter", "PhotCal", "PhotDM", "CooSys", "TimeSys",
    ),
    "volightcurve.votable_reader": (
        "_apply_gavo_votable_metadata",
        "_link_photdm_field_refs", "_declared_float", "_declared_text",
        "extract_photdm", "_list_votable_table_ids", "_read_votable_payload",
        "_clean_text", "_declared_infos", "_gavo_votable_metadata_tree",
        "_gavo_votable_tree_from_source", "extract_timesys", "extract_coosys",
    ),
    "volightcurve.columns": (
        "find_columns_by_ucd", "get_time_colnames", "DEFAULT_TIME_EPOCH_UCD",
        "NON_MEASUREMENT_UCD_WORDS", "is_measurement_ucd", "get_mag_colnames",
        "get_flux_colnames", "is_mag_column", "is_flux_column",
        "LABEL_UCD_FRAGMENTS", "DEFAULT_LABEL_UCD", "_column_ucd",
        "column_main_role", "_is_per_row_stamp", "get_label_colnames",
        "list_label_candidates",
        "get_error_colnames",
        "assign_photometry_column_semantics", "print_col_ucd",
    ),
    "volightcurve.votable_writer": (
        "_unit_text_for_check", "_force_vounits_on_wire",
        "_repair_votable_xml_char_param_ampersands", "_photcal_params_from_photdm",
        "_append_photcal_group", "write_vo_lightcurve",
    ),
}
_MOVED_LOOKUP = {
    name: module for module, names in _MOVED_TO_SPLIT_MODULES.items() for name in names
}


def __getattr__(name):
    """Serves names moved to the split modules (compatibility, one release).

    Names moved to ``volightcurve.interpretation`` and to ``volightcurve.model``,
    ``votable_reader``, ``columns`` and ``votable_writer`` stay importable from here.

    Args:
        name (str): Attribute requested from this module.

    Returns:
        object: The moved function, class or constant.

    Raises:
        AttributeError: When ``name`` was not moved.
    """
    import importlib

    if name in _MOVED_TO_INTERPRETATION:
        return getattr(importlib.import_module("volightcurve.interpretation"), name)
    if name in _MOVED_LOOKUP:
        return getattr(importlib.import_module(_MOVED_LOOKUP[name]), name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
