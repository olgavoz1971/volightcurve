"""VOTable writer: ``write_vo_lightcurve`` and its helpers."""

import io
import logging
import re
from decimal import Decimal

import astropy.units as u
from astropy.table import Table

from volightcurve.vo_unit_codec import (
    parse_unit_text,
    quoted_vounit_text,
    quoted_vounit_text_from_text,
    rewrite_astropy_empty_unit_attributes,
    to_internal,
    to_wire,
)

from volightcurve.columns import DEFAULT_TIME_EPOCH_UCD, is_measurement_ucd, is_snr_ucd
from volightcurve.model import PhotDM

logger = logging.getLogger(__name__)


EPHEMERIS_DESCRIPTIONS = {
    "period": "Period of the variable star",
    "epoch": "Epoch of the ephemeris: phase zero together with the period",
}


def _origin_text(origin) -> str:
    """The time origin in words, for example ``JD − 2400000.5``."""
    value = Decimal(repr(float(origin)))
    return "full Julian Date" if value == 0 else f"JD − {value}"


def ephemeris_description(
    name: str, note: str | None = None, *, table_time: bool = True, origin=None
) -> str:
    """Description of the ``period`` or ``epoch`` PARAM, with where the value comes from.

    Args:
        name (str): ``period`` or ``epoch``.
        note (str, optional): Origin of the value, for example a catalogue and the date.
        table_time (bool): For the epoch: it is in the time system of the table.
        origin (float, optional): For an epoch not in the time system of the table: the
            time origin of the time column, which was subtracted from it.

    Returns:
        str: The description.
    """
    text = EPHEMERIS_DESCRIPTIONS[name]
    if name == "epoch" and table_time:
        text += ", in the time system of the table"
    elif name == "epoch" and origin is not None:
        text += (
            f", counted from the same origin as the time column ({_origin_text(origin)}); "
            "time scale and reference position as given by the source, not converted"
        )
    return f"{text}. {note.strip()}" if note and note.strip() else text


def _unit_text_for_check(unit) -> str:
    """Returns the text of an Astropy unit as it would appear on the VOTable wire.

    Args:
        unit (astropy.units.UnitBase): Unit of a table column.

    Returns:
        str: ``1`` for dimensionless, the raw text for an unrecognised unit, the VOUnits
            form otherwise (the plain text when Astropy cannot express it in VOUnits).
    """
    if isinstance(unit, u.UnrecognizedUnit):
        return str(unit)
    if unit == u.dimensionless_unscaled:
        return "1"
    try:
        return unit.to_string("vounit")
    except (ValueError, u.UnitsError):
        return str(unit)


def _drop_made_up_ids(vot_file, given_ids=()) -> None:
    """Removes the IDs of PARAMs and INFOs that nothing needs.

    Astropy makes an ``ID`` from the ``name`` when none is given. The PARAMs of two photcal
    groups have the same names, so their IDs repeat, and XML does not allow that. A PARAM or
    an INFO is found by its name, utype or UCD; its ID is needed only for a reference.

    An ID stays when something in the file refers to it (a ``PARAMref`` or any ``ref``
    attribute, also in a MIVOT annotation), or when the caller gave it. A FIELD, GROUP,
    TIMESYS or COOSYS always keeps its ID, and a PARAM with the same one loses its own: the
    reference means the first kind.

    Args:
        vot_file (astropy.io.votable.tree.VOTableFile): File about to be serialised.
        given_ids (iterable, optional): IDs of INFOs given by the caller.
    """
    from astropy.io.votable.tree import Info, Param

    # Astropy's own iterators leave out the groups that stand directly in a RESOURCE.
    elements = []
    waiting = [vot_file]
    while waiting:
        element = waiting.pop(0)
        elements.append(element)
        for children in ("coordinate_systems", "time_systems", "infos", "params", "fields", "groups",
                         "entries", "tables", "resources"):
            waiting.extend(getattr(element, children, None) or [])

    optional = [item for item in elements if isinstance(item, (Param, Info))]
    needed = {item.ref for item in elements if getattr(item, "ref", None)} | set(given_ids)
    for item in elements:
        # Astropy keeps a MIVOT annotation as text.
        annotation = getattr(getattr(item, "mivot_block", None), "content", None) or ""
        needed.update(re.findall(r"""\bref\s*=\s*["']([^"']+)["']""", annotation))
    taken = {item.ID for item in elements if not isinstance(item, (Param, Info)) and getattr(item, "ID", None)}
    for item in optional:
        if item.ID in needed and item.ID not in taken:
            taken.add(item.ID)
        else:
            del item.ID


def _force_vounits_on_wire(vot_file) -> None:
    """Makes every FIELD and PARAM unit be written as VOUnits text.

    WORKAROUND for old Astropy. Up to the 6.x/7.x series (6.1.7 here) Astropy writes
    FIELD and PARAM units with its CDS formatter (``count/s`` becomes ``ct.s-1``), with no
    option to change that. Astropy 8.0 and later write VOUnits instead, but they need
    Python 3.11 or newer; the development machine has 3.11, the production server does
    not. Remove this function once the production server can run Astropy 8.0 or later.

    Each recognised unit is therefore replaced
    by an unrecognised-unit object that carries its VOUnits text, which Astropy
    writes as given. Unrecognised units already carry their own text and are kept.

    A unit with a base that VOUnits does not know, such as ``electron``, is written
    with that base quoted (VOUnits 1.1, section 2.11): ``'electron'.s**-1``. This is
    not part of the workaround and stays when it is removed. It applies to unit text
    as well (the zeroPointFlux PARAM carries text), so a column and its zero point
    given as ``electron / s`` and ``electron s-1`` are both written as
    ``'electron'.s**-1``. Astropy writes an unquoted ``electron``, which makes it
    refuse the quoted one for the rest of the process (docs/known_issues.md,
    issue 5). Any other unit that VOUnits cannot express is left to Astropy.
    Dimensionless units are left to ``rewrite_astropy_empty_unit_attributes``.

    Args:
        vot_file (astropy.io.votable.tree.VOTableFile): File about to be serialised.
    """
    for element in vot_file.iter_fields_and_params():
        unit = element.unit
        if unit is None:
            continue
        if isinstance(unit, u.UnrecognizedUnit):
            quoted = quoted_vounit_text_from_text(str(unit))
            if quoted is not None:
                element._unit = u.UnrecognizedUnit(quoted)
            continue
        if unit == u.dimensionless_unscaled:
            continue
        quoted = quoted_vounit_text(unit)
        if quoted is not None:
            element._unit = u.UnrecognizedUnit(quoted)
            continue
        try:
            text = unit.to_string("vounit")
        except (ValueError, u.UnitsError):
            # VOUnits cannot express this unit (for example electron): Astropy writes
            # it as it did before; the unit check reports it on reading.
            continue
        element._unit = u.UnrecognizedUnit(text)


def _repair_votable_xml_char_param_ampersands(payload: bytes) -> bytes:
    """Corrects double-escaped ampersands in astropy VOTable XML char PARAM values.

    Astropy 6.x may serialise ``&`` in char PARAM ``value`` attributes as
    ``&amp;amp;`` instead of ``&amp;``. Archives and VO clients expect a single
    XML escape (e.g. bibcodes containing ``A&A``).

    Args:
        payload (bytes): Raw VOTable XML document bytes.

    Returns:
        bytes: XML with ``&amp;amp;`` normalised to ``&amp;``.
    """
    return payload.replace(b"&amp;amp;", b"&amp;")


def _zero_point_flux_ucd(unit_text) -> str:
    """Gives the UCD of a zero-point flux from its unit (proposal, section 3.3).

    ``phot.flux.density;arith.zp`` for a flux density (equivalent to Jy, or to a flux
    per wavelength); ``phot.flux;arith.zp`` for any other unit (electrons per second,
    maggies, a unit that does not parse).

    Args:
        unit_text (str, optional): Unit text of the zero-point flux.

    Returns:
        str: The UCD.
    """
    try:
        unit = parse_unit_text(unit_text) if unit_text else None
    except Exception:
        unit = None
    if unit is not None and (
        unit.is_equivalent(u.Jy) or unit.is_equivalent(u.erg / u.s / u.cm**2 / u.AA)
    ):
        return "phot.flux.density;arith.zp"
    return "phot.flux;arith.zp"


def _photcal_params_from_photdm(photdm) -> dict:
    """Collects the declared photcal values of one ``PhotDM`` for writing.

    Args:
        photdm (PhotDM): Calibration of one or more columns.

    Returns:
        dict: Keys ``filter_identifier``, ``filter_name``, ``zero_point_flux``,
            ``zero_point_flux_unit`` (internal text or ``None``), ``zero_point_ref_mag``,
            ``zero_point_ref_mag_unit``, ``magnitude_system``, ``effective_wavelength``,
            ``effective_wavelength_unit``, ``description``, ``zero_point_type`` (PhotDM
            word), ``reference_is_default``, ``softening_parameter`` and
            ``photcal_identifier`` (``PhotCal.identifier``); ``None`` for everything not
            declared.
    """
    params = {
        "filter_identifier": None,
        "filter_name": None,
        "zero_point_flux": None,
        "zero_point_flux_unit": None,
        "zero_point_ref_mag": None,
        "zero_point_ref_mag_unit": "mag",
        "magnitude_system": None,
        "effective_wavelength": None,
        "effective_wavelength_unit": "m",
        "description": None,
        "zero_point_type": None,
        "reference_is_default": False,
        "softening_parameter": None,
        "photcal_identifier": None,
    }
    phot_filter = photdm.filter
    if phot_filter is not None:
        params["filter_identifier"] = phot_filter.filter_id or None
        params["filter_name"] = phot_filter.name
        spectral = phot_filter.spectral_location
        if spectral is not None:
            params["effective_wavelength"] = float(getattr(spectral, "value", spectral))
            unit = getattr(spectral, "unit", None)
            if unit is not None:
                params["effective_wavelength_unit"] = str(unit)
    photcal = photdm.photcal
    if photcal is not None:
        if photcal.zp_flux is not None:
            params["zero_point_flux"] = float(getattr(photcal.zp_flux, "value", photcal.zp_flux))
            params["zero_point_flux_unit"] = to_internal(photcal.zero_point._zp_flux_unit_text)
        zero_point = photcal.zero_point
        if photcal.zp_mag is not None:
            params["zero_point_ref_mag"] = float(getattr(photcal.zp_mag, "value", photcal.zp_mag))
            params["zero_point_ref_mag_unit"] = zero_point._zp_mag_unit_text or "mag"
        params["zero_point_type"] = zero_point.type_word
        params["reference_is_default"] = bool(getattr(zero_point, "reference_is_default", False))
        softening = getattr(zero_point, "softening_parameter", None)
        if softening is not None:
            params["softening_parameter"] = float(getattr(softening, "value", softening))
        params["magnitude_system"] = photcal.mag_sys or None
        params["description"] = photcal.description or None
        if photcal.identifier is not None:
            params["photcal_identifier"] = str(photcal.identifier)
    return params


def _one_calibration_per_column(calibrations: dict) -> dict:
    """Checks ``calibrations`` and gives each column its one ``PhotDM``.

    Args:
        calibrations (dict): Column name to a list of ``PhotDM``.

    Returns:
        dict: Column name to ``PhotDM``; columns with an empty list are left out.

    Raises:
        TypeError: When a value is not a list or tuple of ``PhotDM``.
        ValueError: When a column has more than one calibration (not written yet).
    """
    result = {}
    for column, photdms in calibrations.items():
        if not isinstance(photdms, (list, tuple)) or not all(isinstance(p, PhotDM) for p in photdms):
            raise TypeError(
                f"calibrations[{column!r}] must be a list of PhotDM, got {type(photdms).__name__}."
            )
        if len(photdms) > 1:
            raise ValueError(
                f"Column {column!r} has {len(photdms)} calibrations; writing several "
                "calibrations of one column is not implemented yet."
            )
        if photdms:
            result[column] = photdms[0]
    return result


def _photcal_group_specs(
    photdms: dict, phot_field_ids: list[str], error_field_ids: list[str], snr_field_ids: list[str] = ()
) -> list:
    """Groups table columns by the ``PhotDM`` object that describes them.

    Columns mapped to the same object share one group. Photometry columns that are not
    mapped share one empty calibration. Error and signal-to-noise columns that are not mapped
    are left out.

    Args:
        photdms (dict): Column name to ``PhotDM`` (exact names).
        phot_field_ids (list[str]): Flux and magnitude columns in table order.
        error_field_ids (list[str]): Flux and magnitude error columns in table order.
        snr_field_ids (list[str], optional): Signal-to-noise columns in table order.

    Returns:
        list: ``(group_id, params, columns)`` triples in table order.
    """
    groups: dict[int, tuple[object, list[str]]] = {}
    unmapped: list[str] = []
    for name in [*phot_field_ids, *error_field_ids, *snr_field_ids]:
        photdm = photdms.get(name)
        if photdm is None:
            if name in phot_field_ids:
                unmapped.append(name)
            continue
        groups.setdefault(id(photdm), (photdm, []))[1].append(name)
    specs = [
        (f"photcal_{columns[0]}", _photcal_params_from_photdm(photdm), columns)
        for photdm, columns in groups.values()
    ]
    if unmapped:
        empty = _photcal_params_from_photdm(PhotDM())
        specs.append((f"photcal_{unmapped[0]}", empty, unmapped))
    return specs


def _proposed_photcal_group_specs(calibrations: dict, measurements: list, field_names: list[str], table) -> list:
    """Builds the PHOTCAL groups of the proposed annotation: values only, several per column.

    Args:
        calibrations (dict): Column name to a list of ``PhotDM``.
        measurements (list of Measurement): The measurements of the table.
        field_names (list[str]): Column names in table order.
        table: The table being written (for the column UCDs).

    Returns:
        list: ``(group_id, params, columns)`` triples, in the order of the first value
            column of each group.

    Raises:
        TypeError: When a value of ``calibrations`` is not a list of ``PhotDM``.
        ValueError: When a measurement breaks its rules or names a column that is not in
            the table; when a flux or magnitude column (by its UCD) is the value of no
            measurement; when a column that is not a value has a calibration (a PHOTCAL
            group calibrates values, proposal 3.3), unless it is an error, systematic
            error or ratio whose calibrations are all those of its value (then they are
            not written); when a value has no calibration
            with a filter identifier or filter name (ticket, decision D); when a column
            has several calibrations and their ``PhotCal.identifier`` values are missing
            or not all different (ticket, decision C).
    """
    from volightcurve.measurement import FLUX, MAG, OF_VALUE_ROLES, TIME, FLAG, role_of_ucd

    for column, photdms in calibrations.items():
        if not isinstance(photdms, (list, tuple)) or not all(isinstance(p, PhotDM) for p in photdms):
            raise TypeError(
                f"calibrations[{column!r}] must be a list of PhotDM, got {type(photdms).__name__}."
            )
    problems = []
    for measurement in measurements:
        for name in measurement.members:
            if name not in field_names:
                problems.append(f"Measurement member {name!r} is not a column of the table.")
        problems.extend(measurement.problems())
    if problems:
        raise ValueError("Measurements cannot be written: " + " ".join(problems))

    value_roles: dict[str, str] = {}
    for measurement in measurements:
        for name in measurement.values():
            value_roles.setdefault(name, measurement.role(name))
    values = [name for name in field_names if name in value_roles]

    def column_role(name):
        meta = getattr(table[name].info, "meta", None) or {}
        return role_of_ucd(str(meta.get("ucd") or ""))

    undeclared = [name for name in field_names if column_role(name) in (FLUX, MAG) and name not in value_roles]
    if undeclared:
        raise ValueError(
            f"Columns {undeclared} are flux or magnitude columns but the value of no "
            "measurement: declare their measurements (proposal 3.2; ticket, decision on "
            "plugins). The writer builds none by itself."
        )
    def owner_in_a_measurement(name):
        """The value an error, systematic error or ratio belongs to, by its measurement."""
        for measurement in measurements:
            if name in measurement.members and measurement.role(name) in OF_VALUE_ROLES:
                owner = measurement.owner_of(name)
                if owner is not None:
                    return owner
        return None

    for name, photdms in calibrations.items():
        if not photdms or name in value_roles:
            continue
        # An error with the calibrations of its value says nothing new (the Note lists it
        # in the PHOTCAL group): it is not written, since an error is converted through
        # its value (proposal 3.3). Any other calibration of a non-value is refused.
        owner = owner_in_a_measurement(name)
        own = calibrations.get(owner) or [] if owner is not None else []
        if owner is not None and all(any(p is q for q in own) for p in photdms):
            continue
        raise ValueError(
            f"Column {name!r} has a calibration but is the value of no measurement. A "
            "PHOTCAL group calibrates values (proposal 3.3): give calibrations for values "
            "only; an error is converted through its value, and may carry only the "
            "calibrations of that value."
        )

    def has_passband(photdm):
        return bool(photdm.filter_id or photdm.filter_name)

    no_passband = [
        name for name in values if not any(has_passband(p) for p in calibrations.get(name) or [])
    ]
    if no_passband:
        raise ValueError(
            f"Values {no_passband} have no calibration with a filter identifier or a filter "
            "name: photometry needs at least its passband (ticket, decision D)."
        )

    groups: dict[int, tuple[object, list[str]]] = {}
    for name in values:
        for photdm in calibrations.get(name) or []:
            groups.setdefault(id(photdm), (photdm, []))[1].append(name)

    def identifier_of(photdm):
        return getattr(photdm.photcal, "identifier", None) if photdm.photcal is not None else None

    for name in values:
        photdms = calibrations.get(name) or []
        if len(photdms) > 1:
            identifiers = [identifier_of(p) for p in photdms]
            if None in identifiers or len(set(identifiers)) != len(identifiers):
                raise ValueError(
                    f"Column {name!r} has {len(photdms)} calibrations: each needs its own "
                    f"PhotCal.identifier, written as photCalIdentifier (proposal 3.3; ticket, "
                    f"decision C); got {identifiers}."
                )

    specs, used = [], set()
    for photdm, columns in groups.values():
        identifier = identifier_of(photdm)
        # The group ID is ours, not the identifier: PhotDM's suggested identifier syntax
        # (Facility/Subcategory/Band/...) is not an XML ID. Made from the identifier when
        # there is one, so that it does not depend on the order of the calibrations.
        base = f"photcal_{_xml_id_part(identifier)}" if identifier is not None else f"photcal_{columns[0]}"
        group_id = _unique_id(base, used)
        used.add(group_id)
        specs.append((group_id, _photcal_params_from_photdm(photdm), columns))
    return specs


def _xml_id_part(text: str) -> str:
    """Turns free text into characters allowed in an XML ID (others become ``_``)."""
    return re.sub(r"[^A-Za-z0-9._-]", "_", str(text))


def _unique_id(base: str, used: set) -> str:
    """Gives ``base``, or ``base_2``, ``base_3`` ... when it is taken."""
    candidate, number = base, 1
    while candidate in used:
        number += 1
        candidate = f"{base}_{number}"
    return candidate


def _append_measure_groups(vot_file, res, tab, measurements: list) -> None:
    """Adds one ``GROUP name="measure"`` per measurement.

    Each member is listed by a ``FIELDref`` with its role UCD (proposal 3.2).
    """
    from astropy.io.votable.tree import FieldRef, Group

    used = {getattr(g, "ID", None) for g in res.groups}
    ids: dict[int, str] = {}
    for measurement in measurements:
        first = measurement.values()[0]
        ids[id(measurement)] = _unique_id(f"measure_{first}", used)
        used.add(ids[id(measurement)])
    for measurement in measurements:
        group = Group(vot_file, ID=ids[id(measurement)], name="measure")
        if measurement.description:
            group.description = measurement.description
        for name, ucd in measurement.members.items():
            group.entries.append(
                FieldRef(tab, ref=name, ucd=ucd, config={"version_1_2_or_later": True})
            )
        res.groups.append(group)


def _append_photcal_group(vot_file, res, tab, group_id: str, params: dict, columns: list[str]) -> None:
    """Adds one ``GROUP name="PHOTCAL"`` to the resource and lists its columns.

    Only declared values become PARAMs, and the PhotDM defaults the model applied
    (``zeroPointType``, ``referenceMagnitude``), written so that the file explains
    itself; both only when the group has a zero-point flux. A declared
    ``description`` becomes the GROUP's ``DESCRIPTION``. Every column is listed by a
    ``FIELDref`` inside the group; no ``FIELD/@ref`` points to the group (ticket
    "Proposed annotation", decision E).

    Raises:
        ValueError: When an ``Asinh`` zero point has no softening parameter, or a
            ``LinearFlux`` group lists columns of different units.

    Args:
        vot_file: Astropy ``VOTableFile`` being built.
        res: Resource that receives the group.
        tab: Table whose FIELDs are linked.
        group_id (str): ``GROUP/@ID``.
        params (dict): Output of ``_photcal_params_from_photdm``.
        columns (list[str]): Column names described by this calibration.
    """
    from astropy.io.votable.tree import Group, Param, FieldRef

    g = Group(vot_file, ID=group_id, name='PHOTCAL')
    # TimeSeries Note: utype is mandatory, ucd="phot" is recommended for the group.
    g.utype = "PhotDM:PhotCal"
    g.ucd = "phot"
    if params.get("description"):
        g.description = params["description"]

    def add(name, value, datatype, utype, ucd, unit=None, arraysize=None, description=None):
        kwargs = {"name": name, "value": value, "datatype": datatype}
        if arraysize is not None:
            kwargs["arraysize"] = arraysize
        param = Param(vot_file, **kwargs)
        if unit is not None:
            # Keep the declared text; old Astropy (before 8.0, which needs Python 3.11)
            # would re-spell it in CDS on writing. See _force_vounits_on_wire, which
            # does not reach these PARAMs: a base VOUnits does not know is quoted here,
            # as it is on the columns (electron s-1 -> 'electron'.s**-1).
            param._unit = u.UnrecognizedUnit(quoted_vounit_text_from_text(unit) or unit)
        param.utype = utype
        param.ucd = ucd
        if description:
            param.description = description
        g.entries.append(param)

    if params["filter_identifier"]:
        add("filterIdentifier", params["filter_identifier"], "char",
            "photDM:PhotometryFilter.identifier", "meta.id;instr.filter", arraysize="*")
    if params["zero_point_flux"] is not None:
        zp_type = params["zero_point_type"]
        add("zeroPointFlux", float(params["zero_point_flux"]), "double",
            "photDM:PhotCal.zeroPoint.flux.value", _zero_point_flux_ucd(params["zero_point_flux_unit"]),
            unit=to_wire(to_internal(params["zero_point_flux_unit"])))
        add("zeroPointType", zp_type, "char", "photDM:PhotCal.zeroPoint.type", "meta.code",
            arraysize="*")
        if zp_type == "LinearFlux":
            # Proposal 3.3: the reference is a measurement in the unit and with the UCD
            # of the column it calibrates; default 1.
            fields = [f for f in tab.fields if f.name in columns]
            units = {_unit_text_for_check(f.unit) if f.unit is not None else None for f in fields}
            if len(units) > 1:
                raise ValueError(
                    f"The LinearFlux calibration {group_id!r} lists columns of different "
                    f"units ({sorted(str(x) for x in units)}); its reference value has one."
                )
            column_unit = next(iter(units), None)
            ref_value = params["zero_point_ref_mag"]
            ref_unit = params["zero_point_ref_mag_unit"] if ref_value is not None else column_unit
            add("referenceMagnitude", 1.0 if ref_value is None else float(ref_value), "double",
                "photDM:PhotCal.zeroPoint.referenceMagnitude.value",
                (fields[0].ucd if fields and fields[0].ucd else "phot.flux"), unit=ref_unit)
        else:
            add("referenceMagnitude", float(params["zero_point_ref_mag"]), "double",
                "photDM:PhotCal.zeroPoint.referenceMagnitude.value", "phot.mag",
                unit=params["zero_point_ref_mag_unit"])
        if zp_type == "Asinh":
            if params["softening_parameter"] is None:
                raise ValueError(
                    f"The Asinh calibration {group_id!r} has no softening parameter; it "
                    "has no default (proposal, section 3.3)."
                )
            add("softeningParameter", params["softening_parameter"], "double",
                "photDM:AsinhZeroPoint.softeningParameter", "phot.calib", unit="")
    if params.get("photcal_identifier") is not None:
        add("photCalIdentifier", params["photcal_identifier"], "char",
            "photDM:PhotCal.identifier", "meta.id", arraysize="*")
    if params["magnitude_system"]:
        add("magnitudeSystem", str(params["magnitude_system"]), "char",
            "photDM:PhotCal.magnitudeSystem.type", "meta.code", arraysize="*")
    if params["filter_name"] is not None:
        add("filterName", str(params["filter_name"]), "char",
            "photDM:PhotometryFilter.name", "meta.id;instr.filter", arraysize="*",
            description="Human-readable photometric filter name")
    if params["effective_wavelength"] is not None:
        add("effectiveWavelength", float(params["effective_wavelength"]), "double",
            "photDM:PhotometryFilter.spectralLocation.value", "em.wl.effective",
            unit=params["effective_wavelength_unit"])

    for name in columns:
        g.entries.append(
            FieldRef(
                vot_file,
                ref=name,
                utype="adhoc:location",
                config={"version_1_2_or_later": True},
            )
        )
    res.groups.append(g)


def write_vo_lightcurve(
    output_stream_or_path,
    table_data,
    table_name: str,
    filter_identifier: str | None = None,
    refposition: str | None = None,
    timescale: str | None = None,
    timeorigin: float | None = None,
    votable_description: str | None = None,
    creator: str | None = None,
    zero_point_flux: float | None = None,
    zero_point_flux_unit: str | None = None,
    zero_point_ref_mag: float | None = None,
    zero_point_ref_mag_unit: str = "mag",
    magnitude_system: str | None = None,
    effective_wavelength: float | None = None,
    effective_wavelength_unit: str = "m",
    table_description: str | None = None,
    ra: float | None = None,
    dec: float | None = None,
    filter_name: str | None = None,
    period: float | None = None,
    epoch: float | None = None,
    period_note: str | None = None,
    epoch_note: str | None = None,
    epoch_converted: bool = True,
    binary: bool = True,
    coosys_id: str = "system",
    coosys_system: str | None = None,
    coosys_epoch: float | str | None = None,
    publication_id: str | None = None,
    facility_name: str | None = None,
    instrument_name: str | None = None,
    calibrations: dict | None = None,
    infos: list[dict] | None = None,
    table_params: list[dict] | None = None,
    measurements: list | None = None,
):
    """Writes a lightcurve to a compliant IVOA VOTable (v1.4) XML file/stream.

    Nothing is invented: a value that is not given is not written. The photometric
    calibration comes from ``calibrations`` (column name to a list of ``PhotDM``): one
    ``GROUP name="PHOTCAL"`` is written per distinct ``PhotDM`` object, listing every
    column mapped to it (a flux and its error may share one). A ``PhotDM`` with nothing
    declared still gives a group, without value PARAMs. The flat keyword arguments
    (``filter_identifier``, ``zero_point_*``, ``magnitude_system``,
    ``effective_wavelength*``, ``filter_name``) are DEPRECATED: they describe one
    calibration for all photometry columns and are kept for one release. They cannot be
    combined with ``calibrations``.

    Column names are preserved. UCDs already stored on columns are written
    through; this function does not rename fields or drop columns
    (``docs/io_contract.md`` §8). A TIME-role column with no UCD receives
    ``time.epoch``. A non-empty time UCD is not rewritten. ``FIELD/@ref``
    (and the epoch PARAM) point at the ``TIMESYS/@ID`` of the time system
    actually written on this resource, and are omitted if none exists.
    Photometry columns that already carry a photometry UCD are linked from
    the photcal GROUP.

    Args:
        output_stream_or_path (str or file-like object): Path or stream to write the output to.
        table_data (astropy.table.Table or pandas.DataFrame or VOLightCurve):
            The source lightcurve containing timing and photometry.
        table_name (str): Value for the `<TABLE name="...">` attribute (Obligatory).
        filter_identifier (str, optional): DEPRECATED (use ``calibrations``). Value for the
            ``filterIdentifier`` PARAM. Omitted from the photcal GROUP when absent.
        refposition (str, optional): Time reference position (e.g. 'BARYCENTER',
            'HELIOCENTER'). ``None`` when unknown.
        timescale (str, optional): Time scale. ``None`` when unknown.
        timeorigin (float, optional): TIMESYS origin (``JD0`` sense) added to
            time-role columns to obtain absolute Julian Date. ``None`` when unknown;
            then no ``TIMESYS`` is written (a declared ``refposition`` or ``timescale``
            is dropped with a warning). When given and ``refposition`` or ``timescale``
            is ``None``, the IVOA vocabulary term ``UNKNOWN`` is written for it.
        votable_description (str, optional): High-level global description. Defaults to None.
        creator (str, optional): Pipeline or entity creator name. Defaults to None.
        zero_point_flux (float, optional): DEPRECATED (use ``calibrations``). Zero point flux value.
        zero_point_flux_unit (str, optional): DEPRECATED. Internal unit of zeroPointFlux
            (``None`` = dimensionless; written as ``VO_DIMENSIONLESS_WIRE``).
        zero_point_ref_mag (float, optional): DEPRECATED. Reference magnitude zero point.
        zero_point_ref_mag_unit (str, optional): DEPRECATED. Unit of referenceMagnitude.
        magnitude_system (str, optional): DEPRECATED. Type of magnitude system; not written
            when ``None``.
        effective_wavelength (float, optional): DEPRECATED. Effective wavelength value.
        effective_wavelength_unit (str, optional): DEPRECATED. Unit of effectiveWavelength.
        table_description (str, optional): Table block description. Defaults to None.
        infos (list[dict], optional): INFO elements to write on the RESOURCE, each a dict
            with ``name`` and ``value`` and optionally ``ID``, ``ucd``, ``utype``, ``unit``,
            ``xtype``, ``ref`` and ``content``. Written as given, repeated names included.
        ra (float, optional): RA of target in degrees. Defaults to None.
        dec (float, optional): Dec of target in degrees. Defaults to None.
        filter_name (str, optional): DEPRECATED (use ``calibrations``). Human-readable filter
            name written as ``photDM:PhotometryFilter.name`` in the photcal GROUP (and a
            legacy table PARAM ``filter``). Defaults to None.
        period (float, optional): Variability period in days. Defaults to None.
        epoch (float, optional): Epoch of the ephemeris (phase zero, with ``period``), in
            the time system of the table (``timeorigin`` subtracted). Defaults to None.
        period_note (str, optional): Where the period comes from, added to its description.
        epoch_note (str, optional): Where the epoch comes from, added to its description.
        epoch_converted (bool, optional): False when only the time origin was subtracted
            from the epoch, not its time scale or reference position converted: the
            ``epoch`` PARAM then has no ``ref`` and its description says so. Defaults to True.
        binary (bool, optional): If True, encodes table data in BINARY format.
            If False, encodes in TABLEDATA XML format. Defaults to True.
        coosys_id (str, optional): ``COOSYS/@ID`` when writing coordinate metadata.
        coosys_system (str, optional): ``COOSYS/@system`` (e.g. ``ICRS``). When omitted,
            no ``<COOSYS>`` element is written unless supplied via a ``VOLightCurve``.
        coosys_epoch (float or str, optional): ``COOSYS/@epoch`` (proper-motion epoch).
        publication_id (str, optional): Publication bibcode written as TABLE ``bibcode`` PARAM.
        facility_name (str, optional): Observatory or facility name TABLE PARAM; not
            written when ``None`` or empty.
        instrument_name (str, optional): Instrument name TABLE PARAM; not written when
            ``None`` or empty.
        table_params (list[dict], optional): PARAM elements to write on the TABLE, each a dict
            with ``name`` and ``value`` and optionally ``datatype`` (default ``char``),
            ``arraysize`` (default ``*`` for ``char``), ``unit``, ``ucd``, ``utype``, ``ref`` (the
            ``TIMESYS`` ID, for a time value) and ``description``. Written as given and in
            this order, after the standard PARAMs of this function.
        calibrations (dict, optional): Column name to a list of ``PhotDM``. Columns that
            share one ``PhotDM`` object share one PHOTCAL GROUP. Photometry columns that
            are not listed are tied to one shared empty calibration. With
            ``measurements``, a group lists only value columns, and a column may have
            several calibrations (proposal 3.3; each then needs its own
            ``PhotCal.identifier``, written as ``photCalIdentifier``).
            Without ``measurements`` (old layout, until step 2d of the ticket), errors are
            listed in the group and a column has at most one calibration.
        measurements (list of Measurement, optional): The measurements, written as
            ``GROUP name="measure"`` (proposal 3.2). Taken from
            ``table_data.measurements`` when omitted.

    Raises:
        TypeError: When a value of ``calibrations`` is not a list of ``PhotDM``.
        ValueError: When ``calibrations`` is combined with the deprecated flat calibration
            arguments, or when an entry of ``table_params`` has no ``name`` or ``value`` or
            repeats the name of a PARAM already written.
    """
    import astropy.io.votable as vot
    from astropy.io.votable.tree import Param, Info, TimeSys, CooSys as VOTableCooSys
    import pandas as pd

    # Extract astropy Table
    if isinstance(table_data, Table):
        t = table_data.copy()
    elif hasattr(table_data, 'table') and isinstance(table_data.table, Table):
        t = table_data.table.copy()
    elif isinstance(table_data, pd.DataFrame):
        t = Table.from_pandas(table_data)
    else:
        raise TypeError(
            "table_data must be an astropy Table, VOLightCurve, or pandas DataFrame."
        )

    t_out = t

    # Convert to VOTableFile structure
    vot_file = vot.from_table(t_out)
    vot_file.version = '1.4'
    if votable_description:
        vot_file.description = votable_description

    res = vot_file.resources[0]
    tab = res.tables[0]
    tab.name = table_name
    if table_description:
        tab.description = table_description

    for entry in infos or []:
        info = Info(name=entry["name"], value=entry["value"])
        for attribute in ("ID", "ucd", "utype", "unit", "xtype", "ref"):
            if entry.get(attribute):
                setattr(info, attribute, entry[attribute])
        if entry.get("content"):
            info.content = entry["content"]
        res.infos.append(info)

    # Add creator info if provided
    if creator:
        info = Info(name='creator', value=creator)
        info.ucd = 'meta.bib.author'
        info.content = 'Pipeline or contributing resource creator'
        res.infos.append(info)

    # TIMESYS is written only when the time origin is known (VOTable 1.4: the origin is
    # required unless the time is a calendar date). FIELD/@ref below uses its ID.
    timesys_id = None
    if timeorigin is None:
        if refposition is not None or timescale is not None:
            logger.warning(
                "No time origin given: TIMESYS is not written; refposition=%r and "
                "timescale=%r are dropped.",
                refposition,
                timescale,
            )
    else:
        ts = TimeSys(
            ID='ts',
            refposition=refposition or "UNKNOWN",
            timescale=timescale or "UNKNOWN",
            timeorigin=str(timeorigin),
            config={'version_1_4_or_later': True}
        )
        res.time_systems.append(ts)
        timesys_id = ts.ID

    if coosys_system is not None:
        cs = VOTableCooSys(
            ID=coosys_id or "system",
            system=coosys_system,
            epoch=str(coosys_epoch) if coosys_epoch is not None else None,
        )
        res.coordinate_systems.append(cs)

    flat_given = any(
        value is not None
        for value in (
            filter_identifier,
            zero_point_flux,
            zero_point_ref_mag,
            magnitude_system,
            effective_wavelength,
            filter_name,
        )
    )
    if calibrations is not None and flat_given:
        raise ValueError(
            "calibrations cannot be combined with the deprecated flat calibration arguments."
        )
    if calibrations is None and not flat_given and hasattr(table_data, "calibrations"):
        calibrations = table_data.calibrations
    if measurements is None:
        measurements = getattr(table_data, "measurements", None)
    measurements = list(measurements or [])
    if measurements and flat_given:
        raise ValueError("measurements need calibrations=, not the deprecated flat calibration arguments.")
    photdms = None
    if calibrations is not None and not measurements:
        photdms = _one_calibration_per_column(calibrations)

    # Preserve column UCDs. Link TIME-role fields to the TIMESYS we just wrote.
    phot_field_ids: list[str] = []
    error_field_ids: list[str] = []
    snr_field_ids: list[str] = []
    time_field_ids: list[str] = []
    for f in tab.fields:
        f.ID = f.name
        col = t_out[f.name]
        ucd = ""
        if col.info.meta:
            ucd = str(col.info.meta.get("ucd") or "")
        if DEFAULT_TIME_EPOCH_UCD in ucd:
            time_field_ids.append(f.name)
            f.ucd = ucd
            if timesys_id:
                f.ref = timesys_id
        elif ucd:
            f.ucd = ucd
        if ucd and ("phot.mag" in ucd or "phot.flux" in ucd) and is_measurement_ucd(ucd):
            if "stat.error" in ucd:
                error_field_ids.append(f.name)
            else:
                phot_field_ids.append(f.name)
        elif is_snr_ucd(ucd):
            snr_field_ids.append(f.name)

    if not time_field_ids:
        raise ValueError(
            "The table has no column with a time UCD (time.epoch). The writer does not "
            "guess roles from column names; build the product with VOLightCurve.from_table "
            "or assign the UCDs first."
        )

    if not flat_given:
        group_specs = _proposed_photcal_group_specs(
            calibrations or {}, measurements, [f.name for f in tab.fields], t_out
        )
        legacy_filter_name = next(
            (params["filter_name"] for _, params, _ in group_specs if params["filter_name"]),
            None,
        )
    elif photdms is None:
        # Deprecated flat route: one calibration for every photometry column.
        flat_params = {
            "filter_identifier": filter_identifier,
            "filter_name": filter_name,
            "zero_point_flux": zero_point_flux,
            "zero_point_flux_unit": zero_point_flux_unit,
            "zero_point_ref_mag": zero_point_ref_mag,
            "zero_point_ref_mag_unit": zero_point_ref_mag_unit,
            "magnitude_system": magnitude_system,
            "effective_wavelength": effective_wavelength,
            "effective_wavelength_unit": effective_wavelength_unit,
            "description": None,
            # A flat calibration is Pogson; its reference takes the PhotDM default.
            "zero_point_type": "Pogson",
            "reference_is_default": zero_point_ref_mag is None,
            "softening_parameter": None,
        }
        if zero_point_ref_mag is None:
            flat_params["zero_point_ref_mag"] = 0.0
        group_specs = []
        shared_columns = phot_field_ids + error_field_ids
        if shared_columns:
            group_specs.append((f"photcal_{shared_columns[0]}", flat_params, shared_columns))
        legacy_filter_name = filter_name
    else:
        group_specs = _photcal_group_specs(photdms, phot_field_ids, error_field_ids, snr_field_ids)
        legacy_filter_name = next(
            (params["filter_name"] for _, params, _ in group_specs if params["filter_name"]),
            None,
        )

    for group_id, params, columns in group_specs:
        _append_photcal_group(vot_file, res, tab, group_id, params, columns)
    if not flat_given:
        _append_measure_groups(vot_file, res, tab, measurements)

    # Table-level optional metadata PARAMs
    if ra is not None:
        p_ra = Param(vot_file, name='ra', value=float(ra), datatype='double')
        p_ra.ucd = 'pos.eq.ra'
        p_ra.description = 'RA of source object'
        tab.params.append(p_ra)

    if dec is not None:
        p_dec = Param(vot_file, name='dec', value=float(dec), datatype='double')
        p_dec.ucd = 'pos.eq.dec'
        p_dec.description = 'Dec of source object'
        tab.params.append(p_dec)

    if legacy_filter_name is not None:
        p_filt = Param(vot_file, name='filter', value=str(legacy_filter_name), datatype='char', arraysize='*')
        p_filt.ucd = 'meta.id;instr.filter'
        p_filt.description = 'Photometric filter name'
        tab.params.append(p_filt)

    if period is not None:
        p_per = Param(vot_file, name='period', value=float(period), datatype='double', unit='d')
        p_per.ucd = 'src.var;time.period'
        p_per.description = ephemeris_description("period", period_note)
        tab.params.append(p_per)

    if epoch is not None:
        p_ep = Param(vot_file, name='epoch', value=float(epoch), datatype='double', unit='d')
        p_ep.ucd = 'time.epoch'
        if timesys_id and epoch_converted:
            p_ep.ref = timesys_id
        p_ep.description = ephemeris_description(
            "epoch", epoch_note, table_time=epoch_converted, origin=timeorigin
        )
        tab.params.append(p_ep)

    if publication_id:
        p_bib = Param(
            vot_file,
            name='bibcode',
            value=str(publication_id),
            datatype='char',
            arraysize='*',
        )
        p_bib.ucd = 'meta.bib.bibcode'
        p_bib.utype = 'ssa:Curation.Reference'
        p_bib.description = 'URL or bibcode of a publication describing this data.'
        tab.params.append(p_bib)

    for param_name, param_value in (
        ("facility_name", facility_name),
        ("instrument_name", instrument_name),
    ):
        if param_value is None or not str(param_value).strip():
            continue
        p_fac = Param(
            vot_file,
            name=param_name,
            value=str(param_value),
            datatype="char",
            arraysize="*",
        )
        p_fac.description = f"Observatory {param_name.replace('_', ' ')}"
        tab.params.append(p_fac)

    for entry in table_params or []:
        if not entry.get("name") or entry.get("value") is None:
            raise ValueError("Each table_params entry needs a 'name' and a 'value'.")
        if any(existing.name == entry["name"] for existing in tab.params):
            raise ValueError(f"The table already has a PARAM named {entry['name']!r}.")
        datatype = entry.get("datatype", "char")
        kwargs = {"name": entry["name"], "value": entry["value"], "datatype": datatype}
        if entry.get("unit"):
            kwargs["unit"] = entry["unit"]
        arraysize = entry.get("arraysize", "*" if datatype == "char" else None)
        if arraysize:
            kwargs["arraysize"] = arraysize
        extra = Param(vot_file, **kwargs)
        for attribute in ("ucd", "utype", "ref"):
            if entry.get(attribute):
                setattr(extra, attribute, entry[attribute])
        if entry.get("description"):
            extra.description = entry["description"]
        tab.params.append(extra)

    meta_src = getattr(t, 'meta', None) or {}
    optional_char_params = (
        ('sectors', 'meta.id;meta.dataset', 'TESS sector identifiers present in this lightcurve'),
        ('flux_origins', 'meta.code', 'Photometry extraction method (e.g. pdcsap, sap)'),
        ('authors', 'meta.bib.author', 'Pipeline author(s)'),
        ('title', 'meta.note', 'Display title for the lightcurve figure'),
        ('name', 'meta.id', 'Target identifier'),
        ('stitched', 'meta.code', 'True when sectors were stitched and flux calibration is relative'),
        ('cutout_source', 'meta.id;instr', 'Cutout data source: FFI or TPF'),
        ('mask_mode', 'meta.code', 'Aperture mask mode: handmade, threshold, or pipeline'),
    )
    for param_name, param_ucd, param_desc in optional_char_params:
        param_val = meta_src.get(param_name)
        if param_val is None:
            continue
        if isinstance(param_val, (list, tuple)):
            param_val = ','.join(str(v) for v in param_val)
        param_val = str(param_val).strip()
        if not param_val:
            continue
        p_extra = Param(vot_file, name=param_name, value=param_val, datatype='char', arraysize='*')
        p_extra.ucd = param_ucd
        p_extra.description = param_desc
        tab.params.append(p_extra)

    # Write to target path or stream. Astropy emits unit="---" for empty units;
    # always rewrite to VO_DIMENSIONLESS_WIRE (see vo_unit_codec).
    tabledata_format = 'binary' if binary else 'tabledata'
    needs_ampersand_repair = bool(publication_id and "&" in str(publication_id))
    buffer = io.BytesIO()
    # Workaround for Astropy before 8.0 (CDS unit text); see _force_vounits_on_wire.
    _force_vounits_on_wire(vot_file)
    _drop_made_up_ids(vot_file, given_ids=[entry["ID"] for entry in infos or [] if entry.get("ID")])
    vot_file.to_xml(buffer, tabledata_format=tabledata_format)
    payload = rewrite_astropy_empty_unit_attributes(buffer.getvalue())
    if needs_ampersand_repair:
        payload = _repair_votable_xml_char_param_ampersands(payload)
    if hasattr(output_stream_or_path, "write"):
        output_stream_or_path.write(payload)
    else:
        with open(output_stream_or_path, "wb") as handle:
            handle.write(payload)
