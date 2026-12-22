"""Readers of declared VOTable metadata (GAVO tree): PhotDM, TIMESYS, COOSYS, INFO."""

import io
import logging

import numpy as np

from volightcurve.vo_unit_codec import (
    to_internal,
)

from volightcurve.model import CooSys, PhotCal, PhotDM, PhotometryFilter
from volightcurve.photdm import AsinhZeroPoint, ZeroPoint

logger = logging.getLogger(__name__)


def _apply_gavo_votable_metadata(volc_instance, gavo_tree, selected_table=None) -> None:
    """Populates TIMESYS, COOSYS, and PhotDM metadata from a GAVO VOTable tree.

    Args:
        volc_instance (VOLightCurve): Target instance to mutate in place.
        gavo_tree: GAVO stanxml root from ``_gavo_votable_metadata_tree``.
        selected_table (astropy.io.votable.tree.TableElement, optional): The table in
            use. With it the calibrations and time systems are stored under the names of its
            columns.
    """
    from volightcurve.time_reference import extract_timesys_metadata_from_gavo

    column_of = _table_column_namer(selected_table, volc_instance.table)
    ts_meta = extract_timesys_metadata_from_gavo(gavo_tree, column_of)
    volc_instance.timesys_by_id = ts_meta.registry
    volc_instance.field_timesys_ref = ts_meta.field_refs
    volc_instance.param_timesys_ref = ts_meta.param_refs
    volc_instance.timesys = ts_meta.default_timesys
    volc_instance.coosys = extract_coosys(gavo_tree)
    # A column may have several calibrations (proposal 3.3); the two ways of linking add up.
    volc_instance.calibrations = _extract_photdm_links(gavo_tree, column_of)
    measurements, problems, guessed = _extract_measure_groups(gavo_tree, column_of)
    volc_instance.measurements = measurements
    volc_instance.measurements_from = "measure_groups" if measurements else None
    volc_instance.measure_group_problems = problems
    if guessed and volc_instance.table is not None:
        from volightcurve.interpretation import add_interpretation_note

        add_interpretation_note(volc_instance.table, "from the FIELD UCDs", guessed)


def _declared_column_name(field_id, field_name) -> str:
    """Names a column as the file does: the FIELD ``name``, else its ``ID``."""
    return str(field_name or field_id)


def _table_column_namer(selected_table, table):
    """Returns the function that gives the table column of a FIELD.

    Astropy names a column by the FIELD ``ID`` (made from the ``name`` when there is
    none), so the column can differ from the FIELD ``name``. The calibrations and the
    time systems are stored under the column, spelled exactly as in the table.

    Args:
        selected_table (astropy.io.votable.tree.TableElement or None): The table in use.
        table (astropy.table.Table or None): The table read from it, same column order.

    Returns:
        callable: ``(field_id, field_name) -> str or None``. ``None`` means a FIELD with
            an ``ID`` that belongs to another table. Without a table: the name the file
            declares.
    """
    if selected_table is None or table is None:
        return _declared_column_name
    from astropy.utils.xml.check import fix_id

    by_id: dict[str, str] = {}
    by_name: dict[str, str] = {}
    for column, field in zip(table.colnames, selected_table.fields):
        by_id[str(field.ID)] = column
        by_name.setdefault(str(field.name), column)

    def column_of(field_id, field_name):
        if field_id:
            return by_id.get(str(field_id)) or by_id.get(fix_id(str(field_id)))
        return by_name.get(str(field_name), _declared_column_name(field_id, field_name))

    return column_of


def _link_photdm_field_refs(
    tree,
    photcal_groups: dict[str, PhotDM],
    dm_map: dict[str, list],
    *,
    column_of=_declared_column_name,
) -> None:
    """Adds the ``FIELD/@ref`` links to ``photcal`` GROUPs (column side).

    The IVOA Note "Time Series: Annotation of light curves in VOTable" 0.1, section
    3.1, asks for this link (FIELD ``ref`` to the PHOTCAL GROUP ``ID``); Gaia DR3 ARI
    epoch photometry uses it. The GROUP-side link (``FIELDref`` inside the GROUP) is the
    one VOTable 1.5 section 4.9 and PhotDM 1.1 appendix D.2 describe. The two add up
    (our proposal, section 3.2: "both ways are valid and add up"): the referenced group
    is added to the column's calibrations unless it is already there.

    Args:
        tree: GAVO stanxml root from ``votparse.parse``.
        photcal_groups (dict): ``photcal`` GROUP ``ID`` to ``PhotDM`` instances.
        dm_map (dict): Column name to its list of ``PhotDM``, mutated in place.
        column_of (callable, optional): Gives the column of a FIELD
            (``_table_column_namer``).
    """

    def walk(node, text, attrs, childIter):
        if node.name_ == "TABLE":
            for child in childIter:
                if child.name_ != "FIELD":
                    continue
                field_name = getattr(child, "name", None)
                group_ref = getattr(child, "ref", None)
                if not field_name or not group_ref:
                    continue
                photdm = photcal_groups.get(str(group_ref))
                if photdm is None:
                    continue
                key = column_of(getattr(child, "id", None) or getattr(child, "ID", None), field_name)
                if key is None:
                    continue
                photdms = dm_map.setdefault(key, [])
                if all(photdm is not other for other in photdms):
                    photdms.append(photdm)
            return
        for child in childIter:
            if hasattr(child, "apply"):
                child.apply(walk)

    tree.apply(walk)


def _declared_unit_syntax(tree) -> str | None:
    """Returns the unit syntax a VOTable declares through its version.

    VOTable 1.4 and later write units in VOUnit; earlier versions in the CDS syntax.
    Astropy parses the columns of the same file by this rule, so a zero point parsed
    by it is the same unit as the columns it calibrates.

    Args:
        tree: GAVO ``VOTABLE`` root node.

    Returns:
        str or None: ``"vounit"`` or ``"cds"``; ``None`` when the version is not
            readable (the node is not a ``VOTABLE`` root, or the version is malformed).
    """
    version = getattr(tree, "version", None)
    try:
        major_minor = tuple(int(part) for part in str(version).split(".")[:2])
    except ValueError:
        return None
    return "vounit" if major_minor >= (1, 4) else "cds"


def _parse_declared_unit(text: str | None, syntax: str | None):
    """Parses a unit text once, in the syntax the file declares.

    Args:
        text (str, optional): Unit text as written in the file (internal form).
        syntax (str, optional): ``"vounit"`` or ``"cds"``.

    Returns:
        astropy.units.UnitBase or None: The unit; ``None`` when there is no text or
            syntax, or the text does not parse in that syntax.
    """
    if text is None or syntax is None:
        return None
    import astropy.units as u

    try:
        unit = u.Unit(text, format=syntax, parse_strict="silent")
    except (ValueError, TypeError):
        return None
    return None if isinstance(unit, u.UnrecognizedUnit) else unit


def _declared_float(value) -> float | None:
    """Reads a numeric PARAM value, treating the absent-value wire forms as ``None``.

    Files of earlier versions wrote ``NaN`` (double) or an empty string for an absent
    value; both are read as "not declared".

    Args:
        value: Raw PARAM value (number, string, masked value or ``None``).

    Returns:
        float or None: The declared number, or ``None`` when absent.
    """
    if value is None or np.ma.is_masked(value):
        return None
    if isinstance(value, str) and not value.strip():
        return None
    number = float(value)
    return None if np.isnan(number) else number


def _declared_zero_point(cal_params: dict) -> ZeroPoint:
    """Builds the zero point a PhotCal GROUP declares.

    The type comes from ``zeroPointType``: a PhotDM word (``Pogson``, ``Asinh``,
    ``LinearFlux``) or its integer (0, 1, 2; PhotDM 1.1, section 3.4.4). Without it the
    type is ``Pogson``, the PhotDM 1.1 default (Appendix C), as the annotation proposal
    says (section 3.3). An unknown type gives a base ``ZeroPoint`` that keeps the
    declared text and converts nothing (``PhotCal.conversion_problems`` reports it).

    Args:
        cal_params (dict): ``zp_flux``, ``zp_flux_unit``, ``zp_mag``, ``zp_mag_unit``,
            ``zp_type`` and ``softening`` as read; any may be missing.

    Returns:
        ZeroPoint: The zero point.
    """
    values = {key: cal_params[key] for key in ("zp_flux", "zp_flux_unit", "zp_mag", "zp_mag_unit") if key in cal_params}
    declared = cal_params.get("zp_type")
    try:
        zero_point = ZeroPoint.from_dmtype(declared or "", **values)
    except ValueError:
        zero_point = ZeroPoint(**values)
    zero_point.declared_type = declared
    if isinstance(zero_point, AsinhZeroPoint):
        zero_point.softening_parameter = cal_params.get("softening")
    return zero_point


def _declared_text(value) -> str | None:
    """Reads a text PARAM value, treating an empty string as absent.

    Args:
        value: Raw PARAM value (string, masked value or ``None``).

    Returns:
        str or None: The stripped text, or ``None`` when empty or absent.
    """
    if value is None or np.ma.is_masked(value):
        return None
    text = str(value).strip()
    return text or None


def extract_photdm(tree):
    """GAVO tree walker for IVOA PhotDM ``photcal`` GROUP metadata.

    See ``_extract_photdm_links`` for the rules.

    Args:
        tree: The GAVO VOTable tree node/element to parse.

    Returns:
        dict: Column references (strings) to their lists of PhotDM instances.
    """
    return _extract_photdm_links(tree)


def _extract_photdm_links(tree, column_of=_declared_column_name):
    """GAVO tree walker for IVOA PhotDM ``photcal`` GROUP metadata.

    Traverses a GAVO-parsed VOTable tree and resolves photometric calibration
    groups linked to photometry columns. Handles inline ``PARAM`` entries and
    ``PARAMref`` indirection (the pattern used by modern VO publishers such as
    DaCHS/UPJS TAP services), plus ``FIELD/@ref`` links to ``photcal`` GROUP
    ``@ID`` values (Gaia DR3 ARI epoch photometry). The GROUP's ``DESCRIPTION``
    becomes ``PhotCal.description``.

    Rules (the documents disagree on the link; PhotDM 1.1 and VOTable 1.5 are
    followed):

    - A GROUP is a PhotCal GROUP when its ``name`` is ``photcal`` in any case. The
      Note "Time Series: Annotation of light curves in VOTable" 0.1, section 3.1,
      says ``PHOTCAL`` (Gaia DR4 writes that); this package writes ``photcal``.
    - Every ``FIELDref`` of the GROUP links its column (VOTable 1.5 section 4.9:
      "the GROUP designates its member fields via FIELDref elements"; PhotDM 1.1
      appendix D.2). A ``FIELDref`` names a FIELD ``ID``; the link is stored under the table
      column of that FIELD (``column_of``) when the ID is found, else under the
      reference as written.
    - A ``FIELD/@ref`` to a PhotCal GROUP links its column too (the Note's rule).
    - The links add up: a column listed by several GROUPs, or listed by one and
      referencing another, has all of them (our proposal, sections 3.2 and 3.3), in
      the order of the GROUPs, then the ``ref``.
    - ``photCalIdentifier`` (utype ``photDM:PhotCal.identifier``) becomes
      ``PhotCal.identifier`` (proposal 3.3).

    Args:
        tree: The GAVO VOTable tree node/element to parse.
        column_of (callable, optional): Gives the column of a FIELD
            (``_table_column_namer``); default the name the file declares.

    Returns:
        dict: Column names (exact spelling) to their lists of ``PhotDM``.
    """
    id_map = {}

    def map_ids(node, text, attrs, childIter):
        node_id = getattr(node, "id", None) or getattr(node, "ID", None)
        if node_id:
            id_map[node_id] = node
        for child in childIter:
            if hasattr(child, "apply"):
                child.apply(map_ids)

    tree.apply(map_ids)
    unit_syntax = _declared_unit_syntax(tree)

    dm_map: dict[str, list] = {}
    photcal_groups: dict[str, PhotDM] = {}

    def column_of_fieldref(ref) -> str | None:
        target = id_map.get(ref)
        if getattr(target, "name_", None) != "FIELD":
            return str(ref)
        return column_of(ref, getattr(target, "name", None))

    UT_FLUX = "photDM:PhotCal.zeroPoint.flux.value"
    # The PhotDM 1.1 UType (REC Appendix C; section 3.4.2). ``...referenceMagnitudeValue``
    # is not a UType: it mixes the UType path with the VO-DML id ZeroPoint.referenceMagnitudeValue
    # (for MIVOT). This package wrote it until 2026-12-19, so it is still read.
    UT_MAG = "photDM:PhotCal.zeroPoint.referenceMagnitude.value"
    UT_MAG_LEGACY = "photDM:PhotCal.zeroPoint.referenceMagnitudeValue"
    UT_MAG_SYS = "photDM:PhotCal.magnitudeSystem.type"
    UT_ZP_TYPE = "photDM:PhotCal.zeroPoint.type"
    UT_SOFTENING = "photDM:AsinhZeroPoint.softeningParameter"
    UT_FILTER = "photDM:PhotometryFilter.identifier"
    UT_FILTER_NAME = "photDM:PhotometryFilter.name"
    UT_FILTER_SPEC = "photDM:PhotometryFilter.spectralLocation.value"
    UT_IDENTIFIER = "photDM:PhotCal.identifier"

    def process_group(node, text, attrs, childIter):
        if node.name_ == "GROUP" and str(getattr(node, "name", None) or "").strip().lower() == "photcal":
            cal_params = {}
            filter_params = {
                "filter_id": None,
                "name": None,
                "spectral_location": None,
                "spectral_location_unit": None,
            }
            target_cols = []
            description = None
            group_id = getattr(node, "id", None) or getattr(node, "ID", None)
            for child in childIter:
                target_param = None
                role_utype = (getattr(child, "utype", None) or "").lower()

                if child.name_ == "PARAM":
                    target_param = child
                elif child.name_ == "PARAMref":
                    target_param = id_map.get(getattr(child, "ref", None))
                elif child.name_ == "FIELDref":
                    ref = getattr(child, "ref", None)
                    if ref:
                        target_cols.append(ref)
                elif child.name_ == "DESCRIPTION":
                    description = _clean_text(getattr(child, "text_", None))

                if target_param is not None:
                    ut = role_utype or (getattr(target_param, "utype", None) or "").lower()

                    if ut == UT_FLUX.lower():
                        value = _declared_float(target_param.value)
                        if value is not None:
                            unit_text = to_internal(getattr(target_param, "unit", None))
                            # Parsed once, in the file's declared syntax, and attached to
                            # the value; the text is kept verbatim. Text that does not
                            # parse in that syntax is passed on as before.
                            unit = _parse_declared_unit(unit_text, unit_syntax)
                            cal_params["zp_flux"] = value if unit is None else value * unit
                            cal_params["zp_flux_unit"] = unit_text
                    elif ut in (UT_MAG.lower(), UT_MAG_LEGACY.lower()):
                        value = _declared_float(target_param.value)
                        if value is not None:
                            cal_params["zp_mag"] = value
                            cal_params["zp_mag_unit"] = target_param.unit
                    elif ut == UT_MAG_SYS.lower():
                        cal_params["mag_sys"] = _declared_text(target_param.value)
                    elif ut == UT_ZP_TYPE.lower():
                        cal_params["zp_type"] = _declared_text(target_param.value)
                    elif ut == UT_SOFTENING.lower():
                        cal_params["softening"] = _declared_float(target_param.value)
                    elif ut == UT_IDENTIFIER.lower():
                        cal_params["identifier"] = _declared_text(target_param.value)
                    elif ut == UT_FILTER.lower():
                        filter_params["filter_id"] = _declared_text(target_param.value)
                    elif ut == UT_FILTER_NAME.lower():
                        filter_params["name"] = _declared_text(target_param.value)
                    elif (
                        not ut
                        and (getattr(target_param, "name", None) or "").lower()
                        in ("filter", "filtername")
                    ):
                        if not filter_params.get("name"):
                            filter_params["name"] = _declared_text(target_param.value)
                    elif ut == UT_FILTER_SPEC.lower():
                        value = _declared_float(target_param.value)
                        if value is not None:
                            filter_params["spectral_location"] = value
                            filter_params["spectral_location_unit"] = getattr(
                                target_param, "unit", None
                            )

            phot_filter = PhotometryFilter(**filter_params)
            photcal = PhotCal(
                zero_point=_declared_zero_point(cal_params),
                mag_sys=cal_params.get("mag_sys"),
                photometry_filter=phot_filter,
                description=description,
                identifier=cal_params.get("identifier"),
                main="meta.main" in [
                    word.strip() for word in str(getattr(node, "ucd", None) or "").split(";")
                ],
            )
            photdm = PhotDM(photcal=photcal, photometry_filter=phot_filter)
            photdm.source_group_id = str(group_id) if group_id else None
            if group_id:
                photcal_groups[str(group_id)] = photdm
            for ref in target_cols:
                column = column_of_fieldref(ref)
                if column is None:
                    continue  # a column of another table
                photdms = dm_map.setdefault(column, [])
                if all(photdm is not other for other in photdms):
                    photdms.append(photdm)

        for child in childIter:
            if hasattr(child, "apply"):
                child.apply(process_group)

    tree.apply(process_group)
    _link_photdm_field_refs(tree, photcal_groups, dm_map, column_of=column_of)
    return dm_map


def _extract_measure_groups(tree, column_of=_declared_column_name):
    """Reads the ``measure`` GROUPs of our proposal (section 3.2).

    A GROUP is a ``measure`` group when its ``name`` is ``measure`` in any case. Each
    ``FIELDref`` is a member, under the table column of its FIELD; its role UCD is the
    ``ucd`` of the ``FIELDref``. Without one, the FIELD's own UCD is used and said so
    (proposal 3.5). The GROUP's ``DESCRIPTION`` becomes the measurement's
    ``description``. Nothing is repaired: a member that names no FIELD of the table is
    left out and reported; a measurement that breaks the rules is kept, and its
    ``problems()`` are reported by ``VOLightCurve.calibration_problems``.

    Args:
        tree: GAVO stanxml root.
        column_of (callable, optional): Gives the column of a FIELD.

    Returns:
        tuple: ``(measurements, problems, guessed)``: the ``Measurement`` objects in
            file order; ``(label, sentence)`` pairs for members left out; phrases for
            role UCDs taken from the FIELD.
    """
    from volightcurve.measurement import Measurement

    id_map = {}

    def map_ids(node, text, attrs, childIter):
        node_id = getattr(node, "id", None) or getattr(node, "ID", None)
        if node_id:
            id_map[node_id] = node
        for child in childIter:
            if hasattr(child, "apply"):
                child.apply(map_ids)

    tree.apply(map_ids)
    measurements, problems, guessed = [], [], []

    def process(node, text, attrs, childIter):
        if node.name_ == "GROUP" and str(getattr(node, "name", None) or "").strip().lower() == "measure":
            group_id = getattr(node, "id", None) or getattr(node, "ID", None)
            label = f"measure GROUP {group_id!r}" if group_id else "measure GROUP (without ID)"
            members, description, in_other_table = {}, None, False
            for child in childIter:
                if child.name_ == "DESCRIPTION":
                    description = _clean_text(getattr(child, "text_", None))
                if child.name_ != "FIELDref":
                    continue
                ref = getattr(child, "ref", None)
                target = id_map.get(ref)
                if getattr(target, "name_", None) != "FIELD":
                    problems.append((label, f"Its FIELDref {ref!r} names no FIELD; the member is left out."))
                    continue
                column = column_of(ref, getattr(target, "name", None))
                if column is None:
                    in_other_table = True  # a group of another table
                    continue
                ucd = _clean_text(getattr(child, "ucd", None))
                if not ucd:
                    ucd = _clean_text(getattr(target, "ucd", None)) or ""
                    guessed.append(f"the role of {column} in {label} was taken from its FIELD UCD {ucd!r}")
                members[column] = ucd
            if members and not in_other_table:
                measurements.append(Measurement(members, description=description, group_id=group_id))
            elif members:
                problems.append((label, "Its members are in more than one table; it is not used."))
            return
        for child in childIter:
            if hasattr(child, "apply"):
                child.apply(process)

    tree.apply(process)
    return measurements, problems, guessed


def _list_votable_table_ids(payload: bytes) -> list[str | int]:
    """Lists Astropy VOTable table identifiers for a byte payload.

    Args:
        payload (bytes): Raw VOTable content.

    Returns:
        list: Table ``ID``, ``name``, or zero-based index for each embedded table.
    """
    import astropy.io.votable as vot

    vot_file = vot.parse(io.BytesIO(payload))
    table_ids: list[str | int] = []
    for index, table in enumerate(vot_file.iter_tables()):
        table_ids.append(table.ID or table.name or index)
    return table_ids


def _read_votable_payload(file_path) -> bytes:
    """Reads a VOTable path or stream into bytes for a single-pass ingest.

    Args:
        file_path (str or file-like): Path or binary stream.

    Returns:
        bytes: Raw VOTable content.
    """
    if hasattr(file_path, "read"):
        if hasattr(file_path, "seek"):
            file_path.seek(0)
        return file_path.read()
    with open(file_path, "rb") as handle:
        return handle.read()


def _clean_text(value) -> str | None:
    """Returns stripped text, or ``None`` when the value is empty.

    Args:
        value (object): A description or INFO text.

    Returns:
        str or None: The stripped text, ``None`` for ``None`` or blank input.
    """
    if value is None:
        return None
    text = str(value).strip()
    return text or None


def _declared_infos(astro_tree, selected_table) -> list[dict]:
    """Lists the INFO elements that apply to the selected table, in file order.

    Collects the INFOs of the VOTABLE root, of the RESOURCE that holds the table and of
    the table itself. Nothing is dropped or merged, so repeated names (several
    ``creator`` entries) are all kept.

    Args:
        astro_tree (astropy.io.votable.tree.VOTableFile): Parsed VOTable.
        selected_table (astropy.io.votable.tree.TableElement): The table in use.

    Returns:
        list[dict]: One dict per INFO with ``name`` and ``value`` and, when declared,
            ``ID``, ``ucd``, ``utype``, ``unit``, ``xtype``, ``ref`` and ``content``.
    """
    holders = [astro_tree]
    for resource in astro_tree.resources:
        if any(table is selected_table for table in resource.tables):
            holders.append(resource)
    holders.append(selected_table)
    found: list[dict] = []
    for holder in holders:
        for info in getattr(holder, "infos", []) or []:
            entry = {"name": info.name, "value": info.value}
            for attribute in ("ID", "ucd", "utype", "unit", "xtype", "ref"):
                text = getattr(info, attribute, None)
                if text:
                    entry[attribute] = str(text)
            content = _clean_text(getattr(info, "content", None))
            if content:
                entry["content"] = content
            found.append(entry)
    return found


def _gavo_votable_metadata_tree(payload: bytes):
    """Builds a GAVO ``VOTABLE`` tree for metadata walkers without row decode.

    ``votparse.parse`` always yields ``tableparser.Rows`` at ``<DATA>``; that
    iterator must not be consumed (no ``list(rows)``), which avoids BINARY decode
    failures while preserving PARAMref resolution in photcal GROUPs.

    Args:
        payload (bytes): Raw VOTable bytes.

    Returns:
        GAVO ``V.VOTABLE`` root for ``extract_photdm`` / TIMESYS walkers.

    Raises:
        ImportError: When the GAVO VOTable stack is not installed.
        ValueError: When parsing completes without a ``VOTABLE`` root node.
    """
    try:
        from gavo.votable import tableparser, votparse
        from gavo.votable.model import VOTable as V
    except ImportError as exc:
        raise ImportError(
            "Reading a VOTable needs the GAVO VOTable stack. Install it with "
            "'pip install volightcurve[read]'. Writing a VOTable does not need it."
        ) from exc

    votable_node = None
    for element in votparse.parse(io.BytesIO(payload), {V.VOTABLE}):
        if isinstance(element, tableparser.Rows):
            continue
        if type(element).__name__ == "VOTABLE":
            votable_node = element
    if votable_node is None:
        raise ValueError("GAVO metadata parse did not yield a VOTABLE root.")
    return votable_node


def _gavo_votable_tree_from_source(file_path):
    """Parses VOTable metadata into a GAVO stanxml tree (no row materialisation).

    Args:
        file_path (str or file-like): Path or stream containing VOTable bytes.

    Returns:
        GAVO stanxml tree root for metadata walkers.
    """
    return _gavo_votable_metadata_tree(_read_votable_payload(file_path))


def extract_timesys(tree):
    """GAVO tree walker for the default ``TIMESYS`` metadata block.

    Args:
        tree: The GAVO VOTable tree node/element to parse.

    Returns:
        TimeSys: The first ``TIMESYS`` element in document order, or an empty default.
    """
    from volightcurve.time_reference import extract_timesys_metadata_from_gavo

    return extract_timesys_metadata_from_gavo(tree).default_timesys


def extract_coosys(tree):
    """GAVO tree walker for IVOA ``COOSYS`` metadata.

    Preserves absent ``@epoch`` attributes as ``None`` rather than inventing a
    default proper-motion epoch.

    Args:
        tree: The GAVO VOTable tree node/element to parse.

    Returns:
        CooSys or None: Populated coordinate-system metadata when present.
    """
    data = {"coosys_id": "system", "epoch": None, "system": None}

    def find_cs(node, text, attrs, childIter):
        if node.name_ == "COOSYS":
            data["coosys_id"] = attrs.get("ID", "system")
            data["system"] = attrs.get("system")
            epoch = attrs.get("epoch")
            if epoch is not None:
                try:
                    data["epoch"] = float(epoch)
                except (TypeError, ValueError):
                    data["epoch"] = epoch
        for child in childIter:
            if hasattr(child, "apply"):
                child.apply(find_cs)

    tree.apply(find_cs)
    if not data["system"]:
        return None
    return CooSys(
        coosys_id=data["coosys_id"],
        system=data["system"],
        epoch=data["epoch"],
    )
