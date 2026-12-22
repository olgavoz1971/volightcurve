"""Every XML ID of a written VOTable is there once, and every reference finds its target."""

from __future__ import annotations

import io
import re
from collections import Counter

from astropy.io.votable import parse
from astropy.io.votable.tree import Group, MivotBlock, Param, ParamRef, Resource
from astropy.table import Table

from volightcurve import PhotCal, PhotDM, PhotometryFilter, VOLightCurve, write_vo_lightcurve
from volightcurve.votable_writer import _drop_made_up_ids
from declared_measurements import declared


def photdm(band):
    return PhotDM(
        photcal=PhotCal(zp_flux=3600.0, zp_flux_unit="Jy", zp_mag=0.0, zp_mag_unit="mag", mag_sys="Vega"),
        photometry_filter=PhotometryFilter(filter_id=f"Generic/Bessell.{band}", name=band),
    )


def written(**options) -> bytes:
    """A light curve with two magnitudes and two photcal groups."""
    table = Table({"mjd": [1.0, 2.0], "b": [10.1, 10.2], "v": [9.1, 9.2], "ra": [5.0, 5.0]})
    for name, unit, ucd in (("mjd", "d", "time.epoch"), ("b", "mag", "phot.mag;em.opt.B"),
                            ("v", "mag", "phot.mag;em.opt.V"), ("ra", "deg", "pos.eq.ra")):
        table[name].unit, table[name].meta["ucd"] = unit, ucd
    buffer = io.BytesIO()
    write_vo_lightcurve(buffer, table, "two bands", timescale="UTC", refposition="TOPOCENTER", timeorigin=0.0,
                        binary=False, **declared(table, {"b": [photdm("B")], "v": [photdm("V")]}), **options)
    return buffer.getvalue()


def ids(payload: bytes) -> Counter:
    return Counter(re.findall(r'\sID="([^"]+)"', payload.decode()))


def assert_sound(payload: bytes) -> None:
    found = ids(payload)
    assert {name: count for name, count in found.items() if count > 1} == {}
    assert set(re.findall(r'\sref="([^"]+)"', payload.decode())) <= set(found)


def test_two_photcal_groups_have_no_repeated_id():
    payload = written(
        infos=[{"name": "citation", "value": "one"}, {"name": "citation", "value": "two"}],
        table_params=[{"name": "ra", "value": 5.0, "datatype": "double", "unit": "deg", "ref": "system"}],
        coosys_id="system", coosys_system="ICRS",
    )  # fmt: skip
    assert_sound(payload)
    assert {"photcal_b", "photcal_v", "mjd", "b", "v", "ra", "ts", "system"} <= set(ids(payload))
    assert payload.count(b'name="zeroPointFlux"') == 2 and payload.count(b'name="citation"') == 2


def test_calibration_is_read_back_without_the_ids():
    curve = VOLightCurve(io.BytesIO(written()), strict=True)
    assert [curve.calibration_of(name).filter.filter_id for name in ("b", "v")] == ["Generic/Bessell.B", "Generic/Bessell.V"]
    assert curve.calibration_of("b").photcal.zp_flux.value == 3600.0 and curve.calibration_of("b") is not curve.calibration_of("v")


def test_an_id_given_by_the_caller_stays():
    payload = written(infos=[{"name": "reference", "ID": "paper", "value": "x"}, {"name": "other", "value": "y"}])
    assert ids(payload)["paper"] == 1 and "other" not in ids(payload)
    assert_sound(payload)


def test_a_param_that_a_paramref_points_to_keeps_its_id():
    """The pattern of the DaCHS services: the group points to PARAMs of the table."""
    document = parse(io.BytesIO(written()))
    resource = document.resources[0]
    table = resource.tables[0]
    for name in ("zeropoint", "unused"):
        table.params.append(Param(document, name=name, value=1.0, datatype="double"))
    group = Group(document, ID="phot_def", name="photcal")
    group.entries.append(ParamRef(document, ref="zeropoint", config={"version_1_2_or_later": True}))
    resource.groups.append(group)

    _drop_made_up_ids(document)

    assert [(item.name, item.ID) for item in table.params if item.name in ("zeropoint", "unused")] == [
        ("zeropoint", "zeropoint"), ("unused", None)]  # fmt: skip
    buffer = io.BytesIO()
    document.to_xml(buffer)
    assert_sound(buffer.getvalue())
    assert b'<PARAMref ref="zeropoint"' in buffer.getvalue()


def test_a_param_that_a_mivot_annotation_points_to_keeps_its_id():
    """DaCHS services describe the same PARAMs in a MIVOT block too."""
    document = parse(io.BytesIO(written()))
    resource = document.resources[0]
    table = resource.tables[0]
    table.params.append(Param(document, name="timescale", value="UTC", datatype="char", arraysize="*"))
    resource.resources.append(Resource(type="meta"))
    resource.resources[0].mivot_block = MivotBlock(
        '<VODML xmlns="http://www.ivoa.net/xml/mivot"><ATTRIBUTE dmrole="timescale" ref="timescale"/></VODML>'
    )

    _drop_made_up_ids(document)

    assert [item.ID for item in table.params if item.name == "timescale"] == ["timescale"]
