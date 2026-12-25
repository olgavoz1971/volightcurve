"""PhotCal GROUP recognition and column links (known issues 1 and 2).

Rules under test (``votable_reader._extract_photdm_links``):

- a PhotCal GROUP is recognised by ``name`` = ``photcal`` in any case (Gaia DR4 writes
  ``PHOTCAL``, as the IVOA Note "Time Series: Annotation of light curves in VOTable"
  0.1, section 3.1, asks);
- every ``FIELDref`` inside the GROUP links its column (VOTable 1.5 section 4.9,
  PhotDM 1.1 appendix D.2);
- a column no GROUP lists is linked by its ``FIELD/@ref`` (the Note's rule);
- a column listed by two PhotCal GROUPs is linked to none; reported;
- a column listed by one GROUP whose ``ref`` names another keeps the listing GROUP;
  reported.
"""

from __future__ import annotations

import io

import pytest
from gavo.votable import votparse

from volightcurve import VOLightCurve
from volightcurve.votable_reader import extract_photdm

# One Gaia DR4 EPOCH_PHOTOMETRY PhotCal GROUP, as the archive writes it
# (data server, source_id 1936512041221649536, 2026-12-08): name PHOTCAL, columns
# listed by FIELDref only, PARAM utypes with "photDM:".
_GAIA_GROUP = """
<GROUP name="PHOTCAL" ID="phot_sys-{band}" ucd="phot" utype="PhotDM:PhotCal">
    <DESCRIPTION>Gaia {band} filter, DR4</DESCRIPTION>
    {field_refs}
    <PARAM name="filterIdentifier" ucd="meta.id;instr.filter" utype="photDM:PhotometryFilter.identifier" datatype="char" arraysize="*" value="GAIA/GAIA4.{band}"/>
    <PARAM name="zeroPointFlux" ucd="phot.mag;arith.zp" utype="photDM:PhotCal.zeroPoint.flux.value" datatype="float" unit="Jy" value="{zp}"/>
    <PARAM name="magnitudeSystem" ucd="meta.code" utype="photDM:PhotCal.magnitudeSystem.type" datatype="char" arraysize="*" value="Vega"/>
    <PARAM name="effectiveWavelength" ucd="em.wl.effective" utype="photDM:PhotometryFilter.spectralLocation.value" datatype="float" unit="Angstrom" value="{wl}"/>
</GROUP>"""

_GAIA_BANDS = (("G", "g", "3328.164", "6395.0"), ("Gbp", "bp", "3663.729", "5202.0"), ("Grp", "rp", "2620.688", "7856.5"))


def _gaia_transit_votable() -> bytes:
    """G, BP and RP side by side, three PHOTCAL GROUPs, links by FIELDref only."""
    groups, fields = [], []
    for band, prefix, zp, wl in _GAIA_BANDS:
        columns = [
            (f"{prefix}_obs_time", "time.epoch", "d", ' ref="time_frame"'),
            (f"{prefix}_flux", "phot.flux;stat.mean", "'electron'.s**-1", ""),
            (f"{prefix}_flux_error", "stat.error;phot.flux;em.opt", "'electron'.s**-1", ""),
            (f"{prefix}_flux_over_error", "stat.snr;phot.flux", None, ""),
            (f"{prefix}_mag", "phot.mag;stat.mean", "mag", ""),
        ]
        refs = "".join(f'<FIELDref ref="{name}"/>' for name, *_rest in columns)
        groups.append(_GAIA_GROUP.format(band=band, zp=zp, wl=wl, field_refs=refs))
        fields += [
            f'<FIELD ID="{name}" name="{name}" datatype="double" ucd="{ucd}"'
            + ("" if unit is None else f' unit="{unit}"')
            + f"{ref}/>"
            for name, ucd, unit, ref in columns
        ]
    cells = "<TD>1700.0</TD><TD>600000.0</TD><TD>400.0</TD><TD>1500.0</TD><TD>10.9</TD>" * 3
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
<RESOURCE>
<TIMESYS ID="time_frame" refposition="BARYCENTER" timeorigin="2455197.5" timescale="TCB"/>
{"".join(groups)}
<TABLE name="gaia">
{"".join(fields)}
<DATA><TABLEDATA><TR>{cells}</TR></TABLEDATA></DATA>
</TABLE>
</RESOURCE>
</VOTABLE>
""".encode()


_GROUP = """
<GROUP ID="{gid}" name="{name}">
  <PARAM name="filterIdentifier" datatype="char" arraysize="*" utype="photDM:PhotometryFilter.identifier" value="{filter_id}"/>
  <PARAM name="zeroPointFlux" datatype="double" unit="Jy" utype="photDM:PhotCal.zeroPoint.flux.value" value="3000.0"/>
  <PARAM name="zeroPointReferenceMagnitude" datatype="double" unit="mag" utype="photDM:PhotCal.zeroPoint.referenceMagnitudeValue" value="0.0"/>
  <PARAM name="magnitudeSystem" datatype="char" arraysize="*" utype="photDM:PhotCal.magnitudeSystem.type" value="Vega"/>
  {field_refs}
</GROUP>"""


def _votable(groups, fields) -> bytes:
    """One-row VOTable 1.4.

    Args:
        groups: ``(ID, name, filter_id, field_refs)`` per PhotCal GROUP.
        fields: ``(ID, name, ref)`` per magnitude FIELD (``ref`` may be ``None``);
            the FIELD named ``e`` is a magnitude error.

    Returns:
        bytes: The VOTable document.
    """
    group_xml = "".join(
        _GROUP.format(
            gid=gid, name=name, filter_id=filter_id,
            field_refs="".join(f'<FIELDref ref="{ref}"/>' for ref in refs),
        )
        for gid, name, filter_id, refs in groups
    )
    field_xml = "".join(
        f'<FIELD ID="{fid}" name="{name}" datatype="double" '
        f'ucd="{"stat.error;" if name == "e" else ""}phot.mag" unit="mag"'
        + ("" if ref is None else f' ref="{ref}"')
        + "/>"
        for fid, name, ref in fields
    )
    cells = "".join("<TD>10.0</TD>" for _ in fields)
    return f"""<?xml version="1.0" encoding="utf-8"?>
<VOTABLE xmlns="http://www.ivoa.net/xml/VOTable/v1.3" version="1.4">
  <RESOURCE>
    <TIMESYS ID="ts" refposition="BARYCENTER" timeorigin="2455197.5" timescale="TCB"/>{group_xml}
    <TABLE name="links">
      <FIELD name="obs_time" datatype="double" ucd="time.epoch" unit="d" ref="ts"/>{field_xml}
      <DATA><TABLEDATA><TR><TD>100.0</TD>{cells}</TR></TABLEDATA></DATA>
    </TABLE>
  </RESOURCE>
</VOTABLE>
""".encode()


def _read(raw: bytes) -> VOLightCurve:
    return VOLightCurve(io.BytesIO(raw), strict=True)


def _filter_of(volc: VOLightCurve, column: str) -> str:
    return volc.calibration_of(column).photcal.photometry_filter.filter_id


@pytest.mark.note_annotation
def test_gaia_photcal_groups_link_every_listed_column():
    """Gaia DR4 shape: each band's PHOTCAL GROUP reaches all five of its columns. The flux
    and the magnitude keep the calibration; read, the group is one measurement, which ties
    the time, the error and the ratio to them (proposal 3.2 and 3.3)."""
    volc = _read(_gaia_transit_votable())
    for band, prefix, zp, _wl in _GAIA_BANDS:
        for suffix in ("flux", "mag"):
            assert _filter_of(volc, f"{prefix}_{suffix}") == f"GAIA/GAIA4.{band}"
        assert float(volc.calibration_of(f"{prefix}_mag").photcal.zp_flux.value) == float(zp)
        [measurement] = [m for m in volc.measurements if f"{prefix}_mag" in m.members]
        assert set(measurement.members) == {
            f"{prefix}_{suffix}" for suffix in ("obs_time", "flux", "flux_error", "flux_over_error", "mag")
        }
    assert len(volc.calibrations) == 6


@pytest.mark.note_annotation
def test_gaia_file_is_checked_as_declared():
    """Read as declared: Jy against electron/s, extra links. No reference magnitude: 0."""
    problems = _read(_gaia_transit_votable()).calibration_problems()
    for _band, prefix, _zp, _wl in _GAIA_BANDS:
        assert f"{prefix}_mag" not in problems
        assert any("not equivalent" in text for text in problems[f"{prefix}_flux"])
        assert any("not a flux or magnitude" in text for text in problems[f"{prefix}_obs_time"])


@pytest.mark.note_annotation
def test_group_name_is_recognised_in_any_case():
    for name in ("photcal", "PHOTCAL", "PhotCal"):
        volc = _read(_votable([("cal", name, "F/A.x", ["m"])], [("m", "m", None)]))
        assert _filter_of(volc, "m") == "F/A.x", name


def test_other_group_names_are_not_photcal():
    volc = _read(_votable([("cal", "photometry", "F/A.x", ["m"])], [("m", "m", "cal")]))
    assert volc.calibrations == {}


@pytest.mark.note_annotation
def test_column_side_ref_links_an_unlisted_column():
    """The Note's form: FIELD ref to the GROUP ID, no FIELDref."""
    volc = _read(_votable([("cal", "PHOTCAL", "F/A.x", [])], [("m", "m", "cal"), ("e", "e", "cal")]))
    assert _filter_of(volc, "m") == "F/A.x"
    assert volc.error_link("m").column == "e" and volc.calibration_of("e") is None


@pytest.mark.note_annotation
def test_both_sides_naming_the_same_group_is_no_conflict():
    """This package's own form: FIELDref in the GROUP and FIELD ref to it."""
    raw = _votable([("cal", "photcal", "F/A.x", ["m", "e"])], [("m", "m", "cal"), ("e", "e", "cal")])
    volc = _read(raw)
    assert _filter_of(volc, "m") == "F/A.x"
    assert volc.error_link("m").column == "e" and volc.calibration_of("e") is None
    assert volc.calibration_problems() == {}


@pytest.mark.note_annotation
def test_two_groups_listing_one_column_both_calibrate_it():
    """Proposal 3.3: a column may have several calibrations; no problem is reported."""
    raw = _votable(
        [("cal_a", "photcal", "F/A.x", ["m", "n"]), ("cal_b", "photcal", "F/B.y", ["m"])],
        [("m", "m", None), ("n", "n", None)],
    )
    volc = _read(raw)
    assert [p.filter_id for p in volc.calibrations["m"]] == ["F/A.x", "F/B.y"]
    assert volc.calibrations["n"][0] is volc.calibrations["m"][0]
    assert not any("several" in text for texts in volc.calibration_problems().values() for text in texts)


@pytest.mark.note_annotation
def test_a_disagreeing_ref_adds_its_group():
    """Proposal 3.2: the FIELDref and the FIELD ref "add up"; no problem is reported."""
    raw = _votable(
        [("cal_a", "photcal", "F/A.x", ["m"]), ("cal_b", "photcal", "F/B.y", [])],
        [("m", "m", "cal_b")],
    )
    volc = _read(raw)
    assert [p.filter_id for p in volc.calibrations["m"]] == ["F/A.x", "F/B.y"]
    assert not any("FIELD ref" in text for texts in volc.calibration_problems().values() for text in texts)


@pytest.mark.parametrize("field_id, name", [("col1", "mag_g"), ("G_MAG", "G_MAG"), ("x1", "G MAG")])
@pytest.mark.parametrize("by_fieldref", [True, False])
@pytest.mark.note_annotation
def test_the_link_is_stored_under_the_column_of_the_table(field_id, name, by_fieldref):
    """Astropy names the column by the FIELD ID; the link has that name, in the same case."""
    group = ("cal", "photcal", "F/A.x", [field_id] if by_fieldref else [])
    volc = _read(_votable([group], [(field_id, name, None if by_fieldref else "cal")]))
    assert field_id in volc.table.colnames
    assert list(volc.calibrations) == [field_id]
    assert _filter_of(volc, field_id) == "F/A.x"


@pytest.mark.note_annotation
def test_names_that_differ_only_in_case_keep_their_own_group():
    volc = _read(_votable(
        [("a", "photcal", "F/A.x", ["MAG"]), ("b", "photcal", "F/B.x", ["mag"])],
        [("MAG", "MAG", None), ("mag", "mag", None)],
    ))
    assert (_filter_of(volc, "MAG"), _filter_of(volc, "mag")) == ("F/A.x", "F/B.x")


@pytest.mark.note_annotation
def test_columns_of_another_table_get_no_link():
    """Two tables with a column ``mag`` each: only the group of the table in use counts."""
    groups = [("a", "photcal", "F/A.x", ["mag_a"]), ("b", "photcal", "F/B.x", ["mag_b"])]
    text = _votable(groups, [("mag_a", "mag", None)]).decode()
    table = text[text.index("<TABLE"):text.index("</TABLE>") + len("</TABLE>")]
    second = table.replace("mag_a", "mag_b").replace('ID="time"', 'ID="time_b"').replace('ID="obs_time"', 'ID="obs_time_b"')
    raw = text.replace(table, table + second).encode()
    volc = VOLightCurve(io.BytesIO(raw), strict=True, table_id=1)
    assert list(volc.calibrations) == ["mag_b"] and _filter_of(volc, "mag_b") == "F/B.x"


def test_extract_photdm_keeps_returning_the_links_only():
    links = extract_photdm(votparse.readRaw(io.BytesIO(_gaia_transit_votable())))
    assert isinstance(links, dict) and len(links) == 15
