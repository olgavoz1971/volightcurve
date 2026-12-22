"""``VOLightCurve.calibration_problems``: the deliberate check of every calibration link."""

from __future__ import annotations

import pytest

import io

from volightcurve import VOLightCurve

_GROUP = """
    <GROUP ID="cal" name="photcal">
      <PARAM name="filterIdentifier" datatype="char" arraysize="*" utype="photDM:PhotometryFilter.identifier" value="GAIA/GAIA4.G"/>
      <PARAM name="zeroPointFlux" datatype="double"{zp_unit} utype="photDM:PhotCal.zeroPoint.flux.value" value="1.0"/>
      {zp_mag}
      <PARAM name="magnitudeSystem" datatype="char" arraysize="*" utype="photDM:PhotCal.magnitudeSystem.type" value="Vega"/>
      {field_refs}
    </GROUP>"""
_ZP_MAG = (
    '<PARAM name="zeroPointReferenceMagnitude" datatype="double" unit="mag" '
    'utype="photDM:PhotCal.zeroPoint.referenceMagnitudeValue" value="25.0"/>'
)


def _votable(
    fields: list[tuple[str, str, str | None, bool]],
    *,
    zp_unit: str | None = "Jy",
    with_zp_mag: bool = True,
    field_refs: tuple[str, ...] = (),
) -> bytes:
    """Builds a one-row VOTable 1.4 with one photcal GROUP ``cal``.

    Args:
        fields: ``(name, ucd, unit, linked)`` per FIELD after ``obs_time``; ``linked``
            puts ``ref="cal"`` on the FIELD.
        zp_unit (str, optional): zeroPointFlux unit; ``None`` writes no unit.
        with_zp_mag (bool): Whether the GROUP declares a reference magnitude.
        field_refs: Names listed as ``FIELDref`` inside the GROUP.

    Returns:
        bytes: The VOTable document.
    """
    group = _GROUP.format(
        zp_unit="" if zp_unit is None else f' unit="{zp_unit}"',
        zp_mag=_ZP_MAG if with_zp_mag else "",
        field_refs="".join(f'<FIELDref ref="{name}"/>' for name in field_refs),
    )
    field_xml = "".join(
        f'<FIELD name="{name}" datatype="double" ucd="{ucd}"'
        + ("" if unit is None else f' unit="{unit}"')
        + (' ref="cal"' if linked else "")
        + "/>"
        for name, ucd, unit, linked in fields
    )
    cells = "".join("<TD>10.0</TD>" for _ in fields)
    return f"""<?xml version="1.0" encoding="utf-8"?>
<VOTABLE xmlns="http://www.ivoa.net/xml/VOTable/v1.3" version="1.4">
  <RESOURCE>
    <TIMESYS ID="ts" refposition="BARYCENTER" timeorigin="2455197.5" timescale="TCB"/>{group}
    <TABLE name="calibration links">
      <FIELD name="obs_time" datatype="double" ucd="time.epoch" unit="d" ref="ts"/>{field_xml}
      <DATA><TABLEDATA><TR><TD>100.0</TD>{cells}</TR></TABLEDATA></DATA>
    </TABLE>
  </RESOURCE>
</VOTABLE>
""".encode()


def _problems(raw: bytes) -> dict[str, list[str]]:
    return VOLightCurve(io.BytesIO(raw), strict=True).calibration_problems()


@pytest.mark.note_annotation
def test_usable_links_give_no_problems():
    """Flux and its error linked, units equivalent (mJy against a Jy zero point)."""
    raw = _votable([
        ("flux", "phot.flux", "mJy", True),
        ("flux_error", "stat.error;phot.flux", "mJy", True),
    ])
    assert _problems(raw) == {}


@pytest.mark.note_annotation
def test_unit_not_equivalent_to_zero_point_is_reported():
    raw = _votable([("flux", "phot.flux", "ct/s", True)])
    problems = _problems(raw)
    assert list(problems) == ["flux"]
    assert "not equivalent" in problems["flux"][0]


@pytest.mark.note_annotation
def test_error_column_is_judged_with_the_units_of_its_kind():
    """A flux error in mag is not equivalent to a Jy zero point."""
    raw = _votable([
        ("flux", "phot.flux", "Jy", True),
        ("flux_error", "stat.error;phot.flux", "mag", True),
    ])
    problems = _problems(raw)
    assert list(problems) == ["flux_error"]
    assert "not equivalent" in problems["flux_error"][0]


@pytest.mark.note_annotation
def test_link_to_a_column_that_is_not_photometry_is_reported():
    raw = _votable([("flux", "phot.flux", "Jy", True), ("n_obs", "meta.number", None, True)])
    problems = _problems(raw)
    assert list(problems) == ["n_obs"]
    assert "not a flux or magnitude column" in problems["n_obs"][0]
    assert "'meta.number'" in problems["n_obs"][0]


@pytest.mark.note_annotation
def test_signal_to_noise_ratio_may_be_in_the_group_but_has_no_unit():
    """Gaia DR4 lists ``g_flux_over_error`` in the PHOTCAL GROUP of ``g_flux``."""
    flux = ("flux", "phot.flux", "Jy", True)
    assert _problems(_votable([flux, ("snr", "stat.snr;phot.flux", None, True)])) == {}
    problems = _problems(_votable([flux, ("snr", "stat.snr;phot.flux", "Jy", True)]))
    assert list(problems) == ["snr"] and "has the unit Jy" in problems["snr"][0]


@pytest.mark.note_annotation
def test_link_to_a_missing_column_is_reported():
    raw = _votable([("flux", "phot.flux", "Jy", True)], field_refs=("no_such_column",))
    problems = _problems(raw)
    assert list(problems) == ["no_such_column"]
    assert "not in the table" in problems["no_such_column"][0]


@pytest.mark.note_annotation
def test_missing_zero_point_unit_is_reported_missing_magnitude_is_the_default():
    """A missing reference magnitude is the PhotDM default 0 (proposal 3.3), no problem."""
    raw = _votable([("flux", "phot.flux", "Jy", True)], zp_unit=None, with_zp_mag=False)
    text = " ".join(_problems(raw)["flux"])
    assert "zp_mag" not in text
    assert "dimensionless" in text


@pytest.mark.note_annotation
def test_unlinked_photometry_is_not_reported_and_ingest_keeps_everything():
    """An uncalibrated flux column is allowed; a bad link does not stop reading."""
    raw = _votable([("flux", "phot.flux", "ct/s", True), ("flux2", "phot.flux", "Jy", False)])
    volc = VOLightCurve(io.BytesIO(raw), strict=True)
    assert len(volc.table) == 1
    assert list(volc.calibration_problems()) == ["flux"]


def test_missing_zero_point_flux_is_not_compared_with_the_column_unit():
    """Without a zero-point flux the only finding is that it is missing."""
    from volightcurve import PhotCal

    problems = PhotCal(zp_mag=0.0).conversion_problems(flux_unit="ct / s")
    assert len(problems) == 1 and "(zp_flux) is missing" in problems[0]
