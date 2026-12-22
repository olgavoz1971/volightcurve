"""The zero-point flux unit is parsed once, in the unit syntax the VOTable declares.

VOTable 1.4 and later write units in VOUnit, earlier versions in CDS; Astropy parses the
columns of a file by this rule. The reader parses the zeroPointFlux PARAM by the same
rule, so a VOUnit text such as ``'electron'.s**-1`` (Gaia DR4) calibrates a column with
the same text. Ingest keeps every unit text verbatim; problems are reported only when a
conversion is asked for.
"""

from __future__ import annotations

import pytest

import io
import subprocess
import sys
import textwrap

import astropy.units as u
import numpy as np

from volightcurve import VOLightCurve
from declared_measurements import declared_measurements

GAIA_FLUX_UNIT = "&apos;electron&apos;.s**-1"


def _votable(*, version: str = "1.4", zp_unit: str | None = GAIA_FLUX_UNIT,
             column_unit: str = GAIA_FLUX_UNIT) -> bytes:
    """Builds a two-row VOTable whose flux column is calibrated by one photcal GROUP.

    Args:
        version (str): VOTable version attribute.
        zp_unit (str, optional): zeroPointFlux unit attribute (XML-escaped); ``None``
            writes no unit attribute.
        column_unit (str): Flux FIELD unit attribute (XML-escaped).

    Returns:
        bytes: The VOTable document.
    """
    unit_attr = "" if zp_unit is None else f' unit="{zp_unit}"'
    return f"""<?xml version="1.0" encoding="utf-8"?>
<VOTABLE xmlns="http://www.ivoa.net/xml/VOTable/v1.3" version="{version}">
  <RESOURCE>
    <TIMESYS ID="ts" refposition="BARYCENTER" timeorigin="2455197.5" timescale="TCB"/>
    <GROUP ID="photcal_flux" name="photcal">
      <PARAM name="filterIdentifier" datatype="char" arraysize="*" utype="photDM:PhotometryFilter.identifier" value="GAIA/GAIA4.G"/>
      <PARAM name="zeroPointFlux" datatype="double"{unit_attr} utype="photDM:PhotCal.zeroPoint.flux.value" value="1.0"/>
      <PARAM name="zeroPointReferenceMagnitude" datatype="double" unit="mag" utype="photDM:PhotCal.zeroPoint.referenceMagnitudeValue" value="25.0"/>
      <PARAM name="magnitudeSystem" datatype="char" arraysize="*" utype="photDM:PhotCal.magnitudeSystem.type" value="Vega"/>
    </GROUP>
    <TABLE name="zero-point unit test">
      <FIELD name="obs_time" datatype="double" ucd="time.epoch" unit="d" ref="ts"/>
      <FIELD name="flux" datatype="double" ucd="phot.flux" unit="{column_unit}" ref="photcal_flux"/>
      <DATA><TABLEDATA>
        <TR><TD>100.0</TD><TD>100.0</TD></TR>
        <TR><TD>101.0</TD><TD>10000.0</TD></TR>
      </TABLEDATA></DATA>
    </TABLE>
  </RESOURCE>
</VOTABLE>
""".encode()


def _written_zero_point_unit(volc: VOLightCurve) -> str | None:
    buffer = io.BytesIO()
    volc.measurements = declared_measurements(volc.table)  # read strictly: none were built
    volc.write_votable(buffer, "t")
    text = buffer.getvalue().decode()
    start = text.index('name="zeroPointFlux"')
    tag = text[text.rindex("<PARAM", 0, start): text.index(">", start)]
    if 'unit="' not in tag:
        return None
    return tag.split('unit="', 1)[1].split('"', 1)[0]


def test_vounit_zero_point_converts_in_a_fresh_process():
    """A VOUnit zero point (Gaia DR4 text) calibrates its column; checked in a new process.

    Astropy keeps VOUnit's unknown units (``'electron'``) in one registry per process,
    so this is run where nothing else has been parsed before.
    """
    script = textwrap.dedent(
        f"""
        import io, sys
        sys.path[:0] = {sys.path!r}
        from tests.test_zero_point_unit_declared_syntax import _votable
        from volightcurve import VOLightCurve
        volc = VOLightCurve(io.BytesIO(_votable()), strict=True)
        assert volc.conversion_problems("flux") == [], volc.conversion_problems("flux")
        name = volc.add_mag_column_from_flux("flux")
        print([round(float(value), 6) for value in volc.table[name]])
        """
    )
    result = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "[20.0, 15.0]"


@pytest.mark.note_annotation
def test_vounit_zero_point_text_is_kept_verbatim():
    """The text is kept and written back as read.

    Whether it also parses depends on the process (an unquoted ``electron`` parsed
    earlier blocks the quoted one in Astropy's VOUnit registry), so parsing is checked
    in a fresh process above, not here.
    """
    volc = VOLightCurve(io.BytesIO(_votable()), strict=True)
    zero_point = volc.calibration_of("flux").photcal.zero_point
    assert zero_point._zp_flux_unit_text == "'electron'.s**-1"
    assert _written_zero_point_unit(volc) == GAIA_FLUX_UNIT


@pytest.mark.note_annotation
def test_equivalent_units_still_convert():
    """mJy zero point, Jy column: equivalent units convert, as before."""
    volc = VOLightCurve(io.BytesIO(_votable(zp_unit="mJy", column_unit="Jy")), strict=True)
    assert volc.conversion_problems("flux") == []
    name = volc.add_mag_column_from_flux("flux")
    expected = 25.0 - 2.5 * np.log10(np.array([100.0, 10000.0]) * 1000.0)
    assert np.allclose(np.asarray(volc.table[name], float), expected)


@pytest.mark.note_annotation
def test_cds_syntax_before_votable_1_4():
    """A VOTable 1.3 zero point is parsed in the CDS syntax."""
    volc = VOLightCurve(io.BytesIO(_votable(version="1.3", zp_unit="mJy", column_unit="mJy")), strict=True)
    assert volc.calibration_of("flux").photcal.zero_point.zp_flux.unit == u.mJy
    assert volc.conversion_problems("flux") == []


@pytest.mark.note_annotation
def test_text_outside_the_declared_syntax_takes_the_previous_path():
    """``erg/s/cm2`` is not VOUnit; it is read as before (generic syntax), text kept."""
    volc = VOLightCurve(io.BytesIO(_votable(zp_unit="erg/s/cm2", column_unit="erg/s/cm2")), strict=True)
    zero_point = volc.calibration_of("flux").photcal.zero_point
    assert zero_point.zp_flux.unit == u.Unit("erg / (s cm2)")
    assert zero_point._zp_flux_unit_text == "erg/s/cm2"
    assert _written_zero_point_unit(volc) == "erg/s/cm2"


@pytest.mark.note_annotation
def test_missing_zero_point_unit_is_ingested_and_reported_at_use():
    """No unit on the zero point: the file is read; conversion reports it."""
    volc = VOLightCurve(io.BytesIO(_votable(zp_unit=None)), strict=True)
    assert volc.calibration_of("flux").photcal.zero_point._zp_flux_unit_text is None
    problems = volc.conversion_problems("flux")
    assert problems and "dimensionless" in problems[0]
