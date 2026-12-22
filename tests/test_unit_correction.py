"""Electron-like units are quoted in the VOTable bytes before Astropy reads any unit.

An unquoted ``electron`` read by Astropy makes it refuse the quoted ``'electron'``
(Gaia DR4) for the rest of the process (docs/known_issues.md, issue 5). The reader
therefore corrects the text first (``unit_correction.correct_votable_units``), records
every change and reports it in ``calibration_problems()``. Written again, the file is
correct. Tests that depend on what the process read before run in a fresh process.
"""

from __future__ import annotations

import io
import subprocess
import sys
import textwrap

import pytest

from volightcurve import VOLightCurve, correct_votable_units, read_lightcurve, write_lightcurve

QUOTED = "'electron'.s**-1"
QUOTED_XML = "&apos;electron&apos;.s**-1"


def _votable(*, version: str | None = "1.4", column_unit: str = "electron.s-1",
             zero_point_unit: str = "electron s-1", extra: str = "") -> bytes:
    """Builds a VOTable with one flux column calibrated by one PhotCal GROUP.

    Args:
        version (str, optional): VOTABLE version attribute; ``None`` writes none.
        column_unit (str): Flux FIELD unit attribute (XML-escaped).
        zero_point_unit (str): zeroPointFlux unit attribute (XML-escaped).
        extra (str): XML inserted before the FIELDs (inside TABLE).

    Returns:
        bytes: The VOTable document.
    """
    version_attr = "" if version is None else f' version="{version}"'
    return textwrap.dedent(f"""\
        <?xml version="1.0" encoding="utf-8"?>
        <VOTABLE{version_attr} xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
        <!-- an old note: unit="electron.s-1" -->
        <RESOURCE type="results">
        <TIMESYS ID="ts" refposition="BARYCENTER" timeorigin="0" timescale="TCB"/>
        <GROUP ID="cal_flux" name="photcal" utype="PhotDM:PhotCal" ucd="phot">
          <PARAM name="filterIdentifier" datatype="char" arraysize="*" value="GAIA/GAIA4.G"
                 utype="photDM:PhotometryFilter.identifier"/>
          <PARAM name="zeroPointFlux" datatype="double" value="1.0" unit="{zero_point_unit}"
                 ucd="phot.flux;arith.zp" utype="photDM:PhotCal.zeroPoint.flux.value"/>
          <PARAM name="zeroPointReferenceMagnitude" datatype="double" value="20.0" unit="mag"
                 ucd="phot.mag;arith.zp" utype="photDM:PhotCal.zeroPoint.referenceMagnitudeValue"/>
          <PARAM name="magnitudeSystem" datatype="char" arraysize="*" value="Vega"
                 utype="photDM:PhotCal.magnitudeSystem.type"/>
          <FIELDref ref="flux"/>
        </GROUP>
        <TABLE>
        {extra}
        <FIELD ID="obs_time" name="obs_time" datatype="double" unit="d" ucd="time.epoch" ref="ts"/>
        <FIELD ID="flux" name="flux" datatype="double" unit="{column_unit}" ucd="phot.flux"/>
        <DATA><TABLEDATA>
        <TR><TD>2459000.1</TD><TD>100.0</TD></TR>
        <TR><TD>2459000.2</TD><TD>1000.0</TD></TR>
        </TABLEDATA></DATA>
        </TABLE>
        </RESOURCE>
        </VOTABLE>
        """).encode()


def test_column_and_zero_point_are_quoted_and_recorded():
    corrected, changes = correct_votable_units(_votable())
    assert corrected.count(f'unit="{QUOTED_XML}"'.encode()) == 2
    assert [(c["element"], c["name"], c["group"], c["old"], c["new"]) for c in changes] == [
        ("PARAM", "zeroPointFlux", "cal_flux", "electron s-1", QUOTED),
        ("FIELD", "flux", None, "electron.s-1", QUOTED),
    ]


def test_only_unit_attributes_change():
    original = _votable()
    corrected, _changes = correct_votable_units(original)
    quoted = f'unit="{QUOTED_XML}"'.encode()
    expected = original.replace(b'unit="electron s-1"', quoted).replace(
        b'unit="electron.s-1" ucd="phot.flux"', quoted + b' ucd="phot.flux"'
    )
    assert corrected == expected
    assert b'<!-- an old note: unit="electron.s-1" -->' in corrected


@pytest.mark.parametrize(
    "column_unit, zero_point_unit",
    [(QUOTED_XML, QUOTED_XML), ("count.s**-1", "count.s**-1"), ("Jy", "mJy"), ("e-/s", "e-/s")],
)
def test_other_units_are_left_as_they_are(column_unit, zero_point_unit):
    original = _votable(column_unit=column_unit, zero_point_unit=zero_point_unit)
    assert correct_votable_units(original) == (original, [])


def test_cds_syntax_files_are_left_as_they_are():
    original = _votable(version="1.3")
    assert correct_votable_units(original) == (original, [])


def test_a_file_without_version_is_corrected():
    """Astropy reads a VOTable without a version as 1.4, that is with VOUnit."""
    _corrected, changes = correct_votable_units(_votable(version=None))
    assert len(changes) == 2


def test_other_electron_like_units_are_quoted():
    extra = (
        '<PARAM name="gain" datatype="double" value="2.0" unit="electron/DN"/>'
        '<PARAM name="sky" datatype="double" value="3.0" unit="nanomaggy"/>'
    )
    _corrected, changes = correct_votable_units(_votable(extra=extra))
    assert {c["name"]: c["new"] for c in changes if c["group"] is None and c["element"] == "PARAM"} == {
        "gain": "'electron'.'DN'**-1",
        "sky": "n'mgy'",
    }


@pytest.mark.note_annotation
def test_reading_corrects_and_reports():
    volc = read_lightcurve(io.BytesIO(_votable()), filename="old.vot")
    assert [c["name"] for c in volc.unit_corrections] == ["zeroPointFlux", "flux"]
    problems = volc.calibration_problems()
    assert list(problems) == ["flux"]
    assert len(problems["flux"]) == 2
    assert all("was read as" in sentence and QUOTED in sentence for sentence in problems["flux"])
    assert any("PARAM 'zeroPointFlux' in GROUP 'cal_flux'" in s for s in problems["flux"])


@pytest.mark.note_annotation
def test_a_parameter_outside_a_photcal_group_is_reported_under_its_name():
    extra = '<PARAM name="gain" datatype="double" value="2.0" unit="electron/DN"/>'
    problems = read_lightcurve(io.BytesIO(_votable(extra=extra)), filename="x.vot").calibration_problems()
    assert "PARAM gain" in problems


@pytest.mark.note_annotation
def test_correction_can_be_switched_off():
    volc = VOLightCurve(io.BytesIO(_votable(column_unit=QUOTED_XML, zero_point_unit=QUOTED_XML)),
                        correct_units=False)
    assert volc.unit_corrections == []
    assert volc.calibration_problems() == {}


_OLD_THEN_GAIA = """
import io, sys
import numpy as np
from volightcurve import read_lightcurve
old, gaia = sys.stdin.buffer.read().split(b"\\0")
for payload in (old, gaia):
    volc = read_lightcurve(io.BytesIO(payload), filename="x.vot", correct_units=CORRECT)
    photcal = volc.calibration_of("flux").photcal
    mag = photcal.flux_to_mag(volc.table["flux"].quantity)
    assert np.allclose(mag.value, [15.0, 12.5]), mag
print("ok")
"""


def _old_then_gaia(correct: bool) -> subprocess.CompletedProcess:
    payload = _votable() + b"\0" + _votable(column_unit=QUOTED_XML, zero_point_unit=QUOTED_XML)
    return subprocess.run(
        [sys.executable, "-c", _OLD_THEN_GAIA.replace("CORRECT", str(correct))],
        input=payload, capture_output=True,
    )


def test_an_old_file_no_longer_blocks_gaia_units_in_a_fresh_process():
    result = _old_then_gaia(correct=True)
    assert result.returncode == 0, result.stderr.decode()
    assert result.stdout.decode().strip().endswith("ok")


def test_without_correction_the_old_file_blocks_gaia_units_in_a_fresh_process():
    """Documents why the correction is on by default (Astropy 6.1.7 and 8.0.3)."""
    result = _old_then_gaia(correct=False)
    assert result.returncode != 0


_ROUND_TRIP = """
import io, sys
from volightcurve import read_lightcurve, write_lightcurve
volc = read_lightcurve(io.BytesIO(sys.stdin.buffer.read()), filename="old.vot")
written = write_lightcurve(volc, "votable")
again = read_lightcurve(io.BytesIO(written), filename="new.vot")
assert again.unit_corrections == [], again.unit_corrections
assert again.calibration_problems() == {}, again.calibration_problems()
sys.stdout.buffer.write(written)
"""


def test_an_old_file_written_again_is_correct_in_a_fresh_process():
    result = subprocess.run(
        [sys.executable, "-c", _ROUND_TRIP], input=_votable(), capture_output=True
    )
    assert result.returncode == 0, result.stderr.decode()
    written = result.stdout
    assert b"electron.s-1" not in written and b"electron s-1" not in written
    assert written.count(QUOTED_XML.encode()) == 2
