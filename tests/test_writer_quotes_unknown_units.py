"""The writer quotes a unit that VOUnits does not know, on the columns and the zero point alike.

VOUnits 1.1 (section 2.11) permits a unit outside its table in quotes: ``'electron'.s**-1``,
the spelling Gaia DR4 uses. Astropy writes an unquoted ``electron``, which makes it refuse
the quoted one for the rest of the process (docs/known_issues.md, issue 5). The column and
the zeroPointFlux PARAM are rewritten by the same rule, so they keep the same text.
Units in the VOUnits table, and text Astropy does not read, are written as before.

Files are read back in a fresh process: other tests read an unquoted ``electron``.
"""

from __future__ import annotations

import io
import re
import subprocess
import sys

import astropy.units as u
import numpy as np
import pytest
from astropy.table import Table

from volightcurve import PhotCal, PhotDM, write_vo_lightcurve
from declared_measurements import declared
from volightcurve.vo_unit_codec import quoted_vounit_text, quoted_vounit_text_from_text

QUOTED = "'electron'.s**-1"


@pytest.mark.parametrize(
    "unit, expected",
    [
        (u.electron / u.s, QUOTED),
        (u.electron, "'electron'"),
        (u.electron**2 / u.s, "'electron'**2.s**-1"),
        (u.count / u.s, None),
        (u.Jy, None),
        (u.mag, None),
        (u.percent, None),
        (1e-3 * u.electron / u.s, None),
    ],
)
def test_quoted_text_of_a_unit(unit, expected):
    assert quoted_vounit_text(unit) == expected


@pytest.mark.parametrize(
    "text, expected",
    [
        ("electron / s", QUOTED),
        ("electron s-1", QUOTED),
        ("electron.s-1", QUOTED),
        ("electron/s", QUOTED),
        (QUOTED, None),
        ("e-/s", None),
        ("count/s", None),
        ("Jy", None),
        ("foo/s", None),
        ("", None),
        (None, None),
    ],
)
def test_quoted_text_of_unit_text(text, expected):
    assert quoted_vounit_text_from_text(text) == expected


def _write(column_unit, zero_point_unit) -> bytes:
    table = Table(
        {
            "obs_time": np.array([59000.1, 59000.2]),
            "flux": np.array([1000.0, 2000.0]),
            "flux_err": np.array([1.0, 2.0]),
        }
    )
    table["obs_time"].unit = "d"
    table["obs_time"].info.meta = {"ucd": "time.epoch"}
    for name, ucd in (("flux", "phot.flux"), ("flux_err", "stat.error;phot.flux")):
        table[name].unit = column_unit
        table[name].info.meta = {"ucd": ucd}
    photcal = PhotCal(zp_flux=1.0, zp_flux_unit=zero_point_unit, zp_mag=20.44, mag_sys="Vega")
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer, table, "quoting", refposition="BARYCENTER", timescale="TCB",
        timeorigin=2455197.5, binary=False, **declared(table, {"flux": [PhotDM(photcal=photcal)]}),
    )
    return buffer.getvalue()


def _units(payload: bytes) -> dict[str, str]:
    xml = payload.decode()
    found = {}
    for element in re.findall(r"<(?:FIELD|PARAM)\b[^>]*>", xml):
        name = re.search(r'name="([^"]*)"', element).group(1)
        unit = re.search(r'unit="([^"]*)"', element)
        if name in ("flux", "flux_err", "zeroPointFlux"):
            found[name] = unit.group(1).replace("&apos;", "'") if unit else None
    return found


@pytest.mark.parametrize(
    "column_unit, zero_point_unit",
    [
        (u.electron / u.s, "electron / s"),
        ("electron / s", "electron s-1"),
        (u.electron / u.s, QUOTED),
    ],
)
def test_column_and_zero_point_are_both_quoted(column_unit, zero_point_unit):
    assert _units(_write(column_unit, zero_point_unit)) == {
        "flux": QUOTED, "flux_err": QUOTED, "zeroPointFlux": QUOTED,
    }


@pytest.mark.parametrize(
    "column_unit, zero_point_unit, expected",
    [
        ("count/s", "count/s", {"flux": "count.s**-1", "flux_err": "count.s**-1",
                                "zeroPointFlux": "count/s"}),
        ("Jy", "Jy", {"flux": "Jy", "flux_err": "Jy", "zeroPointFlux": "Jy"}),
    ],
)
def test_units_in_the_vounits_table_are_written_as_before(column_unit, zero_point_unit, expected):
    assert _units(_write(column_unit, zero_point_unit)) == expected


_READ_AND_CONVERT = """
import io, sys
import numpy as np
from volightcurve import VOLightCurve
volc = VOLightCurve(io.BytesIO(sys.stdin.buffer.read()), strict=True)
assert volc.calibration_problems() == {}, volc.calibration_problems()
photcal = volc.calibration_of("flux").photcal
mag = photcal.flux_to_mag(volc.table["flux"].quantity)
assert np.allclose(mag.value, 20.44 - 2.5 * np.log10([1000.0, 2000.0])), mag
print("ok")
"""


def test_quoted_file_converts_in_a_fresh_process():
    payload = _write(u.electron / u.s, "electron s-1")
    result = subprocess.run(
        [sys.executable, "-c", _READ_AND_CONVERT], input=payload, capture_output=True
    )
    assert result.returncode == 0, result.stderr.decode()
    assert result.stdout.decode().strip().endswith("ok")


_OLD_FILE_WRITTEN_AGAIN = """
import io, sys
from volightcurve import VOLightCurve
old = VOLightCurve(io.BytesIO(sys.stdin.buffer.read()))
buffer = io.BytesIO()
old.write_votable(buffer, "quoting", binary=False)
sys.stdout.write(buffer.getvalue().decode())
"""


def test_old_unquoted_file_is_written_back_quoted():
    """An unquoted electron.s-1 read from a file (an Astropy VOUnit custom unit) is quoted."""
    old = _write(u.count / u.s, "count/s").replace(b"count.s**-1", b"electron.s-1")
    old = old.replace(b'unit="count/s"', b'unit="electron.s-1"')
    result = subprocess.run(
        [sys.executable, "-c", _OLD_FILE_WRITTEN_AGAIN], input=old, capture_output=True
    )
    assert result.returncode == 0, result.stderr.decode()
    assert _units(result.stdout) == {
        "flux": QUOTED, "flux_err": QUOTED, "zeroPointFlux": QUOTED,
    }
