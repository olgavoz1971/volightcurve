"""Units that VOUnits does not support must not break the flux and magnitude conversion."""

import io
import subprocess
import sys

import astropy.units as u
import numpy as np
import pytest
from astropy.table import Column, Table

from volightcurve import PhotCal, PhotDM, PhotometryFilter, read_lightcurve, write_vo_lightcurve
from declared_measurements import declared


def _tess_like_payload(zero_point_unit: str = "count/s") -> bytes:
    """Writes a table whose flux and zero point carry the same unsupported unit text."""
    t = Table()
    t["jd"] = Column(np.array([1.0, 2.0, 3.0]), unit="d")
    t["flux"] = Column(np.array([100.0, 200.0, 400.0]), unit=u.UnrecognizedUnit("electron.s-1"))
    t["flux_err"] = Column(np.array([1.0, 2.0, 4.0]), unit=u.UnrecognizedUnit("electron.s-1"))
    t["jd"].info.meta = {"ucd": "time.epoch"}
    t["flux"].info.meta = {"ucd": "phot.flux;em.opt"}
    t["flux_err"].info.meta = {"ucd": "stat.error;phot.flux;em.opt"}
    photdm = PhotDM(
        photcal=PhotCal(
            zp_flux=1.0, zp_flux_unit="electron.s-1", zp_mag=20.0, zp_mag_unit="mag", mag_sys="Vega"
        ),
        photometry_filter=PhotometryFilter(filter_id="X", spectral_location=7e-7 * u.m),
    )
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer, t, "x", timeorigin=0.0, timescale="TDB", refposition="BARYCENTER",
        binary=False, **declared(t, {"flux": [photdm], "flux_err": [photdm]}),
    )
    return buffer.getvalue()


_CONVERT_AFTER_READING = """
import io, sys
import numpy as np
from volightcurve import read_lightcurve
lc = read_lightcurve(io.BytesIO(sys.stdin.buffer.read()), filename="x.vot")
photcal = lc.calibration_of("flux").photcal
flux = lc.table["flux"].quantity
error = lc.table["flux_err"].quantity
mag = photcal.flux_to_mag(flux)
assert np.allclose(mag.value, 20.0 - 2.5 * np.log10([100.0, 200.0, 400.0])), mag
mag_err = photcal.flux_err_to_mag_err(flux, error)
assert np.allclose(mag_err.value, 2.5 / np.log(10.0) * 0.01), mag_err
print("ok")
"""


def test_flux_in_an_unsupported_unit_converts_when_the_zero_point_declares_the_same_text():
    """electron.s-1 on the FIELD and on the zero point: the conversion succeeds.

    Both are written as ``'electron'.s**-1``. The file is read in a fresh process: an
    unquoted ``electron`` read earlier in the same process (other tests) makes Astropy
    refuse the quoted one (docs/known_issues.md, issue 5).
    """
    payload = _tess_like_payload()
    assert payload.count(b'unit="&apos;electron&apos;.s**-1"') == 3
    result = subprocess.run(
        [sys.executable, "-c", _CONVERT_AFTER_READING], input=payload, capture_output=True
    )
    assert result.returncode == 0, result.stderr.decode()
    assert result.stdout.decode().strip().endswith("ok")


def test_different_unsupported_units_are_refused_with_both_texts():
    """electron/s against electron/min is not converted and the error names both units."""
    photcal = PhotCal(zp_flux=1.0, zp_flux_unit="electron.s-1", zp_mag=20.0, zp_mag_unit="mag")
    other = u.Unit("electron.min-1", format="vounit", parse_strict="silent")
    with pytest.raises(u.UnitsError, match="electron"):
        photcal.flux_to_mag(np.array([1.0, 2.0]) * other)
