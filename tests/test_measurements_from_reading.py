"""Measurements built by the non-VOTable reading (ticket "Proposed annotation", step 2c)."""

import io

import numpy as np
from astropy.table import Column, Table

from volightcurve import VOLightCurve, read_lightcurve


def _from_columns(*names: str) -> VOLightCurve:
    """A light curve from a table that declares nothing: roles come from the names."""
    table = Table([Column(np.ones(3), name=name) for name in names])
    table.meta = {"FILTER": "V"}
    return VOLightCurve.from_table(table)


def test_one_shared_calibration_and_one_measurement_per_value():
    """Decision H: one calibration for the file; a flux and a magnitude are not joined."""
    volc = _from_columns("jd", "mag", "mag_err", "flux")
    assert volc.calibrations["mag"][0] is volc.calibrations["flux"][0]
    members = [dict(m.members) for m in volc.measurements]
    assert members == [{"mag": "phot.mag", "mag_err": "stat.error;phot.mag", "jd": "time.epoch"},
                       {"flux": "phot.flux", "jd": "time.epoch"}]
    assert all("Built by the reader" in m.description for m in volc.measurements)
    assert "measurement of mag built with mag, mag_err, jd" in volc.table.meta["description"]
    two = _from_columns("jd", "mag_a", "mag_b")  # one group, two magnitudes
    assert [m.values() for m in two.measurements] == [["mag_a"], ["mag_b"]]
    texts = " ".join(t for texts in two.calibration_problems().values() for t in texts)
    assert "at most one" not in texts  # crowded_groups is for old-style pairing only


def test_no_time_no_measurement_and_it_is_said():
    volc = _from_columns("mag", "mag_err")
    assert volc.measurements == []
    assert "no measurement for column mag (The table has no time column)" in volc.table.meta["description"]


def test_written_votable_has_the_measure_group():
    """write_votable passes the measurements: a .dat becomes a new-style VOTable."""
    text_in = "# FILTER = V\n# JD0 = 2450000\n# jd mag mag_err\n1 10.0 0.1\n2 10.1 0.1\n"
    volc = read_lightcurve(io.StringIO(text_in), format="dat")
    buf = io.BytesIO()
    volc.write_votable(buf, "t", binary=False)
    text = buf.getvalue().decode()
    assert '<GROUP ID="measure_mag" name="measure">' in text
    assert '<FIELDref ref="mag_err" ucd="stat.error;phot.mag"/>' in text
    assert "Built by the reader from column names" in text
