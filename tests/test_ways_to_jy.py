"""Client methods of step 4b: calibrations_of, flags_of, ways_to_jy, to_jy (proposal 3.3).

Neutral test values in a "test band"; not a real passband.
"""

from __future__ import annotations

import astropy.units as u
import numpy as np
import pytest
from astropy.table import Table

from volightcurve import LinearFluxZeroPoint, Measurement, PhotCal, PhotDM, PhotometryFilter, VOLightCurve
from volightcurve.photcal_check import PhotCalError

RATE = u.ct / u.s


def _photdm(identifier: str, **zero_point) -> PhotDM:
    zero_point_object = zero_point.pop("zero_point", None)
    photcal = (
        PhotCal(zero_point=zero_point_object, identifier=identifier)
        if zero_point_object is not None
        else PhotCal(identifier=identifier, **zero_point)
    )
    return PhotDM(photcal=photcal, photometry_filter=PhotometryFilter(name="test band"))


def _volc() -> VOLightCurve:
    """A flux in ct/s with two calibrations, and its magnitude with one in Jy."""
    table = Table()
    table["t"] = np.array([1.0, 2.0])
    table["f"] = np.array([100.0, 400.0]) * RATE
    table["f_err"] = np.array([10.0, 20.0]) * RATE
    table["m"] = np.array([5.0, 3.494850021680094]) * u.mag
    table["q"] = np.array([0, 1])
    volc = VOLightCurve.from_table(table)
    to_mag = _photdm("TEST/test.B/mag", zp_flux=1.0, zp_flux_unit="ct.s**-1", zp_mag=10.0)
    linear = _photdm(
        "TEST/test.B/Jy",
        zero_point=LinearFluxZeroPoint(zp_flux=2.0, zp_flux_unit="Jy", zp_mag=4.0, zp_mag_unit="ct.s**-1"),
    )
    mag_in_jy = _photdm("TEST/test.B/Vega", zp_flux=1000.0, zp_flux_unit="Jy", zp_mag=0.0)
    volc.calibrations = {"f": [to_mag, linear], "m": [mag_in_jy]}
    volc.measurements = [
        Measurement({"f": "phot.flux", "f_err": "stat.error;phot.flux", "m": "phot.mag",
                     "t": "time.epoch", "q": "meta.code.qual"})
    ]
    return volc


def test_calibrations_and_flags_are_listed():
    volc = _volc()
    records = volc.calibrations_of("f")
    assert [(r["zero_point_type"], r["identifier"]) for r in records] == [
        ("Pogson", "TEST/test.B/mag"), ("LinearFlux", "TEST/test.B/Jy")
    ]
    assert volc.flags_of("f") == ["q"] and volc.flags_of("m") == ["q"]


def test_every_way_is_listed_and_the_client_chooses():
    volc = _volc()
    ways = volc.ways_to_jy("f")
    assert [w.kind for w in ways] == ["through_magnitude", "linear"]
    assert ways[0].via == "m"
    with pytest.raises(PhotCalError, match="2 ways"):
        volc.to_jy("f")
    linear = volc.to_jy("f", ways[1])
    np.testing.assert_allclose(linear.value.to_value(u.Jy), [50.0, 200.0])  # 2 Jy * f / 4
    np.testing.assert_allclose(linear.error.to_value(u.Jy), [5.0, 10.0])  # relative error kept
    through = volc.to_jy("f", ways[0].label)
    # m = 10 - 2.5 log10(f), then 1000 Jy * 10**(-0.4 m) = 0.1 Jy * f; relative error kept
    np.testing.assert_allclose(through.value.to_value(u.Jy), [10.0, 40.0])
    np.testing.assert_allclose(through.error.to_value(u.Jy), [1.0, 2.0])
    only = volc.to_jy("m")
    assert only.way.kind == "magnitude" and only.error is None  # m has no error member
    np.testing.assert_allclose(only.value.to_value(u.Jy), [10.0, 40.0])


def test_a_flux_density_is_a_way_as_it_is():
    table = Table()
    table["t"] = np.array([1.0])
    table["f"] = np.array([250.0]) * u.mJy
    table["f_err"] = np.array([5.0]) * u.mJy
    volc = VOLightCurve.from_table(table)
    volc.calibrations = {}
    volc.measurements = [Measurement({"f": "phot.flux", "f_err": "stat.error;phot.flux", "t": "time.epoch"})]
    result = volc.to_jy("f")
    assert result.way.kind == "as_is"
    assert result.value.to_value(u.Jy)[0] == pytest.approx(0.25)
    assert result.error.to_value(u.Jy)[0] == pytest.approx(0.005)
