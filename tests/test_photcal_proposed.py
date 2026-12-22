"""Calibrations of the proposed annotation: a column may have several (proposal, 3.3)."""

import io

import numpy as np
import pytest
from astropy.table import Column, Table

from volightcurve import PhotCal, PhotDM, VOLightCurve, write_vo_lightcurve
from declared_measurements import declared


def _volc():
    table = Table([
        Column(np.arange(3.0), name="t", meta={"ucd": "time.epoch"}),
        Column(np.ones(3), name="g_flux", unit="electron/s", meta={"ucd": "phot.flux"}),
    ])
    return VOLightCurve.from_table(table)


def test_nothing_is_chosen_among_several_calibrations():
    volc = _volc()
    pogson = PhotDM(photcal=PhotCal(zp_flux=1.0, zp_flux_unit="electron.s-1", zp_mag=25.6237))
    linear = PhotDM(photcal=PhotCal(zp_flux=3328.164, zp_flux_unit="Jy"))
    volc.calibrations["g_flux"] = [pogson, linear]
    with pytest.raises(ValueError, match="2 calibrations"):
        volc.calibration_of("g_flux")
    assert "2 calibrations" in volc.conversion_problems("g_flux")[0]


def test_writer_refuses_a_calibration_that_is_not_a_list():
    volc = _volc()
    photdm = PhotDM(photcal=PhotCal(zp_flux=1.0, zp_flux_unit="electron.s-1", zp_mag=25.6237))
    with pytest.raises(TypeError, match="list of PhotDM"):
        write_vo_lightcurve(io.BytesIO(), volc.table, "t", timeorigin=0.0, calibrations={"g_flux": photdm})


def _write(calibrations, table=None) -> str:
    buf = io.BytesIO()
    table = table or _volc().table
    write_vo_lightcurve(buf, table, "t", timeorigin=0.0, binary=False, **declared(table, calibrations))
    return buf.getvalue().decode()


def _param(text, name):
    import re

    found = re.search(rf'<PARAM [^>]*name="{name}"[^>]*/>', text)
    return found.group(0) if found else None


def test_photcal_params_follow_the_proposal():
    """Proposal 3.3: zero-point flux UCD by its unit, type as a word, referenceMagnitude."""
    jy = PhotDM(photcal=PhotCal(zp_flux=3631.0, zp_flux_unit="Jy"))
    text = _write({"g_flux": [jy]})
    assert 'name="PHOTCAL"' in text
    assert 'ucd="phot.flux.density;arith.zp"' in _param(text, "zeroPointFlux")
    assert 'value="Pogson"' in _param(text, "zeroPointType")
    ref = _param(text, "referenceMagnitude")
    assert 'value="0' in ref and 'ucd="phot.mag"' in ref and 'unit="mag"' in ref
    electrons = PhotDM(photcal=PhotCal(zp_flux=1.0, zp_flux_unit="electron.s-1", zp_mag=25.6237))
    text = _write({"g_flux": [electrons]})
    assert 'ucd="phot.flux;arith.zp"' in _param(text, "zeroPointFlux")
    assert 'value="25.6237"' in _param(text, "referenceMagnitude")


def test_asinh_calibration_round_trip_keeps_its_type_and_softening():
    """Known issue 6: an asinh calibration is no longer read as Pogson."""
    from volightcurve import AsinhZeroPoint

    zero_point = AsinhZeroPoint(zp_flux=3631.0, zp_flux_unit="Jy", softening_parameter=1.4e-10)
    text = _write({"g_flux": [PhotDM(photcal=PhotCal(zero_point=zero_point))]})
    soft = _param(text, "softeningParameter")
    assert 'unit=""' in soft and 'ucd="phot.calib"' in soft
    back = VOLightCurve(io.BytesIO(text.encode())).calibration_of("g_flux").photcal.zero_point
    assert isinstance(back, AsinhZeroPoint) and back.softening_parameter == pytest.approx(1.4e-10)
    with pytest.raises(ValueError, match="no softening parameter"):
        _write({"g_flux": [PhotDM(photcal=PhotCal(zero_point=AsinhZeroPoint(zp_flux=1.0, zp_flux_unit="Jy")))]})


def test_zero_point_type_as_an_integer_is_read():
    """Proposal 3.3: readers also accept the PhotDM integers (2 = LinearFlux)."""
    from volightcurve import LinearFluxZeroPoint

    text = _write({"g_flux": [PhotDM(photcal=PhotCal(zp_flux=3631.0, zp_flux_unit="Jy"))]})
    text = text.replace('value="Pogson"', 'value="2"')
    back = VOLightCurve(io.BytesIO(text.encode())).calibration_of("g_flux").photcal.zero_point
    assert isinstance(back, LinearFluxZeroPoint)
