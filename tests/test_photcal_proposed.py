"""Calibrations of the proposed annotation: a column may have several (proposal, 3.3)."""

import io

import numpy as np
import pytest
from astropy.table import Column, Table

from volightcurve import PhotCal, PhotDM, VOLightCurve, write_vo_lightcurve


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
