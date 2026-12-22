"""A flux or magnitude column with a calibration but no unit is reported before converting."""

import io

import pytest
from astropy.table import Table

from volightcurve import PhotCal, PhotDM, PhotCalError, VOLightCurve, write_vo_lightcurve
from declared_measurements import declared


def _issued_flux_without_unit() -> VOLightCurve:
    """Writes and reads a product whose flux column has no unit but a dimensionless zero point.

    Returns:
        VOLightCurve: The product read back from the written VOTable.
    """
    table = Table({"jd": [1.0, 2.0, 3.0], "flux": [1.0, 0.9, 1.1]})
    table["jd"].unit = "d"
    table["jd"].info.meta = {"ucd": "time.epoch"}
    table["flux"].info.meta = {"ucd": "phot.flux;em.opt"}
    photdm = PhotDM(photcal=PhotCal(zp_flux=1.0, zp_flux_unit="", zp_mag=11.0, mag_sys="Vega"))
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer, table, "t", timescale="TDB", timeorigin=0.0, refposition="BARYCENTER",
        **declared(table, {"flux": [photdm]}),
    )
    return VOLightCurve(io.BytesIO(buffer.getvalue()), strict=True)


def test_conversion_problems_names_the_missing_flux_unit():
    """The problem is visible before the conversion, with the sentence the user needs."""
    volc = _issued_flux_without_unit()
    problems = volc.conversion_problems("flux")
    assert len(problems) == 1
    assert "flux column has no unit" in problems[0]
    assert "Nothing is assumed" in problems[0]


def test_check_units_reports_the_column():
    """``check_units`` lists the column that has a calibration but no unit."""
    volc = _issued_flux_without_unit()
    report = volc.check_units()["column:flux"]
    assert report.unit is None and not report.ok


def test_conversion_refuses_with_the_same_reason():
    """The conversion raises the listed problem, not a late unit error."""
    volc = _issued_flux_without_unit()
    with pytest.raises(PhotCalError, match="no unit"):
        volc.add_mag_column_from_flux("flux", "m")


def test_declaring_the_unit_clears_the_problem():
    """Once the user declares the unit, the column converts."""
    volc = _issued_flux_without_unit()
    volc.table["flux"].unit = ""
    assert volc.conversion_problems("flux") == []
    volc.add_mag_column_from_flux("flux", "m")
    assert len(volc.table["m"]) == 3
