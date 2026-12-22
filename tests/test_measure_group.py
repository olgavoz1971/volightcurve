"""The measurement of the proposed annotation (proposal, section 3.2)."""

from volightcurve import Measurement, role_of_ucd
from volightcurve.measurement import ERROR, FLAG, FLUX, MAG, SNR, SYS_ERROR, TIME, VALUE


def test_roles_from_the_first_word_of_the_role_ucd():
    assert role_of_ucd("phot.flux") == FLUX
    assert role_of_ucd("phot.flux.density;em.opt") == FLUX
    assert role_of_ucd("phot.mag;em.opt.V") == MAG
    assert role_of_ucd("stat.error;phot.flux") == ERROR
    assert role_of_ucd("stat.error.sys;phot.mag") == SYS_ERROR
    assert role_of_ucd("stat.snr;phot.flux") == SNR
    assert role_of_ucd("time.epoch;meta.main") == TIME
    assert role_of_ucd("time.start") == TIME
    assert role_of_ucd("meta.code.qual") == FLAG
    assert role_of_ucd("instr.background") == VALUE  # correction 2: any other quantity
    assert role_of_ucd("phot.fluxes") == VALUE
    assert role_of_ucd("") is None


def test_gaia_like_measurement_is_valid():
    m = Measurement({
        "g_flux": "phot.flux",
        "g_flux_error": "stat.error;phot.flux",
        "g_flux_over_error": "stat.snr;phot.flux",
        "g_mag": "phot.mag",
        "g_obs_time": "time.epoch;meta.main",
        "rejected_by_photometry": "meta.code.qual",
        "rejected_by_variability": "meta.code.qual",
    })
    assert m.problems() == []
    assert m.value_of("g_flux_error") == "g_flux"
    assert m.value_of("g_flux_over_error") == "g_flux"
    assert m.columns(FLAG) == ["rejected_by_photometry", "rejected_by_variability"]


def test_problems_are_listed_not_repaired():
    m = Measurement({
        "sap_flux": "phot.flux",
        "pdcsap_flux": "phot.flux",
        "mag_err": "stat.error;phot.mag",
    })
    problems = " ".join(m.problems())
    assert "more than one value" in problems
    assert "'mag_err'" in problems and "belongs to no value" in problems
    assert Measurement({"t": "time.epoch"}).problems() == ["The measurement has no value."]


def test_background_is_a_measurement_and_related_to_the_flux():
    """Correction 2: TESS SAP_BKG is a measurement of its own, linked from SAP_FLUX."""
    background = Measurement({
        "SAP_BKG": "instr.background",
        "SAP_BKG_ERR": "stat.error;instr.background",
        "TIME": "time.epoch",
    })
    sap = Measurement({"SAP_FLUX": "phot.flux", "SAP_FLUX_ERR": "stat.error;phot.flux",
                       "TIME": "time.epoch"}, related=(background,))
    assert background.problems() == [] and sap.problems() == []
    assert background.values() == ["SAP_BKG"]
    assert background.value_of("SAP_BKG_ERR") == "SAP_BKG"
    assert sap.related[0] is background


def test_one_error_of_each_role_per_value():
    m = Measurement({
        "flux": "phot.flux",
        "err_a": "stat.error;phot.flux",
        "err_b": "stat.error;phot.flux",
        "sys": "stat.error.sys;phot.flux",
    })
    assert len(m.problems()) == 1
    assert "two members of the same role" in m.problems()[0]


def _gaia_like():
    import numpy as np
    from astropy.table import Column, Table

    from volightcurve import LinearFluxZeroPoint, PhotCal, PhotDM

    table = Table([
        Column(np.arange(2.0), name="g_obs_time", meta={"ucd": "time.epoch"}),
        Column(np.ones(2), name="g_flux", unit="electron/s", meta={"ucd": "phot.flux;em.opt"}),
        Column(np.ones(2), name="g_flux_error", unit="electron/s", meta={"ucd": "stat.error;phot.flux;em.opt"}),
        Column(np.ones(2), name="bkg", unit="electron/s", meta={"ucd": "instr.background"}),
        Column([False, True], name="rejected", meta={"ucd": "meta.code.status"}),
    ])

    def pogson(ref, identifier):
        return PhotDM(photcal=PhotCal(zp_flux=1.0, zp_flux_unit="electron.s-1", zp_mag=ref, identifier=identifier))

    linear = PhotDM(photcal=PhotCal(identifier="G_linear", zero_point=LinearFluxZeroPoint(
        zp_flux=3328.164, zp_flux_unit="Jy", zp_mag=1.77615e10, zp_mag_unit="electron.s-1")))
    calibrations = {"g_flux": [pogson(25.6237, "G_pogson_v3.4"), pogson(25.6273, "G_pogson_v3.5"), linear]}
    background = Measurement({"bkg": "instr.background", "g_obs_time": "time.epoch"})
    flux = Measurement({"g_flux": "phot.flux", "g_flux_error": "stat.error;phot.flux",
                        "g_obs_time": "time.epoch", "rejected": "meta.code.qual"}, related=(background,))
    return table, calibrations, [flux, background]


def _written(table, calibrations, measurements) -> str:
    import io

    from volightcurve import write_vo_lightcurve

    buf = io.BytesIO()
    write_vo_lightcurve(buf, table, "t", timeorigin=0.0, binary=False,
                        calibrations=calibrations, measurements=measurements)
    return buf.getvalue().decode()


def test_writer_writes_measure_groups_and_several_calibrations():
    """Proposal 3.2 and 3.3, correction 2: values only in PHOTCAL, roles on FIELDrefs, related."""
    import re

    text = _written(*_gaia_like())
    photcal = re.findall(r'<GROUP ID="([^"]+)" name="PHOTCAL".*?</GROUP>', text, re.S)
    assert photcal == ["G_pogson_v3.4", "G_pogson_v3.5", "G_linear"]
    assert "g_flux_error" not in "".join(re.findall(r'name="PHOTCAL".*?</GROUP>', text, re.S))
    measure = re.search(r'<GROUP ID="measure_g_flux" name="measure">.*?</GROUP>', text, re.S).group(0)
    assert '<FIELDref ref="g_flux_error" ucd="stat.error;phot.flux"/>' in measure
    assert '<FIELDref ref="rejected" ucd="meta.code.qual"/>' in measure
    assert '<GROUP name="related" ref="measure_bkg"/>' in measure
    assert 'ucd="meta.code.status"' in text  # the FIELD keeps its own UCD
    assert not re.search(r'<FIELD [^>]*ref="(G_|photcal|measure)', text)


def test_writer_refuses_what_it_cannot_write():
    import pytest

    table, calibrations, measurements = _gaia_like()
    for photdm in calibrations["g_flux"]:
        photdm.photcal.identifier = None
    with pytest.raises(ValueError, match="several calibrations"):
        _written(table, calibrations, measurements)
    table, calibrations, measurements = _gaia_like()
    flux_only = Measurement(dict(measurements[0].members))  # no background measurement
    with pytest.raises(ValueError, match="value of no measurement"):
        _written(table, {**calibrations, "bkg": [calibrations["g_flux"][0]]}, [flux_only])
    with pytest.raises(ValueError, match="not among the measurements written"):
        _written(table, calibrations, measurements[:1])
