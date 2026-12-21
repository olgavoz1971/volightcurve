"""The measurement of the proposed annotation (proposal, section 3.2)."""

from volightcurve import Measurement, role_of_ucd
from volightcurve.measurement import ERROR, FLAG, FLUX, MAG, SNR, SYS_ERROR, TIME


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
    assert role_of_ucd("meta.number") is None
    assert role_of_ucd("phot.fluxes") is None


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
        "n_obs": "meta.number",
    })
    problems = " ".join(m.problems())
    assert "more than one flux value" in problems
    assert "'mag_err'" in problems and "belongs to no value" in problems
    assert "'n_obs'" in problems and "not a role" in problems


def test_one_error_of_each_role_per_value():
    m = Measurement({
        "flux": "phot.flux",
        "err_a": "stat.error;phot.flux",
        "err_b": "stat.error;phot.flux",
        "sys": "stat.error.sys;phot.flux",
    })
    assert len(m.problems()) == 1
    assert "two members of the same role" in m.problems()[0]
