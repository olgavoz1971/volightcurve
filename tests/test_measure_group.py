"""The measurement of the proposed annotation (proposal, section 3.2)."""

from volightcurve import Measurement, role_of_ucd
from volightcurve.measurement import ANCILLARY, ERROR, FLAG, FLUX, MAG, SNR, SYS_ERROR, TIME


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
    assert role_of_ucd("instr.background") == ANCILLARY  # any other UCD
    assert role_of_ucd("time.duration;obs.exposure") == ANCILLARY
    assert role_of_ucd("phot.fluxes") == ANCILLARY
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
    assert m.owner_of("g_flux_error") == "g_flux"
    assert m.owner_of("g_flux_over_error") == "g_flux"
    assert m.columns(FLAG) == ["rejected_by_photometry", "rejected_by_variability"]


def test_problems_are_listed_not_repaired():
    m = Measurement({
        "sap_flux": "phot.flux",
        "pdcsap_flux": "phot.flux",
        "mag_err": "stat.error;phot.mag",
    })
    problems = " ".join(m.problems())
    assert "more than one value" in problems
    assert "'mag_err'" in problems and "belongs to no member" in problems
    assert "no time member" in problems
    assert "no value" in " ".join(Measurement({"t": "time.epoch"}).problems())


def test_background_is_an_ancillary_member_of_the_flux():
    """Proposal 3.2 and 5.3: TESS SAP_BKG and its error are ancillary members of SAP."""
    sap = Measurement({
        "SAP_FLUX": "phot.flux", "SAP_FLUX_ERR": "stat.error;phot.flux", "TIME": "time.epoch",
        "SAP_BKG": "instr.background", "SAP_BKG_ERR": "stat.error;instr.background",
    })
    assert sap.problems() == []
    assert sap.values() == ["SAP_FLUX"]
    assert sap.columns(ANCILLARY) == ["SAP_BKG"]
    assert sap.owner_of("SAP_BKG_ERR") == "SAP_BKG"
    assert sap.owner_of("SAP_FLUX_ERR") == "SAP_FLUX"


def test_error_of_two_ancillaries_of_one_kind_is_ambiguous():
    """Proposal, open issue 7: reported, not resolved."""
    m = Measurement({
        "flux": "phot.flux", "t": "time.epoch",
        "bkg_local": "instr.background", "bkg_global": "instr.background",
        "bkg_err": "stat.error;instr.background",
    })
    assert m.owners_of("bkg_err") == ["bkg_local", "bkg_global"]
    assert m.owner_of("bkg_err") is None
    assert "ambiguous" in " ".join(m.problems())


def test_one_error_of_each_role_per_value():
    m = Measurement({
        "flux": "phot.flux",
        "err_a": "stat.error;phot.flux",
        "err_b": "stat.error;phot.flux",
        "sys": "stat.error.sys;phot.flux",
        "t": "time.epoch",
    })
    assert len(m.problems()) == 1
    assert "two members of the same role" in m.problems()[0]


def _gaia_like():
    import numpy as np
    from astropy.table import Column, Table

    from volightcurve import LinearFluxZeroPoint, PhotCal, PhotDM, PhotometryFilter

    table = Table([
        Column(np.arange(2.0), name="g_obs_time", meta={"ucd": "time.epoch"}),
        Column(np.ones(2), name="g_flux", unit="electron/s", meta={"ucd": "phot.flux;em.opt"}),
        Column(np.ones(2), name="g_flux_error", unit="electron/s", meta={"ucd": "stat.error;phot.flux;em.opt"}),
        Column(np.ones(2), name="bkg", unit="electron/s", meta={"ucd": "instr.background"}),
        Column([False, True], name="rejected", meta={"ucd": "meta.code.status"}),
    ])

    band = PhotometryFilter(filter_id="GAIA/GAIA4.G")

    def pogson(ref, identifier):
        return PhotDM(photcal=PhotCal(zp_flux=1.0, zp_flux_unit="electron.s-1", zp_mag=ref, identifier=identifier),
                      photometry_filter=band)

    # Identifiers in PhotDM's suggested syntax, which is not an XML ID (made up for the test).
    linear = PhotDM(photcal=PhotCal(identifier="GAIA/GAIA4.G/Jy", zero_point=LinearFluxZeroPoint(
        zp_flux=3328.164, zp_flux_unit="Jy", zp_mag=1.77615e10, zp_mag_unit="electron.s-1")),
        photometry_filter=band)
    calibrations = {"g_flux": [pogson(25.6237, "GAIA/GAIA4.G/Vega/v3.4"),
                               pogson(25.6273, "GAIA/GAIA4.G/Vega/v3.5"), linear]}
    flux = Measurement({"g_flux": "phot.flux", "g_flux_error": "stat.error;phot.flux",
                        "g_obs_time": "time.epoch", "rejected": "meta.code.qual",
                        "bkg": "instr.background"})
    return table, calibrations, [flux]


def _written(table, calibrations, measurements) -> str:
    import io

    from volightcurve import write_vo_lightcurve

    buf = io.BytesIO()
    write_vo_lightcurve(buf, table, "t", timeorigin=0.0, binary=False,
                        calibrations=calibrations, measurements=measurements)
    return buf.getvalue().decode()


def test_writer_writes_measure_groups_and_several_calibrations():
    """Proposal 3.2 and 3.3: values only in PHOTCAL, photCalIdentifier, roles on FIELDrefs."""
    import re

    text = _written(*_gaia_like())
    photcal = re.findall(r'<GROUP ID="([^"]+)" name="PHOTCAL".*?</GROUP>', text, re.S)
    assert photcal == ["photcal_GAIA_GAIA4.G_Vega_v3.4", "photcal_GAIA_GAIA4.G_Vega_v3.5",
                       "photcal_GAIA_GAIA4.G_Jy"]
    groups = "".join(re.findall(r'name="PHOTCAL".*?</GROUP>', text, re.S))
    assert "g_flux_error" not in groups and '"bkg"' not in groups
    assert ('<PARAM arraysize="*" datatype="char" name="photCalIdentifier" ucd="meta.id" '
            'utype="photDM:PhotCal.identifier" value="GAIA/GAIA4.G/Vega/v3.5"/>') in groups
    measure = re.search(r'<GROUP ID="measure_g_flux" name="measure">.*?</GROUP>', text, re.S).group(0)
    assert '<FIELDref ref="g_flux_error" ucd="stat.error;phot.flux"/>' in measure
    assert '<FIELDref ref="rejected" ucd="meta.code.qual"/>' in measure
    assert '<FIELDref ref="bkg" ucd="instr.background"/>' in measure
    assert 'name="related"' not in text
    assert 'ucd="meta.code.status"' in text  # the FIELD keeps its own UCD
    assert not re.search(r'<FIELD [^>]*ref="(G_|photcal|measure)', text)


def test_writer_refuses_what_it_cannot_write():
    import pytest

    table, calibrations, measurements = _gaia_like()
    for photdm in calibrations["g_flux"]:
        photdm.photcal.identifier = None
    with pytest.raises(ValueError, match="3 calibrations: each needs its own"):
        _written(table, calibrations, measurements)
    table, calibrations, measurements = _gaia_like()
    calibrations["g_flux"][1].photcal.identifier = calibrations["g_flux"][0].photcal.identifier
    with pytest.raises(ValueError, match="each needs its own"):
        _written(table, calibrations, measurements)


def test_a_column_in_no_group_is_written_as_it_is():
    """A magnitude that is the value of no measurement and has no calibration (AAVSO
    ``cmag``) is written unchanged, in no group."""
    import re

    import numpy as np
    from astropy.table import Column

    table, calibrations, measurements = _gaia_like()
    table.add_column(Column(np.array([12.5, 12.6]), name="cmag", unit="mag", meta={"ucd": "phot.mag"}))
    text = _written(table, calibrations, measurements)
    assert re.search(r'<FIELD [^>]*name="cmag"[^>]*ucd="phot.mag"[^>]*unit="mag"', text) or re.search(
        r'<FIELD [^>]*name="cmag"[^>]*unit="mag"[^>]*ucd="phot.mag"', text)
    groups = "".join(re.findall(r"<GROUP .*?</GROUP>", text, re.S))
    assert '"cmag"' not in groups



def test_a_converted_column_joins_the_measurement_of_its_source():
    """Proposal 3.2: one value as a magnitude and a flux. A second flux of the same
    magnitude gets its own measurement with the time of its source."""
    import numpy as np
    from astropy import units as u
    from astropy.table import Table

    from volightcurve import assemble_volightcurve

    table = Table({"jd": np.array([2459000.0, 2459001.0]), "mag": np.array([12.1, 12.2]) * u.mag})
    volc = assemble_volightcurve(table, timeorigin=0.0, filter_name="V", zp_flux=3631.0, zp_flux_unit="Jy", zp_mag=0.0)
    volc.add_flux_column_from_mag("mag", new_col_name="flux")
    volc.add_flux_column_from_mag("mag", new_col_name="flux_2")
    assert [m.values() for m in volc.measurements] == [["mag", "flux"], ["flux_2"]]
    assert volc.measurements[1].columns("time") == ["jd"]
    assert all(not m.problems() for m in volc.measurements)
