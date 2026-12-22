"""Reading the measure groups of the proposed annotation (proposal 3.2, 3.3; step 3)."""

import io

import pytest

from test_measure_group import _gaia_like, _written

from volightcurve import VOLightCurve


def _read(text: str) -> VOLightCurve:
    return VOLightCurve(io.BytesIO(text.encode()))


def test_round_trip_keeps_measurements_calibrations_and_identifiers():
    table, calibrations, measurements = _gaia_like()
    volc = _read(_written(table, calibrations, measurements))
    assert volc.measurements_from == "measure_groups"
    (measurement,) = volc.measurements
    assert dict(measurement.members) == dict(measurements[0].members)
    assert measurement.group_id == "measure_g_flux"
    read = volc.calibrations["g_flux"]
    assert [p.photcal.identifier for p in read] == [p.photcal.identifier for p in calibrations["g_flux"]]
    assert [p.photcal.zero_point.type_word for p in read] == ["Pogson", "Pogson", "LinearFlux"]
    # Step 4a: the LinearFlux group calibrates the column in e-/s as PhotDM's measurement.
    assert volc.calibration_problems() == {}


def _two_bands() -> VOLightCurve:
    """V and R magnitudes, each with its error, one time; errors in no PHOTCAL group."""
    import numpy as np
    from astropy.table import Column, Table

    from volightcurve import Measurement, PhotCal, PhotDM, PhotometryFilter

    def band(name):
        return [PhotDM(photcal=PhotCal(zp_flux=1.0, zp_flux_unit="Jy", zp_mag=0.0),
                       photometry_filter=PhotometryFilter(filter_id=f"Generic/Bessell.{name}", name=name))]

    columns = [Column(np.arange(2.0), name="obs_time", meta={"ucd": "time.epoch"})]
    for name in ("v", "r"):
        columns += [Column(np.ones(2), name=f"{name}_mag", unit="mag", meta={"ucd": "phot.mag;em.opt"}),
                    Column(np.ones(2), name=f"{name}_mag_error", unit="mag", meta={"ucd": "stat.error;phot.mag"})]
    return _read(_written(Table(columns), {"v_mag": band("V"), "r_mag": band("R")}, [
        Measurement({"v_mag": "phot.mag", "v_mag_error": "stat.error;phot.mag", "obs_time": "time.epoch"}),
        Measurement({"r_mag": "phot.mag", "r_mag_error": "stat.error;phot.mag", "obs_time": "time.epoch"})]))


def _with_measure_group(fieldrefs: str) -> str:
    table, calibrations, measurements = _gaia_like()
    text = _written(table, calibrations, measurements)
    start = text.index('<GROUP ID="measure_g_flux"')
    end = text.index("</GROUP>", start) + len("</GROUP>")
    return text[:start] + f'<GROUP ID="m" name="Measure">{fieldrefs}</GROUP>' + text[end:]


def test_fieldref_without_ucd_takes_the_field_ucd_and_says_so():
    volc = _read(_with_measure_group('<FIELDref ref="g_flux"/><FIELDref ref="g_obs_time" ucd="time.epoch"/>'))
    (measurement,) = volc.measurements
    assert measurement.members["g_flux"] == "phot.flux;em.opt"  # the FIELD's UCD
    assert "the role of g_flux in measure GROUP 'm' was taken from its FIELD UCD" in volc.table.meta["description"]


def test_invalid_measure_group_is_kept_and_reported():
    volc = _read(_with_measure_group('<FIELDref ref="g_flux" ucd="phot.flux"/><FIELDref ref="nope" ucd="time.epoch"/>'))
    (measurement,) = volc.measurements
    assert list(measurement.members) == ["g_flux"]
    problems = volc.calibration_problems()["measure GROUP 'm'"]
    assert "Its FIELDref 'nope' names no FIELD; the member is left out." in problems
    assert any("no time member" in text for text in problems)


def test_a_column_with_several_calibrations_is_read_suggested_and_saved_honestly():
    """Suggestions skip it (it has calibrations); a VOTable keeps all of them; a text
    format holds one set of keywords, so it gets none rather than a false one
    (conventions 5.16); a .dat that could not be read back is refused."""
    from volightcurve import write_lightcurve
    from volightcurve.io_errors import LightcurveIOError
    from volightcurve.suggestions import suggestions_for_missing

    table, calibrations, measurements = _gaia_like()
    volc = _read(_written(table, calibrations, measurements))
    assert "g_flux" not in suggestions_for_missing(volc).get("calibration", {})
    again = _read(write_lightcurve(volc, "votable_text").decode())
    assert len(again.calibrations["g_flux"]) == 3
    text = write_lightcurve(volc, "csv").decode()
    assert "ZP_" not in text and "FILTER" not in text
    dat = write_lightcurve(volc, "ascii.commented_header").decode()  # one value: readable
    assert "ZP_" not in dat and "FILTER" not in dat

    # Two bands: a .dat could not be read back, so it is refused.
    two = _two_bands()
    text = write_lightcurve(two, "csv").decode()
    assert "ZP_" not in text and "FILTER" not in text
    with pytest.raises(LightcurveIOError, match="could not be read back"):
        write_lightcurve(two, "ascii.commented_header")


def test_links_come_from_the_measure_groups_only():
    """Proposal style first: the error and time of a value are those of its measure group.
    The photcal pairing is not tried (it would find no error: errors are in no group)."""
    volc = _two_bands()
    assert volc.measurements_from == "measure_groups"
    for band in ("v", "r"):
        link = volc.error_link(f"{band}_mag")
        assert (link.column, link.how, "measure group" in link.reason) == (f"{band}_mag_error", "same_group", True)
        assert volc.time_link(f"{band}_mag").column == "obs_time"


def test_a_main_calibration_is_written_with_meta_main_and_read_back():
    """Conventions 5.18 (our experiment): one group per column may carry meta.main."""
    table, calibrations, measurements = _gaia_like()
    calibrations["g_flux"][1].photcal.main = True  # the v3.5 group
    text = _written(table, calibrations, measurements)
    assert text.count('ucd="phot;meta.main"') == 1
    volc = _read(text)
    marked = [(r["identifier"], r["main"]) for r in volc.calibrations_of("g_flux")]
    assert marked == [("GAIA/GAIA4.G/Vega/v3.4", False), ("GAIA/GAIA4.G/Vega/v3.5", True),
                      ("GAIA/GAIA4.G/Jy", False)]
    calibrations["g_flux"][0].photcal.main = True
    with pytest.raises(ValueError, match="2 calibrations marked main"):
        _written(table, calibrations, measurements)
