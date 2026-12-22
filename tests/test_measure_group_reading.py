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
    format, which holds one set of keywords, refuses and names them."""
    from volightcurve import write_lightcurve
    from volightcurve.io_errors import LightcurveIOError
    from volightcurve.suggestions import suggestions_for_missing

    table, calibrations, measurements = _gaia_like()
    volc = _read(_written(table, calibrations, measurements))
    assert "g_flux" not in suggestions_for_missing(volc).get("calibration", {})
    again = _read(write_lightcurve(volc, "votable_text").decode())
    assert len(again.calibrations["g_flux"]) == 3
    with pytest.raises(LightcurveIOError, match="3 calibrations.*GAIA/GAIA4.G/Vega/v3.5"):
        write_lightcurve(volc, "csv")
