"""Reading the measure groups of the proposed annotation (proposal 3.2, 3.3; step 3)."""

import io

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
    # Only the LinearFlux unit check of conversion_problems, known and left to step 4.
    assert volc.calibration_problems() == {
        "g_flux": ["Flux column unit (electron / s) is not equivalent to the zero-point flux unit (Jy)."]
    }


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
