"""Which error and time belong to a value column (``docs/conventions.md``, section 3).

The pairing is made once, when the reader upgrades a light curve to measurements;
afterwards the measurements give the links.
"""

from __future__ import annotations

import io

import numpy as np
import pytest
from astropy.table import Column, Table

from volightcurve import PhotCal, PhotDM, VOLightCurve, read_lightcurve, suggested_error_pairs

_UCDS = {
    "time": "time.epoch",
    "flux": "phot.flux;em.opt",
    "flux_error": "stat.error;phot.flux;em.opt",
    "mag": "phot.mag;em.opt",
    "mag_error": "stat.error;phot.mag;em.opt",
    "snr": "stat.snr;phot.flux",
}


def _volc(columns: dict[str, str], groups: list[list[str]] = ()) -> VOLightCurve:
    """A light curve with the photcal groups of the test, upgraded as the reader upgrades a
    VOTable without measure groups (``upgrade_votable``)."""
    from volightcurve.interpretation import upgrade_votable

    table = Table(
        [Column(np.ones(3), name=name, meta={"ucd": _UCDS[kind]}) for name, kind in columns.items()]
    )
    volc = VOLightCurve.from_table(table)
    volc.table.meta["description"] = ""
    volc.calibrations = {}  # only the groups of the test
    volc.measurements, volc.measurements_from, volc.pairing_problems = [], None, []
    for names in groups:
        photdm = PhotDM(photcal=PhotCal(zp_flux=1.0, zp_mag=0.0))
        volc.calibrations.update({name: [photdm] for name in names})
    upgrade_votable(volc)
    return volc


def _said(volc: VOLightCurve) -> str:
    return volc.table.meta["description"]


# Two fluxes with equal zero points in two groups. The names are no help on purpose.
_TWO = {"t": "time", "a": "flux", "b": "flux_error", "c": "flux", "d": "flux_error"}


def test_error_is_the_one_in_the_same_group():
    volc = _volc(_TWO, [["a", "d"], ["c", "b"]])
    assert (volc.error_link("a").column, volc.error_link("a").how) == ("d", "same_group")
    assert volc.error_link("c").column == "b"
    # The error lost its calibration: the measurement ties it to its value.
    assert volc.columns_in_group("a") == ["a"]
    assert "calibration not kept for column d" in _said(volc)


def test_flux_and_magnitude_in_one_group_are_one_measurement_with_their_own_errors():
    kinds = {"t": "time", "f": "flux", "m": "mag", "e1": "mag_error", "e2": "flux_error"}
    volc = _volc(kinds, [["f", "m", "e1", "e2"]])
    assert len(volc.measurements) == 1
    assert set(volc.measurements[0].members) == {"t", "f", "m", "e1", "e2"}
    assert volc.error_link("f").column == "e2"
    assert volc.error_link("m").column == "e1"


@pytest.mark.parametrize("group", [["a", "b", "c", "d"], ["a", "b", "c"], ["a", "b", "d"]])
def test_two_values_or_two_errors_in_one_group_give_no_error(group):
    volc = _volc(_TWO, [group])
    assert volc.error_link("a").column is None
    assert "a without an error (The photcal group of 'a' has" in _said(volc)


@pytest.mark.parametrize("groups", [[], [["f"]]])
def test_the_only_value_and_the_only_unlinked_error_are_a_pair(groups):
    volc = _volc({"t": "time", "f": "flux", "x": "flux_error"}, groups)
    assert volc.error_link("f").column == "x"
    assert "measurement of f built with f, x, t" in _said(volc)


def test_an_error_in_another_group_is_not_paired():
    volc = _volc({"t": "time", "f": "flux", "x": "flux_error"}, [["f"], ["x"]])
    assert volc.error_link("f").column is None
    assert "measurement of f built with f, t" in _said(volc)


def test_names_are_not_used():
    volc = _volc({"t": "time", "flux": "flux", "flux_err": "flux_error", "flux2": "flux"})
    assert volc.error_link("flux").column is None
    assert "flux without an error" in _said(volc)


def test_error_of_another_kind_is_not_taken():
    link = _volc({"t": "time", "m": "mag", "x": "flux_error"}).error_link("m")
    assert (link.column, link.how) == (None, "none")


def test_time_in_the_group_then_the_only_one_then_ambiguous():
    kinds = {"t1": "time", "t2": "time", "a": "flux", "b": "flux"}
    volc = _volc(kinds, [["t2", "a"], ["b"]])
    assert (volc.time_link("a").column, volc.time_link("a").how) == ("t2", "same_group")
    assert volc.time_link("b").column is None
    assert "no measurement for column b" in _said(volc)
    assert _volc(kinds, [["t1", "t2", "a"]]).time_link("a").column is None
    assert _volc({"t": "time", "a": "flux"}).time_link("a").column == "t"
    assert _volc({"a": "flux"}).time_link("a").how == "none"


def test_only_value_columns_have_links():
    volc = _volc({"t": "time", "f": "flux", "x": "flux_error", "s": "snr"})
    for name in ("t", "x", "s"):
        with pytest.raises(ValueError, match="not a flux or magnitude column"):
            volc.error_link(name)
        with pytest.raises(ValueError, match="not a flux or magnitude column"):
            volc.time_link(name)
    with pytest.raises(KeyError):
        volc.error_link("missing")
    assert volc.columns_in_group("f") == []


@pytest.mark.parametrize(
    "group, reported",
    [
        (["a", "b", "c", "d"], {"a", "b", "c", "d"}),
        (["a", "c"], {"a", "c"}),  # two values, no error
        (["a", "b", "d"], {"a", "b", "d"}),  # one value, two errors
        (["t", "a", "b"], set()),
    ],
)
def test_calibration_problems_reports_a_group_with_two_of_a_kind(group, reported):
    problems = _volc(_TWO, [group]).calibration_problems()
    crowded = {name for name, texts in problems.items() if any("at most one flux" in t for t in texts)}
    assert crowded == reported


def test_one_flux_and_one_magnitude_with_errors_in_one_group_are_not_reported():
    kinds = {"f": "flux", "fe": "flux_error", "m": "mag", "me": "mag_error", "s": "snr"}
    problems = _volc(kinds, [list(kinds)]).calibration_problems()
    assert not any("at most one" in text for texts in problems.values() for text in texts)


def test_two_fluxes_in_two_equal_groups_are_not_reported():
    problems = _volc(_TWO, [["a", "b"], ["c", "d"]]).calibration_problems()
    assert not any("at most one" in text for texts in problems.values() for text in texts)


# --- Guesses from names (docs/conventions.md, section 4): suggested, never applied ---------


def _pairs(volc) -> dict[str, str]:
    return {column: found["error"] for column, found in suggested_error_pairs(volc).items()}


def test_pairs_are_suggested_from_names_for_an_ambiguous_group():
    """The genuine Gaia DR4 CCD layout: SM and AF columns in one group."""
    kinds = {f"{p}_{k}": k for p in ("sm", "af") for k in ("time", "flux", "flux_error", "mag")}
    volc = _volc(kinds, [list(kinds)])
    before = dict(volc.calibrations)
    assert _pairs(volc) == {"sm_flux": "sm_flux_error", "af_flux": "af_flux_error"}
    found = suggested_error_pairs(volc)["af_flux"]
    assert found["problem"] == volc.error_link("af_flux").reason and "'af_flux_error'" in found["reason"]
    assert "no measurement for column af_flux (The photcal group of 'af_flux' has 2 time" in _said(volc)
    assert volc.calibrations == before and volc.error_link("af_flux").column is None


@pytest.mark.parametrize(
    "errors",
    [("flux_err", "flux2_err"), ("FLUXERR", "FLUX2ERR"), ("e_flux", "e_flux2"), ("sigma_flux", "sigma-flux2")],
)
def test_spellings_of_error_names(errors):
    volc = _volc({"flux": "flux", "flux2": "flux", errors[0]: "flux_error", errors[1]: "flux_error"})
    assert _pairs(volc) == {"flux": errors[0], "flux2": errors[1]}


def test_numbered_columns_of_our_own_text_files():
    kinds = {"mag-1": "mag", "mag-2": "mag", "mag_err-1": "mag_error", "mag_err-2": "mag_error"}
    assert _pairs(_volc(kinds)) == {"mag-1": "mag_err-1", "mag-2": "mag_err-2"}


def test_nothing_is_suggested_when_unclear_or_when_the_file_answers():
    two_fit = {"flux": "flux", "flux2": "flux", "flux_err": "flux_error", "flux_sigma": "flux_error"}
    assert _pairs(_volc(two_fit)) == {}
    # One error for two columns whose names differ only in the separator.
    assert _pairs(_volc({"a_b": "flux", "a-b": "flux", "a_b_err": "flux_error"})) == {}
    assert _pairs(_volc({"x": "flux", "y": "flux", "z": "flux_error"})) == {}
    declared = {"t": "time", "flux": "flux", "flux2": "flux", "flux_err": "flux_error", "flux2_err": "flux_error"}
    assert _pairs(_volc(declared, [["flux", "flux2_err"], ["flux2", "flux_err"]])) == {}


def _read_text(text: str, filename: str = "curve.dat") -> VOLightCurve:
    return read_lightcurve(io.BytesIO(text.encode()), filename=filename)


@pytest.mark.parametrize(
    "text, filename",
    [
        ("# jd phot flux_error label\n2459000.0 12.1 0.01 a\n2459001.0 12.2 0.02 b\n", "curve.dat"),
        ("jd,phot,flux_error\n2459000.0,12.1,0.01\n2459001.0,12.2,0.02\n", "curve.csv"),
    ],
)
def test_flux_error_of_phot_in_a_text_file_is_a_magnitude_error(text, filename):
    volc = _read_text(text, filename)
    assert volc.error_link("phot").column == "flux_error"
    assert volc.table["flux_error"].info.meta["ucd"] == "stat.error;phot.mag"
    assert str(volc.table["flux_error"].unit) == "mag"
    description = volc.table.meta["description"]
    assert "column flux_error was taken as the magnitude error of phot" in description
    assert "stat.error;phot.flux" not in description


@pytest.mark.parametrize("extra", ["flux", "mag", "other_err"])
def test_flux_error_stays_a_flux_error_next_to_another_column(extra):
    volc = _read_text(f"jd,phot,{extra},flux_error\n2459000.0,12.1,5.0,0.01\n", "curve.csv")
    assert volc.table["flux_error"].info.meta["ucd"] == "stat.error;phot.flux"


def test_flux_error_of_phot_is_not_guessed_for_a_declared_flux_or_a_votable():
    table = Table({"jd": [2459000.0], "phot": [5.0], "flux_error": [0.1]})
    table["phot"].info.meta = {"ucd": "phot.flux"}
    assert VOLightCurve.from_table(table).table["flux_error"].info.meta["ucd"] == "stat.error;phot.flux"
    table = Table({"jd": [2459000.0], "phot": [12.0], "flux_error": [0.1]})
    table["flux_error"].info.meta = {"ucd": "stat.error;phot.flux"}
    assert VOLightCurve.from_table(table).table["flux_error"].info.meta["ucd"] == "stat.error;phot.flux"
    raw = b"""<?xml version="1.0"?><VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
<RESOURCE><TABLE><FIELD name="jd" datatype="double"/><FIELD name="phot" datatype="double"/>
<FIELD name="flux_error" datatype="double"/><DATA><TABLEDATA><TR><TD>2459000</TD><TD>12</TD><TD>0.1</TD></TR>
</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>"""
    volc = VOLightCurve(io.BytesIO(raw))
    assert volc.error_link("phot").column is None


@pytest.mark.parametrize("name", ["err", "Error", "sigma", "uncert", "phot_err"])
def test_error_with_a_bare_name_gets_the_kind_of_the_photometry(name):
    volc = _read_text(f"# jd mag {name}\n2459000.0 12.1 0.01\n2459001.0 12.2 0.02\n")
    assert volc.error_link("mag").column == name
    assert str(volc.table[name].unit) == "mag"
    assert volc.get_label_colnames() == []
    assert f"column {name} was taken as the magnitude error of mag" in volc.table.meta["description"]

    volc = _read_text(f"# jd flux {name}\n2459000.0 120.0 1.5\n2459001.0 121.0 1.5\n")
    assert volc.error_link("flux").column == name
    assert volc.table[name].unit is None  # the unit of a flux is never guessed


def test_bare_error_name_next_to_two_magnitudes_is_not_guessed():
    volc = _read_text("jd,Bmag,Vmag,err\n2459000.0,12.1,11.0,0.01\n", "curve.csv")
    assert volc.error_link("Bmag").column is None and volc.error_link("Vmag").column is None


def test_groups_of_columns_with_upper_case_names_are_found():
    volc = _volc(
        {"T": "time", "G_FLUX": "flux", "G_ERR": "flux_error", "B_FLUX": "flux", "B_ERR": "flux_error"},
        [["T", "G_FLUX", "G_ERR"], ["B_FLUX", "B_ERR"]],
    )
    assert volc.error_link("G_FLUX").column == "G_ERR"
    assert volc.error_link("B_FLUX").column == "B_ERR"
    assert volc.columns_in_group("G_FLUX") == ["G_FLUX"]


def test_names_that_differ_only_in_case_are_two_columns():
    volc = _volc({"t": "time", "MAG": "mag", "mag": "mag", "err": "mag_error"}, [["mag", "err"]])
    assert volc.columns_in_group("MAG") == []
    assert volc.error_link("mag").column == "err"
