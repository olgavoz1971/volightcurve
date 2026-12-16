"""Which error and time belong to a value column (``docs/conventions.md``, section 3)."""

from __future__ import annotations

import numpy as np
import pytest
from astropy.table import Column, Table

from volightcurve import PhotCal, PhotDM, VOLightCurve

_UCDS = {
    "time": "time.epoch",
    "flux": "phot.flux;em.opt",
    "flux_error": "stat.error;phot.flux;em.opt",
    "mag": "phot.mag;em.opt",
    "mag_error": "stat.error;phot.mag;em.opt",
    "snr": "stat.snr;phot.flux",
}


def _volc(columns: dict[str, str], groups: list[list[str]] = ()) -> VOLightCurve:
    """Builds a light curve from column names with their kinds, and photcal groups."""
    table = Table(
        [Column(np.ones(3), name=name, meta={"ucd": _UCDS[kind]}) for name, kind in columns.items()]
    )
    volc = VOLightCurve.from_table(table)
    volc.photdms = {}  # only the groups of the test
    for names in groups:
        photdm = PhotDM(photcal=PhotCal(zp_flux=1.0, zp_mag=0.0))
        volc.photdms.update({name: photdm for name in names})
    return volc


# Two fluxes with equal zero points in two groups. The names are no help on purpose.
_TWO = {"t": "time", "a": "flux", "b": "flux_error", "c": "flux", "d": "flux_error"}


def test_error_is_the_one_in_the_same_group():
    volc = _volc(_TWO, [["a", "d"], ["c", "b"]])
    assert (volc.error_link("a").column, volc.error_link("a").how) == ("d", "same_group")
    assert volc.error_link("c").column == "b"
    assert volc.columns_in_group("a") == ["a", "d"]


def test_flux_and_magnitude_in_one_group_keep_their_own_errors():
    kinds = {"f": "flux", "m": "mag", "e1": "mag_error", "e2": "flux_error"}
    volc = _volc(kinds, [list(kinds)])
    assert volc.error_link("f").column == "e2"
    assert volc.error_link("m").column == "e1"


@pytest.mark.parametrize("group", [["a", "b", "c", "d"], ["a", "b", "c"], ["a", "b", "d"]])
def test_two_values_or_two_errors_in_one_group_are_ambiguous(group):
    link = _volc(_TWO, [group]).error_link("a")
    assert (link.column, link.how) == (None, "ambiguous")
    assert "photcal group of 'a'" in link.reason


@pytest.mark.parametrize("groups", [[], [["f"]]])
def test_the_only_value_and_the_only_unlinked_error_are_a_pair(groups):
    link = _volc({"f": "flux", "x": "flux_error"}, groups).error_link("f")
    assert (link.column, link.how) == ("x", "only_one")


def test_an_error_in_another_group_is_not_paired():
    link = _volc({"f": "flux", "x": "flux_error"}, [["f"], ["x"]]).error_link("f")
    assert (link.column, link.how) == (None, "none")
    assert "another photcal group" in link.reason


def test_names_are_not_used():
    volc = _volc({"flux": "flux", "flux_err": "flux_error", "flux2": "flux"})
    assert volc.error_link("flux").how == "ambiguous"


def test_error_of_another_kind_is_not_taken():
    link = _volc({"m": "mag", "x": "flux_error"}).error_link("m")
    assert (link.column, link.how) == (None, "none")


def test_time_in_the_group_then_the_only_one_then_ambiguous():
    kinds = {"t1": "time", "t2": "time", "a": "flux", "b": "flux"}
    volc = _volc(kinds, [["t2", "a"], ["b"]])
    assert (volc.time_link("a").column, volc.time_link("a").how) == ("t2", "same_group")
    assert (volc.time_link("b").column, volc.time_link("b").how) == (None, "ambiguous")
    assert _volc(kinds, [["t1", "t2", "a"]]).time_link("a").how == "ambiguous"
    assert _volc({"t": "time", "a": "flux"}).time_link("a").how == "only_one"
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
