"""A declared UCD is never overwritten by the label guess (``docs/io_contract.md`` §8).

The guess takes only a column with no UCD, and only such a column receives
``meta.id``. Before, a VOTable that declared no label column had its first column
without a main role (here a signal-to-noise column, ``stat.snr;phot.flux``)
relabelled ``meta.id``: the column lost its UCD and became the label.
"""

from __future__ import annotations

import pytest

import io

from volightcurve import read_lightcurve, write_lightcurve
from volightcurve.columns import _column_ucd, get_label_colnames
from volightcurve.interpretation import guess_label_colnames

N_ROWS = 40


def _votable(extra_field: str = "", extra_cells=None) -> bytes:
    """One-band VOTable: time, magnitude, flux, flux error and SNR in one PHOTCAL group.

    No column has a label UCD. ``extra_field`` and ``extra_cells`` add one column.
    """
    rows = []
    for i in range(N_ROWS):
        cells = [1000.0 + i, 15.0 + 0.01 * i, 900.0 + i, 3.0, 50.0 if i % 2 else 60.0]
        if extra_cells is not None:
            cells.append(extra_cells[i])
        rows.append("<TR>" + "".join(f"<TD>{c}</TD>" for c in cells) + "</TR>")
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
<RESOURCE type="results">
<TIMESYS ID="ts" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"/>
<TABLE name="t">
<FIELD ID="g_obs_time" name="g_obs_time" datatype="double" unit="d" ucd="time.epoch" ref="ts"/>
<FIELD ID="g_mag" name="g_mag" datatype="double" unit="mag" ucd="phot.mag;em.opt"/>
<FIELD ID="g_flux" name="g_flux" datatype="double" unit="'electron'.s**-1" ucd="phot.flux"/>
<FIELD ID="g_flux_error" name="g_flux_error" datatype="double" unit="'electron'.s**-1" ucd="stat.error;phot.flux"/>
<FIELD ID="g_flux_over_error" name="g_flux_over_error" datatype="double" ucd="stat.snr;phot.flux"/>
{extra_field}
<GROUP name="PHOTCAL" ID="phot_sys-g" ucd="phot" utype="PhotDM:PhotCal">
<FIELDref ref="g_obs_time"/><FIELDref ref="g_mag"/><FIELDref ref="g_flux"/>
<FIELDref ref="g_flux_error"/><FIELDref ref="g_flux_over_error"/>
</GROUP>
<DATA><TABLEDATA>{"".join(rows)}</TABLEDATA></DATA>
</TABLE></RESOURCE></VOTABLE>""".encode()


def _read(payload: bytes):
    return read_lightcurve(io.BytesIO(payload), format="votable")


@pytest.mark.note_annotation
def test_signal_to_noise_column_keeps_its_ucd_and_is_not_the_label():
    volc = _read(_votable())
    assert _column_ucd(volc.table, "g_flux_over_error") == "stat.snr;phot.flux"
    assert get_label_colnames(volc.table) == []
    assert guess_label_colnames(volc.table) == []
    assert "label column" not in (volc.table.meta.get("description") or "")


@pytest.mark.note_annotation
def test_signal_to_noise_column_is_still_a_member_of_the_measurement():
    """Read, the group is one measurement; the flux error comes before the ratio (proposal 3.5)."""
    volc = _read(_votable())
    [measurement] = [m for m in volc.measurements if "g_mag" in m.members]
    assert measurement.members["g_flux_over_error"] == "stat.snr;phot.flux"
    assert "from g_flux_error and g_flux" in volc.derive_mag_error("g_mag").description


@pytest.mark.note_annotation
def test_any_declared_ucd_is_kept():
    volc = _read(
        _votable(
            '<FIELD ID="flags" name="flags" datatype="int" ucd="meta.code.qual"/>',
            [i % 3 for i in range(N_ROWS)],
        )
    )
    # meta.code.qual is a label-role UCD (it contains meta.code): declared, so rule 1.
    assert get_label_colnames(volc.table) == ["flags"]
    assert _column_ucd(volc.table, "flags") == "meta.code.qual"
    assert _column_ucd(volc.table, "g_flux_over_error") == "stat.snr;phot.flux"


@pytest.mark.note_annotation
def test_a_column_without_ucd_is_guessed_and_marked():
    volc = _read(
        _votable(
            '<FIELD ID="camera" name="camera" datatype="char" arraysize="*"/>',
            ["ba" if i < 20 else "bb" for i in range(N_ROWS)],
        )
    )
    assert get_label_colnames(volc.table) == ["camera"]
    assert _column_ucd(volc.table, "camera") == "meta.id"
    assert _column_ucd(volc.table, "g_flux_over_error") == "stat.snr;phot.flux"
    assert "column camera was marked as the label column" in volc.table.meta["description"]


def test_guessed_dat_label_is_declared_after_a_votable_round_trip():
    """Why ``meta.id`` is stored: the export carries the guess, so re-reading finds it."""
    payload = "# JD0 = 0\n# FILTER = V\n# jd mag mag_err plate\n" + "".join(
        f"{2459000.0 + i} {12.0 + 0.01 * i} 0.01 {'A' if i % 2 else 'B'}\n"
        for i in range(N_ROWS)
    )
    volc = read_lightcurve(io.BytesIO(payload.encode()), format="dat")
    assert _column_ucd(volc.table, "plate") == "meta.id"
    again = _read(write_lightcurve(volc, "votable_text"))
    assert get_label_colnames(again.table) == ["plate"]
