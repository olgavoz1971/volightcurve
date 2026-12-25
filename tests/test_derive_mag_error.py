"""Magnitude errors derived from the magnitude's measurement.

The file copies the layout of Gaia DR4 epoch photometry (for example
lc_1935008974466198016.vot): each band's flux, flux error, signal-to-noise ratio
(``g_flux_over_error``, UCD ``stat.snr;phot.flux;em.opt``, no unit) and magnitude are
FIELDrefs of the band's PHOTCAL group, whose zeroPointFlux is in Jy while the flux is
in e-/s and no zero-point magnitude is given. Pogson needs none of these values.

Read, each group with one flux and one magnitude becomes one measurement (proposal
3.2). The flux's own error comes first; its signal-to-noise ratio only when the flux has
no error (proposal 3.5, rule 4). The two are never compared.
"""

from __future__ import annotations

import io

import astropy.units as u
import numpy as np
import pytest

from volightcurve import read_lightcurve
from volightcurve.photdm import AsinhZeroPoint, PogsonZeroPoint

POGSON = 2.5 / np.log(10.0)

# name, UCD, unit (None: no unit), values of the three rows ("" is an empty cell)
FIELDS = [
    # G: SNR deliberately not flux/flux_error, to show that it wins unchecked.
    ("g_flux", "phot.flux;stat.mean", "'electron'.s**-1", ["1000.0", "2000.0", "3000.0"]),
    ("g_flux_error", "stat.error;phot.flux;em.opt", "'electron'.s**-1", ["10.0", "10.0", "10.0"]),
    ("g_flux_over_error", "stat.snr;phot.flux;em.opt", None, ["50.0", "0.0", ""]),
    ("g_mag", "phot.mag;em.opt", "mag", ["15.0", "14.2", "14.0"]),
    # RP: no SNR column, so flux error over flux.
    ("rp_flux", "phot.flux;stat.mean", "'electron'.s**-1", ["1000.0", "-5.0", ""]),
    ("rp_flux_error", "stat.error;phot.flux;em.opt.R", "'electron'.s**-1", ["10.0", "10.0", "10.0"]),
    ("rp_mag", "phot.mag;em.opt.R", "mag", ["14.5", "14.6", "14.7"]),
    # BP: stat.snr is not the first UCD word, so it is no signal-to-noise column.
    ("bp_quality", "meta.code;stat.snr", None, ["1", "2", "3"]),
    ("bp_mag", "phot.mag;em.opt.B", "mag", ["15.5", "15.6", "15.7"]),
    # X: a signal-to-noise column with a unit contradicts itself.
    ("x_snr", "stat.snr;phot.flux", "mag", ["20.0", "20.0", "20.0"]),
    ("x_mag", "phot.mag", "mag", ["16.0", "16.1", "16.2"]),
    # S: a flux without an error, and its signal-to-noise ratio with a unit.
    ("s_flux", "phot.flux;em.opt.V", "'electron'.s**-1", ["1000.0", "1000.0", "1000.0"]),
    ("s_snr", "stat.snr;phot.flux;em.opt.V", "mag", ["20.0", "20.0", "20.0"]),
    ("s_mag", "phot.mag;em.opt.V", "mag", ["16.0", "16.1", "16.2"]),
    # No calibration group.
    ("other_mag", "phot.mag", "mag", ["14.0", "14.1", "14.2"]),
]
GROUPS = {
    "G": ["g_flux", "g_flux_error", "g_flux_over_error", "g_mag"],
    "Grp": ["rp_flux", "rp_flux_error", "rp_mag"],
    "Gbp": ["bp_quality", "bp_mag"],
    "X": ["x_snr", "x_mag"],
    "S": ["s_flux", "s_snr", "s_mag"],
}


def _votable() -> bytes:
    fields = "".join(
        f'<FIELD ID="{name}" name="{name}" datatype="double" ucd="{ucd}"'
        + (f' unit="{unit}"' if unit else "")
        + "/>"
        for name, ucd, unit, _ in FIELDS
    )
    groups = "".join(
        f'<GROUP name="PHOTCAL" ID="phot_sys-{band}" ucd="phot" utype="PhotDM:PhotCal">'
        + "".join(f'<FIELDref ref="{name}"/>' for name in names)
        + '<PARAM name="zeroPointFlux" ucd="phot.mag;arith.zp" '
        'utype="photDM:PhotCal.zeroPoint.flux.value" datatype="float" unit="Jy" value="3328.164"/>'
        '<PARAM name="magnitudeSystem" ucd="meta.code" '
        'utype="photDM:PhotCal.magnitudeSystem.type" datatype="char" arraysize="*" value="Vega"/>'
        "</GROUP>"
        for band, names in GROUPS.items()
    )
    rows = "".join(
        f"<TR><TD>{1000.0 + i}</TD>"
        + "".join(f"<TD>{values[i]}</TD>" for _, _, _, values in FIELDS)
        + "</TR>"
        for i in range(3)
    )
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
<RESOURCE type="results">
<TIMESYS ID="ts" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"/>
<TABLE name="epoch_photometry">
<FIELD name="obs_time" datatype="double" unit="d" ucd="time.epoch" ref="ts"/>
{fields}{groups}
<DATA><TABLEDATA>{rows}</TABLEDATA></DATA>
</TABLE></RESOURCE></VOTABLE>""".encode()


@pytest.fixture
def volc():
    return read_lightcurve(io.BytesIO(_votable()), format="votable")


@pytest.mark.note_annotation
def test_the_flux_error_comes_first_and_the_ratio_is_not_compared(volc):
    """g_flux_error / g_flux is used; g_flux_over_error, which disagrees with it, is not."""
    column = volc.derive_mag_error("g_mag")
    assert column.name == "g_mag_error"
    assert column.unit == u.mag
    assert column.meta["ucd"] == "stat.error;phot.mag;em.opt"
    np.testing.assert_allclose(column, POGSON * 10 / np.array([1000.0, 2000.0, 3000.0]))
    assert "from g_flux_error and g_flux" in column.description
    assert "low signal-to-noise" in column.description


@pytest.mark.note_annotation
def test_flux_error_over_flux_without_a_signal_to_noise_column(volc):
    column = volc.derive_mag_error("rp_mag")
    assert column[0] == pytest.approx(POGSON * 10 / 1000)
    assert np.isnan(column[1]) and np.isnan(column[2])  # flux of zero or less, missing flux
    assert "rp_flux_error and rp_flux" in column.description


@pytest.mark.note_annotation
def test_stat_snr_must_be_the_first_ucd_word(volc):
    """meta.code;stat.snr is no signal-to-noise column, and BP has no flux."""
    with pytest.raises(ValueError, match="no flux value"):
        volc.derive_mag_error("bp_mag")


@pytest.mark.note_annotation
def test_a_signal_to_noise_column_without_a_flux_is_no_source(volc):
    """x_snr is the ratio of a flux (stat.snr;phot.flux); the group has none."""
    with pytest.raises(ValueError, match="no flux value"):
        volc.derive_mag_error("x_mag")
    with pytest.raises(ValueError, match="has the unit mag"):  # the ratio of s_flux
        volc.derive_mag_error("s_mag")


@pytest.mark.note_annotation
def test_the_table_is_not_changed(volc):
    before = list(volc.table.colnames)
    volc.derive_mag_error("g_mag")
    assert volc.table.colnames == before


@pytest.mark.note_annotation
def test_a_magnitude_without_calibration_group_is_refused(volc):
    with pytest.raises(ValueError, match="no calibration group"):
        volc.derive_mag_error("other_mag")


@pytest.mark.note_annotation
def test_a_flux_column_is_refused(volc):
    with pytest.raises(ValueError, match="is not a magnitude column"):
        volc.derive_mag_error("g_flux")


def test_pogson_needs_no_zero_point_values():
    """The Gaia case: zero point in Jy, flux in e-/s, no zero-point magnitude."""
    zero_point = PogsonZeroPoint(zp_flux=3328.164, zp_flux_unit="Jy")
    flux = np.array([100.0, 400.0]) * u.electron / u.s
    error = np.array([1.0, 2.0]) * u.electron / u.s
    np.testing.assert_allclose(
        zero_point.flux_err_to_mag_err(flux, error).to_value(u.mag), POGSON * np.array([0.01, 0.005])
    )
    np.testing.assert_allclose(
        zero_point.snr_to_mag_err(np.array([100.0, 200.0])).to_value(u.mag),
        POGSON * np.array([0.01, 0.005]),
    )


def test_pogson_flux_error_in_another_unit_is_converted():
    flux = np.array([1.0]) * u.mJy
    error = np.array([10.0]) * u.uJy
    sigma = PogsonZeroPoint().flux_err_to_mag_err(flux, error)
    assert sigma.to_value(u.mag)[0] == pytest.approx(POGSON * 0.01)


def test_asinh_refuses():
    """Step 4a: an asinh error needs f0 (the proposal, 3.3), and never comes from the SNR alone."""
    zero_point = AsinhZeroPoint(softening_parameter=1e-10)
    with pytest.raises(ValueError, match="zero-point flux"):
        zero_point.flux_err_to_mag_err(np.array([1.0]), np.array([0.1]))
    with pytest.raises(NotImplementedError, match="signal-to-noise ratio alone"):
        zero_point.snr_to_mag_err(np.array([10.0]))


# Proposed annotation: the magnitude error from the magnitude's measure group.

_DR2_LAYOUT = """<?xml version="1.0" encoding="UTF-8"?>
<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
<RESOURCE type="results">
<TIMESYS ID="ts" timeorigin="0" timescale="TCB" refposition="BARYCENTER"/>
<GROUP ID="phot_def" name="photcal" ucd="phot" utype="PhotDM:PhotCal">
  <PARAM name="filterIdentifier" datatype="char" arraysize="*" value="GAIA/GAIA2.G"/>
  <PARAM name="zeroPointFlux" ucd="phot.flux.density" datatype="double" unit="Jy" value="2836.53"/>
  <PARAM name="magnitudeSystem" datatype="char" arraysize="*" value="Vega"/>
  <FIELDref ref="phot"/>
</GROUP>
<GROUP ID="phot_def-02" name="photcal" ucd="phot" utype="PhotDM:PhotCal">
  <PARAM name="filterIdentifier" datatype="char" arraysize="*" value="GAIA/GAIA2.G"/>
  <PARAM name="zeroPointFlux" ucd="phot.flux" datatype="double" unit="s**-1" value="1"/>
  <PARAM name="referenceMagnitude" ucd="phot.mag" datatype="double" unit="mag" value="25.6884"/>
  <PARAM name="magnitudeSystem" datatype="char" arraysize="*" value="Vega"/>
  <FIELDref ref="flux"/>
</GROUP>
<TABLE name="Gaia DR2 1866721434011386240 G">
<FIELD ID="obs_time" name="obs_time" datatype="double" unit="d" ucd="time.epoch" ref="ts"/>
<FIELD ID="phot" name="phot" datatype="double" unit="mag" ucd="phot.mag;em.opt" ref="phot_def"/>
<FIELD ID="flux" name="flux" datatype="float" unit="s**-1" ucd="phot.flux;em.opt" ref="phot_def-02"/>
<FIELD ID="flux_error" name="flux_error" datatype="float" unit="s**-1" ucd="stat.error;phot.flux;em.opt"/>
<GROUP ID="measure" name="measure">
  <FIELDref ref="obs_time" ucd="time.epoch"/>
  <FIELDref ref="phot" ucd="phot.mag"/>
  <FIELDref ref="flux" ucd="phot.flux"/>
  <FIELDref ref="flux_error" ucd="stat.error;phot.flux"/>
</GROUP>
<DATA><TABLEDATA>
<TR><TD>2456964.614751482</TD><TD>13.143328575365448</TD><TD>104238.6</TD><TD>784.7563</TD></TR>
<TR><TD>2456964.688753904</TD><TD>13.145307101711005</TD><TD>104048.82</TD><TD>203.05876</TD></TR>
</TABLEDATA></DATA>
</TABLE></RESOURCE></VOTABLE>"""


def test_magnitude_error_from_the_flux_of_its_measure_group():
    """Gaia DR2 (GAVO) layout: phot and flux in two PHOTCAL groups, one measure group.

    Proposal 3.5, "Derive a missing magnitude error": the flux of the same measure group
    is the same measurement, so its error is carried over: 2.5/ln(10) * flux_error / flux.
    """
    volc = read_lightcurve(io.BytesIO(_DR2_LAYOUT.encode()), format="votable")
    assert volc.columns_in_group("phot") == ["phot"]  # the calibration group alone has no flux
    column = volc.derive_mag_error("phot")
    flux = np.array([104238.6, 104048.82], dtype=np.float32).astype(float)
    error = np.array([784.7563, 203.05876], dtype=np.float32).astype(float)
    assert np.asarray(column) == pytest.approx(POGSON * error / flux)
    assert column.name == "phot_error" and column.unit == u.mag
    assert "from flux_error and flux (the flux error and the flux of the same measure group)" in column.description
