"""Tests for the shared VO unit codec (internal None ↔ wire empty string)."""

from __future__ import annotations

import io

import numpy as np
from fixtures_votable import annotate_vo_roles
from astropy.table import Table
from astropy import units as u

from volightcurve import write_vo_lightcurve
from volightcurve.vo_unit_codec import (
    VO_DIMENSIONLESS_WIRE,
    rewrite_astropy_empty_unit_attributes,
    to_display,
    to_internal,
    to_wire,
)


def test_codec_maps_empty_and_astropy_sentinel_to_none():
    """Empty wire tokens and Astropy ``---`` become internal ``None``."""
    assert to_internal(None) is None
    assert to_internal("") is None
    assert to_internal("---") is None
    assert to_internal(u.dimensionless_unscaled) is None
    assert to_internal("Jy") == "Jy"


def test_codec_wire_and_display_never_expose_none():
    """Wire and UI helpers never return ``None`` for unitless values."""
    assert to_wire(None) == VO_DIMENSIONLESS_WIRE
    assert to_wire("") == VO_DIMENSIONLESS_WIRE
    assert to_display(None) == "dimensionless"
    assert to_display("---") == "dimensionless"
    assert to_display("Jy") == "Jy"


def test_rewrite_astropy_empty_unit_attributes():
    """Post-processing replaces Astropy ``unit=\"---\"`` with the wire token."""
    raw = b'<PARAM name="zeroPointFlux" unit="---" value="1"/>'
    fixed = rewrite_astropy_empty_unit_attributes(raw)
    expected = f'unit="{VO_DIMENSIONLESS_WIRE}"'.encode("ascii")
    assert expected in fixed
    assert b'unit="---"' not in fixed


def test_write_vo_dimensionless_zp_uses_empty_unit_attribute():
    """Exported VOTables keep ``unit=""`` for dimensionless zero-point flux."""
    t = Table()
    t["obs_time"] = np.array([59000.1, 59000.2])
    t["phot"] = np.array([1.0, 1.1]) * u.dimensionless_unscaled
    t["flux_error"] = np.array([0.01, 0.02]) * u.dimensionless_unscaled

    from declared_measurements import declared_measurements
    from volightcurve import PhotCal, PhotDM, PhotometryFilter

    t = annotate_vo_roles(t)
    photdm = PhotDM(
        photcal=PhotCal(zp_flux=1.0, zp_flux_unit=None, zp_mag=20.0),
        photometry_filter=PhotometryFilter(filter_id="TESS/TESS.Red"),
    )
    buf = io.BytesIO()
    write_vo_lightcurve(
        output_stream_or_path=buf,
        table_data=t,
        table_name="Unitless ZP test",
        calibrations={"phot": [photdm]},
        measurements=declared_measurements(t),
        binary=False,
    )
    xml = buf.getvalue().decode("utf-8")
    assert 'name="zeroPointFlux"' in xml
    assert 'unit="---"' not in xml
    assert f'unit="{VO_DIMENSIONLESS_WIRE}"' in xml

    # Re-ingest: PhotCal must store internal None, not UnrecognizedUnit(---).
    from volightcurve import VOLightCurve

    buf.seek(0)
    lc = VOLightCurve(buf)
    photdm = next(iter(lc.calibrations.values()), [None])[0]
    assert photdm is not None and photdm.photcal is not None
    assert photdm.photcal.zero_point._zp_flux_unit_text is None
    assert not photdm.photcal.zero_point._zp_flux_unit_unparsed


def test_double_star_power_is_valid_and_single_star_is_not():
    """``s**-1`` is a VOUnits 1.1 power; ``m*s`` still uses a wrong product sign."""
    from volightcurve.vo_unit_codec import inspect_unit_string

    assert inspect_unit_string("s**-1").ok
    assert inspect_unit_string("m**2").ok
    assert not inspect_unit_string("m*s").ok


def test_scaled_unit_text_is_checked_in_its_wire_form():
    """A scaled unit such as ``0.1nm`` is clean; Astropy's display ``0.1 nm`` is not what is checked."""
    from volightcurve.lightcurve import _unit_text_for_check
    from astropy import units as u

    unit = u.Unit("0.1nm", format="vounit")
    assert _unit_text_for_check(unit) == "0.1nm"
