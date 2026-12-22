"""Pure tests for PhotCal façade and nested PogsonZeroPoint conversion."""

from __future__ import annotations

import astropy.units as u
import numpy as np
import pytest

from volightcurve import PhotCal, PogsonZeroPoint
from volightcurve.photdm import AsinhZeroPoint


def test_photcal_default_uses_pogson_zero_point():
    """Flat PhotCal constructor nests a PogsonZeroPoint."""
    pc = PhotCal(zp_flux=3631.0, zp_flux_unit="Jy", zp_mag=0.0, mag_sys="Vega")
    assert isinstance(pc.zero_point, PogsonZeroPoint)
    assert pc.mag_sys == "Vega"
    assert pc.zp_flux.unit.is_equivalent(u.Jy)


def test_mag_flux_roundtrip_pogson():
    """mag→flux→mag round-trips for a known Pogson PhotCal."""
    pc = PhotCal(zp_flux=3631.0, zp_flux_unit="Jy", zp_mag=0.0)
    mag = np.array([0.0, 2.5, 5.0]) * u.mag
    flux = pc.mag_to_flux(mag)
    back = pc.flux_to_mag(flux)
    np.testing.assert_allclose(back.to_value(u.mag), mag.to_value(u.mag), rtol=1e-12)


def test_flux_err_to_mag_err_matches_snr_form():
    """σ_m = (2.5/ln10)·(σ_F/F) via PhotCal, not a local constant."""
    pc = PhotCal(zp_flux=1.0, zp_flux_unit=None, zp_mag=0.0)
    flux = np.array([10.0, 100.0]) * u.dimensionless_unscaled
    flux_err = np.array([1.0, 2.0]) * u.dimensionless_unscaled
    mag_err = pc.flux_err_to_mag_err(flux, flux_err)
    expected = (2.5 / np.log(10.0)) * np.abs(flux_err / flux)
    np.testing.assert_allclose(mag_err.to_value(u.mag), expected.to_value(u.dimensionless_unscaled), rtol=1e-12)


def test_unit_mismatch_raises():
    """Incompatible magnitude units raise PhotCalError before the arithmetic."""
    from volightcurve.photcal_check import PhotCalError

    pc = PhotCal(zp_flux=1.0, zp_mag=0.0)
    with pytest.raises(PhotCalError, match="Jy"):
        pc.mag_to_flux(1.0 * u.Jy)


def test_asinh_follows_photdm_eq_28_and_29():
    """PhotDM 1.1, 3.6: Eq. 28 inverts Eq. 29, also for a negative flux; for bright
    sources the asinh magnitude is the Pogson one; the error is the derivative of Eq. 29."""
    from volightcurve.photcal_check import PhotCalError

    b = 0.01  # neutral test values, not a real band
    pc = PhotCal(zero_point=AsinhZeroPoint(zp_flux=1.0, zp_flux_unit="Jy", zp_mag=0.0, softening_parameter=b))
    flux = np.array([-0.005, 0.0, 0.003, 0.5]) * u.Jy
    np.testing.assert_allclose(pc.mag_to_flux(pc.flux_to_mag(flux)).to_value(u.Jy), flux.to_value(u.Jy), atol=1e-15)
    bright = np.array([100.0]) * u.Jy
    pogson = PhotCal(zp_flux=1.0, zp_flux_unit="Jy", zp_mag=0.0).flux_to_mag(bright)
    np.testing.assert_allclose(pc.flux_to_mag(bright).to_value(u.mag), pogson.to_value(u.mag), atol=1e-8)
    step = 1e-7 * u.Jy
    numeric = (pc.flux_to_mag(flux + step) - pc.flux_to_mag(flux - step)) / 2  # mag per 1e-7 Jy
    sigma = pc.flux_err_to_mag_err(flux, np.full(4, 1e-7) * u.Jy)
    np.testing.assert_allclose(sigma.to_value(u.mag), np.abs(numeric.to_value(u.mag)), rtol=1e-6)
    no_b = PhotCal(zero_point=AsinhZeroPoint(zp_flux=1.0, zp_flux_unit="Jy", zp_mag=0.0))
    with pytest.raises(PhotCalError, match="softening parameter"):
        no_b.mag_to_flux(12.0 * u.mag)


def test_linear_flux_follows_photdm_eq_30_and_31():
    """PhotDM 1.1, 3.7: f = f0 m / mR; the relative error is kept; mR defaults to 1 in the
    unit of the measurement, so a flux alone cannot be converted back without it."""
    from volightcurve import LinearFluxZeroPoint
    from volightcurve.photcal_check import PhotCalError

    rate = u.ct / u.s  # neutral test values, not a real band
    pc = PhotCal(zero_point=LinearFluxZeroPoint(zp_flux=2.0, zp_flux_unit="Jy", zp_mag=4.0, zp_mag_unit="ct.s**-1"))
    m = np.array([8.0, -2.0]) * rate
    np.testing.assert_allclose(pc.mag_to_flux(m).to_value(u.Jy), [4.0, -1.0])
    np.testing.assert_allclose(pc.flux_to_mag(np.array([4.0]) * u.Jy).to_value(rate), [8.0])
    np.testing.assert_allclose(pc.mag_err_to_flux_err(m, np.array([0.8, 0.2]) * rate).to_value(u.Jy), [0.4, 0.1])
    default = PhotCal(zero_point=LinearFluxZeroPoint(zp_flux=2.0, zp_flux_unit="Jy"))
    np.testing.assert_allclose(default.mag_to_flux(np.array([3.0]) * rate).to_value(u.Jy), [6.0])
    with pytest.raises(PhotCalError, match="cannot be converted back"):
        default.flux_to_mag(np.array([4.0]) * u.Jy)
    no_unit = PhotCal(zero_point=LinearFluxZeroPoint(zp_flux=2.0, zp_flux_unit="Jy", zp_mag=4.0))
    assert any("no unit" in p for p in no_unit.conversion_problems(mag_unit=rate))


def test_gaia_dr4_linear_and_pogson_agree_with_esa_zero_points():
    """ESA, Gaia DR4 passbands zip (gaia-dr4-passbands-20261218.zip), zeropt_v3.4.txt, row G:
    ZpAB 25.7155 and c_nu 1.8784698e-33 W m-2 Hz-1 (the flux density of 1 e-/s). 1 e-/s
    through the linear zero point and through the AB Pogson zero point (AB: 48.60 in cgs)
    give the same flux density, to the rounding of ZpAB (4 decimals)."""
    from volightcurve import LinearFluxZeroPoint

    rate = "electron.s**-1"
    c_nu = (1.8784698e-33 * u.W / u.m**2 / u.Hz).to_value(u.Jy)
    linear = PhotCal(zero_point=LinearFluxZeroPoint(zp_flux=c_nu, zp_flux_unit="Jy", zp_mag=1.0, zp_mag_unit=rate))
    ab_f0 = (10 ** (-48.60 / 2.5) * u.erg / u.s / u.cm**2 / u.Hz).to_value(u.Jy)
    pogson_rate = PhotCal(zp_flux=1.0, zp_flux_unit=rate, zp_mag=25.7155)
    pogson_ab = PhotCal(zp_flux=ab_f0, zp_flux_unit="Jy", zp_mag=0.0)
    via_linear = linear.mag_to_flux(u.Quantity([1.0], linear.zero_point._zp_mag.unit))
    via_mag = pogson_ab.mag_to_flux(pogson_rate.flux_to_mag(u.Quantity([1.0], pogson_rate.zp_flux.unit)))
    np.testing.assert_allclose(via_mag.to_value(u.Jy), via_linear.to_value(u.Jy), rtol=1e-4)
