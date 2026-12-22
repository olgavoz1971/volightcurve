"""PhotDM-aligned photometric calibration types (nested ZeroPoint model).

Structure follows IVOA PhotDM as reflected by the modelinstanceinvot client:
https://github.com/ivoa/modelinstanceinvot-code/blob/merge-syntax/python/client/photdm/photcal.py

Callers use ``PhotCal`` as the façade. Scale-specific magnitude↔flux maths
live on ``ZeroPoint`` subtypes (``PogsonZeroPoint``, ``AsinhZeroPoint``,
``LinearFluxZeroPoint``; PhotDM 1.1, sections 3.5-3.7).
"""

from __future__ import annotations

import logging
from typing import Any

import astropy.units as u
import numpy as np

from volightcurve.vo_unit_codec import parse_unit_text, to_internal

logger = logging.getLogger(__name__)


def _unit_text(unit) -> str:
    """Returns the Astropy text of a unit, the same for any two declarations of it.

    Args:
        unit (astropy.units.UnitBase): Unit to describe.

    Returns:
        str: Text used to decide whether two declarations are the same unit; the generic
            Astropy spelling (``electron / s``), which does not depend on how the unit
            was written in the file (``electron.s-1``, ``electron/s``).
    """
    return str(unit)


def _quantity_in_unit(quantity, target, description: str):
    """Expresses a quantity in the target unit, trusting two identical declarations.

    A unit that VOUnits does not support (for example ``electron``) is parsed into a
    new, distinct Astropy object each time, so two identical declarations (the FIELD and
    the zero point) are not equal and ``Quantity.to`` refuses them. When both units have
    the same Astropy text the values are taken as they are and given the target unit; no factor
    is assumed. Otherwise Astropy converts, and its refusal is raised with both texts.

    Args:
        quantity (astropy.units.Quantity): Values to express.
        target (astropy.units.UnitBase): Unit of the zero point.
        description (str): Role of the quantity, for the error message.

    Returns:
        astropy.units.Quantity: Values in the target unit.

    Raises:
        astropy.units.UnitsError: When the unit is missing, or the units differ and
            Astropy cannot convert between them.
    """
    unit = quantity.unit
    if unit is None or not unit.is_equivalent(target):
        raise u.UnitsError(
            f"{description} unit[{unit}] and zero_point unit[{target}] must match"
        )
    if _unit_text(unit) == _unit_text(target):
        return u.Quantity(quantity.value, target)
    try:
        return quantity.to(target)
    except u.UnitConversionError as exc:
        raise u.UnitsError(
            f"{description} unit[{_unit_text(unit)}] cannot be converted to the zero_point "
            f"unit[{_unit_text(target)}]: {exc}"
        ) from exc


class MagnitudeSystem:
    """photDM:MagnitudeSystem -- catalogue magnitude system label.

    Args:
        type: System name (e.g. ``Vega``, ``AB``); ``None`` when not declared.
        reference_spectrum: Optional reference spectrum identifier.
    """

    def __init__(self, type: str | None = None, reference_spectrum: str | None = None):
        self.type = type
        self.reference_spectrum = reference_spectrum

    def __repr__(self) -> str:
        return (
            f"<MagnitudeSystem type={self.type!r} "
            f"referenceSpectrum={self.reference_spectrum!r}>"
        )


class ZeroPoint:
    """Base photDM:ZeroPoint -- holds ZP flux/magnitude; subclasses own the scale maths.

    Args:
        zp_flux: Zero-point flux value or Quantity.
        zp_flux_unit: Unit string for ``zp_flux`` when not a Quantity.
        zp_mag: Reference magnitude value or Quantity. When omitted, the PhotDM 1.1
            default of the subtype is used (``default_reference_mag``; PhotDM 1.1,
            Appendix C: 0.0) and ``reference_is_default`` is set.
        zp_mag_unit: Unit string for ``zp_mag`` when not a Quantity.

    Attributes:
        type_word (str or None): PhotDM zero-point type, as written in the
            ``zeroPointType`` PARAM (``Pogson``, ``Asinh``, ``LinearFlux``); ``None``
            for this base class, which also stands for a type a file declares but this
            package does not know (``declared_type``).
    """

    dmtype = "photdm:ZeroPoint"
    type_word: str | None = None
    # PhotDM 1.1, Appendix C: referenceMagnitude.value default 0.0. None: no default
    # here (LinearFlux: the default 1 is in the unit of the column, unknown here).
    default_reference_mag: float | None = None

    def __init__(
        self,
        zp_flux=None,
        zp_flux_unit=None,
        zp_mag=None,
        zp_mag_unit=None,
        declared_type: str | None = None,
    ):
        self.declared_type = declared_type
        self.reference_is_default = zp_mag is None and self.default_reference_mag is not None
        if self.reference_is_default:
            zp_mag = self.default_reference_mag
            zp_mag_unit = zp_mag_unit or "mag"
        internal_flux_unit = to_internal(zp_flux_unit)
        self._zp_flux_unit_text = internal_flux_unit
        self._zp_flux_unit_unparsed = False
        if zp_flux is None:
            self._zp_flux = None
        elif isinstance(zp_flux, u.Quantity):
            self._zp_flux = zp_flux
        else:
            unit = u.dimensionless_unscaled
            if internal_flux_unit is not None:
                try:
                    unit = parse_unit_text(internal_flux_unit)
                except Exception as e:
                    logger.warning(
                        "Invalid zp_flux_unit '%s' retained for photcal reconcile: %s",
                        internal_flux_unit,
                        e,
                    )
                    self._zp_flux_unit_unparsed = True
                    self._zp_flux_unit_text = str(internal_flux_unit).strip()
                    unit = u.dimensionless_unscaled
            self._zp_flux = zp_flux * unit

        self._zp_mag_unit_text = zp_mag_unit
        self._zp_mag_unit_unparsed = False
        if zp_mag is None:
            self._zp_mag = None
        elif isinstance(zp_mag, u.Quantity):
            self._zp_mag = zp_mag
        else:
            m_unit = u.mag
            if zp_mag_unit:
                try:
                    m_unit = parse_unit_text(zp_mag_unit)
                except Exception as e:
                    logger.warning(
                        "Invalid zp_mag_unit '%s' retained for photcal reconcile: %s",
                        zp_mag_unit,
                        e,
                    )
                    self._zp_mag_unit_unparsed = True
                    m_unit = u.mag
            self._zp_mag = zp_mag * m_unit

    @property
    def zp_flux(self):
        """Zero-point flux Quantity."""
        return self._zp_flux

    @zp_flux.setter
    def zp_flux(self, value):
        if not isinstance(value, (int, float, np.number)):
            raise ValueError("Zero point flux must be a number.")
        self._zp_flux = float(value)

    @property
    def zp_mag(self):
        """Reference magnitude Quantity."""
        return self._zp_mag

    @zp_mag.setter
    def zp_mag(self, value):
        if not isinstance(value, (int, float, np.number)):
            raise ValueError("Zero point magnitude must be a number.")
        self._zp_mag = float(value)

    def mag_to_flux(self, mag):
        """Converts magnitude to flux. Subclasses implement the scale."""
        raise NotImplementedError(f"{self.dmtype} does not implement mag_to_flux")

    def flux_to_mag(self, flux):
        """Converts flux to magnitude. Subclasses implement the scale."""
        raise NotImplementedError(f"{self.dmtype} does not implement flux_to_mag")

    def mag_err_to_flux_err(self, mag, mag_err):
        """Propagates magnitude uncertainty to flux. Subclasses implement."""
        raise NotImplementedError(f"{self.dmtype} does not implement mag_err_to_flux_err")

    def flux_err_to_mag_err(self, flux, flux_err):
        """Propagates flux uncertainty to magnitude. Subclasses implement."""
        raise NotImplementedError(f"{self.dmtype} does not implement flux_err_to_mag_err")

    def snr_to_mag_err(self, snr):
        """Derives magnitude uncertainty from a signal-to-noise ratio. Subclasses implement."""
        raise NotImplementedError(f"{self.dmtype} does not implement snr_to_mag_err")

    @staticmethod
    def from_dmtype(dmtype: str, **kwargs: Any) -> ZeroPoint:
        """Builds a ZeroPoint subtype from a PhotDM ``dmtype`` string.

        Args:
            dmtype: e.g. ``photdm:PogsonZeroPoint``.
            **kwargs: Forwarded to the subtype constructor.

        Returns:
            ZeroPoint: Concrete zero-point instance.

        Raises:
            ValueError: If ``dmtype`` is unknown.
        """
        key = (dmtype or "").strip()
        if key in ("photdm:PogsonZeroPoint", "PogsonZeroPoint", "pogson", "Pogson", "0", ""):
            return PogsonZeroPoint(**kwargs)
        if key in ("photdm:AsinhZeroPoint", "AsinhZeroPoint", "asinh", "Asinh", "1"):
            return AsinhZeroPoint(**kwargs)
        if key in ("photdm:LinearFluxZeroPoint", "LinearFluxZeroPoint", "linear", "LinearFlux", "2"):
            return LinearFluxZeroPoint(**kwargs)
        raise ValueError(f"ZeroPoint of type {dmtype!r} not supported")

    def __repr__(self) -> str:
        return (
            f"<{self.__class__.__name__} zp_mag={self.zp_mag} zp_flux={self.zp_flux}>"
        )


class PogsonZeroPoint(ZeroPoint):
    """photDM:PogsonZeroPoint -- classic Pogson magnitude↔flux relation."""

    dmtype = "photdm:PogsonZeroPoint"
    type_word = "Pogson"
    default_reference_mag = 0.0

    def mag_to_flux(self, mag):
        """Converts magnitude to flux via Pogson: ``F = F0 * 10**(-0.4*(m-m0))``.

        Args:
            mag: Magnitude Quantity.

        Returns:
            Flux Quantity in the zero-point flux unit.

        Raises:
            astropy.units.UnitsError: On incompatible magnitude units.
        """
        mag_zp = _quantity_in_unit(mag, self._zp_mag.unit, "magnitude column")
        delta_mag = (mag_zp - self._zp_mag).to_value(self._zp_mag.unit)
        return self._zp_flux * 10 ** (-0.4 * delta_mag)

    def flux_to_mag(self, flux):
        """Converts flux to magnitude via Pogson: ``m = m0 - 2.5 log10(F/F0)``.

        Args:
            flux: Flux Quantity.

        Returns:
            Magnitude Quantity.

        Raises:
            astropy.units.UnitsError: On incompatible flux units.
        """
        flux_zp = _quantity_in_unit(flux, self._zp_flux.unit, "flux column")
        ratio = (flux_zp / self._zp_flux).to_value(u.dimensionless_unscaled)
        return self._zp_mag - 2.5 * np.log10(ratio) * self._zp_mag.unit

    def mag_err_to_flux_err(self, mag, mag_err):
        """Propagates σ_m to σ_F with ``|dF/dm| = 0.4 ln(10) F``.

        Args:
            mag: Magnitude Quantity.
            mag_err: Magnitude uncertainty Quantity.

        Returns:
            Flux uncertainty Quantity.
        """
        flux = self.mag_to_flux(mag)
        pogson_slope = 0.4 * np.log(10.0)
        mag_err_zp = _quantity_in_unit(mag_err, self._zp_mag.unit, "magnitude error")
        sigma_m = mag_err_zp.to_value(self._zp_mag.unit)
        return np.abs(flux * pogson_slope * sigma_m)

    def flux_err_to_mag_err(self, flux, flux_err):
        """Propagates σ_F to σ_m with ``|dm/dF| = 2.5 / (F ln 10)``.

        Only the ratio ``σ_F / F`` enters, so the zero-point values are not used: the
        flux and its error only need units that convert into each other (or no unit
        at all). This is first-order propagation, good for small relative errors.
        A flux of zero or less, or a missing value, gives NaN.

        Args:
            flux: Flux Quantity (or plain numbers).
            flux_err: Flux uncertainty Quantity (or plain numbers).

        Returns:
            Magnitude uncertainty Quantity in mag.

        Raises:
            astropy.units.UnitsError: When the flux error unit does not convert to the
                flux unit.
        """
        flux_q = u.Quantity(flux, dtype=float)
        err_q = u.Quantity(flux_err, dtype=float)
        try:
            err_in_flux_unit = err_q.to_value(flux_q.unit)
        except u.UnitsError as exc:
            raise u.UnitsError(
                f"flux error unit[{_unit_text(err_q.unit)}] and flux unit"
                f"[{_unit_text(flux_q.unit)}] must match"
            ) from exc
        flux_values = flux_q.value
        with np.errstate(divide="ignore", invalid="ignore"):
            sigma = (2.5 / np.log(10.0)) * np.abs(err_in_flux_unit / flux_values)
        sigma = np.where(flux_values > 0, sigma, np.nan)
        return sigma * u.mag

    def snr_to_mag_err(self, snr):
        """Derives σ_m from a signal-to-noise ratio: ``σ_m = 2.5 / (ln 10 · SNR)``.

        Same first-order propagation as ``flux_err_to_mag_err`` with
        ``SNR = F / σ_F``; the zero-point values are not used. A ratio of zero or
        less, or a missing value, gives NaN.

        Args:
            snr: Signal-to-noise ratio (dimensionless Quantity or plain numbers).

        Returns:
            Magnitude uncertainty Quantity in mag.

        Raises:
            astropy.units.UnitsError: When ``snr`` is not dimensionless.
        """
        snr_values = u.Quantity(snr, dtype=float).to_value(u.dimensionless_unscaled)
        with np.errstate(divide="ignore", invalid="ignore"):
            sigma = (2.5 / np.log(10.0)) / snr_values
        sigma = np.where(snr_values > 0, sigma, np.nan)
        return sigma * u.mag


class AsinhZeroPoint(ZeroPoint):
    """photDM:AsinhZeroPoint -- asinh magnitudes (luptitudes), PhotDM 1.1 section 3.6.

    ``m = mR - (2.5 / ln 10) * (asinh(f / (2 b f0)) + ln b)`` (Eq. 29) and its inverse
    ``f = f0 * 10**(-(m - mR)/2.5) * (1 - b**2 * 10**(2 (m - mR)/2.5))`` (Eq. 28), with the
    zero-point flux f0, the reference magnitude mR (default 0) and the softening
    parameter b, which has no default: without it nothing is converted.

    Args:
        softening_parameter: Asinh softening (luptitude) parameter b, dimensionless.
        **kwargs: Forwarded to ``ZeroPoint``.
    """

    dmtype = "photdm:AsinhZeroPoint"
    type_word = "Asinh"
    default_reference_mag = 0.0

    def __init__(self, softening_parameter=None, **kwargs):
        super().__init__(**kwargs)
        self.softening_parameter = softening_parameter

    def _b(self) -> float:
        if self._zp_flux is None or self._zp_mag is None:
            raise ValueError(
                "The asinh zero point needs its zero-point flux and its reference magnitude."
            )
        if self.softening_parameter is None:
            raise ValueError(
                "The asinh zero point has no softening parameter; PhotDM 1.1 gives it no "
                "default, so nothing is converted."
            )
        return float(getattr(self.softening_parameter, "value", self.softening_parameter))

    def mag_to_flux(self, mag):
        """Converts an asinh magnitude to flux (PhotDM 1.1, Eq. 28).

        Args:
            mag: Magnitude Quantity.

        Returns:
            Flux Quantity in the zero-point flux unit; negative for fluxes below zero.
        """
        b = self._b()
        delta = (_quantity_in_unit(u.Quantity(mag), self._zp_mag.unit, "magnitude column") - self._zp_mag).to_value(
            self._zp_mag.unit
        )
        return self._zp_flux * 10 ** (-delta / 2.5) * (1.0 - b**2 * 10 ** (2.0 * delta / 2.5))

    def flux_to_mag(self, flux):
        """Converts flux to an asinh magnitude (PhotDM 1.1, Eq. 29).

        Args:
            flux: Flux Quantity; zero and negative values are allowed.

        Returns:
            Magnitude Quantity.
        """
        b = self._b()
        ratio = (_quantity_in_unit(u.Quantity(flux), self._zp_flux.unit, "flux column") / self._zp_flux).to_value(
            u.dimensionless_unscaled
        )
        return self._zp_mag - (2.5 / np.log(10.0)) * (np.arcsinh(ratio / (2.0 * b)) + np.log(b)) * self._zp_mag.unit

    def mag_err_to_flux_err(self, mag, mag_err):
        """Propagates σ_m to σ_F: ``σ_F = (ln 10 / 2.5) * sqrt(F**2 + (2 b f0)**2) * σ_m``.

        First order, the inverse of ``flux_err_to_mag_err`` (derived from Eq. 29).

        Args:
            mag: Magnitude Quantity.
            mag_err: Magnitude uncertainty Quantity.

        Returns:
            Flux uncertainty Quantity in the zero-point flux unit.
        """
        b = self._b()
        flux = self.mag_to_flux(mag)
        sigma_m = _quantity_in_unit(u.Quantity(mag_err), self._zp_mag.unit, "magnitude error").to_value(self._zp_mag.unit)
        return (np.log(10.0) / 2.5) * np.sqrt(flux**2 + (2.0 * b * self._zp_flux) ** 2) * np.abs(sigma_m)

    def flux_err_to_mag_err(self, flux, flux_err):
        """Propagates σ_F to σ_m: ``σ_m = (2.5 / ln 10) * σ_F / sqrt(F**2 + (2 b f0)**2)``.

        First order, derived from Eq. 29 (the annotation proposal, section 3.3). The flux
        and its error are taken in the zero-point flux unit.

        Args:
            flux: Flux Quantity.
            flux_err: Flux uncertainty Quantity.

        Returns:
            Magnitude uncertainty Quantity in the reference magnitude unit.
        """
        b = self._b()
        f = _quantity_in_unit(u.Quantity(flux), self._zp_flux.unit, "flux column").to_value(self._zp_flux.unit)
        sigma_f = _quantity_in_unit(u.Quantity(flux_err), self._zp_flux.unit, "flux error").to_value(self._zp_flux.unit)
        f0 = self._zp_flux.to_value(self._zp_flux.unit)
        return (2.5 / np.log(10.0)) * np.abs(sigma_f) / np.sqrt(f**2 + (2.0 * b * f0) ** 2) * self._zp_mag.unit

    def snr_to_mag_err(self, snr):
        """Refuses: an asinh magnitude error cannot come from the SNR alone."""
        raise NotImplementedError(
            "an asinh magnitude error cannot be derived from the signal-to-noise "
            "ratio alone: it needs the flux, the softening parameter and the "
            "zero-point flux"
        )


class LinearFluxZeroPoint(ZeroPoint):
    """photDM:LinearFluxZeroPoint -- a linear relation, PhotDM 1.1 section 3.7.

    ``f = f0 * m / mR`` (Eq. 30) and ``m = mR * f / f0`` (Eq. 31). Here ``m`` is "the
    relative observed measurement", in the unit of the calibrated column (for example a
    flux in e-/s); ``f`` is the flux in the unit of the zero-point flux f0 (for example
    Jy); ``mR`` is the measurement of reference, held in ``zp_mag`` and given in the unit
    of the column. PhotDM's default for mR is 1 in the unit of the column: it is used by
    ``mag_to_flux``, which knows the column; ``flux_to_mag`` needs a declared mR, because
    the unit of the result would be unknown. A declared mR without a unit is kept
    dimensionless and reported by ``PhotCal.conversion_problems``.

    The method names follow PhotDM (``getFluxFromMagnitude``): ``mag_to_flux`` takes the
    measurement ``m``, whatever its kind.
    """

    dmtype = "photdm:LinearFluxZeroPoint"
    type_word = "LinearFlux"

    def __init__(self, zp_flux=None, zp_flux_unit=None, zp_mag=None, zp_mag_unit=None, declared_type=None):
        super().__init__(
            zp_flux=zp_flux, zp_flux_unit=zp_flux_unit, zp_mag=zp_mag, zp_mag_unit=zp_mag_unit,
            declared_type=declared_type,
        )
        # The base class reads a reference without a unit as a magnitude; here it is not one.
        self.reference_unit_missing = (
            zp_mag is not None and not isinstance(zp_mag, u.Quantity) and not zp_mag_unit
        )
        if self.reference_unit_missing:
            self._zp_mag = zp_mag * u.dimensionless_unscaled
            self._zp_mag_unit_text = None

    def _reference(self, measurement):
        if self._zp_mag is not None:
            return self._zp_mag
        return 1.0 * u.Quantity(measurement).unit  # PhotDM 1.1, 3.7.1: default 1

    def mag_to_flux(self, mag):
        """Converts the measurement to flux: ``f = f0 * m / mR`` (PhotDM 1.1, Eq. 30).

        Args:
            mag: The measurement ``m`` (Quantity in the unit of mR).

        Returns:
            Flux Quantity in the zero-point flux unit.
        """
        reference = self._reference(mag)
        m = _quantity_in_unit(u.Quantity(mag), reference.unit, "measurement column")
        return self._zp_flux * (m / reference).to_value(u.dimensionless_unscaled)

    def _declared_reference(self):
        if self._zp_mag is None:
            raise ValueError(
                "The linear zero point has no measurement of reference (referenceMagnitude); "
                "its default 1 is in the unit of the measurement, which a flux does not tell."
            )
        return self._zp_mag

    def flux_to_mag(self, flux):
        """Converts flux to the measurement: ``m = mR * f / f0`` (PhotDM 1.1, Eq. 31).

        Args:
            flux: Flux Quantity in a unit of the zero-point flux.

        Returns:
            The measurement, a Quantity in the unit of mR.
        """
        reference = self._declared_reference()
        f = _quantity_in_unit(u.Quantity(flux), self._zp_flux.unit, "flux column")
        return reference * (f / self._zp_flux).to_value(u.dimensionless_unscaled)

    def mag_err_to_flux_err(self, mag, mag_err):
        """Propagates the measurement error: ``σ_f = f0 * σ_m / mR`` (the relative error is kept).

        Args:
            mag: The measurement (not used; kept for the common signature).
            mag_err: Its uncertainty, a Quantity in the unit of mR.

        Returns:
            Flux uncertainty Quantity in the zero-point flux unit.
        """
        return np.abs(self.mag_to_flux(mag_err))

    def flux_err_to_mag_err(self, flux, flux_err):
        """Propagates the flux error: ``σ_m = mR * σ_f / f0`` (the relative error is kept).

        Args:
            flux: Flux (not used; kept for the common signature).
            flux_err: Flux uncertainty Quantity.

        Returns:
            Uncertainty of the measurement, in the unit of mR.
        """
        return np.abs(self.flux_to_mag(flux_err))

    def snr_to_mag_err(self, snr):
        """Refuses: a linear error from the ratio alone needs the measurement (σ = m / SNR)."""
        raise NotImplementedError(
            "a linear measurement error cannot be derived from the signal-to-noise ratio "
            "alone: it is the measurement divided by the ratio"
        )
