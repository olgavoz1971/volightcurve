"""VOTable photcal GROUP ``DESCRIPTION`` <-> ``PhotCal.description`` round-trip."""

from __future__ import annotations

import io

import numpy as np
from astropy.table import Table

from volightcurve import PhotCal, PhotDM, PhotometryFilter, VOLightCurve, write_vo_lightcurve
from declared_measurements import declared

FLUX_TEXT = "Official zero point for 1 e-/s; magnitudes differ from column mag by 0.0036."
MAG_TEXT = "Archive magnitudes, processing passband version."


def _table() -> Table:
    table = Table(
        {
            "obs_time": np.array([59000.1, 59000.2]),
            "flux": np.array([2000.0, 2100.0]),
            "mag": np.array([17.37, 17.32]),
        }
    )
    table["obs_time"].unit = "d"
    table["obs_time"].info.meta = {"ucd": "time.epoch"}
    table["flux"].unit = "electron / s"
    table["flux"].info.meta = {"ucd": "phot.flux"}
    table["mag"].unit = "mag"
    table["mag"].info.meta = {"ucd": "phot.mag"}
    return table


def _photdm(zp_flux, zp_flux_unit, zp_mag, description=None) -> PhotDM:
    phot_filter = PhotometryFilter(filter_id="GAIA/GAIA4.G")
    photcal = PhotCal(
        zp_flux=zp_flux,
        zp_flux_unit=zp_flux_unit,
        zp_mag=zp_mag,
        mag_sys="Vega",
        photometry_filter=phot_filter,
        description=description,
    )
    return PhotDM(photcal=photcal, photometry_filter=phot_filter)


def _write(photdms: dict) -> bytes:
    buf = io.BytesIO()
    table = _table()
    write_vo_lightcurve(
        buf,
        table,
        "Description test",
        refposition="BARYCENTER",
        timescale="TCB",
        timeorigin=2455197.5,
        binary=False,
        **declared(table, {name: [photdm] for name, photdm in photdms.items()}),
    )
    return buf.getvalue()


def _group_xml(xml: str, group_id: str) -> str:
    start = xml.index(f'<GROUP ID="{group_id}"')
    return xml[start : xml.index("</GROUP>", start)]


def test_description_written_inside_its_photcal_group():
    """Each calibration's text lands in the DESCRIPTION of its own GROUP."""
    xml = _write(
        {
            "flux": _photdm(1.0, "electron / s", 25.6273, FLUX_TEXT),
            "mag": _photdm(3328.164, "Jy", 0.0, MAG_TEXT),
        }
    ).decode("utf-8")
    flux_group = _group_xml(xml, "photcal_flux")
    mag_group = _group_xml(xml, "photcal_mag")
    assert "<DESCRIPTION>" in flux_group and "0.0036" in flux_group
    assert MAG_TEXT not in flux_group
    assert "<DESCRIPTION>" in mag_group and "processing passband" in mag_group


def test_description_round_trip():
    """Reading the file restores ``PhotCal.description`` per column."""
    payload = _write(
        {
            "flux": _photdm(1.0, "electron / s", 25.6273, FLUX_TEXT),
            "mag": _photdm(3328.164, "Jy", 0.0, MAG_TEXT),
        }
    )
    volc = VOLightCurve(io.BytesIO(payload), strict=True)
    assert " ".join(volc.calibration_of("flux").photcal.description.split()) == FLUX_TEXT
    assert " ".join(volc.calibration_of("mag").photcal.description.split()) == MAG_TEXT


def test_no_description_writes_no_description_element():
    """An undeclared description stays absent: no empty DESCRIPTION, None on read."""
    payload = _write({"flux": _photdm(1.0, "electron / s", 25.6273)})
    assert "<DESCRIPTION>" not in _group_xml(payload.decode("utf-8"), "photcal_flux")
    volc = VOLightCurve(io.BytesIO(payload), strict=True)
    assert volc.calibration_of("flux").photcal.description is None


def test_description_does_not_affect_conversion():
    """The text is metadata only; conversion uses the zero points alone."""
    with_text = _photdm(1.0, "electron / s", 25.6273, FLUX_TEXT).photcal
    without = _photdm(1.0, "electron / s", 25.6273).photcal
    flux = np.array([2000.0]) * with_text.zp_flux.unit
    assert with_text.flux_to_mag(flux) == without.flux_to_mag(flux)
