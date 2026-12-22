"""VOTable photcal GROUP filter identifier + name round-trip."""

from __future__ import annotations

import io

import numpy as np
from astropy.table import Table
from fixtures_votable import annotate_vo_roles

from declared_measurements import declared_measurements

from volightcurve import PhotCal, PhotDM, PhotometryFilter, VOLightCurve, write_vo_lightcurve


def _bessell_i(zp_flux: float, zp_flux_unit: str | None = None) -> PhotDM:
    return PhotDM(
        photcal=PhotCal(zp_flux=zp_flux, zp_flux_unit=zp_flux_unit, zp_mag=0.0),
        photometry_filter=PhotometryFilter(filter_id="Generic/Bessell.I", name="I"),
    )


def test_votable_photcal_group_writes_filter_name_utype():
    """``filterName`` PARAM with PhotDM utype is emitted inside photcal GROUP."""
    table = Table(
        {
            "obs_time": np.array([59000.1, 59000.2]),
            "phot": np.array([12.5, 12.6]),
            "flux_error": np.array([0.01, 0.02]),
        }
    )
    table = annotate_vo_roles(table)
    buf = io.BytesIO()
    write_vo_lightcurve(
        output_stream_or_path=buf,
        table_data=table,
        table_name="Filter name test",
        calibrations={"phot": [_bessell_i(2415.65, "Jy")]},
        measurements=declared_measurements(table),
        binary=False,
    )
    xml = buf.getvalue().decode("utf-8")
    assert 'name="filterIdentifier"' in xml
    assert 'utype="photDM:PhotometryFilter.identifier"' in xml
    assert "Generic/Bessell.I" in xml
    assert 'name="filterName"' in xml
    assert 'utype="photDM:PhotometryFilter.name"' in xml
    # Inside the PHOTCAL group, before its FIELDref
    assert xml.index('name="filterName"') < xml.index('ref="phot"')


def test_votable_photcal_filter_name_roundtrip():
    """Ingest restores PhotometryFilter.identifier and ``name`` from the GROUP."""
    table = Table(
        {
            "obs_time": np.array([59000.1]),
            "phot": np.array([12.5]),
            "flux_error": np.array([0.01]),
        }
    )
    table = annotate_vo_roles(table)
    buf = io.BytesIO()
    write_vo_lightcurve(
        output_stream_or_path=buf,
        table_data=table,
        table_name="Roundtrip",
        calibrations={"phot": [_bessell_i(1.0)]},
        measurements=declared_measurements(table),
        binary=False,
    )
    buf.seek(0)
    volc = VOLightCurve(buf)
    photdm = next(iter(volc.calibrations.values()))[0]
    assert photdm.filter_id == "Generic/Bessell.I"
    assert photdm.filter_name == "I"
    assert photdm.filter.name == "I"
    assert photdm.photcal.photometry_filter is photdm.filter
