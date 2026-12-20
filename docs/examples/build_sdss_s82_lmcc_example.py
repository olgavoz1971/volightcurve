"""Example asinh-magnitude VOTable from one SDSS Stripe 82 LMCC light curve (one band).

Built for the IVOA time-series annotation proposal (annotation_use_cases.md, use case 16).
Values are copied unchanged from the LMCC file. Two photcal groups: the luptitudes get an asinh
zero point (zeroPointType 1, softeningParameter), the maggies a linear-flux zero point
(zeroPointType 2, reference value 1); both PARAMs are proposed, not in the Note.

Inputs (Bramich et al. 2008, http://das.sdss.org/value_added/stripe_82_variability/SDSS_82_public/):
LMCC.RA_03_to_04.tar.bz2 and HLC.RA_03_to_04.fits.gz. Downloaded files are untrusted: keep them in
their own directory and run this script with ``python -I`` from elsewhere.

Usage (astropy 8.0.3 writes a dimensionless unit as unit=""; that is what the files carry):
    python -I build_sdss_s82_lmcc_example.py LMCC.tar.bz2 HLC.fits.gz MEMBER BAND_CODE OUT.xml

    BAND_CODE: 0 = u, 1 = g, 2 = r, 3 = i, 4 = z (LMCC column 5).

The two files here were made with
    MEMBER = RA_03_to_04/00/lc_03_00_00.041_+00_56_14.995_t, BAND_CODE = 0 and 3.
"""
import sys, tarfile
import numpy as np
from astropy.io import fits
from astropy.io.votable.tree import (VOTableFile, Resource, TableElement, Field, Param, Group,
                                     FieldRef, TimeSys, CooSys, Info)

tar_path, hlc_path, member, band_code, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
BAND = "ugriz"[band_code]
B = {"u": 1.4e-10, "g": 0.9e-10, "r": 1.2e-10, "i": 1.8e-10, "z": 7.4e-10}[BAND]
SVO = f"SLOAN/SDSS.{BAND}"

with tarfile.open(tar_path, "r|bz2") as t:
    for m in t:
        if m.name == member:
            text = t.extractfile(m).read().decode("latin-1"); break
rows = [l.split() for l in text.splitlines() if l.strip() and not l.startswith("#")]
rows = [r for r in rows if int(r[4]) == band_code]

with fits.open(hlc_path) as h:
    d = h[1].data
    hit = d[np.char.strip(d["LC_NAME"]) == member][0]
    iau, ra, dec = hit["IAU_NAME"].strip(), float(hit["RA_MEAN"]), float(hit["DEC_MEAN"])

vot = VOTableFile(version="1.4")
res = Resource(type="results"); vot.resources.append(res)
res.time_systems.append(TimeSys(ID="ts", config={"version_1_4_or_later": True}, timeorigin=2400000.5, timescale="UNKNOWN", refposition="HELIOCENTER"))
res.coordinate_systems.append(CooSys(ID="system", system="ICRS"))

def P(**kw):
    desc = kw.pop("description", None)
    p = Param(vot, **kw)
    if desc: p.description = desc
    return p

F0_DESC = ("f0: SDSS: 'every filter has a zero-point flux density of 3631 Jy' "
           "(https://www.sdss4.org/dr17/algorithms/fluxcal/).")
SYS_DESC = ("SDSS: 'intended to be on the AB system'; uAB = uSDSS - 0.04 mag, zAB = zSDSS + 0.02 mag (estimates, "
            "'not precise to better than 0.01 mag'); https://www.sdss4.org/dr17/algorithms/fluxcal/. Values not corrected.")
TYPE_DESC = ("PhotDM 1.1 section 3.4.4: 0 = Pogson, 1 = Asinh, 2 = LinearFlux. "
             "NOT in the LightCurveTimeSeries Note: proposed.")


def photcal_group(gid, zp_type, ref_value, ref_unit, ref_ucd, ref_desc, extra, refs):
    """One PhotCal GROUP; PARAM IDs carry the group id, PARAM names are the Note's."""
    g = Group(vot, ID=gid, name="photcal")
    g.entries.extend([
        P(ID=f"{gid}_filterIdentifier", name="filterIdentifier", datatype="char", arraysize="*",
          ucd="meta.id;instr.filter", utype="photDM:PhotometryFilter.identifier", value=SVO),
        P(ID=f"{gid}_zeroPointFlux", name="zeroPointFlux", datatype="double", unit="Jy", ucd="phot.flux;arith.zp",
          utype="photDM:PhotCal.zeroPoint.flux.value", value=3631.0, description=F0_DESC),
        P(ID=f"{gid}_zeroPointReferenceMagnitude", name="zeroPointReferenceMagnitude", datatype="double",
          unit=ref_unit, ucd=ref_ucd, utype="photDM:PhotCal.zeroPoint.referenceMagnitude.value",
          value=ref_value, description=ref_desc),
        P(ID=f"{gid}_magnitudeSystem", name="magnitudeSystem", datatype="char", arraysize="*", ucd="meta.code",
          utype="photDM:PhotCal.magnitudeSystem.type", value="AB", description=SYS_DESC),
        P(ID=f"{gid}_zeroPointType", name="zeroPointType", datatype="int", ucd="meta.code",
          utype="photDM:PhotCal.zeroPoint.type", value=zp_type, description=TYPE_DESC),
        *extra,
    ])
    for ref in refs:
        g.entries.append(FieldRef(g, ref))
    res.groups.append(g)


# Asinh magnitudes (luptitudes): PhotDM 1.1 section 3.6.
photcal_group(
    "photcal_lup", 1, 0.0, "mag", "phot.mag;arith.zp", "m_R, PhotDM 1.1 section 3.6.3.",
    [P(ID="photcal_lup_softeningParameter", name="softeningParameter", datatype="double", ucd="phot.calib",
       utype="photDM:AsinhZeroPoint.softeningParameter", value=B,
       description="b in units of f0 (maggies), SDSS 'Asinh Softening Parameters' table, "
                   "https://www.sdss4.org/dr17/algorithms/magnitudes/. m = -2.5/ln(10) [asinh((f/f0)/(2b)) + ln(b)]. "
                   "NOT in the LightCurveTimeSeries Note: proposed.")],
    ("psf_lup", "psf_lup_error"))

# Maggies (f/f0): PhotDM 1.1 section 3.7, linear flux, f = f0 * m / m_R.
photcal_group(
    "photcal_flux", 2, 1.0, "", "phot.flux;arith.zp",
    "m_R, the 'measurement of reference' of a linear-flux zero point (PhotDM 1.1 section 3.7, Eq. 30: "
    "f = f0 m / m_R): 1 maggy = f0. For nanomaggies m_R would be 1e9.",
    [], ("psf_flux", "psf_flux_error"))

tab = TableElement(vot, name=f"{iau} {BAND}"); res.tables.append(tab)
tab.description = (
    f"EXAMPLE, built by hand for the IVOA time-series annotation proposal; not issued by SDSS or by any plugin. "
    f"Source: SDSS Stripe 82 Light-Motion Curve Catalogue (Bramich et al. 2008, 2008MNRAS.386..887B, section 2.5, Table 3), "
    f"file {member} in LMCC.RA_03_to_04.tar.bz2 (http://das.sdss.org/value_added/stripe_82_variability/SDSS_82_public/), "
    f"rows with Filter = {band_code} ({BAND}). Values copied unchanged. Magnitudes are asinh magnitudes (luptitudes); "
    f"negative fluxes give finite magnitudes. Time: the paper says 'Heliocentric Julian date'; the files store it minus 2400000.5 "
    f"(day fractions 0.1-0.5, i.e. night at Apache Point); the time scale is not stated.")

F = []
def fld(**kw):
    desc = kw.pop("description", None)
    f = Field(vot, **kw)
    if desc: f.description = desc
    F.append(f)
fld(ID="obs_time", name="obs_time", datatype="double", unit="d", ucd="time.epoch", ref="ts", description="HJD - 2400000.5 (LMCC column 11)")
fld(ID="psf_lup", name="psf_lup", datatype="double", unit="mag", ucd="phot.mag;em.opt", ref="photcal_lup", description="PSF Luptitude (asinh magnitude), LMCC column 12")
fld(ID="psf_lup_error", name="psf_lup_error", datatype="double", unit="mag", ucd="stat.error;phot.mag", ref="photcal_lup", description="LMCC column 13")
fld(ID="psf_flux", name="psf_flux", datatype="double", unit="", ucd="phot.flux;em.opt", ref="photcal_flux",
    description="PSF Flux 'normalised by the flux from a zero-th magnitude object' (f/f0, maggies; dimensionless: unit=\"\", VOUnits 1.1 section 2.8), LMCC column 14. Can be negative.")
fld(ID="psf_flux_error", name="psf_flux_error", datatype="double", unit="", ucd="stat.error;phot.flux", ref="photcal_flux", description="LMCC column 15")
fld(ID="phot_calib_tag", name="phot_calib_tag", datatype="short", ucd="meta.code.qual", description="1 = Calibrated, 0 = Uncalibrated (LMCC column 23)")
fld(ID="flux_offset", name="flux_offset", datatype="double", ucd="arith.factor;phot.calib",
    description="'Photometric Zero Point': fractional flux offset already applied to the flux values (LMCC column 24); not a PhotDM zero point")
fld(ID="flags1", name="flags1", datatype="long", ucd="meta.code", description="tsObj FLAGS (LMCC column 25)")
fld(ID="flags2", name="flags2", datatype="long", ucd="meta.code", description="tsObj FLAGS2 (LMCC column 26)")
fld(ID="run", name="run", datatype="int", ucd="meta.id;obs", description="SDSS imaging run (LMCC column 1)")
tab.fields.extend(F)

tab.params.extend([
    P(ID="ra", name="ra", datatype="double", unit="deg", ucd="pos.eq.ra;meta.main", ref="system", value=ra, description="HLC RA_MEAN"),
    P(ID="dec", name="dec", datatype="double", unit="deg", ucd="pos.eq.dec;meta.main", ref="system", value=dec, description="HLC DEC_MEAN"),
    P(ID="object", name="object", datatype="char", arraysize="*", ucd="meta.id;meta.main", value=iau, description="HLC IAU_NAME (SDSS DR6)"),
    P(ID="bibcode", name="bibcode", datatype="char", arraysize="*", ucd="meta.bib.bibcode", utype="ssa:Curation.Reference", value="2008MNRAS.386..887B"),
])
tab.create_arrays(len(rows))
for i, r in enumerate(rows):
    tab.array[i] = (float(r[10]), float(r[11]), float(r[12]), float(r[13]), float(r[14]),
                    int(r[22]), float(r[23]), int(r[24]), int(r[25]), int(r[0]))
vot.to_xml(out)
print(out, len(rows), "rows; negative flux:", sum(float(r[13]) < 0 for r in rows))
