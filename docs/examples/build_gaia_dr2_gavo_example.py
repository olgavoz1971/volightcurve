"""Example: one flux column with two calibrations (to magnitude and to Jy), from a GAVO Gaia DR2 light curve.

Built for the IVOA time-series annotation proposal (annotation_use_cases.md, case 17 and
"Idea: how a program chooses among several calibrations of one column").

Input: gaia_dr2_gavo_1866721434011386240_orig.vot, as served by http://dc.g-vo.org
(ivo://org.gavo.dc/gaia/q2/ssa, request_date 2026-06-17T11:28:50Z). Only its two photcal
GROUPs are replaced, as text; every other byte, the MIVOT block and the data included, stays.

    phot_def        phot  Pogson  f0 = 2836.53 Jy (archive)  m_R = 0 mag       -> Jy
    phot_def-02     flux  Pogson  f0 = 1 s**-1               m_R = 25.6884 mag -> Vega G magnitude
    phot_def-jy     flux  linear  f0 = 2836.53 Jy            m_R = 10**(0.4*25.6884) s**-1 -> Jy

25.6884 is derived from the file: phot + 2.5 log10(flux) = 25.68840 in all 38 rows.
zeroPointType and the type-dependent reference value are proposed, not in the Note.

Usage:
    python -I build_gaia_dr2_gavo_example.py IN.vot OUT.vot
"""
import re
import sys

import numpy as np
from astropy.io.votable import parse

src, out = sys.argv[1], sys.argv[2]
text = open(src, encoding="utf-8").read()

# The instrumental zero point, from the file itself; refuse if it is not one constant.
t = parse(src).get_first_table().to_table()
zp_rows = np.asarray(t["phot"], dtype=float) + 2.5 * np.log10(np.asarray(t["flux"], dtype=float))
ZP = round(float(np.median(zp_rows)), 4)
if np.max(np.abs(zp_rows - ZP)) > 1e-4:
    raise SystemExit(f"phot + 2.5 log10(flux) is not constant: {zp_rows.min()} .. {zp_rows.max()}")
F0_JY = "2836.53"           # the archive's zeroPointFlux, both groups
M_R_LINEAR = repr(10 ** (0.4 * ZP))

FILTER = ('<PARAM arraysize="*" datatype="char" name="filterIdentifier" ucd="meta.id;instr.filter" '
          'utype="photDM:PhotometryFilter.identifier" value="GAIA/GAIA2.G"/>')
SYSTEM = ('<PARAM arraysize="*" datatype="char" name="magnitudeSystem" ucd="meta.code" '
          'utype="photDM:PhotCal.magnitudeSystem.type" value="Vega"/>')
WAVE = ('<PARAM datatype="double" name="effectiveWavelength" ucd="em.wl.effective" unit="m" '
        'utype="photDM:PhotometryFilter.spectralLocation.value" value="6.23e-7"/>')
PROPOSED = "PhotDM 1.1 section 3.4.4: 0 = Pogson, 1 = Asinh, 2 = LinearFlux. Not in the Note: proposed."


def zp_type(value):
    return (f'<PARAM datatype="int" name="zeroPointType" ucd="meta.code" utype="photDM:PhotCal.zeroPoint.type" '
            f'value="{value}"><DESCRIPTION>{PROPOSED}</DESCRIPTION></PARAM>')


def group(gid, description, zp_flux, ref, field):
    i = "\n      "
    return (f'<GROUP ID="{gid}" name="photcal">{i}<DESCRIPTION>{description}</DESCRIPTION>{i}{FILTER}{i}{zp_flux}'
            f'{i}{ref}{i}{SYSTEM}{i}{zp_type_value[gid]}{i}{WAVE}{i}<FIELDref ref="{field}" utype="adhoc:location"/>'
            f'\n    </GROUP>')


zp_type_value = {"phot_def": zp_type(0), "phot_def-02": zp_type(0), "phot_def-jy": zp_type(2)}
JY = (f'<PARAM datatype="double" name="zeroPointFlux" ucd="phot.flux;arith.zp" unit="Jy" '
      f'utype="photDM:PhotCal.zeroPoint.flux.value" value="{F0_JY}"/>')

g_mag = group(
    "phot_def",
    "EXAMPLE, rewritten for the annotation proposal: magnitude to Jy. f0 is the archive's; the reference magnitude 0 "
    "is added (the archive gives none; a Vega zero-point flux is the flux of a magnitude-0 source).",
    JY,
    '<PARAM datatype="double" name="zeroPointReferenceMagnitude" ucd="phot.mag;arith.zp" unit="mag" '
    'utype="photDM:PhotCal.zeroPoint.referenceMagnitude.value" value="0"/>',
    "phot")
g_flux_mag = group(
    "phot_def-02",
    f"EXAMPLE: flux (s**-1) to Vega G magnitude, m = {ZP} - 2.5 log10(flux). The archive gave 2836.53 Jy here, "
    f"which does not fit a flux in s**-1. {ZP} is derived from the file: phot + 2.5 log10(flux) is {ZP} in all rows.",
    '<PARAM datatype="double" name="zeroPointFlux" ucd="phot.flux;arith.zp" unit="s**-1" '
    'utype="photDM:PhotCal.zeroPoint.flux.value" value="1"/>',
    f'<PARAM datatype="double" name="zeroPointReferenceMagnitude" ucd="phot.mag;arith.zp" unit="mag" '
    f'utype="photDM:PhotCal.zeroPoint.referenceMagnitude.value" value="{ZP}"/>',
    "flux")
g_flux_jy = group(
    "phot_def-jy",
    f"EXAMPLE: flux (s**-1) to Jy, linear (PhotDM 1.1 section 3.7, Eq. 30): f_Jy = {F0_JY} * flux / m_R, "
    f"m_R = 10**(0.4*{ZP}) s**-1, the count rate of a magnitude-0 star. Gives the same Jy as flux -> magnitude -> Jy, "
    f"and works for negative fluxes too. The reference value is a measurement here, not a magnitude: proposed.",
    JY,
    f'<PARAM datatype="double" name="zeroPointReferenceMagnitude" ucd="phot.flux;arith.zp" unit="s**-1" '
    f'utype="photDM:PhotCal.zeroPoint.referenceMagnitude.value" value="{M_R_LINEAR}"/>',
    "flux")

new_text = text
for gid, replacement in (("phot_def", g_mag), ("phot_def-02", g_flux_mag + "\n    " + g_flux_jy)):
    pattern = re.compile(rf'<GROUP ID="{re.escape(gid)}" name="photcal">.*?</GROUP>', re.S)
    if len(pattern.findall(new_text)) != 1:
        raise SystemExit(f"expected exactly one GROUP {gid}")
    new_text = pattern.sub(lambda _: replacement, new_text)
open(out, "w", encoding="utf-8").write(new_text)
print(out, "ZP", ZP, "m_R linear", M_R_LINEAR)
