# Known issues

Open problems found while using `volightcurve` with real archive products.
Each entry: where, what happens, effect, suggested fix, how to reproduce.

## 1. A PhotCal GROUP named `PHOTCAL` is not recognised

Found 2026-12-07 with Gaia DR4 `EPOCH_PHOTOMETRY_CCD` products (Gaia
Archive data server, `source_id` 30343944744320 and 4295806720), while
building the `gaia_dr4_experimental` provider of `lc_discovery`.

**Where:** `src/volightcurve/votable_reader.py`, `extract_photdm`, line 157:

```python
if node.name_ == "GROUP" and getattr(node, "name", None) == "photcal":
```

**What happens:** the match is case-sensitive and uses only `name`. Gaia DR4
writes

```xml
<GROUP name="PHOTCAL" ID="phot_sys-G" ucd="phot" utype="PhotDM:PhotCal">
  <DESCRIPTION>Gaia G filter, DR4</DESCRIPTION>
  <FIELDref ref="af_flux"/>
  ...
  <FIELDref ref="sm_obs_time"/>
  <PARAM name="filterIdentifier" utype="photDM:PhotometryFilter.identifier" value="GAIA/GAIA4.G" .../>
  <PARAM name="zeroPointFlux" utype="photDM:PhotCal.zeroPoint.flux.value" unit="Jy" value="3328.164" .../>
  <PARAM name="magnitudeSystem" utype="photDM:PhotCal.magnitudeSystem.type" value="Vega" .../>
  <PARAM name="effectiveWavelength" utype="photDM:PhotometryFilter.spectralLocation.value" unit="Angstrom" value="6395.0" .../>
</GROUP>
```

so the GROUP is skipped. `VOLightCurve(..., strict=True)` reads the product
with a correct TIMESYS but an **empty `photdms`**, although the product
carries a calibration.

**Effect:** a Gaia DR4 product read as delivered reaches the user with no
calibration. The FoV-level Gaia DR4 `epoch_photometry` product very likely
uses the same GROUP form (not re-checked: its data-server endpoint answered
HTTP 500 on 2026-12-07).

**Suggested fix:** recognise a PhotCal GROUP case-insensitively, by `name`
(`photcal`) or by `utype` (`PhotDM:PhotCal`). Compare utypes
case-insensitively: Gaia writes `PhotDM:` on the GROUP and `photDM:` on its
PARAMs.

**Reproduce:**

```python
from volightcurve import VOLightCurve

with open("gaia_dr4_epoch_photometry_ccd.xml", "rb") as f:
    volc = VOLightCurve(f, strict=True)
print(volc.timesys)    # TCB, BARYCENTER, 2455197.5 - correct
print(volc.photdms)    # {} - expected a PhotDM for each referenced column
```

A product can be downloaded with

```
https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+4295806720&RETRIEVAL_TYPE=EPOCH_PHOTOMETRY_CCD&LINKING_PARAMETER=SOURCE_ID
```

## 2. Only the last `FIELDref` of a PhotCal GROUP is linked

**Where:** same function, lines 175-176 and 219-220:

```python
elif child.name_ == "FIELDref":
    target_col = getattr(child, "ref", None)      # overwritten on each FIELDref
...
if target_col:
    dm_map[_normalize_photdm_column_key(target_col)] = photdm
```

**What happens:** `target_col` holds one value, so a GROUP with several
`FIELDref`s attaches its PhotDM to the last referenced field only. The Gaia
DR4 GROUP above references ten fields (`af_flux`, `af_flux_error`,
`af_flux_over_error`, `af_mag`, `af_obs_time`, `sm_flux`, `sm_flux_error`,
`sm_flux_over_error`, `sm_mag`, `sm_obs_time`); once issue 1 is fixed, only
`sm_obs_time` (the last, and a time column) would get the calibration.

**Suggested fix:** collect every `FIELDref` of the GROUP and map each to the
same PhotDM. Whether a PhotDM should be attached to a non-photometric field
the archive lists (time, signal-to-noise) is a separate decision.

## 3. Masked integer column fails in binary output (lower priority)

**Where:** `write_vo_lightcurve(..., binary=True)` (the default).

**What happens:** astropy raises
`W31: NaN given in an integral field without a specified null value` when a
column is an integer `MaskedColumn` with masked entries (found with an
`int16` column masked on some rows).

**Workaround:** `binary=False` (TABLEDATA) writes the masked cells as empty.

**Suggested fix:** declare a null value for masked integer columns when
writing binary.

## 4. A VOUnit zero-point unit with a quoted unit is rejected

Found 2026-12-07 with the same Gaia DR4 products.

**What happens:** `PhotCal(zp_flux=1.0, zp_flux_unit="'electron'.s**-1", ...)`
(the VOUnit text Gaia uses for its flux columns) is kept as invalid:
`Invalid zp_flux_unit ''electron'.s**-1' retained for photcal reconcile: ...
'electron' is not a valid unit`. `conversion_problems` then reports
"Zero-point flux unit ('electron'.s**-1) is not a valid unit." and
`add_mag_column_from_flux` raises `PhotCalError`. The same unit written as
`"electron / s"` (astropy generic format) works.

**Effect:** a written file has the zero-point PARAM in generic text
(`unit="electron / s"`, not valid VOUnit syntax) next to a FIELD in VOUnit
text (`unit="'electron'.s**-1"`). A file whose PARAM carries the VOUnit form
could not be converted after reading.

**Suggested fix:** parse zero-point units the way column units are parsed
(try `format="vounit"`, which accepts quoted units, before the generic
format), e.g. through `vo_unit_codec.to_internal`.

**Reproduce:**

```python
from volightcurve import PhotCal
print(PhotCal(zp_flux=1.0, zp_flux_unit="'electron'.s**-1", zp_mag=25.6237, mag_sys="Vega").zp_flux)
```
