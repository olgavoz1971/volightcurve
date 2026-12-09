# Known issues

Open problems found while using `volightcurve` with real archive products.
Each entry: where, what happens, effect, suggested fix, how to reproduce.

## 1. A PhotCal GROUP named `PHOTCAL` is not recognised

**Status (2026-12-08): fixed, together with issue 2.** See "Rules for reading
PhotCal GROUPs" below issue 2.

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

**Status (2026-12-08): fixed, together with issue 1.**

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

### Rules for reading PhotCal GROUPs (issues 1 and 2)

The documents disagree on how a column is linked to its calibration:

| Document | Link | GROUP name |
|---|---|---|
| VOTable Format Definition 1.5, IVOA Recommendation 2025-01-16, section 4.9 (https://www.ivoa.net/documents/VOTable/20250116/REC-VOTable-1.5.html): "The FIELDs are always defined outside any group, and the GROUP designates its member fields via FIELDref elements." | `FIELDref` inside the GROUP | not specified |
| IVOA Photometry Data Model 1.1, IVOA Recommendation 2022-11-01, appendix D.2, listing 2 (https://www.ivoa.net/documents/PHOTDM/20221101/REC-PhotDM-1.1-20221101.pdf); an example, the appendix says "Various ways have been proposed and used" | `FIELDref` inside the GROUP (magnitude and its error) | not specified |
| Time Series: Annotation of light curves in VOTable 0.1, IVOA Note (landing page dated 2023-11-22, PDF title page 2020-05-05), section 3.1 (https://www.ivoa.net/documents/Notes/LightCurveTimeSeries/20231122/TimeSeries.pdf): "FIELDs (and possibly PARAMs) MUST reference the group using the VOTable ref attribute." | `FIELD/@ref` to the GROUP `ID` | "MUST be set to PHOTCAL" |

None of them says what a reader does when the two links disagree, or when a
column is listed by two GROUPs. The Note is treated as partly outdated and
followed where possible; on the link, PhotDM 1.1 and VOTable 1.5 are followed.
`votable_reader._extract_photdm_links` reads:

1. A GROUP is a PhotCal GROUP when its `name` is `photcal` in any case
   (`PHOTCAL` as the Note and Gaia DR4 write it; `photcal` as this package
   writes it). The utype is not used.
2. Every `FIELDref` of the GROUP links its column. A `FIELDref` names a FIELD
   `ID`; the column is that FIELD's `name` when the ID is found.
3. A column no GROUP lists is linked through its `FIELD/@ref` (the Note's form;
   Gaia DR3 ARI).
4. A column listed by two or more PhotCal GROUPs is linked to none.
5. A column listed by one GROUP whose `FIELD/@ref` names another PhotCal GROUP
   keeps the listing GROUP (rule 2 wins).

Cases 4 and 5 are recorded on `VOLightCurve.photdm_link_conflicts` and reported
by `VOLightCurve.calibration_problems()`; nothing else changes. Both links
naming the same GROUP (what this package writes) is not a conflict.

Every column a GROUP lists is linked, also time, signal-to-noise and count
columns; `calibration_problems()` reports those links ("not a flux or
magnitude column"). On a Gaia DR4 file read as delivered it also reports, for
the flux columns, the Jy zero point against `'electron'.s**-1` columns, and for
every photometry column the missing reference magnitude: the file declares
none. Tests: `tests/test_photcal_group_links.py`.

This package still writes `name="photcal"`, against the Note's `PHOTCAL`.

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

**Status (2026-12-08): fixed, for VOTables read from a file and for a `PhotCal`
built in Python from a string.** Issue 5 still limits both fixes: after an
unquoted `electron` in the same process, the quoted text is refused and kept as
invalid.

*From a file:* the VOTable reader parses the `zeroPointFlux` unit once, in the
unit syntax the file declares (VOUnit for VOTable 1.4 and later, CDS before; the
rule Astropy applies to the columns of the same file), attaches it to the value
and keeps the text verbatim. Text that does not parse in that syntax takes the
generic path below. The conversion check judges the unit attached to the value.
Tests: `tests/test_zero_point_unit_declared_syntax.py`.

*From a string:* `vo_unit_codec.parse_unit_text` parses the text in the generic
syntax first, as before, and in VOUnit only text with a quoted symbol
(VOUnits 1.1, §2.11). It parses the `ZeroPoint` units and the units in the
conversion check. Text that parsed before parses the same way. Text that parses
in neither syntax is kept verbatim, as before, and reported as "not a valid
unit" when a conversion is asked for. Unquoted text is not tried in VOUnit,
because Astropy 6.1.7 accepts any word there as a new unit (`foo/s`). Tests:
`tests/test_zero_point_unit_from_string.py`.

The quoted unit parses to an Astropy custom unit. `is_equivalent` calls it
equivalent to Astropy's own `electron / s`, but `Quantity.to` refuses to convert
between the two (Astropy 6.1.7 and 8.0.3). A conversion still works when the
column and the zero point carry the same Astropy text (`_quantity_in_unit` in
`photdm.py`).

**What happened before the fix:** `PhotCal(zp_flux=1.0, zp_flux_unit="'electron'.s**-1", ...)`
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

## 5. Astropy: an unquoted `electron` blocks the quoted `'electron'` for the whole process

Found 2026-12-08 with Astropy 6.1.7 (the newest release for Python 3.10).
Checked the same day with Astropy 8.0.3 (Python 3.11.13, a separate
environment): still present.

**Where:** Astropy, `astropy/units/format/vounit.py`, `VOUnit._def_custom_unit`.
VOUnit allows units outside its table (VOUnits 1.1, IVOA Recommendation
2023-12-15, section 2.11: base symbols "may be put between single quotes";
section 1.4: "The specification does not forbid 'unknown' units"). Astropy
defines each such unit the first time it meets it, in one registry for the
whole process (`VOUnit._custom_units`): an unquoted `electron` is defined under
the name `electron` only; a quoted `'electron'` (Gaia DR4 writes
`'electron'.s**-1`) under both `electron` and `'electron'`. Once the unquoted
one exists, the quoted one cannot be defined:

```python
import astropy.units as u
u.Unit("electron.s-1", format="vounit", parse_strict="silent")  # defines 'electron'
u.Unit("'electron'.s**-1", format="vounit")                      # ValueError
```

Astropy 6.1.7: "Object with name 'electron' already exists in given namespace".
Astropy 8.0.3: "the namespace already uses the name 'electron'". With
`parse_strict="silent"` (how Astropy reads VOTable units) the second line gives
`UnrecognizedUnit`. The other order works in both versions.

**Where an unquoted `electron` comes from** (checked 2026-12-08):

- Astropy itself, writing a column whose unit is Astropy's `electron / s`
  (`astropy.io.votable.from_table(...).to_xml()`); neither version quotes it:

  | Astropy | VOTable 1.3 | VOTable 1.4 | VOTable 1.5 |
  |---|---|---|---|
  | 6.1.7 | `electron.s-1` | `electron.s-1` | not supported |
  | 8.0.3 | `electron / s` | `electron / s` | `electron / s` |

- This package's `write_vo_lightcurve` with such a column, before 2026-12-09:
  `electron.s-1` (Astropy 6.1.7) or `electron / s` (Astropy 8.0.3), with the
  zero point as its text was given. It now writes `'electron'.s**-1` (see
  "This package's writer" below).
- Lightkurve gives TESS and Kepler flux columns Astropy's `electron / s`
  (lc_discovery's Kepler/K2 tests model them so; not re-checked on a FITS file
  here), so a Lightkurve light curve written as above carries it.
- Light curves issued by lc_discovery's TESS provider before 2026-10-23: its
  electron unit was `"electron s-1"` (commit `eb68274`, 2026-10-10), then
  `"s**-1"`, and since commit `3d72fcd` (2026-10-23) `"count/s"`.
- This package's own tests (`tests/test_characterisation_current_behaviour.py`,
  `tests/test_unsupported_unit_conversion.py`), which read or parse an unquoted
  `electron` on purpose. Tests that read a quoted `electron` run it in a fresh
  process.

No lc_discovery provider writes an unquoted `electron` today (all providers
checked 2026-12-08).

**Effect:** whether a Gaia DR4 flux column and its zero point are usable depends
on what the process read before. Each order in a fresh process, Astropy 6.1.7
and 8.0.3 alike (2026-12-08). The file with an unquoted `electron` was made for
the test: a Gaia DR4 light curve issued by lc_discovery with `'electron'.s**-1`
replaced by `electron.s-1`; it is not an archive product.

| Read order in one process | Gaia DR4 conversion |
|---|---|
| Gaia only | works |
| Gaia, then the file with unquoted `electron` | works (both) |
| File with unquoted `electron`, then Gaia | fails: the zero point does not parse |

The same clash happens inside one file that writes both spellings (a zero point
`electron / s` next to columns `'electron'.s**-1`): its flux columns become
`UnrecognizedUnit` and conversion reports the units as not equivalent.
`calibration_problems()` reports such a file.

**Astropy 8.0.3 also rejects an unquoted `electron` in strict VOUnit parsing**
("Unit 'electron' not supported by the VOUnit standard"). Under 8.0.3 two tests
of `tests/test_characterisation_current_behaviour.py`
(`test_units_inspect_unit_string_reports_vounit_problems`,
`test_units_check_units_of_a_curve_lists_only_findings`) fail: they expect
`electron.s-1` to be accepted. Under 6.1.7 they pass.

**This package's writer** (since 2026-12-09) quotes a base unit that is not in
the VOUnits table but that Astropy knows by name, such as `electron`
(VOUnits 1.1, section 2.11): `electron / s`, `electron.s-1` and `electron s-1`
are written as `'electron'.s**-1`, the Gaia DR4 spelling. The column units
(`votable_writer._force_vounits_on_wire`) and the zeroPointFlux PARAM (written
from text) go through the same rule (`vo_unit_codec.quoted_vounit_text` and
`quoted_vounit_text_from_text`), so a column and its zero point keep the same
text. An old file with unquoted `electron.s-1`, read and written again, comes
out quoted on both. Not changed: units in the VOUnits table (`count.s**-1`,
`Jy`); text Astropy does not read (`e-/s`, an unknown word such as `foo`); a
unit with a scale factor or a non-integer power; `%`. Whether a name is in the
VOUnits table is read from `astropy.units.format.VOUnit._units` (private, present
in Astropy 6.1.7 and 8.0.3); without it nothing is quoted, as before. Tests:
`tests/test_writer_quotes_unknown_units.py`.

The trade-off: files this package writes now agree with Gaia DR4 and clash with
old files carrying an unquoted `electron`, when both are read in one process
(the order in the table above decides). Before, they agreed with the old files
and clashed with Gaia DR4.

**Worked around on reading (since 2026-12-09):** `read_lightcurve` and
`VOLightCurve` correct the VOTable bytes before Astropy reads any unit
(`unit_correction.correct_votable_units`, on by default, `correct_units=False`
turns it off, strict mode included). In the `unit` attribute of every FIELD and
PARAM, a unit Astropy knows by name but VOUnits does not hold is quoted with the
writer's rule: `electron.s-1`, `electron/s`, `electron s-1` become
`'electron'.s**-1`. In Astropy 6.1.7 and 8.0.3 those units are `electron`, `DN`,
`mgy` (with a prefix: `nmgy` becomes `n'mgy'`), `dex` and `deg_C`. Only the
`unit` attributes change; comments and every other byte stay. Each change is
kept in `VOLightCurve.unit_corrections` and reported by `calibration_problems()`
(a FIELD under its column, a zero point under the columns of its PhotCal GROUP,
another PARAM under `PARAM <name>`). Written again, the file carries the quoted
form. This is a deliberate exception to reading files as declared: the spelling
changes, the unit does not. With it, the order "file with unquoted `electron`,
then Gaia" works in a fresh process (both versions). Tests:
`tests/test_unit_correction.py`.

Not corrected: VOTables before 1.4. Their units are read in the CDS syntax, and
Astropy does not register unknown CDS units: `electron.s-1` in a 1.1, 1.2 or 1.3
file is read as `UnrecognizedUnit` and the quoted `'electron'` still parses
afterwards (checked 2026-12-09, Astropy 6.1.7 and 8.0.3). A VOTable without a
`version` attribute is read by Astropy as 1.4 and is corrected. The CDS unit
standard Astropy's CDS parser cites
(`https://vizier.unistra.fr/vizier/doc/catstd-3.2.htx`) and the CDS unit service
(`https://vizier.unistra.fr/viz-bin/Unit`) answered "Page unavailable" (HTTP 404)
on 2026-12-09, as did the same paths on `vizier.cds.unistra.fr` and
`cdsarc.cds.unistra.fr`; `https://cds.unistra.fr/` answered.

Still exposed: code in the same process that parses a VOTable with Astropy
directly, not through this package (see the README, "Read VOTables through this
package"). To do: report the registry behaviour to Astropy.

**Reproduce:** the two lines above, in a fresh Python process.
