# Light curve annotation: use cases and ideas

A collection for a later proposal to the IVOA. It is not a proposal yet, and nothing here is a standard.

**Why.** The IVOA Note [Time Series: Annotation of light curves in VOTable](https://www.ivoa.net/documents/Notes/LightCurveTimeSeries/20231122/TimeSeries.pdf)
(version 0.1; "the Note" below) describes how a light curve should look. We republish light curves of many archives as
they really are, so we see what the Note cannot express yet.

**How to add a case.** Only real archives, with a source. For each case: what the archive has, what the Note offers, what
we do now, and an idea. Ideas may be wrong; they are marked as ideas.

Sources named "plugin page" are in `docs/providers/` of the package lc_discovery. Our own rules are in
[conventions.md](conventions.md).

## Overview

| # | Case | Seen in | What is missing |
| --- | --- | --- | --- |
| 1 | One error for two magnitudes | MMT-9 | coupling of columns |
| 2 | One quality or limit column for two fluxes | ASAS-SN | coupling of columns |
| 3 | Several values, errors and times in one group | Gaia DR4 | coupling of columns |
| 4 | Two fluxes with one calibration | SuperWASP, ASAS-3 | coupling of columns |
| 5 | Error column that is not the error of the star | ASAS-3 | kind of error |
| 6 | Flux in electron/s, zero point in Jy | Gaia DR4, Gaia DR2 at GAVO | calibration |
| 7 | No zero point exists, or it is unknown | NGTS, AAVSO, MMT-9, FRAM | calibration |
| 8 | Zero point added by the publisher | MMT-9, FRAM, ASAS-3, SuperWASP | calibration |
| 9 | Magnitude that is only half calibrated | MMT-9 | calibration |
| 16 | Negative fluxes; Pogson or asinh magnitudes | ATLAS, SDSS Stripe 82 (LMCC), Rubin | calibration |
| 17 | Flux only, with two calibrations: to magnitude and to Jy | UPJS VEB (planned) | calibration |
| 18 | Calibration PARAMs referenced from the group (PARAMref) | UPJS DaCHS: OGLE, UPJS, personal time series | calibration |
| 10 | Start or middle of the exposure | ASAS-3, MMT-9, FRAM, NGTS | time |
| 11 | Unknown time scale or reference position | AAVSO, MMT-9, FRAM | time |
| 12 | One heliocentric correction for the whole image | ASAS-3 | time |
| 13 | Quality flags | Hipparcos, ASAS-SN, MMT-9 | quality |
| 14 | Upper limits | AAVSO, ASAS-SN | quality |
| 15 | Rows left out by the publisher | MMT-9, FRAM | quality |

The first group is the strongest: four archives, one missing idea. One data centre already has an answer to it, see "An
answer that already exists" in section A.

## A. Which columns belong together

**What the Note offers.** A column points with `ref` to one PHOTCAL group (section 3.1). The error points to the same
group as the magnitude (example in section 4.1). The Note has no rule that this means "this is the error of that
column". It also says of columns that refer to a PHOTCAL group: "Clients can use any such column as a dependent variable
of a time series" (section 3.2). By these words an error column is a dependent variable too.

**What we do.** We use the photcal group for pairing: one value and one error of the same kind in each group. This is our
own rule (conventions.md, section 3). So the group has two jobs: "how is it calibrated" and "what belongs together". The
cases below show where the two jobs do not fit.

### 1. One error for two magnitudes (MMT-9)

- **Archive:** `Mag` (white light) and `MagCalib` (corrected to V), but one error, `Magerr`. The magnitudes need
  different calibrations, so they are in two groups.
- **Problem:** the error can point to one group only.
- **We:** issue the error twice, `mag_err` and `mag_calib_err`, with the same numbers. A program cannot see that this is
  one measurement and may take them for two independent errors.
- **Source:** plugin page `mmt9.md`, section 4; <http://survey.favor2.info/favor2/search/photometry>.

### 2. One quality or limit column for two fluxes (ASAS-SN)

- **Archive:** the difference flux `sub` and the total flux `sub_ref` have the same error, limit and quality.
- **Problem:** as in case 1, and the limit and the quality are not photometry, so they have no natural place in a
  photcal group.
- **We:** the error is given for each flux; `limit_sub` and `quality_sub` are given once, and only their descriptions
  say that they serve both.
- **Source:** plugin page `asassn.md`, sections 2 and 3.

### 3. Several values, errors and times in one group (Gaia DR4)

- **Archive:** in the product `EPOCH_PHOTOMETRY_CCD` one PHOTCAL group lists `af_flux`, `af_flux_error`,
  `af_flux_over_error`, `af_mag`, `af_obs_time` and the same five columns `sm_…`.
- **Problem:** a person sees the pairs from the names. A program cannot know which error and which time belong to which
  flux.
- **We:** report the problem and suggest pairs from the names; the user decides. In the files we issue, each value has its
  own group.
- **Source:** [known_issues.md](known_issues.md), issue 1.

### 4. Two fluxes with one calibration (SuperWASP, ASAS-3)

- **Archive:** SuperWASP has `flux` and `flux2` (before the correction), each with its error, with the same calibration by
  definition. ASAS-3 has five apertures, each with its error.
- **Problem:** one calibration is enough, but then the errors cannot be told apart.
- **We:** repeat the same calibration: three groups in SuperWASP, six in ASAS-3.
- **Source:** plugin pages `superwasp_dr1.md`, section 5, and `asas3.md`.

### An answer that already exists: Gaia DR2 at GAVO

The GAVO data centre publishes the Gaia DR2 light curves (<http://dc.g-vo.org/tableinfo/gaia.instance_G>). The file that
we looked at is of the star 1866721434011386240, requested on 2026-06-17 (`request_date` 2026-06-17T11:28:50Z). It has `obs_time`, `phot`, `flux` and
`flux_error`, and it describes them twice.

**In the usual elements** there are two photcal groups with the same values, one for `phot` and one for `flux`. The column
`flux_error` is in neither and has no `ref`. So these elements do not say whose error it is.

**In the MIVOT block** the pair is declared, separately from the calibration:

```xml
<mivot:INSTANCE dmtype="phot:PhotCal">
  ...
  <mivot:ATTRIBUTE dmrole="value" ref="flux"/>
</mivot:INSTANCE>
<mivot:INSTANCE dmtype="ivoa:Measurement">
  <mivot:ATTRIBUTE dmrole="value" ref="flux"/>
  <mivot:ATTRIBUTE dmrole="statError" ref="flux_error"/>
</mivot:INSTANCE>
```

- **This is our idea in another form:** one object for "how is it calibrated", another one for "what belongs together".
- **It looks able to solve case 1:** nothing in this form stops two `Measurement` objects from using the same error. To be
  checked in the standards.
- **It is not finished.** The file marks three of its models as `not-model` (`urn:dachsjunk:not-model:…`). We did not find a
  type `Measurement` in the IVOA base model that the prefix `ivoa` stands for
  ([IVOA-v1.vo-dml.xml](https://www.ivoa.net/xml/VODML/IVOA-v1.vo-dml.xml)). An IVOA Recommendation exists for this purpose, the
  [Astronomical Measurements Model 1.0](https://www.ivoa.net/documents/Meas/): "The association of the determined 'value'
  with corresponding errors".
- **Not every file has it.** Our OGLE service uses the same software (DaCHS), and its file has no `Measurement` for `phot`
  and `mag_err`.
- **The magnitude has no error,** and only the text of the table says how to estimate one: `1.09*flux_error/flux`, when
  `flux_error/flux` is below 0.1.
- **volightcurve does not read MIVOT.** It pairs `flux` with `flux_error` only because they are the only flux and the only flux
  error of the table (conventions.md, rule 3.4).

So the choice for a proposal is: a simple GROUP that every VOTable reader can use, or the MIVOT way, or both with the same
meaning.

### Idea: a group only for coupling

Independent of the calibration. The names are only a sketch:

```xml
<GROUP name="measurement">
  <FIELDref ref="mag"         utype="...value"/>
  <FIELDref ref="mag_err"     utype="...error"/>
  <FIELDref ref="obs_time"    utype="...time"/>
</GROUP>
<GROUP name="measurement">
  <FIELDref ref="mag_calib"   utype="...value"/>
  <FIELDref ref="mag_err"     utype="...error"/>
  <FIELDref ref="obs_time"    utype="...time"/>
</GROUP>
```

- It solves cases 1 to 4. The photcal group would only say how a column is calibrated.
- The VOTable format would not change: VOTable 1.5, section 4.9, already describes groups for things "which are logically
  connected, like a value and its error". Only the name and the roles need an agreement.
- It could also hold the quality flag, the limit and the exposure time of a value.

### 5. Error column that is not the error of the star (ASAS-3)

- **Archive:** "ERR_x are not individual photometric errors, but average for the frame". A star of 13.7 mag has a median
  error of 0.043 and a real scatter of 0.135.
- **Problem:** the UCD `stat.error;phot.mag` does not show the difference.
- **We:** say it in the description and in a warning.
- **Source:** plugin page `asas3.md`, section 4.
- **Idea:** none yet.

## B. Photometric calibration

**What the Note offers.** "A service providing time series of the type light-curve MUST provide this element", and the
group contains `filterIdentifier`, `zeroPointFlux`, `magnitudeSystem` and `effectiveWavelength` (section 3.1). It does
not say what to do when one of them is not known. It does not contain the magnitude that belongs to the zero-point flux.

### 6. Flux in electron/s, zero point in Jy (Gaia DR4, Gaia DR2 at GAVO)

- **Archive:** one group for the flux (in electron/s) and the magnitude, with a zero point in Jy.
- **Problem:** the zero point fits the magnitude, but not the flux. The example in section 4.2 of the Note has the same
  form: fluxes in `s**-1`, zero point in Jy.
- **Gaia DR2 at GAVO** has a separate group for the flux, but with the same 2836.53 Jy. The zero point that connects its
  magnitudes and fluxes is another one: `phot + 2.5 log10(flux)` is 25.6884 in all 38 rows.
- **We:** issue two groups: Jy for the magnitude, and electron/s with another reference magnitude for the flux.
- **Source:** plugin page `gaia_dr4_esac.md`.
- **Idea:** the Note could say which columns `zeroPointFlux` is valid for, and add the reference magnitude.
  `photDM:PhotCal.zeroPoint.referenceMagnitude.value` (the PhotDM 1.1 UType, REC Appendix C) is what we write.

### 7. No zero point exists, or it is unknown (NGTS, AAVSO, MMT-9, FRAM)

- **Archive:** NGTS has only relative photometry, on purpose. AAVSO, MMT-9 (`mag`) and some FRAM bands give no zero point.
- **Problem:** the Note asks for a value that does not exist. "There is none" and "we do not know it" look the same.
- **We:** leave the PARAM out and say the reason in the DESCRIPTION of the group.
- **Source:** plugin pages `ngts_dr2.md`, `aavso_aid.md`, `mmt9.md`, `fram.md`.
- **Idea:** say that the PARAMs may be missing, and have a word for "relative photometry".

### 8. Zero point added by the publisher (MMT-9, FRAM, ASAS-3, SuperWASP)

- **Archive:** says only "Johnson V" or similar.
- **Problem:** without a zero point the magnitude cannot be converted. If the publisher adds one, for example from the SVO
  Filter Profile Service, a program cannot see that it is not from the archive. SVO itself marks this value as calculated,
  not specified.
- **We:** add it and write "our choice" in the DESCRIPTION.
- **Source:** plugin page `mmt9.md`, section 5; <https://svo2.cab.inta-csic.es/theory/fps/index.php?id=Generic/Johnson.V>.
- **Idea:** a PARAM for the origin of the calibration: declared by the archive, or added by the publisher, and from where.

### 9. Magnitude that is only half calibrated (MMT-9)

- **Archive:** `Mag` is measured in white light with a zero point set by V, without the colour of the star. `MagCalib` is
  corrected with a colour that the archive fits to the light curve; it can be wrong (46.9 for one star).
- **Problem:** neither is simply "V". There is no way to say "white light, zero point from V", or to say which colour was
  used.
- **We:** filter name `Clear` without an identifier; the colour as a PARAM `b_v_used`; explanations in words.
- **Source:** plugin page `mmt9.md`, sections 4 and 5.
- **Idea:** none yet. FRAM (band N) has the same situation with R.

### 16. Negative fluxes; Pogson or asinh magnitudes (ATLAS, SDSS Stripe 82, Rubin)

- **Archive:** forced and difference-image photometry gives fluxes that can be zero or negative.
  - **ATLAS forced photometry** (difference images): a variable star "may be either brighter or fainter than the template
    image used for subtraction" (ATLAS FAQ). For a negative flux ATLAS writes the magnitude of the absolute value with a
    minus sign, for example -12.870 for -25834 µJy. That is neither a Pogson nor an asinh magnitude.
  - **Rubin** publishes forced photometry as fluxes in nJy. Its tutorial does not recommend converting forced fluxes to
    magnitudes, because they can be negative, and gives the Pogson conversion `m = -2.5 log(f) + 31.4` only "for
    positive fluxes" (DP2 tutorial 201.06, ForcedSourceOnDiaObject).
  - **SDSS** catalogue magnitudes "are not standard Pogson magnitudes, but asinh magnitudes" (Lupton, Gunn & Szalay
    1999), designed "to behave reasonably at low signal-to-noise ratio and even at negative values of flux, where the
    logarithm in the Pogson magnitude fails". The softening parameter `b` differs per band. SDSS imaged Stripe 82 many
    times, so there are light curves in these magnitudes (Ivezić's Stripe 82 variable source catalog v1.1: 67,507
    sources, a light curve file each).
  - **SDSS Stripe 82 Light-Motion Curve Catalogue** (LMCC, Bramich et al. 2008, 2008MNRAS.386..887B, section 2.5,
    Table 3): 3,700,548 light curves, one text file each, with "PSF Luptitude" and "PSF Flux" ("normalised by the flux
    from a zero-th magnitude object", f/f0) for every point. Checked on 46,170 points (the first 300 files of
    `LMCC.RA_03_to_04.tar.bz2`): luptitude and flux agree with the SDSS asinh formula and the SDSS `b` per band to the
    printed digits (largest difference 0.0001 mag) in all five bands. 1,730 of the 9,234 u points have a negative
    flux and a finite luptitude, up to 28.42. The files give neither `b` nor f0; the paper sends the reader to Lupton,
    Gunn & Szalay 1999. Column 24, "Photometric Zero Point", is a "Fractional flux offset applied to the flux values"
    (0.15 to 1.21 in the points checked), not a calibration for the reader.
- **Problem:** the Note's group has `zeroPointFlux` and `magnitudeSystem` (section 3.1), but no zero-point type and no
  softening parameter. An asinh magnitude is read as Pogson, which is wrong for faint points; without `b` it cannot be
  turned back into flux at all. A publisher that turns a negative-flux series into magnitudes, or a client that does it
  for display, has no way to say how.
- **PhotDM 1.1 has it:** `ZeroPoint.type` with 0 Pogson (default), 1 Asinh, 2 LinearFlux (section 3.4.4), the class
  `AsinhZeroPoint` with `softeningParameter` (section 3.6.1), and the asinh formula (section 2, Eq. 14).
- **We:** ATLAS: we keep the flux and leave the magnitude empty where the flux is zero or negative. SDSS Stripe 82: not
  yet a plugin. volightcurve has `AsinhZeroPoint` only as a stub, and it reads an asinh calibration as Pogson
  (`known_issues.md`, issue 6).
- **Example:** [`examples/sdss_s82_lmcc_example_u.xml`](examples/sdss_s82_lmcc_example_u.xml) (15 points, 7 with negative
  flux) and [`examples/sdss_s82_lmcc_example_i.xml`](examples/sdss_s82_lmcc_example_i.xml), the LMCC light curve of
  SDSS J030000.04+005615.1, values unchanged. Built by hand for this proposal, not by a plugin, with
  [`examples/build_sdss_s82_lmcc_example.py`](examples/build_sdss_s82_lmcc_example.py). Each file has two photcal
  groups with the same filter and f0: one for the luptitudes, one for the fluxes. `zeroPointType` and
  `softeningParameter` are proposed; the other PARAMs are the Note's. DESCRIPTIONs are left out below.
  - **Asinh magnitudes** (PhotDM 1.1 section 3.6). `b` = 1.4e-10 is the SDSS u value; i has 1.8e-10.

    ```xml
    <GROUP ID="photcal_lup" name="photcal">
      <PARAM name="filterIdentifier" datatype="char" arraysize="*" utype="photDM:PhotometryFilter.identifier" value="SLOAN/SDSS.u"/>
      <PARAM name="zeroPointFlux" datatype="double" unit="Jy" utype="photDM:PhotCal.zeroPoint.flux.value" value="3631"/>
      <PARAM name="zeroPointReferenceMagnitude" datatype="double" unit="mag" utype="photDM:PhotCal.zeroPoint.referenceMagnitude.value" value="0"/>
      <PARAM name="magnitudeSystem" datatype="char" arraysize="*" utype="photDM:PhotCal.magnitudeSystem.type" value="AB"/>
      <PARAM name="zeroPointType" datatype="int" ucd="meta.code" utype="photDM:PhotCal.zeroPoint.type" value="1"/>
      <PARAM name="softeningParameter" datatype="double" ucd="phot.calib" utype="photDM:AsinhZeroPoint.softeningParameter" value="1.4e-10"/>
      <FIELDref ref="psf_lup"/>
      <FIELDref ref="psf_lup_error"/>
    </GROUP>
    ```

    Flux in Jy from a luptitude `m` (the inverse of the SDSS formula; PhotDM 1.1 Eq. 28 in another form):

    ```python
    f_jy = 2 * b * f0 * np.sinh(-np.log(10) / 2.5 * (m - m_R) - np.log(b))
    ```

  - **Maggies**, flux relative to f0 (PhotDM 1.1 section 3.7, linear flux, Eq. 30: f = f0 m / m_R). The reference
    value `m_R` is 1 for maggies and would be 1e9 for nanomaggies. The flux column and the reference value are
    dimensionless, written `unit=""`. This follows VOUnits 1.1 section 2.8 (providers "should indicate this with an
    empty string") and astropy 8.0.3, which reads `""` and `"1"` as dimensionless, writes `""`, and reads a missing
    unit as none declared. VOUnits section 2.2 says the opposite ("the empty string is not a valid units string").
    A quoted `'maggy'` would be a unit no software can convert.

    ```xml
    <GROUP ID="photcal_flux" name="photcal">
      <PARAM name="filterIdentifier" datatype="char" arraysize="*" utype="photDM:PhotometryFilter.identifier" value="SLOAN/SDSS.u"/>
      <PARAM name="zeroPointFlux" datatype="double" unit="Jy" utype="photDM:PhotCal.zeroPoint.flux.value" value="3631"/>
      <PARAM name="zeroPointReferenceMagnitude" datatype="double" unit="" utype="photDM:PhotCal.zeroPoint.referenceMagnitude.value" value="1"/>
      <PARAM name="magnitudeSystem" datatype="char" arraysize="*" utype="photDM:PhotCal.magnitudeSystem.type" value="AB"/>
      <PARAM name="zeroPointType" datatype="int" ucd="meta.code" utype="photDM:PhotCal.zeroPoint.type" value="2"/>
      <FIELDref ref="psf_flux"/>
      <FIELDref ref="psf_flux_error"/>
    </GROUP>
    ```

    Flux in Jy from a value `v` in maggies, and a Pogson AB magnitude (positive fluxes only):

    ```python
    f_jy = f0 * v / m_R
    m_ab = -2.5 * np.log10(v / m_R)
    ```

  - **Check:** on the u file the two Jy values agree for all 15 points to 1.2e-4 (print rounding of the archive);
    for example -8.31e-08 Jy for the first point, from both columns.
  - **Caveat:** 3631 Jy is nominal. SDSS is "close to but not exactly" AB: uAB = uSDSS − 0.04 and zAB = zSDSS + 0.02
    mag are estimates "not precise to better than 0.01 mag" (<https://www.sdss4.org/dr17/algorithms/fluxcal/>). The
    files say this in the `magnitudeSystem` DESCRIPTION; the Jy are as good as that.
  - **Open:** the Note's `zeroPointReferenceMagnitude` has to mean "measurement of reference" for type 2 (PhotDM 1.1
    section 3.7.1). This should be said, or the PARAM given a neutral name.
- **PhotDM 1.1 has mistakes here** (REC-PhotDM-1.1-20221101.pdf; the same in the source, ivoa-std/PhotDM commit
  89ab257, `PhotDM.tex`):
  - Eq. 14 (section 2, PDF page 10): `m = 2.5/ln(10) [sinh^-1(f/(2 b f0)) + ln(b)]`, without the leading minus sign.
  - Table 3 (section 3.6.1, PDF page 25), "Values used for SDSS DR5 asinh magnitudes": `1.4 × 10^10` and so on; SDSS gives
    `1.4×10-10`.
  - Eq. 29 (section 3.6.3, PDF page 25): `m = m_R − (−2.5/ln(10)) [...]`, which gives m ≈ −24 for an m ≈ +24 source.
    Eq. 28 (section 3.6.2, the inverse) and Eq. 45 (appendix A.2) have the right sign.
  - Appendix A.2, the expansion after Eq. 45: `ln(f/(2bf0)) + sqrt(1 + f²/(4b²f0²))` as a sum, where asinh x is
    `ln(x + sqrt(1 + x²))`.
- **Source:** <https://www.sdss4.org/dr17/algorithms/magnitudes/> (section "SDSS Asinh Magnitudes");
  <https://faculty.washington.edu/ivezic/sdss/catalogs/S82variables.html>;
  <https://dp2.lsst.io/tutorials/notebook/201/notebook-201-06.html>;
  <https://dp1.lsst.io/products/catalogs/dia_forced_source.html>; plugin page `atlas.md`;
  <https://www.ivoa.net/documents/PHOTDM/20221101/REC-PhotDM-1.1-20221101.pdf>. Checked on 2026-12-19. The Stripe 82 page
  says only "magnitude"; that its files are asinh is still to be confirmed (Ivezić et al. 2007, AJ 134, 973).
  LMCC: <https://arxiv.org/abs/0801.4894> (section 2.2, section 2.5, Table 3);
  <http://das.sdss.org/value_added/stripe_82_variability/SDSS_82_public/>; SDSS `b`, f0 = 3631 Jy and the AB offsets
  (uAB = uSDSS − 0.04, zAB = zSDSS + 0.02): <https://www.sdss4.org/dr17/algorithms/fluxcal/>.
- **Idea:** the Note could take over `zeroPointType` and `softeningParameter` from PhotDM 1.1, and say what a magnitude
  column holds where the flux is zero or negative.

### 17. Flux only, with two calibrations: to magnitude and to Jy (UPJS VEB, planned)

- **Archive:** the planned UPJS VEB service ships fluxes in electron/s and no magnitude column. The publisher knows both
  constants of the band: the instrumental zero point ZP (the magnitude of 1 electron/s, as Gaia's 25.6884 in case 6)
  and F0, the flux in Jy of a magnitude-0 star in the same magnitude system (Vega).
- **Problem:** a Note group holds one zero point, that is one step. Here a reader needs two from the same column:
  electron/s → mag, and electron/s → Jy. The second step, written as mag → Jy, belongs to a magnitude column that the
  file does not have.
- **What PhotDM 1.1 offers:** both steps are constants, so electron/s → Jy is one factor, F0 · 10^(−0.4 ZP) Jy per
  electron/s. That is a linear-flux zero point (`ZeroPoint.type` = 2, section 3.7, Eq. 30: f = f0 m / m_R), with
  f0 = F0 Jy and m_R = 10^(0.4 ZP) electron/s: the count rate of a magnitude-0 star. PhotDM calls m_R "the measurement
  of reference", so it carries the unit of the column.
- **Idea:** the flux column in two groups (VOTable allows a FIELD in several GROUPs through `FIELDref`). ZP and F0 are
  symbols here, not values.

  ```xml
  <GROUP ID="photcal_mag" name="photcal">    <!-- electron/s -> Vega magnitude -->
    <PARAM name="filterIdentifier" ... value="Generic/Bessell.V"/>
    <PARAM name="zeroPointFlux" unit="electron/s" ... value="1"/>
    <PARAM name="zeroPointReferenceMagnitude" unit="mag" ... value="ZP"/>
    <PARAM name="magnitudeSystem" ... value="Vega"/>
    <PARAM name="zeroPointType" ... value="0"/>
    <FIELDref ref="flux"/>
  </GROUP>
  <GROUP ID="photcal_jy" name="photcal">     <!-- electron/s -> Jy -->
    <PARAM name="filterIdentifier" ... value="Generic/Bessell.V"/>
    <PARAM name="zeroPointFlux" unit="Jy" ... value="F0"/>
    <PARAM name="zeroPointReferenceMagnitude" unit="electron/s" ... value="10**(0.4 ZP)"/>
    <PARAM name="magnitudeSystem" ... value="Vega"/>
    <PARAM name="zeroPointType" ... value="2"/>
    <FIELDref ref="flux"/>
  </GROUP>
  ```

  ```python
  m_vega = ZP - 2.5 * np.log10(v / 1.0)      # photcal_mag: Pogson, f0 = 1 electron/s, m_R = ZP
  f_jy = F0 * v / 10**(0.4 * ZP)             # photcal_jy: linear, f0 = F0 Jy, m_R = 10**(0.4 ZP) electron/s
  ```

  Both agree: F0 · 10^(−0.4 m_vega) = F0 · 10^(−0.4 ZP) · v. The Jy are a band average and depend on the spectrum of
  the star, as with any zero point.
- **Example on real data:** [`examples/gaia_dr2_gavo_1866721434011386240_example.vot`](examples/gaia_dr2_gavo_1866721434011386240_example.vot),
  the GAVO Gaia DR2 file of section A
  ([original](examples/gaia_dr2_gavo_1866721434011386240_orig.vot)) with only its two photcal groups rewritten, by
  [`examples/build_gaia_dr2_gavo_example.py`](examples/build_gaia_dr2_gavo_example.py). The flux column (`s**-1`) is
  in two groups: Pogson, f0 = 1 s**-1, m_R = 25.6884 mag (→ Vega G magnitude), and linear, f0 = 2836.53 Jy,
  m_R = 10^(0.4 · 25.6884) = 18852111512.537846 s**-1 (→ Jy). `phot` keeps the archive's 2836.53 Jy, with m_R = 0
  added. 25.6884 comes from the file: phot + 2.5 log10(flux) is 25.68840 in all 38 rows. Checks on the file: flux →
  magnitude gives `phot` to 4e-8 mag; flux → Jy directly and flux → magnitude → Jy agree to 1.5e-15.
- **Needs in the Note:** `zeroPointType` (as in case 16); one column in more than one photcal group; a reference value
  whose unit follows the type (mag for types 0 and 1, the unit of the column for type 2), so a neutral name rather than
  `zeroPointReferenceMagnitude`.

### Idea: how a program chooses among several calibrations of one column

A photcal relates two sides: a measurement and a flux in the unit of f0. The type and the unit of the column say on
which side the column is, and so what the group gives:

| Type | Unit of the column | The column is | The group gives |
| --- | --- | --- | --- |
| 0 Pogson, 1 asinh | `mag` | the magnitude | flux in the unit of f0 |
| 0 Pogson, 1 asinh | convertible to the unit of f0 (Gaia: electron/s with f0 = 1 electron/s) | the flux | magnitude in `magnitudeSystem` |
| 2 linear flux | convertible to the unit of m_R | the measurement | flux in the unit of f0 |

The rule, for a column and a goal:

1. Take every photcal group that references the column.
2. For each, find what it gives (table above).
3. Keep the groups whose result fits the goal: for Jy, a unit convertible to Jy; for a magnitude, `mag`, and the
   `magnitudeSystem` too if the goal names one (Vega or AB).
4. One left: use it. None: refuse and say that the file has no calibration for this goal. More than one: refuse as
   ambiguous, unless the file says which is preferred. Never pick one silently.

Only the type, the units and the magnitude system decide; no names. The UCD (`phot.mag` or `phot.flux`) can serve as a
check. Examples:

- UPJS VEB (case 17), flux in electron/s: goal Jy → `photcal_jy`; goal magnitude → `photcal_mag`.
- Gaia (case 6): the flux column with its instrumental Pogson group gives a magnitude; the magnitude column with a
  Pogson group in Jy gives Jy. A linear group on the flux column gives Jy directly (the Gaia DR2 example of case 17).
- SDSS Stripe 82 (case 16): the luptitude column with an asinh group gives Jy; the maggies with a linear group give Jy.

**Asinh magnitudes follow the same rule.**

- Flux column in Jy: one asinh group (type 1, f0 in Jy, m_R, `b`) serves both columns. For the luptitude column it gives
  the flux in Jy, for the flux column the luptitude.
- Flux column in another unit: two groups. Maggies (SDSS): an asinh group for the luptitudes and a linear group for the
  maggies (f0 = 3631 Jy, m_R = 1), as in the LMCC example. Electron/s: an asinh group for the luptitudes and a linear
  group for electron/s → Jy, as in case 17. Luptitudes computed from the electron/s column would need a third group,
  asinh with f0 in electron/s.
- **`b` is tied to f0.** SDSS: "The quantity b is measured relative to f0, and thus is in maggies"
  (<https://www.sdss4.org/dr17/algorithms/magnitudes/>). The physical quantity is the product b·f0, a flux of about
  the 1σ sky noise. With Pogson, (f0, m_R) and (k·f0, m_R − 2.5 log k) give the same magnitudes. With asinh they do only
  if `b` becomes b/k as well. So an asinh group with f0 = 1 electron/s cannot take the SDSS value 1.4e-10 unchanged; a
  publisher who copies `b` between groups with different f0 gets wrong luptitudes without any warning.
- **Idea:** the Note says "`b` in units of the group's f0", or gives the softening as a flux, b·f0 with a unit, which
  removes the trap.

### 18. Calibration PARAMs referenced from the group (UPJS DaCHS services: OGLE, UPJS, personal time series)

- **Archive:** the photcal group holds one PARAM and points to three table PARAMs with `PARAMref`; the role is on the
  reference. From the OGLE file (`tests/data/ogle_dachs_paramref.xml`, server `https://skvo.science.upjs.sk`, DaCHS 2.13):

  ```xml
  <GROUP ID="phot_def" name="photcal">
    <PARAM name="magnitudeSystem" ucd="meta.code" utype="photDM:PhotCal.magnitudeSystem.type" value="Vega"/>
    <FIELDref ref="phot" utype="adhoc:location"/>
    <PARAMref ref="fps_filter_id" utype="photDM:PhotometryFilter.identifier"/>
    <PARAMref ref="zeropoint" utype="photDM:PhotCal.zeroPoint.flux.value"/>
    <PARAMref ref="ssa_specmid" utype="photDM:PhotometryFilter.spectralLocation.value"/>
  </GROUP>
  ...
  <PARAM ID="ssa_specmid" name="ssa_specmid" ucd="em.wl.effective" unit="m"
         utype="ssa:Char.SpectralAxis.Coverage.Location.Value" value="8.020142e-07"/>
  ```

  The same pattern is in the UPJS and personal time series (`lc_discovery/tests/data/upjs_ts_V_raw.xml`,
  `personal_ts_V_raw.xml`). The referenced PARAMs `fps_filter_id` and `zeropoint` carry utypes with the prefix `photdm:`
  in lower case; the `PARAMref`s write `photDM:`.
- **What it gives:** one value, two meanings, no copy. `ssa_specmid` is the SSA spectral location (its own utype) and,
  through the `PARAMref`, the filter's `spectralLocation.value`. The filter and the zero point are published once, as
  SSA metadata, and the calibration uses them.
- **VOTable allows it:** a GROUP may hold "any mixture of FIELDreferences, PARAMeters, PARAMreferences and other
  GROUPs"; "PARAMref is a logical definition of a parameter that refers to a PARAM element defined elsewhere in the
  parent TABLE or RESOURCE" (VOTable 1.5, section 4.9). "The FIELDref and PARAMref elements may have a utype and ucd
  attribute" (section 9.1, since VOTable 1.2).
- **Problem:** the Note does not mention `PARAMref`. Section 3.1 defines the group by its PARAMs, each of which "MUST
  have" its attributes. A reader that follows the Note looks for PARAMs inside the group and finds no filter and no
  zero point here. The Note does not say which utype counts when the reference and the referenced PARAM differ.
- **Idea:** the Note allows `PARAMref` in the photcal group, as VOTable does, with the rule that inside the group the
  role on the `PARAMref` (its utype) decides. This is the same mechanism as roles on `FIELDref`, which several
  calibrations per column (case 17) would use too.

## C. Time

**What the Note offers.** TIMESYS with the time scale, the reference position and the origin. The words "exposure",
"start" and "middle" are not in the Note.

### 10. Start or middle of the exposure (ASAS-3, MMT-9, FRAM, NGTS)

- **Archive:** MMT-9, FRAM and ASAS-3 do not say which moment the time means. NGTS does not say it clearly either.
- **Problem:** for ASAS-3 the difference is 90 s. It took a comparison of twelve stars with SuperWASP to find that its
  time is the start of the exposure.
- **We:** say it in the description, or say that it is unknown.
- **Source:** plugin pages `asas3.md` and `ngts_dr2.md`, sections "Time".
- **Idea:** a word for the moment (start, middle, end, unknown) next to the time column, and the exposure time as a PARAM or
  a column.

### 11. Unknown time scale or reference position (AAVSO, MMT-9, FRAM)

- **Archive:** AAVSO and MMT-9 give a (Modified) Julian Date and no more. FRAM says UTC, but not whether the time is
  corrected to the Sun. In AAVSO one observer may have submitted heliocentric times and another not.
- **What exists:** `UNKNOWN` in both IVOA vocabularies, [timescale](http://www.ivoa.net/rdf/timescale) and
  [refposition](http://www.ivoa.net/rdf/refposition). This works.
- **Problem:** partial knowledge is lost. For MMT-9 we know that it is not local time, and that it agrees with UTC to about
  a minute. Also, one TIMESYS cannot describe rows of different kinds.
- **Source:** plugin pages `aavso_aid.md`, section 3.1, and `mmt9.md`.
- **Idea:** a place for the possible error of the time, in seconds.

### 12. One heliocentric correction for the whole image (ASAS-3)

- **Archive:** stars 4 to 6 degrees apart have the same HJD on the same image, although their corrections differ by up to
  54 s.
- **Problem:** `HELIOCENTER` promises more than the data have.
- **Source:** plugin page `asas3.md`.
- **Idea:** the same as in case 11.

## D. Quality and selection

**What the Note offers.** Nothing: the words "quality", "flag" and "limit" are not in the Note.

### 13. Quality flags (Hipparcos, ASAS-SN, MMT-9)

- **Archive:** Hipparcos and ASAS-SN have bit masks with a documented meaning. MMT-9 has numbers without an explanation.
- **Problem:** a program cannot learn which rows are good.
- **We:** Hipparcos: an added column `is_accepted`. ASAS-SN: the meaning of the bits in an INFO.
- **Source:** plugin pages `hipparcos.md`, section 3, `asassn.md`, section 3, `mmt9.md`.
- **Idea:** one agreed column or PARAM that says "these rows are good".

### 14. Upper limits (AAVSO, ASAS-SN)

- **Archive:** AAVSO marks "fainter than" with a column `fainterThan`; the limit stands in the column of the magnitude.
  ASAS-SN writes the limit instead of the magnitude, with the error 99.999.
- **Problem:** a program takes the limit for a measured magnitude.
- **We:** AAVSO: unchanged, with the column. ASAS-SN: an empty magnitude and a separate column `limit`.
- **Source:** plugin pages `aavso_aid.md` and `asassn.md`, section 3.
- **Idea:** limits in their own column, coupled to the value (group of section A).

### 15. Rows left out by the publisher (MMT-9, FRAM)

- **Archive:** many measurements are bad. For one star only 39 of 4052 pass the quality cuts.
- **Problem:** the reader should know that rows are missing, and where to find them.
- **We:** INFO `left_out_rows` (a sentence) and INFO `full_table` (an address).
- **Source:** plugin pages `mmt9.md`, section 3, and `fram.md`, section 4.
- **Idea:** agreed names for these two INFOs.

## Smaller remarks on the Note

- The group name MUST be `PHOTCAL`, while other files in use write `photcal` (for example our OGLE service).
- Links go in two directions: `ref` from the column (the Note) or `FIELDref` in the group (VOTable 1.5 and the example in
  PhotDM 1.1). Nobody says what is valid when they disagree. See conventions.md, section 2.
- The zero-point **flux** has the UCD `phot.mag;arith.zp` in the Note. We write `phot.flux;arith.zp`.

## To check before we write a proposal

1. **MIVOT and the Measurements model.** They can couple a value with its error (see Gaia DR2 at GAVO). Can two values share
   one error? Can the time, the limit and the quality be coupled too? Which programs read it?
2. Is there a newer version of the Note, or a discussion about one?
3. Does PhotDM 1.1 have a place for the origin of a calibration (case 8)?
4. The answers of the MMT-9 and FRAM author may change cases 7 to 11.
