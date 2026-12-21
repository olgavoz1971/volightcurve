# Corrections and clarifications of the annotation proposal

Found while implementing the proposal in our issued light curves (ticket
"Proposed annotation in our issued light curves", `TODO.md`). We follow the
proposal; where it is silent or causes a problem, we decide here and note what
the proposal could say. Nothing here is sent to the proposal until decided.

Proposal: `lightcurve-annotation/proposal/light-curve-annotation.md`, commit
`7e0cf65`.

## 1. Only values are members of a `PHOTCAL` group (2026-12-21)

**Proposal now.** Section 3.2: each value MUST be connected to a `PHOTCAL`
group, by `ref` or by `FIELDref`. It does not say whether errors,
signal-to-noise ratios, times or flags may be members as well.

**Problem.**

- A `PHOTCAL` group says how to convert a value. If an error is a member, a
  reader cannot tell "converted by this group" from "belongs with these
  columns". A `Pogson` zero point applied to a flux error gives nonsense.
- The fallback of section 3.5, step 3 ("every column referencing a `PHOTCAL`
  group is a value") would make errors values.
- With two calibrations for one flux (section 3.3), the error would be in a
  `Pogson` group that must not be applied to it.
- The `measure` group already pairs the error with its value; a second
  statement in `PHOTCAL` can disagree with it.

Nothing is lost: the error's value is found in the `measure` group, and the
value's `PHOTCAL` group gives the calibration (section 3.5).

**Our decision.** The writer lists only flux and magnitude values in a
`PHOTCAL` group. Errors, signal-to-noise ratios, times and flags are members
of the `measure` group only. The reader still accepts errors in `PHOTCAL`
groups in files without `measure` groups (old style).

**For the proposal.** Section 3.2 or 3.3 could add: "Only values are members
of a `PHOTCAL` group."

## 2. A measurement of any quantity, and links between measurements (2026-12-21)

**Proposal now.** Section 3.2: the value of a `measure` group is `phot.flux…`
or `phot.mag…`; "A reader ignores a member whose role is not in the table
above." UC4 calls the TESS background (`SAP_BKG`) "a flux in the same unit that
is not a measurement of the target"; section 3.5, step 5 (couple the columns),
and example 5.3 leave it out of every `measure` group, so it is not a
dependent variable.

**Problem.** A client may want the background as a light curve of its own
(plot it against time), and needs to know which flux it belongs to (use case:
remove the parts of the SAP flux where the background is too high). The same
holds for seeing, airmass, centroids and others. A new role for each of them
would not end.

Facts, SPOC 2-min light curve of TIC 455790537, sector 16, read from the file
(Lightkurve cache, `tess2019253231442-s0016-0000000455790537-0152-s_lc.fits`,
extension 1): `SAP_BKG` (`e-/s`, "aperture phot. background flux") and
`SAP_BKG_ERR` (`e-/s`, "ap. phot. background flux error"); there is no
`PDCSAP_BKG`. UCD list 1.6, line 236: `instr.background`, "Instrumental
background", syntax code E (a photometric quantity, may be the first word).

**Our decision.**

1. A measurement is any quantity given over time. Its value is the member
   whose role is not an error, systematic error, ratio, time or flag; the UCD
   of the value says what it is (`phot.flux`, `instr.background`,
   `obs.airMass`, `instr.obsty.seeing`, ...). Errors are paired by the
   existing rule (`stat.error;instr.background`). A `PHOTCAL` group is required
   only for flux and magnitude values; another value may have one (the
   background, in the unit of the flux).
2. A measurement links to the measurements that describe its conditions with
   a nested `GROUP name="related"` whose `ref` is the `ID` of the other
   `measure` group. The link says only "related"; the UCD of the other value
   says what it is. Several measurements may link to the same one.

```xml
<GROUP ID="measure_SAP_BKG" name="measure">
  <FIELDref ref="SAP_BKG"     ucd="instr.background"/>
  <FIELDref ref="SAP_BKG_ERR" ucd="stat.error;instr.background"/>
  <FIELDref ref="TIME"        ucd="time.epoch"/>
</GROUP>
<GROUP ID="measure_SAP_FLUX" name="measure">
  <FIELDref ref="SAP_FLUX"     ucd="phot.flux"/>
  <FIELDref ref="SAP_FLUX_ERR" ucd="stat.error;phot.flux"/>
  <FIELDref ref="TIME"         ucd="time.epoch"/>
  <FIELDref ref="QUALITY"      ucd="meta.code.qual"/>
  <GROUP name="related" ref="measure_SAP_BKG"/>
</GROUP>
```

**What VOTable 1.5 says** (checked 2026-12-21):

- Allowed: section 4.9, "The GROUP element can have the name, ID, ucd, utype
  and ref attributes. It can include a DESCRIPTION, and any mixture of
  FIELDreferences, PARAMeters, PARAMreferences and other GROUPs. … The
  recursivity of the GROUP element enables a definition of arbitrarily complex
  structures." The schema (`Group`) allows `GROUP` inside `GROUP` and gives
  `ref` the type `xs:IDREF`; section 3.2: the `ref` "represents a reference to
  an identifier which must exist in the VOTable document".
- Not defined: a general meaning of `GROUP/@ref`, or relations between groups.
  Each `ref` VOTable defines has its own meaning: `FIELD`/`PARAM` "quote
  another element of the document in the definition" (section 4.1); `TABLE`,
  "a table having a structure identical to the one referenced" (3.8); `VALUES`,
  the domain is reused (4.7); `GROUP name="foreignKey"`, the table with the
  primary key (4.10).
- Naming conventions are VOTable's own way (section 4.10): "With a simple
  naming convention, the GROUP element may also specify some properties …";
  "Similar conventions could be added". The Note gives `FIELD/@ref` to the
  `PHOTCAL` GROUP its meaning in the same way (Note, section 3.1).
- Risk: for `TABLE` and `VALUES`, `ref` means "the same, reused". The meaning
  of `related` must therefore be stated in the proposal.
- For model annotation, MIVOT 1.0 has `REFERENCE` (section 4.11) for links
  between model instances; the plain-group annotation does not use it.

**For the proposal.** Section 3.2: the value is any quantity; the role table
gets "value: any other UCD"; the sentence "A reader ignores a member whose role
is not in the table above" goes. New element: `GROUP name="related"` with
`ref`, meaning "the referenced measurement describes the conditions of this
one; its value's UCD says what it is". UC4, section 3.5 step 5 and example 5.3:
the background is a measurement of its own, linked from the SAP measurement.

**Open.** Whether the TESS plugin links the background also from the PDCSAP
measurement: the file does not say so; it would be our reading of SPOC.
