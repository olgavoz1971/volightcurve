# Corrections and clarifications of the annotation proposal

Found while implementing the proposal in our issued light curves (ticket
"Proposed annotation in our issued light curves", `TODO.md`). We follow the
proposal; where it is silent or causes a problem, we decide here and note what
the proposal could say. Nothing here is sent to the proposal until decided.

Proposal: `lightcurve-annotation/proposal/light-curve-annotation.md`, commit
`2f4a475` (first written against `7e0cf65`; the sections cited are the same in
both). The Note: IVOA Note LightCurveTimeSeries 2023-11-22, text copy
`annotation_proposal/refs/Note-LightCurveTimeSeries-20231122.txt`.

**Status (2026-12-22).** Entries 1–3 are in the proposal since commit
`4e080fb` ("Calibration members, ancillary quantities, refined calibrations");
the current text is `8d67746`, where the use cases were renumbered (UC7 below
is UC6 there). What was taken differently is noted under each entry. From now
on we compare against the proposal as committed, not against this file. Entry 4
(2026-12-22) is kept as an open issue, not a rule (decided 2026-12-22).

Entries 1 and 2 were discussed with the proposal session on 2026-12-22 and
rewritten after that discussion; the wording notes of entry 2 (items 1, 2, 5,
6, 8) come from that session. Proposal line numbers refer to `2f4a475`.

## 1. Writers should list only values in a `PHOTCAL` group (2026-12-21, rewritten 2026-12-22)

**In the proposal (`4e080fb`), section 3.3, "Members", as suggested.**

**Proposal now.** Section 3.2: each value MUST be connected to a `PHOTCAL`
group, by `ref` or by `FIELDref`; the two kinds of connection add up. It does
not say whether errors, signal-to-noise ratios, times or flags may be members
as well. Section 3.5, step 3: in a table without `measure` groups, "every
column referencing a `PHOTCAL` group is a value".

**Problem.**

- A `PHOTCAL` group says how to convert a value. A `Pogson` or `Asinh` zero
  point applied to a flux error gives nonsense. (A `LinearFlux` group applied
  to a flux error gives the right answer, since the conversion is a factor.)
- With two calibrations for one flux (section 3.3), an error in a `Pogson`
  group would be in a group that must not be applied to it.
- The fallback of section 3.5, step 3 makes errors values when they reference
  a `PHOTCAL` group.
- The `measure` group already pairs the error with its value; a second
  statement in `PHOTCAL` can disagree with it.

**Why not a MUST.** The Note's own example gives the error a `ref` to the
`PHOTCAL` group: `<FIELD datatype="float" name="flux_error"
ucd="stat.error;phot.flux;em.opt" unit="s**-1" ref="phot_sys-G"/>` (Note text
copy, lines 550–552; again at 573 and 597). The Note, lines 346–348: "One or
more columns referencing a PHOTCAL GROUP. Clients can use any such column as a
dependent variable of a time series." A MUST would make the Note's example
invalid, against section 4 of the proposal (a file that follows the Note stays
valid).

**Our decision.** Our writer lists only values in a `PHOTCAL` group. Errors,
signal-to-noise ratios, times and flags are members of the `measure` group
only. Our reader accepts an error that references a `PHOTCAL` group, as in the
Note, and converts it only through its value.

**For the proposal.** Section 3.3: "A `PHOTCAL` group calibrates values. An
error is converted through its value (section 3.5), never by the group alone.
Writers SHOULD NOT list errors, signal-to-noise ratios, times or flags in a
`PHOTCAL` group; a `ref` from an error to the group, as in the Note, is
accepted." Section 3.5, step 3: a column referencing a `PHOTCAL` group is a
value unless its UCD begins with `stat.error` or `stat.snr`. Examples 5.1–5.5
already list only values; they do not change.

## 2. Ancillary members of a `measure` group (2026-12-21, rewritten 2026-12-22)

**In the proposal (`4e080fb`), reduced by the authors.** Section 3.2: the role
"ancillary quantity" (any other UCD; examples `instr.background`,
`instr.obsty.seeing`, `obs.airMass`, `pos.cartesian.x`,
`time.duration;obs.exposure`), "An error belongs to the member whose UCD
begins with the second word of the error's UCD", and "A background flux is
therefore written `instr.background`, not `phot.flux`". Not taken: the rule of
one ancillary member per UCD (item 6; now open issue 7 of the proposal), the
sentence on readers ignoring ancillary members (item 4), and special rules for
exposure time (item 8; it is only an example). Our writer does not refuse two
ancillary members with the same UCD either; their errors cannot be paired, and
`Measurement.problems()` reports such an error as belonging to two members.

**Proposal now.** Section 3.2: the value of a `measure` group is `phot.flux…`
or `phot.mag…`; line 180: "A reader ignores a member whose role is not in the
table above." UC4 (line 96): a reader must not take the background for a
value. Section 3.5, step 5, and example 5.3 leave the TESS background out of
every `measure` group.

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

**Options considered.**

- (a) First version of this entry: the value of a `measure` group may be any
  quantity, and a nested `GROUP name="related" ref="<measure ID>"` links a
  measurement to the measurements that describe its conditions. Not taken:
  - The Note keeps non-photometric series out on purpose: "Non-photometric
    time series will replace this mechanism with some other requirement"
    (Note text copy, lines 348–349).
  - `GROUP/@ref` would get a new meaning. VOTable 1.5 allows a nested `GROUP`
    with `ref` (section 4.9; schema `Group`, `ref` of type `xs:IDREF`) but
    defines no general meaning for it; for `TABLE` (3.8) and `VALUES` (4.7),
    `ref` means "the same, reused". MIVOT 1.0 `REFERENCE` (section 4.11) is
    the model-level way, outside the plain-group annotation.
  - An open value role would make any future role a value.
- (b) Taken: an ancillary role (suggested by the proposal session).

**Our decision.**

1. The role table gets one row: *ancillary*, a member whose UCD is not
   `phot.flux…` or `phot.mag…` and has none of the other roles. It describes
   the conditions of the measurement and is never a value. Its UCD says what it
   is (`instr.background`, `obs.airMass`, `instr.obsty.seeing`, ...). Its
   first word MUST NOT be `phot.flux…` or `phot.mag…`: the role comes from the
   first word, so `phot.flux;instr.background` would read as a second flux
   value, against the rule of one flux member per group (proposal line 173) and
   against UC4.
2. The error of an ancillary member is paired by the existing rule, the second
   word of the error's UCD (`stat.error;instr.background`). The rule must say
   "member (value or ancillary)" where it now says "value" (proposal lines 171
   and 289), or such an error has no owner.
3. An ancillary member needs no `PHOTCAL` group; its FIELD keeps its own unit.
4. A reader that does not use ancillary members ignores them.
5. An ancillary column shared by several measurements is listed in each of
   them, as `TIME` and `QUALITY` are. This needs no new rule: proposal line 181
   already says "A column **MAY** be a member of several `measure` groups, for
   one time or one flag shared by several values"; its reason is extended to
   ancillary columns. Example: one background column (per
   pixel) used for a PSF flux and two aperture fluxes:

   ```xml
   <GROUP ID="measure_psf_flux" name="measure">
     <FIELDref ref="psf_flux"     ucd="phot.flux"/>
     <FIELDref ref="psf_flux_err" ucd="stat.error;phot.flux"/>
     <FIELDref ref="time"         ucd="time.epoch"/>
     <FIELDref ref="bkg"          ucd="instr.background"/>
     <FIELDref ref="bkg_err"      ucd="stat.error;instr.background"/>
   </GROUP>
   <GROUP ID="measure_ap1_flux" name="measure">
     <FIELDref ref="ap1_flux"     ucd="phot.flux"/>
     <FIELDref ref="ap1_flux_err" ucd="stat.error;phot.flux"/>
     <FIELDref ref="time"         ucd="time.epoch"/>
     <FIELDref ref="bkg"          ucd="instr.background"/>
     <FIELDref ref="bkg_err"      ucd="stat.error;instr.background"/>
   </GROUP>
   <!-- measure_ap2_flux: the same -->
   ```

   The background (`e-/s/pix`) and the flux (`e-/s`) differ in unit; each
   keeps its own on its FIELD. Masking where the background is high needs no
   conversion; subtracting it needs the aperture area, which is not part of
   the annotation.
6. A group holds at most one ancillary member per UCD, written in the same
   form as the existing constraint "at most one flux member and at most one
   magnitude member" (proposal line 173). The reason is error pairing: with two
   `instr.background` members, `stat.error;instr.background` could not be
   assigned to either. With one background per aperture, each group lists only
   its own. A provider with two backgrounds for one value (a local and a
   global one) needs different UCDs for them, or one of them stays out of the
   group; we invent no qualifier for this.
7. TESS: `SAP_BKG` and `SAP_BKG_ERR` are ancillary members of the SAP measure
   group only. SAP_BKG is what was subtracted for SAP_FLUX; the file does not
   relate it to PDCSAP_FLUX, so we do not list it there.

8. An exposure-time column (`time.duration;obs.exposure`, proposal section
   3.4) is an ancillary member: its UCD is not `time.epoch`, `time.start` or
   `time.end`. This also tells a reader which exposure belongs to which time,
   which section 3.4 does not connect today. (Accepted for the proposal; our
   implementation leaves exposure time out of scope.)

A client that wants the background as a light curve builds it from the
ancillary member and the group's time.

**For the proposal.** Section 3.2: the ancillary row in the role table; line
180 becomes "A reader that does not use ancillary members ignores them"; the
first-word rule of item 1; "member (value or ancillary)" in the error pairing
of lines 171 and 289; the reason of line 181 extended (item 5); the constraint
of item 6 in the constraint list. Section 3.4: exposure time as an ancillary
member (item 8). UC4: the background is an ancillary member, not a value
(the sentence of line 96 still holds). Example 5.3 gains the two FIELDrefs of
`SAP_BKG` and `SAP_BKG_ERR` in the SAP measure group.

**Effect on our code.** `Measurement` drops `related` and the VALUE role and
gains the ancillary role; the writer drops the nested `related` group (step 2b,
commit `2c87001`). Not yet changed.

## 3. A refined calibration is added, never replaced (2026-12-22, rewritten 2026-12-22)

**In the proposal (`4e080fb`):** UC7 (UC6 at `8d67746`), requirement 5
"Stability", the `photCalIdentifier` PARAM (`meta.id`) in the table of 3.3,
and the paragraph "Refined calibrations"; ESA's files in `evidence/`. Still
open: the `LinearFlux` zero point of G, 3328.164 Jy or ESA's c_nu (see "Open"
below).

**Case: Gaia DR4, a real one.** Gaia DR4 publishes G, BP and RP fluxes in
`e-/s` and magnitudes. The archive magnitudes and the official photometric
system differ:

- ESA, Gaia DR4 passbands page, https://www.cosmos.esa.int/web/gaia/dr4-passbands
  (updated 18/12/2026, read 2026-12-22): "an intermediate passband set
  (designated v3.4) was derived using an early, provisional XP instrument
  model … to generate the integrated magnitudes published in the archive
  tables"; "the passband calibration pipeline was subsequently re-run using
  the definitive XP calibration to produce the updated, official v3.5
  passband system"; "To align the published archive magnitudes with the
  official v3.5 photometric system, users should apply the following small
  additive offsets: Gtrue = Garchive + 0.0036, GBP,true = GBP,archive +
  0.0060, GRP,true = GRP,archive"; "Integrated photoelectron fluxes (measured
  in e⁻ s⁻¹) … are unaffected by these zero-point shifts". The page gives no
  zero-point values for G, BP and RP.
- arXiv:2612.03531v1 ("Gaia Data Release 4: Classical pulsating stars, a
  gold mine for exploring the Milky Way in Space and Time"), section 2.1
  "Photometry": "These were 25.6237, 25.3313 and 24.7747 on
  the Vega scale for G, GBP and GRP respectively. These were the zeropoints
  used for all Gaia processing for DR4. Following the completion of the
  processing, more accurate zeropoints (and passbands) were derived and are
  the released values for DR4. These [the released values] are the values
  that should be used by users post-release. The differences range from 0 to 6 mmag."
- arXiv:2612.06191v1 ("Gaia Data Release 4: Content and Properties"),
  section 7.1 "Integrated photometry": "Alongside Gaia DR4 both passband
  versions are published. For any scientific work the latest passbands
  version should be used, which is referred to as ‘v3.5’" (or
  `passbands_at_release`); "the passbands referred to as ‘v3.4’
  (passands_used_in_processing)" [sic]; "The latter were in fact also the
  passbands used to calculate the G, GBP, and GRP magnitudes listed in the
  Gaia DR4 tables"; "To get magnitudes consistent with the v3.5 passbands
  users should make the following simple transformations (Busso et al.,
  2026a)", Eq. (2): G_true = G_archive + 0.0036, G_BP,true = G_BP,archive +
  0.0060, G_RP,true = G_RP,archive; "We stress that the integrated
  photo-electron fluxes in the G, GBP, and GRP bands are independent of the
  passband version." It gives no zero-point numbers: "The passbands and the
  corresponding zero points are provided along with Gaia DR4", with a
  footnote to the ESA passbands page.
- arXiv:2612.05482v2 ("Gaia Data Release 4: Physical properties of small
  Solar System bodies from G, BP, and RP photometry"), section 2 "SSO
  photometric data": "For Gaia DR4, G0 = 25.6273, Gbpz = 25.3373 mag and
  Grpz = 24.7747 mag", the zero points "computed by PhotPipe" (Evans et al.
  2026, "Gaia Data Release 4: Photometric calibrations and catalogue",
  submitted).
- The archive's own flux and magnitude pairs give mag + 2.5 log10(flux) =
  25.6237 (G), 25.3313 (BP), 24.7747 (RP) to better than 1e-5 mag
  (`gaiadr4.gaia_source`, `gaiadr4.sso_observation`, `EPOCH_PHOTOMETRY_CCD`;
  queries and raw values in
  `lc_discovery/docs/providers/gaia_dr4_esac/gaia_dr4_zero_points_doubts.md`).

- ESA's passband files, `gaia-dr4-passbands-20261218.zip` (73,128 bytes,
  https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/gaia-dr4-passbands-20261218.zip,
  downloaded and read 2026-12-22; both links on the ESA page lead to this one
  file, which holds both passband sets). Columns, from the readme: Filter,
  ZpVEG ("VEGAMAG system zero point"), e_ZpVEG, ZpAB ("AB system zero
  point"), e_ZpAB, c_lambda ("Flux conversion factor (W m^-2 nm^-1)"), c_nu
  ("Flux conversion factor (W m^-2 Hz^-1)").
  - `GaiaDR4_intermediate_G_GBP_GRP_Passbands_used_in_GaiaDR4processing/zeropt_v3.4.txt`,
    readme: "G, G_BP_ and G_RP_ zero points used to generate the magnitudes
    and astrophysical parameters included in Gaia DR4":

    ```
      G  25.6237  0.0042  25.7155  0.0042  1.4501820e-21  1.8784698e-33
     BP  25.3313  0.0086  25.3182  0.0086  3.0773667e-21  2.7083762e-33
     RP  24.7747  0.0025  25.1261  0.0025  1.5903424e-21  3.2325768e-33
    ```
  - `GaiaDR4_G_GBP_GRP_Passbands/zeropt_v3.5.txt`, readme: "G, G_BP_ and
    G_RP_ recommended zero points":

    ```
      G  25.6273  0.0015  25.7189  0.0015  1.4537355e-21  1.8725385e-33
     BP  25.3373  0.0021  25.3230  0.0021  3.0851351e-21  2.6965954e-33
     RP  24.7747  0.0015  25.1277  0.0015  1.5946627e-21  3.2278296e-33
    ```

So: the archive magnitudes are on v3.4, Vega zero points 25.6237 / 25.3313 /
24.7747 mag for a flux of 1 `e-/s`; the recommended v3.5 zero points are
25.6273 / 25.3373 / 24.7747 mag. Both sets are ESA's own published values
(`zeropt_v3.4.txt`, `zeropt_v3.5.txt`). The papers and the ESA page agree with
them: 25.6237 + 0.0036 = 25.6273, 25.3313 + 0.0060 = 25.3373, 24.7747 + 0 =
24.7747. The three papers were re-read on 2026-12-22 in their arXiv HTML
versions (named above); the quotes are from that reading. In RP the Vega zero
point is the same in both versions, but its uncertainty (0.0025, 0.0015) and
the AB zero point (25.1261, 25.1277) differ.

**Open: ESA's 3328.164 Jy for G.** It comes from the `PHOTCAL` group of ESA's
`EPOCH_PHOTOMETRY_CCD` file (`filterIdentifier` `GAIA/GAIA4.G`; see
`lc_discovery/docs/providers/gaia_dr4_esac.md`, lines 272–275). The readme
does not say what c_nu converts. If c_nu is the flux density per 1 `e-/s`
(our reading, not ESA's statement), a star of G = 0 has c_nu · 10^(0.4 ·
ZpVEG) = 3336.45 Jy (v3.4) or 3336.96 Jy (v3.5); neither is 3328.164 Jy. We
draw no conclusion; the passband set of 3328.164 Jy stays unknown and is not
decided by assumption.

A provider serving these light curves, for example built on the fly by a
DataLink service, has one flux column with two published calibrations, and a
magnitude column computed with one of them. The same will happen at every
later refinement.

**What changes.**

- The flux values do not change (ESA: fluxes "are unaffected"). The refined
  calibration is new metadata: one more `Pogson` group for the flux (v3.5,
  25.6273), and one more `LinearFlux` group, because its mR = 10^(0.4 · zero
  point) comes from the magnitude zero point (section 3.3: "when the
  magnitude zero point changes, only mR"). Which passband set ESA's 3328.164 Jy
  for G (used in section 3.3) belongs to is open (see above); it must be
  known before the second `LinearFlux` group is written.
- The magnitude column keeps the group it was computed with (v3.4, 25.6237).
- RP: the offset is 0, so the v3.5 group of `rp_flux` has the same zero
  point as the v3.4 one (only the uncertainty in `zeropt_v3.5.txt` differs). The provider adds it all the same, so that a
  script choosing "the v3.5 calibration" by identifier finds one in every
  band and does not have to know that a missing group means "unchanged".
- This is an argument for publishing instrumental fluxes: recalibration is a
  change of metadata, not a reprocessing. It holds while the refinement is a
  global constant; a refinement of per-epoch or per-CCD calibration changes the
  fluxes themselves.

**Decision.**

1. A provider adds the groups of the refined calibration and keeps the old
   ones. Replacing a group would change the results of existing scripts
   without telling them; the old group also records how the archive
   magnitudes were made.
2. Each `PHOTCAL` group carries the PhotDM 1.1 term `PhotCal.identifier` as a
   `PARAM name="photCalIdentifier"` (utype `photDM:PhotCal.identifier`,
   datatype `char`). The Note names its PARAMs after PhotDM attributes
   (`zeroPointFlux`, `magnitudeSystem`, `filterIdentifier`); a plain
   `identifier` would sit too close to `filterIdentifier`. Readers match by
   utype; the name is for people. PhotDM 1.1
   defines it as "A unique identifier of the Photometry calibration instance
   within the project and a filterprofile service. Suggested syntax would be:
   Facility/Subcategory/Band/Photometric System Type[/Suffix]" (vo-dml file
   `annotation_proposal/refs/PhotDM-1.1.vo-dml.xml`, lines 259–262, vodml-id
   `PhotCal.identifier`, datatype `ivoa:string`). The strings
   are the provider's choice; the proposal invents no syntax beyond PhotDM's
   suggestion.
3. Two groups of the same `zeroPointType` for one column MUST have different
   identifiers. A script chooses among them by comparing identifiers, never by
   reading prose. Every group has its own identifier: the `g_mag` group
   (magnitude to Jy, zeroPointFlux 3328.164 Jy) and the `g_flux` `Pogson`
   group (`e-/s` to magnitude, zeroPointFlux 1 `e-/s`, referenceMagnitude
   25.6237) are different calibration instances, and a shared identifier
   would break "unique". The client chooses; no group is marked as preferred.
   That a magnitude column was computed with a given flux group is a
   different statement, which the annotation need not carry: a provider may
   say it in the `DESCRIPTION`, and a client can check it on the data
   (m = mR − 2.5 log10(f / f0) of that group reproduces the magnitudes within
   rounding) and reports that it inferred it.
4. A `DESCRIPTION` in the group (VOTable 1.5, section 4.9: a `GROUP` "can
   include a DESCRIPTION") may explain the difference for people. It is not
   used by scripts.
5. A provider SHOULD keep a group's `ID` the same in later files and never
   reuse it for a different calibration. VOTable makes an `ID` unique only
   within one document (section 3.2) and says nothing about other files, so
   this can only be a SHOULD; the identifier carries the meaning across files
   and versions.
6. Readers that follow the Note: a FIELD's `ref` holds one `ID`. A provider
   that writes it keeps it pointing to the original group and connects the new
   groups by `FIELDref` only, so Note-only scripts see no change. This is not
   called a default, since that would mark one group as preferred. (Our own
   files write no FIELD `ref`, writer decision E; this concerns other
   providers.)

**For the proposal.**

- A new use case, UC7 "A calibration refined after release": the Gaia DR4
  case above, with its sources. The file must carry the archive calibration
  and the official one for the same flux, say which magnitude column was made
  with which, and not break scripts written before a refinement. The use case
  stays even if the proposal does not solve all of it.
- Section 3.3: "A client chooses the group by its `zeroPointType`" gains
  "…and, among groups of the same type, by their identifier". A short new
  paragraph "Refined calibrations" with items 1–6 and the argument for
  instrumental fluxes, using the real Gaia DR4 numbers of UC7, no hypothetical
  case: a hypothetical case with real-looking numbers would be read as fact
  once its label is dropped.
- Example 5.1 stays as it is.

**Effect on our code.** The writer writes `PhotCal.identifier` as the `PARAM`
`photCalIdentifier` in every `PHOTCAL` group (today it becomes only the group `ID`, writer decision
C), and refuses two calibrations of the same type for one column with the
same or no identifier. Not yet changed.

## 4. The provider may mark the calibration it recommends (2026-12-22)

**Decision (2026-12-22): an open issue, not a rule.** After a discussion with
the proposal session, the developer decided to keep this as an open issue in
the proposal's section 6, and the "Refined calibrations" text stays as it is.
The reasons:

- A reader that tests the Note's `ucd="phot"` exactly (Note text copy, line
  220: "Recommended UCD for the GROUP"; the proposal keeps it, line 142) would
  miss a group marked `phot;meta.main`. If that is the group the old scripts
  use, they lose it, which breaks requirement 5. Our own reader finds the
  group by name (rule 2.1 of `conventions.md`).
- On a GROUP, `meta.main` would be a new use. The Note uses it on columns.
- In Gaia DR4 even ESA gives two answers, so the example could not show the
  mark.
- "No preferred group" was agreed as item 29 of the proposal's decisions.

The text below is kept as the option that was considered. Our code is not
changed: the host lists a column's calibrations and chooses none.

**Problem.** A column may have several `PHOTCAL` groups of the same
`zeroPointType` (proposal 3.3, "Refined calibrations"; UC6). The proposal
says "a script chooses between them by identifier; no group is marked as
preferred" (`8d67746`, line 285), in the spirit of our entry 3, item 6
(`ref` is not a default, since that would mark one group as preferred).
Item 6 still holds, because `ref` is not the mark. Entry 4 changes the
proposal's sentence: a preference may be marked, explicitly.

Most users do not know that a band has several calibrations, and for most of
them the difference does not matter. A user who wants Gaia DR4 G magnitudes
from `g_flux` gets two `Pogson` groups (25.6237, `GAIA/GAIA4.G/Vega/v3.4`, and
25.6273, `GAIA/GAIA4.G/Vega/v3.5`). The identifiers and the `DESCRIPTION`s
tell the difference, but they do not say which one to use. A client then has
two options: it chooses one itself, which is a silent default, or it asks a
user who cannot answer. The provider knows best and should be able to say
which one it recommends.

**Proposal.** The provider MAY mark the group it recommends by adding
`meta.main` to the group's UCD: `ucd="phot;meta.main"`.

- Terms. The proposal's `PHOTCAL` groups carry `ucd="phot"` (lines 388, 398,
  409). UCD list 1.6 (`annotation_proposal/refs/EN-UCDlist-1.6-20241218.txt`)
  gives `phot` the code E, a photometric word (line 356), and `meta.main` the
  code S, "Main value of something", a word that is only secondary (line 306;
  the codes are explained at lines 125–131). So `phot;meta.main` is a valid
  UCD. VOTable 1.5 gives a GROUP a `ucd` attribute (section 4.9: "The GROUP
  element can have the name, ID, ucd, utype and ref attributes").
- Precedent. The proposal already uses `meta.main` in this sense for time
  members: "One of them MAY be marked as the main one with `meta.main`, as the
  Note's own example does (`time.epoch;meta.main`, Note section 4.1)" (line
  190; also line 329). No new term is needed.
- Rule. Among the `PHOTCAL` groups of one column with the same
  `zeroPointType`, at most one is marked `meta.main`. A main group is only
  meaningful within one type: a `Pogson` group gives magnitudes, a
  `LinearFlux` group gives Jy, and they answer different questions.
- Clients. When a group is marked, a client may use it without asking, and it
  SHOULD say which calibration it used. When none is marked and there are
  several, the client asks or lists them. A single group needs no mark.
- Stability. Marking a group adds a UCD word and changes no value. A script
  written for the old group still finds it (requirement 5, "Stability"). When
  a provider later moves the mark to a refined group, the old group stays
  unchanged except for its UCD.

**For the proposal.**

- Section 3.3, "Refined calibrations": replace "a script chooses between them
  by identifier; no group is marked as preferred" with the rule above.
- Section 3.3, the line "A client chooses the group by its `zeroPointType`…
  and, among groups of the same type, by their `photCalIdentifier`": add "or,
  when the provider marks one, the group whose UCD contains `meta.main`".
- UC6 and example 5.1 can show the mark. **Open:** which Gaia DR4 group would
  be the main one. ESA calls v3.5 the official zero points, but the archive
  magnitudes were computed with v3.4 (ESA, Gaia DR4 passbands page; arXiv:2612.06191v1,
  section 7.1). Only the provider can decide this. The proposal can show the
  mark without saying which group ESA would mark, or leave it out of the
  example.

**Effect on our code (not yet changed).**

- Reader: a `meta.main` in a `PHOTCAL` group's UCD is read into the PhotDM.
- Writer: it writes the mark, and refuses two main groups of one type for one
  column.
- `calibrations_of`: it gives the mark.
- Host: it uses the marked group and says which one; without a mark and with
  several groups, it lists them and leaves the photcal empty.
