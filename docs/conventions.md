# Conventions: which columns belong together

A light curve can have several fluxes, magnitudes, errors and times. This document
says how this package decides which of them belong together, and where each rule
comes from.

The rules live in this package only. An application asks `volightcurve`; it does not
pair columns itself. Both the IVOA standards and our own agreements can change, and
then there is one place to change.

Each rule has one of these marks:

| Mark | Meaning |
|---|---|
| **IVOA** | Written in an IVOA document, which is cited |
| **Ours** | Our agreement, where the IVOA documents say nothing or disagree. Other software does not have to follow it |
| **Guess** | Based on column names. Not a VO way. Kept apart from the other two (section 4) |
| **Proposal** | From our annotation proposal (`lightcurve-annotation/proposal/light-curve-annotation.md`), with its section. Not an IVOA standard (section 5) |

Rules marked *planned* are decided but not in the code yet. The ticket is "One place
for the pairing of columns" in [TODO.md](../TODO.md).

## 1. What kind a column is

The kind comes from the UCD, never from the name.

| Kind | UCD | Function |
|---|---|---|
| time | contains `time.epoch` | `get_time_colnames` |
| flux, magnitude | contains `phot.flux`, `phot.mag`; not an error, not a statistic | `get_flux_colnames`, `get_mag_colnames` |
| flux error, magnitude error | the same with `stat.error` | `get_flux_error_colnames`, `get_mag_error_colnames` |
| signal-to-noise ratio | first word is `stat.snr` | `columns.is_snr_column`; used by `derive_mag_error` |

The UCD words are **IVOA**. That we search for them anywhere in the UCD is **ours**.
Code: `src/volightcurve/columns.py`.

A file without UCDs gets them from the column names when it is read in the tolerant
way. That is a **guess** (section 4). The rules below then work on the result.

## 2. Which columns a photometric calibration covers

A VOTable describes a photometric calibration in a GROUP named `photcal` (a *photcal
group*). The documents disagree on how a column is linked to it:

| Document | Link | GROUP name |
|---|---|---|
| VOTable Format Definition 1.5, IVOA Recommendation 2025-01-16, section 4.9 (https://www.ivoa.net/documents/VOTable/20250116/REC-VOTable-1.5.html): "The FIELDs are always defined outside any group, and the GROUP designates its member fields via FIELDref elements." | `FIELDref` inside the GROUP | not specified |
| IVOA Photometry Data Model 1.1, IVOA Recommendation 2022-11-01, appendix D.2, listing 2 (https://www.ivoa.net/documents/PHOTDM/20221101/REC-PhotDM-1.1-20221101.pdf); an example, the appendix says "Various ways have been proposed and used" | `FIELDref` inside the GROUP (magnitude and its error) | not specified |
| Time Series: Annotation of light curves in VOTable 0.1, IVOA Note (landing page dated 2023-11-22, PDF title page 2020-05-05), section 3.1 (https://www.ivoa.net/documents/Notes/LightCurveTimeSeries/20231122/TimeSeries.pdf): "FIELDs (and possibly PARAMs) MUST reference the group using the VOTable ref attribute." | `FIELD/@ref` to the GROUP `ID` | "MUST be set to PHOTCAL" |

None of them says what a reader does when the two links disagree, or when a
column is listed by two GROUPs. Our proposal does (sections 3.2 and 3.3): both
links are valid and add up, and a column may have several calibrations. This
package follows it since step 3 of the ticket "Proposed annotation".

| # | Rule | Mark |
|---|---|---|
| 2.1 | A GROUP is a photcal group when its `name` is `photcal` in any case (`PHOTCAL` as the Note and Gaia DR4 write it; `photcal` as this package writes it, against the Note). The utype is not used | **IVOA** (the Note) for the name, **ours** for "any case" |
| 2.2 | Every `FIELDref` of the GROUP links its column. A `FIELDref` names a FIELD `ID`; the link is stored under that FIELD's column in the table, with the exact spelling. Astropy names the column by the FIELD `ID` (made from the `name` when there is no `ID`) | **IVOA** (VOTable 1.5) for the link |
| 2.3 | A `FIELD/@ref` to a photcal group links its column too (Gaia DR3 ARI) | **IVOA** (the Note) |
| 2.4 | The links add up: a column listed by two or more photcal groups, or listed by one and referencing another, has all of them as its calibrations, in file order (GROUPs first, then the `ref`). This is no problem | **Proposal**, 3.2 and 3.3 |
| 2.5 | `photCalIdentifier` (utype `photDM:PhotCal.identifier`) is read into `PhotCal.identifier` | **Proposal**, 3.3 |
| 2.6 | Writing: an error, systematic error or signal-to-noise ratio is never written in a photcal group; it is a member of the `measure` group of its value (rule 5.7). When the caller gives it the calibrations of its value (as a Note-style file read back has them), they are not written; any other calibration of such a column makes the writer fail. Gaia DR4 lists `g_flux_over_error` in the group of `g_flux`; our reader accepts that (rule 2.3) | **Proposal**, 3.3 ("Writers SHOULD NOT list errors… in a PHOTCAL group"); "not written" **Ours** (ticket, step 2d) |

Until step 3 a column listed by two groups got no calibration, and a disagreeing
`ref` was ignored; both were reported. That is gone, with
`VOLightCurve.photdm_link_conflicts`.

Every column a GROUP lists is linked, also time, signal-to-noise and count columns.
`calibration_problems()` reports the links of time and count columns ("not a flux or
magnitude column"), and a signal-to-noise ratio only when it has a unit.

Code: `votable_reader._extract_photdm_links`. Tests: `tests/test_photcal_group_links.py`.
In the light curve, two columns are in the same photcal group when they have the
same `PhotDM` object in `VOLightCurve.calibrations`. Two equal objects are two groups.

## 3. Which error and which time belong to a value

A *value* here is a flux or a magnitude column.

These rules are used when a file has no `measure` groups (old style). A file with
`measure` groups is read by section 5.

**What the IVOA says.** VOTable 1.5, section 4.9: "The GROUP element is used to group
together a set of FIELDs and PARAMs which are logically connected, like a value and
its error." So a group may connect a value with its error. The standard does not say
how to find the pairs in a group with more than two columns, and no document that we
cite says that the photcal group is the one to use for this. Their examples agree
with our rules: in PhotDM 1.1, listing 2, the group lists one magnitude and its
error; in the Note, section 4.2, a flux, its error and a magnitude refer to one group.

These rules are used once, when the reader upgrades a light curve without `measure`
groups to measurements (rule 5.8b). Afterwards the measurements alone link a value to its
error, ratio and time.

| # | Rule | Mark |
|---|---|---|
| 3.1 | An error belongs to the value of the same kind (flux or magnitude) in the same photcal group | **Ours**, built on VOTable 1.5, section 4.9 |
| 3.2 | So a photcal group holds at most one flux with its error and one magnitude with its error. Two fluxes need two groups, also when their zero points are equal. `VOLightCurve.calibration_problems()` reports a group that breaks this | **Ours** |
| 3.3 | When a group has two values or two errors of the same kind, the pair is unknown. The answer is "no error column", with the reason. The light curve still opens | **Ours** |
| 3.4 | When the error column is in no photcal group: if the table has exactly one value and one error of that kind, they are a pair. An error in another group than the value is never its error, also when they are the only two | **Ours** |
| 3.5 | The time of a value is the one time column in its photcal group (Gaia DR4 does this: `bp_obs_time` is in the group of `bp_mag`). If the group has none, it is the only time column of the table. Otherwise the time is unknown | **Ours** |
| 3.6 | A magnitude without an error gets one from its measurement: from the error of its flux, else from the flux's signal-to-noise ratio (`derive_mag_error`) | **Proposal**, 3.5, "Derive a missing magnitude error" and rule 4 |
| 3.7 | The signal-to-noise ratio of a value is the one in its photcal group whose second UCD word is the value's kind (`stat.snr;phot.flux` for a flux); with several, none | **Ours**, built on the proposal, 3.2 (an error belongs to the member whose UCD begins with its second word) |

A light curve read with `measure` groups keeps them (rule 5.17); the rules of this
section are not tried for it.

Code: `src/volightcurve/column_links.py`: the pairing is `measurements_from_links`,
called by the reader (`interpretation.upgrade_votable`); `VOLightCurve.error_link` and
`time_link` read the measurements; rule 3.6 is `VOLightCurve.derive_mag_error`. The
reader says in the table description what it paired and why it left a column out.
Tests: `tests/test_column_links.py`.

An error of another value is never borrowed, and several candidates are never
resolved by their order or by their names.

If you write a VOTable that this package should read: give each value its own photcal
group, put its error (and its time, if there are several) in the same group, and give
each group a DESCRIPTION that says which value it calibrates.

## 4. Guesses from column names

Many files have no UCDs and no groups. Then the names are all there is. This is not a
VO way, so it is separate code, and its results are never mixed with the rules above.

| Situation | What happens |
|---|---|
| VOTable whose groups do not give the pairs (rule 3.3) | First the problem is reported. Then pairs may be **suggested** from the names, with the reason. The user accepts or refuses. Code: `suggestions.suggested_error_pairs` |
| Other formats (`.dat`, CSV, ECSV) | These cannot declare pairs, so reading them is always guessing. The guess is **applied** when the file is read, and written down in the table description. Code: `interpretation.py`; names: [io_contract.md](io_contract.md), sections 4b and 5 |

Example of the first: the genuine Gaia DR4 `EPOCH_PHOTOMETRY_CCD` file has `af_flux`,
`af_flux_error`, `sm_flux`, `sm_flux_error`, `af_mag`, `sm_mag` and two times in one
photcal group. `suggested_error_pairs` gives `af_flux` with `af_flux_error` and `sm_flux`
with `sm_flux_error`. It looks only at columns whose error is ambiguous, and an error fits
when its name is the name of the column plus a word for an error. When more than one pair
is possible, nothing is suggested. Times are not suggested yet.

Example of the second: a `.dat` file with the columns `jd phot flux_error`. `phot` is
read as a magnitude, so `flux_error`, the only error in the file, is its error: it gets
the UCD `stat.error;phot.mag` and the unit mag, and rule 3.4 pairs them. In the same way an
error with a bare name (`jd mag err`; also `error`, `sigma`, `uncert`, `phot_err`) gets the
kind of the photometry column. A flux error gets no unit, because the unit of a flux is
never guessed. Not done when the file has another photometry or error column, or declares
a UCD or a contradicting unit for the error.

## 5. Measurements (proposed annotation)

Branch `proposed-annotation`; ticket "Proposed annotation in our issued light
curves" in [TODO.md](../TODO.md). Proposal at commit `8d67746`. Corrections and
clarifications of the proposal: [proposal_corrections.md](proposal_corrections.md).

A *measurement* is one value, given as a flux, a magnitude or both, with the columns
that belong to it. In a file it is a `GROUP name="measure"`; each member is listed by a
`FIELDref` whose UCD gives the member's role (the *role UCD*). The role UCD may differ
from the UCD of the column itself.

| # | Rule | Mark |
|---|---|---|
| 5.1 | The role is given by the first word of the role UCD: `phot.flux…` flux and `phot.mag…` magnitude (the value); `stat.error` error; `stat.error.sys` systematic error; `stat.snr` signal-to-noise ratio; `time.epoch`, `time.start`, `time.end` time; `meta.code.qual` quality flag; any other UCD is an ancillary quantity (`instr.background`, `obs.airMass`, `time.duration;obs.exposure`, …), which describes the conditions and is not a value | **Proposal**, 3.2 (`8d67746`) |
| 5.2 | A measurement has one value, which may be given both as a flux and as a magnitude, and at least one time member | **Proposal**, 3.2 |
| 5.3 | An error, systematic error or ratio belongs to the member whose role UCD begins with its second word (`stat.error;phot.flux` to the `phot.flux…` member, `stat.error;instr.background` to the `instr.background` member); each member has at most one of each. When two members match (two ancillaries of one kind), the pairing is ambiguous and reported, not resolved | **Proposal**, 3.2; ambiguity: proposal open issue 7, reporting **Ours** |
| 5.4 | Several times and several flags may be members; at most one time is marked `meta.main`. Times may reference different `TIMESYS` (a topocentric start of exposure next to a heliocentric middle): the writer's `time_systems` gives a column its own, and `write_votable` keeps what was read | **Proposal**, 3.2 |
| 5.5 | UCDs are compared exactly, as in sections 1-3 | **Ours** |
| 5.6 | Every member has a role UCD; an ancillary member needs no `PHOTCAL` group, and a calibration given for it makes the writer fail (a `PHOTCAL` group calibrates values) | **Proposal**, 3.2 and 3.3 |
| 5.7 | With measurements, only values are members of a `PHOTCAL` group; errors, ratios, times, flags and ancillaries only of the `measure` group. A column may be listed by several `PHOTCAL` groups; each then needs its own `PhotCal.identifier`, written as `PARAM name="photCalIdentifier"` (`meta.id`, `photDM:PhotCal.identifier`). The GROUP ID is ours (`photcal_` and the identifier with other characters as `_`, else the first column). The writer writes what the light curve holds: one `PHOTCAL` group per calibration, listing every column it calibrates, and one `measure` group per measurement. A column without a calibration and in no measurement is written as it is, in no group. The writer refuses only a measurement that breaks the rules of the proposal, 3.2, a column with several calibrations without their own identifiers (decision C), and a measurement value without a calibration with a filter identifier or a filter name (decision D). The writer has no other layout: the flat calibration arguments are gone (step 2d) | **Proposal**, 3.3; identifier required for any two calibrations (the proposal: two of the same type) and the GROUP ID **Ours** (ticket, decision C) |
| 5.8 | The plugin declares its measurements; the writer never builds a `measure` group by itself. A light curve read from a file without `measure` groups (`.dat`, CSV, ECSV) gets measurements from the reader's pairing (`column_links.measurements_from_links`): one per flux or magnitude column, with its error and time when the link is `same_group` or `only_one`; a flux and a magnitude are never joined there; no time, no measurement. Each says in its `description` that the reader built it, and the table description says which were built and which not | **Ours** (ticket, decisions A and H) |
| 5.8a | Such a reading gives all its flux and magnitude columns one shared calibration (the keywords belong to the file). The check for a photcal group with two values of one kind (section 3, `crowded_groups`) is made by the reader, before the pairing, for a VOTable without `measure` groups, and for a non-VOTable file that gets no measurement; `calibration_problems()` reports it (`pairing_problems`) | **Ours** (ticket, decision H) |
| 5.8b | A VOTable's `measure` GROUPs (name `measure` in any case) are read into `VOLightCurve.measurements` (`measurements_from = "measure_groups"`); the role UCD is the FIELDref's `ucd`, else the FIELD's UCD, said in the table description. A member that names no FIELD is left out; a measurement that breaks the rules is kept. Both are reported by `calibration_problems()`. A VOTable without `measure` groups is upgraded to measurements by the pairing of section 3 (`"photcal_groups"`), said in the table description; a value with several calibrations then gets none. A photcal group with exactly one flux and one magnitude, each with no other calibration, gives one measurement of both: values computable from each other by their calibration are one measurement. Read strictly, only declared links are taken: the photcal group, and the table's one time column when it references a `TIMESYS` (its declared time axis); never the only error of the table. After the pairing, and for every VOTable, errors, signal-to-noise ratios, times and flags (by FIELD UCD) lose their calibrations, said in the table description: a `PHOTCAL` group calibrates values. A time or flag that was in a `PHOTCAL` group is reported by `calibration_problems()`, which judges each error and ratio of a measurement with the calibrations of its value | **Proposal**, 3.2, 3.3 and 3.5; **Ours** (ticket, decision A; the joining and strict reading decided 2026-12-25) |
| 5.8c | A column made by `add_flux_column_from_mag` or `add_mag_column_from_flux` gets the calibration of its source and joins the source's measurement (the same value as a flux and a magnitude). When that measurement already has a member of the same role, the column gets its own measurement with the source's time members. No error is added | **Proposal**, 3.2; the second case **Ours** (ticket, step 2d) |
| 5.9 | A missing `referenceMagnitude` is 0 (Pogson, Asinh) and a missing `zeroPointType` is `Pogson`: the PhotDM 1.1 defaults (Appendix C). `ZeroPoint.reference_is_default` tells it. A missing zero-point flux stays missing | **Proposal**, 3.3; **IVOA**, PhotDM 1.1 |
| 5.10 | `PHOTCAL` PARAMs written: `zeroPointFlux` with UCD `phot.flux.density;arith.zp` for a flux density, else `phot.flux;arith.zp`; `zeroPointType` as a word; `referenceMagnitude` (`phot.mag`, `mag`; for `LinearFlux` the UCD and unit of the column, default 1); `softeningParameter` (`phot.calib`, `unit=""`, required for `Asinh`). The type and the reference are written also when they hold the default, and only when there is a zero-point flux | **Proposal**, 3.3; `;arith.zp` and "always written" **Ours** |
| 5.11 | `zeroPointType` is read as a word or as the PhotDM integer (0, 1, 2); an unknown type converts nothing and is reported by `conversion_problems` | **Proposal**, 3.3; **IVOA**, PhotDM 1.1, section 3.4.4 |
| 5.12 | The group is named `PHOTCAL`; it lists its columns by `FIELDref`; no `FIELD/@ref` points to it | **Proposal**, 3.1; decision E of the ticket |
| 5.13 | `Asinh`: magnitude from flux by PhotDM 1.1 Eq. 29, flux from magnitude by Eq. 28 (its exact inverse; negative fluxes allowed); errors to first order, σ_m = (2.5 / ln 10) · σ_f / sqrt(f² + (2 b f0)²) and its inverse. Without the softening parameter b nothing is converted and `conversion_problems` says so; an error from the signal-to-noise ratio alone is refused | **IVOA**, PhotDM 1.1, 3.6; the error formula **Proposal**, 3.3 |
| 5.14 | `LinearFlux`: f = f0 · m / mR (Eq. 30) and m = mR · f / f0 (Eq. 31). The calibrated column is PhotDM's measurement m, also when it is a flux (Gaia `g_flux` in e-/s); its unit is checked against the unit of mR (`referenceMagnitude`), a flux against the unit of f0. The relative error is kept. A missing mR is 1 in the unit of the column (PhotDM default), so a flux alone cannot be converted back; an mR without a unit is reported | **IVOA**, PhotDM 1.1, 3.7; the error **Proposal**, 3.3 |
| 5.15 | Clients ask, nothing is chosen for them: `calibrations_of(column)` lists every calibration (type, `photCalIdentifier`, GROUP ID, description); `flags_of(column)` lists the flag members of its measurements; `ways_to_jy(column)` lists every way to a flux in Jy: the column as it is (a flux density), each `LinearFlux` calibration in Jy and each `Pogson`/`Asinh` calibration in Jy of a magnitude. No chain of two calibrations (a flux to a magnitude by one group, then to Jy by the group of a magnitude column) is a way: it is right only when both groups are on one magnitude scale, which the file does not declare (decision of 2026-12-22). A way is listed only when `conversion_problems` finds nothing. `to_jy(column, way=None)` returns the values and their errors (`None` without an error member) and the way; without `way` it uses the only way, and fails listing them when there are several or naming the cause when there is none | **Proposal**, 3.3 ("A client chooses the group…"); the listing and the error rule **Ours** (ticket, decisions of 2026-12-22) |
| 5.16 | A column with several calibrations: `suggestions_for_missing` suggests no calibration for it (it has calibrations; the choice is the client's). `.dat`, CSV and ECSV are not meant to keep the complete metadata (a VOTable keeps it); they must only be readable by this package. They hold one set of calibration keywords, written only when the light curve has exactly one calibration; with several (two bands, or several calibrations of one column) none is written rather than one that is false for the other columns. The time origin, period and epoch stay. A `.dat` holds one time, one magnitude or flux and at most one error; a light curve it could not be read back from is refused (the reader's 3- and 4-column fallback would rename the columns). Better to refuse a format than to give a wrong result | **Ours** (decided 2026-12-22) |
| 5.17 | One check only for links: a light curve read with `measure` groups gets the error and time of a value from its measure group (the error whose UCD names the value; the one time, or the one marked `meta.main`), and nothing else is tried; any other light curve gets the photcal pairing of section 3 as a fallback. `error_link`, `time_link`; the link kind is `same_group` for both, the reason names the group | Proposal 3.2; **ours**: one check, no mixing |
| 5.18 | Experiment: a plugin may mark one calibration of a column as its recommended one, `PhotCal.main`, written as `ucd="phot;meta.main"` on the PHOTCAL group and read back; `calibrations_of` reports it as `main`. At most one per column (the writer refuses two). A reader that compares the group UCD with `phot` exactly does not see such a group: one of the reasons the proposal keeps it open. volightcurve itself chooses nothing by it | **Ours**, an experiment: the proposal marks no group as preferred (3.3) and lists this as an open issue (correction 4) |

Code: `src/volightcurve/measurement.py` (`Measurement`, `role_of_ucd`);
`src/volightcurve/ways_to_jy.py` (rule 5.15);
`VOLightCurve.measurements`. Tests: `tests/test_measure_group.py`.

