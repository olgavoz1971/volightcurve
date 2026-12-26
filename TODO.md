# TODO

Open tickets for volightcurve. Newest first.

## Versions: install the old or the new annotation cleanly (opened 2026-12-25)

**Goal.** Before `proposed-annotation` is merged into main, a user (and the
host) can install either the old set (Note-style annotation) or the new set
(proposed annotation) of volightcurve, lc_discovery and skvo_veb_2 with one
command, and a wrong mix fails at install time, not at import time.

**Problem.** Facts on 2026-12-25:

- The version numbers no longer name the code. volightcurve main is 37 commits
  past tag `v0.1.0` (`85d048f`, 2026-10-10) and still says `version = "0.1.0"`;
  `proposed-annotation` says `0.1.0` too. lc_discovery says `0.0.3` on both
  branches (tag `v0.0.3`, `a7d0f1d`, 2026-10-22).
- lc_discovery `pyproject.toml` asks for
  `volightcurve @ git+https://github.com/olgavoz1971/volightcurve.git` without a
  ref, so it always gets volightcurve main. Installed from `proposed-annotation`
  it gets the wrong volightcurve and fails with
  `cannot import name 'Measurement' from 'volightcurve'` (seen 2026-12-22).
- The host `requirements.txt` names neither volightcurve nor lc_discovery;
  `requirements-local.txt` installs editable working folders. Which code the app
  runs depends on folders, not on versions. mikulasek_eb's extra `tess` asks for
  `volightcurve` with no version.
- The tags `before-proposed-annotation` (volightcurve `8f799cb`, lc_discovery
  `c010af7`, skvo_veb_2 `9836229`) mark the old state but exist only locally;
  GitHub has only `v0.0.1`, `v0.1.0` (volightcurve), `v0.0.1`-`v0.0.3`
  (lc_discovery), `v0.1.0` (skvo_veb_2).

**Proposed.**

1. Old set: tag the last Note-style state of main and push the tags, e.g.
   volightcurve `v0.1.1`, lc_discovery `v0.0.4`, skvo_veb_2 `v0.1.1` (the
   commits of `before-proposed-annotation`); set the version in `pyproject.toml`
   to match.
2. New set: raise the versions on `proposed-annotation`, e.g. volightcurve
   `0.2.0`, lc_discovery `0.1.0`, skvo_veb_2 `0.2.0`; tag them when ready.
3. Dependencies with versions: lc_discovery asks for
   `volightcurve @ git+…@v0.2.0` (new) or `@v0.1.1` (old), and checks
   `volightcurve>=0.2` at import with a clear message; mikulasek_eb `tess` the
   same.
4. Host: two requirement files, e.g. `requirements-old.txt` and
   `requirements-new.txt`, each pinning the three packages by tag
   (`pip install -r requirements-new.txt`). `requirements-local.txt` stays for
   editable development folders only.
5. After that the merge into main changes no user's installation; the
   `-proposed` worktrees and the second venv can go.

**Decided (2026-12-26).** Main is the Proposal line; the Note line can still be
installed, by version.

- The Note line is frozen: tags only, no branch, no fixes. Each repository gets
  one commit on top of `before-proposed-annotation` (still the tip of main,
  master for lc_discovery, on 2026-12-26) that sets the version and pins the
  dependencies of the Note line, tagged and pushed.
- Versions: Note line volightcurve `v0.1.1`, lc_discovery `v0.0.4`, skvo_veb_2
  `v0.1.1`; Proposal line volightcurve `0.2.0`, lc_discovery `0.1.0`, skvo_veb_2
  `0.2.0`. The Aladin component is part of the sets: the Proposal line needs
  `v0.0.10` or later (Sky map, two maps per page).
- lc_discovery checks the volightcurve version at import (Proposal line:
  0.2.x) and stops with a clear message otherwise; the pin alone does not
  protect editable development folders.
- The two lines can be installed side by side only in two venvs (same package
  names). Reading is not the reason for the Note line: the Proposal line reads
  Note-style VOTables (ingestion upgrades them); only writing differs.

## Derive a magnitude error from the measure group (opened 2026-12-22)

**Done 2026-12-25** (`a75f084`). Implemented as proposed below, with one change
in the order: in the measure-group path the flux error comes first, and the
signal-to-noise ratio is used only when the flux has no error. This follows
proposal 3.5 ("or 1.0857 / SNR when only the ratio is given", line 352; and
rule 4 of "Couple the columns", lines 331-332), not the calibration-group path,
which keeps the ratio first. Test:
`test_magnitude_error_from_the_flux_of_its_measure_group` in
`tests/test_derive_mag_error.py`.

**Problem.** `VOLightCurve.derive_mag_error` (`src/volightcurve/lightcurve.py:911`)
looks for the flux and the flux error only in the calibration (PHOTCAL) group
of the magnitude (`columns_in_group`, lines 957-959). It does not use the
`measure` group (proposal section 3.2). When the archive puts the magnitude and
the flux in two calibration groups, no error is derived, although the file
says that they are one value and gives the error of the flux.

**Found with** the Gaia DR2 (GAVO) plugin of lc_discovery, recorded file
`lc_discovery/tests/data/gaia_dr2_gavo_G_raw.xml` (GAVO product
`http://dc.g-vo.org/getproduct/gaia/q2/1866721434011386240/G`):

- FIELDs `phot` (`phot.mag;em.opt`, mag), `flux` (`phot.flux;em.opt`, `s**-1`),
  `flux_error` (`stat.error;phot.flux;em.opt`, `s**-1`); no magnitude error;
- two calibration groups: `phot_def` with `FIELDref ref="phot"`, and
  `phot_def-02` with `FIELDref ref="flux"`;
- the measure group the plugin adds: values `phot` and `flux`, error
  `flux_error` (owner `flux`), time `obs_time`.

`columns_in_group("phot")` is `["phot"]`, so the host shows: "The calibration
group of 'phot' has no signal-to-noise column and no flux error with its flux,
so no magnitude error can be derived."

**Rule we use.** Proposal 3.2 (`light-curve-annotation.md`, line 177): "A
`measure` group MUST hold one measurement: one value, which MAY be given both
as a flux and as a magnitude." A flux in the same measure group is the same
value as the magnitude, so its error gives the magnitude error.

**Proposed change.**

- If the light curve was read with measure groups
  (`measurements_from == "measure_groups"`), take the measure group whose value
  is the magnitude. If it has exactly one flux value, and that flux has exactly
  one error (`owner_of`), use σ_mag = 2.5/ln(10) · σ_flux / flux
  (`flux_err_to_mag_err` of the magnitude's zero point, as now).
- A `stat.snr` member of the same measure group is used as the calibration-group
  one is now.
- Several fluxes, several flux errors or several signal-to-noise columns: stop
  with an error that says that the source is ambiguous.
- Without measure groups: the calibration-group path stays as it is.
- The description of the derived column names the measure group as the source.

**Test.** One test, using the Gaia DR2 case: the derived `phot_error` equals
2.5/ln(10) · `flux_error` / `flux`.

## Proposed annotation in our issued light curves (opened 2026-12-21)

**Goal.** Issue our light curves with the annotation of the proposal
`lightcurve-annotation/proposal/light-curve-annotation.md` (commit `8d67746`,
sections 3.2, 3.3 and 3.5; first written against `7e0cf65`), and read it back. The proposal is not an IVOA
standard: every rule taken from it goes into `docs/conventions.md` marked as
"our proposal", with the proposal section.

**Out of scope.** The time stamp position (`TIMEPIXR`, exposure time; proposal
section 3.4).

**Way of working.** Part 1 first, step by step, each step discussed before it
is implemented. Part 2 is discussed after part 1.

### Part 1. Rules and architecture

What changes in the file:

| # | Rule | Proposal | Today |
|---|---|---|---|
| 1 | `GROUP name="measure"`: one measurement; `FIELDref`s with a role UCD (value, errors, SNR, time, quality flag, ancillary quantity); at least one time member; an error pairs with any member | 3.2 | no such group; pairing by the photcal group (our convention, `conventions.md` section 3) |
| 2 | A value column may be in several `PHOTCAL` groups, each listing it by `FIELDref` | 3.3, "Two calibrations for one flux" | one column, one group (`_photcal_group_specs`); the reader reports `several_groups` as a conflict |
| 3 | `zeroPointFlux` UCD describes the flux: `phot.flux.density` (Jy), `phot.flux` (unit of the column) | 3.3 | `phot.flux;arith.zp` |
| 4 | `zeroPointType` as a word (`Pogson`, `Asinh`, `LinearFlux`); reader also accepts 0, 1, 2 | 3.3 | not written (ticket "Read and write the zero-point type", postponed; known issue 6) |
| 5 | `referenceMagnitude` (name), `phot.mag`, `unit="mag"`; for `LinearFlux` the UCD and unit of the column | 3.3 | name `zeroPointReferenceMagnitude` |
| 6 | `softeningParameter`, `phot.calib`, `unit=""`, required for `Asinh` | 3.3 | not written |
| 7 | Absent `zeroPointType` / `referenceMagnitude`: the PhotDM default is implied | 3.3 | ticket "How to avoid the silent fallback to Pogson" (postponed) |
| 8 | Group name as in the Note | 3.1 | we write `photcal`; readers compare names without case |

Decided (2026-12-21):

- Only values are members of a `PHOTCAL` group; errors, SNR, times and flags
  only of the `measure` group (`docs/proposal_corrections.md`, entry 1; in the
  proposal since `4e080fb` as "Writers SHOULD NOT list errors ...").
- Links: a `PHOTCAL` group lists its values by `FIELDref`; no `FIELD/@ref`
  to a `PHOTCAL` group is written (changed on 2026-12-21, step 2). The reader
  understands both ways, and adds them up.
- Every issued file has the new style. Each plugin declares its
  measurements: the plugin knows its archive and makes these decisions.
  volightcurve builds no `measure` group by itself (no default decisions) and
  fails when a plugin declares none. The old style is only read, never
  written. (Light curves that are read get their measurements from the
  reading: see "Writer, decided", A and H.)
- `utype="adhoc:location"` on `FIELDref`s: kept. Question for GAVO: what it
  means and whether it should stay.
- The reader tries the new style first (`measure` groups). Without them it
  reads as today: pairing by the photcal group (`column_links`), errors listed
  in `PHOTCAL` groups included.

Model, decided (2026-12-21):

- `Measurement`: its members with their role UCDs, given by the plugin, e.g.
  `{"g_flux": "phot.flux", "g_flux_error": "stat.error;phot.flux",
  "g_obs_time": "time.epoch", "rejected_by_photometry": "meta.code.qual"}`.
  Flags are members. The role UCD goes on the `FIELDref`; the `FIELD` keeps
  its own UCD. The writer checks the role UCDs against the role table
  (proposal 3.2) and fails. The reader takes the role from the `FIELDref`
  UCD; without one, from the `FIELD` UCD, and reports it (proposal 3.5).
  `VOLightCurve.measurements` holds them.
- `VOLightCurve.photdms` (column -> one `PhotDM`) is replaced by
  `calibrations` (column -> list of `PhotDM`), renamed on purpose so that old
  code breaks visibly.
- For clients: `calibrations_of(column)` lists all calibrations (type, group
  ID, description, values); `flags_of(column)` lists the flag columns, and the
  client decides what a flag means; `ways_to_jy(column)` lists the ways to a
  flux in Jy (column already in Jy; `LinearFlux`; `Pogson` to the magnitude of
  the same measurement, then its Jy calibration).
- `to_jy(column, way=None)`: without `way`, it uses the only way and reports
  which; with several ways it fails and lists them.
- Decided 2026-12-22: every method of this kind (`to_jy` and the like) returns
  the calibrated value and its error, when the measurement has one.
  `ways_to_jy` returns all ways honestly, also the route through the magnitude
  when a `LinearFlux` group exists; then `to_jy` without `way` fails and lists
  them.

Writer (step 2), decided (2026-12-21):

- A. A VOTable without `measure` groups: the reader turns today's pairing
  (`column_links`) into measurements and reports that it did so. So a file
  that is read can be written again.
- B. A missing `referenceMagnitude` is 0 and a missing `zeroPointType` is
  `Pogson`: the PhotDM 1.1 defaults (Appendix C), as the proposal says
  (3.3). Not an invention. `PhotCal` changes too: a missing `zp_mag` no longer
  stops a conversion. Settles the tickets "How to avoid the silent fallback to
  Pogson" and "Read and write the zero-point type". The writer writes both
  PARAMs always, also when they hold the default.
- C. `PhotCal.identifier`, given by the plugin, is written as
  `PARAM name="photCalIdentifier"` (`meta.id`, `photDM:PhotCal.identifier`,
  `datatype="char"`; proposal 3.3). Required when a column has more than one
  calibration (stricter than the proposal, which requires it only for two
  groups of the same `zeroPointType`), and different for each calibration of
  a column. The group `ID` is ours, generated and stable; it is not the
  identifier, since PhotDM's suggested syntax
  (`Facility/Subcategory/Band/...`) is not a valid XML ID. (Changed
  2026-12-22; before, the identifier was the group `ID`.)
- D. No photometry without a passband: the writer fails when a value has no
  `PHOTCAL` group with a filter identifier or a filter name. A filter name is
  enough. So a `.dat` file without a filter keyword is read but cannot be
  written as a VOTable.
- E. `PHOTCAL`: `name="PHOTCAL"` (Note); members are values only, by
  `FIELDref` with `utype="adhoc:location"`; no `FIELD/@ref` to the group.
- F. PARAMs:
  - `zeroPointFlux`: UCD `phot.flux.density;arith.zp` when its unit is a flux
    density, else `phot.flux;arith.zp` (e-/s, maggies);
  - `zeroPointType`: a word, always written;
  - the PARAM `zeroPointReferenceMagnitude` is renamed `referenceMagnitude`
    (proposal 3.3 table); the utype stays; for `LinearFlux` the UCD and unit
    of the column;
  - `softeningParameter`: `unit=""`; the writer fails without it for `Asinh`.
- G. `measure` group: `name="measure"`, ID `measure_<first value>`, the
  description when given; one `FIELDref` per member with the role UCD, no
  utype. The writer fails when a member is not a column of the table or
  `Measurement.problems()` is not empty.
- H. The deprecated flat arguments of the writer (`zero_point_flux=`, ...) are
  removed. They come from the non-VOTable reading (`io.py`, from `.dat`/ECSV
  keywords), which guesses anyway. That reading (`interpretation.py`) builds
  one shared `PhotDM` for all photometry columns of the file (today one per
  column, line 670), and the measurements from the pairs it already guesses
  (`io_contract.md`, sections 4b and 5), marked as guesses.

Progress: step 1a (`Measurement`, commit `8482816`), step 1b
(`photdms` -> `calibrations`, `abd6619`), step 2a (PHOTCAL PARAMs, `8b5941a`)
and step 2b (measure groups, `2c87001`) done. Step 2b is reworked for the
proposal at `8d67746` (2026-12-22): ancillary role instead of a value of any
quantity, errors paired with any member, no `related` group, at least one
time member, `photCalIdentifier` as a PARAM (decision C). Step 2c (the
non-VOTable reading: one shared calibration, measurements from the pairing;
`write_votable` passes the measurements; `crowded_groups` only without
measurements) done. Step 3 (the reader: `measure` groups, links that add up,
`photCalIdentifier`, measurements from the pairing for files without measure
groups, `measurements_from`) done. Step 2d commit 1 (the writer refuses values
without a passband and flux or magnitude columns outside any measurement; errors and
ratios go to the measure group only, their owner's calibrations are not written; the
tests declare measurements through `tests/declared_measurements.py`) done. Step 2d
commit 2 (the flat calibration arguments and the old layout removed; converted
columns join the measurement of their source; marker `note_annotation` on the tests
that read Note-style files) done. Step 4a (`Asinh` and `LinearFlux`
conversions, PhotDM 1.1 sections 3.6 and 3.7; `conversion_problems` by type)
done; it fixes the finding of step 3 (a Gaia-like `g_flux` in e-/s with a
`LinearFlux` group in Jy was reported as "not equivalent"). Step 4b
(`calibrations_of`, `flags_of`, `ways_to_jy`, `to_jy` in `ways_to_jy.py`) done.
Next: skvo_veb_2 branch, then part 2 (plugins).

Where the changes go:

| Layer | Change |
|---|---|
| `model.py`, `lightcurve.py` | a column has a list of `PhotDM`; new object for one measurement (values, errors, SNR, times, flags) |
| `votable_writer.py` | writes `measure` groups and the new `PHOTCAL` PARAMs; checks the constraints of section 3.2 and fails, no silent repair |
| `votable_reader.py`, `column_links.py` | reads `measure` groups first; falls back to the Note (section 3.5, step 3) and to our present convention; several `PHOTCAL` groups per column are no conflict |
| lc_discovery plugins | each plugin declares its measurements (part 2), all plugins; the plugin knows the archive, volightcurve only checks |
| skvo_veb_2 | its own branch `proposed-annotation` (decided 2026-12-21): `lc_bridge.py` and its tests read `photdms` (49 uses; three as `getattr(volc, "photdms", None) or {}`, which silently finds no calibration after the rename). Changed once, after the volightcurve steps; until then use volightcurve `main` with the application. Later: `lc_bridge.py` pairing moves to `column_links` (ticket below) |

**Compatibility.** None is required, not even with our own issued files: our
tests record our choices, not a standard. Old-style files are re-issued by the
plugins. The tag `before-proposed-annotation` keeps the old tests with the old
code.

**Tests on the branch**, kept in two groups:

- Old-style annotation: tests of what we write today (errors in `PHOTCAL`,
  `zeroPointReferenceMagnitude`, no `measure` group) are rewritten for the new
  style or deleted, each named in the commit message. Tests of reading
  old-style files stay and carry the pytest marker `note_annotation`, so that
  `-m note_annotation` shows what depends on the old style.
- New annotation: new tests in their own files (for example
  `test_measure_group.py`, `test_photcal_proposed.py`), few, following the
  proposal sections.

Original files of other providers (ESA DR4, GAVO, ARI) are not a goal: we
neither break nor extend what the reader does with them now.

**Rollback.**

- Three repositories take part: volightcurve, lc_discovery and skvo_veb_2, each
  with the tag and the branch below.

- Before the work: tag the present heads, `before-proposed-annotation`, in
  volightcurve (`main`) and lc_discovery (`master`).
- Work on a branch `proposed-annotation` in both repositories; `main` and
  `master` stay as they are until we decide to merge.
- Rollback before the merge: check out `main` / `master`. After the merge:
  revert the merge commit, or go back to the tag.
- Branch work in volightcurve is done in a second working folder (git
  worktree), `/home/voz/projects/UPJS/volightcurve-proposed`, so that
  `volightcurve/` stays on `main` for the application. Tests there run with
  `PYTHONPATH=/home/voz/projects/UPJS/volightcurve-proposed/src`. Removed
  with `git worktree remove` at the end.
- The skvo_veb_2 venv has both packages installed editable from these working
  trees, so the application uses whichever branch is checked out; no `pip` is
  needed to switch.
- lc_discovery installs volightcurve from its git URL (`main`). Elsewhere the
  lc_discovery branch works only after volightcurve is merged, so volightcurve
  is merged first.
- Not chosen: a writer switch "Note / proposal" on `main`; it keeps two code
  paths for good.

### Part 2. Re-annotation of the plugins (to discuss after part 1)

- Each plugin declares its measurements. A flux in instrumental units gets a
  `Pogson` group and, when the archive gives a flux in Jy, a `LinearFlux` group.
- **Gaia DR4** (lc_discovery `providers/gaia_dr4_esac/config.py`, lines 99-130):
  the two published G zero points become two `PHOTCAL` groups of `g_flux`, each
  correct for what it describes, plus the linear one:

  | Group | `zeroPointType` | Values | Source |
  |---|---|---|---|
  | processing, passbands v3.4 (the archive `g_mag` uses it) | `Pogson` | 1 e-/s, `referenceMagnitude` 25.6237 | ESA `zeropt_v3.4.txt` (passbands zip `gaia-dr4-passbands-20261218.zip`); arXiv:2612.03531 Sect. 2.1 |
  | official, passbands v3.5 | `Pogson` | 1 e-/s, `referenceMagnitude` 25.6273 | ESA `zeropt_v3.5.txt` ("recommended zero points"); arXiv:2612.05482 Sect. 2 |
  | flux in Jy | `LinearFlux` | open: 3328.164 Jy (ESA's EPOCH_PHOTOMETRY_CCD file) or ESA's c_nu | see (b) |

  BP and RP the same (BP 25.3313 / 25.3373; RP 24.7747 both, and RP also gets
  its v3.5 group, decided 2026-12-22). Each group carries its own
  `photCalIdentifier`.
  Today the plugin writes one group with the official 25.6273 and checks the
  archive magnitudes against 25.6237.

  Settled by the proposal at `8d67746` (UC6, 3.3 "Refined calibrations"):
  (a) a reader chooses between two `Pogson` groups by `photCalIdentifier`;
  (c) the magnitude keeps the group it was computed with; that it was made
  with a given flux group is said in the `DESCRIPTION` or checked on the data.
  Open: (b) 3328.164 Jy matches neither ESA passband set: c_nu of
  `zeropt_v3.4.txt` / `zeropt_v3.5.txt` gives 3336.45 / 3336.96 Jy for G = 0
  (c_nu read as the flux density of 1 e-/s, checked against ESA's ZpAB with
  AB = -2.5 log10(f_nu, cgs) - 48.60). To decide: keep 3328.164 Jy, or use
  c_nu as zeroPointFlux with referenceMagnitude 1 e-/s; possibly ask ESA.
- **TESS SPOC**: `SAP_BKG` and `SAP_BKG_ERR` are ancillary members
  (`instr.background`, `stat.error;instr.background`) of the SAP measurement
  only (proposal 5.3).

## One place for the pairing of columns (opened 2026-12-16)

**Problem.** A light curve can have several value columns (fluxes, magnitudes),
errors and times. Which error belongs to which value is decided in several
places, mostly in the host application (`skvo_veb/utils/lc_bridge.py`):

| Where | What it decides |
|---|---|
| host, `paired_error_column` | error by common photcal group; also `phot` with `flux_error`, by name |
| host, `_linked_time_columns` | time by common photcal group |
| host, `_resolve_photometry_error_column` | error by name; for a column `flux2` it returns `flux_err` |
| here, `VOLightCurve.derive_mag_error` | the group idea again, written separately |

The README ("Limitation (known gap)") says that there is no reliable pairing.
The rule that we use is written only in the docstring of the host function.

**Purpose of this package.** It contains the VO standards and the agreements we
made where the VO says nothing. Both can change, so they must be explicit and in
this package only. The host asks; it decides nothing.

**Design** (decided 2026-12-16). Two layers, never mixed:

| Layer | Uses | May do |
|---|---|---|
| Links: new module, for example `column_links.py` | what the file declares: photcal groups, UCDs | answer, or say that there is no answer and why |
| Guesses: `suggestions.py` (exists: "never applied here") | column names; not a VO way | suggest, with the reason; never apply |

*Links.* Three questions: the columns of a photcal group, the error of a value
column, the time of a value column. `derive_mag_error` uses them too.

*Our convention* (not an IVOA rule): an error belongs to the value column of the
same kind (flux or magnitude) in the same photcal group. So a group holds at most
one flux with its error and one magnitude with its error. Two fluxes need two
groups, also when their zero points are equal.

*Document.* New `docs/conventions.md`: each rule, whether it is an IVOA standard
or our convention, the source, and where the code is. The rules for reading
PhotCal groups (`docs/known_issues.md`, issue 2) move there. Correct the README.

**Decisions** (2026-12-16):

1. Several errors in one group: no error column, with the reason. The light
   curve still opens. (The host now stops with an error.)
2. Pairing by name is only suggested to the user. First report that there is a
   pairing problem, then suggest the repair. Example: the genuine Gaia DR4
   `EPOCH_PHOTOMETRY_CCD` file has `af_flux`, `af_flux_error`, `sm_flux`,
   `sm_flux_error`, `af_mag`, `sm_mag` and both times in one group; the names
   suggest `af_*` and `sm_*`.
3. `calibration_problems()` reports a group with two value columns or two errors
   of the same kind, so the tests of a plugin find the mistake.
4. `phot` with `flux_error` belongs to the guesses. It is not a legacy rule: it
   is guessing about mixed user data.

5. `phot` with `flux_error` comes almost always from `.dat` files. The pairing goes
   to the non-VOTable branch of the reading (`interpretation.py`), which always
   guesses. So these files keep their error bars.
6. A file without photcal links that has exactly one value column and one error of the
   same kind (by UCD): they are a pair. This is our convention, not a guess.
7. A value and an error in different photcal groups are not paired, also when they are
   the only two. (The host pairs them today.) A separate group only for pairing would
   be better; the developer will ask the VO people about it.
8. Several time columns, none linked: ambiguous. The VO branch does not choose one.
9. `flux_error` of a `.dat` file with `phot`: the reading marks it as a magnitude error
   (UCD `stat.error;phot.mag`) and says so in the table description. Rule 3.4 of
   `docs/conventions.md` then pairs them.

10. The host opens a light curve with a pairing problem without error bars and shows the
    reason. The suggested error is shown next to it, with a button to accept it. It is
    valid for the open light curve only, and the exported file says that the user chose it.
11. Ambiguous time: the host takes the first time column and says so.
12. Bare error names (`err`, `sigma`, ...) in a non-VOTable file: the reading gives them the
    kind of the only photometry column and says so in the table description.

**Steps:** (1) `docs/conventions.md` and README (written 2026-12-16); (2) the links
module `column_links.py` with tests, and `derive_mag_error` on it (done 2026-12-16);
(3) the check in `calibration_problems()` (done 2026-12-16); (4) the guesses:
`suggestions.suggested_error_pairs` and the non-VOTable reading (done 2026-12-16,
without suggestions for times); (5) the host uses them, and its three functions are removed
(done 2026-12-16).

## A column name with "mag" in it is taken for a magnitude (opened 2026-12-16)

A column without a unit named `image_id` gets the unit `mag` when a VOTable is
read, because "image" contains "mag". The reader gives a warning, but the guess
is wrong. Found with the SuperWASP plugin of lc_discovery, which now calls the
column `exposure_id`. It is a guess from a name that is applied without asking,
so it belongs to the same discussion as the ticket above.

## Read and write the zero-point type in VOTables (postponed 2026-12-14)

PhotDM 1.1 has ZeroPoint subtypes (Pogson, asinh, linear flux), and the
classes `PogsonZeroPoint`, `AsinhZeroPoint` and `LinearFluxZeroPoint` in
`src/volightcurve/photdm.py` mirror them. The VOTable reader and writer
(`votable_reader.py`, `votable_writer.py`) neither read nor write which
subtype a PhotCal GROUP uses, so every calibration read from or written to a
VOTable is Pogson. Before implementing, look up in the PhotDM 1.1
specification how a VOTable PhotCal GROUP names the zero-point subtype (PARAM
name and utype). Do not guess them.

Example: the Gaia DR4 epoch photometry VOTables (DataLink, for example
`lc_1935008974466198016.vot`) do not state the type. Their PHOTCAL groups give
`filterIdentifier`, `zeroPointFlux` and `magnitudeSystem` only.

## How to avoid the silent fallback to Pogson (postponed 2026-12-14)

Until this is decided, Pogson is the default zero-point type when a
calibration is read from a file (developer's decision, 2026-12-14). Pogson is
chosen without saying so in two places:

- `PhotCal(...)` built from flat values (`zp_flux`, `zp_mag`, ...) always
  makes a `PogsonZeroPoint` (`src/volightcurve/model.py`, line 166 at
  `e3716bb`).
- `ZeroPoint.from_dmtype("")` returns a `PogsonZeroPoint` when no type is
  given (`src/volightcurve/photdm.py`, line 209 at `e3716bb`).

Rejected for now: marking each zero point as "type declared" or "type
assumed" (too confusing). A suggestion of the type is a separate function,
used only when it is called explicitly, never while reading.
