# TODO

Open tickets for volightcurve. Newest first.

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
