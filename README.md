# volightcurve

Licence: [MIT](LICENSE).

IVOA-oriented lightcurve I/O and photometric calibration for Python.

Annotation of time, photometry, and related metadata largely follows the
IVOA Note *[Time Series: Annotation of light curves in
VOTable](https://www.ivoa.net/documents/Notes/LightCurveTimeSeries/index.html)*
(Nebot et al., 22 November 2023, v0.1). That document is an **IVOA Note**
(guidance and proposed conventions), not an endorsed Recommendation; this
package implements those ideas **closely but not exhaustively** (for
example TIMESYS, PhotDM/PhotCal, and lightcurve-oriented VOTable usage).
Support for everyday non-VOTable files is covered below — it is pragmatic,
not a proposed standard.

Standalone **src-layout** package (`import volightcurve`). No web UI
dependency. To install it, see [Install](#install).

## Read VOTables through this package (unquoted `electron` units)

Astropy keeps every unit it meets outside the VOUnits table in **one registry for the
whole process**. Once it has read an unquoted `electron` (`electron.s-1`, written for
example by Astropy itself, or a Lightkurve light curve saved as VOTable), it **refuses
the quoted `'electron'.s**-1` of Gaia DR4 for the rest of the process**: the Gaia flux
columns and zero points no longer parse, whatever is read afterwards
([known issue 5](docs/known_issues.md)). This is not specific to one application.

`read_lightcurve` therefore corrects such units **before Astropy reads any unit**
(on by default, `correct_units=True`): a unit Astropy knows but VOUnits does not
(`electron`, `DN`, `mgy`, ...) is quoted, as VOUnits 1.1 (section 2.11) permits.
Every change is recorded (`VOLightCurve.unit_corrections`) and reported by
`calibration_problems()`; a file written again carries the quoted form. Module:
`volightcurve.unit_correction`.

What you should do:

- Read VOTables with `read_lightcurve` (or `VOLightCurve`), not with
  `astropy.io.votable` or `Table.read`, in any process that may also read Gaia DR4
  products.
- If other code must parse a VOTable itself, pass the bytes through
  `volightcurve.correct_votable_units(payload)` first.
- Write VOTables with this package: its writer quotes these units
  (`'electron'.s**-1`) on the columns and the zero points alike.

## What it does

- Read and write lightcurves as **VOTable**, and also **ECSV**, **CSV**, and
  commented ASCII (``.dat``) — see [Non-VOTable formats](#non-votable-formats-dat-csv-ecsv)
  for what that compromise means.
- Carry **TIMESYS** (time origin / timescale / reference position) and
  **PhotDM / PhotCal** (filter, zero points, magnitude system) where present.
- Convert magnitude ↔ flux with unit-aware ``PhotCal`` when calibration exists
  (nested PhotDM: ``PhotCal`` → ``ZeroPoint``; Pogson today, Asinh/Linear stubs).
- Ingest may succeed with an incomplete calibration. Conversion raises
  ``PhotCalError`` and does **not** invent zero points. ``PhotCal()`` with no
  arguments stores missing zero points and a missing magnitude system.

## The in-memory product (`VOLightCurve`)

``read_lightcurve`` (or ``assemble_volightcurve``) returns a **`VOLightCurve`**:
the package’s normalised lightcurve **product** between file ingest and your
own plotting or analysis code.

**What you actually work with**

- **Tabular photometry** lives in an Astropy ``Table`` (``volc.table``): one row
  per epoch, one column per quantity the file carried (time, mag or flux,
  uncertainty, labels, filter text, and so on).
- **Time calibration** (origin, timescale, reference position) lives on
  ``volc.timesys`` (and related VOTable TIMESYS metadata when present).
- **Photometric calibration** per photometry column lives in
  ``volc.calibrations`` (column → list of ``PhotDM``: filter + ``PhotCal``), when the file supplied enough
  PhotDM / keyword metadata.

**Column names are not the contract.** A time column may be called
``obs_time``, ``JD``, ``MJD``, or something else. A flux may sit in a column
named ``phot``; an error may be ``flux_error`` while the values are
magnitudes. Host code must **not** assume ``table["mag"]`` or ``table["jd"]``
unless a specific file format guarantees those names (see
[docs/io_contract.md](docs/io_contract.md) for non-VO header conventions).

**UCDs are how we express column roles.** Each column may carry a
[Unified Content Descriptor (UCD)](https://www.ivoa.net/Documents/latest/UCD.html) string
in column metadata (for example ``time.epoch``, ``phot.mag``, ``phot.flux``,
``stat.error;phot.mag``). The package uses UCDs — not header spelling — to
answer “which column is time?”, “which is flux?”, “which is the magnitude
error?”. After ingest, discover columns with ``get_time_colnames``,
``get_mag_colnames``, ``get_flux_colnames``, and the error helpers (see
[Column discovery](#column-discovery) below), or the same functions on
``volc.table``.

On **VOTable** ingest, UCDs usually come from the file. On **CSV / ``.dat`` /
ECSV**, the reader assigns or completes UCDs from header-name heuristics and
``.dat`` layout rules so the same discovery API still works. Auxiliary text
columns (observatory name, free-text flags) often have **no** science UCD;
they are not returned by the time/mag/flux helpers.

**Summary:** store and read **values** by column name on ``volc.table`` once
you have discovered the right names; decide **roles** from UCD metadata and the
``get_*_colnames`` helpers, not from guessing names across archives.

**Export** describes that product. It does not re-validate. VOTable keeps
column names and writes UCDs; CSV / ``.dat`` encode main roles in column
names. Rules: [docs/io_contract.md](docs/io_contract.md) §8.

## PhotDM / ``PhotCal`` conversion API

Photometric calibration is shaped after the IVOA Recommendation
*[Photometry Data Model (PhotDM) 1.1](https://www.ivoa.net/documents/PHOTDM/20221101/PhotDMv1-1.html)*
(Salgado et al.). We try to stay **close** to that model — nested
``PhotCal`` → ``MagnitudeSystem`` + ``ZeroPoint`` (Pogson / Asinh /
Linear) — without claiming a full PhotDM implementation (filters,
transmission curves, and several PhotDM types remain simplified or
absent). A handy structural sketch is the IVOA sample client
[photcal.py](https://github.com/ivoa/modelinstanceinvot-code/blob/merge-syntax/python/client/photdm/photcal.py).

Note: our class named ``PhotDM`` is a **per-column hub** on
``VOLightCurve`` (filter + photcal). PhotDM 1.1 has no object type of
that name; its binding class for calibration is ``PhotCal``.

```text
VOLightCurve.calibrations[column]   (a list)
  └── PhotDM                 ← one per calibration of the column
        ├── photometryFilter
        └── photcal (PhotCal)  ← façade — call mag_to_flux / … here
              ├── magnitudeSystem
              └── zeroPoint
                    ├── PogsonZeroPoint      ← live mag↔flux + error helpers
                    ├── AsinhZeroPoint       ← stub (softeningParameter reserved)
                    └── LinearFluxZeroPoint  ← stub
```

```python
from volightcurve import PhotCal
import astropy.units as u

pc = PhotCal(zp_flux=3631.0, zp_flux_unit="Jy", zp_mag=0.0, mag_sys="Vega")
flux = pc.mag_to_flux(12.5 * u.mag)
mag = pc.flux_to_mag(flux)  # round-trip
flux_err = pc.mag_err_to_flux_err(12.5 * u.mag, 0.01 * u.mag)
mag_err = pc.flux_err_to_mag_err(flux, flux_err)
```

See also ``examples/basic_workflow.py`` (full mag↔flux↔mag + error round-trip
on an assembled lightcurve).

The error helpers belong to the zero point's scale. ``flux_err_to_mag_err`` and
``snr_to_mag_err`` (signal-to-noise ratio) of ``PogsonZeroPoint`` use only
``σ_F / F`` or the ratio, so they need no zero-point values: they work on a file
whose zero point is in Jy while its flux is in e-/s (Gaia DR4). ``AsinhZeroPoint``
refuses both (an asinh error needs the flux, the softening and F0).

A magnitude column without an error column: ``volc.derive_mag_error(col)`` returns
a new column ``<col>_error`` (mag, UCD ``stat.error;`` + the magnitude's UCD),
derived from the magnitude's own calibration group. The provider's
signal-to-noise column comes first (Gaia DR4 ``g_flux_over_error``): it is the
column of that group whose first UCD word is ``stat.snr`` and which has no unit
or a dimensionless one, never chosen by name. Without one, the flux error over
the flux is used. The two are not compared. The column's description says how it
was derived and that the first-order formula fails at low signal-to-noise. The
table is not changed.

``inspect_conversion_photcal`` returns the same reasons as a list and does
not change the calibration. A missing flux-column unit is not treated as
dimensionless: when a flux or magnitude column has a calibration but no unit,
``conversion_problems`` and ``check_units`` report it up front (the column cannot be
converted; declare its unit, nothing is assumed). Suggested stand-in zero points live in
``volightcurve.suggestions`` (with the reason for each) for a host that chooses to
offer them to the user; this package does not apply them during conversion or on write.
A file keyword ``MAG0`` or ``ZP_MAG`` without ``ZP_FLUX`` stores the
magnitude zero point only.

Do **not** embed Pogson / asinh formulae in host apps — always call ``PhotCal``.
Per-column PhotCals on ``VOLightCurve.calibrations`` are the long-term model (mag and
flux columns may differ).

## Install

The library alone, from a release tag (no clone needed):

```bash
pip install "volightcurve @ git+https://github.com/olgavoz1971/volightcurve.git@v0.2.0"
```

Two lines are released. `v0.2.0` writes the annotation of the light-curve
annotation proposal (see [docs/proposal_corrections.md](docs/proposal_corrections.md)).
`v0.1.1` writes the annotation of the IVOA Note named above; it is frozen.
Both have the same package name, so each needs its own virtual environment.

**Agents: clone the tag.** The Cursor Agent skill (`.cursor/skills/volightcurve/`),
`examples/` and `docs/` are not part of the installed package; they come only
with a clone:

```bash
git clone --branch v0.2.0 https://github.com/olgavoz1971/volightcurve.git
cd volightcurve
pip install .
```

**Development:** from a clone, `pip install -e ".[dev]"`. An editable install
keeps the version it had when it was installed: reinstall it after a version
change.

```python
from volightcurve import (
    read_lightcurve,
    write_lightcurve,
    assemble_volightcurve,
    VOLightCurve,
    PhotCal,
)
```

## Cursor Agent skill

``pip install`` does **not** install Cursor skills. The Agent skill lives at
``.cursor/skills/volightcurve/`` in a clone (see [Install](#install); self-contained:
``SKILL.md`` plus ``references/``).

To use it in a **fresh host project** (or globally on this machine), copy or
symlink the whole skill directory:

```bash
# into a consumer project
mkdir -p /path/to/host-app/.cursor/skills
cp -a /path/to/volightcurve/.cursor/skills/volightcurve \
  /path/to/host-app/.cursor/skills/

# or for all local Cursor projects
mkdir -p ~/.cursor/skills
cp -a /path/to/volightcurve/.cursor/skills/volightcurve ~/.cursor/skills/
```

After editing ``docs/io_contract.md``, ``examples/basic_workflow.py``, or
skill-only notes such as column discovery, re-copy or refresh files under
``.cursor/skills/volightcurve/references/`` so the bundled skill stays in sync.

## Quick start

See ``examples/basic_workflow.py``:

```bash
# from a clone, after pip install
python examples/basic_workflow.py
```

## Declared versus guessed

The package has two parts, and it keeps them apart.

| Part | What it does | Modules |
|------|--------------|---------|
| Core | Stores and uses only what a file or caller declares. A gap stays a gap and conversion raises with the reason. | ``lightcurve`` (``VOLightCurve``), ``model``, ``votable_reader``, ``columns``, ``votable_writer`` |
| Interpretation | Guesses for files that declare too little: column roles from names or positions, time origin, period, epoch and filter from comments, a label column. One entry point, ``interpretation.interpret``. | ``interpretation`` |
| Unit correction | One deliberate exception, on by default in strict mode too: electron-like units are quoted in the VOTable bytes before Astropy reads them (see [above](#read-votables-through-this-package-unquoted-electron-units)). The spelling changes, the unit does not; each change is recorded and reported. ``correct_units=False`` turns it off. | ``unit_correction`` |

- ``read_lightcurve(path, strict=True)`` (or ``VOLightCurve(file, strict=True)``) skips
  interpretation entirely; strict mode reads VOTable only.
- Every guess is recorded as a sentence in the table description ("Interpreted from the
  file, not declared in it (from ...): ..."). ``interpretation.interpretation_sentences``
  extracts them so a UI can show them.
- ``suggestions`` is plain data (suggested time system and calibration with a reason for
  each). Nothing applies it; a host or agent offers it and the user decides.

## Start here: which call for which situation

| Your situation | Call |
|----------------|------|
| I have a file (VOTable, ECSV, CSV, ``.dat``) | ``volc = read_lightcurve(path, filename=path.name)`` |
| My VOTables come from other software (Astropy's writer, Lightkurve, old files) | Still ``read_lightcurve``: it quotes ``electron``-like units before Astropy reads them (``volc.unit_corrections`` lists what changed). Code that parses VOTables itself: ``correct_votable_units(payload)`` first |
| Which columns are time, magnitude, flux, errors? | ``volc.get_time_colnames()``, ``get_mag_colnames()``, ``get_flux_colnames()``, ``get_mag_error_colnames()``, ``get_flux_error_colnames()`` (UCD based, never by name) |
| I need absolute times (JD, MJD) | ``volc.get_observation_times()`` (Astropy ``Time``), ``volc.get_observation_jd()`` or ``volc.get_observation_mjd()`` (float arrays). They add the declared ``timeorigin``; the source (TESS, Gaia, ...) never decides a shift |
| I need the folding epoch as a JD or MJD | ``volc.get_epoch_jd()``, ``volc.get_epoch_mjd()`` (floats, ``None`` when no epoch is declared) or ``volc.get_epoch_time()`` (Astropy ``Time``). Same rule: the declared ``timeorigin`` is added. The period is a duration and needs no origin: read ``volc.table.meta["period"]`` |
| Is the time description complete? | ``volc.time_problems()`` (lists what is missing, and the limits of a declared ``UNKNOWN`` time scale or reference position; never raises) |
| I build an Astropy ``Time`` myself from a declared TIMESYS timescale | ``astropy_time_scale(volc.timesys.timescale)``: lowercases an Astropy scale and turns the IVOA term ``UNKNOWN`` into Astropy ``local`` (a time that cannot be converted to another scale); refuses an undeclared or foreign scale. ``get_observation_times()`` uses it |
| I need flux from magnitudes, or magnitudes from flux | ``volc.add_flux_column_from_mag(col)`` / ``volc.add_mag_column_from_flux(col)``, or ``PhotCal.mag_to_flux`` / ``flux_to_mag`` for a bare array |
| A magnitude column has no error column | ``volc.derive_mag_error(col)``: a ``<col>_error`` column from the signal-to-noise column (first) or the flux error and flux of the same calibration group (the table is not changed) |
| Can this column be converted? Are the units fine? | ``volc.conversion_problems(col)``, ``volc.check_units()``; a failed conversion raises ``PhotCalError`` or ``UnitsError`` with the reason |
| I ship a light curve (provider, agent): is every calibration link usable? | ``volc.calibration_problems()`` (call it on purpose before shipping; every column linked to a ``PhotCal`` must exist, be flux, magnitude or their error, and have a unit equivalent to the zero point; a photcal group holds at most one flux and one magnitude, each with one error; never raises, repairs nothing; empty means usable) |
| I have a table and an explicit calibration | ``assemble_volightcurve(table, timeorigin=..., zp_flux=..., ...)`` (explicit calibration arguments); to attach several calibrations, build ``PhotDM`` objects (``PhotCal``, ``PhotometryFilter``) and use ``write_vo_lightcurve(..., calibrations=...)`` |
| I want to save the product | ``write_lightcurve(volc, "votable_binary", destination=path)`` (the format is chosen only there) |
| I want a VOTable straight from an Astropy table | ``write_vo_lightcurve(output, table, table_name, calibrations=..., ...)`` (low level; ``write_lightcurve`` is the usual way) |

The in-memory product is a ``VOLightCurve``: ``table`` + ``timesys`` + ``calibrations`` + ``measurements``.
Everything else exported by the package is for advanced use (zero-point classes,
unit codec, keyword constants, suggestions); you do not need it for the situations above.

## Public entry points

| Symbol | Role |
|--------|------|
| ``read_lightcurve`` | First file step (ingest any supported format; quotes electron-like VOTable units first) |
| ``correct_votable_units`` | Quotes electron-like units in raw VOTable bytes; returns the bytes and the list of changes |
| ``write_lightcurve`` | Last file step (format chosen only here) |
| ``assemble_volightcurve`` | Build a product from a table + explicit calibration |
| ``VOLightCurve`` | Product: ``table`` + TIMESYS + ``calibrations`` + ``measurements`` (see [structure](#volightcurve-structure-technical)) |
| ``PhotCal`` | PhotDM façade: ``mag_to_flux`` / ``flux_to_mag`` (+ err helpers). An omitted zero-point flux stays missing; an omitted reference magnitude is the PhotDM default 0 |
| ``PhotCalError`` | Raised by those four methods when conversion is not possible |
| ``inspect_conversion_photcal`` | Lists those reasons without writing defaults |
| ``PogsonZeroPoint`` | Nested zero-point implementing Pogson scale |
| ``AsinhZeroPoint`` / ``LinearFluxZeroPoint`` | Stubs for later scales |
| ``write_vo_lightcurve`` | Low-level VOTable writer (prefer ``write_lightcurve``) |
| ``astropy_time_scale`` | Astropy time scale of a declared TIMESYS timescale (``UNKNOWN`` → ``local``) |
| ``find_columns_by_ucd`` | Low-level UCD fragment search on a table |
| ``get_time_colnames`` / ``get_mag_colnames`` / ``get_flux_colnames`` | Primary columns (errors excluded) |
| ``get_error_colnames`` | ``stat.error`` columns; optional ``base_ucd`` filter |
| ``get_label_colnames`` | Declared per-epoch label (``meta.code`` / ``meta.id``); empty when none is declared. Skips a column that is unique on almost every row. The positional guess is ``interpretation.guess_label_colnames`` |

``VOLightCurve`` also exposes ``get_time_colnames``, ``get_mag_colnames``,
``get_flux_colnames``, ``get_mag_error_colnames``, and
``get_flux_error_colnames`` as instance methods.

## Column discovery

Use the helpers below on a ``VOLightCurve`` or on any ``astropy.table.Table``
that already has UCD metadata (see [The in-memory product](#the-in-memory-product-volightcurve)).

```python
from volightcurve import read_lightcurve

volc = read_lightcurve("gaia_veb.vot", filename="gaia_veb.vot")

time_cols = volc.get_time_colnames()          # e.g. ["obs_time"]
mag_cols = volc.get_mag_colnames()            # primary phot.mag (no errors)
flux_cols = volc.get_flux_colnames()          # primary phot.flux (no errors)
mag_err_cols = volc.get_mag_error_colnames()  # stat.error + phot.mag
flux_err_cols = volc.get_flux_error_colnames()  # stat.error + phot.flux

# Same idea on a bare Astropy table:
# from volightcurve import get_flux_colnames, get_error_colnames
# get_error_colnames(table, base_ucd="phot.flux")
```

**Example:** in a Gaia VO lightcurve, ``phot`` may carry **flux**
(``ucd="phot.flux;…"``) and ``flux_error`` its uncertainty
(``ucd="stat.error;phot.flux;…"``). Discovery returns ``phot`` from
``get_flux_colnames()`` and ``flux_error`` from ``get_flux_error_colnames()``.

**Which error belongs to which column?** These functions return lists: all columns
of one kind. When a table has several fluxes or magnitudes, the pairs come from the
photcal groups: an error belongs to the flux (or magnitude) in the same group. This is
our convention, built on VOTable 1.5, section 4.9. Ask ``volc.error_link("flux")`` and
``volc.time_link("flux")``: they give the column, or ``None`` with the reason. All such rules and their sources are
in [docs/conventions.md](docs/conventions.md). If the groups do not give the pairs, do
not pair the columns by order or by name. ``suggested_error_pairs(volc)`` proposes pairs
from the names, with the reason; show them to the user, who decides.

## Non-VOTable formats (``.dat``, CSV, ECSV)

Getting everyday lightcurve files to carry *enough* calibration metadata
without inventing yet another “standard” was awkward. People stick to
simple tables and comment lines.

What we ship for non-VOTable formats is a **practical compromise for real
use** — a shared keyword vocabulary and comment / flat-meta conventions so
uploads and downloads do not throw away photcal and time origin when the
user is not on VOTable. It is **not** a proposed IVOA (or any other)
standard, and should not be cited as one. Prefer VOTable when you need the
full annotation model; treat ASCII/ECSV as a best-effort carrier for the
same ideas.

Everything these formats add on top of what the file declares is interpretation (see
[Declared versus guessed](#declared-versus-guessed)).

Keyword and codec details: [docs/io_contract.md](docs/io_contract.md)
(including ``.dat`` §4b: last / role-canonical header selection, name→role
typing, structural failback, free-text ``other`` columns).

## I/O contract

Calibration keywords, column naming, and “never invent ZPs on write” rules:
[docs/io_contract.md](docs/io_contract.md).

## Tests

Pure package regression tests live under ``tests/``. See [TESTING.md](TESTING.md).

```bash
pytest -q
```

## Dependencies

- ``numpy`` and ``astropy``, for reading and writing. A VOTable is read with Astropy only:
  the table data and the declared metadata (``PHOTCAL`` and ``measure`` groups,
  ``TIMESYS``, ``COOSYS``) come from one ``astropy.io.votable`` tree.

Optional for the example plots: ``matplotlib``.

## `VOLightCurve` structure (technical)

```text
VOLightCurve
├── table              astropy.table.Table — row data (all columns)
│   ├── colnames       file-dependent labels (obs_time, phot, JD, mag, …)
│   ├── [col].data     numpy / MaskedColumn values
│   ├── [col].unit     astropy Unit when known
│   ├── [col].info.meta['ucd']   IVOA role string (discovery API reads this)
│   └── .meta          table-level keys (period, comments, ECSV flat keys, …)
├── timesys            TimeSys — timeorigin (JD0), timescale, refposition
├── calibrations       dict column_name → list of PhotDM (filter + PhotCal), when parsed
├── measurements       list of Measurement (proposed annotation, docs/conventions.md §5)
├── coosys             optional coordinate metadata (VOTable)
└── timesys_by_id, field_timesys_ref, …   VOTable TIMESYS wiring when present
```

- **Values** are plain table columns; nothing is duplicated in a parallel
  “curve” object.
- **Roles** for library code are the **UCD** on each column’s
  ``info.meta`` (plus units for ambiguous ``phot``). ``find_columns_by_ucd``
  and ``get_*_colnames`` scan ``table`` only; they do not interpret
  ``colnames`` spelling except where ingest heuristics already wrote a UCD
  from the header name.
- **Ingest paths:** VOTable → ``_ingest_votable`` (UCDs from FIELDs, gap-fill
  from names); other formats → ``apply_non_votable_heuristics`` (``.dat`` header
  selection, comment keywords, ``_promote_to_vo_standards`` for UCD/unit
  assignment). Details: [docs/io_contract.md](docs/io_contract.md).

## Repository layout

```text
volightcurve/
  pyproject.toml
  README.md
  TESTING.md
  docs/io_contract.md
  examples/basic_workflow.py
  .cursor/skills/volightcurve/   # Cursor Agent skill (+ references/)
  src/volightcurve/
    __init__.py
    lightcurve.py
    photdm.py          # ZeroPoint hierarchy (PhotDM-aligned)
    io.py
    …
  tests/
```

### Filter identifier and filter name

`PhotometryFilter.filter_id` is the PhotDM `identifier`: the code that identifies the filter in a Filter Profile Service (`TESS/TESS.Red`, `Palomar/ZTF.r`). `PhotometryFilter.name` is the PhotDM `name`: a short human-readable label (`Red`, `V`) for file names, titles and plots. The core stores each as declared. Only the interpretation of loose files guesses: a value containing `/` becomes the identifier, a bare label becomes the name.

### Calibration description

`PhotCal(..., description="...")` holds free text about one calibration: where its values come from, which photometric system they belong to, how it relates to other columns. `write_vo_lightcurve` writes it as the `DESCRIPTION` of that calibration's photcal `GROUP`; reading the VOTable puts it back on `PhotCal.description` (surrounding whitespace stripped; Astropy may re-wrap long text into several lines). Without a description no `DESCRIPTION` element is written. The text is never used in conversion. Only VOTable carries it.
