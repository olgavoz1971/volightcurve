---
name: volightcurve
description: >-
  Use the volightcurve Python package for astronomical lightcurve I/O and
  magnitude↔flux conversion (VOTable, ECSV, CSV, .dat; PhotCal / PhotDM;
  TIMESYS; UCD column discovery for time/mag/flux/errors). Use when the user
  has lightcurve files, asks which column is magnitude or flux error, asks for
  flux- or magnitude-domain maths, photometry calibration, zero points, Pogson
  or luptitude conversion, VO lightcurves, or assembling/exporting calibrated
  time series — not when inventing custom Astropy table readers, guessing
  column names, or inline mag–flux formulae.
---

# volightcurve

Prefer the **`volightcurve`** package API for lightcurve work. Do not write
ad-hoc Astropy VOTable/ASCII readers or hand-coded Pogson / asinh maths.

**Written against `volightcurve` >= 0.1.0.** Verify the installed version before
relying on this skill’s API surface:

```python
import volightcurve
print(volightcurve.__version__)  # expect >= 0.1.0
```

If `__version__` is missing, older than `0.1.0`, or the public API has moved,
stop and re-check the package README / changelog rather than following this
skill blindly.

This skill folder is self-contained: extra detail lives under
[`references/`](references/) (not parent-repo `../` links). Copy or symlink
**this entire skill directory** into a consumer project or
`~/.cursor/skills/` — `pip install` alone does not install Cursor skills.

## Glossary (IVOA / photometry jargon)

| Term | Plain meaning |
|------|----------------|
| **PhotDM** | IVOA Photometry Data Model; in this package also the per-column hub holding filter + calibration |
| **PhotCal** | Photometric calibration object (zero points + magnitude system); the API you call for mag↔flux |
| **Pogson** | Standard logarithmic magnitude scale (`m ∝ −2.5 log₁₀ F`); the live converter today |
| **Luptitude / asinh** | Softened magnitude scale (asinh); reserved as `AsinhZeroPoint` (stub — do not invent maths) |
| **TIMESYS** | VOTable time system metadata (origin, timescale, reference position) |
| **ZP** | Zero point linking a magnitude scale to a flux unit |

## Preconditions

1. Ensure the package is importable and meets the skill pin:

   ```bash
   git clone --branch v0.2.0 https://github.com/olgavoz1971/volightcurve.git
   pip install ./volightcurve
   python -c "import volightcurve; print(volightcurve.__version__)"
   ```

   This skill comes with a clone of the package, not with `pip install`. The
   printed version must be `0.2.x` (the annotation proposal); `0.1.1` is the
   frozen IVOA Note line, whose skill is in a clone of tag `v0.1.1`.

2. If import fails or `__version__` is too old / unknown, fix the environment
   first; do not fall back to a from-scratch parser.

3. When unsure about formats or keywords, read
   [references/io_contract.md](references/io_contract.md) (including ``.dat``
   §4b header selection and free-text ``other`` columns). For finding
   time / mag / flux / error columns, read
   [references/column_discovery.md](references/column_discovery.md). For a
   mag↔flux↔mag round-trip, follow
   [references/basic_workflow.py](references/basic_workflow.py).

4. If a full package checkout is available, human docs also live at that tree’s
   `README.md` and `docs/io_contract.md`. If only a wheel is installed, rely on
   this skill + the public API; do not invent filesystem paths into
   `site-packages`.

## Hard rules

- **Ingest** with `read_lightcurve` (or `VOLightCurve` for VOTable streams).
- **Export** with `write_lightcurve` (format chosen only there).
- **Build** calibrated products with `assemble_volightcurve` when constructing
  from a table + explicit photcal — do not invent silent default zero points on
  write.
- **Magnitude ↔ flux** (and σ propagation) **only** via `PhotCal`:
  `mag_to_flux`, `flux_to_mag`, `mag_err_to_flux_err`, `flux_err_to_mag_err`,
  `snr_to_mag_err`. Never embed `10**(-0.4*…)` / `(2.5/ln10)*…` in application
  scripts. `PhotCal()` does not fill zero points. The first three raise
  `PhotCalError` with specific reasons. `flux_err_to_mag_err` and
  `snr_to_mag_err` need no zero-point values for a Pogson zero point (only
  σ_F/F or the signal-to-noise ratio enters); an asinh zero point refuses them.
- **A magnitude column without errors**: `volc.derive_mag_error(col)` returns a
  `<col>_error` column from the signal-to-noise column (first UCD word
  `stat.snr`, no unit; first) or the flux error and flux of the same
  calibration group. The table is not
  changed; the column description records the derivation and the low-SNR limit. `inspect_conversion_photcal` returns
  the same list and does not write defaults. A missing magnitude system stays
  missing. Suggested stand-in values live in `volightcurve.suggestions`; they
  are for a host that shows them to the user, never for conversion or writing.
- A declared `MAG0` / `ZP_MAG` without `ZP_FLUX` stores the magnitude zero
  point only. Do not invent flux zero point `1`.
- Prefer **VOTable** when rich PhotDM / TIMESYS matter. Non-VOTable formats are
  a practical compromise, not a proposed standard.
- Incomplete photcal → **fail visibly**; do not invent ZP pairs.
- **Discover columns** with `VOLightCurve.get_*_colnames` /
  `get_error_colnames` (UCD-based). Do not assume names like `mag`, `phot`, or
  `flux_error` mean a fixed domain — see
  [references/column_discovery.md](references/column_discovery.md).

## Declared versus guessed (read before trusting a value)

The package has two parts. Know which one produced a value.

| Part | What it does | Where |
|------|--------------|-------|
| **Core** | Stores and uses only what the file or the caller declares: VOTable FIELD/PARAM/GROUP/TIMESYS content, explicit arguments. A gap stays a gap; conversion raises with the reason. | `VOLightCurve` (strict), `model`, `votable_reader`, `columns`, `votable_writer` |
| **Interpretation** | Guesses for files that declare too little (``.dat``, CSV, ECSV, loose VOTables): column roles from names or positions, a time origin, period, epoch or filter from comments, a label column. | `volightcurve.interpretation` (runs through one call, `interpret`) |

- `read_lightcurve(path, strict=True)` (or `VOLightCurve(file, strict=True)`) skips
  interpretation. Strict reads VOTable only and refuses other formats. Use it when a wrong
  guess is worse than a missing value.
- Everything interpretation sets is recorded as a sentence in the table description:
  "Interpreted from the file, not declared in it (from comments or metadata keywords): ...".
  Read them with `volightcurve.interpretation.interpretation_sentences(volc.table.meta.get("description"))`
  and show them to the user. Do not present a guessed value as a declared one.
- A bare `FILTER` label becomes the filter `name`; only a value with `/` (a Filter Profile
  Service code) becomes `filter_id`.
- `volightcurve.suggestions` is plain data: values worth offering for data that declare
  nothing (Vega, reference magnitude 0, relative flux 1, UTC heliocentric time with origin
  0), each with a reason. Nothing applies them. Offer them to the user and apply only after
  an explicit choice.
- Never reach into `volightcurve.interpretation` to build a product. It is the only
  place that guesses, and its names may change.

## Time and units (read before touching either)

**Time.** The time column holds offsets from the declared `TIMESYS` time origin.
Get absolute times only with `volc.get_observation_times()` (an `astropy.time.Time`
in the declared time scale), or, when you need plain float arrays,
`volc.get_observation_jd()` and `volc.get_observation_mjd()`. The folding epoch
(`table.meta["epoch"]`) is an offset from the same origin: use `volc.get_epoch_jd()` /
`get_epoch_mjd()`, never add the origin yourself. Read the reference
position from `volc.timesys.refposition`.

- The source never decides a time shift. Seeing "TESS", "Gaia" or "ZTF" is not a
  reason to add or subtract BTJD, BJD-2455197.5 or any other mission offset: the
  products are source agnostic and the origin is declared in the file. A TESS
  light curve from Discovery is in MJD (`timeorigin` 2400000.5), not BTJD.
- The float methods (`get_*_jd`, `get_*_mjd`) need only the declared origin; the `Time`
  methods also need the declared time scale. A missing scale is listed by `time_problems()`.
- Never write `jd + 2457000`-style arithmetic. If `time_problems()` is not empty,
  or `get_observation_times()` raises (no time scale, no origin), stop and report
  it to the user; do not guess an origin or a scale.
- Tell the user which time scale, reference position and origin you used.

**JD and MJD.** A pure JD to MJD change (no change of time scale or position) is the
defined offset `MJD = JD - JD_TO_MJD` (2400000.5). Use the constant, not a typed number:

```python
from volightcurve import JD_TO_MJD

mjd = jd - JD_TO_MJD    # JD -> MJD
jd = mjd + JD_TO_MJD    # MJD -> JD
```

- Do not build an `astropy.time.Time` just to add or subtract this constant. Use
  Astropy `Time` when the time scale or the position changes (UTC to TDB, barycentric
  or heliocentric corrections) or for calendar strings.
- This is a change of the number's origin only. It does not say which time scale
  the number is in; take that from `timesys.timescale`.
- If the product's time system is declared, `volc.get_observation_mjd()` gives MJD
  without a hand-written offset.

**Units.** Keep the unit the file declares.

- A unit that VOUnits does not support (for example `electron`) is only a warning.
  Reading, writing and `PhotCal` conversion work with it when the column and the
  zero point declare the same unit.
- If a conversion raises `UnitsError`, report the message and both unit texts to
  the user. Never strip, replace or re-label a unit to make a conversion pass.
- Do not convert between units by a factor you chose; use Astropy units.

## Typical workflow (folder of files → flux domain)

Prefer attaching a flux column on the lightcurve (keeps units and PhotCal
wiring consistent). Use `PhotCal.mag_to_flux` only when you need a bare
quantity array without mutating the table.

```python
from pathlib import Path
from volightcurve import read_lightcurve, write_lightcurve

for path in Path("data").glob("*"):  # user folder
    if path.suffix.lower() not in {".vot", ".xml", ".dat", ".csv", ".ecsv"}:
        continue
    volc = read_lightcurve(path, filename=path.name)
    # Discover by UCD — do not hard-code "mag" / "flux_error"
    mag_cols = volc.get_mag_colnames()
    flux_cols = volc.get_flux_colnames()
    if mag_cols:
        # calibrations[column] lists every calibration of a column; calibration_of
        # gives the one and raises when there are several (nothing is chosen for you)
        photdm = volc.calibration_of(mag_cols[0])
        if photdm is None or photdm.photcal is None:
            raise RuntimeError(f"{path}: no PhotCal; cannot convert to flux")
        flux_col = volc.add_flux_column_from_mag(mag_cols[0])
    elif not flux_cols:
        raise RuntimeError(f"{path}: no mag or flux column via UCD discovery")
    write_lightcurve(volc, "votable_binary", destination=path.with_suffix(".flux.vot"))
```

## Column discovery (mandatory habit)

After ingest, locate roles with discovery helpers — full notes in
[references/column_discovery.md](references/column_discovery.md):

| Need | Call |
|------|------|
| Time | `volc.get_time_colnames()` |
| Magnitudes | `volc.get_mag_colnames()` |
| Fluxes | `volc.get_flux_colnames()` |
| Mag errors | `volc.get_mag_error_colnames()` |
| Flux errors | `volc.get_flux_error_colnames()` |

These return **lists** filtered by UCD domain. There is no standard IVOA 1:1
error↔value FIELD link yet; if several error columns match, fail or ask —
do not invent pairing.

## Which call for which situation

| Situation | Call |
|-----------|------|
| A file | `read_lightcurve(path, filename=path.name)` |
| Which column is time / mag / flux / error | `volc.get_time_colnames()`, `get_mag_colnames()`, `get_flux_colnames()`, `get_mag_error_colnames()`, `get_flux_error_colnames()` |
| Absolute times | `volc.get_observation_times()` (`Time`), `get_observation_jd()`, `get_observation_mjd()` (float arrays) |
| The folding epoch as JD / MJD | `volc.get_epoch_jd()`, `volc.get_epoch_mjd()` (floats, `None` if not declared), `volc.get_epoch_time()` (`Time`); the period is a duration, read `volc.table.meta["period"]` |
| Is the time description complete | `volc.time_problems()` |
| Flux from magnitudes, or the reverse | `volc.add_flux_column_from_mag(col)` / `add_mag_column_from_flux(col)`; `PhotCal.mag_to_flux` / `flux_to_mag` for a bare array |
| A magnitude column has no error column | `volc.derive_mag_error(col)` (returns a column; the table is not changed) |
| Can it be converted, are the units fine | `volc.conversion_problems(col)`, `volc.check_units()` |
| A table plus an explicit calibration | `assemble_volightcurve(table, timeorigin=..., zp_flux=..., ...)` (explicit calibration arguments) |
| Save the product | `write_lightcurve(volc, format, destination=...)` |
| A VOTable straight from an Astropy table | `write_vo_lightcurve(...)` (low level) |

Everything else the package exports is for advanced use; you do not need it for these.

## Public API (use these)

| Symbol | Role |
|--------|------|
| `read_lightcurve` | First file step |
| `write_lightcurve` | Last file step |
| `assemble_volightcurve` | Table + explicit calibration → `VOLightCurve` |
| `VOLightCurve` | In-memory table + `calibrations` (column → list of `PhotDM`) + TIMESYS |
| `PhotCal` | Conversion façade → nested `ZeroPoint` (Pogson live) |
| `PhotometryFilter` | `filter_id` (PhotDM `identifier`: Filter Profile Service code such as `TESS/TESS.Red`, unique) + `name` (short human label such as `Red`, for file names, titles, plots) |
| `get_*_colnames` / `get_error_colnames` | UCD column discovery (see above) |
| `VOLightCurve.get_observation_times` | Absolute times (`Time`) from the declared time origin and scale |
| `VOLightCurve.get_observation_jd` / `get_observation_mjd` | The same as float arrays (JD or MJD) |

PhotDM shape (simplified): `VOLightCurve.calibrations[col]` (a list) → hub → `PhotCal` →
`PogsonZeroPoint` / stubs. Filter passport:
`photDM:PhotometryFilter.identifier`; human label:
`photDM:PhotometryFilter.name`. Optional free text about a calibration:
`PhotCal.description` ↔ the photcal GROUP's `DESCRIPTION` (never used in
conversion).

## Anti-patterns (do not)

- `astropy.table.Table.read` / raw `votable.parse` as the main ingest path when
  `read_lightcurve` applies.
- Hard-coding `mag` / `phot` / `flux_error` without UCD discovery.
- Inferring `.dat` string vs float columns from cell content; use header
  role rules in [references/io_contract.md](references/io_contract.md) §4b.
- Local magnitude↔flux or SNR→σ_m formulae.
- Building `astropy.time.Time` only to convert JD to MJD or back; use `JD_TO_MJD`.
- Adding a mission time offset (BTJD, BJD-2455197.5, ...) to a time column, or
  adding `timeorigin` by hand instead of `get_observation_times()`.
- Stripping or replacing a column unit so that a conversion succeeds. A flux or magnitude column with a calibration but no unit is reported by `conversion_problems` / `check_units`; ask the user to declare the unit, do not assume one.
- Inventing `FILTER` / ZP metadata the file does not carry, or presenting an interpreted value as declared.
- Putting a display label (`V`, `Red`) into `filter_id`, or a service code into `name`. Store what the source declares in the right field; only `interpretation` guesses (a loose value with `/` is an identifier, a bare label is a name).
- Inventing error↔value column pairing when discovery returns multiple matches.

## When stuck

Ask the user for: file paths/formats, whether photcal exists, target domain
(flux vs mag), and output format. Point them at
[references/basic_workflow.py](references/basic_workflow.py) rather than
inventing a parallel mini-library.
