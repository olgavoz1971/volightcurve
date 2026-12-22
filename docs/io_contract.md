# volightcurve file I/O contract

**PhotCal / PhotDM:** Magnitude↔flux conversion uses the nested PhotDM shape
(``PhotCal`` façade → ``ZeroPoint`` subtype). Application code must call
``PhotCal.mag_to_flux`` / ``flux_to_mag`` (and error helpers), never local
Pogson/asinh formulae. See package README and
``src/volightcurve/photdm.py``.


**Declared versus guessed:** the core reads and writes only what a file declares.
For loose files (``.dat``, CSV, ECSV, VOTables with little metadata) the interpretation
step (``volightcurve.interpretation``) adds guesses: column roles from names or
positions, time origin, period, epoch and filter from comments, a label column. Each
guess is recorded in the table description ("Interpreted from the file, not declared in
it ..."). ``strict=True`` skips it. The rules below that name a guess (name to role,
keyword comments, header selection) describe interpretation, not the core.

Canonical rules for ``read_lightcurve`` / ``write_lightcurve``. Do not invent
alternate formats or nested application schemas.

## 1. Goals

1. Parse and serialise lightcurve products in this package only (no UI types).
2. Preserve photometric and time calibration metadata the product already holds.
3. Do **not** invent private file formats. Non-VO carriers reuse one plain
   keyword vocabulary; VOTable keeps IVOA PhotDM / TIMESYS.

## 2. Formats in scope

| Format id | Metadata carrier |
|-----------|------------------|
| ``votable_binary`` / ``votable_text`` / ``votable`` | TIMESYS, PhotDM GROUP, PARAMs |
| ``ascii.ecsv`` | Flat keys in standard ECSV ``meta:`` YAML |
| ``ascii.commented_header`` (``.dat``) | ``# KEY = value`` comments |
| ``csv`` | ``# KEY = value`` preamble (same vocabulary) |

``ascii.commented_header`` and ``.dat`` share one codec.

## 3. First-class vs description

**First-class** (must round-trip when present): photometric calibration and
time calibration (including fold period / epoch that share the time origin).

**Not first-class on non-VO formats:** timescale, refposition, COOSYS,
facility, instrument, publication id, rich VO descriptions as structured fields.

**Free text:** other ``#`` comment lines are stored as narrative comments and
re-emitted on download. They must not be parsed as calibration keywords.

## 4. Shared keyword vocabulary (non-VO)

Case-insensitive on read. Write using the canonical uppercase names below.
Emit a key **only when the value is present** — never invent zero points or
origins on write.

| Keyword | Meaning |
|---------|---------|
| ``JD0`` | Time origin added to the time column to obtain absolute JD |
| ``EPOCH`` | Reference epoch in the **same units and origin as the time column** |
| ``PERIOD`` | Folding period in days |
| ``MAG0`` | Legacy compact reference magnitude (read alias of ``ZP_MAG``) |
| ``ZP_MAG`` / ``ZP_MAG_UNIT`` | Zero-point magnitude |
| ``ZP_FLUX`` / ``ZP_FLUX_UNIT`` | Zero-point flux (empty / omitted unit ⇒ dimensionless) |
| ``MAG_SYS`` | Magnitude system (e.g. ``Vega``, ``AB``) |
| ``FILTER`` / ``BAND`` | Filter identifier (``BAND`` is a read alias) |
| ``FILTER_NAME`` | Human-readable filter name (optional) |
| ``EFFECTIVE_WAVELENGTH`` / ``EFFECTIVE_WAVELENGTH_UNIT`` | Optional passband location |
| ``SENTINEL`` | Optional. One float per line. Repeat the keyword for a list. Each listed value in a numeric column is missing data (stored as NaN). See §9. |

### Write preference

When rich photcal is present, write the full ZP set plus ``FILTER`` and optional
filter extras. Legacy files with only ``MAG0`` may still be read; incomplete
products must not gain invented ZPs on write.

### ECSV

Use **flat** ``meta:`` entries with the same keyword names. Do not nest a
private ``photcal:`` mapping.

### CSV / ``.dat`` shape

```text
# JD0 = 0
# ZP_MAG = 20.0
# ZP_FLUX = 1.0
# ZP_FLUX_UNIT =
# FILTER = TESS/TESS.Red
# PERIOD = 1.23
# EPOCH = 2459000.25
# SENTINEL = 99.99
# SENTINEL = 99.999
# optional free-text description lines
# jd mag mag_err
2459000.0 12.1 0.01
```

Empty ``ZP_FLUX_UNIT`` means dimensionless on the wire (see ``vo_unit_codec.py``).

## 4b. ``.dat`` column header selection and typing

These rules apply to the shared ``.dat`` / ``ascii.commented_header`` codec
(``read_dat_table``). Do **not** infer string vs float from cell content
(e.g. ``TR`` vs ``00``).

### Header candidates

1. Take every ``#`` comment that is **not** a ``KEY = value`` metadata
   assignment.
2. Split on whitespace. A line is a **header candidate** when its word count
   equals the number of fields in every data row.

### Name → role (by sense)

Classify each header **token** (case-insensitive) into exactly one role:

| Role | Sense (name contains / equals) |
|------|--------------------------------|
| ``error`` | ``err``, ``uncert``, ``sigma``, or the whole name is ``error`` (checked first so ``mag_err`` is error, not mag) |
| ``time`` | ``time``, ``jd``, or ``mjd`` |
| ``mag`` | ``mag`` or ``magnitude``, or the ambiguous name ``phot`` (defaults to magnitude domain) |
| ``flux`` | ``flux`` |
| ``other`` | anything else (e.g. ``Observ``, ``label``, ``sector``, ``flag``, ``site``) |

Substring checks use the lowered token (so ``Rmag`` → mag, ``JDhel2400000+`` →
time, ``flux_error`` → error).

### Choosing the winning header

1. A candidate is **role-canonical** when it has at least two words and
   **every word except the last** has role ``time``, ``mag``, ``flux``, or
   ``error`` (the last word may be any user label name).
2. If any role-canonical candidates exist, the winner is the **last** of those
   (file order).
3. Otherwise the winner is the **last** width-matching candidate.
4. If there is no width-matching candidate: legacy three-column files may use
   positional ``col1``…``col3`` (later promoted); other widths fail ingest.

### Structural check and failback

After the winning header is chosen, classify all column names with the same
role map. The layout is valid only when:

- exactly **one** ``time`` column;
- exactly **one** photometry column that is either ``mag`` **or** ``flux``
  (not both, not neither);
- at most **one** ``error`` column (zero or one).

If that check **fails**:

| Data width | Failback column names |
|------------|------------------------|
| 3 | ``jd``, ``mag``, ``mag_err`` |
| 4 | ``jd``, ``mag``, ``mag_err``, ``label`` |
| otherwise | hard-fail (no silent invent) |

### Cell typing

- Role ``other`` → free-text **string** column (including failback ``label``).
- All other roles → numeric (``float``; token ``nan`` allowed).
- There is **no** closed allowlist of free-text names (``label`` / ``sector`` /
  ``flag`` alone). Any ``other`` column is a string.

## 5. Photometry domain (non-VO)

**No ``DOMAIN=`` keyword.** Domain is carried by **column names** (and by
VOTable unit/UCD on the VO path).

| Domain | Time | Photometry | Error |
|--------|------|------------|-------|
| magnitude | ``jd`` | ``mag`` | ``mag_err`` |
| flux | ``jd`` | ``flux`` | ``flux_err`` |

Do not write ambiguous ``phot`` / ``flux_error`` for these formats.
When several columns share one role, see §8 (``mag-1``, ``mag-2``, …).

### Read

1. Explicit ``mag`` / ``mag_err`` → magnitude.
2. Explicit ``flux`` / ``flux_err`` → flux.
3. Ambiguous cases → default **magnitude**.
4. Never infer domain from ``ZP_*`` alone.
5. ``flux_error`` next to ``phot`` (read as a magnitude) is the magnitude error, when it is
   the only error and ``phot`` the only photometry: see ``conventions.md``, section 4.
6. An error with a bare name (``err``, ``error``, ``sigma``, ...) gets the domain of the
   photometry column, under the same condition.
7. All flux and magnitude columns share one calibration built from the file's keywords,
   and each gets a measurement from the pairing (``conventions.md``, rules 5.8 and 5.8a).
   A VOTable written from it has one ``PHOTCAL`` group and one ``measure`` group per
   value.

## 6. Time-origin contract

1. The time column is relative to an explicit origin (``JD0`` / TIMESYS
   ``@timeorigin``).
2. ``EPOCH`` must use that same origin as the time column in the file.
3. A missing ``JD0`` on a ``.dat`` stays missing; ``time_problems()`` reports it.
   The suggested origin ``0`` lives in ``volightcurve.suggestions`` and is applied
   by nobody. Writers must not invent an origin.

VOTable writing may change **time values** to MJD and record the origin on
TIMESYS (the same sense as ``JD0``). Field **names** and **UCDs** stay as on
the product. See §8.

## 7. Public API

```text
read_lightcurve(source, *, filename | format) -> VOLightCurve
write_lightcurve(volc, format, destination=None, ...) -> bytes
assemble_volightcurve(table, **calibration) -> VOLightCurve
```

Keyword constants: ``io_keywords.py``.

## 8. Export (describe the product; do not re-validate)

**UCD is the source of truth** for column roles. Ingest assigns and promotes
UCDs. Export does **not** add validation: it must not refuse a file because
several time, magnitude, flux, or error columns are present, because photcal
is incomplete, or because names are not a preferred spelling.

**PhotCal:** when ``VOLightCurve.calibrations`` has an entry for a column, write
that calibration with **that** column. Do not drop extra science columns so
that only one photometry column remains.

### VOTable (UCD-capable)

Write the product table **as stored**:

- Keep column **names**.
- Write each column’s **UCD** and unit.
- Do **not** rename fields to ``obs_time`` / ``phot`` / ``flux_error``, and
  do **not** drop columns that are not in that short list.

**Time values:** the writer may convert the time column to MJD and set
TIMESYS ``@timeorigin`` (``JD0`` sense) so absolute JD is recoverable.
``EPOCH`` uses that same origin (§6). The field name and UCD are unchanged.

``write_vo_lightcurve`` must follow this section. The legacy behaviour that
renames columns and keeps only ``obs_time``, ``phot``, ``flux_error``, and
``label`` is **retired**.

### Non-VO (CSV, ``.dat``, ECSV)

These files do not carry per-column UCDs. Export the columns that exist.
Encode **main** roles in column names (from UCDs already on the product):

| Role | One column | Several columns (left to right) |
|------|------------|----------------------------------|
| time | ``jd`` | ``jd-1``, ``jd-2``, … |
| magnitude | ``mag`` | ``mag-1``, ``mag-2``, … |
| flux | ``flux`` | ``flux-1``, ``flux-2``, … |
| magnitude error | ``mag_err`` | ``mag_err-1``, ``mag_err-2``, … |
| flux error | ``flux_err`` | ``flux_err-1``, ``flux_err-2``, … |

Do not drop a column because another column has the same role. Do not invent
UCDs in the file. Other columns keep a stable non-science name (see labels).

### Per-epoch label column

Discovery (for hosts and for choosing which string column is the label).
Export still writes **every** column; this rule only **selects** the label.

1. If any column’s UCD is in the label-role list, take the **leftmost** such
   column. Initial list (extend later): ``meta.code``, ``meta.id``.
2. Otherwise take the **leftmost** column that has **no UCD** (formats without
   UCDs, such as ``.dat`` or CSV, after role promotion). A column with a declared
   UCD that is not in the label-role list (``stat.snr``, ``pos.eq.ra``, ...) says
   what it is, so it is never guessed to be the label.
3. Skip a column that has a different value on almost every row (for example
   ``UT Date``). That is a per-point stamp, not a grouping label.
4. Skip a column that holds an array in each row (VOTable ``arraysize``, for
   example the ``arraysize="*"`` flag columns ``phot_ccd_proc_flags`` and
   ``xp_ccd_info_flags`` of Gaia DR4 epoch photometry, UCD ``meta.code.qual``).
   A label names a group, so it is one value per row.

``list_label_candidates`` returns **every** column that passes rules 1, 3 and
4, in table order, so a host can let the user choose the label (or none). Its
first entry is the one ``get_label_colnames`` returns. It does not apply rule
2: columns without a label-role UCD are not listed.

Matching is a UCD **fragment** (same style as ``find_columns_by_ucd``).
Several label-like columns may exist; only the leftmost is the designated
label. The others are still exported.

**Ingest:** when the label was guessed by rule 2 (the column has no UCD), store
``meta.id`` on it. Do not rename the column. A declared UCD is never overwritten.
Why: since the refactoring of 2026-10-28, ``get_label_colnames`` returns only a
declared label, so the stored ``meta.id`` is what makes the guess visible to a
host; a VOTable export then writes it, and reading that file finds the same label
by rule 1 instead of guessing again. Before 2026-12-14 the UCD was also stored on
a column whose declared UCD was not in the label-role list: a VOTable without a
label column lost the UCD of its first such column (a signal-to-noise column,
``stat.snr;phot.flux``, became ``meta.id`` and the label).

## 9. Ingest cells (do not drop columns)

This package keeps every column it read. Several time, magnitude, flux, or
error columns are allowed. It does **not** choose a single series and delete
the rest. A host that plots one curve (for example ``CurveDash``) may copy
one time column and one photometry column into its own working object. That
copy is outside this package. A file round-trip through ``read_lightcurve`` /
``write_lightcurve`` still has the extra columns. A download from the host’s
single-series object will not.

### Cells

These passes run for **non-VO** ingest (CSV, ``.dat``, ``from_table``),
after roles and UCDs are assigned. They do **not** run on VOTable ingest.
``SENTINEL`` and the ``<`` / ``>`` rule are a non-VO keyword convention.
This package does not invent a VOTable spelling for them.

**VOTable.** Empty ``<TD>`` cells and the text ``NaN`` arrive already
masked from the VOTable reader. A written number such as ``99.99`` stays
that number. There is no second missing-value pass in ``_ingest_votable``.

**Non-VO:**

- A finite float stays a float.
- ``nan`` / ``NaN`` and an empty numeric field become NaN.
- A token with a leading ``<`` or ``>`` (for example ``>16.766``) in an
  otherwise numeric column becomes NaN. It does not fail the file. Text
  columns are unchanged. The host then picks a photometry column that still
  has a finite value.
- If ``SENTINEL`` lines are present, each listed float is replaced with NaN
  in numeric columns. Match with a close comparison (small absolute
  tolerance), not with ``==``. Python equality on floats is exact bitwise
  equality and will miss values that came through a different parse. The
  list is kept on the product and written back when the file format uses
  these keywords. Values not on the list stay numbers (``99.990`` is data
  when it was not declared).
- Incomplete photcal does not fail ingest.
- A photometry column that is entirely NaN does **not** fail ingest while
  another photometry column still has a finite value.
- A table with no finite photometry at all is still a successful read.
  Whether that is usable is the host's working-domain choice, not a
  failure inside this package.

This package does not delete sibling magnitude or flux columns. When a host
builds one series it should prefer a column that has at least one finite
value. If magnitude is all NaN and flux is not, the series uses flux (and
its error, if present). If both still have finite values, the host may keep
its own tie-break.
