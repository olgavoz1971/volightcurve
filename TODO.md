# TODO

Open tickets for volightcurve. Newest first.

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
