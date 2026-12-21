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
