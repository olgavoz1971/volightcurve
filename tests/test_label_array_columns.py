"""Columns holding an array per row are never the label column (I/O contract §8, rule 4).

Gaia DR4 epoch photometry from the archive has ``arraysize="*"`` flag columns with UCD
``meta.code.qual`` (``phot_ccd_proc_flags``, ``xp_ccd_info_flags``). Reading such a file
failed with ``TypeError: unhashable type: 'MaskedArray'`` on tables of 30 rows or more.
"""

import io

import numpy as np
from astropy.table import Table

from volightcurve import get_label_colnames, read_lightcurve
from volightcurve.interpretation import guess_label_colnames

N_ROWS = 40  # the per-row-stamp check counts distinct values from 30 rows on


def _votable(label_field: str, label_cells) -> bytes:
    """Builds a small VOTable: time, magnitude, one array column, one more column."""
    rows = "".join(
        f"<TR><TD>{2459000.0 + i}</TD><TD>{12.0 + 0.01 * i}</TD>"
        f"<TD>{' '.join(str(v) for v in range(i % 4 + 1))}</TD><TD>{label_cells[i]}</TD></TR>"
        for i in range(N_ROWS)
    )
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
<RESOURCE type="results">
<TIMESYS ID="ts" timeorigin="0" timescale="TCB" refposition="BARYCENTER"/>
<TABLE name="t">
<FIELD name="obs_time" datatype="double" unit="d" ucd="time.epoch" ref="ts"/>
<FIELD name="mag" datatype="float" unit="mag" ucd="phot.mag"/>
<FIELD name="ccd_flags" datatype="int" arraysize="*" ucd="meta.code.qual"/>
{label_field}
<DATA><TABLEDATA>{rows}</TABLEDATA></DATA>
</TABLE></RESOURCE></VOTABLE>""".encode()


def test_variable_length_array_column_is_not_the_label():
    """The array column comes first but the scalar ``meta.code`` column is the label."""
    payload = _votable(
        '<FIELD name="band" datatype="char" arraysize="*" ucd="meta.code"/>',
        ["G" if i % 2 else "BP" for i in range(N_ROWS)],
    )
    volc = read_lightcurve(io.BytesIO(payload), format="votable")
    assert volc.table["ccd_flags"].dtype == object
    assert get_label_colnames(volc.table) == ["band"]


def test_only_array_columns_give_no_declared_label():
    """With no scalar label column, nothing declared is found; reading does not fail."""
    payload = _votable(
        '<FIELD name="extra" datatype="int"/>', [i % 3 for i in range(N_ROWS)]
    )
    volc = read_lightcurve(io.BytesIO(payload), format="votable")
    assert "ccd_flags" not in get_label_colnames(volc.table)
    assert guess_label_colnames(volc.table) != ["ccd_flags"]


def test_positional_guess_skips_array_columns():
    """Without UCDs the guess takes the leftmost scalar non-photometry column."""
    table = Table()
    table["jd"] = np.arange(N_ROWS, dtype=float) + 2459000.0
    table["jd"].info.meta = {"ucd": "time.epoch"}
    table["flags"] = np.empty(N_ROWS, dtype=object)
    for i in range(N_ROWS):
        table["flags"][i] = np.arange(i % 3 + 1)
    table["fixed"] = np.zeros((N_ROWS, 3))
    table["group"] = ["a" if i % 2 else "b" for i in range(N_ROWS)]
    assert guess_label_colnames(table) == ["group"]
