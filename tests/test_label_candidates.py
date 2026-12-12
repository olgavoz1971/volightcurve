"""Every possible label column is listed for the host to offer (I/O contract §8).

``list_label_candidates`` applies rules 1, 3 and 4 and keeps table order; its first
entry is what ``get_label_colnames`` returns. The layout follows Gaia DR4 epoch
photometry: ``source_id`` (``meta.id;meta.main``), ``transit_id`` (``meta.id``, one
value per row), scalar ``meta.code.qual`` flags and an ``arraysize="*"`` flag column.
"""

import io

import numpy as np
from astropy.table import Table

from volightcurve import get_label_colnames, list_label_candidates, read_lightcurve

N_ROWS = 40  # the per-row-stamp check counts distinct values from 30 rows on


def _gaia_like_votable() -> bytes:
    """Builds a VOTable shaped like a Gaia DR4 epoch photometry file."""
    rows = "".join(
        f"<TR><TD>1935008974466198016</TD><TD>{100000 + i}</TD>"
        f"<TD>{2000.0 + i}</TD><TD>{15.0 + 0.01 * i}</TD>"
        f"<TD>{i % 2}</TD><TD>{' '.join('1' for _ in range(i % 3 + 1))}</TD>"
        f"<TD>{(i % 4) * 2}</TD></TR>"
        for i in range(N_ROWS)
    )
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
<RESOURCE type="results">
<TIMESYS ID="ts" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"/>
<TABLE name="t">
<FIELD name="source_id" datatype="long" ucd="meta.id;meta.main"/>
<FIELD name="transit_id" datatype="long" ucd="meta.id"/>
<FIELD name="g_obs_time" datatype="double" unit="d" ucd="time.epoch" ref="ts"/>
<FIELD name="g_mag" datatype="float" unit="mag" ucd="phot.mag;em.opt"/>
<FIELD name="transit_acq_flags" datatype="short" ucd="meta.code.qual"/>
<FIELD name="phot_ccd_proc_flags" datatype="short" arraysize="*" ucd="meta.code.qual"/>
<FIELD name="transit_proc_flags" datatype="short" ucd="meta.code.qual"/>
<DATA><TABLEDATA>{rows}</TABLEDATA></DATA>
</TABLE></RESOURCE></VOTABLE>""".encode()


def test_all_candidates_in_table_order():
    """Per-row ids and array columns are left out; the rest keep table order."""
    volc = read_lightcurve(io.BytesIO(_gaia_like_votable()), format="votable")
    assert list_label_candidates(volc.table) == [
        "source_id",
        "transit_acq_flags",
        "transit_proc_flags",
    ]
    assert volc.list_label_candidates() == list_label_candidates(volc.table)


def test_first_candidate_is_the_default_label():
    """``get_label_colnames`` gives the first candidate, so both agree."""
    volc = read_lightcurve(io.BytesIO(_gaia_like_votable()), format="votable")
    assert get_label_colnames(volc.table) == list_label_candidates(volc.table)[:1]


def test_columns_without_label_ucd_are_not_listed():
    """Rule 2 (the positional guess) is not applied: no label UCD, no candidate."""
    table = Table()
    table["jd"] = np.arange(N_ROWS, dtype=float) + 2459000.0
    table["jd"].info.meta = {"ucd": "time.epoch"}
    table["mag"] = np.full(N_ROWS, 12.0)
    table["mag"].info.meta = {"ucd": "phot.mag"}
    table["band"] = ["V" if i % 2 else "B" for i in range(N_ROWS)]
    assert list_label_candidates(table) == []
