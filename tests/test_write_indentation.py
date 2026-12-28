"""Issued VOTables are indented by two spaces per level; no value changes."""

import io
import re

import numpy as np
from astropy.io.votable import parse_single_table
from astropy.table import Column, Table

from volightcurve.lightcurve import write_vo_lightcurve


def test_markup_is_indented_by_two_spaces_and_values_keep_their_spaces():
    table = Table()
    table["time"] = Column(np.arange(2.0), unit="d", description="Time of the observation. " * 6)
    table["time"].info.meta = {"ucd": "time.epoch"}
    table["note"] = Column(["one line", "two\n   lines"])
    buffer = io.BytesIO()
    write_vo_lightcurve(buffer, table, "x", timeorigin=0.0, timescale="TDB", refposition="BARYCENTER",
                        binary=False)
    xml = buffer.getvalue().decode("utf-8")
    depths = [len(m.group(1)) for m in re.finditer(r"^( *)<", xml, re.MULTILINE)]
    assert max(depths) >= 8 and all(depth % 2 == 0 for depth in depths)
    assert "\n   lines</TD>" in xml  # the cell value is not re-indented
    read = parse_single_table(io.BytesIO(buffer.getvalue())).to_table()
    assert list(read["note"]) == ["one line", "two\n   lines"]
    assert " ".join(read["time"].description.split()) == " ".join(table["time"].description.split())
