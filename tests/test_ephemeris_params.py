"""Tests for adding an ephemeris to a VOTable of an archive."""

from __future__ import annotations

import io

from astropy.io.votable import parse

from volightcurve import add_ephemeris_params

ARCHIVE = b"""<?xml version="1.0" encoding="utf-8"?>
<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
 <RESOURCE type="results">
  <TIMESYS ID="ts" refposition="TOPOCENTER" timeorigin="2400000.5" timescale="UTC"/>
  <TABLE name="lc">
   <DESCRIPTION>Archive table</DESCRIPTION>
   <FIELD datatype="double" name="mjd" ref="ts" ucd="time.epoch" unit="d"/>
   <FIELD datatype="double" name="mag" ucd="phot.mag" unit="mag"/>
   <DATA><TABLEDATA><TR><TD>59999.5</TD><TD>12.0</TD></TR></TABLEDATA></DATA>
  </TABLE>
 </RESOURCE>
</VOTABLE>
"""


def test_epoch_is_written_exactly_in_the_table_time_and_nothing_else_changes():
    """The origin is subtracted without float noise, and the archive bytes stay as they were."""
    out = add_ephemeris_params(
        ARCHIVE, period_days=0.4, epoch_jd=2460000.123, period_note="From VSX.", epoch_note="From VSX."
    )
    params = {p.name: p for p in parse(io.BytesIO(out)).get_first_table().params}
    assert params["period"].value == 0.4
    assert params["epoch"].value == 59999.623
    assert b'value="59999.623"' in out and params["epoch"].ref == "ts"
    assert "in the time system of the table. From VSX." in params["epoch"].description
    start = out.index(b"<PARAM")
    end = out.rindex(b"</PARAM>") + len(b"</PARAM>\n   ")
    assert out[:start] + out[end:] == ARCHIVE


def test_without_timesys_the_full_julian_date_is_written_and_said():
    """No TIMESYS: the epoch stays a full JD, the description says so; a used name gets _added."""
    archive = ARCHIVE.replace(b' ref="ts"', b"").replace(
        b"<FIELD datatype=\"double\" name=\"mjd\"",
        b"<PARAM datatype=\"double\" name=\"period\" value=\"1.0\"/>\n   <FIELD datatype=\"double\" name=\"mjd\"",
    )
    out = add_ephemeris_params(archive, period_days=0.4, epoch_jd=2460000.123)
    params = {p.name: p for p in parse(io.BytesIO(out)).get_first_table().params}
    assert params["period"].value == 1.0 and params["period_added"].value == 0.4
    assert params["epoch"].value == 2460000.123
    assert "Full Julian Date" in params["epoch"].description


def test_unconverted_epoch_has_no_ref_and_no_float_noise():
    """A catalogue epoch only shifted to the table origin claims no TIMESYS; JD - origin is exact."""
    from volightcurve.time_reference import absolute_jd_to_time_offset

    assert absolute_jd_to_time_offset(2460000.123, 2400000.5) == 59999.623
    out = add_ephemeris_params(ARCHIVE, epoch_jd=2460000.123, epoch_note="From VSX.", epoch_converted=False)
    param = parse(io.BytesIO(out), verify="ignore").get_first_table().get_field_by_id_or_name("epoch")
    assert param.value == 59999.623 and param.ref is None
    assert "not converted" in param.description
