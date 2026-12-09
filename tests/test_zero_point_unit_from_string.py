"""A zero-point unit given in Python as text accepts the VOUnit quoted form (issue 4).

``PhotCal(zp_flux_unit="'electron'.s**-1")`` parses the text in the generic Astropy
syntax first and, for text with a quoted symbol (VOUnits 1.1, section 2.11), in VOUnit.
Text that parsed before parses the same way; text that parses in neither syntax is
kept verbatim and reported when a conversion is asked for.

The quoted checks run in a fresh process: an unquoted ``electron`` read earlier in the
same process makes Astropy refuse the quoted one (docs/known_issues.md, issue 5).
"""

from __future__ import annotations

import subprocess
import sys
import textwrap

import astropy.units as u
import pytest

from volightcurve import PhotCal
from volightcurve.vo_unit_codec import parse_unit_text

_QUOTED_FROM_STRING = textwrap.dedent(
    """
    import astropy.units as u
    import numpy as np
    from volightcurve import PhotCal

    text = "'electron'.s**-1"
    photcal = PhotCal(zp_flux=1.0, zp_flux_unit=text, zp_mag=25.6237, mag_sys="Vega")
    column = u.Unit(text, format="vounit")
    assert not photcal.zero_point._zp_flux_unit_unparsed
    assert photcal.zero_point._zp_flux_unit_text == text
    assert photcal.conversion_problems(flux_unit=column) == [], photcal.conversion_problems(flux_unit=column)
    mag = photcal.flux_to_mag(np.array([1000.0]) * column)
    assert abs(mag[0].value - (25.6237 - 7.5)) < 1e-9, mag
    print("ok")
    """
)


def test_quoted_zero_point_unit_converts_in_a_fresh_process():
    result = subprocess.run(
        [sys.executable, "-c", _QUOTED_FROM_STRING], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip().endswith("ok")


@pytest.mark.parametrize(
    "text, expected",
    [("Jy", u.Jy), ("count/s", u.count / u.s), ("electron / s", u.electron / u.s)],
)
def test_generic_text_parses_as_before(text, expected):
    assert parse_unit_text(text) == u.Unit(text)
    photcal = PhotCal(zp_flux=1.0, zp_flux_unit=text, zp_mag=25.0, mag_sys="Vega")
    assert photcal.zp_flux.unit == expected
    assert photcal.conversion_problems(flux_unit=expected) == []


@pytest.mark.parametrize("text", ["nonsense %%", "foo/s", "'unclosed"])
def test_unparsable_text_is_kept_and_reported_at_use(text):
    with pytest.raises(ValueError):
        parse_unit_text(text)
    photcal = PhotCal(zp_flux=1.0, zp_flux_unit=text, zp_mag=25.0, mag_sys="Vega")
    assert photcal.zero_point._zp_flux_unit_unparsed
    assert photcal.zero_point._zp_flux_unit_text == text
    assert photcal.conversion_problems(flux_unit=u.Jy) == [
        f"Zero-point flux unit ({text}) is not a valid unit."
    ]
