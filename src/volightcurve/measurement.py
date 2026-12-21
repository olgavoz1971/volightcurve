"""One measurement of a light curve: a value and the columns that belong to it.

Follows our annotation proposal, section 3.2 (the ``measure`` GROUP), not an IVOA
standard. The rules and their sources are in ``docs/conventions.md``, section 5.

The role of a member comes from its role UCD, the UCD written on the ``FIELDref``
of the ``measure`` GROUP. It may differ from the UCD of the column itself. UCDs are
compared exactly, as everywhere in this package.
"""

from __future__ import annotations

from dataclasses import dataclass, field

# Roles of the members of a measurement (proposal, section 3.2, table of roles).
FLUX = "flux"  # value, phot.flux...
MAG = "mag"  # value, phot.mag...
ERROR = "error"  # statistical error, stat.error;...
SYS_ERROR = "sys_error"  # systematic error, stat.error.sys;...
SNR = "snr"  # signal-to-noise ratio, stat.snr;...
TIME = "time"  # time.epoch, time.start, time.end
FLAG = "flag"  # quality flag, meta.code.qual

VALUE_ROLES = (FLUX, MAG)
# Roles that belong to one value, found by the second word of their UCD.
OF_VALUE_ROLES = (ERROR, SYS_ERROR, SNR)

_TIME_WORDS = ("time.epoch", "time.start", "time.end")


def _words(ucd: str) -> list[str]:
    return [word.strip() for word in str(ucd or "").split(";") if word.strip()]


def _begins_with(word: str, prefix: str) -> bool:
    """Tells whether a UCD word is ``prefix`` or a narrower word below it."""
    return word == prefix or word.startswith(prefix + ".")


def role_of_ucd(ucd: str) -> str | None:
    """Gives the role of a member of a measurement from its role UCD.

    Args:
        ucd (str): Role UCD, words separated by ``;``.

    Returns:
        str or None: ``FLUX``, ``MAG``, ``ERROR``, ``SYS_ERROR``, ``SNR``, ``TIME``,
            ``FLAG``; ``None`` when the first word is not in the table of roles.
    """
    words = _words(ucd)
    if not words:
        return None
    first = words[0]
    if _begins_with(first, "phot.flux"):
        return FLUX
    if _begins_with(first, "phot.mag"):
        return MAG
    if first == "stat.error.sys":
        return SYS_ERROR
    if first == "stat.error":
        return ERROR
    if first == "stat.snr":
        return SNR
    if first in _TIME_WORDS:
        return TIME
    if first == "meta.code.qual":
        return FLAG
    return None


@dataclass(frozen=True)
class Measurement:
    """One measurement: its value (as a flux, a magnitude or both) and its columns.

    Attributes:
        members (dict[str, str]): Column name to its role UCD, in the order given.
        description (str or None): Free text, written as the GROUP's ``DESCRIPTION``.
    """

    members: dict[str, str] = field(default_factory=dict)
    description: str | None = None

    def role(self, column: str) -> str | None:
        """Gives the role of a member (``role_of_ucd``); ``None`` when unknown.

        Raises:
            KeyError: When ``column`` is not a member.
        """
        return role_of_ucd(self.members[column])

    def columns(self, role: str) -> list[str]:
        """Lists the members with one role, in the order given."""
        return [name for name, ucd in self.members.items() if role_of_ucd(ucd) == role]

    def value_of(self, column: str) -> str | None:
        """Gives the value member an error, systematic error or ratio belongs to.

        The value is the member whose role UCD begins with the second word of the
        member's role UCD (``stat.error;phot.flux`` belongs to the ``phot.flux...``
        value).

        Returns:
            str or None: The value column; ``None`` when no value matches, or when
                ``column`` is not an error, systematic error or ratio.
        """
        if self.role(column) not in OF_VALUE_ROLES:
            return None
        words = _words(self.members[column])
        if len(words) < 2:
            return None
        for name in self.columns(FLUX) + self.columns(MAG):
            if _begins_with(_words(self.members[name])[0], words[1]):
                return name
        return None

    def problems(self) -> list[str]:
        """Lists what breaks the rules of a measurement. Never raises.

        Rules (proposal, section 3.2): at least one value; at most one flux and one
        magnitude; every member has a known role; every error, systematic error and
        ratio belongs to a value, and each value has at most one of each; at most one
        time is marked ``meta.main``.

        Returns:
            list[str]: One sentence per problem; empty when the measurement is valid.
        """
        problems: list[str] = []
        if not self.members:
            return ["The measurement has no members."]
        for name, ucd in self.members.items():
            if role_of_ucd(ucd) is None:
                problems.append(
                    f"Member {name!r} has the role UCD {ucd!r}, which is not a role of a "
                    "measurement (value, error, systematic error, signal-to-noise ratio, "
                    "time, quality flag)."
                )
        fluxes, mags = self.columns(FLUX), self.columns(MAG)
        if not fluxes and not mags:
            problems.append("The measurement has no value (no phot.flux or phot.mag member).")
        for kind, values in (("flux", fluxes), ("magnitude", mags)):
            if len(values) > 1:
                problems.append(f"The measurement has more than one {kind} value: {values}.")
        taken: dict[tuple[str, str], str] = {}
        for role in OF_VALUE_ROLES:
            for name in self.columns(role):
                value = self.value_of(name)
                if value is None:
                    problems.append(
                        f"Member {name!r} (role UCD {self.members[name]!r}) belongs to no "
                        "value of the measurement: the second word of its UCD must begin "
                        "the UCD of a value."
                    )
                    continue
                if (value, role) in taken:
                    problems.append(
                        f"Value {value!r} has two members of the same role: "
                        f"{taken[(value, role)]!r} and {name!r}."
                    )
                else:
                    taken[(value, role)] = name
        main_times = [name for name in self.columns(TIME) if "meta.main" in _words(self.members[name])[1:]]
        if len(main_times) > 1:
            problems.append(f"More than one time is marked meta.main: {main_times}.")
        return problems
