"""One measurement of a light curve: a value and the columns that belong to it.

Follows our annotation proposal (``lightcurve-annotation``, commit ``8d67746``),
section 3.2 (the ``measure`` GROUP), not an IVOA standard. The rules and their sources
are in ``docs/conventions.md``, section 5.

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
ANCILLARY = "ancillary"  # any other UCD: instr.background, obs.airMass, ... (not a value)

VALUE_ROLES = (FLUX, MAG)
# Roles that belong to another member, found by the second word of their UCD.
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
            ``FLAG``, or ``ANCILLARY`` for any other UCD (proposal 3.2, "ancillary
            quantity"); ``None`` only for an empty UCD.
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
    return ANCILLARY


@dataclass(frozen=True, eq=False)  # one measurement is one object
class Measurement:
    """One measurement: its value (as a flux, a magnitude or both) and its columns.

    Attributes:
        members (dict[str, str]): Column name to its role UCD, in the order given.
        description (str or None): Free text, written as the GROUP's ``DESCRIPTION``.
        group_id (str or None): The ``ID`` of the ``measure`` GROUP it was read from;
            ``None`` when it was not read from a file. Not written: the writer makes
            its own.
    """

    members: dict[str, str] = field(default_factory=dict)
    description: str | None = None
    group_id: str | None = None

    def values(self) -> list[str]:
        """Lists the value members: a flux, a magnitude, or both."""
        return [name for name, ucd in self.members.items() if role_of_ucd(ucd) in VALUE_ROLES]

    def role(self, column: str) -> str | None:
        """Gives the role of a member (``role_of_ucd``); ``None`` when unknown.

        Raises:
            KeyError: When ``column`` is not a member.
        """
        return role_of_ucd(self.members[column])

    def columns(self, role: str) -> list[str]:
        """Lists the members with one role, in the order given."""
        return [name for name, ucd in self.members.items() if role_of_ucd(ucd) == role]

    def owners_of(self, column: str) -> list[str]:
        """Lists the members an error, systematic error or ratio may belong to.

        Proposal 3.2: "An error belongs to the member whose UCD begins with the second
        word of the error's UCD" (``stat.error;phot.flux`` to the ``phot.flux...``
        member, ``stat.error;instr.background`` to the ``instr.background`` member).
        Errors, systematic errors and ratios are never owners.

        Returns:
            list[str]: The matching members; empty when none matches, or when ``column``
                is not an error, systematic error or ratio. More than one means the
                pairing is ambiguous (proposal, open issue 7).
        """
        if self.role(column) not in OF_VALUE_ROLES:
            return []
        words = _words(self.members[column])
        if len(words) < 2:
            return []
        return [
            name
            for name, ucd in self.members.items()
            if role_of_ucd(ucd) not in OF_VALUE_ROLES and _begins_with(_words(ucd)[0], words[1])
        ]

    def owner_of(self, column: str) -> str | None:
        """Gives the one member an error, systematic error or ratio belongs to.

        Returns:
            str or None: The member; ``None`` when there is none or more than one
                (``owners_of`` tells which).
        """
        owners = self.owners_of(column)
        return owners[0] if len(owners) == 1 else None

    def problems(self) -> list[str]:
        """Lists what breaks the rules of a measurement. Never raises.

        Rules (proposal, section 3.2): one value, which may be given both as a flux and
        as a magnitude; every member has a role UCD; at least one time member, and at
        most one time marked ``meta.main``; every error, systematic error and ratio
        belongs to exactly one member, and each member has at most one of each.

        Returns:
            list[str]: One sentence per problem; empty when the measurement is valid.
        """
        problems: list[str] = []
        if not self.members:
            return ["The measurement has no members."]
        for name, ucd in self.members.items():
            if role_of_ucd(ucd) is None:
                problems.append(f"Member {name!r} has no role UCD.")
        values = self.values()
        fluxes, mags = self.columns(FLUX), self.columns(MAG)
        if not values:
            problems.append("The measurement has no value (a phot.flux... or phot.mag... member).")
        elif len(values) > 1 and not (len(values) == 2 and len(fluxes) == 1 and len(mags) == 1):
            problems.append(
                f"The measurement has more than one value: {values}. Only a flux and a "
                "magnitude may be one value given twice."
            )
        if not self.columns(TIME):
            problems.append("The measurement has no time member (time.epoch, time.start or time.end).")
        taken: dict[tuple[str, str], str] = {}
        for role in OF_VALUE_ROLES:
            for name in self.columns(role):
                owners = self.owners_of(name)
                if len(owners) > 1:
                    problems.append(
                        f"Member {name!r} (role UCD {self.members[name]!r}) may belong to "
                        f"several members: {owners}; the pairing is ambiguous."
                    )
                    continue
                if not owners:
                    problems.append(
                        f"Member {name!r} (role UCD {self.members[name]!r}) belongs to no "
                        "member of the measurement: the second word of its UCD must begin "
                        "the UCD of another member."
                    )
                    continue
                value = owners[0]
                if (value, role) in taken:
                    problems.append(
                        f"Member {value!r} has two members of the same role: "
                        f"{taken[(value, role)]!r} and {name!r}."
                    )
                else:
                    taken[(value, role)] = name
        main_times = [name for name in self.columns(TIME) if "meta.main" in _words(self.members[name])[1:]]
        if len(main_times) > 1:
            problems.append(f"More than one time is marked meta.main: {main_times}.")
        return problems
