"""HDU groups following the FITS Hierarchical Grouping Convention.

See https://fits.gsfc.nasa.gov/registry/grouping.html for the convention.
"""

from __future__ import annotations

import re
import warnings
import weakref
from collections.abc import Iterator
from pathlib import Path
from urllib.parse import unquote, urlparse

import numpy as np
from astropy.io import fits
from astropy.io.fits.hdu.base import _BaseHDU

__all__ = [
    "GROUPING_EXTNAME",
    "DuplicateHDUError",
    "ExternalMember",
    "GroupingWarning",
    "HDUGroup",
]

#: EXTNAME value that identifies a grouping table
GROUPING_EXTNAME = "GROUPING"

#: Null value used for the integer MEMBER_POSITION column.
#: 0 is a valid position (the primary HDU), so it cannot be used as null.
POSITION_NULL = -1

# header keywords that describe the table structure or are managed by this
# package, and thus are not copied from a user-supplied group header
_STRUCTURAL_KEYWORDS = {
    "XTENSION",
    "BITPIX",
    "NAXIS",
    "NAXIS1",
    "NAXIS2",
    "PCOUNT",
    "GCOUNT",
    "TFIELDS",
    "EXTNAME",
    "EXTVER",
    "GRPNAME",
    "THEAP",
    # checksums refer to the old table, astropy creates new ones if requested
    "CHECKSUM",
    "DATASUM",
}
_STRUCTURAL_PATTERN = re.compile(
    r"^T(TYPE|FORM|UNIT|NULL|SCAL|ZERO|DISP|DIM|BCOL)\d+$",
)
_GRPID_PATTERN = re.compile(r"^GRPID(\d+)$")


class GroupingWarning(UserWarning):
    """Issued when a grouping table cannot be fully interpreted."""


class DuplicateHDUError(ValueError):
    """Two different HDUs of the same file have the same EXTNAME and EXTVER.

    The grouping convention identifies members by reference, so the
    combination of EXTNAME and EXTVER must be unique within a file.
    """


def _is_structural(keyword: str) -> bool:
    return keyword in _STRUCTURAL_KEYWORDS or bool(_STRUCTURAL_PATTERN.match(keyword))


def _normalize(name) -> str:
    return str(name).strip().upper()


def _parse_key(key):
    """Split a lookup key into (name, ver), ver being None if not given."""
    if isinstance(key, tuple):
        if len(key) != 2:
            raise KeyError(f"Tuple keys must be (name, ver), got {key!r}")
        return _normalize(key[0]), int(key[1])
    return _normalize(key), None


class ExternalMember:
    """Reference to a group member stored in a different FITS file.

    The referenced HDU is identified by its file ``location`` (a URI or a
    file path, relative paths are interpreted relative to the directory of
    the file containing the grouping table) and either its position in that
    file, or its ``xtension``, ``extname`` and ``extver`` keyword values.

    The file is only opened when the member is accessed through `resolve`
    (or by indexing the `HDUGroup` it belongs to).

    Parameters
    ----------
    location : str
        URI (e.g. ``https://...`` or ``file:///...``) or path of the FITS file
        containing the member.
    extname : str, optional
        EXTNAME of the member HDU (for grouping tables: their GRPNAME is used
        for lookups, but the reference in the file uses EXTNAME='GROUPING').
    extver : int
        EXTVER of the member HDU.
    xtension : str, optional
        XTENSION of the member HDU, ``"PRIMARY"`` for a primary HDU.
    position : int, optional
        Position of the member HDU in its file, the primary HDU being 0.
    uri_type : str
        Type of the URI in ``location``, normally ``"URL"``.
    """

    def __init__(
        self,
        location: str,
        extname: str | None = None,
        extver: int = 1,
        xtension: str | None = None,
        position: int | None = None,
        uri_type: str = "URL",
    ):
        if extname is None and position is None:
            raise ValueError("An external member needs an extname or a position")
        self.location = str(location)
        self.extname = extname
        self.extver = int(extver)
        self.xtension = xtension
        self.position = position
        self.uri_type = uri_type
        self._base_dir: Path | None = None
        self._hdulist = None
        self._hdu = None

    @property
    def name(self) -> str:
        """Name used to look up this member in its group."""
        if self.extname is None:
            return ""
        return self.extname

    @property
    def ver(self) -> int:
        """EXTVER of the referenced HDU."""
        return self.extver

    @property
    def is_loaded(self) -> bool:
        """Whether the external file has already been opened."""
        return self._hdu is not None

    @property
    def path(self) -> str:
        """Local path or URL that is passed to the FITS reader."""
        parsed = urlparse(self.location)
        if parsed.scheme in ("http", "https", "ftp"):
            return self.location
        if parsed.scheme == "file":
            path = Path(unquote(parsed.path))
        else:
            path = Path(self.location)
        if not path.is_absolute() and self._base_dir is not None:
            path = self._base_dir / path
        return str(path)

    def resolve(self):
        """Open the external file (if needed) and return the member HDU."""
        if self._hdu is None:
            # local import to avoid circular imports
            from .hdulist import _locate, open  # noqa: A004

            hdulist = open(self.path)
            try:
                position = _locate(
                    hdulist._flat,
                    xtension=self.xtension,
                    extname=self.extname,
                    extver=self.extver,
                    position=self.position,
                )
            except Exception:
                hdulist.close()
                raise
            if position is None:
                hdulist.close()
                raise KeyError(f"Could not find {self!r}")
            self._hdulist = hdulist
            self._hdu = hdulist._objects[position]
        return self._hdu

    def close(self):
        """Close the external file, if it was opened."""
        if self._hdulist is not None:
            self._hdulist.close()
        self._hdulist = None
        self._hdu = None

    def __repr__(self):
        """Return a short description."""
        ident = (
            f"position={self.position}"
            if self.extname is None
            else f"extname={self.extname!r}, extver={self.extver}"
        )
        return f"ExternalMember({self.location!r}, {ident})"


def _member_xtension(hdu) -> str:
    """XTENSION value as written into the MEMBER_XTENSION column."""
    if isinstance(hdu, ExternalMember):
        return hdu.xtension or ""
    if isinstance(hdu, fits.PrimaryHDU):
        return "PRIMARY"
    if isinstance(hdu, HDUGroup | fits.CompImageHDU):
        return "BINTABLE"
    return str(hdu.header.get("XTENSION", "")).strip()


def _member_extname(hdu) -> str:
    """EXTNAME value as written into the MEMBER_NAME column."""
    if isinstance(hdu, ExternalMember):
        return hdu.extname or ""
    if isinstance(hdu, HDUGroup):
        return GROUPING_EXTNAME
    return str(hdu.header.get("EXTNAME", "")).strip()


def _member_extver(hdu) -> int:
    if isinstance(hdu, ExternalMember):
        return hdu.extver
    return int(hdu.header.get("EXTVER", 1))


class HDUGroup(fits.BinTableHDU):
    """A group of HDUs, stored in a FITS file as a grouping table.

    An `HDUGroup` behaves like a list of HDUs that can also be indexed by name
    (case-insensitive, like `astropy.io.fits.HDUList`), or by a
    ``(name, ver)`` tuple. Members may be any HDU, including other groups,
    or `ExternalMember` references to HDUs in other files.

    In the file, the group is a binary table with ``EXTNAME='GROUPING'``, the
    group name is stored in the ``GRPNAME`` keyword, and each member is a row
    of the table. The table is generated automatically when the containing
    `fitsgroups.HDUList` is written, so it never has to be edited by hand.

    Parameters
    ----------
    name : str, optional
        Name of the group, stored in the ``GRPNAME`` header keyword.
    members : iterable, optional
        Initial members of the group.
    header : astropy.io.fits.Header, optional
        Additional header keywords for the grouping table. Keywords that
        define the table structure or are managed by this class are ignored.
    """

    _default_name = GROUPING_EXTNAME

    def __init__(self, name: str | None = None, members=(), header=None):
        self._members: list = []
        # weak references to the groups / HDULists containing this group,
        # used to check that EXTNAME/EXTVER stay unique within a file
        self._parents: list[weakref.ref] = []
        super().__init__()
        self._header["EXTNAME"] = (GROUPING_EXTNAME, "This table contains a group")

        if header is not None:
            _copy_cards(header, self._header)
            if name is None and "GRPNAME" in header:
                name = header["GRPNAME"]

        if name is not None:
            self.name = name

        for member in members:
            self.append(member)

    # --- name handling: the group name lives in GRPNAME, not EXTNAME ---

    @property
    def name(self) -> str:
        """Name of the group (the ``GRPNAME`` header keyword)."""
        return str(self._header.get("GRPNAME", ""))

    @name.setter
    def name(self, value: str):
        if not isinstance(value, str):
            raise TypeError("'name' attribute must be a string")
        self._header["GRPNAME"] = (value, "Name of this group")

    def copy(self):
        """Return a new group with a copy of the header and the same members."""
        return type(self)(members=self._members, header=self._header.copy())

    def _summary(self):
        name, ver, class_name, ncards, _, _ = super()._summary()
        return (name, ver, class_name, ncards, f"{len(self)} members", "")

    def _writeto(self, *args, **kwargs):
        # astropy would write an empty grouping table and drop all members
        raise TypeError(
            "HDUGroup cannot be written by astropy.io.fits.HDUList, "
            "use fitsgroups.HDUList(...).writeto() instead",
        )

    @classmethod
    def match_header(cls, header):
        """Never match automatically: `fitsgroups.open` creates groups itself."""
        return False

    # --- container protocol ---

    @property
    def members(self) -> list:
        """Copy of the list of members (HDUs or `ExternalMember` objects)."""
        return list(self._members)

    def __len__(self) -> int:
        """Return the number of members."""
        return len(self._members)

    def __bool__(self) -> bool:
        """Return True, an empty group is still a valid HDU."""
        return True

    def __iter__(self) -> Iterator:
        """Iterate over the members, opening external files as needed."""
        for member in self._members:
            yield self._resolve(member)

    def _resolve(self, member):
        if isinstance(member, ExternalMember):
            return member.resolve()
        return member

    def index_of(self, key) -> int:
        """Return the index of the member identified by ``key``.

        Parameters
        ----------
        key : int, str, tuple or HDU
            Index, name (case-insensitive), ``(name, ver)`` tuple, or the
            member object itself.
        """
        if isinstance(key, int | np.integer) and not isinstance(key, bool):
            n = len(self._members)
            idx = int(key)
            if idx < 0:
                idx += n
            if not 0 <= idx < n:
                raise IndexError(f"Group member index {key} out of range")
            return idx

        if isinstance(key, _BaseHDU | ExternalMember):
            for idx, member in enumerate(self._members):
                if member is key or (
                    isinstance(member, ExternalMember) and member._hdu is key
                ):
                    return idx
            raise KeyError(f"{key!r} is not a member of group {self.name!r}")

        if not isinstance(key, str | tuple):
            raise TypeError(
                "Group members are indexed by int, str, (name, ver) or HDU, "
                f"got {type(key).__name__}",
            )

        name, ver = _parse_key(key)
        for idx, member in enumerate(self._members):
            if _normalize(member.name) == name and (ver is None or member.ver == ver):
                return idx
        raise KeyError(f"No member {key!r} in group {self.name!r}")

    def __getitem__(self, key):
        """Return a member HDU by index, name, ``(name, ver)`` or slice."""
        if isinstance(key, slice):
            return [self._resolve(m) for m in self._members[key]]
        return self._resolve(self._members[self.index_of(key)])

    def get_member(self, key):
        """Return a member without opening external files.

        Unlike indexing, `ExternalMember` references are returned as is.
        """
        return self._members[self.index_of(key)]

    def __setitem__(self, key, hdu):
        """Replace the member identified by ``key``, or append if not found."""
        try:
            idx = self.index_of(key)
        except KeyError:
            if isinstance(key, int | np.integer):
                raise
            self.append(hdu)
            return

        old = self._members.pop(idx)
        self._unlink(old)
        try:
            self._add(idx, hdu)
        except Exception:
            self._members.insert(idx, old)
            self._link(old)
            raise

    def __delitem__(self, key):
        """Remove the member identified by ``key``."""
        self.pop(key)

    def __contains__(self, key) -> bool:
        """Return whether ``key`` identifies a member of the group."""
        try:
            self.index_of(key)
        except (KeyError, IndexError, TypeError):
            return False
        return True

    def keys(self) -> list[str]:
        """Names of the members, in order."""
        return [m.name for m in self._members]

    def items(self) -> list[tuple]:
        """``(name, hdu)`` pairs of the members (opens external files)."""
        return [(m.name, self._resolve(m)) for m in self._members]

    def append(self, hdu):
        """Add a member at the end of the group.

        Raises
        ------
        DuplicateHDUError
            If an HDU with the same EXTNAME and EXTVER is already part of the
            hierarchy (and thus of the file) this group belongs to.
        """
        self._add(len(self._members), hdu)

    def insert(self, index: int, hdu):
        """Insert a member before ``index``, see `append`."""
        self._add(index, hdu)

    def extend(self, hdus):
        """Append all HDUs in ``hdus``."""
        for hdu in hdus:
            self.append(hdu)

    def remove(self, key):
        """Remove a member, given by index, name or object."""
        self.pop(key)

    def pop(self, key=-1):
        """Remove and return a member (without resolving external ones)."""
        member = self._members.pop(self.index_of(key))
        self._unlink(member)
        return member

    def _add(self, index: int, hdu, check: bool = True):
        self._check_member(hdu)
        if check:
            check_unique_insertion(self._roots(), hdu)
        self._members.insert(index, hdu)
        self._link(hdu)

    def _link(self, hdu):
        if isinstance(hdu, HDUGroup):
            hdu._add_parent(self)

    def _unlink(self, hdu):
        if isinstance(hdu, HDUGroup) and not any(m is hdu for m in self._members):
            hdu._remove_parent(self)

    def _add_parent(self, container):
        if not any(ref() is container for ref in self._parents):
            self._parents.append(weakref.ref(container))

    def _remove_parent(self, container):
        self._parents = [
            ref for ref in self._parents if ref() is not None and ref() is not container
        ]

    def _roots(self) -> list:
        """Top-level containers (HDULists or groups without parent) of this group."""
        roots = []
        seen = set()
        stack = [self]
        while stack:
            node = stack.pop()
            if id(node) in seen:
                continue
            seen.add(id(node))
            parents = []
            if isinstance(node, HDUGroup):
                parents = [ref() for ref in node._parents if ref() is not None]
            if parents:
                stack.extend(parents)
            else:
                roots.append(node)
        return roots

    def append_external(
        self,
        location: str,
        extname: str | None = None,
        extver: int = 1,
        xtension: str | None = None,
        position: int | None = None,
        uri_type: str = "URL",
    ) -> ExternalMember:
        """Add a reference to an HDU stored in another FITS file.

        Nothing is written to the external file. See `ExternalMember` for the
        meaning of the parameters.

        Returns
        -------
        ExternalMember
            The newly created member reference.
        """
        member = ExternalMember(
            location,
            extname=extname,
            extver=extver,
            xtension=xtension,
            position=position,
            uri_type=uri_type,
        )
        self.append(member)
        return member

    def _check_member(self, hdu):
        if isinstance(hdu, ExternalMember):
            return
        if not isinstance(hdu, _BaseHDU):
            raise TypeError(
                f"Group members must be HDUs or ExternalMember, got {type(hdu)}",
            )
        if hdu is self:
            raise ValueError("A group cannot contain itself")
        if isinstance(hdu, HDUGroup) and self in hdu.walk():
            raise ValueError(
                f"Adding group {hdu.name!r} to {self.name!r} would create a cycle",
            )

    def walk(self, include_external: bool = False) -> Iterator:
        """Iterate depth-first over all (nested) members of this group.

        Each member is only visited once, even if it is part of several
        sub-groups. External members are skipped unless ``include_external``
        is True, in which case their files are opened.
        """
        seen = set()

        def _walk(group):
            for member in group._members:
                if isinstance(member, ExternalMember):
                    if not include_external:
                        continue
                    member = member.resolve()
                if id(member) in seen:
                    continue
                seen.add(id(member))
                yield member
                if isinstance(member, HDUGroup):
                    yield from _walk(member)

        yield from _walk(self)

    def close_external(self):
        """Close all files opened for external members (recursively)."""
        for member in self._members:
            if isinstance(member, ExternalMember):
                member.close()
            elif isinstance(member, HDUGroup):
                member.close_external()

    # --- display ---

    def tree(self, indent: int = 0) -> str:
        """Return a string representation of the group hierarchy."""
        lines = [" " * indent + f"{self.name or '<unnamed>'} (group)"]
        for member in self._members:
            if isinstance(member, HDUGroup):
                lines.append(member.tree(indent + 2))
            elif isinstance(member, ExternalMember):
                lines.append(" " * (indent + 2) + repr(member))
            else:
                lines.append(
                    " " * (indent + 2) + f"{member.name} ({type(member).__name__})",
                )
        return "\n".join(lines)

    def __repr__(self):
        """Return a short description."""
        return f"<HDUGroup {self.name!r} with {len(self)} members>"

    # --- conversion to a grouping table ---

    def to_table_hdu(self) -> fits.BinTableHDU:
        """Build the grouping table describing the current members.

        If the group is part of a `fitsgroups.HDUList`, the table is exactly
        what `fitsgroups.HDUList.writeto` would write for the current state
        of the hierarchy, including member positions and group IDs.

        Otherwise (or if the group is part of several HDULists), positions
        are unknown and MEMBER_POSITION is null (-1), except for external
        members with a known position.

        Returns
        -------
        astropy.io.fits.BinTableHDU
            A plain binary table HDU following the grouping convention.
        """
        # local import to avoid circular imports
        from .hdulist import HDUList

        roots = self._roots()
        if len(roots) == 1 and isinstance(roots[0], HDUList):
            _, positions, group_ids = roots[0]._layout()
        else:
            positions, group_ids = {}, {}
        return self._to_table_hdu(positions, group_ids)

    def _to_table_hdu(
        self,
        positions: dict[int, int],
        group_ids: dict[int, int],
    ) -> fits.BinTableHDU:
        """Build the grouping table for the given file layout.

        Parameters
        ----------
        positions : dict
            Mapping of ``id(hdu)`` to the HDU's position in the output file.
            Members without a known position get a null value.
        group_ids : dict
            Mapping of ``id(group)`` to the group ID (EXTVER) of each group,
            used for this table's EXTVER and the MEMBER_VERSION of sub-groups.
        """
        positions = positions or {}
        xtension, extname, extver_col, position, location, uri_type = (
            [],
            [],
            [],
            [],
            [],
            [],
        )
        for member in self._members:
            xtension.append(_member_xtension(member))
            extname.append(_member_extname(member))
            if isinstance(member, HDUGroup) and id(member) in group_ids:
                extver_col.append(group_ids[id(member)])
            else:
                extver_col.append(_member_extver(member))
            if isinstance(member, ExternalMember):
                pos = member.position
                location.append(member.location)
                uri_type.append(member.uri_type or "URL")
            else:
                pos = positions.get(id(member))
                location.append("")
                uri_type.append("")
            position.append(POSITION_NULL if pos is None else pos)

        def _width(values, minimum):
            return max([minimum, *(len(v) for v in values)])

        columns = [
            fits.Column(
                name="MEMBER_XTENSION",
                format=f"{_width(xtension, 8)}A",
                array=np.array(xtension, dtype=f"U{_width(xtension, 8)}"),
            ),
            fits.Column(
                name="MEMBER_NAME",
                format=f"{_width(extname, 8)}A",
                array=np.array(extname, dtype=f"U{_width(extname, 8)}"),
            ),
            fits.Column(
                name="MEMBER_VERSION",
                format="1J",
                array=np.array(extver_col, dtype=np.int32),
            ),
            fits.Column(
                name="MEMBER_POSITION",
                format="1J",
                null=POSITION_NULL,
                array=np.array(position, dtype=np.int32),
            ),
            fits.Column(
                name="MEMBER_LOCATION",
                format=f"{_width(location, 1)}A",
                array=np.array(location, dtype=f"U{_width(location, 1)}"),
            ),
            fits.Column(
                name="MEMBER_URI_TYPE",
                format="3A",
                array=np.array(uri_type, dtype="U3"),
            ),
        ]
        table = fits.BinTableHDU.from_columns(columns, nrows=len(self._members))
        header = table.header
        header["EXTNAME"] = (GROUPING_EXTNAME, "This table contains a group")
        extver = group_ids.get(id(self), self._header.get("EXTVER"))
        if extver is not None:
            header["EXTVER"] = (extver, "The ID number of this group")
        if self.name:
            header["GRPNAME"] = (self.name, "Name of this group")
        # user keywords and GRPIDn/GRPLCn links to the parent groups
        _copy_cards(self._header, header)
        return table


def set_group_ids(header: fits.Header, group_ids: list[int]):
    """Rewrite the GRPIDn/GRPLCn keywords of a member header.

    Links to groups in the same file (positive GRPIDn) are replaced by
    ``group_ids``, links to groups in other files (negative GRPIDn) are kept
    and renumbered after them.
    """
    external = []
    for keyword in list(header.keys()):
        match = _GRPID_PATTERN.match(keyword)
        if match is None:
            continue
        n = match.group(1)
        value = header[keyword]
        location = header.get(f"GRPLC{n}")
        if isinstance(value, int | np.integer) and value < 0:
            external.append((int(value), location))
        del header[keyword]
        if f"GRPLC{n}" in header:
            del header[f"GRPLC{n}"]

    n = 0
    for n, group_id in enumerate(group_ids, start=1):
        header[f"GRPID{n}"] = (group_id, f"Member of group {group_id}")
    for group_id, location in external:
        n += 1
        header[f"GRPID{n}"] = (group_id, "Member of external group")
        if location is not None:
            header[f"GRPLC{n}"] = location


def _hdu_key(hdu) -> tuple[str, int] | None:
    """(EXTNAME, EXTVER) that must be unique in a file, None if not applicable.

    Grouping tables get unique EXTVERs when written, the primary HDU is
    unique anyway and HDUs without EXTNAME cannot be referenced by name.
    """
    if not isinstance(hdu, _BaseHDU) or isinstance(hdu, fits.PrimaryHDU | HDUGroup):
        return None
    name = _normalize(hdu.header.get("EXTNAME", ""))
    if not name:
        return None
    return name, int(hdu.header.get("EXTVER", 1))


def _duplicate_message(key) -> str:
    name, ver = key
    return (
        f"Another HDU with EXTNAME={name!r} and EXTVER={ver} is already part of "
        "the same file. The grouping convention requires EXTNAME and EXTVER to "
        "be unique within a file, give one of the HDUs a different name or "
        "EXTVER (e.g. hdu.ver = 2)."
    )


def check_unique_insertion(roots, hdu):
    """Check that adding ``hdu`` keeps (EXTNAME, EXTVER) unique.

    Parameters
    ----------
    roots : list
        Top-level containers (`fitsgroups.HDUList` or `HDUGroup`) whose
        content will end up in the same file as ``hdu``.
    hdu : HDU
        HDU (possibly a group with members) about to be added.

    Raises
    ------
    DuplicateHDUError
        If a different HDU with the same EXTNAME and EXTVER exists.
    """
    existing = {}
    for root in roots:
        contents = [root, *root.walk()] if isinstance(root, HDUGroup) else root.walk()
        for other in contents:
            key = _hdu_key(other)
            if key is not None:
                existing.setdefault(key, []).append(other)

    new = [hdu, *hdu.walk()] if isinstance(hdu, HDUGroup) else [hdu]
    for member in new:
        key = _hdu_key(member)
        if key is None:
            continue
        others = existing.setdefault(key, [])
        if any(other is not member for other in others):
            raise DuplicateHDUError(_duplicate_message(key))
        others.append(member)


def check_unique(hdus):
    """Raise `DuplicateHDUError` if two different HDUs share EXTNAME/EXTVER."""
    seen = {}
    for hdu in hdus:
        key = _hdu_key(hdu)
        if key is None:
            continue
        if key in seen and seen[key] is not hdu:
            raise DuplicateHDUError(_duplicate_message(key))
        seen[key] = hdu


def _copy_cards(source: fits.Header, target: fits.Header):
    """Append all non-structural cards of ``source`` to ``target``."""
    for card in source.cards:
        if card.keyword and not _is_structural(card.keyword):
            target.append((card.keyword, card.value, card.comment), end=True)


def _warn(msg):
    warnings.warn(msg, GroupingWarning, stacklevel=3)
