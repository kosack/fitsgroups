"""HDUList supporting hierarchical groups, and function to open such files."""

from __future__ import annotations

import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from astropy.io import fits

from .group import (
    GROUPING_EXTNAME,
    ExternalMember,
    HDUGroup,
    _member_extname,
    _member_extver,
    _member_xtension,
    _normalize,
    _warn,
    check_unique,
    check_unique_insertion,
    set_group_ids,
)

__all__ = [
    "HDUList",
    "open",
]


class HDUList(fits.HDUList):
    """An `astropy.io.fits.HDUList` whose elements may be `HDUGroup` objects.

    The list only contains the top level of the hierarchy: normal HDUs that
    are not part of any group, and groups that are not part of another group.
    Members of groups are accessed through the groups themselves::

        hdulist["OBSERVATION"]["EVENTS"]

    When written, the hierarchy is flattened into a standard FITS file, in
    which each group is followed by its members, and the grouping tables are
    generated automatically. The file can therefore be read by any FITS
    reader, and `fitsgroups.open` restores the hierarchy.

    Note that writing the list updates the ``GRPIDn`` keywords in the headers
    of the member HDUs, which link each member to the groups it belongs to.
    """

    def __init__(self, hdus=None, file=None, *, _check=True):
        self._flat = None
        self._objects = None
        super().__init__([] if hdus is None else hdus, file=file)
        for hdu in self:
            self._link(hdu)
        if _check:
            check_unique(self.walk())

    # --- mutation, keeping EXTNAME/EXTVER unique in the hierarchy ---

    def _link(self, hdu):
        if isinstance(hdu, HDUGroup):
            hdu._add_parent(self)

    def _unlink(self, hdu):
        if isinstance(hdu, HDUGroup) and not any(h is hdu for h in self):
            hdu._remove_parent(self)

    def append(self, hdu):
        """Append an HDU or group to the top level of the hierarchy.

        Raises
        ------
        DuplicateHDUError
            If another HDU of the hierarchy has the same EXTNAME and EXTVER.
        """
        check_unique_insertion([self], hdu)
        super().append(hdu)
        self._link(hdu)

    def insert(self, index, hdu):
        """Insert an HDU or group before ``index``, see `append`."""
        check_unique_insertion([self], hdu)
        super().insert(index, hdu)
        self._link(hdu)

    def __setitem__(self, key, hdu):
        """Replace the HDU identified by ``key``, see `append`."""
        if not isinstance(hdu, fits.hdu.base._BaseHDU):
            raise TypeError(f"{type(self).__name__} only supports setting single HDUs")
        idx = self._positive_index_of(key)
        old = list.__getitem__(self, idx)
        # check against the list without the replaced HDU
        list.__delitem__(self, idx)
        try:
            check_unique_insertion([self], hdu)
        finally:
            list.insert(self, idx, old)
        super().__setitem__(idx, hdu)
        self._unlink(old)
        self._link(hdu)

    def __delitem__(self, key):
        """Remove the HDU(s) identified by ``key``."""
        removed = list(self)[key] if isinstance(key, slice) else [self[key]]
        super().__delitem__(key)
        for hdu in removed:
            self._unlink(hdu)

    def pop(self, index=-1):
        """Remove and return the HDU identified by ``index``."""
        hdu = super().pop(index)
        self._unlink(hdu)
        return hdu

    # --- hierarchy helpers ---

    def walk(self, include_external: bool = False):
        """Iterate over all HDUs of the hierarchy, depth-first.

        Each HDU is only visited once, even if it is part of several groups.
        """
        seen = set()
        for hdu in self:
            if id(hdu) in seen:
                continue
            seen.add(id(hdu))
            yield hdu
            if isinstance(hdu, HDUGroup):
                for member in hdu.walk(include_external=include_external):
                    if id(member) not in seen:
                        seen.add(id(member))
                        yield member

    def info(self, output=None, recursive: bool = True):
        """Summarize the HDUs in this list, like `astropy.io.fits.HDUList.info`.

        Parameters
        ----------
        output : file-like or bool, optional
            A file-like object to write the output to. If `False`, the
            summary is returned as a list of tuples instead. Writes to
            ``sys.stdout`` by default.
        recursive : bool
            If True (the default), also list the members of all groups,
            indented below their group. If False, only list the top level,
            with the same output as `astropy.io.fits.HDUList.info`. Members are numbered by their path in the
            hierarchy, e.g. ``1.2.0`` is the first member of the third member
            of the HDU with index 1. External members are listed with their
            location, without opening their files.

        Returns
        -------
        list of tuple or None
            If ``output`` is False, one tuple per row: the index (an `int`,
            or a `str` path if ``recursive``), followed by the HDU summary
            (name, version, type, cards, dimensions, format, extra).
        """
        if output is None:
            output = sys.stdout

        rows = []

        def visit(number, depth, hdu):
            rows.append((number, depth, _summary(hdu)))
            if recursive and isinstance(hdu, HDUGroup):
                for i, member in enumerate(hdu._members):
                    visit(f"{number}.{i}", depth + 1, member)

        for idx, hdu in enumerate(self):
            visit(idx if not recursive else str(idx), 0, hdu)

        if not output:
            return [(number, *summary) for number, _, summary in rows]

        names = ["  " * depth + str(summary[0]) for _, depth, summary in rows]
        number_width = max([3, *(len(str(number)) for number, _, _ in rows)])
        name_width = max([10, *(len(name) for name in names)])
        align = "<" if recursive else ">"

        if recursive:
            header = (
                f"{'No.':<{number_width}}  {'Name':<{name_width}}  Ver "
                f"{'Type':11}  Cards   Dimensions   Format"
            )
        else:
            # same as astropy
            header = "No.    Name      Ver    Type      Cards   Dimensions   Format"
        lines = [f"Filename: {self._filename()}", header]
        for (number, _, summary), name in zip(rows, names, strict=True):
            _, ver, type_, cards, dims, format_, extra = summary
            lines.append(
                f"{number:{align}{number_width}}  {name:<{name_width}}  {ver!s:>3} "
                f"{type_:11}  {cards!s:>5}   {dims}   {format_}   {extra}",
            )
        output.write("\n".join(lines))
        output.write("\n")
        output.flush()
        return None

    def _filename(self) -> str:
        file = self._flat._file if self._flat is not None else self._file
        if file is None:
            return "(No file associated with this HDUList)"
        return file.name

    def tree(self) -> str:
        """Return a string representation of the hierarchy."""
        lines = []
        for idx, hdu in enumerate(self):
            if isinstance(hdu, HDUGroup):
                lines.append(f"[{idx}] " + hdu.tree().lstrip())
            else:
                lines.append(f"[{idx}] {hdu.name} ({type(hdu).__name__})")
        return "\n".join(lines)

    def flatten(self) -> fits.HDUList:
        """Return a plain `astropy.io.fits.HDUList` with all HDUs.

        Groups are replaced by their grouping tables, each followed by its
        members (recursively). HDUs that are part of more than one group are
        only included once. Grouping tables are assigned consecutive EXTVER
        values (group IDs), starting at 1, and the ``GRPIDn`` keywords of all
        member HDUs are updated in place.
        """
        flat, positions, group_ids = self._layout()

        for pos, hdu in enumerate(flat[1:], start=1):
            if isinstance(hdu, fits.PrimaryHDU):
                raise ValueError(
                    f"PrimaryHDU {hdu.name!r} would be written at position {pos},"
                    " a PrimaryHDU can only be the first HDU of the file",
                )

        # headers may have been changed after the HDUs were added
        check_unique(flat)

        groups = [hdu for hdu in flat if isinstance(hdu, HDUGroup)]
        for group in groups:
            group.header["EXTVER"] = (
                group_ids[id(group)],
                "The ID number of this group",
            )

        parents = defaultdict(list)
        for group in groups:
            for member in group._members:
                if isinstance(member, ExternalMember):
                    continue
                ids = parents[id(member)]
                if group_ids[id(group)] not in ids:
                    ids.append(group_ids[id(group)])

        result = []
        for hdu in flat:
            set_group_ids(hdu.header, parents.get(id(hdu), []))
            if isinstance(hdu, HDUGroup):
                hdu = hdu._to_table_hdu(positions, group_ids)
            result.append(hdu)

        return fits.HDUList(result)

    def _layout(self) -> tuple[list, dict[int, int], dict[int, int]]:
        """Compute how the hierarchy is laid out in a file, without side effects.

        Returns
        -------
        flat : list
            The HDUs in file order, groups are followed by their members.
        positions : dict
            Mapping of ``id(hdu)`` to the position in the file.
        group_ids : dict
            Mapping of ``id(group)`` to the group ID (EXTVER) of each group.
        """
        flat = []
        positions = {}

        def visit(hdu):
            if id(hdu) in positions:
                return
            positions[id(hdu)] = len(flat)
            flat.append(hdu)
            if isinstance(hdu, HDUGroup):
                for member in hdu._members:
                    if not isinstance(member, ExternalMember):
                        visit(member)

        if len(self) == 0 or not isinstance(self[0], fits.PrimaryHDU):
            visit(fits.PrimaryHDU())
        for hdu in self:
            visit(hdu)

        groups = [hdu for hdu in flat if isinstance(hdu, HDUGroup)]
        group_ids = {id(group): extver for extver, group in enumerate(groups, 1)}
        return flat, positions, group_ids

    # --- I/O ---

    def writeto(
        self, fileobj, output_verify="exception", overwrite=False, checksum=False
    ):
        """Write the flattened hierarchy to a FITS file.

        See `astropy.io.fits.HDUList.writeto` for the parameters, and
        `flatten` for how the hierarchy is stored.
        """
        self.flatten().writeto(
            fileobj,
            output_verify=output_verify,
            overwrite=overwrite,
            checksum=checksum,
        )

    def flush(self, *args, **kwargs):
        """Not supported, write a new file using `writeto` instead."""
        raise NotImplementedError(
            "In-place updates of grouped FITS files are not supported, "
            "use writeto() to write a new file",
        )

    def close(self, *args, **kwargs):
        """Close the underlying file and any opened external member files."""
        for hdu in self.walk():
            if isinstance(hdu, HDUGroup):
                hdu.close_external()
        super().close(*args, **kwargs)
        if self._flat is not None:
            self._flat.close(*args, **kwargs)
            self._flat = None


_MEMBER_COLUMNS = {
    "MEMBER_XTENSION",
    "MEMBER_NAME",
    "MEMBER_VERSION",
    "MEMBER_POSITION",
    "MEMBER_LOCATION",
    "MEMBER_URI_TYPE",
}


def _summary(hdu) -> tuple:
    """Summary of an HDU as in astropy's ``HDUList.info``, padded to 7 fields."""
    if isinstance(hdu, ExternalMember):
        return (hdu.name, hdu.ver, "External", "", hdu.location, "", "")
    summary = hdu._summary()
    default = ("", "", "", 0, (), "", "")
    return summary + default[len(summary) :]


def _hdu_matches(hdu, xtension, extname, extver) -> bool:
    """Check whether ``hdu`` is the member identified by reference."""
    if _normalize(_member_extname(hdu)) != _normalize(extname):
        return False
    if _member_extver(hdu) != extver:
        return False
    # grouping tables are identified by EXTNAME and EXTVER only,
    # since they may be ASCII or binary tables.
    if _normalize(extname) == GROUPING_EXTNAME or not xtension:
        return True
    return _normalize(_member_xtension(hdu)) == _normalize(xtension)


def _locate(flat, xtension=None, extname=None, extver=1, position=None):
    """Find the index of a member HDU in a flat list of HDUs.

    The position is used if it is valid and consistent with the reference
    (XTENSION, EXTNAME, EXTVER) columns, otherwise falls back to a search by
    reference. Returns None if the member cannot be found.
    """
    has_reference = bool(extname)

    if position is not None and 0 <= position < len(flat):
        hdu = flat[position]
        if not has_reference or _hdu_matches(hdu, xtension, extname, extver):
            return position

    if has_reference:
        for idx, hdu in enumerate(flat):
            if _hdu_matches(hdu, xtension, extname, extver):
                return idx
    return None


def _is_grouping_table(hdu) -> bool:
    return isinstance(hdu, fits.BinTableHDU | fits.TableHDU) and (
        _normalize(hdu.header.get("EXTNAME", "")) == GROUPING_EXTNAME
    )


def _is_null(value, null) -> bool:
    if value is None or np.ma.is_masked(value):
        return True
    if null is None or (isinstance(null, str) and not null.strip()):
        return False
    try:
        return int(value) == int(null)
    except (TypeError, ValueError):
        return False


def _read_rows(hdu) -> list[dict]:
    """Read the member rows of a grouping table into dicts.

    Column names are case-insensitive and all columns are optional. Missing
    or null values are returned as None.
    """
    data = hdu.data
    if data is None or len(data) == 0:
        return []
    columns = {col.name.strip().upper(): col for col in hdu.columns}

    def get_str(name, i):
        col = columns.get(name)
        if col is None:
            return None
        value = data[col.name][i]
        if isinstance(value, bytes):
            value = value.decode("ascii", errors="replace")
        value = str(value).strip(" \x00")
        return value or None

    def get_int(name, i):
        col = columns.get(name)
        if col is None:
            return None
        value = data[col.name][i]
        if _is_null(value, col.null):
            return None
        return int(value)

    rows = []
    for i in range(len(data)):
        extver = get_int("MEMBER_VERSION", i)
        rows.append(
            dict(
                xtension=get_str("MEMBER_XTENSION", i),
                extname=get_str("MEMBER_NAME", i),
                extver=1 if extver is None else extver,
                position=get_int("MEMBER_POSITION", i),
                location=get_str("MEMBER_LOCATION", i),
                uri_type=get_str("MEMBER_URI_TYPE", i),
            ),
        )
    return rows


def _same_file(location: str, base_dir: Path | None, own_path: Path | None) -> bool:
    if own_path is None:
        return False
    member = ExternalMember(location, position=0)
    member._base_dir = base_dir
    try:
        return Path(member.path).resolve() == own_path
    except (OSError, ValueError):
        return False


def open(name, mode="readonly", **kwargs) -> HDUList:  # noqa: A001
    """Open a FITS file and restore the hierarchy defined by its grouping tables.

    Parameters
    ----------
    name : str, path-like or file-like
        The file to open, anything accepted by `astropy.io.fits.open`.
    mode : str
        ``"readonly"`` or ``"denywrite"``. In-place updates are not
        supported, use `HDUList.writeto` to write a new file instead.
    **kwargs
        Passed to `astropy.io.fits.open`.

    Returns
    -------
    HDUList
        List containing the top level of the hierarchy: the primary HDU,
        groups that are not members of another group, and HDUs that are not
        members of any group, in file order.
    """
    if mode not in ("readonly", "denywrite"):
        raise ValueError(
            f"Unsupported mode {mode!r}, only 'readonly' and 'denywrite' are "
            "supported. Use writeto() to write a new file.",
        )

    flat = fits.open(name, mode=mode, **kwargs)
    try:
        flat.readall()
        return _build_hierarchy(flat, name)
    except Exception:
        flat.close()
        raise


def _build_hierarchy(flat, name) -> HDUList:
    own_path = None
    base_dir = None
    if isinstance(name, str | os.PathLike) and "://" not in str(name):
        own_path = Path(name).resolve()
        base_dir = own_path.parent

    objects = list(flat)
    group_indices = [i for i, hdu in enumerate(flat) if _is_grouping_table(hdu)]
    for i in group_indices:
        objects[i] = group = HDUGroup(header=flat[i].header)
        if "EXTVER" in flat[i].header:
            # informative only, group IDs are reassigned when writing
            group.header["EXTVER"] = flat[i].header["EXTVER"]

    referenced = set()
    for i in group_indices:
        group = objects[i]
        extra = [
            col.name
            for col in flat[i].columns
            if col.name.strip().upper() not in _MEMBER_COLUMNS
        ]
        if extra:
            _warn(
                f"Grouping table {group.name!r} (HDU {i}) has user-defined columns "
                f"{extra}, they are not kept when the file is written again",
            )
        for row_number, row in enumerate(_read_rows(flat[i]), start=1):
            location = row["location"]
            if location is not None and not _same_file(location, base_dir, own_path):
                member = ExternalMember(
                    location,
                    extname=row["extname"],
                    extver=row["extver"],
                    xtension=row["xtension"],
                    position=row["position"],
                    uri_type=row["uri_type"] or "URL",
                )
                member._base_dir = base_dir
                group._members.append(member)
                continue

            position = _locate(
                flat,
                xtension=row["xtension"],
                extname=row["extname"],
                extver=row["extver"],
                position=row["position"],
            )
            if position is None:
                _warn(
                    f"Member {row_number} of group {group.name!r} (HDU {i}) "
                    f"could not be found in the file: {row}",
                )
                continue
            try:
                # files written by other software may violate uniqueness,
                # it is only enforced when adding HDUs or writing
                group._add(len(group), objects[position], check=False)
            except ValueError as e:
                _warn(f"Ignoring member {row_number} of group {group.name!r}: {e}")
                continue
            referenced.add(position)

    top_level = [objects[0]] + [
        hdu for i, hdu in enumerate(objects) if i > 0 and i not in referenced
    ]
    hdulist = HDUList(top_level, _check=False)
    hdulist._flat = flat
    hdulist._objects = objects
    return hdulist
