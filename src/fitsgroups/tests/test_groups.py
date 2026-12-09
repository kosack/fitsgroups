import gc
import io
import re

import numpy as np
import pytest
from astropy.io import fits

import fitsgroups
from fitsgroups import (
    DuplicateHDUError,
    ExternalMember,
    GroupingWarning,
    HDUGroup,
    HDUList,
)


def events(name="EVENTS", n=3, **kwargs):
    col = fits.Column(name="ENERGY", format="E", array=np.arange(n, dtype=float))
    return fits.BinTableHDU.from_columns([col], name=name, **kwargs)


def image(name, value=0.0):
    return fits.ImageHDU(np.full((2, 3), value), name=name)


def test_prompt_example(tmp_path):
    hdulist = HDUList([fits.PrimaryHDU(), HDUGroup(name="Observation")])
    hdulist["Observation"].append(events(name="EVENTS"))
    assert hdulist["Observation"]["Events"].name == "EVENTS"

    path = tmp_path / "obs.fits"
    hdulist.writeto(path)

    # plain astropy sees all HDUs
    with fits.open(path) as f:
        assert [h.name for h in f] == ["PRIMARY", "GROUPING", "EVENTS"]
        assert f[1].header["GRPNAME"] == "Observation"
        assert f[1].header["EXTVER"] == 1
        row = f[1].data[0]
        assert row["MEMBER_XTENSION"] == "BINTABLE"
        assert row["MEMBER_NAME"] == "EVENTS"
        assert row["MEMBER_VERSION"] == 1
        assert row["MEMBER_POSITION"] == 2
        assert f[2].header["GRPID1"] == 1

    # fitsgroups restores the hierarchy
    with fitsgroups.open(path) as f:
        assert len(f) == 2
        group = f["observation"]
        assert isinstance(group, HDUGroup)
        assert group.name == "Observation"
        np.testing.assert_array_equal(group["EVENTS"].data["ENERGY"], [0, 1, 2])


def test_group_container():
    group = HDUGroup(name="G")
    assert len(group) == 0
    assert group  # empty groups are not falsy

    a, b, c = image("A"), image("B"), image("C")
    group.extend([a, c])
    group.insert(1, b)
    assert group.keys() == ["A", "B", "C"]
    assert group[0] is a
    assert group[-1] is c
    assert group["b"] is b
    assert group[("B", 1)] is b
    assert group[1:] == [b, c]
    assert "C" in group
    assert b in group
    assert "D" not in group
    assert list(group) == [a, b, c]

    d = image("D")
    group["B"] = d
    assert group[1] is d
    del group["A"]
    assert group.keys() == ["D", "C"]
    group.remove(c)
    assert group.keys() == ["D"]

    with pytest.raises(KeyError):
        group["missing"]
    with pytest.raises(IndexError):
        group[5]
    with pytest.raises(TypeError):
        group.append("not an HDU")


def test_header_is_grouping_table():
    group = HDUGroup(name="Observation")
    assert group.header["EXTNAME"] == "GROUPING"
    assert group.header["GRPNAME"] == "Observation"
    group.name = "Other"
    assert group.header["GRPNAME"] == "Other"
    assert group.header["EXTNAME"] == "GROUPING"


def test_cycles_forbidden():
    a = HDUGroup(name="A")
    b = HDUGroup(name="B")
    c = HDUGroup(name="C")
    a.append(b)
    b.append(c)
    with pytest.raises(ValueError, match="itself"):
        a.append(a)
    with pytest.raises(ValueError, match="cycle"):
        c.append(a)


def test_nested_roundtrip(tmp_path):
    irfs = HDUGroup(name="IRFS", members=[image("AEFF", 1), image("EDISP", 2)])
    obs1 = HDUGroup(name="OBS1", members=[events(), irfs])
    standalone = image("SKYMAP", 5)
    hdulist = HDUList([fits.PrimaryHDU(), obs1, standalone])

    path = tmp_path / "nested.fits"
    hdulist.writeto(path)

    with fits.open(path) as f:
        names = [h.name for h in f]
        assert names == [
            "PRIMARY",
            "GROUPING",
            "EVENTS",
            "GROUPING",
            "AEFF",
            "EDISP",
            "SKYMAP",
        ]
        assert [f[1].header["EXTVER"], f[3].header["EXTVER"]] == [1, 2]
        assert f[3].header["GRPID1"] == 1
        assert f[4].header["GRPID1"] == 2
        assert "GRPID1" not in f[6].header
        assert list(f[1].data["MEMBER_POSITION"]) == [2, 3]
        assert list(f[1].data["MEMBER_VERSION"]) == [1, 2]

    with fitsgroups.open(path) as f:
        assert [h.name for h in f] == ["PRIMARY", "OBS1", "SKYMAP"]
        assert f["OBS1"]["IRFS"]["EDISP"].data[0, 0] == 2
        assert f["SKYMAP"].data[0, 0] == 5
        assert "IRFS" in f.tree()

        # read -> write -> read keeps the structure and does not duplicate
        # the GRPID keywords
        path2 = tmp_path / "nested2.fits"
        f.writeto(path2)

    with fits.open(path2) as f2:
        assert [h.name for h in f2] == names
        assert "GRPID2" not in f2[4].header

    with fitsgroups.open(path2) as f2:
        assert f2["OBS1"]["IRFS"]["AEFF"].data[0, 0] == 1


def test_read_non_unique_file(tmp_path):
    """Files from other writers may reuse EXTNAME/EXTVER: read by position."""

    def table(position):
        hdu = fits.BinTableHDU.from_columns(
            [
                fits.Column(name="MEMBER_XTENSION", format="8A", array=["BINTABLE"]),
                fits.Column(name="MEMBER_NAME", format="8A", array=["EVENTS"]),
                fits.Column(name="MEMBER_VERSION", format="1J", array=[1]),
                fits.Column(name="MEMBER_POSITION", format="1J", array=[position]),
            ],
        )
        hdu.header["EXTNAME"] = "GROUPING"
        return hdu

    obs1, obs2 = table(2), table(4)
    obs1.header["GRPNAME"] = "OBS1"
    obs2.header["GRPNAME"] = "OBS2"
    path = tmp_path / "obs.fits"
    _write_flat(path, [fits.PrimaryHDU(), obs1, events(n=1), obs2, events(n=2)])

    with fitsgroups.open(path) as f:
        assert len(f["OBS1"]["EVENTS"].data) == 1
        assert len(f["OBS2"]["EVENTS"].data) == 2

        # writing it back is refused until the duplicate is fixed
        with pytest.raises(DuplicateHDUError, match="EVENTS"):
            f.writeto(tmp_path / "out.fits")
        f["OBS2"]["EVENTS"].ver = 2
        f.writeto(tmp_path / "out.fits")


def test_shared_member(tmp_path):
    calib = image("CALIB", 3)
    obs1 = HDUGroup(name="OBS1", members=[events(ver=1), calib])
    obs2 = HDUGroup(name="OBS2", members=[events(ver=2), calib])
    path = tmp_path / "shared.fits"
    HDUList([fits.PrimaryHDU(), obs1, obs2]).writeto(path)

    with fits.open(path) as f:
        assert [h.name for h in f].count("CALIB") == 1
        calib_hdu = f["CALIB"]
        assert calib_hdu.header["GRPID1"] == 1
        assert calib_hdu.header["GRPID2"] == 2

    with fitsgroups.open(path) as f:
        assert f["OBS1"]["CALIB"] is f["OBS2"]["CALIB"]
        assert len(f) == 3


def test_empty_group_roundtrip(tmp_path):
    path = tmp_path / "empty.fits"
    HDUList([fits.PrimaryHDU(), HDUGroup(name="EMPTY")]).writeto(path)
    with fitsgroups.open(path) as f:
        assert len(f["EMPTY"]) == 0


def test_primary_inserted(tmp_path):
    path = tmp_path / "noprimary.fits"
    HDUList([HDUGroup(name="G", members=[image("A")])]).writeto(path)
    with fits.open(path) as f:
        assert isinstance(f[0], fits.PrimaryHDU)
        assert f[1].data["MEMBER_POSITION"][0] == 2


def test_user_keywords_kept(tmp_path):
    group = HDUGroup(name="G")
    group.header["OBS_ID"] = 42
    path = tmp_path / "kw.fits"
    HDUList([fits.PrimaryHDU(), group]).writeto(path)
    with fitsgroups.open(path) as f:
        assert f["G"].header["OBS_ID"] == 42


def _write_flat(path, hdus):
    fits.HDUList(hdus).writeto(path)


def test_position_only_table(tmp_path):
    """Grouping table identifying members only by position (spec example 1)."""
    table = fits.BinTableHDU.from_columns(
        [fits.Column(name="MEMBER_POSITION", format="1J", array=[2, 3])],
    )
    table.header["EXTNAME"] = "GROUPING"
    table.header["EXTVER"] = 3
    path = tmp_path / "pos.fits"
    _write_flat(path, [fits.PrimaryHDU(), table, image("A"), image("B"), image("C")])

    with fitsgroups.open(path) as f:
        assert [h.name for h in f] == ["PRIMARY", "", "C"]
        assert f[1].keys() == ["A", "B"]


def test_reference_only_table_case_insensitive_columns(tmp_path):
    table = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="member_xtension", format="8A", array=["IMAGE"]),
            fits.Column(name="Member_Name", format="8A", array=["B"]),
            fits.Column(name="MEMBER_VERSION", format="1J", array=[2]),
        ],
    )
    table.header["EXTNAME"] = "GROUPING"
    table.header["EXTVER"] = 1
    table.header["GRPNAME"] = "REF"
    b1 = image("B", 1)
    b2 = image("B", 2)
    b2.header["EXTVER"] = 2
    path = tmp_path / "ref.fits"
    _write_flat(path, [fits.PrimaryHDU(), table, b1, b2])

    with fitsgroups.open(path) as f:
        assert f["REF"]["B"].data[0, 0] == 2


def test_wrong_position_falls_back_to_reference(tmp_path):
    """E.g. a 1-based position, as some writers use."""
    table = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="MEMBER_XTENSION", format="8A", array=["IMAGE"]),
            fits.Column(name="MEMBER_NAME", format="8A", array=["A"]),
            fits.Column(name="MEMBER_VERSION", format="1J", array=[1]),
            fits.Column(name="MEMBER_POSITION", format="1J", array=[3]),
        ],
    )
    table.header["EXTNAME"] = "GROUPING"
    table.header["GRPNAME"] = "G"
    path = tmp_path / "wrongpos.fits"
    _write_flat(path, [fits.PrimaryHDU(), table, image("A", 1), image("X", 2)])

    with fitsgroups.open(path) as f:
        assert f["G"]["A"].data[0, 0] == 1
        assert [h.name for h in f] == ["PRIMARY", "G", "X"]


def test_ascii_grouping_table(tmp_path):
    table = fits.TableHDU.from_columns(
        [fits.Column(name="MEMBER_POSITION", format="I3", array=[2])],
    )
    table.header["EXTNAME"] = "GROUPING"
    table.header["GRPNAME"] = "ASCII"
    path = tmp_path / "ascii.fits"
    _write_flat(path, [fits.PrimaryHDU(), table, image("A")])

    with fitsgroups.open(path) as f:
        assert f["ASCII"]["A"].name == "A"
        # rewritten as a binary table
        f.writeto(tmp_path / "ascii2.fits")
    with fits.open(tmp_path / "ascii2.fits") as f:
        assert isinstance(f[1], fits.BinTableHDU)


def test_missing_member_warns(tmp_path):
    table = fits.BinTableHDU.from_columns(
        [fits.Column(name="MEMBER_NAME", format="8A", array=["NOPE"])],
    )
    table.header["EXTNAME"] = "GROUPING"
    table.header["GRPNAME"] = "G"
    path = tmp_path / "missing.fits"
    _write_flat(path, [fits.PrimaryHDU(), table])

    with pytest.warns(GroupingWarning, match="could not be found"):
        f = fitsgroups.open(path)
    with f:
        assert len(f["G"]) == 0


def test_external_member(tmp_path):
    external_path = tmp_path / "data" / "events.fits"
    external_path.parent.mkdir()
    fits.HDUList([fits.PrimaryHDU(), events(n=4)]).writeto(external_path)

    group = HDUGroup(name="G")
    member = group.append_external(
        "data/events.fits",
        extname="EVENTS",
        xtension="BINTABLE",
    )
    assert isinstance(member, ExternalMember)
    assert group.keys() == ["EVENTS"]

    path = tmp_path / "index.fits"
    HDUList([fits.PrimaryHDU(), group]).writeto(path)

    with fits.open(path) as f:
        assert len(f) == 2  # the external HDU is not copied
        row = f[1].data[0]
        assert row["MEMBER_LOCATION"] == "data/events.fits"
        assert row["MEMBER_URI_TYPE"] == "URL"
        assert row["MEMBER_POSITION"] == -1  # null

    with fitsgroups.open(path) as f:
        ext = f["G"].get_member("EVENTS")
        assert isinstance(ext, ExternalMember)
        assert not ext.is_loaded
        assert len(f["G"]["EVENTS"].data) == 4
        assert ext.is_loaded
    assert not ext.is_loaded  # closed with the file


def test_external_member_by_position(tmp_path):
    external_path = tmp_path / "images.fits"
    fits.HDUList([fits.PrimaryHDU(), image("A", 1), image("B", 2)]).writeto(
        external_path,
    )
    group = HDUGroup(name="G")
    group.append_external(f"file://{external_path}", position=2)
    path = tmp_path / "index.fits"
    HDUList([fits.PrimaryHDU(), group]).writeto(path)

    with fitsgroups.open(path) as f:
        assert f["G"][0].data[0, 0] == 2


def test_external_member_needs_identification():
    with pytest.raises(ValueError, match="extname or a position"):
        ExternalMember("foo.fits")


def test_primary_in_group_must_be_first():
    group = HDUGroup(name="G", members=[fits.PrimaryHDU()])
    with pytest.raises(ValueError, match="PrimaryHDU"):
        HDUList([fits.PrimaryHDU(), group]).flatten()


def test_primary_as_group_member(tmp_path):
    primary = fits.PrimaryHDU()
    group = HDUGroup(name="G", members=[primary, image("A")])
    path = tmp_path / "primary.fits"
    HDUList([primary, group]).writeto(path)

    with fits.open(path) as f:
        assert f[1].data["MEMBER_XTENSION"][0] == "PRIMARY"
        assert f[1].data["MEMBER_POSITION"][0] == 0

    with fitsgroups.open(path) as f:
        assert f["G"][0] is f[0]


def test_unsupported_mode(tmp_path):
    path = tmp_path / "f.fits"
    HDUList([fits.PrimaryHDU()]).writeto(path)
    with pytest.raises(ValueError, match="mode"):
        fitsgroups.open(path, mode="update")


def test_plain_astropy_open_unaffected(tmp_path):
    path = tmp_path / "plain.fits"
    HDUList([fits.PrimaryHDU(), HDUGroup(name="G", members=[image("A")])]).writeto(
        path,
    )
    with fits.open(path) as f:
        assert type(f[1]) is fits.BinTableHDU


def test_user_columns_warn(tmp_path):
    table = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="USER_INFO", format="1J", array=[7]),
            fits.Column(name="MEMBER_POSITION", format="1J", array=[2]),
        ],
    )
    table.header["EXTNAME"] = "GROUPING"
    table.header["GRPNAME"] = "G"
    path = tmp_path / "aux.fits"
    _write_flat(path, [fits.PrimaryHDU(), table, image("A")])

    with pytest.warns(GroupingWarning, match="USER_INFO"):
        f = fitsgroups.open(path)
    with f:
        assert f["G"].keys() == ["A"]


def test_plain_astropy_cannot_write_group(tmp_path):
    group = HDUGroup(name="G", members=[image("A")])
    with pytest.raises(TypeError, match="fitsgroups.HDUList"):
        fits.HDUList([fits.PrimaryHDU(), group]).writeto(tmp_path / "bad.fits")


def test_copy_and_info(capsys):
    a = image("A")
    group = HDUGroup(name="G", members=[a])
    group.header["OBS_ID"] = 1
    copied = group.copy()
    assert copied.name == "G"
    assert copied[0] is a
    assert copied.header["OBS_ID"] == 1
    copied.append(image("B"))
    assert len(group) == 1

    HDUList([fits.PrimaryHDU(), group]).info()
    assert "1 members" in capsys.readouterr().out


def test_duplicate_in_group():
    group = HDUGroup(name="G", members=[events()])
    with pytest.raises(DuplicateHDUError, match="EXTNAME='EVENTS' and EXTVER=1"):
        group.append(events())
    with pytest.raises(DuplicateHDUError):
        group.insert(0, events())
    assert len(group) == 1  # unchanged

    # same name with another EXTVER, or another name, is fine
    group.append(events(ver=2))
    group.append(events(name="EVENTS2"))
    # names are case-insensitive, as in astropy
    with pytest.raises(DuplicateHDUError):
        group.append(events(name="events2"))
    # the same object can be added twice (although not recommended)
    group.append(group[0])


def test_duplicate_across_groups():
    obs1 = HDUGroup(name="OBS1", members=[events()])
    obs2 = HDUGroup(name="OBS2")
    hdulist = HDUList([fits.PrimaryHDU(), obs1, obs2])
    with pytest.raises(DuplicateHDUError):
        hdulist["OBS2"].append(events())
    hdulist["OBS2"].append(events(ver=2))


def test_duplicate_in_nested_group():
    sub = HDUGroup(name="SUB")
    obs = HDUGroup(name="OBS", members=[sub])
    hdulist = HDUList([fits.PrimaryHDU(), obs, image("SKY")])
    # SUB only knows about the file through OBS -> HDUList
    with pytest.raises(DuplicateHDUError, match="SKY"):
        sub.append(image("SKY"))
    # the HDUList must be alive for the check, it is only weakly referenced
    assert len(hdulist) == 3


def test_duplicate_shared_subgroup_checks_all_files():
    shared = HDUGroup(name="SHARED")
    a = HDUList([fits.PrimaryHDU(), HDUGroup(name="A", members=[shared]), image("X")])
    b = HDUList([fits.PrimaryHDU(), HDUGroup(name="B", members=[shared]), image("Y")])
    with pytest.raises(DuplicateHDUError, match="X"):
        shared.append(image("X"))
    with pytest.raises(DuplicateHDUError, match="Y"):
        shared.append(image("Y"))
    shared.append(image("Z"))

    # parents are weak references: a discarded HDUList no longer constrains
    del a
    gc.collect()
    shared.append(image("X"))
    with pytest.raises(DuplicateHDUError, match="Y"):
        shared.append(image("Y"))
    assert len(b) == 3


def test_duplicate_hdulist_operations():
    hdulist = HDUList([fits.PrimaryHDU(), HDUGroup(name="G", members=[events()])])
    with pytest.raises(DuplicateHDUError):
        hdulist.append(events())
    with pytest.raises(DuplicateHDUError):
        hdulist.insert(1, events())
    with pytest.raises(DuplicateHDUError):
        hdulist.append(HDUGroup(name="G2", members=[events()]))
    with pytest.raises(DuplicateHDUError):
        HDUList([fits.PrimaryHDU(), events(), HDUGroup(members=[events()])])
    assert len(hdulist) == 2

    # replacing an HDU by one with the same name is fine
    hdulist.append(image("SKY"))
    hdulist["SKY"] = image("SKY", 1)
    assert hdulist["SKY"].data[0, 0] == 1
    with pytest.raises(DuplicateHDUError):
        hdulist["SKY"] = events()


def test_duplicate_group_setitem():
    group = HDUGroup(name="G", members=[events(), image("SKY")])
    group["EVENTS"] = events(n=5)
    assert len(group["EVENTS"].data) == 5
    with pytest.raises(DuplicateHDUError):
        group["EVENTS"] = image("SKY")
    assert group.keys() == ["EVENTS", "SKY"]


def test_removed_group_no_longer_checked():
    hdulist = HDUList([fits.PrimaryHDU(), HDUGroup(name="G"), image("SKY")])
    group = hdulist.pop(1)
    group.append(image("SKY"))

    outer = HDUGroup(name="OUTER", members=[HDUGroup(name="INNER")])
    inner = outer.pop(0)
    outer.append(image("SKY"))
    inner.append(image("SKY"))


def test_duplicate_detected_on_write(tmp_path):
    a = image("A")
    hdulist = HDUList([fits.PrimaryHDU(), HDUGroup(name="G", members=[a, image("B")])])
    a.name = "B"  # renamed after adding
    with pytest.raises(DuplicateHDUError, match="'B'"):
        hdulist.writeto(tmp_path / "dup.fits")


def _info_hierarchy():
    irfs = HDUGroup(name="IRFS", members=[image("AEFF")])
    obs = HDUGroup(name="OBS", members=[events(), irfs])
    obs.append_external("missing.fits", extname="CALIB")
    return HDUList([fits.PrimaryHDU(), obs, image("SKY")])


def test_info_not_recursive_matches_astropy():
    hdus = [fits.PrimaryHDU(), image("SKY"), events()]
    expected, actual = io.StringIO(), io.StringIO()
    fits.HDUList(hdus).info(expected)
    HDUList(hdus).info(actual, recursive=False)
    assert actual.getvalue() == expected.getvalue()
    expected_rows = fits.HDUList(hdus).info(output=False)
    assert HDUList(hdus).info(output=False, recursive=False) == expected_rows


def test_info_recursive():
    hdulist = _info_hierarchy()

    out = io.StringIO()
    hdulist.info(out, recursive=False)
    lines = out.getvalue().splitlines()
    assert len(lines) == 2 + 3  # filename, header, top level only

    # recursive is the default
    out = io.StringIO()
    hdulist.info(out)
    lines = out.getvalue().splitlines()
    numbers = [line.split()[0] for line in lines[2:]]
    assert numbers == ["0", "1", "1.0", "1.1", "1.1.0", "1.2", "2"]
    # members are indented by their depth
    assert "  OBS " in lines[3]
    assert "    EVENTS" in lines[4]
    assert "      AEFF" in lines[6]
    # external members are listed without being opened
    assert "External" in lines[7]
    assert "missing.fits" in lines[7]
    assert not hdulist["OBS"].get_member("CALIB").is_loaded

    rows = hdulist.info(output=False, recursive=True)
    assert [row[0] for row in rows] == numbers
    assert rows[1][1:4] == ("OBS", 1, "HDUGroup")
    assert rows[2][1] == "EVENTS"


def test_info_shows_filename(tmp_path, capsys):
    path = tmp_path / "info.fits"
    _info_hierarchy().writeto(path)
    with fitsgroups.open(path) as f:
        f.info(recursive=True)
    out = capsys.readouterr().out
    assert f"Filename: {path}" in out
    # group IDs from the file are shown
    assert re.search(r"IRFS\s+2\s+HDUGroup", out)
    assert "1.1.0" in out


def test_nested_group_added_after_creation(tmp_path):
    """Sub-group appended to a group that is already in the HDUList."""
    hdulist = HDUList([fits.PrimaryHDU(), HDUGroup("Observation")])
    observation = hdulist["Observation"]
    observation.append(events())
    observation.append(HDUGroup(name="sub"))
    observation["sub"].append(events(name="EV2"))

    path = tmp_path / "nested.fits"
    hdulist.writeto(path)

    with fits.open(path) as f:
        assert [h.name for h in f] == [
            "PRIMARY",
            "GROUPING",
            "EVENTS",
            "GROUPING",
            "EV2",
        ]

    with fitsgroups.open(path) as f:
        assert f["Observation"]["sub"]["EV2"].name == "EV2"


def test_to_table_hdu_positions():
    irf = HDUGroup("IRF", [image("AEFF"), image("PSF")])
    obs = HDUGroup("OBS", [events(), irf])
    hdulist = HDUList([fits.PrimaryHDU(), obs])

    # inside an HDUList, the table is what would be written
    table = obs.to_table_hdu()
    assert table.header["EXTVER"] == 1
    assert list(table.data["MEMBER_POSITION"]) == [2, 3]
    assert list(table.data["MEMBER_VERSION"]) == [1, 2]  # IRF is group 2
    assert list(irf.to_table_hdu().data["MEMBER_POSITION"]) == [4, 5]

    # computing the table has no side effects
    assert "EXTVER" not in irf.header
    assert "GRPID1" not in irf[0].header

    # layout changes are reflected
    hdulist.insert(1, image("SKY"))
    assert list(obs.to_table_hdu().data["MEMBER_POSITION"]) == [3, 4]

    # without an HDUList, positions are unknown
    standalone = HDUGroup("G", [image("A")])
    assert list(standalone.to_table_hdu().data["MEMBER_POSITION"]) == [-1]


def test_to_table_hdu_matches_file(tmp_path):
    irf = HDUGroup("IRF", [image("AEFF")])
    path = tmp_path / "f.fits"
    HDUList([fits.PrimaryHDU(), HDUGroup("OBS", [events(), irf])]).writeto(path)

    with fits.open(path) as raw, fitsgroups.open(path) as f:
        for raw_table, group in [(raw[1], f["OBS"]), (raw[3], f["OBS"]["IRF"])]:
            table = group.to_table_hdu()
            assert table.header["EXTVER"] == raw_table.header["EXTVER"]
            for col in raw_table.columns.names:
                assert list(table.data[col]) == list(raw_table.data[col])


def test_rewrite_with_checksums(tmp_path):
    hdulist = HDUList([fits.PrimaryHDU(), HDUGroup("OBS", [events()])])
    hdulist.writeto(tmp_path / "a.fits", checksum=True)

    for checksum in (False, True):
        out = tmp_path / f"b_{checksum}.fits"
        with fitsgroups.open(tmp_path / "a.fits") as f:
            # the old checksum is not copied to the regenerated table
            assert "CHECKSUM" not in f["OBS"].to_table_hdu().header
            f.writeto(out, checksum=checksum)
        # checksum verification failures would be warnings -> errors here
        with fits.open(out, checksum=True) as f:
            assert ("CHECKSUM" in f[1].header) == checksum
