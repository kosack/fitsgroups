User Guide
==========

.. currentmodule:: fitsgroups

This guide shows how to build, write, read and inspect hierarchical FITS
files with `fitsgroups`. All examples use the following imports:

.. code-block:: python

    import numpy as np
    from astropy.io import fits

    import fitsgroups
    from fitsgroups import HDUGroup, HDUList


Creating groups
---------------

An `HDUGroup` is created with a name and, optionally, a list of members.
It is a normal HDU, so it can be put in a `fitsgroups.HDUList` together with
other HDUs:

.. code-block:: python

    events = fits.BinTableHDU.from_columns(
        [fits.Column(name="ENERGY", format="E", array=[0.1, 0.5, 2.0])],
        name="EVENTS",
    )

    hdulist = HDUList([fits.PrimaryHDU(), HDUGroup(name="Observation")])
    hdulist["Observation"].append(events)

Members can be any HDU, including other groups, so groups can be nested to
any depth:

.. code-block:: python

    irfs = HDUGroup(name="IRFs", members=[fits.ImageHDU(np.ones((3, 2)), name="AEFF")])
    hdulist["Observation"].append(irfs)

    hdulist["Observation"]["IRFs"].append(fits.ImageHDU(np.zeros((3, 4)), name="EDISP"))

Use `fitsgroups.HDUList`, not `astropy.io.fits.HDUList`: only the former knows
how to write the members of groups. Trying to write a group with a plain
astropy `~astropy.io.fits.HDUList` raises a `TypeError`.


Accessing members
-----------------

Groups behave like lists of HDUs that can also be indexed by name, exactly
like `astropy.io.fits.HDUList`. Names are case-insensitive, and a
``(name, ver)`` tuple selects a specific EXTVER:

.. code-block:: python

    group = hdulist["Observation"]

    group["EVENTS"]           # by name
    group["events"]           # names are case-insensitive
    group[("EVENTS", 1)]      # by name and EXTVER
    group[0]                  # by index (the row of the grouping table)
    group["IRFs"]["AEFF"]     # nested groups

    len(group)                # number of members
    "EVENTS" in group         # membership test by name ...
    events in group           # ... or by object
    group.keys()              # ['EVENTS', 'IRFs']

    for hdu in group:         # iterate over the members
        print(hdu.name)

The usual list methods are available to modify a group: `~HDUGroup.append`,
`~HDUGroup.insert`, `~HDUGroup.extend`, `~HDUGroup.remove`, `~HDUGroup.pop`,
item assignment and ``del``. The grouping table is generated automatically
when the file is written, so it never needs to be edited by hand.

The name of a group is stored in the ``GRPNAME`` header keyword (``EXTNAME``
is always ``'GROUPING'``, as required by the convention), and is available as
``group.name``.


Unique names
------------

The grouping convention requires the combination of EXTNAME and EXTVER to be
unique within a file, because members are identified by these values. A
`DuplicateHDUError` is raised when adding an HDU that would break this rule,
even if the other HDU is in a different group of the same file:

.. code-block:: python

    obs1 = HDUGroup(name="OBS1", members=[fits.BinTableHDU(name="EVENTS")])
    obs2 = HDUGroup(name="OBS2")
    runs = HDUList([fits.PrimaryHDU(), obs1, obs2])

    try:
        runs["OBS2"].append(fits.BinTableHDU(name="EVENTS"))
    except fitsgroups.DuplicateHDUError as e:
        print(e)

    # use a different EXTVER instead
    runs["OBS2"].append(fits.BinTableHDU(name="EVENTS", ver=2))

The check is done again when writing, to catch headers that were modified
after an HDU was added. HDUs without EXTNAME, the primary HDU and the grouping
tables themselves are exempt.


Shared members
--------------

The same HDU object may be a member of several groups, e.g. calibration data
shared by several observations. It is written to the file only once, and both
grouping tables point to it:

.. code-block:: python

    calib = fits.ImageHDU(np.ones(10), name="CALIB")
    shared = HDUList(
        [
            fits.PrimaryHDU(),
            HDUGroup(name="OBS1", members=[fits.BinTableHDU(name="EVENTS", ver=1), calib]),
            HDUGroup(name="OBS2", members=[fits.BinTableHDU(name="EVENTS", ver=2), calib]),
        ],
    )

When the file is read back, ``f["OBS1"]["CALIB"] is f["OBS2"]["CALIB"]``.


Members in other files
----------------------

Groups can reference HDUs stored in other FITS files with
`~HDUGroup.append_external`. Only a reference is stored in the grouping table,
the external file is not modified. The member is identified by EXTNAME (and
optionally EXTVER and XTENSION) or by its position in the file:

.. code-block:: python

    index = HDUGroup(name="INDEX")
    index.append_external("calibration.fits", extname="CALIB", xtension="IMAGE")
    index.append_external("https://example.org/data/run42.fits", position=1)

Relative paths are interpreted relative to the directory of the file
containing the grouping table. The external file is only opened when the
member is accessed, and closed together with the `HDUList`. To get the
reference itself without opening the file, use `~HDUGroup.get_member`, which
returns an `ExternalMember`.


Writing files
-------------

`HDUList.writeto` takes the same arguments as
`astropy.io.fits.HDUList.writeto`:

.. code-block:: python

    hdulist.writeto("observation.fits", overwrite=True)

The hierarchy is flattened into a standard FITS file, in which every grouping
table is followed by its members. Any FITS reader can open it:

.. code-block:: python

    fits.info("observation.fits")

.. code-block:: text

    Filename: observation.fits
    No.    Name      Ver    Type      Cards   Dimensions   Format
      0  PRIMARY       1 PrimaryHDU       4   ()
      1  GROUPING      1 BinTableHDU     24   2R x 6C   [8A, 8A, 1J, 1J, 1A, 3A]
      2  EVENTS        1 BinTableHDU     12   3R x 1C   [E]
      3  GROUPING      2 BinTableHDU     25   2R x 6C   [8A, 8A, 1J, 1J, 1A, 3A]
      4  AEFF          1 ImageHDU         9   (2, 3)   float64
      5  EDISP         1 ImageHDU         9   (4, 3)   float64

Writing also adds ``GRPIDn`` keywords to the headers of the member HDUs,
pointing back to the groups they belong to. Note that this modifies the
headers of your HDU objects in place.

`HDUList.flatten` returns the flattened `astropy.io.fits.HDUList` without
writing it. To look at the grouping table of a single group, use
`HDUGroup.to_table_hdu`, which returns the table as it would be written for
the current state of the hierarchy, including the member positions:

.. code-block:: python

    from astropy.table import Table

    Table(hdulist["Observation"].to_table_hdu().data)


Reading files
-------------

`fitsgroups.open` works like `astropy.io.fits.open`, but returns an
`HDUList` that contains only the top level of the hierarchy. Groups are
returned as `HDUGroup` objects that give access to their members:

.. code-block:: python

    with fitsgroups.open("observation.fits") as f:
        aeff = f["Observation"]["IRFs"]["AEFF"].data

The grouping tables are interpreted following the convention, so files
written by other software (e.g. CFITSIO) can be read as well, including
grouping tables stored as ASCII tables, tables that identify members only by
position or only by reference, and tables with columns in any order.

Files can only be opened read-only. To modify a file, open it, change the
hierarchy and write it to a new file with `HDUList.writeto`.


Inspecting the hierarchy
------------------------

`HDUList.info` summarizes the HDUs like its astropy counterpart, but also
lists the members of all groups, indented and numbered by their path in the
hierarchy (``1.1.0`` is the first member of the second member of HDU 1):

.. code-block:: python

    with fitsgroups.open("observation.fits") as f:
        f.info()

.. code-block:: text

    Filename: observation.fits
    No.    Name         Ver Type         Cards   Dimensions   Format
    0      PRIMARY        1 PrimaryHDU       4   ()
    1      Observation    1 HDUGroup        11   2 members
    1.0      EVENTS       1 BinTableHDU     12   3R x 1C   [E]
    1.1      IRFs         2 HDUGroup        12   2 members
    1.1.0      AEFF       1 ImageHDU         9   (2, 3)   float64
    1.1.1      EDISP      1 ImageHDU         9   (4, 3)   float64

Use ``info(recursive=False)`` to list only the top level, with the same
output as `astropy.io.fits.HDUList.info`.

`HDUList.walk` and `HDUGroup.walk` iterate over all HDUs of the hierarchy,
depth-first, visiting shared members only once.
