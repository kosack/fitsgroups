Overview
========

.. currentmodule:: fitsgroups

FITS files can hold many HDUs (header-data units), but the standard has no way
to say how they relate to each other: an observation may consist of an event
list, several instrument response functions and some calibration data, but
in the file they are just a flat list of extensions.

The `FITS Hierarchical Grouping Convention
<https://fits.gsfc.nasa.gov/registry/grouping.html>`_ (Jennings, Pence, Folk &
Schlesinger) solves this with *grouping tables*: special FITS tables that list
the members of a group, one member per row. Since a grouping table is itself
an HDU, groups can contain other groups, forming a hierarchy. Members can be
stored in the same file as the grouping table or in other files.

`fitsgroups` implements this convention on top of `astropy.io.fits`, hiding
the grouping tables behind a container API:

- `HDUGroup` represents a group. It behaves like a list of HDUs that can be
  indexed by name, similar to `astropy.io.fits.HDUList`.
- `HDUList` is an `astropy.io.fits.HDUList` that contains the top level of the
  hierarchy, i.e. HDUs and groups that are not part of another group.
- `fitsgroups.open` reads a FITS file and restores the hierarchy from its
  grouping tables.

Files written with `fitsgroups` are standard FITS files that can be read with
any FITS library, which will simply see all HDUs, including the grouping
tables, as a flat list.


File layout
-----------

When an `HDUList` is written, the hierarchy is flattened depth-first: each
grouping table is followed by its members, and HDUs that are part of several
groups are written only once. For example, this hierarchy::

    PRIMARY
    Observation (group)
      EVENTS
      IRFs (group)
        AEFF
        EDISP

is written as::

    0  PRIMARY
    1  GROUPING   (EXTVER=1, GRPNAME='Observation')
    2  EVENTS     (GRPID1=1)
    3  GROUPING   (EXTVER=2, GRPNAME='IRFs', GRPID1=1)
    4  AEFF       (GRPID1=2)
    5  EDISP      (GRPID1=2)


Grouping tables
---------------

Each group is stored as a binary table with the following header keywords:

``EXTNAME = 'GROUPING'``
    Identifies the table as a grouping table (required by the convention).
``EXTVER``
    The group ID, unique among the grouping tables of a file. Assigned
    automatically (1, 2, 3, ...) when writing.
``GRPNAME``
    The name of the group, available as `HDUGroup.name`.

Each row describes one member, with the following columns:

=================== ===========================================================
Column              Content
=================== ===========================================================
``MEMBER_XTENSION`` ``XTENSION`` of the member, ``PRIMARY`` for a primary HDU
``MEMBER_NAME``     ``EXTNAME`` of the member
``MEMBER_VERSION``  ``EXTVER`` of the member
``MEMBER_POSITION`` position of the member in its file, the primary HDU being
                    0 (null value: -1)
``MEMBER_LOCATION`` URI or path of the file containing the member, empty if it
                    is in the same file as the grouping table
``MEMBER_URI_TYPE`` type of the URI in ``MEMBER_LOCATION``, normally ``URL``
=================== ===========================================================

Additional header keywords of an `HDUGroup` (e.g. an observation ID) are
written to the header of its grouping table.


Member identification
---------------------

The convention allows identifying members *by position* in the file or *by
reference*, using the values of their ``XTENSION``, ``EXTNAME`` and ``EXTVER``
keywords. `fitsgroups` always writes both.

When reading, the position is used if it points to an HDU matching the
reference columns; otherwise the member is searched by reference. This makes
reading robust against files whose HDUs were reordered, and against software
that writes 1-based positions instead of the 0-based positions specified by
the convention.

Since members are identified by reference, the combination of ``EXTNAME`` and
``EXTVER`` must be unique within a file. `fitsgroups` enforces this when HDUs
are added to the hierarchy and when writing, raising a `DuplicateHDUError`
otherwise (see :doc:`usage`).


Member headers
--------------

As recommended by the convention, the header of every member contains
``GRPIDn`` keywords listing the ``EXTVER`` of each group it directly belongs
to (``GRPID1``, ``GRPID2``, ...). Links to groups in other files (negative
``GRPIDn`` values, with the file location in ``GRPLCn``) found in existing
headers are kept when the file is written again.


Limitations
-----------

- Files can only be opened read-only. To modify a file, write the modified
  hierarchy to a new file.
- Grouping tables are always written as binary tables with the six standard
  columns. User-defined columns of grouping tables read from a file are not
  preserved (a `GroupingWarning` is issued when reading such tables).
- Relative paths of external members are not rewritten when a file is saved
  to a different directory.
- Reference strings (Appendix I of the convention) are not supported.
