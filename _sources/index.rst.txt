fitsgroups
==========

**Hierarchical grouping of FITS HDUs for astropy.io.fits**

**Version**: |version| **Date**: |today|

`fitsgroups` implements the `FITS Hierarchical Grouping Convention
<https://fits.gsfc.nasa.gov/registry/grouping.html>`_ on top of
`astropy.io.fits`. It lets you organize the HDUs of a FITS file into
(nested) groups, and access them by name through the hierarchy:

.. code-block:: python

    from astropy.io import fits
    import fitsgroups
    from fitsgroups import HDUGroup, HDUList

    hdulist = HDUList([fits.PrimaryHDU(), HDUGroup(name="Observation")])
    hdulist["Observation"].append(fits.BinTableHDU(name="EVENTS"))
    hdulist["Observation"].append(
        HDUGroup(name="IRFs", members=[fits.ImageHDU(name="AEFF")]),
    )
    hdulist.writeto("observation.fits")

    with fitsgroups.open("observation.fits") as f:
        events = f["Observation"]["EVENTS"]
        aeff = f["Observation"]["IRFs"]["AEFF"]

Features:

- Groups behave like `astropy.io.fits.HDUList`: members are accessed by
  index or (case-insensitive) name, and modified with the usual list methods.
- Groups can be nested, and an HDU can be part of several groups.
- Groups can reference HDUs stored in other FITS files, which are opened
  lazily when accessed.
- The grouping tables are maintained automatically.
- The written files are standard FITS files that any FITS reader can open.
- Files written by other software following the convention, e.g. CFITSIO,
  can be read.

.. toctree::
    :maxdepth: 2
    :caption: Contents:

    installation
    overview
    usage
    reference
    changelog



Indices and tables
------------------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
