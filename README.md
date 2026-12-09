# fitsgroups

Hierarchical Grouping Table API for astropy.io.fits

`fitsgroups` implements the FITS
[Hierarchical Grouping Convention](https://fits.gsfc.nasa.gov/registry/grouping.html)
on top of `astropy.io.fits`. HDUs can be organized into (nested) groups. In the
file, each group is stored as a grouping table (`EXTNAME = 'GROUPING'`), so the
files stay readable by any FITS reader.

## Usage

```python
from astropy.io import fits
import fitsgroups
from fitsgroups import HDUGroup, HDUList

hdulist = HDUList([fits.PrimaryHDU(), HDUGroup(name="Observation")])
hdulist["Observation"].append(fits.BinTableHDU(name="EVENTS"))

irfs = HDUGroup(name="IRFs", members=[fits.ImageHDU(name="AEFF")])
hdulist["Observation"].append(irfs)

# members in other files can be referenced, too
hdulist["Observation"].append_external("calib.fits", extname="CALIB")

hdulist.writeto("observation.fits")

# astropy.io.fits.open sees the flat list of all HDUs, while
# fitsgroups.open restores the hierarchy
with fitsgroups.open("observation.fits") as f:
    events = f["Observation"]["Events"]
    aeff = f["Observation"]["IRFs"]["AEFF"]
    f.info()
```

`info()` lists the members of every group, indented and numbered by their path
in the hierarchy (use `info(recursive=False)` for the top level only):

```
Filename: observation.fits
No.    Name         Ver Type         Cards   Dimensions   Format
0      PRIMARY        1 PrimaryHDU       4   ()
1      Observation    1 HDUGroup        11   3 members
1.0      EVENTS       1 BinTableHDU     10   0R x 0C   []
1.1      IRFs         2 HDUGroup        12   1 members
1.1.0      AEFF       1 ImageHDU         7   ()
1.2      CALIB        1 External             calib.fits
```

Groups behave like lists of HDUs that can also be indexed by name
(case-insensitive) or `(name, ver)`. The top-level `HDUList` only contains the
HDUs and groups that are not members of another group.

How the file is written:

* Each group's grouping table is followed by its members, depth-first. An HDU
  that belongs to several groups is written only once.
* Members are identified both by position and by their XTENSION, EXTNAME and
  EXTVER values. Grouping tables get consecutive EXTVER values (group IDs).
* As the convention requires, the combination of EXTNAME and EXTVER must be
  unique within a file. A `DuplicateHDUError` is raised when an HDU is added
  to a group or `HDUList` and another HDU of the same hierarchy already has
  the same name and version. For example, two observation groups that each
  contain an `EVENTS` table must give them different EXTVERs. Names are
  compared case-insensitively. The check runs again on `writeto`, to catch
  headers that were changed after the HDU was added. Files from other software
  that break this rule can still be read, but must be fixed before they can
  be written again.
* Writing adds `GRPIDn` keywords to the member headers, as the convention
  recommends. This modifies the member HDUs in place.

Limitations: files can only be opened read-only, so use `writeto` to write a
new file. Relative paths of external members are interpreted relative to the
file containing the grouping table, and they are not rewritten when you save
to a different directory.
