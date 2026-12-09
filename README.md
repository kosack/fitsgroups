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
    f.info(recursive=True)
```

`info(recursive=True)` lists the members of every group, indented and numbered
by their path in the hierarchy:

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

## Project Structure / Packaging

This project uses `setuptools` for packaging and defines all necessary options
in the file `pyproject.toml`. `setup.py` and `setup.cfg` are not needed.

* `setuptools` documentation: https://setuptools.pypa.io/en/latest/userguide/index.html
* `Configuring setuptools with pyproject.toml`: https://setuptools.pypa.io/en/latest/userguide/pyproject_config.html
* Relevant PEPs:
    * [PEP 517 – A build-system independent format for source trees](https://peps.python.org/pep-0517)
    * [PEP 518 – Specifying Minimum Build System Requirements for Python Projects](https://peps.python.org/pep-0518)
    * [PEP 621 – Storing project metadata in pyproject.toml](https://peps.python.org/pep-0621/)
    * [PEP 660 – Editable installs for pyproject.toml based builds (wheel based)](https://peps.python.org/pep-0660/)

This project uses the `src/` based layout, as this avoids several issues with editable installs and confusion with what
is imported (local directory or installed module).
See [setuptools/src-layout](https://setuptools.pypa.io/en/latest/userguide/package_discovery.html#src-layout).


### Editable installations

Editable installations in this setup rely on PEP 660 (see above), support was introduced in `pip` 21.3 (released 2021-10)
and setuptools 64.0 (released 2022-08). The setuptools version is required in `pyproject.toml`.

To install in editable mode, use
```
$ pip install -e .
```

you can add extras, e.g. for developing and building the docs, use
```
$ pip install -e '.[dev,doc,test]'
```

or just
```
$ pip install -e '.[all]'
```


Keep in mind that editable installations have limitations as to what changes can take effect automatically
without rerunning `pip install -e .`. Python code changes to existing files take effect, but for example
adding new entry-points, changes to the source code of compiled extensions etc. will require rerunning the
installation.

See <https://setuptools.pypa.io/en/latest/userguide/development_mode.html#limitations>

## Versioning

This project uses `setuptools_scm` to automatically generate the version from the last git tag.
For local development, `setuptools_scm` will build a development version. For releases,
version information is included in the sdist and wheel files and `setuptools_scm` is not used
when installing those. The setup is somewhat complex and was taken from astropy. It ensures that
the setuptools_scm version is only used in development setups, not in the released packages.

Because of this, `setuptools_scm` needs at least one git commit to determine a version;
if this project was just created from the `python-project-template` cookiecutter, an initial
commit has already been made for you.

## CI

For github, see `.github/workflows/`, for gitlab, see `.gitlab-ci.yml`


## Integration with the CTAO Sonarqube instances

The `.gitlab-ci.yml` contains a step to scan the project using sonarqube,
also ingesting the coverage report created in the previous step.
This needs the `SONAR_TOKEN` secret variable to be set in the CI configuration
of the repository and adapting the configuration in `sonar-project.properties`
for the given project.
Token and project key can be obtained when creating a new project in the sonarqube
instance via the GitLab integration, just follow the steps.

## Docs

Build the documentation in html format using:

```
$ make -C docs html
```

To view them, you can run:

```
$ python -m http.server -d docs/build/html
```

You can also install `sphinx-autobuild` and run

```
sphinx-autobuild docs docs/build/html
```
to get a continuously running and updating preview of the docs while you edit them.

Docs are automatically deployed on main and tags to gitlab pages.
