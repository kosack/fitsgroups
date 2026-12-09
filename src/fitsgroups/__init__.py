"""Hierarchical Grouping Convention support for astropy.io.fits.

Implements the FITS Hierarchical Grouping Convention
(https://fits.gsfc.nasa.gov/registry/grouping.html), which uses grouping
tables to organize the HDUs of one or more FITS files into a hierarchy.
"""

from .group import DuplicateHDUError, ExternalMember, GroupingWarning, HDUGroup
from .hdulist import HDUList, open  # noqa: A004
from .version import __version__

__all__ = [
    "DuplicateHDUError",
    "ExternalMember",
    "GroupingWarning",
    "HDUGroup",
    "HDUList",
    "__version__",
    "open",
]
