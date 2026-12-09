API Reference
=============

.. currentmodule:: fitsgroups

.. automodule:: fitsgroups

.. autosummary::
   :nosignatures:

   open
   HDUList
   HDUGroup
   ExternalMember
   DuplicateHDUError
   GroupingWarning


Reading files
-------------

.. autofunction:: open


HDU lists and groups
--------------------

.. autoclass:: HDUList
   :members: info, flatten, writeto, walk, tree, close, append, insert, pop

.. autoclass:: HDUGroup
   :members:
   :exclude-members: match_header


External members
----------------

.. autoclass:: ExternalMember
   :members:


Exceptions and warnings
-----------------------

.. autoclass:: DuplicateHDUError

.. autoclass:: GroupingWarning
