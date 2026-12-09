Installation
============

User Installation
-----------------

As a user, install from pypi:

.. code-block:: shell

    $ pip install fitsgroups

Or (if the conda package is available), you can use conda, mamba, or pixi

.. code-block:: shell

    $ mamba install -c conda-forge fitsgroups



Developer Setup
---------------

Using pixi
^^^^^^^^^^

The recommended way to set up a development environment is `pixi
<https://pixi.sh>`_, which installs all dependencies from conda-forge into
project-local environments defined in ``pyproject.toml``. The package itself
is installed in editable mode, so code changes take effect without
reinstalling.

After `installing pixi <https://pixi.sh/latest/#installation>`_, clone the
repository:

.. code-block:: shell

   $ git clone git@gitlab.cta-observatory.org:kosack/fitsgroups
   $ cd fitsgroups

The following environments are defined, each including the package and its
runtime dependencies:

=========== ==================================================================
Environment Purpose
=========== ==================================================================
``default`` runtime dependencies only
``test``    adds ``pytest`` and ``pytest-cov`` for running the tests
``doc``     adds Sphinx and the extensions needed to build the documentation
``dev``     adds development tools and ``pixi-kernel``, which lets Jupyter use
            the pixi environment as a kernel
``all``     all of the above optional dependencies
=========== ==================================================================

Environments are created automatically the first time they are used, so
there is no separate installation step. To run a command in an environment,
use ``pixi run``, selecting the environment with ``-e``:

.. code-block:: shell

   $ pixi run -e test pytest          # run the tests
   $ pixi run doc                     # build the docs into docs/build/html
   $ pixi run python                  # Python with fitsgroups installed

``doc`` is a pixi task defined for the ``doc`` environment, so it does not
need ``-e``. To work interactively in an environment, start a shell in it:

.. code-block:: shell

   $ pixi shell -e dev

To create all environments up front, e.g. before working offline, run
``pixi install --all``. Dependencies are pinned in ``pixi.lock``, which
should be committed together with changes to the dependencies in
``pyproject.toml``.

Using pip
^^^^^^^^^

Alternatively, clone the repository, create a virtual environment
and then install the package in development mode:

.. code-block:: shell

   $ git clone git@gitlab.cta-observatory.org:kosack/fitsgroups
   $ cd fitsgroups
   $ python -m venv venv
   $ source venv/bin/activate
   $ pip install -e .[test,doc,dev]

Pixi environments are also included.
