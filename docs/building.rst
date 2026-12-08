Building and testing
====================

Requirements
------------

* A C++20 compiler (GCC or Clang) and CMake 3.10 or newer
* Optional, for visualization and its tests: Python 3 with ``numpy`` and
  ``matplotlib``

``environment.yml`` describes a conda environment with all of these (plus
HOOMD-blue and gsd for the reference run). It was exported on macOS (Apple
silicon), so on other platforms install the packages by name instead of using
the pinned file.

Configure and build
-------------------

From the repository root:

.. code-block:: bash

   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
   cmake --build build -j

This builds the ``MD_sims`` library, the ``md_sim`` executable
(``build/MD_sims/app/md_sim``) and every unit test. Use ``Release`` for
production runs; leave out ``CMAKE_BUILD_TYPE`` for a debug-friendly build.

To build only the simulation executable:

.. code-block:: bash

   cmake --build build --target md_sim -j

Test
----

.. code-block:: bash

   ctest --test-dir build --output-on-failure

This runs every C++ unit test in ``MD_sims/tests/``. If CMake finds Python 3
with ``numpy`` and ``matplotlib`` at configure time, it also adds the two
visualization tests (``test_render_frame`` and ``test_visualize_unit_test``);
otherwise it prints a message and skips them. Run a single test with
``-R``:

.. code-block:: bash

   ctest --test-dir build -R forces --output-on-failure

The visualization test can also run on its own:

.. code-block:: bash

   python3 MD_sims/tests/visualize_unit_test.py

Style checks
------------

Pre-commit hooks (trailing whitespace, end of file, YAML, large files) run in
CI. To run and auto-fix them locally:

.. code-block:: bash

   ./run_precommit.sh

Building this documentation
---------------------------

.. code-block:: bash

   python3 -m pip install -r docs/requirements.txt
   sphinx-build -W --keep-going -b html docs docs/_build/html

Then open ``docs/_build/html/index.html``. ``-W`` turns warnings into errors,
the same as CI. You only need this to preview changes: every push to ``main``
publishes the docs at https://pranav-jois.github.io/ners-570-project/.

Continuous integration
----------------------

=================================  ===========================================
Workflow                           What it does
=================================  ===========================================
``.github/workflows/ci.yml``       build, ``ctest``, run and check the quick
                                   example (``examples/params.txt``), render it
``.github/workflows/style.yml``    pre-commit hooks
``.github/workflows/docs.yml``     render ``framework.puml``, build these
                                   docs with warnings as errors; on ``main``,
                                   publish them to GitHub Pages
=================================  ===========================================
