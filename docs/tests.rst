.. _tests:

Tests and benchmarks
====================

The tests are built with ``cmake``, by configuring with ``-DIRA_BUILD_TESTS=ON``, and are run by ``ctest``:

.. code-block:: bash

   cmake -B build -DIRA_BUILD_TESTS=ON
   cmake --build build
   ctest --test-dir build


Running IRA benchmarks
----------------------

The benchmark tests use the datasets from the original IRA publication, which are not part of this repository.
Download the IRA benchmark data from `zenodo <https://zenodo.org/doi/10.5281/zenodo.10568513>`_,
and unpack it into a directory, e.g. ``bm_data``.
Each dataset in ``bm_data/data/`` is its own archive, unpack those too:

.. code-block:: bash

   mkdir -p bm_data
   tar -xzf benchmark_test.tar.gz -C bm_data
   for f in bm_data/data/*.tar.gz; do tar -xzf "$f" -C bm_data/data; done

Configure with tests and benchmarks, pointing ``-DIRA_BM_DATA_DIR`` to the ``bm_data/`` directory
(it should contain ``data/<dataset>/xyz/*.xyz``), then build:

.. code-block:: bash

   cmake -B build -DIRA_BUILD_TESTS=ON -DIRA_BUILD_BENCHMARK=ON -DIRA_BM_DATA_DIR=$PWD/bm_data
   cmake --build build

Each dataset is a separate test, with the name ``ira_bm_<dataset>``, and the label ``ira``.
Run all of them, or a single one:

.. code-block:: bash

   ctest --test-dir build -L ira
   ctest --test-dir build -R ira_bm_Au26 -V

The available options are:

* ``-DIRA_BUILD_BENCHMARK``: build the benchmark program and tests, requires ``-DIRA_BUILD_TESTS=ON`` (default OFF);
* ``-DIRA_BM_DATA_DIR``: path to the benchmark datasets (default ``IRA/benchmark_test/ira_bm``);
* ``-DIRA_BM_INCLUDE_LARGE``: include the ``lj_clusters`` dataset, which contains 859 structures (default OFF).

.. admonition:: running only the basic tests
   :class: tip

   When the benchmarks are configured, they are also run by a plain ``ctest``. To exclude them, do:

   .. code-block:: bash

      ctest --test-dir build -LE ira


The ``ira_bm`` program
----------------------

The benchmarking program is called ``ira_bm``, and is located in ``build/tests/IRA_bm/``.
Standalone, it takes ``.xyz`` files as arguments:

.. code-block:: bash

   build/tests/IRA_bm/ira_bm file1.xyz file2.xyz

The flags are:

* ``--list <file>``: read the ``.xyz`` filenames from ``<file>``, one path per line. The lists for each dataset are written
  by ``cmake`` to ``build/tests/IRA_bm/data/<dataset>.list``;
* ``--log-file``: print the time spent per structure;
* ``--log-each``: print details of every match;
* ``--ntry``: how many random trials per structure to perform.

For example:

.. code-block:: bash

   build/tests/IRA_bm/ira_bm --log-file --list build/tests/IRA_bm/Au26.list

..
   SOFI

Running SOFI tests
------------------

The tests use the datasets from the original SOFI publication, which are not part of this repository.
Download the SOFI comparison test data from `zenodo <https://zenodo.org/records/12773914>`_,
and unpack it.

.. code-block:: bash

   mkdir -p bm_data
   tar -xzf comparison_test.tar.gz

This will create directory ``comparison_test_SOFI/``, which contains the needed data in ``strucs/`` and ``reference/`` subdirectories.

Configure with tests and benchmarks, pointing ``-DSOFI_BM_DATA_DIR`` to the ``comparison_test_SOFI`` directory, then build:

.. code-block:: bash

   cmake -B build -DIRA_BUILD_TESTS=ON -DSOFI_BUILD_BENCHMARK=ON -DSOFI_BM_DATA_DIR=$PWD/comparison_test_SOFI
   cmake --build build

Each dataset is a separate test, with the name ``sofi_bm_<dataset>``, and the label ``sofi``.
Run all of them, or a single one:

.. code-block:: bash

   ctest --test-dir build -L sofi
   ctest --test-dir build -R sofi_bm_glue_Al -V

The available options are:

* ``-DSOFI_BUILD_BENCHMARK``: build the benchmark program and tests, requires ``-DIRA_BUILD_TESTS=ON`` (default OFF);
* ``-DSOFI_BM_DATA_DIR``: path to the benchmark datasets (default ``IRA/benchmark_test/comparison_test_SOFI``);

.. admonition:: running only the basic tests
   :class: tip

   When the benchmarks are configured, they are also run by a plain ``ctest``. To exclude them, do:

   .. code-block:: bash

      ctest --test-dir build -LE ira


The ``sofi_bm`` program
----------------------

The benchmarking program is called ``sofi_bm``, and is located in ``build/tests/SOFI_bm/``.
Standalone, it takes a list of ``.xyz`` files as argument:

.. code-block:: bash

   build/tests/IRA_bm/sofi_bm --list <dataset.list>

The list needs to contain a header, with info about a reference file with results, and dataset name:

.. code-block:: bash

   #ref <path/to/comparison_test_SOFI/reference/results.dat
   #dataset <name>
   <file_1.xyz>
   <file_2.xyz>
   <file_3.xyz>
   etc

