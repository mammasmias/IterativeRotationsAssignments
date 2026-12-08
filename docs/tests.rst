.. _tests:

Tests and benchmarks
====================

The tests are built with ``cmake``, by configuring with ``-DIRA_BUILD_TESTS=ON``, and are run by ``ctest``:

.. code-block:: bash

   cmake -B build -DIRA_BUILD_TESTS=ON
   cmake --build build
   ctest --test-dir build

Running benchmarks
------------------

The benchmark tests use datasets from the original IRA and SOFI publications, which are not part of the repository.
There are two options, either you let ``cmake`` download the data, or you download and extract it by hand (see ``benchmark_test/README.md`` for more info).

For letting ``cmake`` do it, set ``-DIRA_BUILD_BENCHMARK=ON`` and/or ``_DSOFI_BUILD_BENCHMARK=ON``:

.. code-block:: bash

   cmake -B build -DIRA_BUILD_TESTS=ON -DIRA_BUILD_BENCHMARK=ON -DSOFI_BUILD_BENCHMARK=ON
   cmake --build build
   ctest --test-dir build

If you prefer downloading the data by hand, specify:

.. code-block:: bash

   cmake -B build -DIRA_BUILD_TESTS=ON \
                  -DIRA_BUILD_BENCHMARK=ON \
                  -DIRA_BM_DOWNLOAD_DATA=OFF \
                  -DIRA_BM_DATA_DIR=<abspath_to>/bm_data
   cmake --build build

and similary with ``-DSOFI_BM_DOWNLOAD_DATA=OFF -DSOFI_BM_DATA_DIR=...``.

Each dataset is a separate test, with the name ``ira_bm_<dataset>``, or ``sofi_bm_<dataset>`` and are labelled ``ira`` or ``sofi``.
Run all of them, or a single one:

.. code-block:: bash

   ctest --test-dir build -L ira
   ctest --test-dir build -R ira_bm_Au26 -V
   ctest --test-dir build -L sofi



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
* ``--ntry <N>``: how many random trials per structure to perform;

For example:

.. code-block:: bash

   build/tests/IRA_bm/ira_bm --log-file --ntry 10 --list build/tests/IRA_bm/Au26.list


The ``sofi_bm`` program
-----------------------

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

