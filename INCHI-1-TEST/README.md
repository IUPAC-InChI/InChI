# Testing the InChI

## Test environment

### Docker container

Use our [Dockerfile](Dockerfile) to run the test suite.
Build a Docker image by running the following command from the root of the repository:

```Shell
docker compose -f INCHI-1-TEST/docker-compose.yml build --no-cache
```

The resulting image contains the machinery for running the tests.
Drop into a bash console inside the Docker container by running

```Shell
docker compose -f INCHI-1-TEST/docker-compose.yml run --rm inchi-test bash
```

You can now run the commands that are mentioned in the remainder of this README.

### Visual Studio Code devcontainer

As an alternative to the plain Docker container, you can run the tests in the [Visual Studio Code devcontainer](https://code.visualstudio.com/docs/devcontainers/containers) that's specified under [.devcontainer.json](../.devcontainer/devcontainer.json).
Note that, in contrast to the plain container, in the devcontainer, you'll have to [compile the InChI libraries yourself](../README.md#building-from-source).

## Test data

We follow two conventions for supplying molfiles as test data.

- Inline Python string in a testfile:

  - Benefit of having entire test scenario on screen.
  - Only use with small(ish) molfiles, the benefit of overview is lost quickly with molfiles that require vertical scrolling.

- Compressed [SDF files](https://en.wikipedia.org/wiki/Chemical_table_file#SDF) (i.e., `testdata.sdf.gz`):

  - Use when a test scenario requires many and/or large molfiles.
  - One or multiple SDF files live in a `data` directory inside the test directories (e.g. `tests/test_executable/data`)
  - If an SDF is only used in one place, name the SDF after testfile.

Where possible, stick to the following principles:

- Keep number of tests per file to a minimum.
- When replicating a bug, reference the (GitHub) issue number in the file name (e.g., `test_github_42.py`).

Have a look at the existing tests for examples on how to write a test.

## Unit tests

Our unit test are implemented with [googletest](https://google.github.io/googletest/) and live under `tests/test_unit`.
Build the tests with

```shell
./INCHI-1-TEST/build_with_cmake.sh all
```

and subsequently run them with

```shell
ctest --test-dir CMake_build/full_build/INCHI-1-TEST/tests/test_unit --output-on-failure
```

## Meta tests

The tests under `tests/test_meta` are testing the tests (e.g., does structure permutation work properly?)
Run with `pytest INCHI-1-TEST/tests/test_meta`.
By default, these tests expect the InChI shared library at
`CMake_build/full_build/INCHI-1-SRC/INCHI_API/libinchi/src/lib/libinchi.so`.
You can override the library location via:

```shell
pytest INCHI-1-TEST/tests/test_meta --lib-path=path/to/libinchi.so
```

## Executable tests

The tests under `tests/test_executable` test specific behaviors of the executable.
They ensure that specific input (e.g., molfile and arguments) elicits specific output (e.g., error).

Run with `pytest INCHI-1-TEST/tests/test_executable`.
Note that by default, the tests expect the InChI executable at the location specified in `INCHI-1-TEST/tests/test_executable/conftest.py`.
You can specify another InChI executable as argument to the `--exe-path` parameter:

```shell
pytest INCHI-1-TEST/tests/test_executable --exe-path=path/to/executable
```

## Library tests

Under `tests/test_library` we run tests against the InChI API.

### Datasets

In the following, `<dataset>` refers to either `ci`
(i.e, continuous integration, aka the tests running on GitHub), or a `<subset>` of PubChem.
`<subset>` can be either `compound`, `compound3d`, or `substance`.
The `ci` data already lives in the repository (i.e., `mcule.sdf.gz` and `inchi.sdf.gz` under `INCHI-1-TEST/tests/test_library/data/ci`).
The PubChem `<subset>` data doesn't live in the repository since it's too large.
You can download the `<subset>` data from <https://ftp.ncbi.nlm.nih.gov/pubchem/> by running

```Shell
python -m INCHI-1-TEST.tests.test_library.data.pubchem.download <subset>
```

On completion of the download you'll find the data in `INCHI-1-TEST/tests/test_library/data/pubchem/<subset>`.
Validate the integrity of `<subset>` (i.e., make sure the downloads aren't corrupted) with the hashes provided by PubChem by running

```Shell
python -m INCHI-1-TEST.tests.test_library.data.pubchem.validate <subset>
```

Note that validation isn't available for `compound3d` (PubChem doesn't provide file hashes).

### Multithreading tests

Test the thread safety of the InChI library by running

`python INCHI-1-TEST/tests/test_library/test_multithreading.py`

The script triggers a segfault in case the thread safety of the library is compromised.

### Invariance tests

Invariance tests are meant to detect problems with InChI's canonicalization algorithm.
During an invariance test, the atom indices of a structure are permuted repeatedly and each permutation is expected to result in the same InChI output.

<img src="tests/test_library/invariance.svg" alt="schematic" width="400"/>

```Shell
python INCHI-1-TEST/tests/test_library/inchi_tests/run_tests.py --test=invariance --lib-path=<path/to/inchi/library> --data-config=INCHI-1-TEST/tests/test_library/config/config_<dataset>.py
```

uses `<path/to/inchi/library>` to compute the InChI output for multiple permutations of each molfile in each SDF under `<dataset>`.
If not all permutations produce the same InChI output,
a test failure is logged under `<datetime>.invariance_<dataset>.log`
(where `<datetime>` reflects the start of the test run).

The invariance tests distinguish errors and test failures.
Errors in molfile-permutation, InChI-or InChI key generation, or timeouts are logged and result in an exit code 1 but they aren't logged as a test failure.
Test failures (more than one distinct InChI string or key) also result in an exit code 1 and are explicitly logged as failures.
That is, both errors and failures fail the CI, but only failures count towards the success of the invariance test.
A dataset's `expected_failures["invariance"]` apply only to test failures, not to errors.

### Regression tests

Regression tests investigate if the output of the current development version matches the reference output of a previous release.
In other word, regression test are meant to detect problems with the stability of the InChI across versions.
In the image below, the 1st and 2nd run represent tests runs that are conducted after some alternations to the codebase.
On the first run, the output matches the reference.
The 2nd run results in a regression, since the output no longer matches the reference.

<img src="tests/test_library/regression.svg" alt="schematic" width="400"/>

InChI or InChIKey generation errors and timeouts are logged and result in a nonzero exit status, even for expected test failures.

#### Compute references

```Shell
python INCHI-1-TEST/tests/test_library/inchi_tests/run_tests.py --test=regression-reference --lib-path=<path/to/inchi/library> --data-config=INCHI-1-TEST/tests/test_library/config/config_<dataset>.py
```

uses `<path/to/inchi/library>` to generate an `<SDF>.regression_reference.sqlite` file for each SDF under `INCHI-1-TEST/tests/test_library/data/<dataset>`.
The `sqlite` file contains a table with the results for each molfile.

Each `sqlite` file is first written as `<SDF>.regression_reference.sqlite.partial` and renamed only if every molfile in the SDF was processed without errors or timeouts.
Otherwise, the errors and timeouts are logged, the `.partial` file is kept for inspection, the remaining SDFs are still processed, and the run exits with a nonzero status.
Inspect the affected `.partial` file and log before retrying: the next run replaces that `.partial` file.
Note that a molfile that deterministically errors or times out prevents the reference for its SDF from being published.

#### Run tests against the references

```Shell
python INCHI-1-TEST/tests/test_library/inchi_tests/run_tests.py --test=regression --lib-path=<path/to/inchi/library> --data-config=INCHI-1-TEST/tests/test_library/config/config_<dataset>.py
```

uses `<path/to/inchi/library>` to compute the results (e.g., InChI strings and keys) for each molfile in each SDF under `INCHI-1-TEST/tests/test_library/data/<dataset>`.
Those results are compared with the corresponding reference.
Failed comparisons are logged to `<datetime>_regression_<dataset>.log` (where `<datetime>` reflects the start of the test run).

To convince yourself that the tests fail once a regression has been introduced,
change `INCHI_NAME` in `INCHI-1-SRC/INCHI_BASE/src/mode.h` and re-run the tests.
The tests should now fail and indicate that the difference between the reference results and the latest test run is the change you've made.

### Molfiles that exceed the time limit

`sdf_pipeline.core.run` stops a consumer that spends more than
`timeout_seconds_per_molfile` seconds (default 60) on one molfile, reports the
molfile as timed out, and starts a new consumer for the rest of the SDF. The
regression, regression-reference, and invariance tests log a timeout as an error
(`error: {..., "error": "Timed out after <seconds> seconds."}`) that always fails
the run (timeouts are not covered by `expected_failures`). The reference run
stores a row with `timeout_seconds` instead of a result in the `.partial` file,
which is therefore not published as a reference.

To find the molfile in an SDF that crashes the library or exceeds a time limit,
run

```Shell
python INCHI-1-TEST/tests/test_library/inchi_tests/find_failing_molfile.py \
    --sdf-path=.../Substance_141000001_141500000.sdf.gz \
    --lib-path=.../libinchi.so
```

The example is a PubChem Substance SDF. See the script's docstring for its
options.

### Inspect test results

In addition to inspecting the raw logs, you can review the results by running

```Shell
python INCHI-1-TEST/tests/test_library/inchi_tests/parse_log.py --test=<test> --lib-path=<path/to/inchi/library> --data-config=INCHI-1-TEST/tests/test_library/config/config_<dataset>.py
```

where `<test>` can be `regression` or `invariance`.
The command generates an HTML report for each SDF under `INCHI-1-TEST/tests/test_library/data/<dataset>` that contains structures which failed the test.
You can view the HTML report in your browser.

### Inspect `.sqlite` files

For conveniently viewing `.sqlite` files, install the `SQLite Viewer` extension for VSCode: <https://marketplace.visualstudio.com/items?itemName=qwtel.sqlite-viewer>. Otherwise you can query the `.sqlite` files with the [sqlite command line utility](https://sqlite.org/cli.html).

### Test customization

So far, we showed how to run the tests with our configuration against our datasets.
Alternatively, you can run the tests against your own data and/or adapt the configuration.

Before showing examples of how to customize the tests, let's look at how we're configuring them.
Our [docker-compose.yml](docker-compose.yml) shows how to inject the data and configuration into the [container](#docker-container)
via [volumes](https://docs.docker.com/compose/compose-file/05-services/#volumes):

```yml
volumes:
  - type: bind
    source: tests/test_library/data
    target: /inchi/INCHI-1-TEST/tests/test_library/data
  - type: bind
    source: tests/test_library/config
    target: /inchi/INCHI-1-TEST/tests/test_library/config
```

Note that the `source` paths are relative to the location of the `docker-compose.yml` file.
We're mapping the `tests/test_library/data` directory on the host machine to the `/inchi/INCHI-1-TEST/data` directory inside the container.
Similarly we're mapping `tests/test_library/config`, a directory containing our [configuration files](#configuration-files), into `/inchi/INCHI-1-TEST/config`.

To customize the tests, start by adding your own `docker-compose.custom.yml` file:

```yml
services:
  inchi-custom-test:
    build:
      context: ..
      dockerfile: INCHI-1-TEST/Dockerfile
```

Make sure to adapt `context` to your directory structure. `context` needs to be the path to the `InChI` repository,
relative from `docker-compose.custom.yml`.

#### Your own dataset

You can map a single SDF file or a directory containing SDF files into the container's `/inchi` directory by specifying a volume:

```yml
services:
  inchi-custom-test:
    build:
      context: ..
      dockerfile: INCHI-1-TEST/Dockerfile
    volumes:
      # `source` paths are relative to the `docker-compose.yml` file, not the build context.
      # `target` paths are absolute paths in the container. The `/inchi` directory already exists in the container.
      - type: bind
        source: host/machine/path/to/custom/data
        target: /inchi/data
```

#### Your own configuration

Next, add a volume to inject your [configuration files](#configuration-files) into the container:

```yml
services:
  inchi-custom-test:
    build:
      context: ..
      dockerfile: INCHI-1-TEST/Dockerfile
    volumes:
      # `source` paths are relative to the `docker-compose.yml` file, not the build context.
      # `target` paths are absolute paths in the container. The `/inchi` directory already exists in the container.
      - type: bind
        source: host/machine/path/to/custom/data
        target: /inchi/data
      - type: bind
        source: host/machine/path/to/custom/config
        target: /inchi/config
```

#### Configuration files

The tests can be configured with Python files (e.g., `config.py`).
The configuration files must have [valid Python module names](https://docs.python.org/dev/reference/lexical_analysis.html#identifiers).
We're not using other configuration formats (e.g., `config.yaml`),
since the configuration needs to be powerful enough to enable dynamic customization (e.g., parsing molfile ID).
We provide a[template](tests/test_library/inchi_tests/config_models.py) under `config_models.py` that allow you to customize the configuration:

##### `DataConfig`

Lets you configure your custom data, e.g., location of the data.
For details, have a look at the comments in the `DataConfig` class.
Your configuration file, e.g., `config/custom-data.py` must contain an instance of `DataConfig` called `config`.
For an example of how to instantiate a `DataConfig` object, have a look at our [CI configuration](tests/test_library/config/config_ci.py).
Note that the `DataConfig` object must point to data that you've [mounted into the container](#your-own-dataset).
For an example of how to instantiate a `DataConfig` object, have a look at our the configuration of our [CI data](tests/test_library/config/config_ci.py).

#### Run your custom tests

Once you've written the `docker-compose.custom.yml` and your [configuration files](#configuration-files), build a custom image with

```Shell
docker compose -f path/to/docker-compose.custom.yml build --no-cache
```

You can now start the container and drop into a bash shell

```Shell
docker compose -f path/to/docker-compose.custom.yml run --rm inchi-custom-test bash
```

and run the test according to your configuration against your data

```Shell
python INCHI-1-TEST/tests/test_library/inchi_tests/run_tests.py --test=<test> --lib-path=<path/to/inchi/library> --data-config=config/custom-data.py
```

with `<test>` being one of "regression", "regression-reference", or "invariance".

## Comparisons

`INCHI-1-TEST/comparisons` holds one-off comparisons: questions about InChI output
answered once over a large dataset, rather than tests that guard every change.
Each lives in its own directory with its implementation, a Docker setup and a
README, and none of them runs in CI.

- [`molecular_inorganics`](comparisons/molecular_inorganics/README.md): what
  Molecular Inorganics changes relative to a released version.
