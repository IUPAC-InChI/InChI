# How to contribute

Should you have any questions, comments, or suggestions, please feel free to post them here: [GitHub discussion page](https://github.com/IUPAC-InChI/InChI/discussions).

If you encounter a bug, we kindly request you to [create an issue](https://github.com/IUPAC-InChI/InChI/issues).

You are welcome to contribute to this project. To do so, you may [submit a pull request](https://github.com/IUPAC-InChI/InChI/pulls):

![git-flow](../INCHI-1-DOC/assets/git_flow.svg)

## Development environment

Our [devcontainer](../.devcontainer/devcontainer.json) is the most convenient way to work in the same environment we're using for local development and on CI.

## Testing

Please add tests for new features. When you're fixing a bug, write a test that replicates the bug and demonstrates the fix.
Your contribution / pull request will automatically be tested by our [continuous integration](./workflows/ci.yml).
Have a look at our [test documentation](../INCHI-1-TEST/README.md) for details on how to write tests and how to run them locally.

## Source code documentation

We document the source code with [Doxygen](https://www.doxygen.nl/index.html).

Follow the Doxygen syntax when writing comments. For example

```C
/**
* @brief Read a field from a MOL file.
*
* @param data Pointer to the destination buffer.
* @param field_len Length of the field to read.
* @param data_type Type of the data to read.
* @param line_ptr Pointer to a variable that will receive the address of the next line.
* @return for MOL_FMT_STRING_DATA: number of bytes excluding trailing zero
*         for all others:  1=success; 0 = empty; -1= error
*/
int MolfileReadField(void *data,
     int field_len,
     int data_type,
     char **line_ptr);
```

Please write your comments in the header files where possible.
The Doxygen documentation syntax is quite powerful: you can include formulas, tables, and diagrams.
For details see <https://www.doxygen.nl/manual>.

The documentation is [built on every push](./workflows/deploy_pages.yml) to the default branch of this repository and hosted at <https://iupac-inchi.github.io/InChI/docs/index.html>.
That is, your comments will automatically be rendered as HTML and published as online documentation.

## Code quality

### Coverity static analysis

InChI is integrated into [Coverity Scan](https://scan.coverity.com/projects/inchi) for continuous static analysis.

### OSS-Fuzz continuous fuzzing

InChI is integrated into [Google OSS-Fuzz](https://github.com/google/oss-fuzz/tree/master/projects/inchi), which runs continuous fuzz testing against the library. Fuzzing-related bugs are tracked at the [OSS-Fuzz issue tracker](https://bugs.chromium.org/p/oss-fuzz/issues/list?q=inchi).

### Code coverage

The unit test coverage is [evaluated on every push](./workflows/deploy_pages.yml) to the default branch of this repository and hosted at <https://iupac-inchi.github.io/InChI/coverage/index.html>. Every pull request against the default branch is [tested for unit test coverage regressions](./workflows/test_coverage_regression.yml).
