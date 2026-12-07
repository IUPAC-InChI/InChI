# Releasing a new software version

Start by defining a version name (hereafter referred to as `<version>`) according to the convention `<year>.<minor>-<optional_modifier>`.
`<year>` must have four digits, `<minor>` must be a non-negative integer without leading zeros, and `<optional_modifier>` must be an all-lowercase, alphanumeric, snake_case string.
If `<optional_modifier>` is absent, omit the preceding hyphen. For example, `2026.1`, `2026.1-beta1`, or `2026.1-molecular_inorganics`.

Next, define a feature-freeze commit on the `dev` branch that marks the last changes that will be included in the new version.
You can then branch from the feature-freeze commit on `dev` to create a new `<version>` branch.
On `<version>`, commit all changes required to finalize the release (the following list is not exhaustive; additional changes might be required or desirable):

* Bump the version. The version is defined in `INCHI-1-SRC/INCHI_BASE/src/inchi_version.h`. To change the version, edit `INCHI_SOFTWARE_VERSION` and, if required, `INCHI_SOVERSION`. Note that `INCHI_SOVERSION` is independent of `INCHI_SOFTWARE_VERSION`, since not every change of the latter requires a change of the former (`INCHI_SOVERSION` changes only when backward compatibility is broken). Further note that `INCHI_SOFTWARE_VERSION` is not the same as `INCHI_VERSION` in `INCHI-1-SRC/INCHI_BASE/src/mode.h`. The latter designates the version of the InChI _string_, whereas the former designates the version of the _software_ that generates the string.
* Complete the changelog.
* Build PDFs whose corresponding Markdown files have changed (for example, `CHANGELOG.pdf`).

Once you have committed and pushed the final changes to GitHub, run the `.github/workflows/release.yml` workflow on the `<version>` branch using the manual trigger in the GitHub UI.
The workflow builds and tests all artifacts on all platforms defined in `.github/workflows/build_matrix.json`, creates a release tag, and publishes the release at <https://github.com/IUPAC-InChI/InChI/releases>.
Note that we deliberately build on the oldest available runner for each platform to provide maximum compatibility.
By default, the workflow performs a dry run, executing all steps except publishing the release.
For a live run, uncheck the **Dry run** checkbox next to the manual trigger.
One step in the workflow (signing Windows artifacts) requires manual approval from a maintainer.
The maintainer is notified by email, and the workflow will not finish until the approval is granted.
The notification is configured at <https://app.signpath.io/Web/656f8204-f8c5-4028-bd48-f832f5f89b31/SigningPolicies/96409b96-b932-4839-83c9-054c23efb178>.

After the release is published, rebase `main` onto the `<version>` branch (`main` by convention contains the latest release), and merge `<version>` into `dev`.
