# Zenodo release steps

Publishes the example reports as a new version of the oncoEnrichR record on
Zenodo, using `data_processing_code/zenodo_release.py`. The README, site and
vignettes use the concept DOI (`10.5281/zenodo.4022173`), so they don't need
changing for a release.

The record holds flat files, two per example report, as written by
`use_cases_oncoenrichr.R`:

- `myc_network_oncoEnrichR.v<version>.html`
- `myc_network_oncoEnrichR.v<version>.xlsx`

The files are uploaded as they are, and `prepare` and `publish` compare their
checksums. Other use cases (e.g. `egfr_drug_resistance`) can be added to
`REPORT_DESCRIPTIONS` in the script, then named with `--reports`.

## Tokens

Set these in your shell. The two sites have separate accounts, and both tokens
need the `deposit:write` and `deposit:actions` scopes.

| Use         | Variable               | Create it at         |
|-------------|------------------------|----------------------|
| Testing     | `ZENODO_SANDBOX_TOKEN` | `sandbox.zenodo.org` |
| Real upload | `ZENODO_TOKEN`         | `zenodo.org`         |

## Steps

Replace `1.6.3` with the version being released. Run from the package root.
`<dir>` is the folder the use case script writes to (`path_usecases` in
`use_cases_oncoenrichr.R`).

1. Bump to the release version. The script checks `DESCRIPTION`.

2. Run `use_cases_oncoenrichr.R` with the release code (`oe_release` set to the
   release). The script refuses reports whose HTML or `.xlsx` doesn't record
   this version, or that contain local paths such as `/Users/<name>`.

3. Run the local checks. This prints the description that will go on Zenodo:

   ```bash
   python3 data_processing_code/zenodo_release.py check --version 1.6.3 --report-dir <dir>
   ```

4. Test on the sandbox. The script hasn't run against the real API yet, so do
   this at least once before the first real release. `--new-record` is for a
   sandbox with no copy of the record.

   ```bash
   python3 data_processing_code/zenodo_release.py prepare --sandbox --new-record --version 1.6.3 --report-dir <dir>
   python3 data_processing_code/zenodo_release.py publish --sandbox --draft-id <id> --version 1.6.3 --report-dir <dir>
   ```

5. Create the real draft. This prints a review link and the draft ID, and
   nothing is public yet.

   ```bash
   python3 data_processing_code/zenodo_release.py prepare --version 1.6.3 --report-dir <dir>
   ```

6. Review the draft, then publish with the same `--reports` as in step 5. You'll
   be asked to type `publish 1.6.3`. Published files can't be replaced, only
   superseded by a new version.

   ```bash
   python3 data_processing_code/zenodo_release.py publish --draft-id <id> --version 1.6.3 --report-dir <dir>
   ```

## Options

- `--reports a b`: which example reports to publish (default `myc_network`).
- `--draft-id <id>` with `prepare`: reuse a draft that an earlier `prepare`
  created but didn't finish, instead of starting a new version.
- `--allow-local-paths`: publish even if files contain paths like `/Users/<name>`.
- `--package-dir`: where to read `DESCRIPTION` (default: the package root).
