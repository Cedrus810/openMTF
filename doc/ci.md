# CI and local checks

The normal CI path does not need Fortran, the Multiwfn binary, upstream example files, or reference data.

```sh
python3 tools/ci/run_checks.py --build-dir /local/scratch/openmtf-ci --jobs 8
```

This configures and builds the project, runs CTest (Catch2, Python API, parity rule tests, and the self-contained smoke test), checks the command registry against CLI/Python/docs, and checks changed-file formatting. Reports are written to `<build-dir>/ci-reports/` by default.

Useful options:

```sh
# Full CLI/Python behaviour cases when the upstream examples are available.
python3 tools/ci/run_checks.py --api-fixture /path/to/examples/H2O.fch

# Check formatting against a git base revision.
python3 tools/format/check.py --base origin/main

# Optional full reference parity; requires a populated reference-data root.
python3 tools/ci/run_checks.py --refroot /path/to/openMTF_p0 --full-parity
```

`tests/data/minimal.wfn` is a small synthetic fixture distributed with openMTF. Tests that require upstream Multiwfn examples skip explicitly when those files are absent; set `OPENMTF_TEST_EXAMPLES` to the examples directory to run them locally.

The GitHub Actions workflow runs format and build/test jobs on pull requests and pushes. Full parity is a manual `workflow_dispatch` job on a self-hosted runner labelled `openmtf-reference`; it is skipped unless a reference root is supplied.
