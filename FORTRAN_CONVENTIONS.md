# Fortran conventions for new work on this branch

A working checklist for new features and refactors on the DG-CG branch. The
authoritative rules are upstream's `CONTRIBUTING.md` (also at
https://adcirc.github.io/adcirc/contributing/); section 1 only condenses them.
If the two disagree, `CONTRIBUTING.md` wins: update this file.

This file, like `CLAUDE.md` and `.claude/`, belongs to the research branch and is
not part of upstream pull requests.

## 1. Upstream rules (condensed from CONTRIBUTING.md)

- **New code goes in `.F90` files**, free form, Fortran 2008. Legacy `.F` files
  (fixed form) are exempt from the linters and strict flags, but edits to them
  must keep their form.
- **New features go in a new module.** Add new behaviour as subroutines or
  functions, not inline in long legacy routines.
- **Do not add variables to `GLOBAL`** (`src/global.F`). Pass arguments, or keep
  state in the feature's own module (`protected` public variables plus a setter,
  as `dg_control` does for `dg_cont`/`rainflag`).
- **Modules are private by default** (`private` then explicit `public ::`
  lists). Every procedure has `implicit none`, and every dummy argument has an
  `intent`.
- **`use <module>, only: ...`** everywhere (`-Wuse-without-only`).
- **Doxygen comments** (`!>`, `!> @param[in] ...`) on modules and public
  procedures.
- **Git:** branch names `<username>/<feature>`; linear history (rebase on
  `origin/main`, never merge main in); PRs target `main`; commit messages follow
  `.commit-template` (one-line subject, body wrapped at 72 columns explaining
  what changed and why). Bug fixes also go to the `vXXRelease` branch.
- **Tests:** a new feature needs an acceptance test in
  https://github.com/adcirc/adcirc-testsuite that runs in a few minutes on one
  core, described (with the expected result) in the PR. CI checks that existing
  results do not change beyond compiler round-off.
- **Docs:** user-facing inputs are documented in `docs/` (reStructuredText,
  Sphinx). Announce doc work first in discussion #461 or an issue.

## 2. Tools and exact commands

Pre-commit (`.pre-commit-config.yaml`) blocks PRs until it passes. It lints and
formats only `*.F90` (plus Python, CMake and Dockerfiles):

```bash
pre-commit install                         # once per clone
pre-commit run --files src/my_module.F90   # or: pre-commit run --all
```

- **fortitude** (v0.7.2, `fortitude.toml`): 132-column lines; ignores C003,
  PORT011 and S101. Typical findings: missing `intent`, missing `::`,
  `.eq.`-style operators, unnamed `end subroutine`, unlabelled `cycle` in
  named loops.
- **fprettify** (v0.3.7) with `--strip-comments --c-relations
  --enable-replacement --case 1 1 1 1`: lower-case keywords, procedures,
  operators and constants; `==`/`/=`/`<` instead of `.eq.`/`.ne.`/`.lt.`.
  Do not add files to the hook's `exclude`.
- **ruff** and **ruff-format** for Python (test scripts).

Strict compile (developer mode, GNU): applies to every `.F90` file in each
target and adds `-Werror -Wall -Wextra -Wconversion -pedantic -fimplicit-none
-Wuninitialized -Wsurprising -Wuse-without-only -Wimplicit-procedure
-Winteger-division -Wconversion-extra`. Configure it in a separate build
directory so `build/` stays RelWithDebInfo:

```bash
cmake -S . -B build-dev -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo \
      -DADCIRC_DEVELOPER_MODE=ON -DBUILD_ADCIRC=ON -DBUILD_PADCIRC=ON -DBUILD_ADCPREP=ON \
      -DCMAKE_Fortran_FLAGS=-Wno-error=unused-function
cmake --build build-dev -- -k 0
```

`-Wno-error=unused-function` is only there because upstream's
`harmonic_analysis.F90` has a private, never-called `writeHA` that fails
`-Werror` with gfortran 13 (upstream main fails too). It still prints as a
warning, so check the log for warnings in our files. `-k 0` keeps going past
the first failing file. Fix our files in dependency order (`dg_control`,
`dg_precipitation`, `dg`, `messenger_elem`, `dg_integration`), because one
failing module hides errors in everything that uses it. Unused variables that
only the MPI build uses go under `#ifdef CMPI`, not deleted. `build-dev/` is
listed in `.git/info/exclude`.

To check one new file quickly without a full build (no dependencies on other
modules):

```bash
gfortran -c -std=f2008 -Wall -Wextra -pedantic -fimplicit-none -Wconversion \
  -Wconversion-extra -Wuse-without-only -Wsurprising -Wimplicit-procedure \
  -Winteger-division -Werror src/my_module.F90 -o /tmp/x.o
```

## 3. Project rules the tools do not check

These came up on this branch; none of them is enforced by a linter.

- **Run-time options go in a fort.15 namelist, never environment variables.**
  Copy the pattern of `src/dg_control.F90` (`&dgControl`) or
  `src/dg_precipitation.F90` (`&dgRainControl`): namelist variables private,
  `public, protected` copies, `read_*` called from `read_input.F` *and* from
  adcprep's `prep/read_global.F`, and `write_*` called from `prep/prep.F` so each
  subdomain fort.15 gets the namelist. Validate values on read and `stop 1`
  with a message on bad input.
- **Modules that adcprep links must not depend on `DG`** or other solver
  modules (adcprep does not compile them). Keep option/state modules
  dependency-free.
- **A new source file must be added to every `cmake/*.cmake` target that needs
  it**, including `aswip` if anything `aswip` compiles (e.g. `mesh.F`) uses it.
  Build adcirc, padcirc and adcprep before committing.
- **No exact `==` or `/=` on reals** (`-Wcompare-reals` is an error under
  `-Werror`). Use an ordering test or `abs(a - b) > tol`.
- **Write namelist reals with an explicit exponent width**, e.g.
  `es25.16e3`. Plain `es24.16` writes `-huge(1d0)` as `-1.7976931348623157+308`
  (no `E`), which is not guaranteed to read back.
- **Use double-precision literals** (`1.d-3`, `0.5d0`), not `1e-3`.
- **Fixed-form `.F` files:** keep statements within the legacy column limits
  and use `&` in column 6 for continuations. A `USE GLOBAL, ONLY:` list may
  continue across `#ifdef` blocks: add new `USE` lines *after* the whole list,
  not in the middle (this broke `read_input.F` once).
- **No `GOTO` or numbered `DO` labels in new or touched code**; use `cycle`,
  `exit` and block structure.
- **Diagnostics:** guard serial-only diagnostics for `CMPI`; under MPI, write
  from rank 0 after reducing over owned elements (see the mass check in
  `dg_integration.F90`).
- **Debug-only checks** go under `#ifndef NDEBUG` and must not be needed for
  correctness (release builds define `NDEBUG`).

## 4. Before committing

1. `pre-commit run --files <changed .F90/.py files>` is clean.
2. The developer-mode build is clean for the files you touched.
3. Test cases (`tests/dgcg`, see its README): results are bitwise identical to
   the previous build for refactors, or the change is explained for numerical
   changes. The `massCheck` residual stays at round-off.
4. Serial and MPI (`run_case_mpi.sh 4 ...`) agree bitwise or to round-off.
5. For numerical changes, run the `dgcg-reviewer` agent on the diff.
6. New options are documented in `tests/dgcg/README.md` (and, for upstream,
   in `docs/`).
