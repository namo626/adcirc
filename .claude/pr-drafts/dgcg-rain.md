# Rainfall in DG continuity (IM = 5, 6)

# Description

**Depends on the DG continuity PR (#NNN); please review that one first.** This branch is that PR's commits plus two more.

This PR adds rainfall as a source term in the DG continuity equation. The last digit of IM selects the rain model:

- **`IM = 5`**: a constant rate over the whole domain.
- **`IM = 6`**: the R-CLIPER parametric rainfall model (Tuleya et al. 2007). It is driven by the storm track of the Generalized Asymmetric Holland Model (`NWS = 20`): the distance to the storm center and the maximum wind speed.

**Physics**
- **Continuity:** rain is added in `RHS_DG_HYDRO`. It also falls on dry elements, so rain can wet land that starts dry.
- **Momentum:** rain adds mass but no horizontal momentum. The non-conservative momentum equation therefore gets a term −R u/H, which is treated implicitly like linear friction.
- **Mass check:** `&dgControl massCheck` counts rain as a source and writes the cumulative rain volume, so local and global residuals stay at round-off with rain.

**New optional fort.15 namelist `&dgRainControl`** (adcprep passes it through):
- `rainRate` (mm/hr): the constant rate for `IM = 5`.
- `rainMomentum`: turns the −R u/H term on or off.
- `rainStop` (s): when the rain stops. The step containing `rainStop` gets a fractional rate, so the rain volume is exact.

**Code**
- `src/dg_precipitation.F90`: the rain module.
- `read_input.F`, `prep/`: the namelist and the IM digits 5 and 6.
- `dg_integration.F90`: the continuity source and the mass check.
- `momentum2d.F`: the −R u/H term.
- `wind.F`: passes the GAHM storm parameters to R-CLIPER at each node.
- **Docs:** a Rainfall section on the DG continuity page, `IM = 5, 6`, and `&dgRainControl`.

## Type of change

- [ ] Bug fix (non-breaking change which fixes an issue)
- [ ] Bug fix with breaking change (fix or feature that would cause existing functionality to not work as expected)
- [ ] Update to existing feature to add new functionality
- [x] New feature (non-breaking change which adds functionality)
- [ ] Breaking change (feature that would cause existing functionality to not work as expected)
- [ ] Documentation update

# Issue Number

None.

# How Has This Been Tested?

**Stock runs are unchanged.** GWCE runs (IM = 0) give bitwise-identical output from this branch and from `main`. **The DG cases of the previous PR** give bitwise-identical output with and without this PR.

**Rain cases** (serial and 4-rank MPI):

| Case | What it tests | Result |
|---|---|---|
| closed basin, half dry land, 100 mm/hr for 1 h | rain mass balance with wetting | \|ΔV − R A t\| / (R A t) = 4e-12; global error 2e-14·V₀; local residual ≤ 6e-17 m |
| same, then 2 h of drainage (`rainStop`) | stop time mid-step | volume constant after the stop; land drains |
| rain on a dry 200 m plane (Manning) | kinematic-wave solution | steady state: h within 1.3% (relative L2), discharge within 1% |
| same, rain stops at 1.5 t_c | kinematic recession | discharge within 2% while the plane is wet (H0 = 1e-4 m) |

**Mass balance:** the relative global error is at most 1.7e-13, and the local residual per unit area is at most 1.1e-16 m, in all rain cases.

**Lint and build:** pre-commit and the developer-mode build pass as in the previous PR.

**R-CLIPER (`IM = 6`)** has no small test case yet.

# Relevant Publications (if applicable)

- Tuleya, R.E., DeMaria, M., Kuligowski, R.J. (2007). Evaluation of GFDL and simple statistical model rainfall forecasts for U.S. landfalling tropical storms. *Weather and Forecasting* 22, 56–70.
- The DG continuity references in the previous PR.

# Checklist:

- [x] My code follows the style guidelines of this project
- [x] I have performed a self-review of my code
- [x] I have commented my code, particularly in hard-to-understand areas
- [x] I have made corresponding changes to the documentation
- [x] My changes generate no new warnings
- [ ] I have added tests that prove my fix is effective or that my feature works
- [x] New and existing tests pass locally with my changes
- [x] My code is up-to-date and tested with changes from the latest version of `main`

## If any of the above are not checked, please explain why:

The adcirc-testsuite case will follow in a companion PR. The candidate is the closed rain basin: it is small, has an exact volume, and exercises wetting by rain.

# Further comments

- **H0 for rain on land:** use H0 ≈ 1e-4 m (documented). With H0 = 1 mm, dried elements keep an immobile H0 film. That film acts as depression storage, and the recession after the rain dries far too early.
- **The `wind.F` hook runs on every `NWS = 20` run.** It is harmless when rain is off: with no rain model the rate stays zero, and it adds a few operations per node. I can guard it with the rain flag if you prefer.
- **IM digits:** with this PR, the legacy fine-grained rule `IMDig6 > 3 → CBaroclinic` (see the previous PR) starts at a last digit of 7.
