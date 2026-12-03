# Smooth Voronoi CAP guide

Start with [the short tutorial](../README.md). Run the commands below from
the project root. This guide describes the maintained MQCPack implementation.

## Recommended automatic run

Build once, then provide a Gaussian binary matrix file containing the geometry,
basis, analytical overlap and real density records:

```bash
make
python3 cap_auto.py molecule.mat --output my_cap
```

The output directory must be new or empty. A successful run writes exactly:

- `my_cap/CAP_molecule_rcut_<cutoff>.mat`: the real, unscaled AO CAP matrix and supporting records.
- `my_cap/CAP_molecule_rcut_<cutoff>.log`: settings, geometry, overlap/CAP matrices, traces and a short
  convergence summary.

For example, `n2_sto-3g.mat` at 9.75 bohr produces
`CAP_n2_sto-3g_rcut_9.75.mat` and `CAP_n2_sto-3g_rcut_9.75.log`.

The driver selects `r_cut` from the supplied density, keeps `r_min=0`, estimates
`r_max`, then checks radial, angular and extent convergence. It does not select
eta unless optional absorption-model calibration is requested. For your own
input, see the [Gaussian input example](../examples/README.md). Run the included
example with `bash examples/run.sh fresh_run` from the project root.

## Reading the log

| Log entry | Meaning |
|---|---|
| `r_cut` | Absorber onset distance, bohr |
| `r_min`, `r_max` | Integration limits, bohr |
| `n_radial`, `n_lebedev` | Final radial and angular resolutions |
| `Analytical Overlap`, `Numerical Overlap` | Reference and integrated AO overlaps |
| `CAP matrix` | Unscaled W; apply `H_eff = H - i eta W` downstream |
| `Numerical CAP Trace` | Trace of W; a summary, not an accuracy test |
| `Quadrature converged` | Whether the automated integration checks passed |
| `overlap_error` | Spectral-norm overlap error in the retained orthonormal space |
| `electron_error` | Error in integrated electron count |
| `tail` | Electrons outside the selected onset |
| `density_expectation` | Initial density expectation `Tr(P W)` |
| `Overlap directions retained` | Basis directions kept after overlap thresholding |
| `Exit status` | 0: requested checks pass; 2: failure; 3: absorption-capacity rejection |

The normal log omits internal hashes and per-run progress. The matrix file
contains the analytical overlap, numerical overlap, and unscaled CAP matrices.
Add `--diagnostics` to retain full convergence/provenance artifacts.
On convergence failure (exit 2), the normal run leaves `CAP_<input-stem>_failed.log` without
publishing a final matrix.

Converged integrals do not establish a molecular resonance or successful
propagation. Resonance analysis is a separate workflow in the
[resonance guide](resonances.md); full automation options are in the
[automation guide](automation.md).

## Definition

Following Sommerfeld and Ehara, JCTC 11, 4627–4633 (2015), equations 6–8
([paper](https://doi.org/10.1021/acs.jctc.5b00465)):

```text
d_A  = |r - R_A|                            (or max(0, |r - R_A| - s_vdW * R_vdW,A) with --vdw_shift)
w_A  = [d_A² - min_B(d_B²) + a²]^-2
r_WA = sqrt(sum_A(w_A d_A²) / sum_A(w_A))
W(r) = profile(max(0, r_WA - r_cut))        (default: quadratic s²)
W_mu,nu = integral chi_mu(r) W(r) chi_nu(r) d³r
H_eff = H - i eta W
```

Supported `--profile` forms for `s = max(0, r_WA - r_cut)`:

- `quadratic` (`quad`, default): `s²`
- `cubic`: `s³`
- `quartic`: `s⁴`
- `power` (`--power P`, `P >= 1`): `s^P`
- `capped` (`krause_schlegel`, `ks`; `--cap_max W`, default `10` Ha): `min(W_max, s²)`
- `manolopoulos` (`tfcap`; `--cap_width L`, default `r_max - r_cut`): Manolopoulos (JCP 117, 9552, 2002) eq. 17, clamped at `s / L <= 0.95`

When `--vdw_shift` (or `--vdw_scale S`) is enabled, atomic distances are shifted by scaled Bondi/Mantina/Alvarez van der Waals radii (`Z = 1..118`).

The paper's smoothing parameter is `a=1 bohr`. The implementation rescales
weights before taking their ratio to avoid large inverse powers. It evaluates
contracted Gaussian AOs through MQCPack, including SP, Cartesian, and real-pure
shells. Gaussian S–I conventions are covered by live overlap tests. It does
not apply eta or perform resonance searches or AO-to-MO transformations.

## Options

Run directly on a Gaussian `.mat` file (automatically selecting `r_min=0`, basis-tail `r_max`, density-tail `r_cut`, and MQCPack's built-in Lebedev grid), or override any parameter by hand:

```bash
./noCAPs2withCAPs molecule.mat
./noCAPs2withCAPs molecule.mat --r_min 0 --r_max 24 --r_cut 4.0 --vdw_shift --profile quadratic
```

| Option | Meaning | Default |
|---|---|---|
| `MATRIX.mat` or `-f FILE` | Gaussian `.mat` path directly, or list file (`1`, then `.mat` path) | required |
| `--output FILE` | Override standalone matrix filename | derived from input and cutoff |
| `--r_min X` | Radial lower limit, bohr | auto (`0`) |
| `--r_max X` | Radial upper limit, bohr | auto (basis-tail estimate) |
| `--auto_rmax` | Explicitly select automatic `r_max`; exclusive with `--r_max` | on unless `--r_max`/`--mapped_radial` |
| `--r_cut X` | CAP onset distance, bohr | auto (pilot density-tail quantile, fallback `3` or `2` with `--vdw_shift`) |
| `--auto_rcut` | Explicitly select automatic `r_cut`; exclusive with `--r_cut` | on unless `--r_cut` |
| `--density_tail X` | Electron-tail budget for automatic `r_cut` | `1e-5` |
| `--smoothing_length X` | Positive Voronoi smoothing length `a`, bohr | `1` |
| `--vdw_shift` | Shift atomic distances by Bondi/Mantina/Alvarez vdW radii | off |
| `--vdw_scale S` | Scale factor for vdW radii (implies `--vdw_shift`) | `1` |
| `--profile NAME` | Radial profile: `quadratic`, `cubic`, `quartic`, `power`, `capped`, `manolopoulos` | `quadratic` |
| `--power P` | Exponent for `power` profile (`P >= 1`) | `2` |
| `--cap_max W` | Ceiling in hartree for `capped` (Krause–Schlegel) profile | `10` |
| `--cap_width L` | Absorber width in bohr for `manolopoulos` profile | `r_max - r_cut` |
| `--n_radial N` | Radial points | `500` |
| `--n_lebedev N` | Lebedev points (MQCPack built-in `<=2030`, bundled `lebedev/` up to `5810`) | `1454` |
| `--lebedev_grid FILE` | Explicit angular table file | optional (auto) |
| `--mapped_radial` | MQCPack semi-infinite mapped Gauss–Legendre radial rule | off |
| `--radial_scale R` | Mapping scale in bohr for `--mapped_radial` | `2` |
| `--becke_grid` | Atom-centered MQCPack Becke-1988 integration | **on** |
| `--centroid_grid` | Older shared molecular-centroid grid | off |
| `--equidistant_radial` | Composite Simpson comparison rule | off |
| `--validate` | Overlap, symmetry, eigenvalue and closure diagnostics | off |
| `--unit_potential` | Integrate `W=1` for validation | off |
| `--help` | Built-in usage | — |

Paths in the list are relative to the process working directory. Angular table
rows are `azimuth_degrees polar_degrees normalized_weight`, with weights summing
to one. The program applies `4*pi` once. Only positive angular weights are
accepted; Lebedev rules with negative weights are rejected. Lengths must be
finite. Invalid input fails instead of writing a new result.

## Grid choice and convergence

Use `r_min=0`. By default, identical finite radial/angular rules are centered
on each atom and partitioned with MQCPack's original Becke radii and weights.
`--becke_grid` explicitly selects this default. `--centroid_grid` instead
centers a common spherical grid at the arithmetic mean of nuclear positions. The radial bounds then refer to each atom. All AOs share
the resulting quadrature: `W = sum_g weight_g W(r_g) chi_g chi_g^T` is positive
semidefinite up to roundoff. There is no pair screening or eigenvalue clipping.

The potential is still smooth Voronoi in both modes; Becke weights partition
the integration domain only. This differs from the paper's primitive-product
centered quadrature. The paper's reported accuracy cannot be assumed for these
grids. The default Becke grid resolves tight cores much better in the tested
molecules. Its radii lookup rejects ghost centers or unsupported elements;
coincident centers are also invalid. Neither mode is certified here for ECPs,
ghost-center CAP definitions, or arbitrary large/extended systems.

For the supplied small molecules, start with Becke, 1202 angular points,
300 radial points, and `r_max=24`. Verify at 3470 angular and 500 radial points
and larger extent. Tight-core overlap convergence does not establish CAP-tail
convergence; compare the entire W matrix. The automatic driver performs independent radial/angular/extent refinements
and joint checks; see [automation](automation.md).

`--auto_rmax` is enabled by default unless `--r_max` or `--mapped_radial` is
supplied. It estimates an initial radius for each shell from
`sqrt((50+2*l)/(2*alpha_min))`, adds the shell-center distance to the centroid
in centroid mode or the largest distance to any atom-centered grid in Becke
mode, and takes the maximum over shells. This conservatively encloses these
estimated primitive-tail regions, but is **not a rigorous integral error
bound**: contraction coefficients, CAP growth, and radial resolution still
need convergence tests. The chosen radius is printed; explicit `--r_max` and
`--auto_rmax` together are rejected.

`--auto_rcut` is also enabled by default unless `--r_cut` or `--unit_potential`
is supplied. When a real RHF/ROHF/UHF density is present in the `.mat` file, a
fast pilot Becke grid (`150` radial × `302` Lebedev points) integrates the
density tail against `--density_tail` (default `1e-5` electrons), rounds up to
`0.25` bohr, and adds a `0.25`-bohr safety margin; otherwise it falls back to
`3.0` bohr (`2.0` bohr with `--vdw_shift`). Explicit `--r_cut` and `--auto_rcut`
together are rejected.

`--mapped_radial` integrates over `(0, ∞)` using MQCPack's semi-infinite mapped
Gauss–Legendre rule with scale `--radial_scale` (default `2` bohr); it cannot
be combined with `--r_max`, `--auto_rmax`, `--equidistant_radial`, or
`--r_min > 0`.

Diffuse functions need a larger extent. A useful initial tail estimate is
`sqrt(50/(2*alpha_min))` bohr; for the centroid grid also include the largest
atom–centroid distance. This is a starting estimate, not an error bound.
Increase radial resolution when increasing the extent. Atom-centered finite
spheres also omit some partitioned tail contributions: converge their radius.

Negative eigenvalues at machine precision are normal numerical roundoff.
Significant negatives fail validation. A coarse positive grid can still give
an inaccurate positive matrix. The reported symmetry check is a consistency
check; use Gaussian overlap and convergence as independent accuracy checks.

## Output and performance

The standalone executable writes `CAP_<input-stem>_rcut_<cutoff>.mat` in
the working directory. The input basename is used without its extension;
cutoffs use up to six decimal places without trailing zeros. Redirect standard
output to your chosen log filename. Preserve files before repeating a run
with the same input name and cutoff. Records are analytical overlap, numerical overlap, and the unscaled
CAP under generic/alpha/beta names (written with `storage='full'` when the CAP
matrix is zero within `1e-10`; the legacy `APO Vector` record has been removed).

AO evaluation uses a precomputed zero-allocation shell evaluator populated
from MQCPack's `loadGTOBasisSet` with safe shell-extent screening
(`r² > (60 + 2l) / alpha_min`), batched OpenMP parallelization,
BLAS `DSYRK` Gram-matrix accumulation, active-point compaction (`W > 0`),
and deterministic block-order reduction so results are bit-for-bit independent
of `OMP_NUM_THREADS`.

`make` uses `-O3` without fast-math. Start with 2–4 OpenMP threads and
`MKL_NUM_THREADS=1`; more threads can increase overhead for small systems.
`make strict` enables runtime checks and replaces the production executable;
run `make -B all` afterward to restore the optimized build.

## Validation and dependencies

`bash tests/run_validation.sh` builds with bounds checks, executes current
Gaussian/analytic/PSD/record/thread/input tests, and restores the optimized
binary. Python tests also retain some explicitly historical archived-log
checks. Gaussian fixtures can be regenerated with
`bash tests/gaussian/run_gaussian_references.sh` (serial jobs).

Uses MQCPack 26.9.3 `loadGTOBasisSet`, `MQC_CGTF_REAL_PURE`,
`setup_quadrature_gauss_legendre1d`,
`setup_quadrature_gauss_legendre_semi_infinite`, `setup_lebedev_angular_grid`,
`lebedevRuleIsSupported`, `becke1988_radii_from_atomic_numbers`, and
`gridBeckeMolecular`, plus MQCPack Gaussian I/O, constants, matrices, and
eigensolvers. See the
[MQCPack release notes](https://github.com/MQCPack/mqcPack/blob/master/releaseNotes.txt).
The local library's Gaussian pure transformations and Cartesian ordering were
validated through I; adding library calls without supported semantics is not
necessary. No changes to the shared MQCPack installation are required.

See [automatic parameter selection](automation.md) for
reflection tests, r_cut selection, and the distinction between integration
extent and the spatial reach of the basis.

## Automatic workflow

Use `cap_auto.py` for density-based onset initialization and independent plus
joint numerical refinement. `cap_reflection.py` supplies model scattering and
adaptively refined propagation checks. See [usage](automation.md) and
[validation summary](validation.md), including deliberate rejection of
insufficient molecular basis capacity.
