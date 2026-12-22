# Development guide

## Repository layout

| Directory | Contents |
| --- | --- |
| `src/core/` | Survey data, file formats, numerical analysis and coordinate calculations; no Qt dependency. |
| `src/app/` | Application entry point, main window, project files and workspace orchestration. |
| `src/ui/analysis/` | Analysis tabs: profiles, neighbouring stations, maps, fits and period layout. |
| `src/ui/dialogs/` | Import/export, coordinates and topography dialogs. |
| `src/ui/masking/` | Manual/group masking and automatic mask settings, review and navigation. |
| `src/ui/maps/` | Geographic rendering, background layers and shared-map interaction. |
| `src/ui/plots/` | Transfer-function and profile plotting components and styles. |
| `src/ui/workspace/` | Tabs, ribbon controls, view state, station presentation and undo history. |
| `src/ui/` | UI utilities and survey report generation shared across these areas. |
| `resources/icons/` | Bundled SVGs, Qt resource manifest and icon license notices. |
| `tests/` | Regression tests and small input fixtures in `tests/data/`. |
| `cmake/` | Dependency discovery and configuration. |
| `scripts/` | Dependency download, portable packaging and geographic-data preparation. |
| `packaging/` | Pinned release environments and dependency source manifest. |
| `docs/` | User and developer documentation. |

Keep `.h` headers beside their `.cpp` implementations. Use paths relative to
`src` in project includes, for example `core/MTSurveyData.h` or
`ui/workspace/WorkspaceView.h`; do not add the repository root as an include
directory. Designer `.ui` forms stay beside their owning implementation.
Generated Qt files belong in the build directory. New application files should
be listed explicitly in `src/CMakeLists.txt`, and tests in `tests/CMakeLists.txt`.

The root `CMakeLists.txt` configures dependencies and delegates to those two
directories. The `editools_data`, `editools_qcustomplot` and `editools_ui` targets
retain their existing dependency boundaries. Executables remain in the build
root (`Release/` for a multi-configuration generator), so packaging commands and
test executable names remain stable. Build outputs, downloaded dependencies,
external map datasets and personal survey projects are not source-tree assets.

## Survey data and commit privacy

Keep field data outside the checkout or under the ignored top-level `data/`
directory. Use `results/`, `output/` or `exports/` for local work. The ignore
rules cover common survey, project and inversion formats, including EDI and
the receiver and frequency files that accompany exports. Plain text responses
can have arbitrary names, so keep them in one of these directories.

Before sharing changes, review `git diff --cached --name-status` and the
contents of any new fixtures or screenshots. Ignore rules do not protect
already tracked files. Use synthetic data for new tests. Identify the source
and usage terms for any public demonstration data.

To keep a personal address out of future commits, copy the noreply address
from your GitHub email settings and run
`git config --local user.email "YOUR_NOREPLY_ADDRESS"` in this checkout.
Check both `git var GIT_AUTHOR_IDENT` and `git var GIT_COMMITTER_IDENT` locally.
This setting applies to this clone and leaves earlier commits unchanged.

## Historical icons

The original v1.0 tree included four PNG files under `resources/icons/`
(previously `Icons/`). They are absent from the current tree. Each file
matches the corresponding `designer_`-prefixed file byte for byte in
`tools/designer/designer/images/` in the
[Qt/X11 Free 3.3.8b archive](https://download.qt.io/archive/qt/3/qt-x11-free-3.3.8b.tar.gz.mirrorlist).
The archive SHA-256 is `1b7a1ff62ec5a9cb7a388e2ba28fda6f960b27f27999482ebeceeadb72ac9f6e`.

| Historical file | SHA-256 |
| --- | --- |
| `fileopen.png` | `719db9effa8327d10a581ed2aa17a67b220072bc0488f898f61f493e816aca9a` |
| `filesave.png` | `4fd8834ef74d405afa1ee00a3d46a0c7f133a7c6e40deed65c5845566395d172` |
| `help.png` | `46655eb9fab763a91c9e60ef95f14395a19255aa71d3be5d690073ba202bbdd2` |
| `print.png` | `4d588c119610356fa5630040cb108def6647138ac4d07f3e44664debb84779f2` |

Qt Designer's `designer.pro` lists all four images. Its `mainwindow.cpp`
credits Trolltech ASA (2000–2008) and identifies GPL versions 2 or 3 for
that source file. The PNGs contain no separate license statement.
See the [current Fluent icon notices](../resources/icons/fluent/README.md)
for the SVGs in use today.

## Workspace implementation

The application uses one `MainWindow` per survey. The station table and shared
map host sit outside `WorkspaceTabs`. The pinned TF view and analysis views sit
inside it. The application code in `src/app/` separates these responsibilities.

- `ProjectSession` owns the survey, responses, history and saved-state comparison.
- `StationNavigator` maintains the station table, selection and coordinates.
- `WorkspaceController` creates views, switches the shared map and ribbon
  context, and restores the tab arrangement.
- `MainWindowRibbon.cpp` groups shared actions into permanent and TF pages.

`SurveyHistory` records mask changes, station changes and removed periods
individually. Interpolated imports also restore their source and audit. Terrain
edits share the raster and record changed elevations and display settings.
`AutoMaskJob` works from an immutable snapshot. The UI cancels pending work
and rejects obsolete results when the survey or selection changes.

Profile controls, map interaction, sections, strike diagrams, and export
are in `src/ui/analysis/profile/`. The profile uses the shared survey map
while on screen and creates a separate plot only for PDF rendering.

## Adding or changing an analysis

Derive from `WorkspaceView` and add the view to `createWorkspaceView` and the
workspace kind list. Keep existing kind identifiers stable: project files use
them to restore tabs. Use local pointers during construction; each tab owns its
analysis instance, so opening multiple views must not rely on a singleton window.

Override `refreshData` to receive the shared survey and calculated responses.
Survey edits mark views dirty; the active view refreshes immediately and other
views refresh on activation. `WorkspaceView::refreshSurvey` retains plot ranges
when the coordinate frame is unchanged. It discards pending ranges when the
frame changes. Views that compute plots later override `hasDeferredPlots` and
call `restorePendingPlotRanges` when the refreshed plots are ready.

Override `selectStation` when the view follows the main station table. Emit
`stationActivated` for navigation originating inside the view; avoid emitting it
from `selectStation`, which would feed the same selection back to the main window.

## Shared map and ribbon ownership

Use `setCentralMaps` for geographic plots that replace the survey map in the
shared map area. The view retains ownership even when the main window reparents
those widgets. `centralMapCoordinates` supplies the station-table coordinate
frame. Multiple registered maps use the ribbon selector, with only one displayed.

Profile and neighbour views instead draw overlays on the survey map. Their
`setSharedMapActive` implementations enable only the active tab's overlay.
`SharedMapInteraction` captures and restores the map's cursor and interaction
flags. Deactivate the previous view before activating the next one, so the next
view captures the original settings. Overlay callbacks must check whether their
map interaction is active. The helper also tolerates the map being destroyed
first during shutdown.

`addToolGroup` moves controls into view-owned ribbon pages. The ribbon borrows
these pages while the tab is active; it does not become their lifetime owner.
Pass explicit labels and editors to `addToolGroup`. Use `control<T>` to locate editors or maps that have been reparented, and
`setToolVisible` to show or hide an editor together with its label.

## Saved state and checks

`src/app/ProjectFile.cpp` reads and writes the binary `.mtd` archive. Preserve
field order and Boost object boundaries when adding a version. Only unmarked
files use the legacy survey-first layout. The workspace JSON uses its own
schema version inside the archive. Format 11 stores independent scalar
uncertainties. The Boost class versions for station and survey data govern
how older archives recover those errors.
When available, the optional `ediEmptyErrors` workspace field retains the
declared EDI missing marker in standard-error units for each station and
each saved resampling layer. The optional `stationMarkers` field uses the same
layer and station keys for shape, RGB color, size and legend label. The project
reader separates both fields from the UI state. The binary station layout
remains unchanged. Older versions can read the survey and omit both fields
when saving. Terrain visibility remains part of the survey's topography style.

The Windows x64 and Linux x86-64 Boost headers differ in the width of
`long`. The reader accepts that difference because the project payload
contains no native `long` fields and both systems use 64-bit collection sizes.
Keep that constraint in mind when adding serialized fields.

`src/ui/workspace/WorkspaceState.cpp` implements the common state format for editors, plot
ranges, splitters, internal tabs, and list/tree checkboxes. Keep widget object
names and station/response `Qt::UserRole` identities stable across refactors.
The plot traversal includes maps displayed outside the tab. Restoration blocks
editor signals, then runs the view's state-refresh callback. Domain-specific
state, such as profile vertices, remains in the derived view.

For period and station RMS maps, `SurveyMapPlot` keeps the requested bounds
separate from the padding for equal axis scales. Workspace snapshots store the
requested bounds and the map's rendered coordinate frame in `plots`. An inactive
tab can still use the old origin until the next refresh. On restore, keep the
initial survey fit if the frame changed or the bounds contain no stations.
Older snapshots omit `mapFrame`, so the station check also covers them.

Run the full CTest suite after changing workspace lifecycle or ownership.
`command_ribbon_test` covers dirty refresh, coordinate changes, deferred zoom,
selection restoration, command search and shared-map lifetime. The suites in
`tests/workflows/` cover project saving, navigation, response plots, linked
masks, TF view, fit statistics, period maps, station markers, topography
visibility and reports. The optional
`manual_response_run` target is excluded from automated builds and tests. Profile,
survey-workflow, and auto-mask tests cover the individual analyses.
From `build/Release`, run
`ctest -C Release -R "period_resampling|edi_import_interpolation|group_mask"`
for the independent resampling, import and group masking tests. Build and
portable-runtime checks should pass on both Linux and Windows before updating
the release packages.

### Reproducing an auto-mask score

The [decision rule](../src/core/AutoMask.cpp) uses fixed weights. For each
eligible check except Rho+, let `r` be the measured score divided by the
configured threshold. The contribution for severity is
`round(35 × min(1, r − 1))`. Only flagged checks contribute.

| Check | Base points before severity | Additional evidence |
| --- | ---: | --- |
| Period | 50 | Add 5 per additional supporting window. Subtract 20 when every available wider window disagrees and at least one exists. |
| Neighbours | 50 | Only the departure after local trend removal qualifies. |
| Noisy band | 55 | Add 5 if the median error inside the band is at least twice the larger flanking error. |
| Uncertainty | 60 | Add 5 for three or more consecutive exceedances in the same channel. |

Take the largest of the first three contributions. Add 5 per extra eligible
response flag, including a supported isolated Rho+ misfit, up to 10 extra
points. Compare this total with the uncertainty contribution and keep the
larger value. Add 15 when both response and uncertainty checks contribute.
Cap the result at 100. Apply the **Min flags** and **Score ≥** requirements
to the result. A review-only flag provides no points or votes.

Under the native policy, a tipper error set to **Review only** cannot
contribute an uncertainty or elevated-band bonus. The complex peak test
combines the centre error and both weighted endpoint errors in quadrature,
using the larger scalar error of each pair. A peak at the edge of a segment
must also depart from each flank by more than the absolute threshold.
Neighbour disagreement or a peak above 75% of the sigma cutoff after
taking the larger of project and matched EDI errors corroborates it.
This test never adds a second period vote.

The [source index](../src/core/AutoMaskSource.cpp) projects evidence to
verified grid targets. A displayed score comes from one contributing
measurement. Votes from different endpoints never accumulate. The default
selection and the expanded edit plan drive TF preview, batch and review.
Run `ctest -R auto_mask_native --output-on-failure` for the diagnostic,
projection, audit, manual exception and linked Undo checks.

### Auto-mask regression benchmark

Run `ctest -V -R auto_mask_benchmark` from the build directory (add
`-C Release` for multi-configuration builds). The test generates half-space
and layered XY responses, then assesses the same nine cases with five
neighbours and with none. Each preset sees 450 points, including 42 injected
spikes, oscillations and high-error observations. The output separates missed
injections, false selections and false selections at endpoints. Review-only
rows count as unchecked. The fixtures test specific failure modes and cannot
predict accuracy on field data.

The default Balanced setting selects 38 of the 42 injected problems and
none of the 408 clean points in this suite. The four unchecked injections
are isolated endpoint spikes. The local fits need periods on both sides.
`auto_mask_test` also exercises circular phase, complex tippers, masked gaps,
score and vote thresholds, manual overrides, mask links, cancellation and Undo.

### Finite-band dispersion checks

The [Causality tab](analysis.md#causality-and-dispersion) and Native mask
review call the same Qt-independent function in `src/core/Dispersion.cpp`.
[Jones (1980), §5.1.2](https://www.mtnet.info/papers/ClassicPapers/Jones_1980_ZGeophys.pdf)
discusses testing the imaginary part of a geomagnetic response against
its Hilbert transform prediction over a limited frequency range. The MT
relations here follow [Zorin et al. (2020), Part I, equations 2–4](https://link.springer.com/article/10.1186/s40623-020-1133-4).
[Part II](https://link.springer.com/article/10.1186/s40623-020-01273-4)
describes physical cases where one or both relations fail.

Use the $e^{+i\omega t}$ convention, with $\omega=2\pi f$ and impedance in
ohms. Take $F=Z/\sqrt{i\omega\mu_0}$ for impedance and $F=T$ for a tipper
component. Negate YX before either comparison. For DR-I the driving value
$g$ is $\Re F$ and the observable is $\Im F$. For DR-II use
$g=\ln|F|=\tfrac12\ln\rho_a$ and compare the predicted phase with the
quadrant-preserving impedance phase. Skip DR-II near zero amplitude.

With $x=\ln(\mathrm{period})$, define

$$
P(u)=\int_0^u \frac{\ln\coth(|v|/2)}{\pi}\,dv,\qquad
w_{ij}=\frac{P(x_{j+1}-x_i)-P(x_j-x_i)}{x_{j+1}-x_j}.
$$

The prediction is $\sum_j w_{ij}(g_j-g_{j+1})$. Reversing the usual
log-frequency axis accounts for the sign. Add $\pi/4$ for DR-II to undo
the impedance rotation, then choose one polarity for the whole band
by maximizing the sum of cosines of the interior phase residuals.
Including edge estimates leaves this choice unchanged. For bands
with only provisional estimates, use all the estimates for this choice.
Wrap differences modulo $2\pi$ and convert angular outputs to degrees.
An ideal half-space gives constant $F=\sqrt{\rho}$, zero imaginary
prediction and 45° impedance phase for either off-diagonal after sign
correction.

This integrates a piecewise linear input on the actual log periods.
The odd primitive uses an integrated log series near zero and an
exponential series elsewhere. $P(\infty)=\pi/4$, so the fraction covered
in a band $[x_0,x_n]$ is $2[P(x_n-x_i)-P(x_0-x_i)]/\pi$.
At either endpoint one term vanishes, giving at most 50% coverage.
Interior tests require two samples and the configured margin on each
side. **Check edges** evaluates the remaining valid periods separately.
If there is no interior, require five samples spanning at least one
decade, enough for two half-decade trends. Each component keeps its
own band boundaries and exclusions.

The prediction extends $g$ flat beyond the endpoints. For comparison,
let $m_L,m_R$ be the slopes from each endpoint to the first sample
at least half a decade inside the band. Continuing these slopes changes
the prediction in native units by
$-m_L[\pi/4+P(x_0-x_i)]-m_R[\pi/4-P(x_n-x_i)]$.
The CSV column `trend_prediction` includes this change, using the same
polarity and angle convention. The review decision uses the flat
prediction with two **heuristic** allowances for numerical sensitivity.

- **Tails** multiply the omitted kernel integral on each side by twice
  the absolute slope from the half-decade calculation. For edge estimates
  only, also compute slopes over at least a quarter decade and use the
  larger absolute slope at each end. This guards against a turn cancelling
  in the longer secant. Add both contributions.
- **Interpolation** estimates curvature from adjacent divided differences.
  At each interval midpoint, use the mean of the two nodal curvatures
  to estimate its quadratic departure from the straight line. Integrate
  the two new segments and sum the absolute changes to the prediction,
  scaled by 4/3 for second-order refinement.

For each period, use first-order propagation from independent effective
standard errors of the measured real and imaginary scalars. The residual
derivative for scalar $a_j$ is
$\delta_{ij}\partial_a y_i-(w_{ij}-w_{i,j-1})\partial_a g_j$,
where $y_i$ denotes the observable and weights outside the band are zero.
This keeps the same-period covariance introduced by rotation or taking a
complex logarithm. Sum squared error-weighted derivatives, then take the
square root. Cross-frequency correlations and scalar covariance in the
original estimates are unavailable. A flag requires
$|\Delta| > A_{\rm tail} + A_{\rm interpolation} + k\sigma_\Delta$.
The allowances and the default $k=4$ have no calibrated false-positive
probability. They are implementation choices separate from the published
dispersion equations.

Run `ctest -R "dispersion|causality|survey_workflow" --output-on-failure`
for the analytical, endpoint, uncertainty, gap, resampling, component
visibility, project restoration and audit checks.
The synthetic all-pass example tests that a causal non-minimum-phase
response can satisfy DR-I while failing DR-II.

For a field check, load the 55 EDI files in the
[Mountain Home archive by Peacock and Gasperikova (2020)](https://gdr.openei.org/submissions/1249)
without resampling. Use both checks at all enabled sites with the four
default components, a minimum of one decade on each side, a maximum
period ratio of 3, a 4σ review threshold and the default original error
limit. The archive used here had SHA-256
`04fddfe78d68b6db2fdd659f99f40dd752cc9093d1c37f8fcd1499af735f0403`.

| Floor applied to the original survey | Interior tests | Interior flags | Optional edge estimates | Edge flags |
|---|---:|---:|---:|---:|
| Reported errors | 9,987 | 1,761 | 6,551 | 428 |
| 2% | 9,987 | 542 | 6,551 | 109 |
| 5% | 9,987 | 225 | 6,551 | 37 |

These are counts by station, component, relation and period. The two
relations can flag the same measurement. The counts illustrate sensitivity
to the uncertainty model. They do not measure error rates or establish
which floor to use. The field files remain outside the test fixtures.

## Rebuilding v1.4

Check out the `v1.4` tag. This release uses the same dependencies as v1.0 through v1.3,
including Qt 6.8.3, Boost 1.84.0, GDAL 3.10.2, PROJ 9.5.1, QCustomPlot 2.1.1
and Eigen 5.0.0. These releases share the Conda environment files
[linux-v1.0.txt](../packaging/linux-v1.0.txt) and
[windows-v1.0.txt](../packaging/windows-v1.0.txt). Create an environment using
`conda create -n editools --file packaging/linux-v1.0.txt` (or the Windows file),
then `conda activate editools`. On Windows, use a Visual Studio 2022 x64 Native
Tools command prompt with MSVC 19.44. The Linux environment supplies GCC 14.3.

Download the two compile-time source libraries with Python 3.9 or newer, then
extract them using CMake on either platform.

```sh
python scripts/fetch_sources.py
cmake -E make_directory build/vendor
cmake -E chdir build/vendor cmake -E tar xzf ../sources/QCustomPlot.tar.gz
cmake -E chdir build/vendor cmake -E tar xzf ../sources/eigen-5.0.0.tar.gz
```

For the [configure command](../README.md#building), use `-G Ninja`,
`-DQCUSTOMPLOT_PATH=build/vendor/qcustomplot` and
`-DEIGEN_PATH=build/vendor/eigen-5.0.0`. Set `CMAKE_PREFIX_PATH` to the active
environment (`$CONDA_PREFIX` on Linux, `%CONDA_PREFIX%/Library` on Windows).
With the pinned Linux environment, also pass
`-DOPENGL_INCLUDE_DIR="$CONDA_PREFIX/include"` to use its OpenGL headers.
Use a fresh build directory when changing compilers or environments.

When running the unbundled Windows build or CTest, make the pinned environment's
runtime DLLs and Qt plugins available. For this Qt build, set
`QT_PLUGIN_PATH=%CONDA_PREFIX%\Library\lib\qt6\plugins` in the activated command
prompt. Use a matching MSVC runtime. An old build directory may contain runtime
DLLs or a `qt.conf` that a fresh directory does not have. Portable packages
include their own runtime libraries and plugin configuration.

[sources-v1.0.json](../packaging/sources-v1.0.json) records verified upstream source
URLs and SHA-256 hashes, plus the exact distributed runtime packages. The downloader verifies every hash. Use
`--dependencies` to retrieve the larger runtime
library source archives when needed. Dependency build recipes and patches are
in `info/recipe` inside the listed Conda packages. In `.conda` ZIP archives,
look in the `info-*.tar.zst` member. Older packages use `.tar.bz2`.
The app sources, dependency source locations and build instructions are available
from the repository; no combined source download is required to build the app.

## Building portable packages

`scripts/package_portable.py` assembles a release executable and its matching
Conda runtime into a fresh directory. It requires Python with PyYAML, plus
`patchelf` on Linux or `pefile` for Windows. Run it with `--help` for the required
build, dependency-cache and source-directory arguments. Build each executable
on its target OS. Keep the extracted Conda package cache and the downloaded
archives until packaging finishes. If an explicit install omits license names
or SHA-256 values, the packager reads the package index and hashes the cached
archive. Windows builds use `%SystemRoot%/System32` by default.
For Windows DLL inspection from WSL, specify `--system /mnt/c/Windows/System32`.
Pass `--map-data` the directory generated by `scripts/pack_natural_earth.py`;
the packager verifies its checksums and includes its notice in `licenses.zip`.
Set `--source-ref` to the matching public tag or commit (for example `v1.4`).

Runtime packages contain the app, required libraries and data, a short
`README.txt`, and `licenses.zip`. The archive contains the application license,
dependency notices and version information. Keep it with the package. It need
not be extracted to run the app. Documentation stays in this repository, and
release checksums are supplied beside the download archives. Releases link to
the matching repository tag and dependency source index. Keep these source
locations and build instructions available when redistributing the binaries.
The libraries remain dynamically linked and replaceable.
