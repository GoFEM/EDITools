# EDI Tools

EDITools is a desktop application for inspecting, editing and exporting
[magnetotelluric](https://en.wikipedia.org/wiki/Magnetotellurics) surveys in
the [SEG Electrical Data Interchange (EDI) format](https://pubs.usgs.gov/of/2003/of03-056/Data/Edistd.doc).

[Download for Linux or Windows](https://github.com/GoFEM/EDITools/releases) · [Getting started](docs/getting-started.md) · [User guide](docs/README.md) · [Build from source](#building)

![EDITools showing Rho+ fits, automatic mask review, linked masks, tipper and phase-tensor maps over terrain, and a southwest–northeast profile with rose diagrams](docs/media/editools-workflow.gif)

Data reference: Peacock, J., & Gasperikova, E. (2020), [Magnetotelluric Data from Mountain Home, ID](https://doi.org/10.15121/1666377), USGS / Geothermal Data Repository, licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The demo uses a subset of the public survey. See the [animation credits](docs/media/editools-workflow-credits.txt) for data preparation and map-source attribution.

## Working with a survey

- [Review transfer functions](docs/getting-started.md#transfer-function-view) alongside a sortable station table and a shared map. Open named analysis tabs and adjust the active view from the [ribbon](docs/getting-started.md#command-ribbon). Press **Ctrl+K** to find a command or setting.
- [Edit and mask data](docs/editing.md) with paired XY/XX and YX/YY edits, optional impedance and phase-tensor links, automatic previews and undo.
- [Review mask findings](docs/editing.md#mask-diagnostics) on the original measurements and trace each proposed edit to the current period grid.
- [Check causality and minimum phase](docs/analysis.md#causality-and-dispersion) on the original periods. Overlay components, inspect provisional band-edge estimates and review discrepancies across stations.
- [Review errors by period](docs/editing.md#error-floors-and-large-errors) and preview how a minimum or an optional upper cutoff affects impedance and tipper uncertainties.
- [Compare responses](docs/analysis.md), inspect neighbouring stations and review RMS residuals.
- [Map phase tensors and induction arrows](docs/maps.md) over geographic layers or downloaded terrain.
- [Give each survey its own markers](docs/maps.md#station-markers) when importing EDIs or editing selected stations. Toggle loaded terrain from **Map layers… → Topography**.
- [Draw a profile](docs/profiles.md) to inspect pseudosections, plot strike roses or extract stations.
- [Review period coverage and resample](docs/periods.md) on a common grid while retaining the source survey.
- Save the project with its masks, tabs and profile lines. [Export a survey report or plot](docs/reports.md) or [prepare data for inversion](docs/coordinates-export.md).

## Portable packages

**Project compatibility** — EDITools v1.4 opens projects from Windows x64 and
Linux x86-64. It saves format 11, shared with v1.1 through v1.3. Earlier
releases lack Causality tabs and the new multi-component comparison settings.
Saving in v1.1 through v1.2.1 also drops station markers and the optional EDI
missing-value declaration. Keep a copy of the original `.mtd` files if you
still use v1.0, which cannot open format 11.

Extract the entire package before starting `EDITools` on Linux or `EDITools.exe`
on Windows. No compiler, Python or separate Qt installation is needed. Linux
requires an x86-64 desktop with glibc 2.34 or newer and an X11 server (XWayland or WSLg works).
Keep the bundled libraries, plugins and `share` directory beside the executable.
Offline Natural Earth map layers are included in `share/natural-earth`.
Downloaded terrain and online map tiles are not included.

Windows uses Qt's native Windows 11 controls on Windows 11, with the platform
style selected automatically. The package includes the style plugins. Keep the
`plugins/styles` directory when moving or redistributing the app.

## Dependencies

- A C++17 compiler
- Qt >= 6.8 (Widgets, PrintSupport and Network)
- Eigen >= 3
- CMake >= 3.16
- Boost >= 1.84
- QCustomPlot >= 2.1.1
- PROJ (UTM coordinate conversion)
- GDAL >= 3.7 (GeoTIFF input, raster reprojection and export)

Command icons use [Microsoft Fluent UI System Icons](https://github.com/microsoft/fluentui-system-icons)
under the [MIT license](resources/icons/fluent/LICENSE). Project-specific glyphs are in `resources/icons/tools/`.
They follow the application palette and require no additional UI framework.

## Building

The app builds from this repository on Linux with GCC and on Windows with
Visual Studio C++. Install the dependencies above, then configure a Release build.

```sh
cmake -S . -B build/Release -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH=/path/to/dependency-prefix \
  -DQCUSTOMPLOT_PATH=/path/to/qcustomplot -DEIGEN_PATH=/path/to/eigen
cmake --build build/Release --config Release
```

The build shares the data and plotting libraries between the app and tests.
From `build/Release`, run `ctest -C Release --output-on-failure`.
See the [development guide](docs/development.md) for the repository layout, view
lifecycle, shared map and ribbon ownership, saved-state conventions, and checks.

For pinned environments, checksums and distribution instructions, see
[Rebuilding v1.4](docs/development.md#rebuilding-v14) and
[Building portable packages](docs/development.md#building-portable-packages).

## Contributing

Please open an issue to report a problem or submit a pull request with your changes.
