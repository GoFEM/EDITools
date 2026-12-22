# Getting started

[Guide contents](README.md) · [Editing and masking →](editing.md)

- [Workspace tabs](#workspace-tabs)
- [Command ribbon](#command-ribbon)
- [EDI import and nearby periods](#edi-import-and-nearby-periods)
- [Computed responses](#computed-responses)
- [Transfer-function view](#transfer-function-view)
- [Plot hotkeys](#plot-hotkeys)

## Workspace tabs

**TF view** is the default, pinned first tab. Open a profile, period map,
statistics, neighbouring-station comparison, Rho+ analysis,
[causality check](analysis.md#causality-and-dispersion), survey average,
or polarity review from **Analysis**. Use **Edit → Resample** for period layout
and **Auto mask → Detailed review** to inspect mask proposals. Each opens
beside TF view in the same project window.
The station table, calculated responses and survey map stay on the left across
all tabs. Only the area to their right switches between TF and analysis views;
the active view's controls appear in the ribbon. Every geographic analysis uses
the single shared map area. Profile corridors and neighbour markers appear only
for their active tab. Period/PT maps replace the survey map there; the period
tab shows station values. For fit statistics, **Fit appearance → Shared map**
selects response A or B. Switching tabs restores the corresponding map.

A view command returns to an existing tab. **Project → New tab** opens another
instance. **Duplicate** copies the current analysis and its settings.
Double-click a tab or use **Rename** to change its name; **F2** also works
when the tab bar has keyboard focus. Drag tabs to reorder them. TF view stays
first and cannot be closed. Close an analysis with its cross or **Ctrl+W**;
**Ctrl+Shift+T** reopens the most recently closed tab, including its settings.

Each analysis has its own data selection, display settings and view extent.
Survey data, masks and Undo/Redo are shared by the project. A profile's corridor
selection and an average's checked stations do not change the survey's enabled
stations. Selecting a station in a profile updates the current TF station while
keeping the profile tab active. **Undo vertex** edits the line; the main **Undo**
command restores survey edits. Inactive analyses refresh when selected.

Saving a project stores the open tabs, their names, order, settings and active
tab. Profile vertices are stored geographically, so changing the UTM origin
preserves the line. Projects from format version 10 onward include workspace
state. Earlier projects open in TF view. Calculated previews are recomputed from the loaded
data. Closed-tab recovery lasts for the current session.

Open a project with **Project → Open** or pass its path when starting the app,
for example `./EDITools "Survey A.mtd"` on Linux or `EDITools.exe "Survey A.mtd"`
on Windows. The reader accepts projects from both Windows x64 and Linux x86-64.
Opening a project leaves the file unchanged.

EDITools v1.4 saves projects in format 11, shared with v1.1 through v1.3.
Use v1.4 to retain Causality tabs and multi-component Neighbours selections.
Saving in v1.1 through v1.2.1 drops station markers and the optional EDI `EMPTY` declaration used
by [mask diagnostics](editing.md#mask-diagnostics). Keep a copy of the original
`.mtd` file if you also use v1.0, which cannot read format 11.

When you close a project or open another one, **Save** writes your changes,
**Discard** leaves the saved file untouched and **Cancel** returns to the
current project. A cancelled or failed save keeps the project open. The prompt
covers imported data, survey edits, loaded responses, tab changes and saved
display settings. Browsing TF stations, switching tabs or zooming alone does
not require a save.

**Project → Station panel** collapses or restores the shared station/map
sidebar. Drag its divider to adjust the width for every view. **Open as survey** and **Create survey**
produce an independent project window with its own data and edit history.

The station table has separate **Station**, **# periods**, and coordinate columns.
Coordinates follow the map: latitude/longitude in degrees, UTM easting/northing
in metres, or east/north offsets when **Center UTM** is enabled. Click a column
heading to sort; drag the header dividers to resize columns. Selecting any cell
selects its station. Ctrl/Shift selects multiple rows, and the station checkboxes
enable or disable stations. Period counts include masked periods and update after
decimation and undo/redo. Hover over a row for the full station name, coordinates
and, in UTM mode, the zone and origin. A dash indicates missing coordinates.
Choose [**Map → Station markers**](maps.md#station-markers) to give selected
rows a distinct symbol and color on the map and in the table.

The current row sets the station for **Rho+ validity**, **Polarity**,
**Neighbours** and the **Reference station** grid in **Resample**. You can
step through the sorted table with the arrow keys while the tool stays open.
When several rows are selected, the current row supplies the single station.
Checked groups for averaging and batch edits keep their own membership.

## Command ribbon

Use **Ctrl+K** to find a command or setting on the available pages. Select a
result to reveal the control, then decide whether to use it. On narrow windows
the shortcut brings up the search field.

| Page | What you can do |
| --- | --- |
| **Project** | Open or save a project, import EDI stations or responses, manage tabs and show the station panel. |
| **Edit** | Mask data, link Z and PT, resample, decimate, set error floors or undo an edit. |
| **Analysis** | Open a period map or profile, compare neighbours, check polarity or Rho+ validity, and review fit statistics. |
| **Map** | Choose layers, topography, station markers, labels and coordinates for the survey map. |
| **Export** | Save the current view, a survey report or inversion files. |

Open, Save, Undo and Redo remain in the upper left. In TF view, use
**TF appearance** for ranges, colours, markers and display options, **Auto mask**
for previews and application, and **Mask settings** for [sensitivity presets
and thresholds](editing.md#sensitivity-and-review). **Balanced** is the default.
Use **Mask diagnostics** to [review original measurements, curve shapes and
tipper precision](editing.md#mask-diagnostics). Other tabs provide their own
pages, such as **Profile tools**, **Profile appearance** and
**Strike tools**. Component visibility controls remain beside the plots.

Controls appear when their settings apply. For example, rotation reveals strike
options; Manual reveals the angle; automatic strike or PT filtering reveals
quality thresholds. Arrow settings appear when an arrow layer is enabled, fixed
limits appear when Auto is off, and resampling shows the fields for its chosen
grid. Hidden settings keep their values. Commands that apply but lack data or a
valid preview are disabled. Drag the ribbon's lower edge to adjust its height;
the height is remembered across tabs and application sessions. Double-click
the edge to reset it. With the resize edge focused, Up/Down adjusts the height
and Home resets it. Groups scroll when the available space is too small.

Use the arrow or **Ctrl+F1** to collapse the commands; click a ribbon tab to
expand them. **Interface → Classic menus** restores the menu bar. Existing
keyboard shortcuts work in both layouts. **Plot → Configure TF view** opens
**TF appearance**. Opening an analysis exposes its contextual ribbon controls.
Hover over a command for its description.

**Export → Image PNG** captures the active view. **View PDF** and **Table CSV**
use that view's export where available. **Survey PDF**, **Native MT** and
**GoFEM** operate on the survey and have their own selection controls.

## EDI import and nearby periods

Both impedance (`MTSECT`) and seven-channel remote-reference spectra
(`SPECTRASECT`) are processed natively in C++. No Fortran compiler or runtime is
required. Spectral matrices use the channel order Hx, Hy, Hz, Ex, Ey, Rx, Ry.
The inline `// 49` count may be omitted; the reader validates the matrix size
against `NCHAN` and rejects missing or extra values.
The estimator calculates impedance, tipper and their standard errors from the
packed spectral powers and `AVGT`; derived quantities use the same routines as
other input formats. Invalid reference powers, nonpositive averaging counts,
singular systems and truncated matrices are rejected. Missing output channels
remain missing without discarding valid outputs from other channels.

The impedance reader accepts `NFREQ` attributes on frequency headers and
Fortran-style `D` exponents. Missing tipper channels stay unavailable.
Measured zeros are preserved. [Error floors](editing.md#error-floors-and-large-errors)
retain larger measured uncertainties by default. A truncated data block prevents import.

When adding another survey, use [**Markers for new stations**](maps.md#station-markers)
in the import preview to pick a symbol, color and optional legend label.
Leave **Default** selected to keep the usual black dots on the station map.

After selecting EDI files, the import preview shows station/sample counts, the
period range, the distinct-period count before and after merging, and a table
of all periods involving new stations, including exact matches already shared
across stations. The preview states when no merging is needed; click **Import**
to keep those periods unchanged. The period selector offers **Keep original**
(default), **Merge close periods**, and **Interpolate to existing**.
For merging, the initial **Tolerance (%)** is **0.1**. Changing it updates the preview.

A group must satisfy `(maximum period - minimum period) / minimum period <
tolerance / 100`; adjacent matches cannot form a chain spanning a wider range.
New stations receive the group's lower median distinct period, or an existing
survey period when there is exactly one. Existing stations remain unchanged.
Groups containing multiple samples from one station or multiple distinct
existing periods are left unchanged and identified in the table.

Merging assigns common frequencies without averaging or interpolation. It
preserves impedance, tipper, phase tensor, their errors and masks. Apparent
resistivity and its error are adjusted for the assigned frequency. Original EDI
files remain unchanged. Duplicate station names are skipped and listed in the
preview help. Canceling the preview or a file-read failure leaves the current
survey and project association unchanged.

When adding stations to an existing project, **Interpolate to existing** puts
only the new stations on the union of valid periods already stored at existing
sites, including disabled sites and masked periods. Existing station values,
errors, masks and period layouts remain unchanged. This option is unavailable
without an existing layout or when no usable target values can be produced.

Interpolation uses the same engine as **Edit → Resample**: real and
imaginary transfer functions are interpolated against log(period), with no
extrapolation and a default **Max gap ratio** of **2**. **Respect masks** is on
by default. Errors use weighted endpoint standard errors; derived quantities
are recalculated, and exact samples retain their values, errors and masks.
The preview lists retained, interpolated, derived and unavailable values per
target period; hover over unavailable counts for the reasons. Counts represent
four complex Z components, two complex tippers and four real PT entries per
new station, rather than independent scalar observations.

Incoming samples outside the chosen layout are omitted from the imported
curves. The project retains the complete pre-interpolation survey and an audit
of the new stations. **Open source** and **Saved audit…** in the Period Layout
window expose these after saving/reopening the project. The existing survey's
earlier resampling history remains in that source snapshot. Canceling or
switching back to **Keep original** discards the interpolation preview;
**Undo** can reverse the accepted import.

## Computed responses

Load the observed EDI data or an existing project, then use **Project → Responses**.
Select any mix of GoFEM and native MT inversion response files. EDITools detects
the format from the first data row. To override detection, choose **GoFEM
responses** or **Native MT responses** in the file type list. That choice
applies to every selected file. Use it for ambiguous numeric GoFEM IDs when
the source column differs from `Plane_wave` or `PW`. Select a file in **Calculated
responses** to overlay its curves on the selected station.
The last selected filename in sorted order is displayed immediately.

Both formats support the same plots, visibility controls, fit statistics, RMS
maps, period maps and project storage.
Reloading a file replaces its data and marks open analysis tabs for refresh.

| Input format | Six columns |
| --- | --- |
| Native MT inversion | `frequency_hz receiver observable component value error` |
| GoFEM | `type frequency_hz source receiver value error` |

All 24 supported impedance, tipper, resistivity, phase and phase-tensor scalar
types are accepted. Rows may be unordered and sparse. Missing values leave
gaps, valid zeros are preserved, and absent stations show no computed curves.
Impedances produce resistivity, phase and phase-tensor curves where the necessary
components exist; explicitly supplied derived values take precedence. Station
names must match the observed survey for overlays and maps. In the main TF view,
tipper responses appear as dashed arrows and phase tensors as unfilled ellipse
outlines. Missing vector components or incomplete tensors are omitted; projects
with saved tipper projections retain those projections.

Project format 11 preserves separate real and imaginary uncertainties through
plotting, error floors, resampling, fit statistics and inversion export.
[Scalar uncertainties](analysis.md#scalar-uncertainties) explains how older
projects are read. GoFEM permits zero response errors for plotting.
Those rows can be compared using **Errors: Observed**, but are excluded
from **Errors: Response** normalization. Blank lines and `#` comments
are accepted; GoFEM also accepts trailing `#` comments. Malformed or duplicate
scalar rows are reported with a line number.

Reload GoFEM response files imported by older versions once to recover their
original missing-value and error information, then save the project.

## Transfer-function view

The main plots always use the transfer-function (TF) layout: XY/YX on the left,
XX/YY on the right, then full-width induction arrows and phase-tensor ellipses.
This also applies when opening older projects.
The current station name appears above the plots and in exported plot images.

Configure the display directly in **TF appearance**:

- **Axis ranges**: choose the shared period axis or a resistivity/phase column.
  Enter minimum and maximum, then press **Apply** or Enter to fix the range.
  Scientific notation is accepted; period and resistivity limits must be positive.
  **Auto** fits that axis when changing stations; **Fit all TF axes** restores
  automatic ranges throughout the view. The two impedance columns can have
  different Y ranges.
- **Colors**: choose a component, then select a swatch or enter a color name or
  `#RRGGBB` value. Points, errors, responses, legends and rho+ guides use the
  corresponding colors. Masked Z/PT and tipper colors are configurable too.
- **Sizes (pixels)**: adjust marker diameter, line width, tipper arrow scale
  (pixels per unit magnitude) and phase-tensor ellipse diameter.
- **Phase tensor · φmin**: choose a colormap, reverse it, and set its phase limits.
- **Display**: toggle error bars and phase wrapping, fit the axes, or reset
  colors, sizes and colormap with **Reset TF appearance**.

View settings are saved with the project. Appearance changes preserve the
current zoom, observations and masks. Invalid limits or colors are marked in
the ribbon and leave the applied setting unchanged.

Component checkboxes control observations, errors, calculated responses and
rho+ guides. The period axes pan and zoom together. Diagonal phases remain signed
(−180° to 180° with automatic ranges); **Wrap phase** applies to YX.
Masking or unmasking XY also edits XX at the same periods; YX similarly edits YY, even if
the paired diagonal is hidden. Selecting a diagonal leaves other impedance
components unchanged. **Link Z / PT** independently controls the corresponding PT masks.

Drag a rectangle around observations in either impedance column, then use the
plot's context menu to **Mask**, **Unmask**, or apply an **Inverted Mask**. Masked
points remain selectable. Hidden observations and calculated responses cannot
be selected. For inverted masks, a mask takes precedence when selections give
conflicting instructions for a paired diagonal or linked tensor entry.
**Undo / Redo** restores the whole edit, including its paired and linked masks.

Ellipses have equal major diameters, with geographic north up and east right.
Their color shows the minimum principal phase, with a default 0–90° scale (values
outside the chosen interval use the end colors). Masked ellipses use the
**Masked Z / PT** color (grey by default); unfilled
outlines show the selected calculated response. Missing or undefined tensors
are omitted. Select ellipse centers to mask/unmask all four PT entries at those
periods. **Link Z / PT** controls the corresponding impedance masks; tipper masks
remain independent. Use **Edit → Group masking** to inspect or mask individual
PT entries. **Export → Image PNG** exports the displayed layout; the survey PDF
retains its own plot settings.

## Plot hotkeys

The following hotkeys are also useful when you click on a transfer function plot:

- **Scroll**: zoom in/out both axes.
- **X + Scroll**: zoom in/out only the *Y* axis.
- **D + Click**: pan the plot.

---

[Guide contents](README.md) · [Editing and masking →](editing.md)
