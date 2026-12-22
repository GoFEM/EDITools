# Response analysis

[Guide contents](README.md) · [← Editing and masking](editing.md) · [Maps and geographic layers →](maps.md)

- [Data fit analysis](#data-fit-analysis)
- [Scalar uncertainties](#scalar-uncertainties)
- [Neighbouring-station comparison](#neighbouring-station-comparison)
- [Impedance validity and rho+](#impedance-validity-and-rho)
- [Causality and dispersion](#causality-and-dispersion)
- [Survey impedance averages](#survey-impedance-averages)
- [Polarity review](#polarity-review)

## Data fit analysis

Open **Analysis → Fit statistics / RMS** and check the responses to compare. Each
response keeps the same color across the plots. The list shows its nRMS and
the number of matched scalars out of all supplied rows. The TF view, survey
report and default fit tab use the same calculation with **Response** errors.

Each supplied scalar contributes one residual, `(predicted − observed) / σ`.
The nRMS is the square root of the mean squared residual. Matching uses the
station name and exact frequency, with the nearest observed frequency accepted
if it differs by less than 0.1% of the response frequency. Phase differences
wrap at ±180°. Real and imaginary parts count separately. A curve derived for
display contributes only if the response file also supplied its scalar rows.
For example, a file with only real and imaginary Zxy at one frequency supplies
two residuals even when EDITools displays resistivity and phase as well.

In the fit tab, choose **Errors → Observed** to use the current survey errors
including floors. Both modes skip masked or missing observations, disabled
stations and rows whose selected error is zero, negative or nonfinite. All
remaining residuals, including outliers, contribute to the histogram and
statistics. An empty match shows **N/A**. Compare the counts before comparing
scores because responses can cover different subsets of the data. **Refresh**
recomputes the statistics on demand.

**Maps and heatmaps** compares two checked responses. The station map appears
in the shared area at the left. Use **Fit appearance → Shared map** to choose
response A or B. Only one geographic map is visible. Heatmaps remain side by
side in the analysis tab, with shared axes and color scales. Stations are ordered north to south, and grey cells mark
missing comparisons. Select either response from the dropdowns. Pan and zoom
the plots, or use **Save PDF…** to export the overview, station plot and selected
spatial comparison.

Use **Fit appearance → Axis ranges** to choose a statistics plot and its X or Y
axis. Leave **Auto range** checked to fit the enabled responses, or turn it off
to set the minimum and maximum. **Fit all axes** resets the ranges. **Colors** changes the
comparison palette. In **Maps and heatmaps**, choose the **Colormap** and
optionally **Reverse** it. Uncheck **Auto** beside either nRMS range to edit
its limits. Map and heatmap ranges are independent and shared by their two
panels. Values beyond the limits use the endpoint colors. These display
settings survive response selection and refresh, apply to the PDF export,
and leave the underlying statistics unchanged. The **Station names** checkbox
shows or hides labels on both RMS maps.

## Scalar uncertainties

Impedance and tipper retain separate standard errors for their real and
imaginary parts. They share a mask. EDI provides a single variance per complex
component, so both parts start with the same standard error. Native and GoFEM
files can supply different errors. Floors apply separately to each part.
Interpolation uses the same log-period weights for each error as for its
value. Plots, analysis, export and saved projects use these individual errors.

Derived uncertainties assume independent input scalars. For impedance
`Z = x + iy` at frequency `f`, the first-order standard errors are

- `σρ = hypot(x σx, y σy) / (π μ₀ f)` in Ω m.
- `σφ = (180 / π) hypot(y σx, x σy) / (x² + y²)` in degrees.

For the phase tensor `Φ = X⁻¹ Y`, where `X` and `Y` are the real and imaginary
impedance matrices, EDITools propagates each scalar through
`dΦ = X⁻¹ (dY − dX Φ)`. Rotated impedances and invariants likewise propagate
errors from the original tensor entries. Explicit resistivity, phase and
phase-tensor rows take precedence over derived curves on import.

Older projects with the original response rows recover the separate errors
when the station frequency grid still matches those rows. If only a shared
error survives, both parts use it. Projects without response rows use the
stored components with positive finite errors as a best estimate of coverage.

## Neighbouring-station comparison

**Analysis → Neighbours** uses the current station in the main station table as its
reference and overlays its nearest enabled neighbours. Select another row in
the main table to change the reference and choose its nearest neighbours.
The ribbon shows the reference name. **Nearest** reapplies the neighbour count,
which specifies neighbours in addition to the reference.
Distances use WGS84 geodesics and handle the date line.

Each station has one visibility checkbox. Clicking its marker on the shared
map at the left toggles the same selection. Select a row in the comparison list
to highlight its visible curves with thicker lines and larger filled markers,
without changing the reference or plot zoom. Coloured neighbour markers appear
only while that comparison tab is active.

Choose **Resistivity / phase**, **Tipper** or **Phase tensor** in the ribbon.
Use the checkboxes above the plots to overlay components. **All** and
**None** change the components in this family only. Each family remembers
its selection. Colours identify stations. Symbols and line styles identify
components. **Errors** shows effective uncertainties. Phases retain their
stored convention. Masked or missing samples remain gaps. Disabled stations
are excluded. You can check stations without locations manually. This
comparison leaves data and masks unchanged.

## Impedance validity and rho+

Open **Analysis → Rho+ validity** to compare a station's measured
apparent resistivity and phase with fitted rho+ responses. Select the station
in the main station table. The ribbon shows its name. Changing rows clears
the previous fit and proposed masks, then fits the new station automatically.
**Apply masks** and **CSV** become available only for the new results.

**XY / YX** shows both off-diagonal components together, with independent fits
drawn as thin dashed lines in their component colors. The **XY** and **YX**
checkboxes control the plots, table rows and masking scope; **Rho+** toggles the
fitted lines. Individual diagonal components are not offered. Invariant responses
remain available in the response selector. The table and CSV identify each
component explicitly. **YX**
is shown as `−Zyx` to use the same sign convention as XY. Phase is not folded
into the first quadrant, so anomalous phases remain visible.

Use **TF appearance → Rho+ guides** to overlay thin, dashed XY/YX fits on the main
resistivity and phase plots in their component colors. They follow the existing
component visibility and phase-wrapping controls and refresh after masking or
unmasking, preserving the current axes. The guides cannot be selected for masking
and can be shown alongside loaded responses. They use the main data's propagated
errors. Grid density comes from the validity tab; this setting and guide visibility are saved in
the project. Every fit uses only the remaining unmasked, enabled samples with
valid propagated errors. Finite provisional fits remain visible as dotted lines
when convergence or grid refinement checks fail; hover over **Rho+ guides** for
each component's status and fitted sample count. Such fits cannot drive automatic
masking. Fewer than three usable samples, invalid errors, or no finite response
leave no guide; the tooltip explains why. No previous fit is reused after masks change.

The native C++ implementation uses the bounded spectral representation of
log admittance from [Parker and Booker (1996)](https://doi.org/10.1016/S0031-9201(96)03191-3).
It minimizes weighted residuals in log resistivity and phase jointly, using
exact spectral-interval integrals, a free real offset, and both spectral tails.
It is a **finite-grid approximation**, with a second solve at twice the selected
**Grid/decade**. The view reports solver convergence and the change in χ²;
a grid-sensitive result should be rechecked at higher density. Curves are drawn
only within the usable period range.

Rho+ uses the **main data's propagated resistivity and phase errors**, including
the error floor assigned in the main interface. It has no separate error-floor
setting and never changes these errors. Fit weights use `σρ / ρ` for log
resistivity and `σφ` for phase. The same errors are used for the displayed error
bars, residuals, guides and masking. Invariant errors are propagated from the
main impedance errors, assuming independent tensor entries. Missing, zero or
invalid errors are counted and excluded from fitting and masking; no fallback
floor is supplied. At least three usable complex-impedance samples with positive
errors spanning distinct periods are required. Masked, missing and disabled
data are omitted. Resistivity/phase-only inputs without complex impedance are
not used. Obsolete rho+ floor settings in older projects are ignored.

The table gives observed and fitted values and normalized residuals. Residuals
beyond ±2 are highlighted. `nRMS = sqrt(χ² / (2N))` uses both measurements at
N periods; it is not reduced χ² or a formal significance test. A poor fit may
reflect multidimensional structure, a convention mismatch, or underestimated
errors. In particular, diagonal components and tensor averages are not generally
1-D responses. This is a consistency diagnostic, not an automatic bad-data test;
fits alone do not change observations or masks. **CSV…** exports the displayed values.

**Rho+ validity** offers explicit masking by the Rho+ threshold alone, including
consecutive misfits. Use [Auto mask](editing.md#auto-masking) to require
support from other checks and a minimum evidence score. Auto mask retains
consecutive Rho+ misfits for review without giving them a vote.
Turning on **TF appearance → Rho+ guides** only
changes the display.

For the selected station's checked **XY / YX** components, the **Preview masks**
checkbox highlights
periods where either normalized log-resistivity or phase residual exceeds the
**Residual threshold (σ)**. The default is 3σ; use 2σ for closer review. This uses
the main data's propagated measurement errors, not a confidence band around
the fitted curve. Only converged, grid-stable fits can provide candidates.
Crosses in component colors and red table rows identify candidates; the preview
reports each component's count and how many paired diagonal and linked PT masks would change,
counting shared PT changes once. Components without a stable fit are skipped
and identified in the preview. **Apply masks** performs one pass,
masking both resistivity and phase for those component/periods. A **Zxy** candidate
also masks **Zxx**, and a **Zyx** candidate also masks **Zyy**, at the same period.
This polarization pairing applies even when **Edit → Link Z / PT** is off;
that option independently controls PT masking. Tippers remain unchanged.
Refitting does not trigger further rejection. **Undo** uses the shared survey
history to restore the latest edit, including paired diagonals and linked PT masks. Preview is enabled by default and automatically refreshes
when navigating stations or changing the threshold, components or fit settings.
Turning it off hides candidates and disables single-station Apply.

**Apply all stations** fits the checked components at every enabled station and
applies one masking pass with the current threshold, main-data errors, grid density
and Z/PT linking setting. Disabled stations and unavailable or unstable fits are
skipped and counted in the summary. All fits finish before any masks change;
**Cancel** leaves the survey unchanged. Each completed batch is one step in
the shared history. Navigating stations preserves undo; other edits add their own steps. Automatic preview never applies additional masking passes.

## Causality and dispersion

Open **Analysis → Causality** and select a station in the main table.
Use the checkboxes above the plots to show any combination of components.
New tabs start with **XY** and **−YX**. **All** and **None** affect the
components available for the current relation. The upper plot shows the
input to the calculation. The lower plot compares measurements with a
prediction calculated independently for each component. No fitted Earth
model or comparison station is required.

| Relation | Components | What to look for |
|---|---|---|
| **Real → imaginary** (DR-I) | XY, −YX, XX, YY, Tzx, Tzy | For impedance, compare the imaginary part of `F = Z / √(iωμ₀)` with its prediction from the real part of F. For each tipper, predict its imaginary part from its real part without normalization. |
| **ρ → phase** (DR-II) | XY, −YX | Predict impedance phase from the variation of apparent resistivity with period. This also assumes minimum phase. One overall polarity is chosen per band. |

Start with **Real → imaginary**. When impedance and tipper are both
visible, read impedance on the left axis and tipper on the right.
Switching to **ρ → phase** hides the other four components and preserves
their selections for when you switch back. Each component has its own
colour and symbol. The table groups visible components by period.
Click a curve or table row to select its component and line up both plots.
**Next flag** steps through **Review** and **Edge review** in the visible
components. A discrepancy involves a neighbourhood. For example, an error
in amplitude can shift the predicted phase most strongly at adjacent
periods. Check the original estimates, uncertainties and nearby stations
before editing. Use **Residuals** to see observed minus predicted together
with the positive and negative review limits. **Fit axes** resets the zoom.
Use **Project → Duplicate** to keep both relations open. Each tab starts
with its own copy of the review settings. Changing them in Causality
leaves the Auto mask settings unchanged.

**Reading the numbers**

- **Δ** is the signed residual. Angular differences wrap at ±180°.
  **σ Δ** combines uncertainty in the observation and the prediction.
  The error bars in the comparison plot show the observation error alone.
- **Coverage** is the fraction of the dispersion kernel inside the band.
  **Allowance** estimates sensitivity to missing frequencies beyond the
  band and to curvature between samples. Hover over the row for each part.
  These estimates cannot bound unknown structure outside the data.
- **Excess σ** is the absolute residual left after subtracting the allowance,
  clipped at zero and divided by **σ Δ**. A value above **Review σ**
  (initially 4) triggers review. This is a screening threshold. The residuals
  share input measurements and cannot be treated as independent tests.
- **Export CSV…** includes the selected components, every listed period,
  the source grid, the configured floor fraction and both effective scalar
  errors. Scalar errors are in ohms for impedance and dimensionless for tippers.
  The `check_edges` column records the setting. The `status` column
  distinguishes `Tested` from `Edge estimate` even when both have a review flag.
  Blank predictions and review fields mean the comparison was unavailable.
  The tab is read-only. For many stations use
  [Mask diagnostics → Causality](editing.md#mask-diagnostics).

**Coverage and gaps**

The calculation uses the saved original measurements before resampling.
Later grid-only edits are excluded. A broken source history is reported as
unavailable. On a native station, masks and current error floors apply.
The calculation needs both real and imaginary values with positive finite
standard errors. Masks, missing pairs, duplicate periods, invalid errors,
declared EDI missing errors and extreme original impedance errors break a
band. The default **Max error (Ω)** is `1e10`. The phase check also excludes
amplitudes at or below three times the larger scalar error.

A ratio above **Max ratio** (initially 3) between adjacent periods breaks
the band. An interior test needs two measurements and at least **Edge
(decades)** of support on **each** side within that band. The default is
one decade, so checking 1 s requires continuous coverage from at least
0.1 to 10 s. Grey points at **Band edge** still contribute to predictions
inside the band. Reducing the guard increases sensitivity to unmeasured
frequencies.

**Check edges** adds provisional estimates in these margins, including
the first and last valid measurements of each band. It starts off.
Open coloured symbols identify these estimates. Filled symbols show
interior comparisons and red rings indicate flags. A band without an
interior can still supply edge estimates if it has at least five valid
pairs spanning one decade. **Short band** means the band supports no
comparison with the current settings.

At either endpoint at least half the weight of the dispersion integral
lies outside the measured band. The **Predicted** column assumes the
input stays constant beyond each end. Select an edge row to see both
predictions below the table. The calculation that continues the
measured end slopes is also exported as
`trend_prediction`. Both assumptions can miss real structure. Check
**Coverage**, **Allowance** and nearby periods before acting on an
**Edge review**. Turning on edge estimates leaves interior results unchanged.
See [Zorin et al., Part I, Figures 3 and 4](https://link.springer.com/article/10.1186/s40623-020-1133-4)
for how the unmeasured frequencies influence the prediction.

The floor shown below the table applies to the measurements used for
the calculation. Small reported errors can turn a modest residual into
a large standardized discrepancy. Check the [error model](editing.md#error-floors-and-large-errors)
when several nearby stations have similar discrepancies.

**Interpreting the two checks**

Agreement cannot establish that the data are correct. A constant static
shift or a uniform sign reversal can pass both comparisons. A phase-only
discrepancy can reflect a genuine non-minimum-phase response. Even the
real–imaginary relation can fail for physical MT transfer functions, for
example near strong lateral conductivity contrasts. Check the geology,
processing and frequency coverage alongside each flag. See
[Zorin et al., Part II](https://link.springer.com/article/10.1186/s40623-020-01273-4)
for synthetic and field examples and the
[numerical method](development.md#finite-band-dispersion-checks) for assumptions.

## Survey impedance averages

Open **Analysis → Survey averages** to display station responses and
their **Regional geometric mean**. The list highlights the current station.
Use its checkboxes to choose which stations contribute to the mean.
The two checkboxes above the plots control curve visibility. Disabled survey
stations and masked or incomplete required components cannot contribute.

The response selector offers these explicitly defined quantities:

| Response | Impedance |
| --- | --- |
| SSQ | `sqrt((Zxx² + Zxy² + Zyx² + Zyy²) / 2)` |
| Berdichevsky | `(Zxy − Zyx) / 2` |
| Determinant | `sqrt(Zxx Zyy − Zxy Zyx)` |

SSQ uses **complex squares**, not squared magnitudes. The square-root quantities
use the branch with nonnegative imaginary part, giving phases from 0° to 180°.
Missing diagonal entries are not assumed to be zero. The determinant-based
regional geometric mean is also called the Berdichevsky regional average;
see [Rung-Arunwan et al. (2017)](https://doi.org/10.1186/s40623-017-0665-8)
for its distinction from regional SSQ averaging.

Each checked station has equal weight. Mean resistivity is
`exp(mean(ln(rho)))`; phases are aligned to a common branch before averaging.
If phase directions cancel, mean phase is left undefined. At an exact common
period these are the apparent resistivity and phase of the complex geometric
mean impedance. **SD lnρ** is the between-station sample spread, not an error
bar on the mean; it is undefined for a single station.

**Tolerance (%)** defaults to zero (exact periods). An optional tolerance groups
nearby periods only when the entire group fits the relative span; it cannot
chain across a larger gap. A station with multiple samples in a group is omitted
from that group. Resistivities retain their measured periods during averaging;
the group is plotted at the lower median contributing period. There is no
interpolation or extrapolation. **Min. stations** suppresses underpopulated means.
The table and CSV include the contributor count at each period, since changing
station coverage can itself change a regional curve. The original survey and
its station enable flags remain unchanged.

## Polarity review

Open **Analysis → Polarity** (or **Data → Polarity review…** in classic
menus) to flag likely station polarity reversals relative to nearby stations.
Choose a station in the main table or in the polarity results. Both tables
follow the same station. Changing stations clears unapplied channel reversals.
The table shows reversed / matched period counts for XY and YX; hover for the
usable-period count. **No flag** means the test did not identify a sustained
reversal, not that the station is necessarily correct.

Comparison uses the nearest five enabled stations within 100 km by default.
Only unmasked samples with impedance SNR ≥ 3, or equivalent phase uncertainty,
are used. Periods must agree within 0.1%; ambiguous duplicates are excluded,
with no interpolation or extrapolation. Each period needs at least three
neighbours and 75% agreement within the angular tolerance (default 30°).
A candidate requires at least three matched periods, coverage of at least 60%
of its usable periods and a near-180° reversal at 80% of matched periods.
Distance, neighbour count and angular tolerance are adjustable.

The plots show raw XY/YX phases without 180° folding, the neighbour consensus
and a correction preview. **Suggest Ex / Ey** selects an electric-row hypothesis
for flagged components; it does not modify data. Select the actual channels and
click **Apply to station** after reviewing the preview and acquisition records.

| Reversed channel | Quantities that change sign |
| --- | --- |
| Ex | Zxx, Zxy |
| Ey | Zyx, Zyy |
| Hx | Zxx, Zyx, Tzx, PTxy, PTyx |
| Hy | Zxy, Zyy, Tzy, PTxy, PTyx |
| Hz | Tzx, Tzy |

Channel choices combine algebraically in the stored x/y basis:
`Z' = De Z Dh`, `T' = sz T Dh`, and `PT' = Dh PT Dh`, with diagonal sign
matrices `De` and `Dh`. Electric reversals therefore leave tippers and the
phase tensor unchanged. Sign-reversed impedance phases shift by 180°;
apparent resistivities, standard errors, error floors and masks are preserved.
The correction applies at every stored period, including masked samples, so
unmasking cannot bring back an uncorrected value. **Undo** restores the edit.
Save the project to retain corrections; reports and data exports use the
corrected observations. Original input files and loaded calculated responses
are unchanged.

This is a relative consistency test, not a diagnosis of wiring faults. It
assumes comparable station orientations and conventions. It cannot identify
a survey-wide common reversal, distinguish electric from magnetic channel
reversal using off-diagonal phases alone, or detect Hz reversals automatically.
Stations with insufficient overlap or no geographic positions remain available
for manual correction. Real structure can also cause phase reversals; see
[the dispersion-relation study](https://doi.org/10.1186/s40623-020-01273-4).
The phase-tensor transformation follows its definition
[PT = Re(Z)⁻¹ Im(Z)](https://doi.org/10.1111/j.1365-246X.2004.02281.X).

---

[Guide contents](README.md) · [← Editing and masking](editing.md) · [Maps and geographic layers →](maps.md)
