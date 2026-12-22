# Editing and masking

[Guide contents](README.md) · [← Getting started](getting-started.md) · [Response analysis →](analysis.md)

- [Component visibility](#component-visibility)
- [Error floors and large errors](#error-floors-and-large-errors)
- [Linked impedance and phase-tensor masks](#linked-impedance-and-phase-tensor-masks)
- [Group masking](#group-masking)
- [Auto masking](#auto-masking)
- [Mask diagnostics](#mask-diagnostics)
- [Edit history](#edit-history)

## Component visibility

Component colors use two families: **XX / XY** are light / dark blue, and
**YX / YY** are dark / light orange. The same colors identify observed impedance
points, error bars, response lines, legends and survey PDF plots. Induction arrows
use black for real and grey for imaginary values, with pale grey for masked data.
Scalar tipper plots in analysis tabs and reports retain the blue/orange palette.

Each impedance plot's legend has one checkbox per component. Uncheck **XX** and **YY**
to keep only off-diagonal impedances, or leave just one component checked.
Tipper legends offer **Real / Imaginary** arrows, and the phase-tensor strip has
one **PT** checkbox. Hidden components remain in the legend so they can be restored.
Click the checkbox or label, or use Tab and Space with the keyboard.

Each checkbox controls that plot's observed points, error bars and computed
curves. Plots have independent visibility settings, saved with the project;
data masks and fit statistics are unchanged. Partial tipper arrows are labeled
with their selected direction, and toggling them preserves that projection.

## Error floors and large errors

Open **Edit → Error floors**. The minimum applies to every station and period,
including masked values and disabled stations. At 5%, the minimum standard
error for Zxx and Zxy is `0.05 × |Zxy|`, for Zyx and Zyy it is `0.05 × |Zyx|`,
and for both tipper components it is 0.05 absolute. Larger reported errors
are kept by default.

1. Choose **Impedance (Ω)** or **Tipper (absolute)**. Select **All periods**
   or a period in the table. **Reported** shows the input standard errors on
   a logarithmic scale. **Current** shows what plots and exports use now.
   The table counts real and imaginary parts separately, so one EDI
   variance normally contributes two errors. Zero errors are counted
   separately from the positive bars. Missing data and invalid errors are
   excluded.
2. To replace extreme errors, click the **Reported** histogram or enable
   the corresponding **Replace** option and enter a positive cutoff such
   as `1e10`. The two cutoffs are independent. An error strictly above the
   cutoff uses the chosen floor, provided it is positive and finite.
   A missing or zero reference impedance leaves the reported error in place.
3. Check **After applying**, the replacement counts and the new maxima.
   Orange marks errors that will use a lower value. Smaller errors give
   the observations more weight in an inversion. Check for deliberately
   downweighted data before applying.
4. By default, the cutoff affects all periods. To edit just the displayed
   period, check **Only replace at the selected period**. The percentage
   minimum still applies survey-wide. Choose **Apply** for one undoable edit.

The project keeps both reported and effective errors. To restore reported
errors after reopening, clear **Keep existing replacements** and the
replacement options. Set the minimum to 0% to remove the lower bound as well.
The original files, observations and masks stay unchanged. EDITools propagates
the effective uncertainties to [resistivity, phase and phase tensors](analysis.md#scalar-uncertainties).

In an EDI file with `EMPTY=1e32`, a variance of `1e32` represents
a missing error. A variance of `1e64` is a different number. Its square root
is `1e32`, which gives approximately `1.26e29 Ω` after converting from
`(mV/km)/nT`. Use the converted standard error when choosing a cutoff.

## Linked impedance and phase-tensor masks

Masking or unmasking **XY** also edits **XX**, and **YX** also edits **YY**, at
the same periods. This applies to resistivity and phase plots, inverted masks,
station component controls and group masking, including hidden diagonals.
Selecting a diagonal does not edit its off-diagonal partner. Rho+ uses the same
pairs; auto masking pairs them by default through **Pair diagonals**.

**Edit → Link Z / PT** is on by default and saved with the project.
It links mask/unmask operations from plots (including inverted masking),
station component controls, and period maps. Turning it off separates Z from PT;
diagonal pairing still applies. Toggling the option does not change existing masks.
Tippers are independent.

The link follows the general phase tensor definition `Phi = Re(Z)^-1 Im(Z)`.
Each PT entry depends on all four real impedance entries, so there is no general
one-to-one mapping between Z and PT components. For example, only in the special
2D case do `Zxy` and `Zyx` correspond to `PTyy` and `PTxx`, respectively.
See [Caldwell et al. (2004), equations 13–15](https://doi.org/10.1111/j.1365-246X.2004.02281.X).

Because each complex impedance component shares a real/imaginary mask, masking
one Z component (or its apparent resistivity/phase) also masks **all four PT
entries at that period**. Masking one PT entry also masks **all four Z components
at that period**. These Z/PT links do not propagate recursively; diagonal pairing
is applied separately. Unmasking applies the same links.
For inverted selections, a mask takes precedence if multiple selected components
give conflicting instructions for a shared dependent entry.

## Group masking

Select stations with Ctrl-click or Shift-click, then open **Edit → Group masking**
or **Group masking…** in the station context menu. Choose **Mask** or **Unmask**,
components, and all periods, an inclusive range, periods outside that range, or
individual stored periods. Ctrl+A selects all entries in the period list.
Individual periods match exactly; nearby periods are not merged or interpolated.

The preview shows matching periods and changes to Z, tipper and PT masks per
station, including linked components. **Link Z / PT** starts with the main setting
and can be overridden for this operation. Zxy also edits Zxx, and Zyx also edits
Zyy, regardless of that setting; tippers stay independent. Component choices are
independent of main-plot visibility. Selected disabled stations are included without enabling them.
Counts describe mask flags, including flags for missing values; unmasking does not
create data. **Apply** makes one undoable edit; **Cancel** leaves masks unchanged.

Four plots overlay all selected stations: apparent resistivity, stored phase
(without wrapping), real/imaginary tippers and phase tensor. Component colours
match the main plots. Grey crosses mark existing masks; large red circled crosses
show points to mask, and green circles show points to unmask. These markers use
the same edit plan as the table, including linked components. Missing values
remain gaps and have no marker; nonpositive resistivity cannot appear on a log axis.
Hover over points to identify stations. Each plot has component visibility
checkboxes, independent of the masking choices. Drag or scroll to inspect the
curves; period axes stay synchronized and **Fit view** restores the overview.

## Auto masking

Select a station and turn on **Auto mask → Preview** in TF view.
Red circles show the edits **Apply** will make, including associated masks
on visible plots. Amber bands mark intervals for inspection. A thin amber
strip at the top of the tipper plot shows low precision. Hover over a
measurement to see its contributing frequencies and reported and effective
standard errors. Real and imaginary errors appear separately when they differ.

Click **Review findings…** above the plots to inspect the current station.
Click a finding to highlight its component and see the relevant measurements.
Check the finding to stage all its verified targets. Uncheck individual
points for exceptions. A partly checked finding includes some of its
targets, even when they were chosen through another overlapping finding.
**Keep** unchecks the current group. **Review bands** selects the first
band on the component. **All findings** returns to the point table.

For a component warning, **Mask XY, keep XX** stages the entire verified
XY component without adding XX. The equivalent YX action keeps YY.
The global pairing preference stays in place. Check the counts of direct,
paired and linked PT edits below the table before **Apply checked**.
Changing station in **Current station** scope starts a fresh review and
discards unapplied choices. Use **Selected sites** or **All enabled sites**
to keep choices across stations.

**Previous / Next** selects the new station in the table, scrolls it into view
and highlights it on the shared map. This replaces the previous table selection.
**Apply** masks the current preview. **Apply + next** also advances.

Previews run in the background on a snapshot of the survey. Changing station
clears old markers immediately. Revisiting a station can reuse recent results
until you change the data or analysis settings. **Apply** becomes available
once the current preview contains suggested edits.

- **Apply to selected** checks the selected enabled stations and applies the
  results in one Undo step. Other stations can provide neighbour references.
  Changing the selection while it runs cancels the batch.
- **Detailed review** opens a workspace tab with its own copy of the settings.
  On **Mask review**, choose the scope and click **Analyze** to see a table of
  scores, per-point checkboxes and plots. Selecting a station in the main
  table brings its first visible result into view. After changing data or thresholds,
  run **Analyze** again. The ribbon also controls associated edits, CSV export
  and **Apply checked**.
- Both calculations show progress. **Cancel** discards the entire calculation
  without changing masks. Results from an earlier survey or settings are
  discarded automatically.

### Sensitivity and review

Use **Auto mask → Settings** to open the **Mask settings** ribbon. Start with
**Balanced**. Choose **Conservative** when you want to inspect more points by
hand, or **Aggressive** for a more sensitive preview. Check the preview before
applying a preset to several stations.

| Preset | Rho+, period and neighbour thresholds | Noisy band | Uncertainty multiplier | Minimum score |
| --- | ---: | ---: | ---: | ---: |
| Conservative | 4σ | 4× error | 1.25× | 82 |
| Balanced | 3σ | 3× error | 1× | 70 |
| Aggressive | 2.5σ | 2.5× error | 0.75× | 55 |

Each preset enables **Multiscale** and **Empirical scatter** and sets **Min flags**
to one. Switching presets keeps your **XY**, **YX**, **Tzx** and **Tzy** selections,
enabled checks, search limits, grid and error limits. Editing preset values
switches the label to **Custom**. Projects save these settings separately for
the TF view and each review tab.

- **High** points meet both **Score ≥** and **Min flags**. Only these points
  start checked and appear as red circles in TF preview.
- **Suspicious** points need review. Examples include a marginal deviation,
  a Rho+ misfit without support or a large neighbour difference at an endpoint
  where the local trend is unavailable.
- **Likely geological** means the local trend explains a large difference from
  neighbours and no other check votes to mask the point. Inspect the response before
  interpreting the difference.

The [score](development.md#reproducing-an-auto-mask-score) ranks evidence
from 0 to 100 without estimating probability. The strongest
response check carries most of the weight. Other response checks together add
at most 10 points because they use the same observations. A large effective
impedance uncertainty can qualify on its own and gives more support when a response
check also flags the point. Raising **Min flags** can exclude noisy data
identified by uncertainty alone.

### Mask diagnostics

**Native (v2)** is the default, including for projects saved before the
policy selector was introduced. Saved thresholds and component choices
still apply. **Legacy (v1)** scores the displayed values, fits Rho+ jointly
across the component and allows tipper errors to vote. The selector and
diagnostic settings are saved with the workspace.

These are screening tests. Check field records and nearby stations before
interpreting a pattern as equipment failure or source coupling.

| Finding | What to inspect |
| --- | --- |
| Original errors | The original real or imaginary standard error exceeds **Above (Ω)**, initially 1e10 Ω, or its variance matches the square of a declared EDI missing marker. The latter also applies to tippers. Overriding an error with a floor preserves the evidence. A routine floor adjustment alone never qualifies. |
| Component | All available numeric pairs have extreme original errors, or a matched delivery table explicitly lists zero cells. The whole component is available for manual review. |
| Phase ramp | The unwrapped phase changes by 30–60° in magnitude per decade of period. The RMS departures from straight lines are at most 3° in phase and 0.04 decades in log resistivity. A positive ramp with log-resistivity slope −1.2 to −0.8 and final phase 80–100° modulo 180° gets a separate label. |
| Possible electric near-field response | Log-resistivity slope 0.85–1.15, RMS at most 0.05 decades and at least 80% of phases within 12° of zero modulo 180°. |
| Sustained Rho+ misfit | At least 70% of stable band-fit residuals exceed 3σ. Extreme original errors or matched EDI errors reaching the signal amplitude across at least half the band raise the review priority. |
| Local tipper peak | Compare the complex tipper with an interpolation between its two native neighbours in log period. Each flank must be within 0.20 decades. A local maximum must exceed both 0.10 in magnitude and four combined errors. The test allows smooth zero crossings. |
| Possible polarity reversal | **Inspect polarity** opens the same station with the native phase comparison for all six components. Verify the proposed electric row or magnetic column against acquisition records. A polarity finding supplies no mask targets and changes no signs. |

Shape windows and Rho+ review intervals start at six native measurements
spanning at least half a decade. A mask or a period ratio above **Gap ratio**
(initially 2.09) breaks the interval. Overlapping windows are merged.
Neither shape matches nor sustained Rho+ discrepancies add automatic votes.

**Causality** offers two optional checks under **Native (v2)**. Select
**Real → imaginary** for XY, −YX and tippers, or **ρ → phase** for the
off-diagonal impedances. Both can run together. In **Detailed review**,
choose selected sites, all enabled sites or the current station and click
**Analyze**. **Check edges** adds provisional comparisons through each
band's endpoints. The summary counts them separately. Consecutive flags
within a band form one finding, with separate groups for interior and
edge flags. Select a finding
and click **Inspect causality** to compare the original curves at the
largest discrepancy using the same settings. Check other components
above the plots to compare them at that period. The standalone
[Causality tab](analysis.md#causality-and-dispersion) also checks XX and YY.

The checks use **Max ratio** from **Mask settings** and the original error
cutoff from **Source checks**. **Review σ** and **Edge (decades)** control
the residual threshold and required coverage on each side. Both checks
start off. Enabling them adds no votes, evidence or automatic selections.
Inspect nearby periods before deciding on any individual mask. Other
enabled checks can still nominate the same points independently.

**Tipper errors → Review only** keeps the absolute uncertainty for residual
normalization and the audit. Above-limit errors add no votes or score bonuses.
For example, Aggressive multiplies 0.05 by 0.75. Its effective limit of 0.0375
is below a 0.05 floor, so even smooth tippers can exceed it. **Mask settings**
shows the effective limit and a warning. Choose **Allow votes** to include
tipper uncertainty in automatic selection.

**Main EDI folder…** and **Station CSV…** add optional comparisons for the
current session. Match the station file stem exactly or use a unique match
after removing a trailing `_invprep`. The EDI comparison requires unique
frequencies within **Period match (%)** and matching complex values after
unit conversion. The CSV requires `station` and at least one of
`invprep_zxy_cells`, `invprep_zyx_cells` or `invprep_tipper_cells`. Blank
counts stay unavailable. Reference files and paths are excluded from projects
and audit exports.

For resampled data the checks use the saved source measurements. A grid
value can have one exact parent or multiple contributing endpoints. All
links must resolve uniquely and reproduce the current complex value.
A single suspect endpoint puts the dependent values up for review.
Automatic selection requires all their contributing measurements to qualify.
Unverified targets stay disabled. Grid masks leave the source intact.
Use **Open source…** in the review to work on a copy, then use
[Period layout](periods.md#creating-a-survey) to create a fresh survey.

### What the five checks measure

- **Rho+** uses the propagated errors from a stable joint fit of apparent
  resistivity and phase for XY or YX. **Rho+ alone never selects a point.**
  An isolated misfit adds a vote only when another enabled check flags the
  same station, component and period. Consecutive misfits add no votes.
  A sustained mismatch with a 1-D model may reflect real structure. Masked
  or unusable samples, a score at or below threshold or a gap larger than
  **Max ratio** break a run. See [Rho+ validity](analysis.md#impedance-validity-and-rho)
  for manual masking by Rho+ alone.
- **Period outliers** fits a robust line against log period, leaving the
  tested value out. Two usable samples on each side are required. The larger
  deviation in log resistivity or circular phase determines the flag. Tippers
  use real and imaginary values. **Multiscale** also checks 7- and 11-point
  windows. Agreement in the same channel strengthens the 5-point result.
  The windows together can give only one vote.
- **Neighbours** compares the station's phase or complex tipper with nearby
  enabled sites, including sites outside the target selection. For each
  neighbour it estimates the usual offset from the two matched periods on
  either side, then tests the remaining difference. A vote needs at least
  three neighbours, 75% agreement, unique period matches and the minimum
  departure (15° or 0.05 for tippers by default). A raw difference with
  insufficient local support remains available for review. Spatial
  comparisons ignore impedance amplitude.
- **Uncertainty** compares effective errors with the configured limits. Defaults
  are 50% of resistivity, 15° of phase and 0.05 for either tipper part.
  The largest error divided by its limit is compared with the preset
  multiplier. This works at endpoints and for zero tippers. Exceeding the
  limit for at least three consecutive periods in the same channel adds
  support without adding votes when uncertainty is eligible to vote.
- **Noisy band** looks for at least three consecutive reversals in one
  channel. Both steps at each reversal must exceed the threshold times
  their combined measurement error. Rising errors inside the band strengthen
  the evidence. Only the turning points are flagged, leaving the samples
  on either side alone.

**Empirical scatter** adds a robust estimate of the variation around the fitted
period and neighbour trends to the uncertainty used for scoring. Masked or
unusable samples and excessive period gaps interrupt local checks. Analysis
never rewrites data, errors or error floors.

Real spatial or multidimensional structure can disagree with the models.
In particular, the amplitude–phase relation assumes minimum phase.
Treat dispersion findings as prompts for review, even when both checks agree.

### Reviewing and applying edits

In **Detailed review**, hover over **Confidence · score** or an individual
check for the reasons behind the decision. The table hides disabled checks. Amber highlights points and checks
for review. **Flagged only** includes zero-vote diagnostics and manually
checked points. Check or uncheck any row to adjust the plotted plan. **CSV…**
records the settings, scores, raw flags, Rho+ run length and vote, window and
band support, confidence, reasons and manual choices without source paths.
The audit also lists policy, matched reference coverage, finding codes,
native and current frequencies, original and effective errors and the
exact direct and associated edits. Lines beginning with `#` contain
settings and grouped evidence. When causality checks are enabled,
`# dispersion,` rows record the original periods, test status, observations,
predictions, errors, allowances and review limits. A vertical bar separates multiple values
in a field. Shared PT targets count once in the plan.

**Pair diagonals** adds Zxx for checked Zxy points and Zyy for Zyx.
**Link Z / PT** adds phase tensor masks. Both can be disabled. A tipper
candidate masks both real and imaginary parts of that component only.
**Apply checked** commits the reviewed plan in one Undo step.

## Edit history

**Edit → Undo / Redo** shares one history across station plots, map masking and
rho+ masking. It also covers error floors, station enable/disable, rename/delete,
EDI additions, decimation, UTM settings and topography/elevation edits. A batch
operation is one step; edits that leave the data unchanged add no step.
Select several stations and choose **Delete** from their context menu to remove
them together. One **Undo** restores the whole selection.

**Edit → Edit history** lists the latest 20 operations. Select a step to move back
or forward; a new edit after undo discards the redo branch. **Open original
survey** opens an independent copy of the survey as it was loaded in this
session, for comparison. History is kept in memory and starts afresh when a
project is loaded. Project files save the current survey, not the undo history.
Resampling opens a separate survey with its own history and retains its source.

---

[Guide contents](README.md) · [← Getting started](getting-started.md) · [Response analysis →](analysis.md)
