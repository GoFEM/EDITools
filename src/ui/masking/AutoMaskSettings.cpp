#include "ui/masking/AutoMaskSettings.h"
#include "ui/ToolTips.h"
#include "ui/workspace/WorkspaceView.h"
#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QSignalBlocker>
#include <QSpinBox>
#include <QStandardItemModel>
#include <algorithm>

QStringList AutoMaskSettings::criterionNames() {
  return {tr("Rho+"), tr("Period outliers"), tr("Neighbours"), tr("Uncertainty"), tr("Noisy band")};
}

QStringList AutoMaskSettings::criterionHelp() {
  return {
    tr("Compare resistivity and phase with a 1-D Rho+ fit. An isolated misfit counts only when another check flags the same component and period. Consecutive misfits may reflect geological structure and are shown for review only. Only converged, grid-stable fits contribute."),
    tr("Compare a point with a local trend in log period, leaving that point out. The larger deviation in log resistivity or circular phase counts once. Tippers use real and imaginary values. The trend needs valid samples on both sides and cannot cross large gaps."),
    tr("Compare impedance phase or complex tipper values with nearby enabled stations, allowing for local trends in the offsets. At least three neighbours and 75% agreement are required. Raw offsets without a reliable trend are for review only."),
    tr("Flag a large reported resistivity, phase or absolute tipper error, including at endpoints and isolated periods. The threshold multiplies the error limits in the Uncertainty group. Data and error floors stay unchanged."),
    tr("Flag at least three consecutive reversals in one channel. Each step must exceed the threshold times the combined errors at the two periods. This avoids treating an isolated spike on a slope as a noisy band.")};
}

AutoMaskSettings::AutoMaskSettings(const AutoMask::Options &options, WorkspaceView &view)
  : QObject(&view), view(view) {
  const auto page = tr("Mask settings");
  auto check = [&](const QString &name, const QString &label, const QString &tip) {
    auto *box = new QCheckBox(label, &view);
    box->setObjectName(name);
    ToolTips::set(box, tip);
    connect(box, &QCheckBox::toggled, this, &AutoMaskSettings::changed);
    return box;
  };
  auto integer = [&](const QString &name, int low, int high) {
    auto *box = new QSpinBox(&view);
    box->setObjectName(name);
    box->setRange(low, high);
    box->setKeyboardTracking(false);
    connect(box, QOverload<int>::of(&QSpinBox::valueChanged), this, &AutoMaskSettings::changed);
    return box;
  };
  auto decimal = [&](const QString &name, double low, double high, double step = 1.) {
    auto *box = new QDoubleSpinBox(&view);
    box->setObjectName(name);
    if (low == .001) box->setDecimals(3);
    box->setRange(low, high);
    box->setSingleStep(step);
    box->setKeyboardTracking(false);
    connect(box, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, &AutoMaskSettings::changed);
    return box;
  };

  using AutoMask::Preset;
  preset = new QComboBox(&view);
  preset->setObjectName("autoMaskPreset");
  for (auto mode : {Preset::Conservative, Preset::Balanced, Preset::Aggressive, Preset::Custom})
    preset->addItem(QString::fromUtf8(AutoMask::presetName(mode)), static_cast<int>(mode));
  // Custom describes manual edits. It is never a command to reset the controls.
  if (auto *model = qobject_cast<QStandardItemModel *>(preset->model()))
    model->item(preset->findData(static_cast<int>(Preset::Custom)))->setEnabled(false);
  connect(preset, QOverload<int>::of(&QComboBox::currentIndexChanged), this, [this](int index) {
    if (index < 0) return;
    const auto mode = static_cast<Preset>(preset->itemData(index).toInt());
    if (mode == Preset::Custom) return;
    setSensitivity(AutoMask::preset(mode));
    emit changed();
  });
  votes = integer("autoMaskMinimumFlags", 1, AutoMask::criterionCount);
  highConfidence = integer("autoMaskHighConfidence", 1, 100);
  view.addToolGroup(page, tr("Sensitivity"), {
    {tr("Preset"), preset, tr("Set the check thresholds, minimum flags, score cutoff, multiscale and empirical scatter options. Your components, enabled checks, error limits and search settings stay in place. Edit a preset value to switch to Custom.")},
    {tr("Min flags"), votes, tr("Minimum number of eligible checks flagging the same component and period. An isolated Rho+ misfit needs another flag to count. Consecutive Rho+ misfits add no votes.")},
    {tr("Score ≥"), highConfidence, tr("High confidence requires both the minimum number of eligible flags and an evidence score at least this high. The score ranks evidence and does not estimate probability. Amber points are for review only. No masks change until you apply them.")}});
  preset->setMinimumContentsLength(12);

  WorkspaceView::Tools componentRow;
  const QStringList labels{"XY", "YX", "Tzx", "Tzy"};
  for (unsigned c = 0; c < components.size(); ++c) {
    components[c] = check("autoMask" + labels[c], labels[c],
      tr("Include %1 even when its plot is hidden. Real and imaginary parts share a mask.").arg(labels[c]));
    componentRow.emplace_back(components[c]);
  }
  view.addToolGroup(page, tr("Components"), componentRow);

  WorkspaceView::Tools criteriaRow;
  const auto names = criterionNames(), help = criterionHelp();
  for (unsigned k = 0; k < criteria.size(); ++k) {
    criteria[k] = check("autoMaskCriterion" + QString::number(k), names[k], help[k]);
    thresholds[k] = decimal("autoMaskThreshold" + QString::number(k), .1, 100., .1);
    thresholds[k]->setSuffix(k == 3 ? tr(" × limit") : k == 4 ? tr(" × error") : tr(" σ"));
    thresholds[k]->setAccessibleName(tr("%1 threshold").arg(names[k]));
    ToolTips::set(thresholds[k], help[k]);
    criteriaRow.emplace_back(criteria[k]);
    criteriaRow.emplace_back(thresholds[k]);
  }
  view.addToolGroup(page, tr("Checks and thresholds"), criteriaRow);

  multiscale = check("autoMaskMultiscale", tr("Multiscale"),
    tr("The five-point trend determines the flag. Check seven and eleven points where available to see how consistently the outlier appears. This changes the evidence score while counting the flag only once."));
  empiricalScatter = check("autoMaskEmpiricalScatter", tr("Empirical scatter"),
    tr("Include scatter around local period and neighbour trends in the estimated uncertainty. Reported errors and error floors stay unchanged."));
  density = integer("autoMaskDensity", 4, 48);
  gap = decimal("autoMaskGap", 1.01, 100., .1);
  view.addToolGroup(page, tr("Period checks"), {
    multiscale, empiricalScatter,
    {tr("Max ratio"), gap, tr("A larger ratio between adjacent periods breaks a Rho+ run and separates high-error runs and blocks period, neighbour and noisy-band checks across the gap.")},
    {tr("Rho+ grid"), density, tr("Rho+ intervals per decade. Error floors come from the main data and stay unchanged.")}});

  radius = decimal("autoMaskRadius", .01, 20000.);
  neighbours = integer("autoMaskNeighbours", 3, 50);
  tolerance = decimal("autoMaskTolerance", 0., 10., .01);
  departure = decimal("autoMaskDeparture", .1, 180.);
  agreement = decimal("autoMaskAgreement", .1, 60.);
  tipperDeparture = decimal("autoMaskTipperDeparture", .001, 10., .01);
  tipperAgreement = decimal("autoMaskTipperAgreement", .001, 10., .01);
  view.addToolGroup(page, tr("Neighbours"), {
    {tr("Radius (km)"), radius, tr("Maximum WGS84 distance to reference stations.")},
    {tr("Neighbours"), neighbours, tr("Maximum number of nearby stations to use for a comparison.")},
    {tr("Period match (%)"), tolerance, tr("Relative period tolerance. Matches must be unique on both sides. No frequency interpolation is used.")},
    {tr("Min phase offset (°)"), departure, tr("Spatial phase departure must meet this minimum and exceed the sigma threshold.")},
    {tr("Phase agreement (°)"), agreement, tr("At least three and 75% of matched neighbours must agree within this angle of their circular medoid.")},
    {tr("Min tipper offset"), tipperDeparture, tr("Minimum complex tipper difference from neighbours, in addition to the standardized residual threshold.")},
    {tr("Tipper agreement"), tipperAgreement, tr("At least three and 75% of matched neighbours must agree within this complex tipper distance.")}});

  rhoError = decimal("autoMaskRhoError", .1, 10000.);
  phaseError = decimal("autoMaskPhaseError", .1, 360.);
  tipperError = decimal("autoMaskTipperError", .001, 10., .01);
  view.addToolGroup(page, tr("Uncertainty"), {
    {tr("Max ρ error (%)"), rhoError, tr("Base limit for the one-sigma resistivity error divided by resistivity. The uncertainty threshold multiplies this limit.")},
    {tr("Max phase error (°)"), phaseError, tr("Base limit for one-sigma phase error. Either resistivity or phase error exceeding its limit gives one uncertainty flag.")},
    {tr("Max tipper error"), tipperError, tr("Absolute one-sigma error limit for either part of Tzx or Tzy. Zero tippers remain valid.")}});

  connect(this, &AutoMaskSettings::changed, this, &AutoMaskSettings::updateControls);
  setOptions(options);
}

AutoMask::Options AutoMaskSettings::options() const {
  AutoMask::Options result;
  for (unsigned k = 0; k < criteria.size(); ++k) {
    result.criteria[k] = criteria[k]->isChecked();
    result.threshold[k] = thresholds[k]->value();
  }
  for (unsigned c = 0; c < components.size(); ++c) result.components[c] = components[c]->isChecked();
  result.minimumFlags = votes->value();
  result.highConfidence = highConfidence->value();
  result.multiscale = multiscale->isChecked();
  result.empiricalScatter = empiricalScatter->isChecked();
  result.neighbours = neighbours->value();
  result.rhoPlus.intervalsPerDecade = density->value();
  result.maximumGapRatio = gap->value();
  result.radiusKm = radius->value();
  result.periodTolerance = tolerance->value() / 100.;
  result.minimumPhaseDifference = departure->value();
  result.phaseAgreement = agreement->value();
  result.maximumRelativeRhoError = rhoError->value() / 100.;
  result.maximumPhaseError = phaseError->value();
  result.maximumTipperError = tipperError->value();
  result.minimumTipperDifference = tipperDeparture->value();
  result.tipperAgreement = tipperAgreement->value();
  return result;
}

void AutoMaskSettings::setSensitivity(const AutoMask::Options &options) {
  const QSignalBlocker block(this);
  for (unsigned k = 0; k < thresholds.size(); ++k) thresholds[k]->setValue(options.threshold[k]);
  votes->setValue(options.minimumFlags);
  highConfidence->setValue(options.highConfidence);
  multiscale->setChecked(options.multiscale);
  empiricalScatter->setChecked(options.empiricalScatter);
}

void AutoMaskSettings::setOptions(const AutoMask::Options &options) {
  const QSignalBlocker block(this);
  setSensitivity(options);
  for (unsigned k = 0; k < criteria.size(); ++k) criteria[k]->setChecked(options.criteria[k]);
  for (unsigned c = 0; c < components.size(); ++c) components[c]->setChecked(options.components[c]);
  neighbours->setValue(options.neighbours);
  density->setValue(options.rhoPlus.intervalsPerDecade);
  gap->setValue(options.maximumGapRatio);
  radius->setValue(options.radiusKm);
  tolerance->setValue(options.periodTolerance * 100.);
  departure->setValue(options.minimumPhaseDifference);
  agreement->setValue(options.phaseAgreement);
  rhoError->setValue(options.maximumRelativeRhoError * 100.);
  phaseError->setValue(options.maximumPhaseError);
  tipperError->setValue(options.maximumTipperError);
  tipperDeparture->setValue(options.minimumTipperDifference);
  tipperAgreement->setValue(options.tipperAgreement);
  updateControls();
}

void AutoMaskSettings::updateControls() {
  // Workspace restore also reaches this path, after all saved values are loaded.
  const auto current = options();
  const QSignalBlocker block(preset);
  preset->setCurrentIndex(preset->findData(static_cast<int>(AutoMask::matchingPreset(current))));
  const auto show = [this](QWidget *widget, bool visible) {
    widget->setEnabled(visible);
    view.setToolVisible(widget, visible);
  };
  const bool z = current.components[0] || current.components[1];
  const bool t = current.components[2] || current.components[3];
  auto enabled = current.criteria;
  if (!z) enabled[0] = false;
  if (!z && !t) enabled.fill(false);
  for (unsigned k = 0; k < criteria.size(); ++k) show(thresholds[k], enabled[k]);
  show(density, enabled[0]);
  show(gap, std::any_of(enabled.begin(), enabled.end(), [](bool on) { return on; }));
  show(multiscale, enabled[1]);
  show(empiricalScatter, enabled[1] || enabled[2]);
  show(radius, enabled[2]);
  show(neighbours, enabled[2]);
  show(tolerance, enabled[2]);
  for (auto *widget : {departure, agreement}) show(widget, enabled[2] && z);
  for (auto *widget : {tipperDeparture, tipperAgreement}) show(widget, enabled[2] && t);
  for (auto *widget : {rhoError, phaseError}) show(widget, enabled[3] && z);
  show(tipperError, enabled[3] && t);
}
