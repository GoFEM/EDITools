#include "ui/masking/AutoMaskSettings.h"
#include "core/AutoMaskSource.h"
#include "core/MTSurveyData.h"
#include "ui/ToolTips.h"
#include "ui/workspace/WorkspaceView.h"
#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QDoubleValidator>
#include <QFileDialog>
#include <QLabel>
#include <QLineEdit>
#include <QMessageBox>
#include <QPushButton>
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
    tr("Compare effective resistivity, phase and absolute tipper errors with their limits times this multiplier. Tipper uncertainty starts in review only. Choose its action under Mask diagnostics."),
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
    {tr("Max ratio"), gap, tr("A larger ratio between adjacent periods breaks a Rho+ run and separates high-error runs. It also blocks dispersion, period, neighbour and noisy-band checks across the gap.")},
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

  const auto diagnostics = tr("Mask diagnostics");
  policy = new QComboBox(&view);
  policy->setObjectName("autoMaskPolicy");
  policy->addItem(tr("Native (v2)"), int(AutoMask::Policy::Native));
  policy->addItem(tr("Legacy (v1)"), int(AutoMask::Policy::Legacy));
  tipperAction = new QComboBox(&view);
  tipperAction->setObjectName("autoMaskTipperAction");
  tipperAction->addItems({tr("Review only"), tr("Allow votes")});
  for(auto *box : {policy, tipperAction})
    connect(box, &QComboBox::currentIndexChanged, this, &AutoMaskSettings::changed);
  tipperLimit = new QLabel(&view);
  tipperLimit->setObjectName("autoMaskTipperLimit");
  view.addToolGroup(diagnostics, tr("Mask policy"), {
    {tr("Analysis"), policy, tr("Native follows original measurements through verified interpolation records. Legacy scores only the displayed grid, fits Rho+ jointly and allows tipper errors to vote.")},
    {tr("Tipper errors"), tipperAction, tr("Review only retains error bars and flags without adding votes or score bonuses. Allow votes restores uncertainty-based nominations.")}});
  policy->setMinimumContentsLength(12);
  tipperAction->setMinimumContentsLength(12);
  view.addToolGroup(page, tr("Tipper limit"), {tipperLimit});

  sourceErrors = check("autoMaskSourceErrors", tr("Original errors"), tr("Review extreme reported errors, including those replaced by a floor. A replacement alone is insufficient."));
  polarity = check("autoMaskPolarity", tr("Polarity"), tr("Check for sustained phase reversals using nearby stations and related channels. This check can never change a sign or mask a value."));
  extremeError = new QLineEdit(&view);
  extremeError->setObjectName("autoMaskExtremeError");
  extremeError->setMaximumWidth(95);
  auto *positive = new QDoubleValidator(1.e-30, 1.e150, 15, extremeError);
  positive->setLocale(QLocale::c());
  extremeError->setValidator(positive);
  connect(extremeError, &QLineEdit::editingFinished, this, &AutoMaskSettings::changed);
  view.addToolGroup(diagnostics, tr("Source checks"), {
    sourceErrors, {tr("Above (Ω)"), extremeError, tr("Absolute reported impedance standard error. Scientific notation is accepted. A declared EDI missing marker squared is also reported.")},
    polarity});

  realImaginary = check("autoMaskRealImaginary", tr("Real → imaginary"),
    tr("Compare the imaginary part of normalized impedance or tipper with the prediction from its real part. Native measurements only. Dispersion checks never vote or preselect masks."));
  amplitudePhase = check("autoMaskAmplitudePhase", tr("ρ → phase"),
    tr("Compare XY and −YX phase with the minimum-phase prediction from apparent resistivity. Valid multidimensional responses may disagree. Review only."));
  dispersionEdges = check("autoMaskDispersionEdges", tr("Check edges"),
    tr("Also estimate the ends of each continuous band, including the first and last periods. These provisional comparisons assume flat tails. At either endpoint at least half the kernel lies outside the band."));
  dispersionSigma = decimal("autoMaskDispersionSigma", .1, 100., .5);
  dispersionEdge = decimal("autoMaskDispersionEdge", .5, 3., .1);
  view.addToolGroup(diagnostics, tr("Causality"), {
    realImaginary, amplitudePhase, dispersionEdges,
    {tr("Review σ"), dispersionSigma, tr("Review a mismatch beyond this many propagated standard errors plus the estimated bandwidth and sampling allowances. Neither check adds votes.")},
    {tr("Edge (decades)"), dispersionEdge, tr("Minimum span on each side for an interior test. Check edges adds provisional estimates within these margins. Max ratio in Mask settings breaks the band at large gaps.")}});

  shapes = check("autoMaskShapes", tr("Curve shapes"), tr("Review smooth phase ramps, ramps with falling resistivity and possible near-field responses on original periods."));
  bandFits = check("autoMaskBandFits", tr("Fit Rho+ by band"), tr("Fit separate continuous bands. A sustained stable misfit is for review. Turning this off uses a joint fit for the point test."));
  bandSamples = integer("autoMaskBandSamples", 3, 500);
  bandGap = decimal("autoMaskBandGap", 1.01, 100., .1);
  bandSpan = decimal("autoMaskBandSpan", .01, 10., .1);
  bandFraction = decimal("autoMaskBandFraction", 1., 100., 5.);
  bandSigma = decimal("autoMaskBandSigma", .1, 100., .1);
  view.addToolGroup(diagnostics, tr("Impedance bands"), {
    shapes, bandFits,
    {tr("Min samples"), bandSamples, tr("Minimum number of distinct native measurements in a review interval.")},
    {tr("Min decades"), bandSpan, tr("Minimum log-period span for a shape window or a sustained Rho+ finding.")},
    {tr("Gap ratio"), bandGap, tr("Break a band at a mask or when the ratio of adjacent usable periods exceeds this value.")},
    {tr("Rho+ σ"), bandSigma, tr("Count the larger absolute normalized log-resistivity or phase residual at each period.")},
    {tr("Above (%)"), bandFraction, tr("Minimum percentage of the band exceeding the Rho+ sigma threshold.")}});

  tipperPeaks = check("autoMaskPeaks", tr("Local peaks"), tr("Review local maxima in the complex residual to interpolation between two native flanks. Both thresholds must be exceeded."));
  peakDifference = decimal("autoMaskPeakDifference", .001, 10., .01);
  peakSigma = decimal("autoMaskPeakSigma", .1, 100., .5);
  peakSpacing = decimal("autoMaskPeakSpacing", .01, 2., .01);
  view.addToolGroup(diagnostics, tr("Tipper peaks"), {
    tipperPeaks,
    {tr("Min |ΔT|"), peakDifference, tr("Minimum absolute complex tipper difference.")},
    {tr("Min σ"), peakSigma, tr("Minimum residual in combined standard errors of the centre and weighted flanks.")},
    {tr("Max decades"), peakSpacing, tr("Maximum log-period distance to each of the two neighbouring measurements.")}});

  mainEdi = new QPushButton(tr("Main EDI folder…"), &view);
  delivery = new QPushButton(tr("Station CSV…"), &view);
  clearReferences = new QPushButton(tr("Clear"), &view);
  coverage = new QLabel(&view);
  coverage->setObjectName("autoMaskReferences");
  view.addToolGroup(diagnostics, tr("Optional references"), {
    {{}, mainEdi, tr("Compare reported errors only for unique matches with identical complex values. References are kept in this session only.")},
    {{}, delivery, tr("Load station delivery counts from a CSV with station and invprep_zxy_cells, invprep_zyx_cells or invprep_tipper_cells columns.")},
    clearReferences, coverage});
  connect(mainEdi, &QPushButton::clicked, this, [this] { loadReference(true); });
  connect(delivery, &QPushButton::clicked, this, [this] { loadReference(false); });
  connect(clearReferences, &QPushButton::clicked, this, [this] { references.reset(); emit changed(); });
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
  result.policy = static_cast<AutoMask::Policy>(policy->currentData().toInt());
  result.tipperErrorVotes = tipperAction->currentIndex() == 1;
  result.sourceErrors = sourceErrors->isChecked();
  result.shapes = shapes->isChecked();
  result.polarity = polarity->isChecked();
  result.bandFits = bandFits->isChecked();
  result.tipperPeaks = tipperPeaks->isChecked();
  result.realImaginary = realImaginary->isChecked();
  result.amplitudePhase = amplitudePhase->isChecked();
  result.dispersionEdges = dispersionEdges->isChecked();
  result.dispersionSigma = dispersionSigma->value();
  result.dispersionEdge = dispersionEdge->value();
  if(extremeError->hasAcceptableInput()) result.extremeImpedanceError = QLocale::c().toDouble(extremeError->text());
  result.bandSamples = bandSamples->value();
  result.bandGapRatio = bandGap->value();
  result.bandDecades = bandSpan->value();
  result.bandFraction = bandFraction->value()/100.;
  result.bandSigma = bandSigma->value();
  result.peakDifference = peakDifference->value();
  result.peakSigma = peakSigma->value();
  result.peakSpacing = peakSpacing->value();
  result.references = references;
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
  policy->setCurrentIndex(policy->findData(int(options.policy)));
  tipperAction->setCurrentIndex(options.tipperErrorVotes ? 1 : 0);
  sourceErrors->setChecked(options.sourceErrors);
  shapes->setChecked(options.shapes);
  polarity->setChecked(options.polarity);
  bandFits->setChecked(options.bandFits);
  tipperPeaks->setChecked(options.tipperPeaks);
  realImaginary->setChecked(options.realImaginary);
  amplitudePhase->setChecked(options.amplitudePhase);
  dispersionEdges->setChecked(options.dispersionEdges);
  dispersionSigma->setValue(options.dispersionSigma);
  dispersionEdge->setValue(options.dispersionEdge);
  const auto compact = QString::number(options.extremeImpedanceError, 'g', 6);
  extremeError->setText(compact.toDouble() == options.extremeImpedanceError ?
                        compact : QString::number(options.extremeImpedanceError, 'g', 15));
  bandSamples->setValue(options.bandSamples);
  bandGap->setValue(options.bandGapRatio);
  bandSpan->setValue(options.bandDecades);
  bandFraction->setValue(options.bandFraction*100.);
  bandSigma->setValue(options.bandSigma);
  peakDifference->setValue(options.peakDifference);
  peakSigma->setValue(options.peakSigma);
  peakSpacing->setValue(options.peakSpacing);
  references = options.references;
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
  const bool native = current.policy == AutoMask::Policy::Native;
  const bool dispersion = native && ((current.realImaginary && (z || t)) || (current.amplitudePhase && z));
  auto enabled = current.criteria;
  if (!z) enabled[0] = false;
  if (!z && !t) enabled.fill(false);
  for (unsigned k = 0; k < criteria.size(); ++k) show(thresholds[k], enabled[k]);
  show(density, enabled[0]);
  show(gap, dispersion || std::any_of(enabled.begin(), enabled.end(), [](bool on) { return on; }));
  show(multiscale, enabled[1]);
  show(empiricalScatter, enabled[1] || enabled[2]);
  show(radius, enabled[2]);
  show(neighbours, enabled[2]);
  show(tolerance, enabled[2]);
  for (auto *widget : {departure, agreement}) show(widget, enabled[2] && z);
  for (auto *widget : {tipperDeparture, tipperAgreement}) show(widget, enabled[2] && t);
  for (auto *widget : {rhoError, phaseError}) show(widget, enabled[3] && z);
  show(tipperError, enabled[3] && t);
  show(tipperAction, native && enabled[3] && t);
  const auto limit = current.maximumTipperError * current.threshold[3];
  tipperLimit->setText(tr("%1 · %2").arg(limit, 0, 'g', 4)
    .arg(native && !current.tipperErrorVotes ? tr("review only") : tr("can vote")) +
    (limit < floor ? tr("\nBelow floor %1").arg(floor, 0, 'g', 4) : QString()));
  tipperLimit->setToolTip(tr("The effective tipper limit is the absolute error limit times the preset multiplier. Change its action in Mask diagnostics."));
  show(tipperLimit, enabled[3] && t);
  show(sourceErrors, native);
  show(extremeError, native && (current.sourceErrors || dispersion) && z);
  show(realImaginary, native && (z || t));
  show(amplitudePhase, native && z);
  show(dispersionEdges, dispersion);
  show(dispersionSigma, dispersion);
  show(dispersionEdge, dispersion);
  show(polarity, native && z);
  show(shapes, native && z);
  show(bandFits, native && enabled[0]);
  const bool bands = native && z && (current.shapes || (enabled[0] && current.bandFits));
  show(bandSamples, bands);
  show(bandGap, bands);
  show(bandSpan, bands);
  show(bandFraction, native && enabled[0] && current.bandFits);
  show(bandSigma, native && enabled[0] && current.bandFits);
  show(tipperPeaks, native && t && enabled[1]);
  for(auto *widget : {peakDifference, peakSigma, peakSpacing}) show(widget, native && t && enabled[1] && current.tipperPeaks);
  show(mainEdi, native);
  show(delivery, native);
  show(coverage, native);
  show(clearReferences, native && references);
  coverage->setText(references ? tr("%1 EDI · %2 rows").arg(references->edi ? references->edi->n_stations() : 0)
                    .arg(references->delivery.size()) : tr("No references"));
  if(native && z && (current.polarity || current.shapes)) {
    show(radius, true);
    show(neighbours, true);
    if(current.polarity) show(agreement, true);
  }
}

void AutoMaskSettings::setTipperFloor(double value) {
  if(floor == value) return;
  floor = value;
  updateControls();
}

void AutoMaskSettings::loadReference(bool edi) {
  const auto path = edi ? QFileDialog::getExistingDirectory(&view, tr("Choose main EDI folder")) :
    QFileDialog::getOpenFileName(&view, tr("Station delivery table"), {}, tr("CSV (*.csv)"));
  if(path.isEmpty()) return;
  auto data = std::make_shared<AutoMask::ReferenceData>();
  if(references) *data = *references;
  try {
    if(edi) {
      QDir dir(path);
      std::vector<std::string> files;
      for(const auto &file : dir.entryList({"*.edi"}, QDir::Files)) files.push_back(dir.filePath(file).toStdString());
      if(files.empty()) throw std::runtime_error("No EDI files found in this folder.");
      auto survey = std::make_shared<MTSurveyData>();
      const auto duplicates = survey->load_from_edi(files);
      if(!duplicates.empty()) throw std::runtime_error("Duplicate reference station " + duplicates.front());
      data->edi = survey;
    } else {
      QFile file(path);
      if(!file.open(QIODevice::ReadOnly)) throw std::runtime_error(file.errorString().toStdString());
      std::istringstream input(file.readAll().toStdString());
      data->readDelivery(input);
    }
    references = data;
    emit changed();
  } catch(const std::exception &error) {
    QMessageBox::warning(&view, tr("Reference unavailable"), QString::fromUtf8(error.what()));
  }
}
