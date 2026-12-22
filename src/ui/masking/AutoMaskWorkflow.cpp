#include "ui/masking/AutoMaskWorkflow.h"
#include "ui/masking/AutoMaskDialog.h"
#include "ui/masking/AutoMaskDisplay.h"
#include "ui/masking/AutoMaskSettings.h"
#include "ui/workspace/WorkspaceView.h"
#include "ui/plots/MTDataPlot.h"
#include "core/MTSurveyData.h"
#include "ui/workspace/SurveyHistory.h"
#include <QAction>
#include <QLabel>
#include <QHBoxLayout>
#include <QPushButton>
#include <QMainWindow>
#include <QProgressDialog>
#include <QSignalBlocker>
#include <QStatusBar>
#include <QTimer>

AutoMaskWorkflow::AutoMaskWorkflow(QMainWindow &window, SurveyHistory &history,
    const std::vector<std::shared_ptr<MTDataPlot>> &plots, QAction *linkTensorMasks)
  : QObject(&window), window(window), history(history), plots(plots), link(linkTensorMasks) {
  auto action = [&](const char *name, const QString &text, const QString &help, bool checkable = false) {
    auto *a = new QAction(text, &window); a->setObjectName(name); a->setToolTip(help); a->setCheckable(checkable); return a;
  };
  preview = action("actionAuto_mask_preview", tr("Preview"), tr("Red circles show edits Apply will make. Amber bands need review. The strip at the top indicates low precision. Hover for the original errors and contributing frequencies."), true);
  settings = action("actionAuto_mask_settings", tr("Settings…"), tr("Set thresholds, required votes and neighbour limits. Detailed review starts with a copy of these settings."));
  details = action("actionAuto_masking", tr("Detailed review…"), tr("Review scores, check individual candidates and export an audit for selected sites."));
  previous = action("actionAuto_mask_previous", tr("Previous"), tr("Select the previous station in the table and highlight it on the map without applying masks."));
  next = action("actionAuto_mask_next", tr("Next"), tr("Select the next station in the table and highlight it on the map without applying masks."));
  apply = action("actionAuto_mask_apply", tr("Apply"), tr("Apply the current station's previewed masks as one Undo step."));
  applyNext = action("actionAuto_mask_apply_next", tr("Apply + next"), tr("Apply the current preview, then select the next station in the table and on the map."));
  batch = action("actionAuto_mask_selected", tr("Apply to selected"), tr("Analyse all selected, enabled sites using the current checks and apply high-confidence candidates in one Undo step. Cancellation applies nothing. Unselected sites provide references only."));
  pair = action("actionAuto_mask_pair", tr("Pair diagonals"), tr("For impedance candidates, also mask Zxx for Zxy and Zyy for Zyx. Does not affect tipper candidates."), true); pair->setChecked(true);
  const auto names = AutoMaskSettings::criterionNames(), help = AutoMaskSettings::criterionHelp();
  for(unsigned k = 0; k < criteria.size(); ++k) {
    criteria[k] = action(("actionAuto_mask_check" + QString::number(k)).toUtf8().constData(), names[k], help[k], true);
    criteria[k]->setChecked(options.criteria[k]);
    connect(criteria[k], &QAction::toggled, this, [this, k](bool on) { options.criteria[k] = on; optionsChanged(); });
  }
  const QStringList labels{"XY", "YX", "Tzx", "Tzy"};
  for(unsigned c = 0; c < components.size(); ++c) {
    components[c] = action(("actionAuto_mask_" + labels[c]).toUtf8().constData(), labels[c], tr("Include %1 in auto-masking. Independent of plot visibility; real and imaginary parts share a mask.").arg(labels[c]), true);
    components[c]->setChecked(options.components[c]);
    connect(components[c], &QAction::toggled, this, [this, c](bool on) { options.components[c] = on; optionsChanged(); });
  }
  status = new QLabel(&window); status->setObjectName("autoMaskStatus"); window.statusBar()->addPermanentWidget(status);
  banner = new QWidget(&window);
  banner->setObjectName("autoMaskBanner");
  auto *layout = new QHBoxLayout(banner);
  layout->setContentsMargins(6, 2, 6, 3);
  bannerText = new QLabel(banner);
  bannerText->setObjectName("autoMaskWarning");
  bannerText->setTextFormat(Qt::PlainText);
  bannerText->setWordWrap(true);
  bannerText->setStyleSheet("color:#774000; background:#fff3d4; padding:4px; border-left:3px solid #d88a08");
  layout->addWidget(bannerText, 1);
  auto *review = new QPushButton(tr("Review findings…"), banner);
  review->setObjectName("autoMaskReviewFindings");
  layout->addWidget(review);
  connect(review, &QPushButton::clicked, this, &AutoMaskWorkflow::findingsRequested);
  timer = new QTimer(this); timer->setSingleShot(true); timer->setInterval(120);
  connect(timer, &QTimer::timeout, this, &AutoMaskWorkflow::analyseCurrent);
  connect(preview, &QAction::toggled, this, [this] { refresh(); });
  for(auto *a : {pair, link}) connect(a, &QAction::toggled, this, [this] { refresh(); });
  connect(settings, &QAction::triggered, this, &AutoMaskWorkflow::settingsRequested);
  connect(details, &QAction::triggered, this, &AutoMaskWorkflow::review);
  connect(previous, &QAction::triggered, this, [this] { emit navigateRequested(-1); });
  connect(next, &QAction::triggered, this, [this] { emit navigateRequested(1); });
  connect(apply, &QAction::triggered, this, [this] { applyCurrent(false); });
  connect(applyNext, &QAction::triggered, this, [this] { applyCurrent(true); });
  connect(batch, &QAction::triggered, this, &AutoMaskWorkflow::applySelected);
  settingsWorkspace = new WorkspaceView(&window); settingsWorkspace->hide(); settingsWorkspace->setEmbedded();
  settingsEditor = new AutoMaskSettings(options, *settingsWorkspace);
  connect(settingsEditor, &AutoMaskSettings::changed, this, [this] { options = settingsEditor->options(); syncOptions(); optionsChanged(); });
  settingsWorkspace->setStateRefresh([this] { emit settingsEditor->changed(); });

  refresh();
}
void AutoMaskWorkflow::setData(std::shared_ptr<MTSurveyData> data, const QString &station) {
  survey = std::move(data);
  current = station.toStdString();
  settingsEditor->setTipperFloor(survey && survey->is_station_present(current) ?
    survey->get_station_data(current).error_floor_fraction() : 0.);
  refresh();
}
void AutoMaskWorkflow::setSelection(std::set<std::string> stations, int row, int rowCount) {
  if(busy && selected != stations) refresh();
  selected = std::move(stations);
  hasPrevious = row > 0;
  hasNext = row >= 0 && row + 1 < rowCount;
  updateActions();
}
void AutoMaskWorkflow::syncOptions() {
  for(unsigned k = 0; k < criteria.size(); ++k) { const QSignalBlocker b(criteria[k]); criteria[k]->setChecked(options.criteria[k]); }
  for(unsigned c = 0; c < components.size(); ++c) { const QSignalBlocker b(components[c]); components[c]->setChecked(options.components[c]); }
}
void AutoMaskWorkflow::paint(const AutoMask::Edits &edits, const AutoMask::Result *review) {
  const auto found = edits.find(current);
  const std::vector<std::pair<RealDataType, double>> empty;
  for(const auto &plot : plots) plot->set_mask_preview(found == edits.end() ? empty : found->second, review);
  banner->hide();
  if(!review || review->findings.empty()) return;
  QStringList warnings, bands, labels, tips;
  unsigned precision = 0;
  for(const auto &f : review->findings) {
    const auto title = AutoMaskDisplay::title(f);
    if(f.action == AutoMask::Action::LowPrecision) { precision += f.currentPointIndices.size(); continue; }
    if(f.scope == AutoMask::Scope::Component) warnings << title;
    else if(f.code == "TIPPER_PEAK" || f.code == "RAMP_FALLING_RHO" || f.code == "RHO_PLUS_BAND")
      bands << title;
    else labels.append(title);
    tips << title + "\n" + QString::fromStdString(f.detail);
  }
  labels = warnings + bands + labels;
  if(precision) {
    const auto text = tr("%1 tipper values above error limit · review only").arg(precision);
    labels << text;
    tips << text;
  }
  const auto count = labels.size();
  labels = labels.mid(0, 3);
  if(count > 3) labels << tr("+%1 more").arg(count-3);
  bannerText->setText(labels.join("   |   "));
  bannerText->setToolTip(tips.join("\n\n"));
  banner->setVisible(!labels.isEmpty());
}
void AutoMaskWorkflow::optionsChanged() {
  previews.clear();
  settingsEditor->setOptions(options);
  refresh();
}
void AutoMaskWorkflow::refresh() {
  job.cancel();
  busy = false;
  timer->stop(); pending.clear(); paint({}); updateActions();
  if(!preview->isChecked() || !survey) { snapshot.reset(); previews.clear(); }
  status->setText(current.empty() ? QString() : preview->isChecked() ?
    tr("Auto mask · %1: pending").arg(QString::fromStdString(current)) : tr("Station: %1").arg(QString::fromStdString(current)));
  status->setToolTip(QString());
  if(preview->isChecked() && survey && survey->is_station_present(current)) timer->start();
}
void AutoMaskWorkflow::updateActions() {
  const bool hasData = survey && survey->n_stations(), hasCurrent = hasData && survey->is_station_present(current);
  preview->setEnabled(hasData && !busy); settings->setEnabled(!busy); details->setEnabled(hasData && !busy);
  for(auto *a : criteria) a->setEnabled(!busy);
  for(auto *a : components) a->setEnabled(!busy);
  pair->setEnabled(!busy);
  previous->setEnabled(!busy && hasCurrent && hasPrevious);
  next->setEnabled(!busy && hasCurrent && hasNext);
  apply->setEnabled(!busy && preview->isChecked() && !pending.empty());
  applyNext->setEnabled(apply->isEnabled() && next->isEnabled());
  batch->setEnabled(!busy && hasData && std::any_of(selected.begin(), selected.end(), [this](const std::string &n) { return survey->is_station_present(n) && survey->is_active(n); }));
}
void AutoMaskWorkflow::analyseCurrent() {
  if(!preview->isChecked() || !survey || !survey->is_station_present(current)) return;
  const auto data = history.snapshot();
  if(!data) return;
  if(snapshot != data) { snapshot = data; previews.clear(); }
  const auto key = QString::fromStdString(current);
  if(const auto *cached = previews.object(key)) { present(*cached); return; }
  job.start(data, {current}, options, [this, key, data](AutoMaskJob::Outcome outcome) {
    if(data != history.snapshot()) { refresh(); return; }
    if(outcome.result.cancelled) return;
    if(!outcome.error.isEmpty()) {
      status->setText(tr("Auto mask: unavailable")); status->setToolTip(outcome.error);
      return;
    }
    present(outcome.result);
    // Bound the cache by assessed samples, not station count.
    auto cost = std::max<qsizetype>(1, outcome.result.points.size());
    for(const auto &scan : outcome.result.dispersion) cost += scan.result.samples.size();
    previews.insert(key, new AutoMask::Result(std::move(outcome.result)), cost);
  });
}
void AutoMaskWorkflow::present(const AutoMask::Result &result) {
  const auto checked = AutoMask::defaultSelection(result);
  QStringList reasons;
  const auto names = AutoMaskSettings::criterionNames();
  unsigned reviewOnly = 0, suspicious = 0, geological = 0, lowPrecision = 0;
  for(const auto &p : result.points) {
    reviewOnly += p.rhoReviewOnly();
    suspicious += p.confidence == AutoMask::Confidence::Suspicious;
    geological += p.confidence == AutoMask::Confidence::LikelyGeological;
    lowPrecision += p.confidence == AutoMask::Confidence::LowPrecision;
    if(!p.candidate) continue;
    QStringList flags;
    for(unsigned k = 0; k < p.flagged.size(); ++k)
      if(p.flagged[k] && !(k == 0 && p.rhoReviewOnly()) && !(k == 3 && p.uncertaintyReviewOnly)) flags << names[k];
    reasons << tr("%1 · %2 s · %3 · score %4").arg(AutoMask::componentName(p.component)).arg(1./p.frequency, 0, 'g', 6).arg(flags.join(", ")).arg(p.evidence);
  }
  pending = AutoMask::maskPlan(*snapshot, result.points, checked, pair->isChecked(), link->isChecked());
  paint(pending, &result);
  auto message = tr("Auto mask · %1: %2 high confidence").arg(QString::fromStdString(current)).arg(reasons.size());
  if(suspicious || geological) {
    message += tr(" · %1 for review").arg(suspicious + geological);
    reasons << tr("Detailed review shows %1 suspicious and %2 likely geological points. These start unchecked.")
                 .arg(suspicious).arg(geological);
  }
  if(reviewOnly) {
    message += tr(" · %1 Rho+ flags withheld").arg(reviewOnly);
    reasons << tr("Open Detailed review for Rho+ flags without another check or across consecutive periods. These flags add no votes.");
  }
  if(lowPrecision) message += tr(" · %1 low precision").arg(lowPrecision);
  if(!result.dispersion.empty()) {
    reasons << AutoMaskDisplay::dispersionText(result);
    if(std::none_of(result.dispersion.begin(), result.dispersion.end(),
                    [](const auto &scan) { return scan.result.tested || scan.result.edgeEstimates; }))
      message += tr(" · Causality unavailable");
  }
  status->setText(message);
  if(!pending.empty()) reasons.prepend(AutoMaskDisplay::planText(pending));
  status->setToolTip(reasons.isEmpty() ? tr("No candidates with the enabled checks. Open Detailed review for scores and reasons.") : reasons.join('\n'));
  updateActions();
}
void AutoMaskWorkflow::applyCurrent(bool advance) {
  if(!apply->isEnabled() || !survey || pending.empty()) return;
  if(snapshot != history.snapshot()) { refresh(); return; }
  timer->stop(); const auto edits = std::move(pending);
  AutoMask::apply(*survey, edits); history.recordMasks(tr("Auto masking"), {current});
  emit masksApplied();
  if(advance) emit navigateRequested(1);
}
void AutoMaskWorkflow::applySelected() {
  if(!batch->isEnabled() || !survey) return;
  const auto data = history.snapshot();
  if(!data) return;
  timer->stop();
  busy = true;
  updateActions();
  auto *progress = new QProgressDialog(&window);
  progress->setObjectName("autoMaskBatchProgress");
  progress->setLabelText(tr("Analyzing selected sites…"));
  job.start(data, selected, options, [this, data](AutoMaskJob::Outcome outcome) {
    busy = false;
    if(!outcome.error.isEmpty()) window.statusBar()->showMessage(outcome.error, 10000);
    else if(!outcome.result.cancelled && data == history.snapshot()) {
      const auto checked = AutoMask::defaultSelection(outcome.result);
      const auto edits = AutoMask::maskPlan(*data, outcome.result.points, checked, pair->isChecked(), link->isChecked());
      if(!edits.empty()) {
        AutoMask::apply(*survey, edits);
        history.recordMasks(tr("Auto masking selected sites"), selected);
        emit masksApplied();
      } else window.statusBar()->showMessage(tr("No masks applied. Open Detailed review to inspect individual flags."), 8000);
    }
    refresh();
  }, progress);
}
void AutoMaskWorkflow::review() { if(survey) emit reviewRequested(); }
bool AutoMaskWorkflow::pairDiagonals() const { return pair->isChecked(); }
