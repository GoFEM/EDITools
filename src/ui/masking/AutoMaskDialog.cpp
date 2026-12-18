#include "ui/masking/AutoMaskDialog.h"
#include "ui/masking/AutoMaskSettings.h"
#include "ui/masking/GroupMaskPlots.h"
#include "core/MTSurveyData.h"
#include "ui/masking/AutoMaskJob.h"
#include "ui/workspace/StationSelection.h"
#include "ui/workspace/SurveyHistory.h"
#include <QJsonArray>
#include <QCheckBox>
#include <QComboBox>
#include <QDialog>
#include <QFileDialog>
#include <QHeaderView>
#include <QLabel>
#include <QMessageBox>
#include <QProgressDialog>
#include <QPushButton>
#include <QSaveFile>
#include <QSignalBlocker>
#include <QSplitter>
#include <QTableWidget>
#include <QTextStream>
#include <QVBoxLayout>
#include <boost/archive/binary_oarchive.hpp>
#include <sstream>

namespace {
// Compare just station state: DEM assets and nested resampling snapshots do not
// affect these criteria. Kept in memory only, never written into an audit file.
std::string state(const MTSurveyData &survey) {
  std::ostringstream out; boost::archive::binary_oarchive archive(out);
  for(const auto &name : survey.get_stations_names()) archive << name << survey.get_station_data(name);
  return out.str();
}
}
struct AutoMaskReview::Impl {
  AutoMaskReview *owner;
  std::shared_ptr<MTSurveyData> survey;
  std::shared_ptr<const MTSurveyData> snapshot;
  SurveyHistory *history;
  AutoMaskJob job;
  std::set<std::string> selected;
  QString focusedStation;
  std::function<void()> changed, plan, populate, invalidate, enableSettings;
  QSplitter *splitter;
  QComboBox *scope;
  AutoMaskSettings *settings;
  QPushButton *analyse, *exportAudit, *apply;
  QCheckBox *flaggedOnly, *paired, *linked;
  QTableWidget *table;
  QLabel *summary;
  GroupMaskPlots *plots;
  AutoMask::Result result; AutoMask::Options used;
  std::vector<bool> checked;
  GroupMaskEdits edits;
  bool current() const {
    return snapshot && (history ? snapshot == history->snapshot() : state(*survey) == state(*snapshot));
  }
  Impl(AutoMaskReview *view, std::shared_ptr<MTSurveyData> data, std::set<std::string> selection,
       bool linkTensorMasks, const AutoMask::Options &initial, bool pairPreference, std::function<void()> callback, SurveyHistory *history)
    : owner(view), survey(std::move(data)), history(history), selected(std::move(selection)), changed(std::move(callback)) {
  auto *outer = new QVBoxLayout(owner);
  splitter = new QSplitter(owner); outer->addWidget(splitter, 1);
  auto *left = new QWidget(splitter); auto *layout = new QVBoxLayout(left); layout->setContentsMargins(0, 0, 0, 0);
  scope = new QComboBox(left); scope->setObjectName("autoMaskScope");
  scope->addItems({QObject::tr("Selected sites (%1)").arg(selected.size()), QObject::tr("All enabled sites")});
  scope->setCurrentIndex(selected.empty() ? 1 : 0);

  analyse = new QPushButton(QObject::tr("Analyze"), left); analyse->setObjectName("autoMaskAnalyze");
  flaggedOnly = new QCheckBox(QObject::tr("Flagged only"), left); flaggedOnly->setObjectName("autoMaskFlaggedOnly"); flaggedOnly->setChecked(true);
  exportAudit = new QPushButton(QObject::tr("CSV…"), left); exportAudit->setObjectName("autoMaskExport"); exportAudit->setEnabled(false);
  table = new QTableWidget(left); table->setObjectName("autoMaskCandidates"); table->setColumnCount(6 + AutoMask::criterionCount);
  table->setHorizontalHeaderLabels({QObject::tr("Use"), QObject::tr("Station"), QObject::tr("Component"), QObject::tr("Period (s)"), QObject::tr("Confidence · score"), "ρ+ σ", QObject::tr("Period σ"), QObject::tr("Spatial σ"), QObject::tr("Error / limit"), QObject::tr("Band × error"), QObject::tr("Votes")});
  table->setEditTriggers(QAbstractItemView::NoEditTriggers); table->verticalHeader()->hide(); table->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents); table->horizontalHeader()->setStretchLastSection(true);
  table->setToolTip(QObject::tr("Only high-confidence points start checked. Hover over the confidence or a check for details. Amber cells indicate review. A dash means unavailable. Flagged only also shows manual selections.")); layout->addWidget(table, 1);
  paired = new QCheckBox(QObject::tr("Pair diagonals"), left); paired->setObjectName("autoMaskPair"); paired->setChecked(pairPreference);
  paired->setToolTip(QObject::tr("Also mask Zxx for each checked Zxy point, and Zyy for Zyx. These are associated edits, not independent detections."));
  linked = new QCheckBox(QObject::tr("Link Z / PT"), left); linked->setObjectName("autoMaskLink"); linked->setChecked(linkTensorMasks);
  linked->setToolTip(QObject::tr("Also mask all four PT entries at each checked period. Does not recursively mask other Z components. Tipper candidates affect only their own component; this link applies only to impedance candidates."));
  summary = new QLabel(QObject::tr("Analyze to preview candidates. No masks change until Apply."), left); summary->setWordWrap(true); summary->setObjectName("autoMaskSummary"); layout->addWidget(summary);
  plots = new GroupMaskPlots(splitter, *survey, {}); splitter->setStretchFactor(1, 1); splitter->setSizes({560, 850});
  apply = new QPushButton(QObject::tr("Apply checked"), owner); apply->setObjectName("autoMaskApply"); apply->setEnabled(false);
  owner->addToolGroup(QObject::tr("Mask review"), QObject::tr("Scope"), {scope});
  owner->addToolGroup(QObject::tr("Mask review"), QObject::tr("Review and apply"), {analyse, flaggedOnly, exportAudit, apply});
  owner->addToolGroup(QObject::tr("Mask review"), QObject::tr("Associated edits"), {paired, linked});
  settings = new AutoMaskSettings(initial, *owner);
  plan = [this] {
    edits = snapshot ? AutoMask::maskPlan(*snapshot, result.points, checked, paired->isChecked(), linked->isChecked()) : AutoMask::Edits{};
    const auto chosen = std::count(checked.begin(), checked.end(), true);
    unsigned total = 0; for(const auto &entry : edits) total += entry.second.size();
    unsigned high = 0, suspicious = 0, geological = 0;
    for(const auto &point : result.points) {
      high += point.candidate;
      suspicious += point.confidence == AutoMask::Confidence::Suspicious;
      geological += point.confidence == AutoMask::Confidence::LikelyGeological;
    }
    plots->setEdits(edits, false); apply->setEnabled(total > 0);
    summary->setText(QObject::tr("%1 checked / %2 assessed · %3 mask changes\n%4 high confidence · %5 suspicious · %6 likely geological")
      .arg(chosen).arg(result.points.size()).arg(total).arg(high).arg(suspicious).arg(geological));
    if(result.disabled) summary->setText(summary->text() + QObject::tr(" · %1 disabled sites skipped").arg(result.disabled));
    if(unsigned(std::count(used.criteria.begin(), used.criteria.end(), true)) < used.minimumFlags)
      summary->setText(summary->text() + QObject::tr("\nFewer checks are enabled than required by Min flags. Only manual selections can be applied."));
  };
  populate = [this] {
    const QSignalBlocker block(table); table->setRowCount(0);
    for(unsigned k = 0; k < AutoMask::criterionCount; ++k)
      table->setColumnHidden(5+k, !used.criteria[k]);
    for(unsigned i = 0; i < result.points.size(); ++i) {
      const auto &point = result.points[i];
      if(flaggedOnly->isChecked() && !checked[i] && point.confidence == AutoMask::Confidence::None) continue;
      const int row = table->rowCount(); table->insertRow(row);
      auto *use = new QTableWidgetItem; use->setFlags(Qt::ItemIsEnabled | Qt::ItemIsSelectable | Qt::ItemIsUserCheckable);
      use->setCheckState(checked[i] ? Qt::Checked : Qt::Unchecked); use->setData(Qt::UserRole, i); table->setItem(row, 0, use);
      table->setItem(row, 1, new QTableWidgetItem(QString::fromStdString(point.station)));
      table->setItem(row, 2, new QTableWidgetItem(AutoMask::componentName(point.component)));
      table->setItem(row, 3, new QTableWidgetItem(QString::number(1./point.frequency, 'g', 12)));
      auto *confidence = new QTableWidgetItem(QObject::tr("%1 · %2").arg(AutoMask::confidenceName(point.confidence)).arg(point.evidence));
      confidence->setToolTip(QString::fromStdString(point.reason));
      if(point.confidence != AutoMask::Confidence::None) {
        confidence->setBackground(QColor(point.candidate ? "#fee2e2" : "#fef3c7"));
        confidence->setForeground(QColor("#111827"));
      }
      table->setItem(row, 4, confidence);
      for(unsigned k = 0; k < AutoMask::criterionCount; ++k) {
        auto *cell = new QTableWidgetItem(std::isfinite(point.scores[k]) ? QString::number(point.scores[k], 'g', 3) : QStringLiteral("—"));
        cell->setToolTip(QString::fromStdString(point.details[k]));
        if(k == 0 && point.flagged[0])
          cell->setText(cell->text() + (point.rhoRunLength == 1 ? QObject::tr(" · isolated") :
                                       QObject::tr(" · %1 in a row").arg(point.rhoRunLength)));
        if(point.flagged[k] || (k == 2 && (point.spatialContext || point.spatialUnsupported))) {
          const bool counted = point.flagged[k] && !(k == 0 && point.rhoReviewOnly());
          cell->setBackground(QColor(counted && point.candidate ? "#fee2e2" : "#fef3c7"));
          cell->setForeground(QColor("#111827"));
        }
        table->setItem(row, k+5, cell);
      }
      table->setItem(row, 5 + AutoMask::criterionCount, new QTableWidgetItem(QString::number(point.votes())));
    }
    StationSelection::focusRow(table, focusedStation, 1);
  };
  invalidate = [this] {
    const QSignalBlocker block(table);
    job.cancel(); snapshot.reset();
    result = {}; checked.clear(); edits.clear(); table->setRowCount(0);
    plots->hide(); apply->setEnabled(false); exportAudit->setEnabled(false);
    enableSettings();
    summary->setText(QObject::tr("Settings changed. Analyze to refresh candidates."));
  };
  enableSettings = [this] { const auto o = settings->options(); analyse->setEnabled(std::any_of(o.criteria.begin(), o.criteria.end(), [](bool v) { return v; })); };
  QObject::connect(settings, &AutoMaskSettings::changed, owner, invalidate);
  enableSettings();
  QObject::connect(scope, QOverload<int>::of(&QComboBox::currentIndexChanged), owner, invalidate);
  for(auto *box : {paired, linked}) QObject::connect(box, &QCheckBox::toggled, owner, plan);
  QObject::connect(flaggedOnly, &QCheckBox::toggled, owner, populate);
  QObject::connect(table, &QTableWidget::itemChanged, owner, [this](QTableWidgetItem *item) {
    if(item->column() == 0) { checked.at(item->data(Qt::UserRole).toUInt()) = item->checkState() == Qt::Checked; plan(); }
  });
  QObject::connect(analyse, &QPushButton::clicked, owner, [this] {
    invalidate();
    std::set<std::string> targets = selected;
    if(scope->currentIndex() == 1) { targets.clear(); for(const auto &name : survey->get_stations_names()) if(survey->is_active(name)) targets.insert(name); }
    used = settings->options();
    if(targets.empty() || std::none_of(used.components.begin(), used.components.end(), [](bool v) { return v; })) { summary->setText(QObject::tr("Choose sites and components.")); return; }
    snapshot = this->history ? this->history->snapshot() : std::make_shared<MTSurveyData>(*survey);
    if(!snapshot) return;
    analyse->setEnabled(false);
    summary->setText(QObject::tr("Analyzing stations…"));
    auto *progress = new QProgressDialog(owner);
    progress->setObjectName("autoMaskProgress");
    progress->setLabelText(summary->text());
    job.start(snapshot, targets, used, [this, targets](AutoMaskJob::Outcome outcome) {
      enableSettings();
      if(!outcome.error.isEmpty() || outcome.result.cancelled || !current()) {
        invalidate();
        summary->setText(!outcome.error.isEmpty() ? outcome.error : outcome.result.cancelled ?
                         QObject::tr("Analysis cancelled. No masks changed.") :
                         QObject::tr("Survey changed. Analyze again before applying."));
        return;
      }
      result = std::move(outcome.result);
      for(const auto &point : result.points) checked.push_back(point.candidate);
      auto *replacement = new GroupMaskPlots(nullptr, *snapshot, targets);
      splitter->replaceWidget(1, replacement);
      delete plots;
      plots = replacement;
      plots->show();
      populate(); plan(); exportAudit->setEnabled(!result.points.empty());
    }, progress);
  });
  QObject::connect(exportAudit, &QPushButton::clicked, owner, [this] {
    const auto path = QFileDialog::getSaveFileName(owner, QObject::tr("Export auto-mask audit"), "auto-mask.csv", QObject::tr("CSV (*.csv)")); if(path.isEmpty()) return;
    QSaveFile file(path); if(!file.open(QIODevice::WriteOnly)) { QMessageBox::warning(owner, QObject::tr("Export"), file.errorString()); return; }
    QTextStream out(&file); out.setEncoding(QStringConverter::Utf8); out.setRealNumberPrecision(17);
    out << "# preset=" << AutoMask::presetName(AutoMask::matchingPreset(used)) << ",high_confidence=" << used.highConfidence
        << ",multiscale=" << used.multiscale << ",empirical_scatter=" << used.empiricalScatter << '\n';
    out << "# XY=" << used.components[0] << ",YX=" << used.components[1]
        << ",Tzx=" << used.components[2] << ",Tzy=" << used.components[3] << '\n';
    out << "# minimum_flags=" << used.minimumFlags << ",max_gap_ratio=" << used.maximumGapRatio << ",neighbours=" << used.neighbours << ",radius_km=" << used.radiusKm
        << ",period_tolerance=" << used.periodTolerance << ",min_phase_degrees=" << used.minimumPhaseDifference << ",agreement_degrees=" << used.phaseAgreement << ",rho_grid=" << used.rhoPlus.intervalsPerDecade
        << ",max_tipper_error=" << used.maximumTipperError << ",min_tipper_difference=" << used.minimumTipperDifference << ",tipper_agreement=" << used.tipperAgreement
        << ",max_relative_rho_error=" << used.maximumRelativeRhoError << ",max_phase_error_degrees=" << used.maximumPhaseError
        << ",pair_diagonals=" << paired->isChecked() << ",link_z_pt=" << linked->isChecked() << '\n';
    for(unsigned k = 0; k < AutoMask::criterionCount; ++k) out << "# criterion_" << k << "_enabled=" << used.criteria[k] << (k == 3 ? ",threshold_multiplier=" : k == 4 ? ",threshold_error_multiple=" : ",threshold_sigma=") << used.threshold[k] << '\n';
    out << "station,component,period_s,rho_score,period_score,spatial_score,uncertainty_ratio,band_score,rho_flag,period_flag,spatial_flag,uncertainty_flag,band_flag,suggested,checked,rho_detail,period_detail,spatial_detail,uncertainty_detail,band_detail,rho_run_length,rho_vote,votes,confidence,evidence,reason,period_support,period_windows,band_length,spatial_context,spatial_unsupported\n";
    auto quote = [](const std::string &s) { return '"' + QString::fromStdString(s).replace("\"", "\"\"") + '"'; };
    for(unsigned i = 0; i < result.points.size(); ++i) {
      const auto &p = result.points[i]; out << quote(p.station) << ',' << AutoMask::componentName(p.component) << ',' << 1./p.frequency;
      for(double score : p.scores) out << ',' << (std::isfinite(score) ? QString::number(score, 'g', 17) : QString());
      for(bool flag : p.flagged) out << ',' << flag;
      out << ',' << p.candidate << ',' << checked[i];
      for(const auto &detail : p.details) out << ',' << quote(detail);
      out << ',' << p.rhoRunLength << ',' << (p.flagged[0] && !p.rhoReviewOnly()) << ',' << p.votes()
          << ',' << AutoMask::confidenceName(p.confidence) << ',' << p.evidence << ',' << quote(p.reason)
          << ',' << p.periodSupport << ',' << p.periodWindows << ',' << p.bandLength
          << ',' << p.spatialContext << ',' << p.spatialUnsupported << '\n';
    }
    out.flush(); if(out.status() != QTextStream::Ok || !file.commit()) QMessageBox::warning(owner, QObject::tr("Export"), QObject::tr("Could not save the complete audit."));
  });

    QObject::connect(apply, &QPushButton::clicked, owner, [this] {
      if(edits.empty()) return;
      if(!current()) { invalidate(); summary->setText(QObject::tr("Survey changed. Analyze again before applying.")); return; }
      const auto pending = edits;
      AutoMask::apply(*survey, pending); invalidate();
      if(changed) changed();
    });
    owner->setExportButton("csv", exportAudit); owner->setStateRefresh([this] { emit settings->changed(); });
    QObject::connect(table, &QTableWidget::currentCellChanged, owner, [this](int row, int, int, int) {
      if(row >= 0 && table->item(row, 1)) emit owner->stationActivated(table->item(row, 1)->text());
    });
  }
};
AutoMaskReview::AutoMaskReview(QWidget *parent, std::shared_ptr<MTSurveyData> survey, std::set<std::string> selected,
                              bool link, const AutoMask::Options &options, bool paired, std::function<void()> changed, SurveyHistory *history)
  : WorkspaceView(parent), impl(new Impl(this, std::move(survey), std::move(selected), link, options, paired, std::move(changed), history)) {
  setObjectName("autoMaskReview"); setWindowTitle(tr("Auto-mask review")); resize(1450, 850);
}
AutoMaskReview::~AutoMaskReview() = default;
void AutoMaskReview::selectStation(const QString &name) {
  impl->focusedStation = name;
  StationSelection::focusRow(impl->table, name, 1);
}
void AutoMaskReview::setData(std::shared_ptr<MTSurveyData> survey) { impl->survey = std::move(survey); impl->invalidate(); }
AutoMask::Options AutoMaskReview::options() const { return impl->settings->options(); }
bool AutoMaskReview::paired() const { return impl->paired->isChecked(); }

bool reviewAutoMasks(QWidget *parent, MTSurveyData &survey, const std::set<std::string> &selected,
                     bool linkTensorMasks, const ImpedanceAnalysis::RhoPlusOptions &rhoPlus,
                     AutoMask::Options *preferences, bool *pairPreference)
{
  QDialog dialog(parent); dialog.setObjectName("autoMaskDialog"); dialog.setWindowTitle(QObject::tr("Auto masking"));
  auto options = preferences ? *preferences : AutoMask::Options{}; options.rhoPlus = rhoPlus;
  bool changed = false;
  auto *layout = new QVBoxLayout(&dialog);
  auto *review = new AutoMaskReview(&dialog, std::shared_ptr<MTSurveyData>(&survey, [](MTSurveyData *) {}), selected, linkTensorMasks,
                                  options, pairPreference ? *pairPreference : true, [&] { changed = true; dialog.accept(); });
  layout->addWidget(review); dialog.resize(1450, 850); dialog.exec();
  if(preferences) *preferences = review->options(); if(pairPreference) *pairPreference = review->paired();
  return changed;
}

QJsonObject AutoMaskReview::saveViewState() const {
  auto state = WorkspaceView::saveViewState(); QJsonArray selected;
  for(const auto &name: impl->selected) selected.append(QString::fromStdString(name));
  state["selectedStations"] = selected; return state;
}
void AutoMaskReview::restoreViewState(const QJsonObject &state) {
  if(state.contains("selectedStations")) {
    impl->selected.clear(); for(const auto &name: state["selectedStations"].toArray()) impl->selected.insert(name.toString().toStdString());
    impl->scope->setItemText(0, tr("Selected sites (%1)").arg(impl->selected.size()));
  }
  WorkspaceView::restoreViewState(state);
}
