#include "ui/masking/AutoMaskDialog.h"
#include "ui/masking/AutoMaskDisplay.h"
#include "core/AutoMaskSource.h"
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
#include <numeric>
#include <QHBoxLayout>

namespace {
// The standalone dialog has no SurveyHistory. Its survey copy shares
// immutable resampling sources, so only the current stations can diverge.
// This comparison stays in memory and never goes into the audit file.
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
  std::vector<bool> checked, keepDiagonal;
  GroupMaskEdits edits;
  QWidget *groups;
  QTableWidget *findings;
  QLabel *evidence;
  QPushButton *keepOther, *keep, *bands, *allPoints, *polarity, *source, *dispersion;
  int active = -1;

  void updateGroups() {
    const QSignalBlocker guard(findings);
    for(int row = 0; row < findings->rowCount(); ++row) {
      auto *item = findings->item(row, 0);
      const auto &f = result.findings[item->data(Qt::UserRole).toUInt()];
      if(!f.selectable()) continue;
      const auto n = std::count_if(f.currentPointIndices.begin(), f.currentPointIndices.end(),
        [&](std::size_t k) { return checked[k]; });
      item->setCheckState(!n ? Qt::Unchecked : std::size_t(n) == f.currentPointIndices.size() ?
                          Qt::Checked : Qt::PartiallyChecked);
      findings->item(row, 5)->setText(QString("%1/%2").arg(n).arg(f.currentPointIndices.size()));
    }
  }

  void selectGroup(int index, bool announce = false) {
    active = index;
    const auto *f = active < 0 ? nullptr : &result.findings.at(active);
    const bool component = f && f->selectable() && f->scope == AutoMask::Scope::Component;
    const bool z = component && (f->component == RealZxy || f->component == RealZyx);
    keepOther->setVisible(z);
    if(z) keepOther->setText(f->component == RealZxy ? tr("Mask XY, keep XX") : tr("Mask YX, keep YY"));
    keep->setVisible(f && f->selectable());
    bands->setVisible(component && std::any_of(result.findings.begin(), result.findings.end(), [&](const AutoMask::Finding &other) {
      return other.station == f->station && other.component == f->component && other.scope == AutoMask::Scope::Band;
    }));
    polarity->setVisible(f && f->action == AutoMask::Action::InspectPolarity && owner->receivers(SIGNAL(inspectPolarity(QString,QString))));
    dispersion->setVisible(f && f->action == AutoMask::Action::InspectDispersion &&
                           owner->receivers(SIGNAL(inspectDispersion(QString,int,bool,double))));
    allPoints->setEnabled(f);
    if(f) {
      focusedStation = QString::fromStdString(f->station);
      const auto text = QString::fromUtf8(AutoMask::scopeName(f->scope)) + "  ·  " + AutoMaskDisplay::title(*f) +
        "  ·  " + AutoMask::actionName(f->action) + "\n" +
        QString::fromStdString(f->detail);
      evidence->setText(text);
      evidence->setToolTip(text);
      const auto &targets = f->currentPointIndices;
      const bool shade = f->scope != AutoMask::Scope::Component && !targets.empty();
      plots->highlight(f->station, f->component, shade ? 1./result.points[targets.front()].frequency : 0.,
                       shade ? 1./result.points[targets.back()].frequency : 0.);
    } else {
      const QSignalBlocker guard(findings);
      findings->clearSelection();
      findings->setCurrentCell(-1, -1);
      evidence->setText(tr("Select a finding to inspect its measurements. Check a box to stage edits."));
      evidence->setToolTip({});
      plots->highlight({}, RealZxy, 0., 0.);
    }
    populate();
    if(announce && f) emit owner->stationActivated(focusedStation);
  }

  void stage(const AutoMask::Finding &f, bool on, bool skipDiagonal = false) {
    if(!f.selectable()) return;
    for(auto i : f.currentPointIndices) {
      if(!on || !checked[i] || skipDiagonal) keepDiagonal[i] = on && skipDiagonal;
      checked[i] = on;
    }
    populate();
    plan();
  }

  void showGroups(bool focus) {
    findings->setVisible(!result.findings.empty());
    groups->setVisible(!result.findings.empty());
    const QSignalBlocker guard(findings);
    findings->setRowCount(0);
    int target = -1;
    const auto rank = [](const AutoMask::Finding &f) {
      if(f.scope == AutoMask::Scope::Component) return 0;
      if(f.action == AutoMask::Action::Priority || f.code == "TIPPER_PEAK") return 1;
      if(f.action == AutoMask::Action::LowPrecision) return 4;
      return f.scope == AutoMask::Scope::Band ? 2 : 3;
    };
    std::vector<unsigned> order(result.findings.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](unsigned i, unsigned j) {
      const auto &a = result.findings[i], &b = result.findings[j];
      return std::make_tuple(a.station, rank(a), a.component) < std::make_tuple(b.station, rank(b), b.component);
    });
    findings->setRowCount(int(order.size()));
    for(int row = 0; row < int(order.size()); ++row) {
      const auto &f = result.findings[order[row]];
      const auto station = QString::fromStdString(f.station);
      if(station == focusedStation && target < 0) target = row;
      const QStringList values{QString(), station, AutoMask::componentName(f.component),
        QString::fromStdString(f.title), AutoMaskDisplay::interval(f), QStringLiteral("—"), AutoMask::actionName(f.action)};
      for(int k = 0; k < values.size(); ++k) {
        auto *item = new QTableWidgetItem(values[k]);
        item->setFlags(Qt::ItemIsSelectable | Qt::ItemIsEnabled);
        if(k == 0) {
          item->setData(Qt::UserRole, order[row]);
          if(f.selectable()) item->setFlags(item->flags() | Qt::ItemIsUserCheckable);
        }
        item->setToolTip(QString("%1 · %2\n%3").arg(AutoMask::scopeName(f.scope), AutoMask::actionName(f.action),
          QString::fromStdString(f.detail)));
        if(k == 3 && (f.action == AutoMask::Action::Priority || f.action == AutoMask::Action::InspectPolarity)) {
          auto font = item->font(); font.setBold(true); item->setFont(font);
          item->setBackground(QColor("#fff0cc")); item->setForeground(QColor("#633900"));
        }
        findings->setItem(row, k, item);
      }
    }
    findings->setColumnHidden(1, !order.empty() && result.findings[order.front()].station == result.findings[order.back()].station);
    updateGroups();
    if(focus && target >= 0) {
      findings->setCurrentCell(target, 3);
      selectGroup(int(order[target]));
    } else {
      selectGroup(-1);
      StationSelection::focusRow(findings, focusedStation, 1);
      findings->clearSelection();
      findings->setCurrentCell(-1, -1);
    }
  }

  void setupGroups(QWidget *left, QVBoxLayout *layout) {
    // Let both tables share the height left after the evidence wraps.
    // Nesting the explanation in a stretchable table pane can squeeze
    // the measurements down to one row on a small display.
    findings = new QTableWidget(left);
    findings->setObjectName("autoMaskFindings");
    findings->setColumnCount(7);
    findings->setHorizontalHeaderLabels({tr("Use"), tr("Station"), tr("TF"), tr("Finding"), tr("Native range"), tr("Checked"), tr("Action")});
    findings->setSelectionBehavior(QAbstractItemView::SelectRows);
    findings->setSelectionMode(QAbstractItemView::SingleSelection);
    findings->setEditTriggers(QAbstractItemView::NoEditTriggers);
    findings->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    findings->verticalHeader()->hide();
    findings->verticalHeader()->setDefaultSectionSize(findings->fontMetrics().height() + 8);
    findings->setMinimumHeight(100);
    layout->addWidget(findings, 1);
    findings->hide();
    groups = new QWidget(left);
    auto *box = new QVBoxLayout(groups);
    box->setContentsMargins(0, 0, 0, 0);
    evidence = new QLabel(groups);
    evidence->setObjectName("autoMaskEvidence");
    evidence->setWordWrap(true);
    evidence->setTextFormat(Qt::PlainText);
    evidence->setTextInteractionFlags(Qt::TextSelectableByMouse);
    box->addWidget(evidence);
    auto *actions = new QHBoxLayout;
    box->addLayout(actions);
    const auto button = [&](const char *id, const QString &label) {
      auto *b = new QPushButton(label, groups);
      b->setObjectName(id);
      actions->addWidget(b);
      return b;
    };
    keepOther = button("autoMaskKeepDiagonal", tr("Mask XY, keep XX"));
    keepOther->setToolTip(tr("Stage this component without its diagonal. The global pairing preference stays unchanged. Link Z / PT still applies."));
    bands = button("autoMaskReviewBands", tr("Review bands"));
    keep = button("autoMaskKeep", tr("Keep"));
    keep->setToolTip(tr("Uncheck every current measurement in this finding, including any overlapping selections."));
    polarity = button("autoMaskInspectPolarity", tr("Inspect polarity"));
    dispersion = button("autoMaskInspectDispersion", tr("Inspect causality"));
    allPoints = button("autoMaskAllPoints", tr("All findings"));
    actions->addStretch();
    layout->addWidget(groups);
    groups->hide();
    QObject::connect(findings, &QTableWidget::currentCellChanged, owner, [this](int row, int, int, int) {
      if(row >= 0) selectGroup(findings->item(row, 0)->data(Qt::UserRole).toInt(), true);
    });
    QObject::connect(findings, &QTableWidget::itemChanged, owner, [this](QTableWidgetItem *item) {
      if(item->column() == 0) stage(result.findings.at(item->data(Qt::UserRole).toUInt()), item->checkState() == Qt::Checked);
    });
    QObject::connect(allPoints, &QPushButton::clicked, owner, [this] { selectGroup(-1); });
    QObject::connect(keepOther, &QPushButton::clicked, owner, [this] {
      if(active >= 0) stage(result.findings.at(active), true, true);
    });
    QObject::connect(keep, &QPushButton::clicked, owner, [this] {
      if(active >= 0) stage(result.findings.at(active), false);
    });
    QObject::connect(bands, &QPushButton::clicked, owner, [this] {
      if(active < 0) return;
      const auto &group = result.findings.at(active);
      for(int row = 0; row < findings->rowCount(); ++row) {
        const auto &f = result.findings.at(findings->item(row, 0)->data(Qt::UserRole).toUInt());
        if(f.station == group.station && f.component == group.component && f.scope == AutoMask::Scope::Band) {
          findings->setCurrentCell(row, 3);
          break;
        }
      }
    });
    QObject::connect(polarity, &QPushButton::clicked, owner, [this] {
      if(active >= 0 && current()) emit owner->inspectPolarity(focusedStation, evidence->text());
    });
    QObject::connect(dispersion, &QPushButton::clicked, owner, [this] {
      if(active < 0 || !current()) return;
      const auto &f = result.findings.at(active);
      emit owner->inspectDispersion(QString::fromStdString(f.station), int(f.component),
                                    f.code == "DISPERSION_PHASE", f.peakHz);
    });
  }
  bool followCurrent = false;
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
  scope->addItems({QObject::tr("Selected sites (%1)").arg(selected.size()), QObject::tr("All enabled sites"), tr("Current station")});
  scope->setCurrentIndex(selected.empty() ? 1 : 0);

  analyse = new QPushButton(QObject::tr("Analyze"), left); analyse->setObjectName("autoMaskAnalyze");
  flaggedOnly = new QCheckBox(QObject::tr("Flagged only"), left); flaggedOnly->setObjectName("autoMaskFlaggedOnly"); flaggedOnly->setChecked(true);
  exportAudit = new QPushButton(QObject::tr("CSV…"), left); exportAudit->setObjectName("autoMaskExport"); exportAudit->setEnabled(false);
  setupGroups(left, layout);
  table = new QTableWidget(left); table->setObjectName("autoMaskCandidates"); table->setColumnCount(6 + AutoMask::criterionCount);
  table->verticalHeader()->setDefaultSectionSize(table->fontMetrics().height() + 8);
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
  source = new QPushButton(tr("Open source…"), owner);
  source->setObjectName("autoMaskOpenSource");
  source->setToolTip(tr("Open the stored source as a separate survey. Later grid-only changes remain in the current window."));
  owner->addToolGroup(tr("Mask review"), tr("Resampling"), {source});
  owner->setToolVisible(source, history && survey->resampling_source());
  QObject::connect(source, &QPushButton::clicked, owner, [this] {
    if(survey->resampling_source()) emit owner->openSource(std::make_shared<MTSurveyData>(*survey->resampling_source()));
  });
  settings = new AutoMaskSettings(initial, *owner);
  if(selected.size() == 1 && survey->is_station_present(*selected.begin())) {
    focusedStation = QString::fromStdString(*selected.begin());
    settings->setTipperFloor(survey->get_station_data(*selected.begin()).error_floor_fraction());
  }
  plan = [this] {
    edits = snapshot ? AutoMask::maskPlan(*snapshot, result.points, checked, paired->isChecked(), linked->isChecked(), keepDiagonal) : AutoMask::Edits{};
    updateGroups();
    const auto chosen = std::count(checked.begin(), checked.end(), true);
    unsigned total = 0; for(const auto &entry : edits) total += entry.second.size();
    unsigned high = 0, suspicious = 0, geological = 0, lowPrecision = 0;
    for(const auto &point : result.points) {
      high += point.candidate;
      suspicious += point.confidence == AutoMask::Confidence::Suspicious;
      geological += point.confidence == AutoMask::Confidence::LikelyGeological;
      lowPrecision += point.confidence == AutoMask::Confidence::LowPrecision;
    }
    plots->setEdits(edits, false); apply->setEnabled(total > 0);
    summary->setText(QObject::tr("%1 checked / %2 assessed · %3 mask changes\n%4 high confidence · %5 suspicious · %6 likely geological")
      .arg(chosen).arg(result.points.size()).arg(total).arg(high).arg(suspicious).arg(geological));
    if(lowPrecision) summary->setText(summary->text() + tr(" · %1 low precision").arg(lowPrecision));
    summary->setText(summary->text() + "\n" + AutoMaskDisplay::planText(edits));
    if(!result.dispersion.empty()) summary->setText(summary->text() + "\n" + AutoMaskDisplay::dispersionText(result));
    if(used.references && used.references->edi && !result.coverage.empty()) {
      unsigned matched = 0, measured = 0;
      for(const auto &c : result.coverage) { matched += c.matched; measured += c.measured; }
      summary->setText(summary->text() + tr("\nMain EDI · %1/%2 native values matched").arg(matched).arg(measured));
    }
    if(result.disabled) summary->setText(summary->text() + QObject::tr(" · %1 disabled sites skipped").arg(result.disabled));
    const auto voters = unsigned(std::count(used.criteria.begin(), used.criteria.end(), true));
    if(!voters && !result.dispersion.empty())
      summary->setText(summary->text() + tr("\nCausality checks are for review only. They never select masks."));
    else if(voters < used.minimumFlags)
      summary->setText(summary->text() + QObject::tr("\nFewer checks are enabled than required by Min flags. Only manual selections can be applied."));
  };
  populate = [this] {
    const QSignalBlocker block(table); table->setRowCount(0);
    table->setColumnHidden(1, active >= 0 || (!result.points.empty() &&
      result.points.front().station == result.points.back().station));
    table->setColumnHidden(2, active >= 0);
    for(unsigned k = 0; k < AutoMask::criterionCount; ++k)
      table->setColumnHidden(5+k, !used.criteria[k]);
    for(unsigned i = 0; i < result.points.size(); ++i) {
      const auto &point = result.points[i];
      if(active >= 0) {
        const auto &f = result.findings.at(active);
        if(f.action == AutoMask::Action::InspectPolarity) {
          if(point.component != f.component || point.station != f.station) continue;
        } else if(!std::binary_search(f.currentPointIndices.begin(), f.currentPointIndices.end(), i)) continue;
      } else if(flaggedOnly->isChecked() && !checked[i] && !point.dispersionReview &&
                point.confidence == AutoMask::Confidence::None) continue;
      const int row = table->rowCount(); table->insertRow(row);
      auto *use = new QTableWidgetItem; use->setFlags(Qt::ItemIsEnabled | Qt::ItemIsSelectable | Qt::ItemIsUserCheckable);
      use->setCheckState(checked[i] ? Qt::Checked : Qt::Unchecked); use->setData(Qt::UserRole, i); table->setItem(row, 0, use);
      if(!point.targetVerified) use->setFlags(Qt::NoItemFlags);
      if(keepDiagonal[i]) use->setToolTip(tr("Paired diagonal excluded for this selection."));
      table->setItem(row, 1, new QTableWidgetItem(QString::fromStdString(point.station)));
      table->setItem(row, 2, new QTableWidgetItem(AutoMask::componentName(point.component)));
      table->setItem(row, 3, new QTableWidgetItem(QString::number(1./point.frequency, 'g', 8)));
      const auto label = (active >= 0 || point.dispersionReview) && point.confidence == AutoMask::Confidence::None ?
        tr("Review") : QString::fromUtf8(AutoMask::confidenceName(point.confidence));
      auto *confidence = new QTableWidgetItem(QObject::tr("%1 · %2").arg(label).arg(point.evidence));
      auto hint = QString::fromStdString(point.reason) + "\n" + AutoMaskDisplay::sourceText(point);
      if(point.dispersionReview) hint += tr("\nDispersion mismatch on a contributing measurement. Review nearby periods. No vote.");
      confidence->setToolTip(hint.trimmed());
      table->item(row, 3)->setToolTip(tr("%1 s · %2 Hz\n%3").arg(1./point.frequency, 0, 'g', 17)
                                      .arg(point.frequency, 0, 'g', 17).arg(hint.trimmed()));
      if(point.confidence != AutoMask::Confidence::None || point.dispersionReview) {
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
          const bool counted = point.flagged[k] && !(k == 0 && point.rhoReviewOnly()) && !(k == 3 && point.uncertaintyReviewOnly);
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
    result = {}; checked.clear(); keepDiagonal.clear(); edits.clear(); table->setRowCount(0);
    const QSignalBlocker guard(findings);
    active = -1;
    findings->setRowCount(0);
    findings->hide();
    groups->hide();
    plots->hide(); apply->setEnabled(false); exportAudit->setEnabled(false);
    enableSettings();
    summary->setText(QObject::tr("Settings changed. Analyze to refresh candidates."));
  };
  enableSettings = [this] {
    const auto o = settings->options();
    analyse->setEnabled(std::any_of(o.criteria.begin(), o.criteria.end(), [](bool v) { return v; }) ||
      (o.policy == AutoMask::Policy::Native && (o.sourceErrors || o.shapes || o.polarity ||
        o.realImaginary || (o.amplitudePhase && (o.components[0] || o.components[1])))));
  };
  QObject::connect(settings, &AutoMaskSettings::changed, owner, invalidate);
  enableSettings();
  QObject::connect(scope, QOverload<int>::of(&QComboBox::currentIndexChanged), owner, [this] { followCurrent = false; invalidate(); });
  for(auto *box : {paired, linked}) QObject::connect(box, &QCheckBox::toggled, owner, plan);
  QObject::connect(flaggedOnly, &QCheckBox::toggled, owner, populate);
  QObject::connect(table, &QTableWidget::itemChanged, owner, [this](QTableWidgetItem *item) {
    if(item->column() == 0) {
      const auto i = item->data(Qt::UserRole).toUInt();
      checked.at(i) = result.points.at(i).targetVerified && item->checkState() == Qt::Checked;
      plan();
    }
  });
  QObject::connect(analyse, &QPushButton::clicked, owner, [this] {
    invalidate();
    std::set<std::string> targets = selected;
    if(scope->currentIndex() == 1) { targets.clear(); for(const auto &name : survey->get_stations_names()) if(survey->is_active(name)) targets.insert(name); }
    followCurrent = scope->currentIndex() == 2;
    if(followCurrent) {
      targets.clear();
      if(survey->is_station_present(focusedStation.toStdString())) targets.insert(focusedStation.toStdString());
    }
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
      checked = AutoMask::defaultSelection(result);
      keepDiagonal.assign(checked.size(), false);
      auto *replacement = new GroupMaskPlots(nullptr, *snapshot, targets);
      splitter->replaceWidget(1, replacement);
      delete plots;
      plots = replacement;
      plots->show();
      showGroups(followCurrent); plan();
      exportAudit->setEnabled(!result.points.empty() || !result.findings.empty() || !result.dispersion.empty());
    }, progress);
  });
  QObject::connect(exportAudit, &QPushButton::clicked, owner, [this] {
    const auto path = QFileDialog::getSaveFileName(owner, QObject::tr("Export auto-mask audit"), "auto-mask.csv", QObject::tr("CSV (*.csv)")); if(path.isEmpty()) return;
    QSaveFile file(path); if(!file.open(QIODevice::WriteOnly)) { QMessageBox::warning(owner, QObject::tr("Export"), file.errorString()); return; }
    QTextStream out(&file); out.setEncoding(QStringConverter::Utf8); out.setRealNumberPrecision(17);
    if(!current()) { invalidate(); summary->setText(QObject::tr("Survey changed. Analyze again before exporting.")); return; }
    AutoMaskDisplay::writeAudit(out, result, used, checked, keepDiagonal, paired->isChecked(), linked->isChecked(), edits);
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
  const bool changed = impl->focusedStation != name;
  impl->focusedStation = name;
  if(impl->survey && impl->survey->is_station_present(name.toStdString()))
    impl->settings->setTipperFloor(impl->survey->get_station_data(name.toStdString()).error_floor_fraction());
  if(changed && impl->followCurrent) { analyzeCurrent(); return; }
  if(changed && impl->active >= 0) impl->selectGroup(-1);
  if(changed && StationSelection::focusRow(impl->findings, name, 1) && impl->findings->currentRow() >= 0)
    impl->selectGroup(impl->findings->item(impl->findings->currentRow(), 0)->data(Qt::UserRole).toInt());
  StationSelection::focusRow(impl->table, name, 1);
}
void AutoMaskReview::analyzeCurrent() {
  impl->scope->setCurrentIndex(2);
  impl->invalidate();
  impl->analyse->click();
}
void AutoMaskReview::setData(std::shared_ptr<MTSurveyData> survey) {
  impl->survey = std::move(survey);
  setToolVisible(impl->source, impl->history && impl->survey && impl->survey->resampling_source());
  impl->invalidate();
}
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
