#include "ui/analysis/CausalityWindow.h"
#include "core/AutoMaskSource.h"
#include "ui/analysis/CausalityPlot.h"
#include "ui/analysis/ComponentChecks.h"
#include "ui/analysis/DispersionCsv.h"
#include "ui/workspace/StationSelection.h"
#include "ui/ToolTips.h"
#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QDoubleValidator>
#include <QFileDialog>
#include <QFutureWatcher>
#include <QHeaderView>
#include <QLineEdit>
#include <QMessageBox>
#include <QPromise>
#include <QPushButton>
#include <QSaveFile>
#include <QSplitter>
#include <QTableView>
#include <QTextStream>
#include <QThreadPool>
#include <QVBoxLayout>
#include <algorithm>

namespace {
using namespace Dispersion;
QString number(double v) {
  return std::isfinite(v) ? QString::number(v, 'g', 6) : QStringLiteral("—");
}

using Series = CausalityPlot::Series;
using Curves = std::vector<Series>;
using Visible = CausalityPlot::Visible;
QString label(RealDataType component) {
  return component == RealZyx ? QStringLiteral("−YX") : QString::fromLatin1(AutoMask::componentName(component));
}
bool offDiagonal(RealDataType component) { return component == RealZxy || component == RealZyx; }

struct Selection {
  RealDataType component = InvalidType;
  double frequency = NAN;
};

class Values final : public QAbstractTableModel {
public:
  using QAbstractTableModel::QAbstractTableModel;
  struct Row {
    RealDataType component;
    const Sample *sample;
  };
  Visible visible;
  std::vector<Row> rows;
  QStringList titles;
  void show(Visible curves, bool phase) {
    beginResetModel();
    rows.clear();
    visible = std::move(curves);
    // Each scan retains all original periods, even if a component is
    // missing or masked. Interleave rows to compare like periods.
    if(!visible.empty()) {
      const auto count = visible.front()->result.samples.size();
      rows.reserve(count*visible.size());
      for(std::size_t i = 0; i < count; ++i)
        for(const auto &curve : visible)
          rows.push_back({curve->component, &curve->result.samples.at(i)});
    }
    titles = {tr("Comp."), tr("Period (s)"), tr("Status"), phase ? tr("ρₐ (Ω m)") : tr("Real"),
              tr("Observed"), tr("Predicted"), tr("Δ"), tr("σ Δ"), tr("Allowance"), tr("Coverage"), tr("Excess σ")};
    endResetModel();
  }
  int rowCount(const QModelIndex &parent = {}) const override { return parent.isValid() ? 0 : int(rows.size()); }
  int columnCount(const QModelIndex &parent = {}) const override { return parent.isValid() ? 0 : int(titles.size()); }
  QVariant headerData(int section, Qt::Orientation orientation, int role) const override {
    if(orientation != Qt::Horizontal || section < 0 || section >= titles.size()) return {};
    if(role == Qt::DisplayRole) return titles[section];
    if(role == Qt::ToolTipRole) {
      switch(section) {
        case 0: return tr("Component. YX is sign-reversed. Tippers are dimensionless.");
        case 2: return tr("Edge estimates use incomplete support. Review flags never select masks.");
        case 5: return tr("Prediction with flat tails. Hover over a row to compare continued end slopes.");
        case 6: return tr("Observed minus predicted. Phase differences wrap at ±180°.");
        case 7: return tr("Propagated standard error of the difference, including uncertainty in the prediction.");
        case 8: return tr("Estimated effect of the unmeasured tails plus sensitivity to interpolation.");
        case 9: return tr("Fraction of the dispersion kernel inside this continuous band.");
        case 10: return tr("Absolute difference remaining after allowances, divided by σ Δ.");
      }
    }
    return {};
  }
  QVariant data(const QModelIndex &cell, int role) const override {
    if(!cell.isValid()) return {};
    const auto &row = rows[cell.row()];
    const auto &s = *row.sample;
    const bool edge = s.status == Status::EdgeEstimate;
    if(role == Qt::BackgroundRole && s.review) return QColor("#ffede4");
    if(role == Qt::ForegroundRole) {
      if(cell.column() == 0) return ComponentChecks::styleFor(row.component).color;
      if(s.review) return QColor("#902030");
      if(edge && cell.column() == 2) return QColor("#965700");
    }
    if(role == Qt::TextAlignmentRole && cell.column() != 0 && cell.column() != 2)
      return int(Qt::AlignRight | Qt::AlignVCenter);
    if(role == Qt::ToolTipRole) {
      const auto hz = tr("%1 · %2 Hz").arg(label(row.component), number(s.frequency));
      if(!s.compared()) return hz + " · " + QString::fromLatin1(name(s.status));
      auto tip = tr("%1 · band %2 · %3% kernel coverage\nFlat tails %4 · continued end slopes %5\n"
                    "Observed error %6 · tail allowance %7 · interpolation allowance %8")
          .arg(hz).arg(s.band).arg(100.*s.coverage, 0, 'f', 1).arg(number(s.predicted), number(s.trendPrediction),
              number(s.observedError), number(s.tail), number(s.interpolation));
      if(edge) tip += tr("\nProvisional estimate. The response outside this band is unknown.");
      return tip;
    }
    if(role != Qt::DisplayRole && role != Qt::UserRole) return {};
    if(cell.column() == 0) return role == Qt::UserRole ? QVariant(int(row.component)) : QVariant(label(row.component));
    if(cell.column() == 2) {
      if(s.review) return edge ? tr("Edge review") : tr("Review");
      return QString::fromLatin1(name(s.status));
    }
    const double values[] = {s.input, s.observed, s.predicted, s.residual, s.residualError,
                             s.tail+s.interpolation, s.coverage, s.score()};
    const double value = cell.column() == 1 ? s.period : values[cell.column()-3];
    if(role == Qt::UserRole) return value;
    if(cell.column() == 9 && std::isfinite(value)) return QString::number(100.*value, 'f', 1) + "%";
    return number(value);
  }
};

Curves calculate(const MTStationData &site, const std::vector<RealDataType> &components, Relation relation,
                 const Options &options, const std::function<bool()> &cancelled = {}) {
  Curves data;
  for(auto component : components) {
    auto result = Dispersion::analyse(site, component, relation, options, cancelled);
    if(result.cancelled) return {};
    data.push_back({component, std::move(result)});
  }
  return data;
}
}

struct CausalityWindow::Impl {
  enum class Change { Data, Visibility, Edges };
  CausalityWindow *owner;
  std::shared_ptr<MTSurveyData> survey;
  StationSelection::Label *station;
  ComponentChecks *components;
  QComboBox *relation;
  QDoubleSpinBox *sigma, *edge, *gap;
  QLineEdit *extreme;
  QCheckBox *residuals, *checkEdges;
  QPushButton *csv, *next;
  QLabel *status, *legend, *hint;
  CausalityPlot *plot;
  QTableView *table;
  Values *values;
  QFutureWatcher<Curves> *watcher = nullptr;
  std::map<RealDataType, std::shared_ptr<const Series>> cached;
  Options used;
  bool source = false;
  QString context;
  bool hasEdges = false;
  bool phase() const { return relation->currentIndex() == 1; }
  Relation check() const { return phase() ? Relation::AmplitudePhase : Relation::RealImaginary; }
  void setOptions(const Options &options) {
    sigma->setValue(options.sigma);
    edge->setValue(options.edgeDecades);
    gap->setValue(options.maximumGapRatio);
    checkEdges->setChecked(options.includeEdges);
    const auto compact = QString::number(options.extremeImpedanceError, 'g', 6);
    extreme->setText(compact.toDouble() == options.extremeImpedanceError ?
                     compact : QString::number(options.extremeImpedanceError, 'g', 15));
  }
  void draw(bool keepRange = false) {
    const auto residual = residuals->isChecked();
    const auto edges = checkEdges->isChecked() ? tr(" &nbsp; ○&nbsp;Edge") : QString();
    legend->setText(tr("<b>●&nbsp;%1</b> &nbsp; %2%3 &nbsp; <span style='color:#586577'>○&nbsp;Skipped</span>"
                       " &nbsp; <b style='color:#b42338'>◯&nbsp;Review</b>")
                    .arg(residual ? tr("Residual") : tr("Observed ± σ"),
                         residual ? tr("╌ Review limits") : tr("━ Predicted"), edges));
    plot->showSeries(values->visible, phase(), residual, used.sigma, keepRange);
  }
  Selection selection() const {
    const int row = table->currentIndex().row();
    if(row < 0 || row >= values->rowCount()) return {};
    const auto &item = values->rows[row];
    return {item.component, item.sample->frequency};
  }
  void updateHint(const Values::Row *row = nullptr) {
    auto text = context;
    if(row && row->sample->status == Status::EdgeEstimate) {
      const auto &s = *row->sample;
      const auto unit = phase() ? QStringLiteral("°") : QString();
      text += tr(" Provisional %1 · %2% kernel coverage · flat tails %3 · continued slopes %4.")
        .arg(label(row->component)).arg(100.*s.coverage, 0, 'f', 1)
        .arg(number(s.predicted) + unit, number(s.trendPrediction) + unit);
    } else if(hasEdges) {
      text += tr(" Edge estimates assume flat tails. At either endpoint at least half the kernel is unmeasured.");
    } else if(row && row->sample->status == Status::Edge) {
      text += tr(" Enable Check edges for a provisional estimate at this period.");
    }
    hint->setText(text);
  }
  void select(int row) {
    if(row < 0 || row >= values->rowCount()) return;
    const auto index = values->index(row, 0);
    table->setCurrentIndex(index);
    table->scrollTo(index, QAbstractItemView::PositionAtCenter);
  }
  void locate(Selection target) {
    int peak = -1, samePeriod = -1;
    for(int i = 0; i < values->rowCount(); ++i) {
      const auto &row = values->rows[i];
      const auto &s = *row.sample;
      if(s.frequency == target.frequency) {
        if(row.component == target.component) return select(i);
        if(samePeriod < 0) samePeriod = i;
      }
      if(!s.review) continue;
      if(peak < 0) { peak = i; continue; }
      const auto &best = *values->rows[peak].sample;
      if(s.status == best.status ? s.score() > best.score() : s.status == Status::Tested) peak = i;
    }
    select(samePeriod >= 0 ? samePeriod : peak);
  }
  void present(Selection target, QString message = {}, bool keepRange = false) {
    Visible visible;
    unsigned tested = 0, flagged = 0, edges = 0, edgeFlags = 0;
    bool z = false, tip = false;
    if(message.isEmpty()) {
      for(const auto &item : components->choices()) if(item.selected()) {
        const auto &curve = cached.at(item.type);
        visible.push_back(curve);
        tested += curve->result.tested;
        flagged += curve->result.flagged;
        edges += curve->result.edgeEstimates;
        edgeFlags += curve->result.edgeFlagged;
        z |= !curve->tipper();
        tip |= curve->tipper();
      }
    }
    values->show(std::move(visible), phase());
    csv->setEnabled(values->rowCount() > 0);
    next->setEnabled(flagged || edgeFlags);
    if(message.isEmpty()) {
      const auto grid = source ? tr("Before resampling") : tr("Native");
      message = tr("%1 · %2/%3 interior · %4 flagged").arg(grid).arg(tested).arg(values->rowCount()).arg(flagged);
      if(edges) message += tr(" · %1 edge estimates · %2 flagged").arg(edges).arg(edgeFlags);
      if(!tested && !edges) message += tr(" · Insufficient continuous coverage");
    }
    status->setText(message);
    context.clear();
    hasEdges = edges > 0;
    if(!values->visible.empty()) {
      const double floor = values->visible.front()->result.errorFloor;
      if(std::isfinite(floor)) context = tr("Error floor %1%. ").arg(number(100.*floor));
      if(source) context += tr("Later grid edits are excluded. ");
      if(phase()) context += tr("Minimum phase is an extra assumption. Valid multidimensional responses can disagree.");
      else if(z && tip) context += tr("Left axis shows F = Z / √(iωμ₀). Right axis shows dimensionless tippers.");
      else if(z) context += tr("F = Z / √(iωμ₀). Inspect both parts and nearby periods.");
      else context += tr("Raw tipper. Inspect both parts and nearby periods.");
    }
    updateHint();
    const auto range = plot->xAxis->range();
    draw(keepRange);
    plot->markPeriod(NAN);
    locate(target);
    if(keepRange) plot->xAxis->setRange(range);
  }
  void cancel() {
    if(!watcher) return;
    watcher->cancel();
    watcher->disconnect();
    watcher->deleteLater();
    watcher = nullptr;
  }
  void add(Curves data) {
    for(auto &curve : data) cached[curve.component] = std::make_shared<Series>(std::move(curve));
  }
  void analyse(Selection target = {}, Change change = Change::Data) {
    cancel();
    if(change != Change::Visibility) cached.clear();
    const bool keepRange = change != Change::Data && values->rowCount();
    source = false;
    bool z = false, any = false;
    std::vector<RealDataType> pending;
    for(const auto &item : components->choices()) {
      item.box->setVisible(!phase() || offDiagonal(item.type));
      if(!item.selected()) continue;
      any = true;
      z |= item.type != RealTzx && item.type != RealTzy;
      if(!cached.count(item.type)) pending.push_back(item.type);
    }
    owner->setToolVisible(extreme, z);
    if(!any) return present({}, tr("Select a component above the plots."));
    const auto id = station->name().toStdString();
    if(!survey || !survey->is_station_present(id)) return present({}, tr("Choose a station in the station table."));
    if(!survey->is_active(id)) return present({}, tr("Station disabled"));
    const auto *site = AutoMask::SourceIndex(*survey).original(id);
    if(!site) return present({}, tr("Original measurements unavailable. Check the resampling history."));
    source = site != &survey->get_station_data(id);
    if(!site->active()) return present({}, tr("Source station disabled"));
    const double cutoff = extreme->hasAcceptableInput() ? QLocale::c().toDouble(extreme->text()) : 0.;
    if(z && !(cutoff > 0.)) return present({}, tr("Enter a positive original error limit in ohms."));
    used = {sigma->value(), edge->value(), gap->value(), cutoff > 0. ? cutoff : Options{}.extremeImpedanceError,
            checkEdges->isChecked()};
    if(pending.empty() || site->frequencies().size() <= 256) {
      add(calculate(*site, pending, check(), used));
      return present(target, {}, keepRange);
    }

    // Only calculate newly checked components. Snapshot one station for
    // a long scan and cancel on navigation, edits or a changed selection.
    present({}, tr("Calculating dispersion…"), keepRange);
    watcher = new QFutureWatcher<Curves>(owner);
    QObject::connect(watcher, &QFutureWatcherBase::finished, owner, [this, target, keepRange, job = watcher] {
      if(watcher != job) return;
      watcher = nullptr;
      job->deleteLater();
      add(job->future().takeResult());
      present(target, {}, keepRange);
      owner->restorePendingPlotRanges();
    });
    QPromise<Curves> promise;
    promise.start();
    watcher->setFuture(promise.future());
    QThreadPool::globalInstance()->start([data = *site, pending, rel = check(), options = used, task = std::move(promise)]() mutable {
      task.addResult(calculate(data, pending, rel, options, [&task] { return task.isCanceled(); }));
      task.finish();
    });
  }
  void save() const {
    const auto path = QFileDialog::getSaveFileName(owner, tr("Export causality check"), owner->exportName("csv"), tr("CSV (*.csv)"));
    if(path.isEmpty()) return;
    QSaveFile file(path);
    if(file.open(QIODevice::WriteOnly | QIODevice::Text)) {
      QTextStream out(&file);
      out.setEncoding(QStringConverter::Utf8);
      out.setLocale(QLocale::c());
      DispersionCsv::header(out);
      for(const auto &curve : values->visible)
        DispersionCsv::rows(out, station->name(), curve->component, check(), used, curve->result, source);
      out.flush();
      if(out.status() == QTextStream::Ok && file.commit()) return;
    }
    QMessageBox::warning(owner, tr("Export causality check"), file.errorString());
  }
};

CausalityWindow::CausalityWindow(QWidget *parent, const Options &options)
    : WorkspaceView(parent), impl(std::make_unique<Impl>()) {
  setWindowTitle(tr("Causality"));
  setObjectName("causalityWindow");
  auto &d = *impl;
  d.owner = this;
  d.station = new StationSelection::Label(this, "causalityStation");
  d.components = new ComponentChecks(this, "causality");
  for(auto c : {RealZxy, RealZyx, RealZxx, RealZyy, RealTzx, RealTzy}) {
    auto *box = d.components->add(c, QString::fromLatin1(AutoMask::componentName(c)), label(c), offDiagonal(c));
    ToolTips::set(box, c == RealZyx ? tr("Compare −YX with XY by reversing both parts of YX.")
        : tr("Show %1 in the plots, table and CSV.").arg(label(c)));
    registerEditor(box);
  }
  d.relation = new QComboBox(this);
  d.relation->setObjectName("causalityRelation");
  d.relation->addItems({tr("Real → imaginary"), tr("ρ → phase")});
  const auto decimal = [this](const char *id, double lo, double hi, double step) {
    auto *spin = new QDoubleSpinBox(this);
    spin->setObjectName(id);
    spin->setRange(lo, hi);
    spin->setSingleStep(step);
    spin->setKeyboardTracking(false);
    return spin;
  };
  d.sigma = decimal("causalitySigma", .1, 100., .5);
  d.edge = decimal("causalityEdge", .5, 3., .1);
  d.gap = decimal("causalityGap", 1.01, 100., .1);
  d.extreme = new QLineEdit(this);
  d.extreme->setObjectName("causalityExtremeError");
  d.extreme->setMaximumWidth(95);
  auto *positive = new QDoubleValidator(1.e-30, 1.e150, 15, d.extreme);
  positive->setLocale(QLocale::c());
  d.extreme->setValidator(positive);
  d.checkEdges = new QCheckBox(tr("Check edges"), this);
  d.checkEdges->setObjectName("causalityCheckEdges");
  ToolTips::set(d.checkEdges, tr("Include provisional comparisons up to the first and last periods of each continuous band. "
      "At least five pairs spanning one decade are needed. Hover over a row to compare flat tails and continued end slopes."));
  d.setOptions(options);
  d.residuals = new QCheckBox(tr("Residuals"), this);
  d.residuals->setObjectName("causalityResiduals");
  ToolTips::set(d.residuals, tr("Show the signed difference with both review limits in the lower plot."));
  d.next = new QPushButton(tr("Next flag"), this);
  d.next->setObjectName("causalityNext");
  auto *fit = new QPushButton(tr("Fit axes"), this);
  fit->setObjectName("causalityFit");
  d.csv = new QPushButton(tr("Export CSV…"), this);
  d.csv->setObjectName("causalityCsv");
  setExportButton("csv", d.csv);
  const auto page = tr("Causality");
  addToolGroup(page, tr("Station"), {d.station});
  addToolGroup(page, tr("Dispersion"), {
    {tr("Relation"), d.relation, tr("Real → imaginary uses normalized impedance or raw tipper. The apparent resistivity to phase check assumes minimum phase and is available for XY and −YX.")},
    d.checkEdges});
  d.relation->setMinimumContentsLength(16);
  addToolGroup(page, tr("Review limits"), {
    {tr("Review σ"), d.sigma, tr("Flag discrepancies exceeding this many propagated standard errors plus the estimated tail and interpolation allowances. No masks are changed.")},
    {tr("Edge (decades)"), d.edge, tr("An interior test needs this much continuous bandwidth and at least two measurements on each side. Check edges adds provisional estimates within these margins.")},
    {tr("Max ratio"), d.gap, tr("Break a band where the ratio between successive periods exceeds this value.")},
    {tr("Max error (Ω)"), d.extreme, tr("Exclude original impedance standard errors above this value, even after error floors have been applied.")}});
  addToolGroup(page, tr("Inspect"), {d.residuals, d.next, fit, d.csv});

  auto *layout = new QVBoxLayout(this);
  layout->setContentsMargins(6, 4, 6, 4);
  layout->setSpacing(3);
  layout->addWidget(d.components);
  auto *row = new QHBoxLayout;
  d.status = new QLabel(this);
  d.status->setObjectName("causalityStatus");
  d.status->setWordWrap(true);
  d.legend = new QLabel(this);
  d.legend->setObjectName("causalityLegend");
  d.legend->setWordWrap(true);
  d.legend->setAlignment(Qt::AlignRight | Qt::AlignVCenter);
  row->addWidget(d.status, 1);
  row->addWidget(d.legend, 1);
  layout->addLayout(row);
  auto *split = new QSplitter(Qt::Vertical, this);
  split->setObjectName("causalitySplit");
  d.plot = new CausalityPlot(split);
  d.table = new QTableView(split);
  d.table->setObjectName("causalityValues");
  d.table->setSelectionBehavior(QAbstractItemView::SelectRows);
  d.table->setSelectionMode(QAbstractItemView::SingleSelection);
  d.table->setEditTriggers(QAbstractItemView::NoEditTriggers);
  d.table->verticalHeader()->hide();
  d.table->setAlternatingRowColors(true);
  d.table->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
  d.table->horizontalHeader()->setMinimumSectionSize(d.table->fontMetrics().horizontalAdvance("Comp.") + 10);
  d.table->horizontalHeader()->setResizeContentsPrecision(128);
  d.table->horizontalHeader()->setStretchLastSection(true);
  d.values = new Values(d.table);
  d.table->setModel(d.values);
  split->setSizes({440, 165});
  layout->addWidget(split, 1);
  d.hint = new QLabel(this);
  d.hint->setObjectName("causalityHint");
  d.hint->setWordWrap(true);
  layout->addWidget(d.hint);
  connect(d.table->selectionModel(), &QItemSelectionModel::currentRowChanged, this, [&d](const QModelIndex &index) {
    if(!index.isValid()) {
      d.updateHint();
      return d.plot->markPeriod(NAN);
    }
    const auto &row = d.values->rows[index.row()];
    d.updateHint(&row);
    d.plot->markPeriod(row.sample->period, row.component);
  });
  d.plot->periodClicked = [&d](double period, RealDataType component) {
    const auto &data = d.values->rows;
    if(data.empty() || !(period > 0.)) return;
    if(component == InvalidType) component = d.selection().component;
    const auto closest = std::min_element(data.begin(), data.end(), [period,component](const auto &a, const auto &b) {
      if(a.sample->period == b.sample->period) return a.component == component && b.component != component;
      return std::abs(std::log(a.sample->period/period)) < std::abs(std::log(b.sample->period/period));
    });
    d.select(int(closest-data.begin()));
  };
  connect(d.next, &QPushButton::clicked, this, [&d] {
    const int count = d.values->rowCount(), current = d.table->currentIndex().row();
    for(int i = 1; i <= count; ++i) {
      const int row = (current+i)%count;
      if(d.values->rows[row].sample->review) return d.select(row);
    }
  });
  connect(fit, &QPushButton::clicked, this, [&d] { d.draw(); });
  connect(d.residuals, &QCheckBox::toggled, this, [&d] { d.draw(true); });
  connect(d.csv, &QPushButton::clicked, this, [&d] { d.save(); });
  const auto refresh = [&d] { d.analyse(); };
  connect(d.components, &ComponentChecks::changed, this, [&d] { d.analyse(d.selection(), Impl::Change::Visibility); });
  connect(d.relation, &QComboBox::currentIndexChanged, this, refresh);
  connect(d.checkEdges, &QCheckBox::toggled, this, [&d] { d.analyse(d.selection(), Impl::Change::Edges); });
  for(auto *spin : {d.sigma, d.edge, d.gap}) connect(spin, &QDoubleSpinBox::valueChanged, this, refresh);
  connect(d.extreme, &QLineEdit::textEdited, this, [&d] {
    // A validator suppresses editingFinished on incomplete input. Never
    // leave the previous result exportable under the newly typed limit.
    d.cancel();
    d.cached.clear();
    d.present({}, tr("Enter a positive original error limit in ohms and press Enter."));
  });
  connect(d.extreme, &QLineEdit::editingFinished, this, refresh);
  setStateRefresh(refresh);
  refresh();
}

CausalityWindow::~CausalityWindow() { impl->cancel(); }
bool CausalityWindow::hasDeferredPlots() const { return impl->watcher; }

void CausalityWindow::refreshData(const std::shared_ptr<MTSurveyData> &survey, const Responses &) {
  impl->survey = survey;
  impl->station->setSurvey(survey.get());
  impl->analyse();
}

void CausalityWindow::selectStation(const QString &name) {
  if(impl->station->setStation(name)) impl->analyse();
}

void CausalityWindow::restoreViewState(const QJsonObject &state) {
  // Projects created with the former single-component selector.
  const auto saved = state["controls"].toObject()["causalityComponent"].toObject();
  for(const auto &item : impl->components->choices())
    if(saved["data"].toInt(-1) == int(item.type)) impl->components->selectOnly(item.type);
  WorkspaceView::restoreViewState(state);
}

void CausalityWindow::inspect(const QString &name, RealDataType component, bool phase, double frequency,
                              const Options &options) {
  auto &d = *impl;
  const QSignalBlocker a(d.checkEdges), b(d.relation), c(d.sigma), e(d.edge), f(d.gap);
  d.station->setStation(name);
  d.setOptions(options);
  d.components->selectOnly(component);
  d.relation->setCurrentIndex(phase ? 1 : 0);
  d.analyse({component, frequency});
}
