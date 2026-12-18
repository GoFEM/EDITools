#include "ui/dialogs/ErrorFloorDialog.h"
#include "core/MTSurveyData.h"
#include "ui/ToolTips.h"
#include "qcustomplot.h"
#include <QCheckBox>
#include <QComboBox>
#include <QDialogButtonBox>
#include <QDoubleSpinBox>
#include <QHeaderView>
#include <QLineEdit>
#include <QPushButton>
#include <QSignalBlocker>
#include <QSplitter>
#include <QTableWidget>
#include <QVBoxLayout>
#include <algorithm>
#include <cmath>

namespace {
const QColor normalColor("#2776ad"), replacementColor("#c25812");
enum Distribution { Reported, Current, Proposed };

QString number(double value)
{
  return QString::number(value, 'g', 4);
}

QString binTip(QCustomPlot *plot, double x)
{
  if(plot->plottableCount() != 2) return {};
  const auto normal = static_cast<QCPBars *>(plot->plottable(0))->data();
  const auto replaced = static_cast<QCPBars *>(plot->plottable(1))->data();
  const double width = normal->at(1)->key - normal->at(0)->key;
  const int bin = int(std::floor((x - normal->at(0)->key) / width + .5));
  if(bin < 0 || bin >= normal->size()) return {};
  const auto center = normal->at(bin)->key;
  return QObject::tr("%1 to %2\nCount %3 · Replaced %4")
    .arg(number(std::pow(10., center - width / 2.)), number(std::pow(10., center + width / 2.)))
    .arg(normal->at(bin)->value + replaced->at(bin)->value).arg(replaced->at(bin)->value);
}

double threshold(const QLineEdit *edit)
{
  bool ok;
  const auto text = edit->text().trimmed();
  double limit = text.toDouble(&ok);
  if(!ok) {
    auto locale = edit->locale();
    locale.setNumberOptions(QLocale::RejectGroupSeparator);
    limit = locale.toDouble(text, &ok);
  }
  return ok && std::isfinite(limit) && limit > 0. ? limit : 0.;
}
}

ErrorFloorDialog::ErrorFloorDialog(const MTSurveyData &survey, QWidget *parent) : QDialog(parent)
{
  setObjectName("errorFloorDialog");
  setWindowTitle(tr("Error floors"));
  const auto names = survey.get_stations_names();
  const double initial = names.empty() ? 0. : survey.get_station_data(names.front()).error_floor_fraction();
  bool mixed = false;
  size_t existing = 0;
  for(const auto &name : names) {
    const auto &station = survey.get_station_data(name);
    mixed |= station.error_floor_fraction() != initial;
    for(double f : station.frequencies())
      if(f > 0. && std::isfinite(f) && std::isfinite(1. / f)) samples.try_emplace(1. / f);
    for(const auto &sample : station.error_samples()) {
      if(!std::isfinite(sample.period) || sample.period <= 0.) continue;
      samples[sample.period].push_back(sample);
      if(sample.replaced()) ++existing;
    }
  }

  auto *layout = new QVBoxLayout(this);
  auto *floorLine = new QHBoxLayout;
  percent = new QDoubleSpinBox(this);
  percent->setObjectName("errorFloorPercent");
  percent->setRange(0., 100.);
  percent->setDecimals(2);
  percent->setSuffix(tr(" %"));
  percent->setValue(!mixed && initial > 0. ? initial * 100. : 5.);
  floorLine->addWidget(ToolTips::label(percent, tr("Minimum error"),
    tr("The same percentage applies to every station and period, including masked values and disabled stations. A zero floor restores reported errors.")));
  floorLine->addWidget(percent);
  floorLine->addSpacing(10);
  formula = new QLabel(this);
  formula->setWordWrap(true);
  floorLine->addWidget(formula, 1);
  layout->addLayout(floorLine);
  if(mixed) layout->addWidget(new QLabel(tr("The current floors vary by station. Applying will set one floor for the whole survey."), this));

  auto *rules = new QHBoxLayout;
  for(int i = 0; i < 2; ++i) {
    replace[i] = new QCheckBox(i ? tr("Replace tipper errors above") : tr("Replace impedance errors above"), this);
    replace[i]->setObjectName(i ? "replaceTipperErrors" : "replaceImpedanceErrors");
    limits[i] = new QLineEdit("1e10", this);
    limits[i]->setObjectName(i ? "tipperErrorLimit" : "impedanceErrorLimit");
    limits[i]->setEnabled(false);
    limits[i]->setMaximumWidth(110);
    limits[i]->setAccessibleName(i ? tr("Tipper error threshold") : tr("Impedance error threshold in ohms"));
    const auto help = tr("Use the floor for reported standard errors strictly above this threshold. Enter a positive number, including scientific notation. Real and imaginary errors are tested separately. The original errors stay in the project.");
    ToolTips::set(replace[i], help);
    ToolTips::set(limits[i], help);
    if(i) rules->addSpacing(18);
    rules->addWidget(replace[i]);
    rules->addWidget(limits[i]);
    rules->addWidget(new QLabel(i ? tr("(absolute)") : tr("Ω"), this));
    rules->addStretch();
  }
  layout->addLayout(rules);
  keep = new QCheckBox(tr("Keep existing replacements (%1) at the chosen floor").arg(existing), this);
  keep->setObjectName("keepErrorReplacements");
  keep->setChecked(existing > 0);
  keep->setVisible(existing > 0);
  ToolTips::set(keep, tr("Clear this to restore the reported errors before applying the new floor and thresholds."));
  layout->addWidget(keep);

  auto *preview = new QHBoxLayout;
  family = new QComboBox(this);
  family->setObjectName("errorHistogramFamily");
  family->addItems({tr("Impedance (Ω)"), tr("Tipper (absolute)")});
  preview->addWidget(ToolTips::label(family, tr("Histogram"),
    tr("Inspect the standard errors for impedance or tipper. The thresholds above control which types are edited.")));
  preview->addWidget(family);
  source = new QComboBox(this);
  source->setObjectName("errorHistogramSource");
  source->addItems({tr("Reported"), tr("Current"), tr("After applying")});
  ToolTips::set(source, tr("Compare the original reported errors with the errors now used by the survey and the proposed result. Thresholds always test the original reported errors."));
  preview->addWidget(source);
  distribution = new QLabel(this);
  distribution->setObjectName("errorHistogramSummary");
  distribution->setWordWrap(true);
  preview->addWidget(distribution, 1);
  layout->addLayout(preview);

  auto *splitter = new QSplitter(this);
  periods = new QTableWidget(int(samples.size()) + 1, 5, splitter);
  periods->setObjectName("errorPeriods");
  periods->setHorizontalHeaderLabels({tr("Period (s)"), tr("Errors"), tr("Max input"), tr("Max after"), tr("Replaced")});
  periods->setEditTriggers(QAbstractItemView::NoEditTriggers);
  periods->setSelectionMode(QAbstractItemView::SingleSelection);
  periods->setSelectionBehavior(QAbstractItemView::SelectRows);
  periods->verticalHeader()->hide();
  periods->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
  periods->horizontalHeader()->setStretchLastSection(true);
  periods->setAlternatingRowColors(true);
  ToolTips::set(periods, tr("Select a period to inspect its histogram. Counts include real and imaginary parts separately, including masked samples and disabled stations. Missing data and invalid errors are excluded. The maxima compare reported and proposed errors."));
  int row = 0;
  const auto addRow = [&](const QString &label) {
    periods->setItem(row, 0, new QTableWidgetItem(label));
    for(int col = 1; col < periods->columnCount(); ++col) {
      auto *item = new QTableWidgetItem;
      item->setTextAlignment(Qt::AlignRight | Qt::AlignVCenter);
      periods->setItem(row, col, item);
    }
    ++row;
  };
  addRow(tr("All periods"));
  for(const auto &entry : samples) {
    addRow(QString::number(entry.first, 'g', 8));
    auto *item = periods->item(row - 1, 0);
    item->setData(Qt::UserRole, entry.first);
    item->setToolTip(QString::number(entry.first, 'g', 17) + tr(" s"));
  }
  periods->setCurrentCell(0, 0);
  plot = new QCustomPlot(splitter);
  plot->setObjectName("errorHistogram");
  plot->axisRect()->setMinimumMargins(QMargins(10, 12, 30, 10));
  plot->yAxis->setLabel(tr("Scalar count"));
  plot->setMinimumSize(320, 210);
  splitter->setChildrenCollapsible(false);
  splitter->setStretchFactor(1, 1);
  splitter->setSizes({420, 560});
  layout->addWidget(splitter, 1);
  auto *scope = new QHBoxLayout;
  onePeriod = new QCheckBox(tr("Only replace at the selected period"), this);
  onePeriod->setObjectName("replaceAtPeriod");
  ToolTips::set(onePeriod, tr("Select a period in the table first. Limit new replacements and restorations to that exact period. The minimum still applies to all periods."));
  scope->addWidget(onePeriod);
  hint = new QLabel(this);
  hint->setWordWrap(true);
  scope->addWidget(hint, 1);
  layout->addLayout(scope);
  summary = new QLabel(this);
  summary->setObjectName("errorFloorSummary");
  summary->setWordWrap(true);
  layout->addWidget(summary);
  auto *buttons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel, this);
  apply = buttons->button(QDialogButtonBox::Ok);
  apply->setText(tr("Apply"));
  apply->setObjectName("applyErrorFloor");
  layout->addWidget(buttons);
  connect(buttons, &QDialogButtonBox::accepted, this, &ErrorFloorDialog::accept);
  connect(buttons, &QDialogButtonBox::rejected, this, &QDialog::reject);
  for(int i = 0; i < 2; ++i) {
    connect(replace[i], &QCheckBox::toggled, this, [this, i](bool on) {
      limits[i]->setEnabled(on);
      if(on) {
        const QSignalBlocker block(family);
        family->setCurrentIndex(i);
      }
      refresh();
    });
    connect(limits[i], &QLineEdit::textChanged, this, &ErrorFloorDialog::refresh);
  }
  connect(percent, &QDoubleSpinBox::valueChanged, this, &ErrorFloorDialog::refresh);
  connect(keep, &QCheckBox::toggled, this, &ErrorFloorDialog::refresh);
  connect(onePeriod, &QCheckBox::toggled, this, &ErrorFloorDialog::refresh);
  connect(family, &QComboBox::currentIndexChanged, this, &ErrorFloorDialog::refresh);
  connect(source, &QComboBox::currentIndexChanged, this, &ErrorFloorDialog::plotPeriod);
  connect(periods, &QTableWidget::currentCellChanged, this, &ErrorFloorDialog::refresh);
  connect(plot, &QCustomPlot::mouseMove, this, [this](QMouseEvent *event) {
    plot->setToolTip(plot->axisRect()->rect().contains(event->pos())
                     ? binTip(plot, plot->xAxis->pixelToCoord(event->pos().x())) : QString());
  });
  connect(plot, &QCustomPlot::mousePress, this, [this](QMouseEvent *event) {
    if(source->currentIndex() != Reported || event->button() != Qt::LeftButton ||
       !plot->axisRect()->rect().contains(event->pos())) return;
    const double limit = std::pow(10., plot->xAxis->pixelToCoord(event->pos().x()));
    if(!std::isfinite(limit) || limit <= 0.) return;
    const int i = family->currentIndex();
    limits[i]->setText(number(limit));
    replace[i]->setChecked(true);
  });
  refresh();
  resize(1000, 575);
}

ErrorFloor::Options ErrorFloorDialog::options() const
{
  ErrorFloor::Options result;
  result.fraction = percent->value() / 100.;
  if(replace[0]->isChecked()) result.impedanceAbove = threshold(limits[0]);
  if(replace[1]->isChecked()) result.tipperAbove = threshold(limits[1]);
  result.keepReplacements = keep->isChecked();
  if(onePeriod->isChecked() && periods->currentRow() > 0)
    result.replacementPeriod = periods->item(periods->currentRow(), 0)->data(Qt::UserRole).toDouble();
  return result;
}

void ErrorFloorDialog::accept()
{
  if(apply->isEnabled()) QDialog::accept();
}

void ErrorFloorDialog::refresh()
{
  const auto settings = options();
  formula->setText(tr("All periods     σ(Zxx, Zxy) ≥ %1% × |Zxy|     σ(Zyx, Zyy) ≥ %1% × |Zyx|     σ(tipper) ≥ %2")
                   .arg(percent->value()).arg(settings.fraction));
  onePeriod->setEnabled(periods->currentRow() > 0 || onePeriod->isChecked());
  QString problem;
  if(settings.impedanceAbove == 0. || settings.tipperAbove == 0.)
    problem = tr("Enter a finite, positive threshold, for example 1e10.");
  else if(onePeriod->isChecked() && settings.replacementPeriod == 0.)
    problem = tr("Select one period in the table or clear the period restriction.");
  else if(settings.fraction == 0. && (replace[0]->isChecked() || replace[1]->isChecked() || keep->isChecked() || onePeriod->isChecked()))
    problem = tr("Set a positive floor to replace errors, or clear the replacement options.");
  apply->setEnabled(problem.isEmpty());

  const bool tipper = family->currentIndex() == 1;
  struct Counts {
    size_t errors = 0, replacements = 0;
    double maximum = 0., after = 0.;
  };
  const auto showCounts = [&](int row, const Counts &counts) {
    periods->item(row, 1)->setText(QString::number(counts.errors));
    periods->item(row, 2)->setText(counts.errors ? number(counts.maximum) : tr("—"));
    periods->item(row, 3)->setText(counts.errors && problem.isEmpty() ? number(counts.after) : tr("—"));
    auto *item = periods->item(row, 4);
    item->setText(problem.isEmpty() ? QString::number(counts.replacements) : tr("—"));
    item->setForeground(counts.replacements ? QBrush(replacementColor) : QBrush());
  };
  Counts total;
  size_t raised = 0, reduced = 0, skipped = 0, restored = 0, affectedPeriods = 0;
  int row = 1;
  for(const auto &entry : samples) {
    Counts counts;
    const auto previousCount = reduced;
    for(const auto &sample : entry.second) {
      const double next = problem.isEmpty() ? sample.adjusted(settings) : sample.reported;
      if(next > sample.reported) ++raised;
      if(next < sample.reported) ++reduced;
      else if(sample.replaced()) ++restored;
      const double floor = sample.reference * settings.fraction;
      if(sample.selected(settings) && (!(floor > 0.) || !std::isfinite(floor))) ++skipped;
      if(sample.tipper != tipper) continue;
      ++counts.errors;
      if(next < sample.reported) ++counts.replacements;
      counts.maximum = std::max(counts.maximum, sample.reported);
      counts.after = std::max(counts.after, next);
    }
    if(reduced > previousCount) ++affectedPeriods;
    showCounts(row++, counts);
    total.errors += counts.errors;
    total.replacements += counts.replacements;
    total.maximum = std::max(total.maximum, counts.maximum);
    total.after = std::max(total.after, counts.after);
  }
  showCounts(0, total);
  if(problem.isEmpty()) {
    auto text = tr("Survey after applying · %1 raised to the minimum · %2 replaced").arg(raised).arg(reduced);
    if(affectedPeriods) text += affectedPeriods == 1 ? tr(" at one period") : tr(" across %1 periods").arg(affectedPeriods);
    if(restored) text += tr(" · %1 restored").arg(restored);
    if(skipped) text += tr(" · %1 skipped without a usable reference").arg(skipped);
    text += reduced ? tr(". Lower errors increase inversion weight.") : tr(". Reported errors and masks are preserved.");
    summary->setText(text);
  } else summary->setText(problem);
  plotPeriod();
}

void ErrorFloorDialog::plotPeriod()
{
  const int row = periods->currentRow();
  if(row < 0) return;
  const auto settings = options();
  const bool tipper = family->currentIndex() == 1;
  const int display = source->currentIndex();
  const double limit = tipper ? settings.tipperAbove : settings.impedanceAbove;
  const auto *selected = periods->item(row, 0);
  const double period = selected->data(Qt::UserRole).toDouble();
  std::vector<std::pair<double, bool>> values;
  size_t zeros = 0;
  for(const auto &entry : samples) {
    if(row && entry.first != period) continue;
    for(const auto &sample : entry.second) {
      if(sample.tipper != tipper) continue;
      const double next = apply->isEnabled() ? sample.adjusted(settings) : sample.reported;
      const double value = display == Reported ? sample.reported : display == Current ? sample.current : next;
      if(!std::isfinite(value) || value < 0.) continue;
      if(value == 0.) { ++zeros; continue; }
      values.emplace_back(std::log10(value), next < sample.reported);
    }
  }
  auto caption = row ? selected->text() + tr(" s") : selected->text();
  const auto count = values.size() + zeros;
  caption += count == 1 ? tr(" · 1 scalar error") : tr(" · %1 scalar errors (real and imaginary)").arg(count);
  if(zeros) caption += zeros == 1 ? tr(" · 1 zero value off scale") : tr(" · %1 zero values off scale").arg(zeros);
  distribution->setText(caption);
  plot->setToolTip({});
  plot->clearPlottables();
  plot->clearItems();
  hint->setText(display == Reported ? tr("Click the histogram to set a threshold. Orange bars show replacements.")
                                    : tr("Orange bars show the errors chosen for replacement. Set thresholds in Reported."));
  plot->xAxis->setLabel(tipper ? tr("Standard error (absolute)") : tr("Standard error (Ω)"));
  const bool invalid = display == Proposed && !apply->isEnabled();
  plot->setEnabled(!values.empty() && !invalid);
  if(!plot->isEnabled()) {
    auto *label = new QCPItemText(plot);
    label->position->setType(QCPItemPosition::ptAxisRectRatio);
    label->position->setCoords(.5, .5);
    label->setText(invalid ? tr("Check the floor and thresholds") : tr("No positive standard errors"));
    plot->xAxis->setTicks(false);
    plot->yAxis->setTicks(false);
    plot->replot(QCustomPlot::rpQueuedReplot);
    return;
  }
  plot->xAxis->setTicks(true);
  plot->yAxis->setTicks(true);

  // Bin in log space so a sentinel many decades away remains visible and
  // each bar has the same screen width. Keep the two counts in a bin exact
  // even when the threshold runs through it.
  const auto range = std::minmax_element(values.begin(), values.end());
  const double low = range.first->first, high = range.second->first;
  const double span = std::max(1., high - low);
  const int bins = 44;
  const double width = span / (bins - 1);
  const double first = low - (span - (high - low)) / 2. - width / 2.;
  QVector<double> centers, normal(bins, 0.), replaced(bins, 0.);
  double peak = 0.;
  for(int bin = 0; bin < bins; ++bin) centers.push_back(first + (bin + .5) * width);
  for(const auto &[value, reduce] : values) {
    const int bin = std::clamp(int((value - first) / width), 0, bins - 1);
    ++(reduce ? replaced : normal)[bin];
    peak = std::max(peak, normal[bin] + replaced[bin]);
  }
  auto bars = [&](const QVector<double> &counts, QColor color) {
    auto *series = new QCPBars(plot->xAxis, plot->yAxis);
    series->setPen(Qt::NoPen);
    series->setBrush(color);
    series->setWidth(width * .9);
    series->setData(centers, counts, true);
    return series;
  };
  auto *base = bars(normal, normalColor);
  bars(replaced, replacementColor)->moveAbove(base);
  const double end = first + bins * width;
  const double step = span < 1.5 ? .25 : span < 3. ? .5 : std::ceil(span / 6.);
  auto ticks = QSharedPointer<QCPAxisTickerText>::create();
  for(double tick = std::ceil((first - width) / step) * step; tick <= end + width; tick += step) {
    const double value = std::pow(10., tick);
    if(value > 0. && std::isfinite(value))
      ticks->addTick(tick, QString::number(value, 'g', 3));
  }
  plot->xAxis->setTicker(ticks);
  plot->xAxis->setRange(first - width, end + width);
  if(peak < 6.) {
    auto integers = QSharedPointer<QCPAxisTickerFixed>::create();
    integers->setTickStep(1.);
    plot->yAxis->setTicker(integers);
  } else plot->yAxis->setTicker(QSharedPointer<QCPAxisTicker>::create());
  plot->yAxis->setRange(0., peak * 1.1);
  if(display == Reported && apply->isEnabled() && std::isfinite(limit) && limit > 0.) {
    const double x = std::log10(limit);
    auto *line = new QCPItemStraightLine(plot);
    line->point1->setCoords(x, 0.);
    line->point2->setCoords(x, 1.);
    line->setPen(QPen(replacementColor, 1.5, Qt::DashLine));
  }
  plot->replot(QCustomPlot::rpQueuedReplot);
}
