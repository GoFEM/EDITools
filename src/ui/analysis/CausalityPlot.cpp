#include "ui/analysis/CausalityPlot.h"
#include "ui/analysis/ComponentChecks.h"
#include "ui/ToolTips.h"

namespace {
const QColor flag("#b42338"), outside("#808d9b");

// Keep a constant series visible, including the zero imaginary part of a half-space.
void fit(QCPAxis *axis, double lo, double hi) {
  const bool log = axis->scaleType() == QCPAxis::stLogarithmic;
  if(lo > hi) {
    axis->setRange(log ? .1 : -1., log ? 10. : 1.);
  } else if(log) {
    const double factor = std::exp(std::max(.08, (axis->orientation() == Qt::Vertical ? .07 : .045)*
                                                  (std::log(hi)-std::log(lo))));
    axis->setRange(lo/factor, hi*factor);
  } else {
    const double pad = std::max(.13*(hi-lo), std::max(1.e-9, .02*std::abs(hi)));
    axis->setRange(lo-pad, hi+pad);
  }
}
}

CausalityPlot::CausalityPlot(QWidget *parent) : QCustomPlot(parent) {
  setObjectName("causalityPlot");
  setMinimumSize(260, 235);
  setInteractions(QCP::iRangeDrag | QCP::iRangeZoom);
  ToolTips::set(this, tr("Click a curve to inspect its component and period. Drag to pan and scroll to zoom. Fit axes restores both plots."));
  auto *lower = new QCPAxisRect(this);
  plotLayout()->addElement(1, 0, lower);
  plotLayout()->setRowStretchFactor(1, 1.4);
  plotLayout()->setRowSpacing(0);
  auto *margins = new QCPMarginGroup(this);
  for(auto *rect : axisRects()) {
    rect->setMarginGroup(QCP::msLeft | QCP::msRight, margins);
    auto *x = rect->axis(QCPAxis::atBottom);
    x->setScaleType(QCPAxis::stLogarithmic);
    x->setTicker(QSharedPointer<QCPAxisTickerLog>::create());
    if(rect == lower) x->setLabel(tr("Period (s)"));
    else x->setTickLabels(false);
    auto *other = rect == lower ? xAxis : lower->axis(QCPAxis::atBottom);
    connect(x, qOverload<const QCPRange &>(&QCPAxis::rangeChanged), other,
            qOverload<const QCPRange &>(&QCPAxis::setRange));
    auto *line = new QCPItemStraightLine(this);
    line->setClipAxisRect(rect);
    line->setSelectable(false);
    line->setPen(QPen(QColor("#58677c"), 1., Qt::DashLine));
    line->setLayer("grid");
    for(auto *point : {line->point1, line->point2}) {
      point->setAxes(x, rect->axis(QCPAxis::atLeft));
      point->setAxisRect(rect);
      point->setTypeY(QCPItemPosition::ptAxisRectRatio);
    }
    line->setVisible(false);
    cursors.append(line);
  }
  connect(this, &QCustomPlot::mousePress, this, [this](QMouseEvent *e) { press = e->pos(); });
  connect(this, &QCustomPlot::mouseRelease, this, [this](QMouseEvent *e) {
    auto *rect = axisRectAt(e->pos());
    if(!rect || !periodClicked || e->button() != Qt::LeftButton || (press-e->pos()).manhattanLength() >= 4) return;
    RealDataType type = InvalidType;
    double best = 12.;
    for(auto *curve : rect->graphs()) {
      const auto distance = curve->selectTest(e->position(), false);
      if(distance >= 0. && distance < best) {
        type = RealDataType(curve->property("component").toInt());
        best = distance;
      }
    }
    periodClicked(xAxis->pixelToCoord(e->position().x()), type);
  });
}

void CausalityPlot::markPeriod(double period, RealDataType component) {
  const auto span = xAxis->range();
  if(std::isfinite(period) && !span.contains(period))
    xAxis->moveRange(period / (std::sqrt(span.lower)*std::sqrt(span.upper)));
  for(auto *line : cursors) {
    line->setVisible(std::isfinite(period));
    if(line->visible()) {
      line->setPen(QPen(ComponentChecks::styleFor(component).color, 1., Qt::DashLine));
      line->point1->setCoords(period, 0.);
      line->point2->setCoords(period, 1.);
    }
  }
  replot(rpQueuedReplot);
}

void CausalityPlot::showSeries(const Visible &series, bool phase, bool residuals, double sigma, bool keepPeriodRange) {
  clearPlottables();
  bool hasZ = false, hasT = false;
  double start = INFINITY, end = -INFINITY;
  for(const auto &curve : series) {
    hasZ |= !curve->tipper();
    hasT |= curve->tipper();
    const auto &data = curve->result.samples;
    if(data.empty()) continue;
    start = std::min(start, data.front().period);
    end = std::max(end, data.back().period);
  }
  if(!keepPeriodRange) fit(xAxis, start, end);
  yAxis->setScaleType(phase ? QCPAxis::stLogarithmic : QCPAxis::stLinear);
  if(phase) yAxis->setTicker(QSharedPointer<QCPAxisTickerLog>::create());
  else yAxis->setTicker(QSharedPointer<QCPAxisTicker>::create());

  for(auto *rect : axisRects()) {
    const bool input = rect == axisRect();
    auto *x = rect->axis(QCPAxis::atBottom);
    auto *left = rect->axis(QCPAxis::atLeft), *right = rect->axis(QCPAxis::atRight);
    const bool mixed = hasZ && hasT;
    right->setVisible(mixed);
    right->setTickLabels(mixed);
    QList<QCPAxis *> axes{left};
    if(mixed) axes << right;
    rect->setRangeDragAxes(QList<QCPAxis *>{x}, axes);
    rect->setRangeZoomAxes(QList<QCPAxis *>{x}, axes);
    for(auto *axis : axes) {
      const bool tipper = mixed ? axis == right : hasT;
      if(phase) axis->setLabel(input ? tr("ρₐ (Ω m)") : residuals ? tr("Δ phase (°)") : tr("Phase (°)"));
      else if(tipper) axis->setLabel(input ? tr("Real tipper") : residuals ? tr("Δ Im tipper") : tr("Imaginary tipper"));
      else axis->setLabel(input ? tr("Re F (√(Ω m))") : residuals ? tr("Δ Im F (√(Ω m))") : tr("Im F (√(Ω m))"));
      double lo = INFINITY, hi = -INFINITY;
      for(const auto &curve : series)
        if(curve->tipper() == tipper) drawSeries(*curve, axis, input, phase, residuals, sigma, lo, hi);
      fit(axis, lo, hi);
    }
  }
  replot(rpQueuedReplot);
}

void CausalityPlot::drawSeries(const Series &series, QCPAxis *y, bool input, bool phase,
                               bool residuals, double sigma, double &lo, double &hi) {
  const auto style = ComponentChecks::styleFor(series.component);
  const auto &color = style.color;
  auto *x = y->axisRect()->axis(QCPAxis::atBottom);
  auto include = [&](double value) { lo = std::min(lo, value); hi = std::max(hi, value); };
  auto graph = [&] {
    auto *g = addGraph(x, y);
    g->setProperty("component", int(series.component));
    return g;
  };
  auto points = [&](const QColor &pen, QCPScatterStyle::ScatterShape marker, double size, bool filled) {
    auto *g = graph();
    g->setLineStyle(QCPGraph::lsNone);
    g->setScatterStyle(QCPScatterStyle(marker, QPen(pen, 1.4), filled ? QBrush(pen) : Qt::NoBrush, size));
    return g;
  };
  const bool limits = !input && residuals;
  auto *line = graph();
  auto stroke = color;
  if(input) stroke.setAlpha(110);
  line->setPen(QPen(stroke, input ? 1. : 1.6, limits ? Qt::DashLine : Qt::SolidLine));
  // Retain a small mark even for a single isolated prediction.
  if(!input) line->setScatterStyle(QCPScatterStyle(QCPScatterStyle::ssDisc, color, 2.5));
  auto *negative = limits ? graph() : nullptr;
  if(negative) {
    negative->setPen(line->pen());
    negative->setScatterStyle(line->scatterStyle());
  }
  // Coincident XY and −YX are common for 1-D responses. A larger
  // circle remains visible around the square when they coincide.
  const double size = series.component == RealZxy ? 7.5 : series.component == RealZyx ? 4.5 : 5.5;
  auto *skipped = points(outside, style.marker, size, false);
  auto *interior = points(color, style.marker, size, true);
  auto *edges = points(color, style.marker, size+1.5, false);
  auto *reviews = points(flag, QCPScatterStyle::ssCircle, 13., false);
  QVector<double> errors, edgeErrors;
  double previous = NAN, period = NAN;
  unsigned band = 0;
  for(const auto &s : series.result.samples) {
    if(!s.band || (!s.compared() && (limits || s.status == Dispersion::Status::Numerical))) {
      band = 0;
      continue;
    }
    const double value = input ? s.input : limits ? s.residual : s.observed;
    if(!std::isfinite(value)) { band = 0; continue; }
    const bool edge = s.status == Dispersion::Status::EdgeEstimate;
    (!s.compared() ? skipped : edge ? edges : interior)->addData(s.period, value);
    if(s.review) reviews->addData(s.period, value);
    const double error = !input && s.compared() && !limits ? s.observedError : 0.;
    if(s.compared() && !input && !limits) (edge ? edgeErrors : errors).append(error);
    include(value-error);
    include(value+error);
    if(!input && !s.compared()) { band = 0; continue; }
    const double v = input ? value : limits ? s.tail+s.interpolation+sigma*s.residualError : s.predicted;
    // Break lines at missing measurements, gaps and the ±180° phase cut.
    if(std::isfinite(period) && (band != s.band ||
       (phase && !input && !limits && std::abs(previous-v) > 180.))) {
      const double midpoint = period + .5*(s.period-period);
      line->addData(midpoint, NAN);
      if(negative) negative->addData(midpoint, NAN);
    }
    line->addData(s.period, v);
    include(v);
    if(negative) { negative->addData(s.period, -v); include(-v); }
    previous = v;
    period = s.period;
    band = s.band;
  }
  const auto addBars = [&](QCPGraph *observations, const QVector<double> &values) {
    if(values.isEmpty()) return;
    auto *bars = new QCPErrorBars(x, y);
    bars->setDataPlottable(observations);
    bars->setPen(QPen(color));
    bars->setWhiskerWidth(5);
    bars->setSymbolGap(5);
    bars->setData(values);
  };
  addBars(interior, errors);
  addBars(edges, edgeErrors);
}
