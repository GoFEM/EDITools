#include "ui/analysis/StationComparisonWindow.h"
#include "ui/analysis/ComponentChecks.h"
#include "ui/workspace/StationSelection.h"
#include "core/MTSurveyData.h"
#include "ui/maps/MapBackground.h"
#include "ui/maps/StationMarkers.h"
#include "qcustomplot.h"
#include "core/SurveyGeometry.h"
#include <QCheckBox>
#include <QComboBox>
#include <QLabel>
#include <QListWidget>
#include <QPushButton>
#include <QSpinBox>
#include <QSplitter>
#include <QVBoxLayout>
#include <cmath>

namespace {
QColor stationColor(int index) {
  return QColor::fromHsv((index * 137) % 360, 180, 175);
}
using SurveyGeometry::located;
using SurveyGeometry::distance;
} // namespace
class StationComparisonWindow::Overlay : public QCPLayerable {
public:
  struct Station { QString name; QPointF position; QColor color; bool checked; int markerSize; };
  std::vector<Station> stations;
  explicit Overlay(QCustomPlot *map) : QCPLayerable(map) { setObjectName("comparisonMapOverlay"); setLayer("overlay"); setVisible(false); }
  QPointF pixel(const Station &station) const { return {mParentPlot->xAxis->coordToPixel(station.position.x()), mParentPlot->yAxis->coordToPixel(station.position.y())}; }
protected:
  QRect clipRect() const override { return mParentPlot->axisRect()->rect(); }
  void applyDefaultAntialiasingHint(QCPPainter *p) const override { p->setAntialiasing(true); }
  void draw(QCPPainter *p) override {
    for(const auto &station: stations) {
      const auto point = pixel(station);
      if(station.markerSize && !station.checked) continue;
      p->setPen(QPen(station.color, station.markerSize ? 2. : 1.));
      p->setBrush(station.markerSize ? QBrush(Qt::NoBrush) : QBrush(station.color));
      const double radius = station.markerSize ? .71 * station.markerSize + 2. : station.checked ? 4.5 : 2.5;
      p->drawEllipse(point, radius, radius);
      if(station.checked) p->drawText(point + QPointF(radius + 2.5, -5.), station.name);
    }
  }
};
StationComparisonWindow::StationComparisonWindow(QWidget *parent, QCustomPlot *shared) : WorkspaceView(parent), sharedMap(shared), sharedInteraction(shared) {
  setObjectName("stationComparison");
  setWindowTitle(tr("Neighbouring stations"));
  resize(1180, 760);
  auto *layout = new QVBoxLayout(this);

  referenceLabel = new StationSelection::Label(this, "compareReference");
  count = new QSpinBox(this);
  count->setObjectName("compareCount");
  count->setRange(1, 100);
  count->setValue(5);

  auto *nearest = new QPushButton(tr("Nearest"), this);
  nearest->setObjectName("compareNearest");

  nearest->setToolTip(
      tr("Select the reference and this many nearest enabled neighbours, using WGS84 geodesic distance. "
         "Stations without geographic positions can still be checked manually."));
  family = new QComboBox(this);
  family->setObjectName("compareFamily");
  family->addItems({tr("Resistivity / phase"), tr("Tipper"), tr("Phase tensor")});

  errors = new QCheckBox(tr("Errors"), this);
  errors->setObjectName("compareErrors");

  auto *splitter = new QSplitter(this);
  layout->addWidget(splitter, 1);
  auto *left = new QWidget(splitter);
  auto *leftLayout = new QVBoxLayout(left);
  leftLayout->setContentsMargins(0, 0, 0, 0);
  stations = new QListWidget(left);
  stations->setObjectName("compareStations");
  leftLayout->addWidget(stations, 1);
  stations->setToolTip(tr("Select a row to highlight its curves. Colours identify stations and symbols identify components. "
                          "Distances are from the reference. Phases retain the stored convention. Masked, "
                          "missing and disabled samples are omitted without connecting across gaps."));
  if (!sharedMap) {
    map = new QCustomPlot(left);
    map->setObjectName("compareMap");
    map->xAxis->ticker()->setTickCount(3);
    map->setMinimumSize(280, 240);
    leftLayout->addWidget(map, 1);
    background = new MapBackground(map);
    map->setInteractions(QCP::iRangeDrag | QCP::iRangeZoom);
    map->setToolTip(tr("Click a station to toggle its curves. Pan and zoom to inspect the survey."));
  }
  auto *right = new QWidget(splitter);
  auto *plots = new QVBoxLayout(right);
  plots->setContentsMargins(0, 0, 0, 0);
  const QStringList prefixes{"compareZ", "compareT", "comparePT"};
  for(int mode = 0; mode < int(components.size()); ++mode) {
    auto *checks = components[mode] = new ComponentChecks(right, prefixes[mode], true);
    plots->addWidget(checks);
    if(mode == 1) {
      registerEditor(checks->add(RealTzx, "zx", "Tzx", true));
      registerEditor(checks->add(RealTzy, "zy", "Tzy", false));
    } else {
      registerEditor(checks->add(RealZxx, "xx", "XX", false));
      registerEditor(checks->add(RealZxy, "xy", "XY", true));
      registerEditor(checks->add(RealZyx, "yx", "YX", false));
      registerEditor(checks->add(RealZyy, "yy", "YY", false));
    }
    checks->setVisible(mode == 0);
    connect(checks, &ComponentChecks::changed, this, [this] { draw(true); });
  }
  first = new QCustomPlot(right);
  first->setObjectName("compareFirstPlot");
  second = new QCustomPlot(right);
  second->setObjectName("compareSecondPlot");
  for (auto *plot : {first, second}) {
    plot->addLayer("comparisonHighlight", plot->layer("main"), QCustomPlot::limAbove);
    plots->addWidget(plot, 1);
    plot->setInteractions(QCP::iRangeDrag | QCP::iRangeZoom);
    plot->xAxis->setLabel(tr("Period (s)"));
    plot->xAxis->setScaleType(QCPAxis::stLogarithmic);
    plot->xAxis->setTicker(QSharedPointer<QCPAxisTickerLog>(new QCPAxisTickerLog));
  }
  splitter->setSizes({330, 820});
  splitter->setStretchFactor(1, 1);
  status = new QLabel(this);
  status->setObjectName("compareStatus");
  layout->addWidget(status);
  connect(nearest, &QPushButton::clicked, this, [this] { selectNearest(); });
  connect(stations, &QListWidget::itemChanged, this, [this] { draw(); });
  connect(stations, &QListWidget::currentItemChanged, this, [this] { highlightStation(); });
  connect(errors, &QCheckBox::toggled, this, [this] { draw(); });
  connect(family, qOverload<int>(&QComboBox::currentIndexChanged), this, [this] { draw(); });
  if (map) connect(map, &QCustomPlot::plottableClick, this, [this](QCPAbstractPlottable *plot, int, QMouseEvent *) {
    for (int i = 0; i < stations->count(); ++i)
      if (stations->item(i)->data(Qt::UserRole).toString() == plot->name()) {
        auto *item = stations->item(i);
        if (item->flags() & Qt::ItemIsEnabled)
          item->setCheckState(item->checkState() == Qt::Checked ? Qt::Unchecked : Qt::Checked);
        break;
      }
  });
  if(sharedMap) {
    overlay = new Overlay(sharedMap);
    connect(sharedMap, &QCustomPlot::mousePress, this, [this](QMouseEvent *event) { if(sharedInteraction.active()) sharedPress = event->position().toPoint(); });
    connect(sharedMap, &QCustomPlot::mouseRelease, this, [this](QMouseEvent *event) {
      if(!sharedInteraction.active() || !overlay || event->button() != Qt::LeftButton || (event->position().toPoint() - sharedPress).manhattanLength() > 4) return;
      if(!sharedMap->axisRect()->rect().contains(event->position().toPoint())) return;
      QString nearest; double best = 12.;
      for(const auto &station: overlay->stations) {
        const auto delta = overlay->pixel(station) - event->position(); const double distance = std::hypot(delta.x(), delta.y());
        if(distance < best) { best = distance; nearest = station.name; }
      }
      for(int i = 0; !nearest.isEmpty() && i < stations->count(); ++i) {
        auto *item = stations->item(i);
        if(item->data(Qt::UserRole).toString() == nearest && (item->flags() & Qt::ItemIsEnabled)) {
          item->setCheckState(item->checkState() == Qt::Checked ? Qt::Unchecked : Qt::Checked);
          stations->setCurrentItem(item); break;
        }
      }
    });
  }
  addToolGroup(tr("Comparison tools"), tr("Stations"), {{tr("Reference"), referenceLabel}, {tr("Neighbours"), count}, nearest});
  addToolGroup(tr("Comparison tools"), tr("Curves"), {family, errors});
  family->setMinimumContentsLength(18);
  setStateRefresh([this] { rebuild(); });
}
StationComparisonWindow::~StationComparisonWindow() {
  setSharedMapActive(false, sharedCoordinates); delete overlay.data();
}
void StationComparisonWindow::restoreViewState(const QJsonObject &state) {
  const auto saved = state["controls"].toObject();
  const int mode = family->findText(saved[family->objectName()].toObject()["text"].toString());
  const int old = saved["compareComponent"].toObject()["index"].toInt(-1);
  if(mode >= 0 && mode < int(components.size()) && old >= 0 && old < int(components[mode]->choices().size()))
    components[mode]->selectOnly(components[mode]->choices()[old].type);
  WorkspaceView::restoreViewState(state);
}
void StationComparisonWindow::setSharedMapActive(bool active, const SurveyCoordinates &coordinates) {
  if(!overlay) return;
  if(!active) {
    overlay->setVisible(false);
    sharedInteraction.deactivate();
    return;
  }
  const bool reproject = !sharedInteraction.active() || sharedCoordinates.description() != coordinates.description();
  if(!sharedInteraction.activate()) return;
  sharedCoordinates = coordinates;
  if (reproject) projectSites(coordinates);
  sharedInteraction.configure(QCP::iSelectPlottables);
  updateSharedMap();
}
void StationComparisonWindow::projectSites(const SurveyCoordinates &coordinates) {
  sitePositions.clear();
  if (!survey) return;
  try {
    const auto names = survey->get_stations_names();
    const auto points = coordinates.transform(survey->geographic_locations(), SurveyCoordinates::InvalidPosition::MarkMissing);
    for (unsigned i = 0; i < points.size(); ++i) {
      const auto &p = points[i];
      if (coordinates.utm ? std::isfinite(p[0]) && std::isfinite(p[1]) : located(p))
        sitePositions.insert(QString::fromStdString(names[i]), QPointF(p[1], p[0]));
    }
  } catch (const std::exception &) {
    // Curves remain available if the map frame itself is invalid.
  }
}
void StationComparisonWindow::updateSharedMap() {
  if(!sharedInteraction.active() || !overlay) return;
  overlay->stations.clear();
  if(survey) for(int i = 0; i < stations->count(); ++i) {
    const auto *item = stations->item(i); const auto name = item->data(Qt::UserRole).toString();
    const auto p = sitePositions.constFind(name);
    if (p != sitePositions.cend() && survey->is_station_present(name.toStdString())) {
      const auto &marker = survey->get_station_data(name.toStdString()).marker();
      overlay->stations.push_back({name, p.value(), item->foreground().color(),
                                   item->checkState() == Qt::Checked, marker.custom() ? marker.size : 0});
    }
  }
  overlay->setVisible(true); sharedMap->replot(QCustomPlot::rpQueuedReplot);
}
void StationComparisonWindow::setData(std::shared_ptr<MTSurveyData> data, const QStringList &selected) {
  const bool changed = survey != data;
  survey = std::move(data);
  referenceLabel->setSurvey(survey.get(), selected.value(0));
  if (map && survey) projectSites(survey->coordinates());
  else if (sharedInteraction.active()) projectSites(sharedCoordinates);
  else sitePositions.clear();
  if (changed)
    stations->clear();
  rebuild();
  if (selected.size() > 1) {
    {
      const QSignalBlocker block(stations);
      for (int i = 0; i < stations->count(); ++i)
        stations->item(i)->setCheckState(selected.contains(stations->item(i)->data(Qt::UserRole).toString())
                                             ? Qt::Checked
                                             : Qt::Unchecked);
    }
    draw();
  } else if (changed || !selected.isEmpty())
    selectNearest();
}
void StationComparisonWindow::rebuild() {
  const QString current = stations->currentItem() ? stations->currentItem()->data(Qt::UserRole).toString() : QString();
  QStringList checked;
  for (int i = 0; i < stations->count(); ++i)
    if (stations->item(i)->checkState() == Qt::Checked)
      checked << stations->item(i)->data(Qt::UserRole).toString();
  {
    const QSignalBlocker block(stations);
    stations->clear();
    if (survey && survey->is_station_present(referenceLabel->name().toStdString())) {
      const auto &position = survey->get_station_data(referenceLabel->name().toStdString()).position();
      std::vector<std::pair<double, std::string>> ordered;
      for (const auto &name : survey->get_stations_names())
        ordered.emplace_back(distance(position, survey->get_station_data(name).position()), name);
      std::sort(ordered.begin(), ordered.end());
      for (const auto &entry : ordered) {
        const auto name = QString::fromStdString(entry.second);
        auto *item = new QListWidgetItem(name + (std::isfinite(entry.first)
                                                     ? tr(" · %1 km").arg(entry.first, 0, 'f', 2)
                                                     : tr(" · no location")),
                                         stations);
        item->setData(Qt::UserRole, name);
        if(name == current) stations->setCurrentItem(item);
        item->setCheckState(checked.contains(name) ? Qt::Checked : Qt::Unchecked);
        if (!survey->is_active(entry.second)) {
          item->setText(item->text() + tr(" · disabled"));
          item->setCheckState(Qt::Unchecked);
          item->setFlags(item->flags() & ~Qt::ItemIsEnabled);
        }
      }
    }
  }
  draw();
}
void StationComparisonWindow::selectStation(const QString &name) {
  if (!referenceLabel->setStation(name)) return;
  rebuild();
  selectNearest();
}

void StationComparisonWindow::highlightStation() {
  const QString selected = stations->currentItem() ? stations->currentItem()->data(Qt::UserRole).toString() : QString();
  for(auto *plot: {first, second}) {
    for(int i = 0; i < plot->graphCount(); ++i) {
      auto *graph = plot->graph(i);
      const bool highlighted = graph->name() == selected;
      auto pen = graph->pen();
      pen.setWidthF(highlighted ? 3. : 1.2);
      graph->setPen(pen);
      auto symbol = graph->scatterStyle();
      symbol.setSize(highlighted ? 7. : 5.);
      symbol.setPen(QPen(pen.color(), highlighted ? 1.8 : 1.2));
      symbol.setBrush(highlighted ? QBrush(pen.color()) : Qt::NoBrush);
      graph->setScatterStyle(symbol);
      graph->setLayer(highlighted ? "comparisonHighlight" : "main");
    }
    plot->replot(QCustomPlot::rpQueuedReplot);
  }
}
void StationComparisonWindow::selectNearest() {
  int remaining = count->value();
  const bool referenceLocated =
      survey && survey->is_station_present(referenceLabel->name().toStdString()) &&
      located(survey->get_station_data(referenceLabel->name().toStdString()).position());
  {
    const QSignalBlocker block(stations);
    for (int i = 0; i < stations->count(); ++i) {
      auto *item = stations->item(i);
      const auto name = item->data(Qt::UserRole).toString();
      const bool reference = name == referenceLabel->name();
      const bool select = (item->flags() & Qt::ItemIsEnabled) &&
                          (reference || (referenceLocated && remaining > 0 &&
                                         located(survey->get_station_data(name.toStdString()).position())));
      item->setCheckState(select ? Qt::Checked : Qt::Unchecked);
      if (select && !reference)
        --remaining;
    }
  }
  draw();
}
void StationComparisonWindow::draw(bool keepPeriods) {
  const QSignalBlocker block(stations);
  const int mode = family->currentIndex();
  if(mode < 0 || mode >= int(components.size())) return;
  for(int i = 0; i < int(components.size()); ++i) components[i]->setVisible(i == mode);
  const auto firstRange = first->xAxis->range(), secondRange = second->xAxis->range();
  keepPeriods &= first->graphCount() > 0;
  if (map) map->clearPlottables();
  for (auto *plot : {first, second})
    plot->clearPlottables();
  if (!survey || !stations->count()) {
    if (map) map->replot();
    for (auto *plot : {first, second})
      plot->replot();
    status->clear();
    updateSharedMap();
    return;
  }
  const RealDataType rho[]{RhoZxx, RhoZxy, RhoZyx, RhoZyy}, phase[]{PhsZxx, PhsZxy, PhsZyx, PhsZyy},
      pt[]{PTxx, PTxy, PTyx, PTyy};
  const RealDataType tipReal[]{RealTzx, RealTzy}, tipImag[]{ImagTzx, ImagTzy};
  const auto &choices = components[mode]->choices();
  first->yAxis->setScaleType(mode == 0 ? QCPAxis::stLogarithmic : QCPAxis::stLinear);
  first->yAxis->setTicker(mode == 0 ? QSharedPointer<QCPAxisTicker>(new QCPAxisTickerLog)
                                    : QSharedPointer<QCPAxisTicker>(new QCPAxisTicker));
  first->yAxis->setLabel(mode == 0   ? tr("Apparent resistivity (Ω m)")
                         : mode == 1 ? tr("Real tipper")
                                     : tr("Phase tensor"));
  second->yAxis->setLabel(mode == 0 ? tr("Phase (°)") : tr("Imaginary tipper"));
  second->setVisible(mode != 2);
  auto coordinates = survey->coordinates();
  if (map) {
    background->setCoordinates(coordinates);
    background->setTopography(survey->topography());
    map->xAxis->setLabel(coordinates.utm ? tr("East (m)") : tr("Longitude (°)"));
    map->yAxis->setLabel(coordinates.utm ? tr("North (m)") : tr("Latitude (°)"));
  }
  const auto &origin = survey->get_station_data(referenceLabel->name().toStdString()).position();
  unsigned visible = 0, samples = 0;
  double eastMin=INFINITY,eastMax=-INFINITY,northMin=INFINITY,northMax=-INFINITY;
  const auto names = survey->get_stations_names();
  for (int i = 0; i < stations->count(); ++i) {
    auto *item = stations->item(i);
    const auto label = item->data(Qt::UserRole).toString();
    const auto name = label.toStdString();
    const auto &station = survey->get_station_data(name);
    const bool on = item->checkState() == Qt::Checked && station.active();
    const auto color = stationColor(int(std::lower_bound(names.begin(), names.end(), name) - names.begin()));
    item->setForeground(on ? color : QColor(Qt::gray));
    if (map && sitePositions.contains(label)) {
      auto p = sitePositions.value(label);
      if (!coordinates.utm && located(origin))
        p.setX(origin[1] + std::remainder(p.x() - origin[1], 360.));
      eastMin = std::min(eastMin, p.x()); eastMax = std::max(eastMax, p.x());
      northMin = std::min(northMin, p.y()); northMax = std::max(northMax, p.y());
      auto *g = map->addGraph();
      g->setName(label);
      g->setData(QVector<double>{p.x()}, QVector<double>{p.y()});
      g->setLineStyle(QCPGraph::lsNone);
      auto style = QCPScatterStyle(QCPScatterStyle::ssDisc, on ? color : QColor(Qt::gray), on ? 8 : 5);
      if(station.marker().custom()) {
        style = StationMarkers::scatter(station.marker());
        if(on) style.setPen(QPen(color, 2.));
      }
      g->setScatterStyle(style);
    }
    if (!on)
      continue;
    ++visible;
    // All checked channels use this station's period order. Sort once so
    // values, gaps and error bars stay aligned for every component.
    const auto &hz = station.frequencies();
    std::vector<unsigned> order;
    for(unsigned f = 0; f < hz.size(); ++f)
      if(std::isfinite(hz[f]) && hz[f] > 0.) order.push_back(f);
    std::sort(order.begin(), order.end(), [&](unsigned a, unsigned b) { return hz[a] > hz[b]; });
    QVector<double> periods;
    for(auto f : order) periods << 1./hz[f];
    for(unsigned c = 0; c < choices.size(); ++c) {
      if(!choices[c].selected()) continue;
      const auto style = ComponentChecks::styleFor(choices[c].type);
      const RealDataType types[] = {mode == 0 ? rho[c] : mode == 1 ? tipReal[c] : pt[c],
                                    mode == 0 ? phase[c] : mode == 1 ? tipImag[c] : pt[c]};
      for(int axis = 0; axis < (mode == 2 ? 1 : 2); ++axis) {
        auto *plot = axis ? second : first;
        auto *graph = plot->addGraph();
        graph->setName(label);
        graph->setPen(QPen(color, 1.2, style.line));
        graph->setScatterStyle(QCPScatterStyle(style.marker, 5.));
        QVector<double> values, errorsAtPeriods;
        for(auto f : order) {
          double value = NAN, error = NAN;
          const bool valid = station.scalar_value(types[axis], f, value, error) && !(mode == 0 && axis == 0 && value <= 0.);
          values << (valid ? value : NAN);
          errorsAtPeriods << (valid && std::isfinite(error) && error >= 0. ? error : NAN);
          samples += valid;
        }
        graph->setData(periods, values, true);
        if(errors->isChecked()) {
          auto *bars = new QCPErrorBars(plot->xAxis, plot->yAxis);
          bars->setDataPlottable(graph);
          bars->setData(errorsAtPeriods);
          bars->setPen(QPen(color));
        }
      }
    }
  }
  for (auto *plot : {map, first, second}) {
    if (!plot) continue;
    if (plot->graphCount()) {
      if(plot==map) {
        const double span=std::max({eastMax-eastMin,northMax-northMin,coordinates.utm?100.:.01});
        plot->xAxis->setRange((eastMin+eastMax)/2.,eastMax>eastMin?eastMax-eastMin:span,Qt::AlignCenter);
        plot->yAxis->setRange((northMin+northMax)/2.,northMax>northMin?northMax-northMin:span,Qt::AlignCenter);
      } else {
        // Stable fallback ranges for a single finite value; repeated redraws must not grow them.
        plot->xAxis->setRange(.1,10.);
        plot->yAxis->setRange(plot->yAxis->scaleType()==QCPAxis::stLogarithmic?.1:-1.,
                             plot->yAxis->scaleType()==QCPAxis::stLogarithmic?10.:1.);
        plot->rescaleAxes();
      }
      if(keepPeriods && plot != map) plot->xAxis->setRange(plot == first ? firstRange : secondRange);
      else plot->xAxis->scaleRange(1.1);
      plot->yAxis->scaleRange(1.1);
    }
    plot->replot();
  }
  const auto shown = std::count_if(choices.begin(), choices.end(), [](const auto &item) { return item.selected(); });
  status->setText(shown ? tr("%1 checked stations · %2 visible scalar samples").arg(visible).arg(samples)
                        : tr("Select a component above the plots."));
  highlightStation();
  updateSharedMap();
}
