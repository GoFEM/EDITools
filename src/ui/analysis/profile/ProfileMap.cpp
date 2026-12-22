#include "ui/analysis/profile/ProfileWindowImpl.h"
#include "ui/maps/MapBackground.h"
#include "ui/maps/StationMarkers.h"
#include <QCheckBox>
#include <QDoubleSpinBox>
#include <QLabel>
#include <QMenu>
#include <QSignalBlocker>
#include <QVBoxLayout>
#include <algorithm>
#include <cmath>
#include <set>

class ProfileWindow::Impl::CorridorMap::Corridor : public QCPLayerable {
public:
  explicit Corridor(QCustomPlot *p) : QCPLayerable(p) { setLayer("main"); }
  std::vector<Point> line;
  double distance = 0.;

protected:
  QRect clipRect() const override { return mParentPlot->axisRect()->rect(); }
  void applyDefaultAntialiasingHint(QCPPainter *p) const override { p->setAntialiasing(true); }
  void draw(QCPPainter *p) override {
    if (line.size() < 2)
      return;
    QPainterPath path;
    for (unsigned i = 0; i < line.size(); ++i) {
      const QPointF point(mParentPlot->xAxis->coordToPixel(line[i][0]),
                          mParentPlot->yAxis->coordToPixel(line[i][1]));
      if (i)
        path.lineTo(point);
      else
        path.moveTo(point);
    }
    const double pixels =
        std::abs(mParentPlot->xAxis->coordToPixel(distance) - mParentPlot->xAxis->coordToPixel(0.));
    p->setBrush(Qt::NoBrush);
    p->setPen(QPen(QColor(37, 99, 235, 35), 2 * pixels, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
    p->drawPath(path);
  }
};
// Overlay only: it never owns or clears survey-map graphs, labels or backgrounds.
class ProfileWindow::Impl::SharedProfileOverlay : public QCPLayerable {
public:
  explicit SharedProfileOverlay(QCustomPlot *map) : QCPLayerable(map) {
    setObjectName("profileMapOverlay");
    setLayer("overlay");
    setVisible(false);
  }
  QPolygonF line, stations, highlighted;
  int largestMarker = 0;
  QList<QPolygonF> corridor;

protected:
  QRect clipRect() const override { return mParentPlot->axisRect()->rect(); }
  void applyDefaultAntialiasingHint(QCPPainter *p) const override { p->setAntialiasing(true); }
  QPolygonF pixels(const QPolygonF &points) const {
    QPolygonF result;
    for (const auto &point : points)
      result << QPointF(mParentPlot->xAxis->coordToPixel(point.x()),
                        mParentPlot->yAxis->coordToPixel(point.y()));
    return result;
  }
  void draw(QCPPainter *p) override {
    QPainterPath area;
    area.setFillRule(Qt::WindingFill);
    for (const auto &polygon : corridor)
      area.addPolygon(pixels(polygon));
    p->setPen(Qt::NoPen);
    p->setBrush(QColor(37, 99, 235, 35));
    p->drawPath(area);
    p->setPen(QPen(QColor("#c2410c"), largestMarker ? 1.7 : 1.));
    p->setBrush(largestMarker ? QBrush(Qt::NoBrush) : QBrush(QColor("#c2410c")));
    const double radius = largestMarker ? .71 * largestMarker + 2. : 3.5;
    for (const auto &point : pixels(stations))
      p->drawEllipse(point, radius, radius);
    p->setPen(QPen(QColor("#2563eb"), 1.5));
    p->setBrush(Qt::NoBrush);
    const auto points = pixels(line);
    p->drawPolyline(points);
    for (const auto &point : points)
      p->drawEllipse(point, 4., 4.);
    p->setPen(QPen(QColor("#d81b60"), 2.));
    p->setBrush(largestMarker ? QBrush(Qt::NoBrush) : QBrush(Qt::white));
    for (const auto &point : pixels(highlighted))
      p->drawEllipse(point, radius + 2.5, radius + 2.5);
  }
};

ProfileWindow::Impl::CorridorMap::CorridorMap(QWidget *parent) : QCustomPlot(parent) {
  setMinimumSize(320, 260);
  background = new MapBackground(this);
  corridor = new Corridor(this);
  for (int i = 0; i < 3; ++i) {
    auto *g = addGraph();
    g->setLineStyle(QCPGraph::lsNone);
    g->setSelectable(QCP::stNone);
    g->setScatterStyle(QCPScatterStyle(i == 2 ? QCPScatterStyle::ssCircle : QCPScatterStyle::ssDisc,
                                       QColor(i == 1   ? "#c2410c"
                                              : i == 2 ? "#2563eb"
                                                       : "#808080"),
                                       i == 0 ? 4 : 7));
  }
  line = new QCPCurve(xAxis, yAxis);
  line->setPen(QPen(QColor("#2563eb"), 1.4));
  line->setSelectable(QCP::stNone);
  line->removeFromLegend();
  auto *highlighted = addGraph();
  highlighted->setObjectName("profileHighlightedStation");
  highlighted->setLineStyle(QCPGraph::lsNone);
  highlighted->setSelectable(QCP::stNone);
  highlighted->setScatterStyle(
      QCPScatterStyle(QCPScatterStyle::ssCircle, QPen(QColor("#d81b60"), 2.), QBrush(Qt::white), 12));
  highlighted->setLayer("overlay");
  xAxis->setLabel(tr("Easting (km)"));
  yAxis->setLabel(tr("Northing (km)"));
  setInteractions(QCP::iRangeZoom);
  setCursor(Qt::CrossCursor);
  QObject::connect(this, &QCustomPlot::afterLayout, this, [this] {
    const double width = axisRect()->width(), height = axisRect()->height();
    if (width <= 0 || height <= 0)
      return;
    if (xAxis->range().size() / width > yAxis->range().size() / height)
      yAxis->setScaleRatio(xAxis);
    else
      xAxis->setScaleRatio(yAxis);
  });
}

void ProfileWindow::Impl::CorridorMap::refresh(const Impl &profile) {
  background->setLayers(profile.mapLayers);
  background->setCoordinates(profile.coordinates, .001);
  background->setTopography(profile.survey ? profile.survey->topography() : Topography::State{});
  corridor->line = profile.vertices;
  corridor->distance = profile.distance->value();
  QVector<double> x, y, sx, sy, vx, vy, order, hx, hy;
  std::set<std::string> selected;
  for (const auto &s : profile.offsets)
    selected.insert(s.name);
  clearItems();
  for(auto *g : markerGraphs) removeGraph(g);
  StationMarkers::Groups groups;
  int largest = 0;
  for (const auto &s : profile.stations) {
    const auto &marker = profile.survey->get_station_data(s.name).marker();
    if(marker.custom()) {
      groups[marker].append(QPointF(s.position[0], s.position[1]));
      largest = std::max(largest, marker.size);
    } else {
      x.push_back(s.position[0]);
      y.push_back(s.position[1]);
    }
    if (selected.count(s.name)) {
      sx.push_back(s.position[0]);
      sy.push_back(s.position[1]);
    }
    const bool highlighted = QString::fromStdString(s.name) == profile.selectedStation;
    if (highlighted) {
      hx.push_back(s.position[0]);
      hy.push_back(s.position[1]);
    }
    if ((profile.names && profile.names->isChecked()) || highlighted) {
      auto *label = new QCPItemText(this);
      label->setText(QString::fromStdString(s.name));
      label->position->setCoords(s.position[0], s.position[1]);
      label->setPositionAlignment(Qt::AlignLeft | Qt::AlignBottom);
      label->setFont(QFont(profile.owner->font().family(), 8));
      label->setSelectable(false);
      if (highlighted)
        label->setColor(QColor("#d81b60"));
    }
  }
  for (unsigned i = 0; i < profile.vertices.size(); ++i) {
    vx.push_back(profile.vertices[i][0]);
    vy.push_back(profile.vertices[i][1]);
    order.push_back(i);
  }
  graph(0)->setData(x, y);
  graph(1)->setData(sx, sy);
  graph(2)->setData(vx, vy);
  graph(3)->setData(hx, hy);
  markerGraphs = StationMarkers::draw(this, groups, false);
  graph(1)->setScatterStyle(largest ? StationMarkers::selection(largest, QColor("#c2410c")) :
    QCPScatterStyle(QCPScatterStyle::ssDisc, QColor("#c2410c"), 7));
  graph(3)->setScatterStyle(QCPScatterStyle(QCPScatterStyle::ssCircle, QPen(QColor("#d81b60"), 2.),
    largest ? QBrush(Qt::NoBrush) : QBrush(Qt::white), largest ? 1.42 * largest + 8. : 12.));
  line->setData(order, vx, vy);
  replot();
}

void ProfileWindow::Impl::CorridorMap::fit(const std::vector<ProfileAnalysis::Station> &stations) {
  if (stations.empty()) {
    xAxis->setRange(-1, 1);
    yAxis->setRange(-1, 1);
  } else {
    double x0 = INFINITY, x1 = -INFINITY, y0 = INFINITY, y1 = -INFINITY;
    for (const auto &s : stations) {
      x0 = std::min(x0, s.position[0]);
      x1 = std::max(x1, s.position[0]);
      y0 = std::min(y0, s.position[1]);
      y1 = std::max(y1, s.position[1]);
    }
    const double margin = std::max(.1, .08 * std::max(x1 - x0, y1 - y0));
    xAxis->setRange(x0 - margin, x1 + margin);
    yAxis->setRange(y0 - margin, y1 + margin);
  }
  replot();
}

void ProfileWindow::Impl::setupMap(QVBoxLayout *layout) {
  mapLayers = MapBackground::availableLayers();
  if (sharedMap) {
    sharedOverlay = new SharedProfileOverlay(sharedMap);
  } else {
    map = new CorridorMap(owner);
    map->setObjectName("profileMap");
    layout->addWidget(map, 3);
    names = new QCheckBox(tr("Station names"), owner);
    names->setObjectName("profileNames");
    auto *layers = MapBackground::button(owner, mapLayers, [this](int value) {
      mapLayers = value;
      map->background->setLayers(value);
      map->replot();
    });
    owner->addToolGroup(tr("Profile tools"), tr("Map"), {names, layers});
    QObject::connect(names, &QCheckBox::toggled, owner, [this] { updateMap(); });
  }
  QObject::connect(drawing, &QCheckBox::toggled, owner, [this] { configureMap(); });
  auto *canvas = sharedMap ? sharedMap.data() : static_cast<QCustomPlot *>(map);
  QObject::connect(canvas, &QCustomPlot::mousePress, owner, [this](QMouseEvent *e) {
    if (!sharedMap || sharedInteraction.active())
      press = e->position().toPoint();
  });
  QObject::connect(canvas, &QCustomPlot::mouseRelease, owner, [this, canvas](QMouseEvent *e) {
    if ((sharedMap && !sharedInteraction.active()) || !drawing->isChecked() ||
        !canvas->axisRect()->rect().contains(e->position().toPoint()))
      return;
    if (e->button() == Qt::RightButton) {
      drawing->setChecked(false);
      return;
    }
    if (e->button() != Qt::LeftButton || (e->position().toPoint() - press).manhattanLength() > 4)
      return;
    Point point{
        {canvas->xAxis->pixelToCoord(e->position().x()), canvas->yAxis->pixelToCoord(e->position().y())}};
    if (sharedMap) {
      try {
        const auto p = coordinates.transform(sharedCoordinates.inverse({{point[1], point[0], 0.}})).front();
        point = {{p[1] / 1000., p[0] / 1000.}};
      } catch (const std::exception &error) {
        status->setText(tr("Cannot project profile vertex: %1").arg(error.what()));
        return;
      }
    }
    if (vertices.empty() || std::hypot(point[0] - vertices.back()[0], point[1] - vertices.back()[1]) > 1e-6) {
      vertices.push_back(point);
      select();
    }
  });
}

ProfileWindow::Impl::~Impl() {
  deactivateSharedMap();
  delete sharedOverlay.data();
}
void ProfileWindow::Impl::deactivateSharedMap() {
  if (sharedOverlay)
    sharedOverlay->setVisible(false);
  sharedInteraction.deactivate();
}

void ProfileWindow::Impl::configureMap() {
  if (map) {
    map->setInteraction(QCP::iRangeDrag, !drawing->isChecked());
    map->setCursor(drawing->isChecked() ? Qt::CrossCursor : Qt::ArrowCursor);
    return;
  }
  if (drawing->isChecked()) {
    const QCursor cursor(Qt::CrossCursor);
    sharedInteraction.configure(QCP::iRangeDrag | QCP::iSelectPlottables, &cursor);
  } else
    sharedInteraction.configure();
}
QPolygonF ProfileWindow::Impl::toSharedMap(const std::vector<Point> &points) const {
  std::vector<std::array<double, 3>> projected;
  for (const auto &p : points)
    projected.push_back({{p[1] * 1000., p[0] * 1000., 0.}});
  QPolygonF result;
  for (const auto &p : sharedCoordinates.transform(coordinates.inverse(projected)))
    result << QPointF(p[1], p[0]);
  return result;
}
void ProfileWindow::Impl::updateSharedMap() {
  if (!sharedInteraction.active() || !sharedMap || !sharedOverlay)
    return;
  try {
    sharedOverlay->line = toSharedMap(vertices);
    sharedOverlay->corridor.clear();
    const double radius = distance->value(), pi = std::acos(-1.);
    for (unsigned i = 1; i < vertices.size() && radius > 0.; ++i) {
      const auto a = vertices[i - 1], b = vertices[i];
      const double angle = std::atan2(b[1] - a[1], b[0] - a[0]);
      std::vector<Point> polygon;
      for (int end = 0; end < 2; ++end)
        for (int step = 0; step <= 24; ++step) {
          const auto center = end ? a : b;
          const double t = angle - pi / 2. + end * pi + step * pi / 24.;
          polygon.push_back({{center[0] + radius * std::cos(t), center[1] + radius * std::sin(t)}});
        }
      sharedOverlay->corridor << toSharedMap(polygon);
    }
    std::vector<Point> selected, highlighted;

    std::set<std::string> included;
    for (const auto &s : offsets)
      included.insert(s.name);
    sharedOverlay->largestMarker = 0;
    for (const auto &station : stations) {
      const auto &marker = survey->get_station_data(station.name).marker();
      if (marker.custom()) sharedOverlay->largestMarker = std::max(sharedOverlay->largestMarker, marker.size);
      if (included.count(station.name))
        selected.push_back(station.position);
      if (QString::fromStdString(station.name) == selectedStation)
        highlighted.push_back(station.position);
    }
    sharedOverlay->stations = toSharedMap(selected);
    sharedOverlay->highlighted = toSharedMap(highlighted);
    sharedOverlay->setProperty("vertexCount", int(vertices.size()));
    sharedOverlay->setVisible(true);
  } catch (const std::exception &e) {
    sharedOverlay->setVisible(false);
    status->setText(tr("Cannot display profile on the survey map: %1").arg(e.what()));
  }
  sharedMap->replot(QCustomPlot::rpQueuedReplot);
}

void ProfileWindow::Impl::updateMap() {
  if (map)
    map->refresh(*this);
  else
    updateSharedMap();
}

void ProfileWindow::Impl::fitMap() {
  if (map)
    map->fit(stations);
  if (sharedInteraction.active() && sharedMap) {
    std::vector<Point> points = vertices;
    for (const auto &station : stations)
      points.push_back(station.position);

    if (points.empty())
      return;
    try {
      const auto bounds = toSharedMap(points).boundingRect();
      const double margin =
          std::max(sharedCoordinates.utm ? 100. : .001, .08 * std::max(bounds.width(), bounds.height()));
      sharedMap->xAxis->setRange(bounds.left() - margin, bounds.right() + margin);
      sharedMap->yAxis->setRange(bounds.top() - margin, bounds.bottom() + margin);
      sharedMap->replot();

    } catch (const std::exception &error) {
      status->setText(tr("Cannot fit profile on the survey map: %1").arg(error.what()));
    }
  }
}
void ProfileWindow::setSharedMapActive(bool active, const SurveyCoordinates &coordinates) {
  auto &s = *impl;
  if (!active) {
    s.deactivateSharedMap();
    return;
  }
  if (!s.sharedInteraction.activate())
    return;
  s.sharedCoordinates = coordinates;
  s.configureMap();
  s.updateSharedMap();
}

void ProfileWindow::setMapLayers(int layers) {
  impl->mapLayers = layers;
  if (!impl->map)
    return;
  impl->map->background->setLayers(layers);
  for (auto *action : control<QToolButton>("mapLayers")->menu()->actions())
    if (action->isCheckable() && action->data().isValid()) {
      QSignalBlocker block(action);
      action->setChecked(layers & action->data().toInt());
    }
  impl->map->replot();
}
