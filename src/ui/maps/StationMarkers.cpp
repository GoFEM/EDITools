#include "ui/maps/StationMarkers.h"
#include <algorithm>
#include <cmath>

namespace StationMarkers {
using Shape = StationMarker::Shape;

QString shapeName(Shape shape)
{
  switch(shape) {
    case Shape::Circle: return QObject::tr("Circle");
    case Shape::Square: return QObject::tr("Square");
    case Shape::Triangle: return QObject::tr("Triangle");
    case Shape::Diamond: return QObject::tr("Diamond");
    case Shape::InvertedTriangle: return QObject::tr("Inverted triangle");
    case Shape::Star: return QObject::tr("Star");
    default: return QObject::tr("Default");
  }
}

QString name(const StationMarker &marker)
{
  if(!marker.custom()) return QObject::tr("Stations");
  if(!marker.label.empty()) return QString::fromStdString(marker.label);
  return shapeName(marker.shape) + " " + QColor::fromRgb(marker.rgb).name().toUpper();
}

QCPScatterStyle scatter(const StationMarker &marker)
{
  if(!marker.custom()) return QCPScatterStyle(QCPScatterStyle::ssDisc, Qt::black, 5);
  const QColor color = QColor::fromRgb(marker.rgb);
  QPen border(color.lightnessF() > .72 ? QColor("#475569") : QColor(Qt::white), .8);
  border.setCosmetic(true);
  auto shape = QCPScatterStyle::ssCircle;
  switch(marker.shape) {
    case Shape::Square: shape = QCPScatterStyle::ssSquare; break;
    case Shape::Triangle: shape = QCPScatterStyle::ssTriangle; break;
    case Shape::Diamond: shape = QCPScatterStyle::ssDiamond; break;
    case Shape::InvertedTriangle: shape = QCPScatterStyle::ssTriangleInverted; break;
    case Shape::Star: {
      // QCustomPlot's built-in star consists of open strokes. Use a filled
      // five-point star so the same shape can carry quantitative map colors.
      QPainterPath path;
      for(int i = 0; i < 10; ++i) {
        const double radius = i % 2 ? 1.5 : 3.2;
        const double angle = i * std::acos(-1.) / 5.;
        QPointF p(radius * std::sin(angle), -radius * std::cos(angle));
        if(i) path.lineTo(p); else path.moveTo(p);
      }
      path.closeSubpath();
      border.setJoinStyle(Qt::RoundJoin);
      return QCPScatterStyle(path, border, color, marker.size);
    }
    default: break;
  }
  return QCPScatterStyle(shape, border, color, marker.size);
}

QCPScatterStyle quantitative(const StationMarker &marker, const QColor &fill)
{
  auto symbol = scatter(marker);
  symbol.setBrush(fill);
  symbol.setPen(QPen(QColor::fromRgb(marker.rgb), 1.8, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
  symbol.setSize(std::max(marker.size, 10));
  return symbol;
}

QCPScatterStyle selection(int largestSize, const QColor &color)
{
  // Leave the symbol visible even when the entire subset is selected.
  return QCPScatterStyle(QCPScatterStyle::ssCircle, QPen(color, 1.7), Qt::NoBrush,
                         std::max(13., largestSize * 1.42 + 3.));
}

QIcon icon(const StationMarker &marker)
{
  QPixmap pixmap(40, 40);
  pixmap.setDevicePixelRatio(2);
  pixmap.fill(Qt::transparent);
  QCPPainter painter(&pixmap);
  painter.setAntialiasing(true);
  auto symbol = scatter(marker);
  symbol.setSize(marker.custom() ? 15 : 8);
  symbol.applyTo(&painter, QPen(Qt::black));
  symbol.drawShape(&painter, 10., 10.);
  painter.end();
  QIcon result(pixmap);
  result.addPixmap(pixmap, QIcon::Selected);
  return result;
}

QList<QCPGraph *> draw(QCustomPlot *plot, const Groups &groups, bool legend)
{
  QList<QCPGraph *> graphs;
  for(const auto &[marker, points] : groups) {
    if(points.isEmpty()) continue;
    auto *graph = plot->addGraph();
    graph->setObjectName("stationMarkerGroup");
    graph->setName(QFontMetrics(plot->legend->font()).elidedText(name(marker), Qt::ElideRight, 160));
    graph->setLineStyle(QCPGraph::lsNone);
    graph->setSelectable(QCP::stNone);
    graph->setScatterStyle(scatter(marker));
    graph->setAdaptiveSampling(false);
    QVector<double> x, y;
    x.reserve(points.size()); y.reserve(points.size());
    for(const auto &point : points) { x.append(point.x()); y.append(point.y()); }
    graph->setData(x, y);
    if(!legend || graphs.size() >= 6) graph->removeFromLegend();
    graphs.append(graph);
  }
  // Keep the map usable when stations have many individual styles. All
  // groups remain visible on the map and identified in the station list.
  if(legend && graphs.size() > 6) {
    auto *more = plot->addGraph();
    more->setLineStyle(QCPGraph::lsNone);
    more->setSelectable(QCP::stNone);
    more->setName(QObject::tr("+%1 more").arg(graphs.size() - 6));
    graphs.append(more);
  }
  return graphs;
}
}
