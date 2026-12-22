#pragma once

#include "core/StationMarker.h"
#include "qcustomplot.h"
#include <map>

namespace StationMarkers {
QString shapeName(StationMarker::Shape shape);
QString name(const StationMarker &marker);
QIcon icon(const StationMarker &marker);
QCPScatterStyle scatter(const StationMarker &marker);
QCPScatterStyle quantitative(const StationMarker &marker, const QColor &fill);
QCPScatterStyle selection(int largestSize, const QColor &color = Qt::red);

// A single graph per distinct marker, independent of station count.
using Groups = std::map<StationMarker, QVector<QPointF>>;
QList<QCPGraph *> draw(QCustomPlot *plot, const Groups &groups, bool legend = true);
}
