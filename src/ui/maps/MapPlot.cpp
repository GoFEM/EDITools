/*
 * The EDI Tools application.
 *
 * Copyright (C) 2024 Alexander Grayver
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#include "ui/maps/MapPlot.h"
#include "ui/maps/StationMarkers.h"
#include "core/MTSurveyData.h"
#include <algorithm>
#include <cmath>

MapPlot::MapPlot(QCustomPlot *plot) : m_plot(plot), m_iconSize(plot->legend->iconSize())
{
  m_plot->xAxis->setLabel("Longitude");
  m_plot->yAxis->setLabel("Latitude");

  QCPGraph* graph = m_plot->addGraph();
  graph->setName("Stations");
  graph->setLineStyle(QCPGraph::lsNone);
  graph->setScatterStyle(QCPScatterStyle(QCPScatterStyle::ssDisc, Qt::black, 5));
  graph->setSelectable(QCP::stSingleData);
  graph->setSelectionDecorator(nullptr);
  graph->setAdaptiveSampling(false);

  graph = m_plot->addGraph();
  graph->setName("Selected");
  graph->setSelectable(QCP::stNone);
  graph->setLineStyle(QCPGraph::lsNone);
  graph->setScatterStyle(QCPScatterStyle(QCPScatterStyle::ssDisc, Qt::red, 7));
  graph->setLayer("axes");
  graph->setAdaptiveSampling(false);

  m_plot->setNoAntialiasingOnDrag(true);
  m_plot->setInteractions(QCP::iRangeDrag | QCP::iRangeZoom | QCP::iSelectPlottables);

  m_plot->legend->setVisible(true);
  m_plot->legend->setBrush(QBrush(QColor(255,255,255,100)));
  m_plot->axisRect()->insetLayout()->setInsetAlignment(0, Qt::AlignLeft|Qt::AlignTop);
}

namespace {
void plotPositions(QCPGraph *graph, const std::vector<std::array<double, 3>> &locations)
{
  QVector<double> x, y;
  x.reserve(locations.size());
  y.reserve(locations.size());
  for(const auto &point : locations) {
    if(!std::isfinite(point[0]) || !std::isfinite(point[1])) continue;
    x.append(point[1]);
    y.append(point[0]);
  }
  graph->setData(x, y);
}
}

void MapPlot::set_data(const std::vector<std::array<double, 3>> &locations,
                       const MTSurveyData &survey)
{
  m_locations = locations;
  m_names = survey.get_stations_names();
  // Keep the link between graph indices and names through missing positions,
  // ties in the horizontal coordinate, projection and table sorting.
  m_pointIndices.clear();
  for(unsigned i = 0; i < locations.size() && i < m_names.size(); ++i)
    if(std::isfinite(locations[i][0]) && std::isfinite(locations[i][1])) m_pointIndices.push_back(i);
  std::stable_sort(m_pointIndices.begin(), m_pointIndices.end(),
                   [&](unsigned a, unsigned b) { return locations[a][1] < locations[b][1]; });
  QVector<double> x, y;
  for(auto i : m_pointIndices) { x.append(locations[i][1]); y.append(locations[i][0]); }
  m_plot->graph(0)->setSelection(QCPDataSelection());
  m_plot->graph(0)->setData(x, y, true);
  double x0 = INFINITY, x1 = -INFINITY, y0 = INFINITY, y1 = -INFINITY;
  for(const auto &point : *m_plot->graph(0)->data()) {
    x0 = std::min(x0, point.key); x1 = std::max(x1, point.key);
    y0 = std::min(y0, point.value); y1 = std::max(y1, point.value);
  }
  if(std::isfinite(x0)) {
    const double span = std::max({x1 - x0, y1 - y0, m_utm ? 100. : .01});
    const double width = std::max(x1 - x0, span * .1), height = std::max(y1 - y0, span * .1);
    m_plot->xAxis->setRange((x0 + x1) / 2., width * 1.16, Qt::AlignCenter);
    m_plot->yAxis->setRange((y0 + y1) / 2., height * 1.16, Qt::AlignCenter);
  }
  set_markers(survey);
}

void MapPlot::set_markers(const MTSurveyData &survey)
{
  for(auto *graph : m_markerGraphs) m_plot->removeGraph(graph);
  m_markerGraphs.clear();
  auto *stations = m_plot->graph(0);
  auto *selected = m_plot->graph(1);
  selected->removeFromLegend();
  StationMarkers::Groups groups;
  int largest = 0;
  for(auto i : m_pointIndices) {
    const auto &marker = survey.get_station_data(m_names[i]).marker();
    groups[marker].append(QPointF(m_locations[i][1], m_locations[i][0]));
    if(marker.custom()) largest = std::max(largest, marker.size);
  }
  if(largest) {
    // Keep a single selectable graph for nearest-point picking across groups.
    // The non-selectable graphs draw the symbols and provide the legend.
    stations->setScatterStyle(QCPScatterStyle(QCPScatterStyle::ssCircle, QPen(Qt::NoPen), Qt::NoBrush, 5));
    stations->removeFromLegend();
    m_markerGraphs = StationMarkers::draw(m_plot, groups);
    selected->setScatterStyle(StationMarkers::selection(largest));
  } else {
    stations->setScatterStyle(StationMarkers::scatter({}));
    stations->addToLegend();
    selected->setScatterStyle(QCPScatterStyle(QCPScatterStyle::ssDisc, Qt::red, 7));
  }
  const int icon = int(std::ceil(selected->scatterStyle().size())) + 4;
  m_plot->legend->setIconSize(m_iconSize.expandedTo(QSize(icon, icon)));
  selected->addToLegend();
  m_labelOffset = std::max(6, largest / 2 + 3);
  update_station_labels();
  m_plot->replot();
}

void MapPlot::set_selected_points(const std::vector<std::array<double, 3>> &locations)
{
  plotPositions(m_plot->graph(1), locations);
  m_plot->replot();
}

void MapPlot::set_station_names_visible(bool on)
{
  m_stationNamesVisible = on;
  update_station_labels();
  m_plot->replot();
}

void MapPlot::set_coordinate_labels(bool utm, bool centered)
{
  m_utm = utm;
  m_plot->xAxis->setLabel(utm ? (centered ? "East offset (m)" : "UTM easting (m)") : "Longitude");
  m_plot->yAxis->setLabel(utm ? (centered ? "North offset (m)" : "UTM northing (m)") : "Latitude");
}

std::string MapPlot::station_name(unsigned idx) const
{
  return idx < m_pointIndices.size() ? m_names[m_pointIndices[idx]] : std::string{};
}

void MapPlot::update_station_labels()
{
  for(auto *label: m_stationLabels)
    m_plot->removeItem(label);
  m_stationLabels.clear();

  if(!m_stationNamesVisible || m_names.size() != m_locations.size())
    return;

  QFont labelFont = m_plot->font();
  labelFont.setPointSize(8);
  labelFont.setWeight(QFont::Light);

  for(unsigned i = 0; i < m_locations.size(); ++i)
  {
    if(!std::isfinite(m_locations[i][0]) || !std::isfinite(m_locations[i][1])) continue;
    QCPItemText *label = new QCPItemText(m_plot);
    label->setSelectable(false);
    label->setClipToAxisRect(true);
    label->setClipAxisRect(m_plot->axisRect());
    label->setLayer("grid");
    label->setPositionAlignment(Qt::AlignLeft | Qt::AlignVCenter);
    label->position->setType(QCPItemPosition::ptPlotCoords);
    label->position->setCoords(m_locations[i][1], m_locations[i][0]);
    label->setPadding(QMargins(m_labelOffset, 0, 0, 0));
    label->setText(QString::fromStdString(m_names[i]));
    label->setFont(labelFont);
    label->setColor(QColor(40, 40, 40));
    m_stationLabels.push_back(label);
  }
}
