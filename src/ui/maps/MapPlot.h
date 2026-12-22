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

#ifndef MAP_PLOT_H
#define MAP_PLOT_H

#include "qcustomplot.h"

#include <array>
#include <vector>
#include <string>

class MTSurveyData;

class MapPlot
{
public:
  explicit MapPlot(QCustomPlot *plot);

  void set_data(const std::vector<std::array<double, 3>> &locations,
                const MTSurveyData &survey);
  void set_markers(const MTSurveyData &survey);
  const auto &locations() const { return m_locations; }
  void set_selected_points(const std::vector<std::array<double, 3>> &locations);
  void set_station_names_visible(bool on);
  void set_coordinate_labels(bool utm, bool centered);
  std::string station_name(unsigned idx) const;

private:
  void update_station_labels();

  QCustomPlot *m_plot;
  const QSize m_iconSize;
  std::vector<std::array<double, 3>> m_locations;
  std::vector<std::string> m_names;
  std::vector<unsigned> m_pointIndices;
  QList<QCPGraph *> m_markerGraphs;
  int m_labelOffset = 6;
  std::vector<QCPItemText*> m_stationLabels;
  bool m_stationNamesVisible = false;
  bool m_utm = false;
};

#endif // MAP_PLOT_H
