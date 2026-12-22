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

#include "core/MTSurveyData.h"

#include "core/EDIFileReader.h"

#include <fstream>
#include <cmath>
#include <limits>

MTSurveyData::MTSurveyData(const std::string &survey_name):
  m_survey_name(survey_name)
{}

std::string MTSurveyData::get_survey_name() const
{
  return m_survey_name;
}

void MTSurveyData::restore(const MTSurveyData &state)
{
  MTSurveyData replacement(state);
  for(auto it=m_stations_data.begin(); it!=m_stations_data.end();)
    if(!replacement.is_station_present(it->first)) it=m_stations_data.erase(it);
    else ++it;
  for(auto &entry:replacement.m_stations_data)
    m_stations_data[entry.first]=std::move(entry.second);
  replacement.m_stations_data.swap(m_stations_data);
  *this=std::move(replacement);
}

bool MTSurveyData::is_station_present(const std::string &name) const
{
  return m_stations_data.count(name) != 0;
}

void MTSurveyData::set_station_markers(const std::set<std::string> &names, const StationMarker &marker,
                                      bool include_import_source)
{
  for(const auto &name : names) get_station_data(name).set_marker(marker);
  // An interpolated import creates both grids together. Keep the new stations
  // identifiable in Open source, leaving earlier project snapshots untouched.
  if(include_import_source && m_resampling_source) {
    if(m_resampling_source.use_count() > 1)
      m_resampling_source = std::make_shared<MTSurveyData>(*m_resampling_source);
    m_resampling_source->set_station_markers(names, marker);
  }
}

std::vector<std::string> MTSurveyData::load_from_edi(const std::vector<std::string> &file_list)
{
  std::vector<std::string> duplicates;

  for(auto& file: file_list)
  {
    EDIFileReader edi_file_reader(file);
    const MTStationData &data = edi_file_reader.get_mt_data();

    if(!m_stations_data.emplace(data.name(), data).second)
      duplicates.push_back(data.name() + " (" + file + ")");
  }

  return duplicates;
}

void MTSurveyData::load_responses(const std::string &file_path, MTResponseData::Format format)
{
  std::ifstream input(file_path);
  if(!input.is_open()) throw std::runtime_error("Cannot open file " + file_path);
  auto rows = MTResponseData::read(input, format);
  auto stations = MTResponseData::stations(rows);
  m_stations_data = std::move(stations);
  m_response_observations = std::move(rows);
  m_survey_name = file_path;
  m_coordinates = SurveyCoordinates{};
  m_topography = {};
  m_resampling_info = {};
  m_resampling_source.reset();
}

void MTSurveyData::load_from_gofem(const std::string &file_path)
{
  load_responses(file_path, MTResponseData::Format::GoFEM);
}

void MTSurveyData::load_from_native_responses(const std::string &file_path)
{
  load_responses(file_path, MTResponseData::Format::Native);
}

void MTSurveyData::restore_response_errors()
{
  // Versions 2–4 retained the original scalar rows alongside station arrays
  // with only one error per complex pair. Leave edited grids and values alone.
  for(auto &entry: MTResponseData::stations(m_response_observations)) {
    auto it = m_stations_data.find(entry.first);
    if(it == m_stations_data.end()) continue;
    auto &data = it->second;
    auto &raw = entry.second;
    if(data.freqs != raw.freqs) continue;
    if(data.error_floor != 0.) raw.set_error_floor(data.error_floor);
    data.Z_err = std::move(raw.Z_err);
    data.Z_imag_err = std::move(raw.Z_imag_err);
    data.T_err = std::move(raw.T_err);
    data.T_imag_err = std::move(raw.T_imag_err);
    data.set_error_floor(data.error_floor);
    data.Rho_err = std::move(raw.Rho_err);
    data.Phs_err = std::move(raw.Phs_err);
    data.PT_err = std::move(raw.PT_err);
  }
}

std::vector<std::string> MTSurveyData::get_stations_names() const
{
  std::vector<std::string> names;
  for(const auto &station: m_stations_data)
    names.push_back(station.first);

  return names;
}

MTStationData &MTSurveyData::get_station_data(const std::string &name)
{
  auto it = m_stations_data.find(name);
  if(it == m_stations_data.end())
    throw std::runtime_error("Station " + name + " not found");

  return it->second;
}

const MTStationData &MTSurveyData::get_station_data(const std::string &name) const
{
  const auto it = m_stations_data.find(name);
  if(it == m_stations_data.end()) throw std::runtime_error("Station " + name + " not found");
  return it->second;
}

std::vector<std::array<double, 3>> MTSurveyData::get_stations_locations() const
{
  return m_coordinates.transform(geographic_locations());
}

std::vector<std::array<double, 3>> MTSurveyData::geographic_locations() const
{
  std::vector<std::array<double, 3>> locations;

  for(auto &station: m_stations_data)
  {
    const MTStationData &data = station.second;
    locations.push_back(data.position());
  }

  return locations;
}

void MTSurveyData::set_coordinates(const SurveyCoordinates &coordinates)
{
  coordinates.transform(geographic_locations()); // Validate before changing the survey.
  m_coordinates = coordinates;
}

void MTSurveyData::ensure_utm_coordinates()
{
  if(!m_coordinates.utm) set_coordinates(SurveyCoordinates::suggested(geographic_locations()));
}

std::string MTSurveyData::closest_station_name(const double &lat,
                                               const double &lon) const
{
  std::string closest;
  double best = std::numeric_limits<double>::infinity();
  const auto locations = get_stations_locations();
  unsigned index = 0;

  for(const auto &station: m_stations_data)
  {
    const auto &point = locations[index++];
    const double distance = std::hypot(lat - point[0], lon - point[1]);
    if(distance < best) {
      best = distance;
      closest = station.first;
    }
  }

  return closest;
}

void MTSurveyData::set_active_flag(const std::string &name, const bool flag)
{
  get_station_data(name).set_active(flag);
}

bool MTSurveyData::is_active(const std::string &name) const
{
  return get_station_data(name).active();
}

void MTSurveyData::decimate()
{
  for(auto &station: m_stations_data)
  {
    MTStationData &data = station.second;

    data.decimate();
  }
}

std::vector<double> MTSurveyData::get_unique_periods() const
{
  // Preserve distinct samples even at short periods; absolute-tolerance ordering
  // can collapse neighboring points on a common logarithmic grid.
  std::set<double> periods_set;

  for(auto &station: m_stations_data)
  {
    const MTStationData &data = station.second;

    for(auto f: data.frequencies())
      periods_set.insert(1./f);
  }

  return {periods_set.begin(), periods_set.end()};
}

void MTSurveyData::set_error_floor(double error_floor)
{
  for(auto &station: m_stations_data)
    station.second.set_error_floor(error_floor);
}

void MTSurveyData::set_error_floor(const ErrorFloor::Options &options)
{
  for(auto &station: m_stations_data)
    station.second.set_error_floor(options);
}

unsigned MTSurveyData::n_stations() const
{
  return m_stations_data.size();
}

std::set<RealDataType> MTSurveyData::get_active_types(const std::string &name) const
{
  const auto it = m_stations_data.find(name);
  if(it == m_stations_data.end())
    throw std::runtime_error("Station " + name + " not found");

  const MTStationData &data = it->second;

  if(!data.active())
    return std::set<RealDataType>();

  return data.active_types();
}

void MTSurveyData::remove_station(const std::string &name)
{
  m_stations_data.erase(name);
}

void MTSurveyData::rename_station(const std::string &name, const std::string &new_name)
{
  auto it = m_stations_data.find(name);
  if(it == m_stations_data.end())
    throw std::runtime_error("Station " + name + " not found");
  if(name == new_name) return;
  if(new_name.empty() || is_station_present(new_name))
    throw std::runtime_error("Choose a nonempty, unique station name.");

  MTStationData &data = it->second;
  data.set_name(new_name);

  std::swap(m_stations_data[new_name], data);
  m_stations_data.erase(it);
}
