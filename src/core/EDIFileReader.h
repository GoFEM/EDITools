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

#ifndef EDI_FILE_DATA_H
#define EDI_FILE_DATA_H

#include <string>
#include <map>
#include <vector>
#include <set>

#include <sstream>
#include "core/MTSpectra.h"

#include "core/MTStationData.h"

using StringMap = std::map<std::string, std::string>;

struct SPECTRA_DATA
{
  StringMap options;
  MTSpectra::PackedMatrix data{};
};

struct SPECTRASECT_DATA
{
  StringMap options;
  std::vector<SPECTRA_DATA> spectra_data;
};

enum BlockID
{
  EDI_HEAD, EDI_DEFINEMEAS, EDI_MTSECT, EDI_SPECTRASECT, EDI_END, EDI_INVALID
};

const std::map<std::string, BlockID> block_names =
      {{"HEAD", EDI_HEAD},
       {"DEFINEMEAS", EDI_DEFINEMEAS},
       {"MTSECT", EDI_MTSECT},
       {"SPECTRASECT", EDI_SPECTRASECT},
       {"END", EDI_END}};

class EDIFileReader
{
public:
  explicit EDIFileReader(const std::string &edi_file_name);

  const MTStationData &get_mt_data() const;

private:
  void read_edi();
  BlockID get_block_id(const std::string &line) const;

  void read_head_block(std::istringstream &ss);
  void read_definemeas_section(std::istringstream &ss);
  void read_spectrasect_section(std::istringstream &ss);
  void read_mtsect_section(std::istringstream &ss);

  std::string trim(const std::string& str, const std::string& whitespace) const;

  template<typename T>
  T get_option_value(const StringMap &options,
                     const std::string &option_name) const;

  void calculate_data_from_spectra();
  void fill_stations_location();

private:
  std::string m_edi_file_name;

  StringMap head_options;
  StringMap definemeas;
  SPECTRASECT_DATA spectrasect;

  double empty_value;

  MTStationData station_data;
};

#endif // EDI_FILE_DATA_H
