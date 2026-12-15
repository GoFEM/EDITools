#include "core/MTResponseData.h"
#include "core/NativeMT.h"
#include <cmath>
#include <locale>
#include <sstream>
#include <tuple>

namespace {
std::vector<MTResponseData::Scalar> read_gofem(std::istream &input)
{
  std::vector<MTResponseData::Scalar> rows;
  std::set<std::tuple<double, std::string, RealDataType>> keys;
  std::string line;
  unsigned lineno = 0;
  while(std::getline(input, line)) {
    ++lineno;
    try {
      std::istringstream stream(line);
      stream.imbue(std::locale::classic());
      std::string type, source, extra;
      if(!(stream >> type) || type.front() == '#') continue;
      MTResponseData::Scalar row;
      if(!(stream >> row.frequency >> source >> row.receiver >> row.value >> row.error) ||
         (stream >> extra && extra.front() != '#'))
        throw std::runtime_error("Expected type frequency source receiver value error.");
      row.type = Datum::convert_string_to_type(type);
      if(!type_to_column_table.count(row.type))
        throw std::runtime_error("Unsupported MT response type: " + type);
      if(!std::isfinite(row.frequency) || row.frequency <= 0. || !std::isfinite(row.value) ||
         !std::isfinite(row.error) || row.error < 0.)
        throw std::runtime_error("Frequency must be positive; values and nonnegative errors must be finite.");
      if((row.type == RhoZxx || row.type == RhoZxy || row.type == RhoZyx || row.type == RhoZyy) && row.value < 0.)
        throw std::runtime_error("Apparent resistivity must be nonnegative.");
      if(!keys.emplace(row.frequency, row.receiver, row.type).second)
        throw std::runtime_error("Duplicate response for " + row.receiver + ", " + type + " at this frequency.");
      rows.push_back(row);
    } catch(const std::exception &error) {
      throw std::runtime_error("GoFEM line " + std::to_string(lineno) + ": " + error.what());
    }
  }
  if(input.bad()) throw std::runtime_error("Failed reading GoFEM responses.");
  if(rows.empty()) throw std::runtime_error("Empty GoFEM response file.");

  return rows;
}
}

namespace MTResponseData {
std::vector<Scalar> read(std::istream &input, Format format)
{
  if(format == Format::Auto) {
    // Rewind ordinary files for parsing. Only non-seekable inputs need a copy.
    auto start = input.tellg();
    std::stringstream replay;
    std::istream *source = &input;
    if(start == std::istream::pos_type(-1)) {
      replay << input.rdbuf();
      source = &replay;
      start = 0;
    }
    std::string line;
    while(std::getline(*source, line)) {
      std::istringstream fields(line);
      std::string first, second, third;
      if(!(fields >> first) || first.front() == '#') continue;
      fields >> second >> third;
      // A numeric GoFEM type can also be a native frequency. Only the
      // GoFEM plane-wave source in column three unambiguously distinguishes it.
      const bool numeric = first.find_first_of("0123456789+-.") == 0;
      const bool planeWave = third == "Plane_wave" || third == "PW";
      const auto detected = numeric && !planeWave ? Format::Native : Format::GoFEM;
      source->clear();
      if(!source->seekg(start)) throw std::runtime_error("Cannot rewind response file.");
      return read(*source, detected);
    }
    if(input.bad() || source->bad()) throw std::runtime_error("Failed reading responses.");
    throw std::runtime_error("Empty response file.");
  }
  return format == Format::Native ? NativeMT::read_observations(input) : read_gofem(input);
}

std::map<std::string, MTStationData> stations(const std::vector<Scalar> &rows)
{
  std::map<std::string, std::map<double, std::vector<const Scalar *>>> grouped;
  for(const auto &row: rows)
    grouped[row.receiver][row.frequency].push_back(&row);

  std::map<std::string, MTStationData> stations;
  for(const auto &receiver: grouped) {
    auto &station = stations[receiver.first];
    std::set<double> frequencies;
    for(const auto &entry: receiver.second) frequencies.insert(entry.first);
    station.set_name(receiver.first);
    station.set_size(frequencies.size(), true);
    station.set_frequencies(frequencies);

    // The frequency map and the station grid have the same ascending order.
    // Apply explicit derived values last so they override computed curves.
    auto assign = [&](bool derived) {
      unsigned index = 0;
      for(const auto &entry: receiver.second) {
        for(const auto *row: entry.second) {
          const auto type = row->type;
          const bool isDerived = (type >= RhoZxx && type <= PhsZyy) || (type >= PTxx && type <= PTyy);
          if(isDerived == derived) station.set_scalar(type, index, row->value, row->error);
        }
        ++index;
      }
    };
    assign(false);
    station.calculate_apparent_resistivity();
    station.calculate_phase();
    station.calculate_phase_tensor();
    station.propagate_rho_phase_error();
    assign(true);
  }
  return stations;
}
}
