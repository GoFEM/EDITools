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

#include "core/EDIFileReader.h"

#include <fstream>
#include <sstream>
#include <cmath>
#include <algorithm>
#include <cctype>
#include <locale>

#include <boost/lexical_cast.hpp>
#include <boost/tokenizer.hpp>
#include <boost/filesystem.hpp>

namespace {
const double impedanceFactor = 4. * std::acos(-1.) * 1.e-4; // (mV/km)/nT to SI E/H
const double missing = std::numeric_limits<double>::quiet_NaN();

double readValue(std::string token, double empty, const std::string &block)
{
    // Some writers use IEEE spellings for unavailable estimates or variances.
    const auto first = token.find_first_not_of("+-");
    if(first != std::string::npos && std::isalpha(static_cast<unsigned char>(token[first]))) {
        std::string word = token.substr(first);
        std::transform(word.begin(), word.end(), word.begin(), [](unsigned char ch) { return std::tolower(ch); });
        if(word == "nan" || word == "inf" || word == "infinity") return missing;
    }
    std::replace(token.begin(), token.end(), 'D', 'E');
    std::replace(token.begin(), token.end(), 'd', 'e');
    std::istringstream input(token);
    input.imbue(std::locale::classic());
    double value;
    if(!(input >> value) || !input.eof()) throw std::runtime_error("Invalid value in " + block);
    return value == empty ? missing : value;
}

// Some writers emit KEY= VALUE on spectral headers.
StringMap inlineOptions(std::string line)
{
    for(size_t p = 0; (p = line.find('=', p)) != std::string::npos; ++p) {
        size_t q = p + 1;
        while(q < line.size() && std::isspace(static_cast<unsigned char>(line[q]))) ++q;
        line.erase(p + 1, q - p - 1);
    }
    std::istringstream tokens(line);
    StringMap options;
    for(std::string token; tokens >> token;) {
        const auto pos = token.find('=');
        if(pos != std::string::npos) options.emplace(token.substr(0, pos), token.substr(pos + 1));
    }
    return options;
}
}

EDIFileReader::EDIFileReader(const std::string &edi_file_name):
    m_edi_file_name(edi_file_name), empty_value(1.0E+32)
{
    read_edi();
    if(station_data.freqs.empty()) {
        if(spectrasect.spectra_data.empty()) throw std::runtime_error("No MT or spectral data in " + m_edi_file_name);
        calculate_data_from_spectra();
    }
    // Both EDI representations supply a single variance for a complex component.
    station_data.Z_imag_err = station_data.Z_err;
    station_data.T_imag_err = station_data.T_err;
    station_data.calculate_apparent_resistivity();
    station_data.calculate_phase();
    station_data.calculate_phase_tensor();
    station_data.set_error_floor(0.);
    fill_stations_location();
}

void EDIFileReader::read_edi()
{
    std::ifstream ifs(m_edi_file_name);

    if(!ifs.is_open())
        throw std::ios_base::failure("Cannot open file " + m_edi_file_name);

    station_data.file_name = m_edi_file_name;
    station_data.station_name = boost::filesystem::path(m_edi_file_name).stem().string();

    std::string clean_content;

    std::string line;
    while (std::getline(ifs, line))
    {
        // Trim string
        line = trim(line, " \t\r\n");

        // Skip empty lines and comments
        if (line.empty() || line.compare(0, 2, ">!") == 0)
            continue;

        clean_content += line + '\n';
    }

    std::istringstream ss(clean_content);

    while(ss.good())
    {
        std::getline (ss, line);

        if( ss.eof() ) break;

        const BlockID block_id = get_block_id(line);

        if(block_id == EDI_END)
            break;

        switch (block_id) {
        case EDI_HEAD:
            read_head_block(ss);
            break;
        case EDI_DEFINEMEAS:
            read_definemeas_section(ss);
            break;
        case EDI_MTSECT:
            read_mtsect_section(ss);
            break;
        case EDI_SPECTRASECT:
            read_spectrasect_section(ss);
            break;
        default:
            break;
        }
    }
}

BlockID EDIFileReader::get_block_id(const std::string &line) const
{
    if(line.empty() || line[0] != '>')
        return EDI_INVALID;

    for(auto &p: block_names)
        if(line.find(p.first) != std::string::npos)
            return p.second;

    return EDI_INVALID;
}

void EDIFileReader::read_head_block(std::istringstream &ss)
{
    std::string line;

    while(ss.good())
    {
        auto pos = ss.tellg();
        std::getline (ss, line);

        if(!line.empty() && line[0] == '>')
        {
            ss.seekg(pos);
            break;
        }

        auto pos_token = line.find_first_of('=');

        if(pos_token == std::string::npos)
            continue;

        head_options.emplace(trim(line.substr(0, pos_token), " \t"), line.substr(pos_token + 1));
    }

    if(head_options.count("EMPTY"))
        empty_value = get_option_value<double>(head_options, "EMPTY");
}

void EDIFileReader::read_definemeas_section(std::istringstream &ss)
{
    std::string line;

    while(ss.good())
    {
        auto pos = ss.tellg();
        std::getline (ss, line);

        if(!line.empty() && line[0] == '>')
        {
            if(line.find("HMEAS") != std::string::npos ||
                line.find("EMEAS") != std::string::npos)
            {
                continue;
            }
            else
            {
                ss.seekg(pos);
                break;
            }
        }

        auto pos_token = line.find_first_of('=');

        if(pos_token == std::string::npos)
            continue;

        definemeas.emplace(trim(line.substr(0, pos_token), " \t"), line.substr(pos_token + 1));
    }
}

void EDIFileReader::read_spectrasect_section(std::istringstream &ss)
{
    unsigned channels = 0;
    for(std::string line; ss.good();) {
        const auto position = ss.tellg();
        if(!std::getline(ss, line)) break;
        if(line.empty()) continue;
        if(line[0] == '>') {
            if(line.find("SPECTRA") == std::string::npos) { ss.seekg(position); break; }
            if(channels != 7) throw std::runtime_error("Spectra require seven channels: Hx, Hy, Hz, Ex, Ey, Rx, Ry.");
            const auto separator = line.find("//");
            // Some writers omit the inline count; NCHAN still defines the
            // matrix dimensions. Validate both declared and actual sizes.
            const unsigned expected = channels * channels;
            if(separator != std::string::npos) {
                std::istringstream count(line.substr(separator + 2));
                unsigned values = 0;
                if(!(count >> values) || values != expected) throw std::runtime_error("Spectral matrix must contain 49 values.");
            }
            SPECTRA_DATA spectra; spectra.options = inlineOptions(line);
            unsigned values = 0;
            for(std::string dataLine; ss.good();) {
                const auto dataPosition = ss.tellg();
                if(!std::getline(ss, dataLine)) break;
                if(!dataLine.empty() && dataLine[0] == '>') { ss.seekg(dataPosition); break; }
                std::istringstream tokens(dataLine);
                for(std::string token; tokens >> token;) {
                    if(values == expected) throw std::runtime_error("Spectral matrix contains more than 49 values.");
                    spectra.data[values / channels][values % channels] = readValue(token, empty_value, "spectral matrix");
                    ++values;
                }
            }
            if(values != expected) throw std::runtime_error("Truncated spectral matrix: expected 49 values.");
            spectrasect.spectra_data.push_back(std::move(spectra));
        } else if(line.find('=') != std::string::npos) {
            const auto separator = line.find('=');
            const auto key = trim(line.substr(0, separator), " \t");
            spectrasect.options[key] = trim(line.substr(separator + 1), " \t");
            if(key == "NCHAN") channels = get_option_value<unsigned>(spectrasect.options, key);
        } else if(line.find("//") != std::string::npos) {
            std::istringstream count(line.substr(line.find("//") + 2));
            if(!(count >> channels) || channels != 7) throw std::runtime_error("Spectra require seven channel identifiers.");
            for(unsigned i = 0; i < channels; ++i) {
                std::string id;
                if(!(ss >> id) || id[0] == '>') throw std::runtime_error("Truncated spectral channel list.");
            }
        }
    }
    if(spectrasect.spectra_data.empty()) throw std::runtime_error("No spectral matrices found.");
}

void EDIFileReader::read_mtsect_section(std::istringstream &ss)
{
    struct Component { dvector real, imag, variance; };
    std::array<Component, 4> impedance;
    std::array<Component, 2> tipper;
    dvector frequencies;
    std::map<std::string, dvector *> blocks{{"FREQ", &frequencies}};
    unsigned i = 0;
    for(const std::string name: {"ZXX", "ZXY", "ZYX", "ZYY"}) {
        auto &z = impedance[i++];
        blocks[name + "R"] = &z.real;
        blocks[name + "I"] = &z.imag;
        blocks[name + ".VAR"] = &z.variance;
    }
    i = 0;
    for(const std::string name: {"TX", "TY"}) {
        auto &t = tipper[i++];
        blocks[name + "R.EXP"] = &t.real;
        blocks[name + "I.EXP"] = &t.imag;
        blocks[name + "VAR.EXP"] = &t.variance;
    }

    // Read up to each block boundary, never past a truncated array into the
    // next header. An omitted component is distinct from a measured zero.
    for(std::string line; std::getline(ss, line);) {
        if(line.empty() || line[0] != '>') continue;
        const auto key = line.substr(1, line.find_first_of(" \t/") - 1);
        if(key == "END") break;
        const auto block = blocks.find(key);
        if(block == blocks.end()) continue;
        auto &values = *block->second;
        if(!values.empty()) throw std::runtime_error("Duplicate MT block " + key);
        while(ss.good()) {
            const auto position = ss.tellg();
            std::string row;
            if(!std::getline(ss, row)) break;
            if(!row.empty() && row[0] == '>') { ss.seekg(position); break; }
            std::istringstream tokens(row);
            for(std::string token; tokens >> token;) values.push_back(readValue(token, empty_value, key));
        }
        if(values.empty()) throw std::runtime_error("Empty MT block " + key);
        if(key == "FREQ") {
            const auto options = inlineOptions(line);
            if(options.count("NFREQ") && get_option_value<unsigned>(options, "NFREQ") != values.size())
                throw std::runtime_error("NFREQ does not match the frequency count.");
        }
        const auto count = line.find("//");
        if(count != std::string::npos) {
            std::istringstream declared(line.substr(count + 2));
            unsigned n;
            if(!(declared >> n) || n != values.size()) throw std::runtime_error("Incorrect value count in " + key);
        }
    }
    if(frequencies.empty()) throw std::runtime_error("Missing FREQ block in " + m_edi_file_name);
    for(double f: frequencies)
        if(!std::isfinite(f) || f <= 0.) throw std::runtime_error("MT frequencies must be finite and positive.");
    for(const auto &block: blocks)
        if(!block.second->empty() && block.second->size() != frequencies.size())
            throw std::runtime_error("MT block " + block.first + " does not match FREQ.");

    station_data.set_size(frequencies.size(), true);
    if(head_options.count("EMPTY") && std::isfinite(empty_value))
        station_data.edi_empty_error = {{std::abs(empty_value) * impedanceFactor, std::abs(empty_value)}};
    station_data.freqs = std::move(frequencies);
    bool hasData = false;
    auto assign = [&](const Component &in, cvector &values, dvector &errors, double factor) {
        if(in.real.empty() && in.imag.empty()) return;
        hasData = true;
        for(size_t f = 0; f < values.size(); ++f) {
            if(!in.real.empty()) values[f].real(in.real[f] * factor);
            if(!in.imag.empty()) values[f].imag(in.imag[f] * factor);
            errors[f] = in.variance.empty() ? missing : std::sqrt(in.variance[f]) * factor;
        }
    };
    for(unsigned c = 0; c < impedance.size(); ++c)
        assign(impedance[c], station_data.Z[c], station_data.Z_err[c], impedanceFactor);
    for(unsigned c = 0; c < tipper.size(); ++c)
        assign(tipper[c], station_data.T[c], station_data.T_err[c], 1.);
    if(!hasData) throw std::runtime_error("No impedance or tipper blocks in " + m_edi_file_name);
}

std::string EDIFileReader::trim(const std::string& str, const std::string& whitespace) const
{
    const auto strBegin = str.find_first_not_of(whitespace);
    if (strBegin == std::string::npos)
        return ""; // no content

    return str.substr(strBegin, str.find_last_not_of(whitespace) - strBegin + 1);
}

void EDIFileReader::calculate_data_from_spectra()
{
    station_data.set_size(spectrasect.spectra_data.size(), true);
    for(unsigned f = 0; f < spectrasect.spectra_data.size(); ++f) {
        const auto &spectra = spectrasect.spectra_data[f];
        const double frequency = get_option_value<double>(spectra.options, "FREQ");
        if(!std::isfinite(frequency) || frequency <= 0.) throw std::runtime_error("Spectral FREQ must be finite and positive.");
        const auto transfer = MTSpectra::estimate(spectra.data, get_option_value<double>(spectra.options, "AVGT"));
        station_data.freqs[f] = frequency;
        for(unsigned c = 0; c < 4; ++c) {
            station_data.Z[c][f] = impedanceFactor * transfer.impedance[c];
            station_data.Z_err[c][f] = impedanceFactor * transfer.impedanceError[c];
        }
        for(unsigned c = 0; c < 2; ++c) {
            station_data.T[c][f] = transfer.tipper[c];
            station_data.T_err[c][f] = transfer.tipperError[c];
        }
    }
}

void EDIFileReader::fill_stations_location()
{
    auto lat_str = get_option_value<std::string>(head_options, "LAT");
    if(lat_str.empty())
        lat_str = get_option_value<std::string>(definemeas, "REFLAT");

    auto long_str = get_option_value<std::string>(head_options, "LONG");
    if(long_str.empty())
        long_str = get_option_value<std::string>(head_options, "LON");
    if(long_str.empty())
        long_str = get_option_value<std::string>(definemeas, "REFLONG");

    auto coordinate = [this](const std::string &text) {
        boost::char_separator<char> sep(":");
        boost::tokenizer<boost::char_separator<char>> tokens(text, sep);
        std::vector<double> parts;
        for(const auto &token: tokens)
            parts.push_back(boost::lexical_cast<double>(trim(token, " \t")));
        if(parts.size() == 1) return parts.front();
        if(parts.size() != 3) throw std::runtime_error("Invalid EDI coordinate.");
        return std::copysign(std::abs(parts[0]) + parts[1] / 60. + parts[2] / 3600., parts[0]);
    };
    station_data.location[0] = coordinate(lat_str);
    station_data.location[1] = coordinate(long_str);
    station_data.location[2] = head_options.count("ELEV") ? get_option_value<double>(head_options, "ELEV")
                                                         : get_option_value<double>(definemeas, "REFELEV");
}

template<typename T>
T EDIFileReader::get_option_value(const StringMap &options,
                                  const std::string &option_name) const
{
    const auto it = options.find(option_name);
    if(it == options.end())
        return T();

    try
    {
        return boost::lexical_cast<T>(trim(it->second, " \t\r\n\""));
    }
    catch(const std::exception &)
    {
        return T();
    }
}

const MTStationData &EDIFileReader::get_mt_data() const
{
    return station_data;
}
