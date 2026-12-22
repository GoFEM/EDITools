#include "app/ProjectFile.h"
#include <QJsonArray>
#include <QJsonDocument>
#include <QSaveFile>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/serialization/array.hpp>
#include <boost/serialization/complex.hpp>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <sstream>

// Keep format 11's binary station fields unchanged. Each optional workspace
// field follows the survey and its embedded resampling sources, by station
// name within each layer. Older readers ignore these fields.
struct ProjectStationFields {
  static QJsonValue emptyErrors(const MTStationData &station) {
    const auto &errors = station.edi_empty_error;
    if(errors[0] > 0. && errors[1] > 0.) return QJsonArray{errors[0], errors[1]};
    return {};
  }
  static void setEmptyErrors(MTStationData &station, const QJsonValue &value) {
    const auto errors = value.toArray();
    if(errors.size() == 2 && errors[0].toDouble() > 0. && errors[1].toDouble() > 0.)
      station.edi_empty_error = {{errors[0].toDouble(), errors[1].toDouble()}};
  }
  static QJsonValue marker(const MTStationData &station) {
    const auto &style = station.marker();
    if(!style.custom()) return {};
    return QJsonObject{{"shape", int(style.shape)}, {"rgb", int(style.rgb)},
                       {"size", style.size}, {"label", QString::fromStdString(style.label)}};
  }
  static void setMarker(MTStationData &station, const QJsonValue &value) {
    const auto style = value.toObject();
    const int shape = style["shape"].toInt(), rgb = style["rgb"].toInt(-1), size = style["size"].toInt();
    const auto label = style["label"].toString().simplified();
    if(shape < int(StationMarker::Shape::Circle) || shape > int(StationMarker::Shape::Star) ||
       rgb < 0 || rgb > 0xffffff || size < StationMarker::minSize || size > StationMarker::maxSize ||
       label.size() > StationMarker::maxLabelLength) return;
    station.set_marker({StationMarker::Shape(shape), std::uint32_t(rgb), size, label.toStdString()});
  }

  using Encode = QJsonValue (*)(const MTStationData &);
  using Decode = void (*)(MTStationData &, const QJsonValue &);
  static QJsonArray write(const MTSurveyData &survey, Encode encode) {
    QJsonArray layers;
    std::set<const MTSurveyData *> seen;
    for(auto *s = &survey; s && seen.insert(s).second; s = s->resampling_source()) {
      QJsonObject sites;
      for(const auto &[name, station] : s->m_stations_data) {
        const auto value = encode(station);
        if(!value.isNull()) sites[QString::fromStdString(name)] = value;
      }
      layers.append(sites);
    }
    while(!layers.empty() && layers.last().toObject().empty()) layers.removeLast();
    return layers;
  }
  static void read(MTSurveyData &survey, const QJsonArray &layers, Decode decode) {
    auto *s = &survey;
    for(const auto &layer : layers) {
      if(!s) break;
      const auto sites = layer.toObject();
      for(auto it = sites.begin(); it != sites.end(); ++it) {
        auto found = s->m_stations_data.find(it.key().toStdString());
        if(found != s->m_stations_data.end()) decode(found->second, it.value());
      }
      s = s->m_resampling_source.get();
    }
  }
};

namespace ProjectFile {
namespace {
constexpr std::uint32_t magic = 0x45444954; // EDIT
constexpr std::uint32_t currentVersion = 11;

// Boost records sizeof(long) even though no project field uses a native long.
// Windows x64 and Linux x64 agree on the payload, including 64-bit size_t.
// For this one ABI difference, validate the header and leave the stream at the
// payload. Otherwise rewind for Boost's normal header and version checks.
std::uint16_t crossPlatformHeader(std::istream &input)
{
  const std::string signature = boost::archive::BOOST_ARCHIVE_SIGNATURE();
  std::size_t length = 0;
  input.read(reinterpret_cast<char *>(&length), sizeof(length));
  if(!input || length != signature.size())
    throw std::runtime_error("Invalid project header or unsupported word size.");

  std::string name(length, '\0');
  std::uint16_t version = 0;
  std::array<unsigned char, 4> widths{};
  std::uint32_t byteOrder = 0;
  input.read(name.data(), name.size());
  input.read(reinterpret_cast<char *>(&version), sizeof(version));
  input.read(reinterpret_cast<char *>(widths.data()), widths.size());
  input.read(reinterpret_cast<char *>(&byteOrder), sizeof(byteOrder));
  if(!input || name != signature) throw std::runtime_error("Invalid project header.");

  const bool otherLong = (sizeof(long) == 8 && widths[1] == 4) || (sizeof(long) == 4 && widths[1] == 8);
  if(sizeof(std::size_t) == 8 && otherLong && widths[0] == sizeof(int) &&
     widths[2] == sizeof(float) && widths[3] == sizeof(double) && byteOrder == 1 &&
     version >= 8 && version <= boost::archive::BOOST_ARCHIVE_VERSION())
    return version;

  input.seekg(0);
  return 0;
}

// Keep the original field order and Boost object boundaries for each .mtd version.
struct PlotArchive {
  PlotOptions &p;
  std::uint32_t version;

  template<class Archive> void serialize(Archive &ar, unsigned) {
    ar & p.phaseWrap;
    if(version >= 3) ar & p.showStationNames;
    bool legacyTipperArrows = true;
    if(version >= 4) ar & legacyTipperArrows;
    ar & p.axes;
    if(version == 5) {
      ar & p.componentVisible[0] & p.componentVisible[2];
      p.componentVisible[1] = p.componentVisible[3] = p.componentVisible[0];
    } else if(version >= 6) {
      ar & p.componentVisible;
    }
    if(version >= 7) ar & p.linkTensorMasks;
    if(version >= 8) {
      double legacyErrorFloor = 0.;
      ar & p.rhoPlus & legacyErrorFloor & p.rhoPlusGridDensity;
    }
    if(version >= 9) {
      ar & p.style & p.period & p.diagonals & p.errorBars;
    } else {
      for(size_t i = 0; i < p.diagonals.size() && i < p.axes.size(); ++i)
        p.diagonals[i] = {p.axes[i].autoscale, p.axes[i].lower, p.axes[i].upper};
    }
  }
};
}

QByteArray plotState(PlotOptions plots) {
  std::ostringstream bytes(std::ios::binary);
  {
    boost::archive::binary_oarchive archive(bytes);
    archive << PlotArchive{plots, currentVersion};
  }
  return QByteArray::fromStdString(bytes.str());
}

Contents load(const QString &path) {
  std::ifstream input(std::filesystem::u8path(path.toStdString()), std::ios::binary);
  if(!input) throw std::runtime_error("Cannot open the project.");
  const auto foreignVersion = crossPlatformHeader(input);
  Contents result;
  std::uint32_t marker = 0;
  {
    boost::archive::binary_iarchive archive(input, foreignVersion ? boost::archive::no_header : 0);
    if(foreignVersion) archive.set_library_version(boost::serialization::library_version_type(foreignVersion));
    const auto payload = input.tellg();
    archive >> marker;
    if(marker == magic) {
      std::uint32_t version = 0;
      archive >> version;
      if(version > currentVersion) throw std::runtime_error("Unsupported project version.");
      archive >> result.survey >> result.responses;
      if(version >= 2) {
        PlotArchive options{result.plots, version};
        archive >> options;
      }
      if(version >= 10) {
        std::string workspace;
        archive >> workspace;
        result.workspace = QJsonDocument::fromJson(QByteArray::fromStdString(workspace)).object();
        if(result.workspace.value("schema").toInt() != 1) throw std::runtime_error("Invalid workspace.");
      }
    } else {
      // Reading a primitive marker does not change Boost's object tracking.
      // Unmarked archives start directly with the survey after the header.
      input.seekg(payload);
      archive >> result.survey >> result.responses;
    }
  }
  if(!result.survey) throw std::runtime_error("The project contains no survey.");
  const auto readField = [&](const char *key, ProjectStationFields::Decode decode) {
    const auto field = result.workspace.take(key).toObject();
    ProjectStationFields::read(*result.survey, field["survey"].toArray(), decode);
    const auto responses = field["responses"].toObject();
    for(auto &entry : result.responses)
      ProjectStationFields::read(entry.second, responses.value(QString::fromStdString(entry.first)).toArray(), decode);
  };
  readField("ediEmptyErrors", ProjectStationFields::setEmptyErrors);
  readField("stationMarkers", ProjectStationFields::setMarker);
  return result;
}

void save(const QString &path, const std::shared_ptr<MTSurveyData> &survey,
          const std::map<std::string, MTSurveyData> &responses, PlotOptions plots, const QJsonObject &workspace) {
  std::ostringstream buffer(std::ios::binary);
  {
    boost::archive::binary_oarchive archive(buffer);
    archive << magic << currentVersion << survey << responses << PlotArchive{plots, currentVersion};
    auto state = workspace;
    const auto writeField = [&](const char *key, ProjectStationFields::Encode encode) {
      QJsonObject field, refs;
      const auto layers = survey ? ProjectStationFields::write(*survey, encode) : QJsonArray{};
      if(!layers.empty()) field["survey"] = layers;
      for(const auto &entry : responses) {
        const auto response = ProjectStationFields::write(entry.second, encode);
        if(!response.empty()) refs[QString::fromStdString(entry.first)] = response;
      }
      if(!refs.empty()) field["responses"] = refs;
      if(field.empty()) state.remove(key);
      else state[key] = field;
    };
    writeField("ediEmptyErrors", ProjectStationFields::emptyErrors);
    writeField("stationMarkers", ProjectStationFields::marker);
    archive << QJsonDocument(state).toJson(QJsonDocument::Compact).toStdString();
  }
  const auto bytes = buffer.str();
  QSaveFile file(path);
  if(!file.open(QIODevice::WriteOnly) || file.write(bytes.data(), qint64(bytes.size())) != qint64(bytes.size()) ||
     !file.commit())
    throw std::runtime_error(file.errorString().toStdString());
}
}
