#include "app/ProjectFile.h"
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
  return result;
}

void save(const QString &path, const std::shared_ptr<MTSurveyData> &survey,
          const std::map<std::string, MTSurveyData> &responses, PlotOptions plots, const QJsonObject &workspace) {
  std::ostringstream buffer(std::ios::binary);
  {
    boost::archive::binary_oarchive archive(buffer);
    archive << magic << currentVersion << survey << responses << PlotArchive{plots, currentVersion};
    archive << QJsonDocument(workspace).toJson(QJsonDocument::Compact).toStdString();
  }
  const auto bytes = buffer.str();
  QSaveFile file(path);
  if(!file.open(QIODevice::WriteOnly) || file.write(bytes.data(), qint64(bytes.size())) != qint64(bytes.size()) ||
     !file.commit())
    throw std::runtime_error(file.errorString().toStdString());
}
}
