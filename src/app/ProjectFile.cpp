#include "app/ProjectFile.h"
#include <QJsonDocument>
#include <QSaveFile>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/serialization/array.hpp>
#include <boost/serialization/complex.hpp>
#include <cstdint>
#include <fstream>
#include <sstream>

namespace ProjectFile {
namespace {
constexpr std::uint32_t magic = 0x45444954; // EDIT
constexpr std::uint32_t currentVersion = 11;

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
  std::ifstream input(path.toStdString(), std::ios::binary);
  if(!input) throw std::runtime_error("Cannot open the project.");
  Contents result;
  std::uint32_t marker = 0;
  {
    boost::archive::binary_iarchive archive(input);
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
    }
  }
  // Only unmarked projects start with the survey itself. Never reinterpret
  // a damaged or newer marked archive as this older layout.
  if(marker != magic) {
    input.seekg(0);
    boost::archive::binary_iarchive legacy(input);
    legacy >> result.survey >> result.responses;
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
