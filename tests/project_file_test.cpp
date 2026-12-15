#include "app/ProjectFile.h"
#include <boost/archive/binary_oarchive.hpp>
#include <boost/serialization/array.hpp>
#include <boost/serialization/complex.hpp>
#include <cstdint>
#include <fstream>
#include <stdexcept>

namespace {
constexpr std::uint32_t marker = 0x45444954;

void check(bool valid, const char *reason)
{
  if(!valid) throw std::runtime_error(reason);
}

// Reproduce the original wire layouts without using the current project writer.
struct OldAxis {
  bool autoscale = false;
  double lower = 1., upper = 200.;
  template<class Archive> void serialize(Archive &ar, unsigned) { ar & autoscale & lower & upper; }
};
struct OldPlots {
  unsigned version;
  bool wrap = false, names = true, arrows = false;
  std::vector<OldAxis> axes{OldAxis{}};
  template<class Archive> void serialize(Archive &ar, unsigned) {
    ar & wrap;
    if(version >= 3) ar & names;
    if(version >= 4) ar & arrows;
    ar & axes;
  }
};
struct Version9Plots : OldPlots {
  std::array<std::array<bool, 4>, 4> components{};
  bool linked = false, guides = true, errors = false;
  double obsoleteFloor = 0.1;
  unsigned density = 16;
  TFViewStyle style;
  TFViewRange period{false, .25, 500.};
  std::array<TFViewRange, 2> diagonals{{{false, 2., 20.}, {false, -90., 90.}}};
  template<class Archive> void serialize(Archive &ar, unsigned version) {
    OldPlots::serialize(ar, version);
    ar & components & linked & guides & obsoleteFloor & density & style & period & diagonals & errors;
  }
};

void expectFailure(const QString &path, const char *message)
{
  try {
    ProjectFile::load(path);
  } catch(const std::runtime_error &error) {
    check(QString::fromUtf8(error.what()).contains(message), "Unexpected project error");
    return;
  }
  throw std::runtime_error("Invalid project was accepted");
}
}

void runTest(const QString &directory)
{
  const auto path = directory + "/format.mtd";
  auto survey = std::make_shared<MTSurveyData>("Test survey");
  std::map<std::string, MTSurveyData> responses{{"run1", MTSurveyData("Response")}};
  for(std::uint32_t version = 0; version <= 4; ++version) {
    {
      std::ofstream file(path.toStdString(), std::ios::binary);
      boost::archive::binary_oarchive archive(file);
      if(version) archive << marker << version;
      archive << survey << responses;
      if(version >= 2) archive << OldPlots{version};
    }
    const auto loaded = ProjectFile::load(path);
    check(loaded.survey->get_survey_name() == "Test survey" && loaded.responses.count("run1"), "Legacy survey lost");
    check(loaded.plots.phaseWrap == (version < 2) && loaded.plots.showStationNames == (version >= 3), "Legacy plot flags changed");
    if(version >= 2)
      check(loaded.plots.axes.at(0).lower == 1. && !loaded.plots.diagonals[0].automatic &&
            loaded.plots.diagonals[0].upper == 200., "Legacy axis migration failed");
  }
  {
    std::ofstream file(path.toStdString(), std::ios::binary);
    boost::archive::binary_oarchive archive(file);
    Version9Plots legacy{OldPlots{9}};
    legacy.style.colorMap = "Jet";
    archive << marker << std::uint32_t(9) << survey << responses << legacy;
  }
  const auto v9 = ProjectFile::load(path);
  check(v9.workspace.isEmpty() && !v9.plots.linkTensorMasks && v9.plots.rhoPlus && v9.plots.rhoPlusGridDensity == 16 &&
        v9.plots.style.colorMap == "Jet" && v9.plots.period.lower == .25 && v9.plots.diagonals[0].lower == 2. &&
        !v9.plots.errorBars, "Version 9 settings were misread");
  ProjectFile::PlotOptions plots;
  plots.style.colorMap = "Jet";
  plots.axes.push_back({false, 0.1, 200.});
  plots.diagonals[0] = {false, .2, 20.};
  plots.errorBars = false;
  const QJsonObject workspace{{"schema", 1}, {"active", "tf"}};
  ProjectFile::save(path, survey, responses, plots, workspace);
  const auto loaded = ProjectFile::load(path);
  check(loaded.workspace == workspace && loaded.plots.style.colorMap == "Jet" && !loaded.plots.errorBars &&
        loaded.plots.diagonals[0].upper == 20. && loaded.plots.axes.at(0).upper == 200., "Project round trip changed settings");
  ProjectFile::save(path, survey, responses, plots, {{"schema", 99}});
  expectFailure(path, "Invalid workspace");
  {
    std::ofstream file(path.toStdString(), std::ios::binary);
    boost::archive::binary_oarchive archive(file);
    archive << marker << std::uint32_t(999);
  }
  expectFailure(path, "Unsupported project version");
}
