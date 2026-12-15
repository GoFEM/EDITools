#pragma once

#include "core/MTSurveyData.h"
#include "ui/plots/TFViewStyle.h"
#include <QJsonObject>

namespace ProjectFile {
struct PlotOptions {
  struct Axis {
    bool autoscale;
    double lower, upper;
    template<class Archive> void serialize(Archive &ar, unsigned) { ar & autoscale & lower & upper; }
  };
  bool phaseWrap = true, showStationNames = false, linkTensorMasks = true;
  bool rhoPlus = false, errorBars = true;
  unsigned rhoPlusGridDensity = 12;
  std::vector<Axis> axes;
  std::array<std::array<bool, 4>, 4> componentVisible{{
    {{true, true, true, true}}, {{true, true, true, true}},
    {{true, true, true, true}}, {{true, true, true, true}}
  }};
  TFViewStyle style;
  TFViewRange period;
  std::array<TFViewRange, 2> diagonals{{{true, .1, 1000.}, {true, -180., 180.}}};
};

struct Contents {
  std::shared_ptr<MTSurveyData> survey;
  std::map<std::string, MTSurveyData> responses;
  PlotOptions plots;
  QJsonObject workspace;
};

QByteArray plotState(PlotOptions plots);
Contents load(const QString &path);
void save(const QString &path, const std::shared_ptr<MTSurveyData> &survey,
          const std::map<std::string, MTSurveyData> &responses, PlotOptions plots, const QJsonObject &workspace);
}
