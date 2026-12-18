#pragma once

#include "qcustomplot.h"

// Equal-distance map with station positions in QCPGraphs. Keep the area
// requested by the user separate from the padding needed by the current panel.
class SurveyMapPlot : public QCustomPlot
{
public:
  explicit SurveyMapPlot(QWidget *parent);
  struct Extent {
    QCPRange x, y;
  };
  Extent requestedExtent() const;
  void setExtent(const Extent &extent);
  void fitStations(double minimumMargin = 0.);
  bool containsStation(const Extent &extent) const;

private:
  void equalizeScale();
  Extent requested, displayed;
};
