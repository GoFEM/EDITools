#ifndef PHASE_PLOT_H
#define PHASE_PLOT_H

#include "ui/plots/MTDataPlot.h"

class PhasePlot: public MTDataPlot
{
public:
  PhasePlot(QCustomPlot* plot);

  void set_observed_data(MTStationData &data, bool rescaleAxes = true);
  void set_predicted_data(const MTStationData &data, bool rescaleAxes = false);
  void set_phase_wrap(bool on);

private:
  void set_layout();
  void wrap_yx_yy_to_first_quadrant(std::vector<dvector> &phase) const;
  bool m_phaseWrap;
};

#endif // PHASE_PLOT_H
