#pragma once

#include "core/Dispersion.h"
#include "qcustomplot.h"
#include <functional>
#include <memory>

class CausalityPlot final : public QCustomPlot {
public:
  struct Series {
    RealDataType component;
    Dispersion::Result result;
    bool tipper() const { return component == RealTzx || component == RealTzy; }
  };
  using Visible = std::vector<std::shared_ptr<const Series>>;
  explicit CausalityPlot(QWidget *parent);
  void showSeries(const Visible &series, bool phase, bool residuals, double sigma, bool keepPeriodRange);
  void markPeriod(double period, RealDataType component = InvalidType);
  std::function<void(double, RealDataType)> periodClicked;
private:
  void drawSeries(const Series &series, QCPAxis *axis, bool input, bool phase, bool residuals,
                  double sigma, double &lo, double &hi);
  QList<QCPItemStraightLine *> cursors;
  QPoint press;
};
