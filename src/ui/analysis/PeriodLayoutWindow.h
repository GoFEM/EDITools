#ifndef PERIOD_LAYOUT_WINDOW_H
#define PERIOD_LAYOUT_WINDOW_H

#include "core/PeriodResampling.h"
#include "qcustomplot.h"
#include "ui/workspace/WorkspaceView.h"
#include <functional>

class QComboBox;
class QLineEdit;
class QSpinBox;
class QDoubleSpinBox;
class QCheckBox;
class QPushButton;
class QLabel;
class QTableWidget;
namespace StationSelection { class Label; }

class PeriodLayoutWindow : public WorkspaceView {
public:
  explicit PeriodLayoutWindow(QWidget *parent, std::function<void(std::shared_ptr<MTSurveyData>)> createSurvey);
  void setData(const std::shared_ptr<MTSurveyData> &survey);
  void selectStation(const QString &name) override;
  void useSavedGrid(const MTSurveyData &grid);
  QJsonObject saveViewState() const override;
  void restoreViewState(const QJsonObject &state) override;
private:
  void refreshData(const std::shared_ptr<MTSurveyData> &survey, const Responses &) override { setData(survey); }
  std::vector<double> targetPeriods() const;
  void invalidate();
  void preview();
  void updatePlots();
  void drawLayout(QCustomPlot *plot, bool target);
  void exportReport(const PeriodResampling::Info &info);
  std::shared_ptr<MTSurveyData> survey, result;
  std::set<std::string> savedStations;
  QLabel *sourceNotice;
  std::function<void(std::shared_ptr<MTSurveyData>)> createSurvey;
  QComboBox *gridMode, *group, *component;
  StationSelection::Label *reference;
  QLineEdit *minimum, *maximum, *custom;
  QSpinBox *density;
  QDoubleSpinBox *gap;
  QCheckBox *barriers;
  QPushButton *apply, *report, *openSource, *sourceReport;
  QLabel *summary, *sourceSummary, *history;
  QCustomPlot *sourcePlot, *targetPlot, *coverage;
  QTableWidget *counts;
};
#endif
