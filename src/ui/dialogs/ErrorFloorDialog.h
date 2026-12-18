#pragma once

#include "core/ErrorFloor.h"
#include <QDialog>
#include <array>
#include <map>
#include <vector>

class MTSurveyData;
class QCheckBox;
class QComboBox;
class QCustomPlot;
class QDoubleSpinBox;
class QLabel;
class QLineEdit;
class QPushButton;
class QTableWidget;

class ErrorFloorDialog : public QDialog {
public:
  explicit ErrorFloorDialog(const MTSurveyData &survey, QWidget *parent = nullptr);
  ErrorFloor::Options options() const;

private:
  void refresh();
  void plotPeriod();
  void accept() override;

  std::map<double, std::vector<ErrorFloor::Sample>> samples;
  QDoubleSpinBox *percent;
  std::array<QCheckBox *, 2> replace;
  std::array<QLineEdit *, 2> limits;
  QCheckBox *keep, *onePeriod;
  QComboBox *family, *source;
  QTableWidget *periods;
  QCustomPlot *plot;
  QLabel *summary, *distribution, *formula, *hint;
  QPushButton *apply;
};
