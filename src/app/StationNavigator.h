#pragma once
#include "core/MTSurveyData.h"
#include <QCoreApplication>
#include <QTreeWidget>

// The shared station table identifies stations by name, never by sorted row.
class StationNavigator : public QObject {
  Q_DECLARE_TR_FUNCTIONS(StationNavigator)
public:
  explicit StationNavigator(QTreeWidget *table);
  QString current() const;
  std::set<std::string> selected() const;
  void select(const QString &name);
  void selectMatchingMarker(const MTSurveyData &survey);
  void step(int direction);
  void rebuild(const MTSurveyData &survey, bool preserveSelection);
  void updateDetails(const MTSurveyData &survey);
  void updateCoordinates(const MTSurveyData &survey, const SurveyCoordinates &view,
                         const std::vector<std::array<double, 3>> &locations);
private:
  void selectRow(QTreeWidgetItem *item);
  void fitStationNames();
  QTreeWidget *table;
  int minimumNameWidth, automaticNameWidth, preferredNameWidth, minimumLastWidth;
};
