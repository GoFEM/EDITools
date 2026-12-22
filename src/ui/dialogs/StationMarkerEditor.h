#pragma once

#include "core/StationMarker.h"
#include <QGroupBox>
#include <optional>
#include <set>
#include <vector>

class MTSurveyData;
class QComboBox;
class QLineEdit;
class QSpinBox;

// Shared by the EDI preview and the selected-stations dialog. No survey
// changes are made until the surrounding dialog is accepted.
class StationMarkerEditor : public QGroupBox {
public:
  StationMarkerEditor(QWidget *parent, const MTSurveyData &survey, const QString &title,
                      std::optional<StationMarker> current = StationMarker{});
  std::optional<StationMarker> marker() const;
private:
  void showMarker(const StationMarker &marker);
  void setColor(const QColor &value);
  void edited();
  void refreshIcons();
  QComboBox *preset, *shape, *color;
  QLineEdit *label;
  QSpinBox *size;
  std::vector<StationMarker> choices;
};

std::optional<StationMarker> editStationMarkers(QWidget *parent, const MTSurveyData &survey,
                                                const std::set<std::string> &selection);
