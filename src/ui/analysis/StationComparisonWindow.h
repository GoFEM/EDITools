#ifndef EDITOOLS_STATION_COMPARISON_WINDOW_H
#define EDITOOLS_STATION_COMPARISON_WINDOW_H
#include "ui/workspace/WorkspaceView.h"
#include "core/SurveyCoordinates.h"
#include "ui/maps/SharedMapInteraction.h"
#include "qcustomplot.h"
#include <array>
#include <memory>
#include <vector>
class MTSurveyData;
class QComboBox;
class QSpinBox;
class QListWidget;
class QCheckBox;
class QLabel;
class QCustomPlot;
class MapBackground;
class ComponentChecks;
namespace StationSelection { class Label; }
class StationComparisonWindow : public WorkspaceView {
public:
  explicit StationComparisonWindow(QWidget *parent = nullptr, QCustomPlot *sharedMap = nullptr);
  ~StationComparisonWindow();
  void restoreViewState(const QJsonObject &state) override;
  void setSharedMapActive(bool active, const SurveyCoordinates &coordinates) override;
  void setData(std::shared_ptr<MTSurveyData> survey, const QStringList &selected = {});
  void selectStation(const QString &name) override;

private:
  void refreshData(const std::shared_ptr<MTSurveyData> &survey, const Responses &) override { setData(survey); }
  void rebuild();
  void selectNearest();
  void draw(bool keepPeriods = false);
  void projectSites(const SurveyCoordinates &coordinates);
  void updateSharedMap();
  void highlightStation();
  class Overlay;
  QPointer<Overlay> overlay;
  QPointer<QCustomPlot> sharedMap;
  SurveyCoordinates sharedCoordinates;
  QHash<QString, QPointF> sitePositions;
  SharedMapInteraction sharedInteraction;
  QPoint sharedPress;
  std::shared_ptr<MTSurveyData> survey;
  QComboBox *family;
  std::array<ComponentChecks *, 3> components;
  QSpinBox *count;
  QListWidget *stations;
  QCheckBox *errors;
  QLabel *status;
  StationSelection::Label *referenceLabel;
  QCustomPlot *map = nullptr, *first, *second;
  MapBackground *background = nullptr;
};
#endif
