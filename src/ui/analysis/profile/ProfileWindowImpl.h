#pragma once

#include "ui/analysis/profile/ProfileWindow.h"
#include "ui/maps/SharedMapInteraction.h"
#include "ui/plots/ProfilePlots.h"

class MapBackground;
class QCheckBox;
class QDoubleSpinBox;
class QLabel;
class QPushButton;
class QSplitter;
class QTableWidget;
class QVBoxLayout;

struct ProfileWindow::Impl {
  using Point = ProfileAnalysis::Point;
  Impl(ProfileWindow *owner, std::function<void(std::shared_ptr<MTSurveyData>)> callback,
       QCustomPlot *shared);
  ~Impl();
  ProfileWindow *owner;
  std::function<void(std::shared_ptr<MTSurveyData>)> extracted;
  std::shared_ptr<MTSurveyData> survey;
  std::map<QString, const MTSurveyData *> responses;
  SurveyCoordinates coordinates;
  std::vector<ProfileAnalysis::Station> stations;
  std::vector<ProfileAnalysis::Offset> offsets;
  std::vector<Point> vertices;
  bool automaticDistance = true, updatingPlots = false;
  double stationSpacing = 1.;

  // The embedded view draws on the survey map. A separate UTM plot is needed only for PDF output.
  struct CorridorMap : QCustomPlot {
    explicit CorridorMap(QWidget *parent = nullptr);
    void refresh(const Impl &profile);
    void fit(const std::vector<ProfileAnalysis::Station> &stations);
    class Corridor;
    Corridor *corridor;
    MapBackground *background;
    QCPCurve *line;
    QList<QCPGraph *> markerGraphs;
  };
  class SharedProfileOverlay;
  CorridorMap *map = nullptr;
  int mapLayers = 0;
  QCheckBox *names = nullptr;
  QPointer<QCustomPlot> sharedMap;
  QPointer<SharedProfileOverlay> sharedOverlay;
  SurveyCoordinates sharedCoordinates;
  SharedMapInteraction sharedInteraction;
  QPoint press;
  QString selectedStation;

  void setupMap(QVBoxLayout *layout);
  void configureMap();
  void deactivateSharedMap();
  void updateSharedMap();
  void updateMap();
  void fitMap();
  QPolygonF toSharedMap(const std::vector<Point> &points) const;

  QComboBox *dataset, *vertical, *periodMin, *periodMax, *palette, *quantities, *tensorColor, *roseBand,
      *bins;
  QCheckBox *drawing, *cells, *equalStations, *filterTensor;
  std::array<QCheckBox *, 3> directions;
  QDoubleSpinBox *distance, *gap, *rhoMin, *rhoMax, *phaseMin, *phaseMax, *tensorMin, *tensorMax, *glyphSize,
      *skew, *ellipticity;
  QTableWidget *table;
  QLabel *status, *coordinateLabel;
  QPushButton *extractButton, *csvButton, *pdfButton;
  std::array<ProfileSectionPlot *, 4> sections;
  ProfileSectionPlot *tensors;
  ProfileRosePlot *roses;
  QCheckBox *rotate;
  QComboBox *strikeMode;
  QDoubleSpinBox *strikeAngle;
  QPushButton *swapStrike;
  QLabel *strikeInfo;
  ProfileAnalysis::Strike inferredStrike;
  bool swappedStrike = false, manualStrikeSet = false;
  double manualStrike = 0., rotation = 0.;

  void buildControls();
  void buildAppearance();
  void buildStrikeControls();
  void buildDisplay(QSplitter *split);
  void periods();
  void bands();
  void defaultDistance();
  void highlight(const QString &name, bool notify = true);
  void select();
  const MTSurveyData *source() const;
  bool inRoseBand(double period) const;
  bool tensorForStrike(const MTMapData::PhaseTensor &tensor) const;
  QString frame() const;
  void updateStrike(double low, double high);
  void plots(bool fit);
  void extractSurvey();
  void saveCsv();
  void savePdf();
};
