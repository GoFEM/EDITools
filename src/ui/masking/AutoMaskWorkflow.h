#pragma once
#include "ui/masking/AutoMaskJob.h"
#include <QCache>
#include <QObject>
#include <memory>
class QAction;
class QLabel;
class QMainWindow;
class QTimer;
class MTDataPlot;
class SurveyHistory;
class AutoMaskSettings;
class WorkspaceView;

// Owns auto-mask review state; numerical checks and edit plans live in AutoMask.
class AutoMaskWorkflow : public QObject {
  Q_OBJECT
public:
  AutoMaskWorkflow(QMainWindow &window, SurveyHistory &history,
                   const std::vector<std::shared_ptr<MTDataPlot>> &plots, QAction *linkTensorMasks);
  WorkspaceView *settingsView() const { return settingsWorkspace; }
  QWidget *reviewBanner() const { return banner; }
  AutoMask::Options currentOptions() const { return options; }
  void setOptions(const AutoMask::Options &value) {
    options = value;
    syncOptions();
    optionsChanged();
  }
  void resetOptions() { setOptions({}); }
  bool pairDiagonals() const;
  void setData(std::shared_ptr<MTSurveyData> survey, const QString &station);
  void setSelection(std::set<std::string> stations, int row, int rowCount);
signals:
  void masksApplied();
  void settingsRequested();
  void reviewRequested();
  void findingsRequested();
  void navigateRequested(int direction);
private:
  void refresh();
  void analyseCurrent();
  void present(const AutoMask::Result &result);
  void optionsChanged();
  void updateActions();
  void syncOptions();
  void applyCurrent(bool next);
  void applySelected();
  void review();
  void paint(const AutoMask::Edits &edits, const AutoMask::Result *review = nullptr);
  QMainWindow &window;
  SurveyHistory &history;
  std::vector<std::shared_ptr<MTDataPlot>> plots;
  std::shared_ptr<MTSurveyData> survey;
  std::string current;
  std::set<std::string> selected;
  bool hasPrevious = false, hasNext = false;
  AutoMask::Options options;
  AutoMaskSettings *settingsEditor = nullptr;
  WorkspaceView *settingsWorkspace = nullptr;
  AutoMask::Edits pending;
  QAction *preview, *settings, *details, *previous, *next, *apply, *applyNext, *batch, *pair, *link;
  std::array<QAction *, AutoMask::criterionCount> criteria;
  std::array<QAction *, 4> components;
  QLabel *status;
  QWidget *banner;
  QLabel *bannerText;
  QTimer *timer;
  AutoMaskJob job;
  std::shared_ptr<const MTSurveyData> snapshot;
  QCache<QString, AutoMask::Result> previews{8192};
  bool busy = false;
};
