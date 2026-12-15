#pragma once
#include "app/ProjectFile.h"
#include <QJsonArray>
#include "ui/workspace/SurveyHistory.h"

// Each survey window owns one session. View state is compared only at save
// and close boundaries, never while dragging or rendering a plot.
class ProjectSession {
public:
  explicit ProjectSession(std::function<void()> restored) : history(std::move(restored)) {}
  void replace(const QString &path, ProjectFile::Contents &loaded);
  void save(const QString &path, const ProjectFile::PlotOptions &plots, const QJsonObject &workspace);
  void rememberSavedView(const ProjectFile::PlotOptions &plots, const QJsonObject &workspace);
  bool modified(const ProjectFile::PlotOptions &plots, const QJsonObject &workspace) const;
  void addResponse(const std::string &name, MTSurveyData response);

  QString path;
  std::shared_ptr<MTSurveyData> survey;
  std::map<std::string, MTSurveyData> responses;
  SurveyHistory history;
private:
  QByteArray savedPlots;
  QJsonArray savedViews;
  bool responsesChanged = false;
};
