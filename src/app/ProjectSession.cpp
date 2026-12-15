#include "app/ProjectSession.h"

namespace {
// Preserve navigation and zoom in a saved project, but merely inspecting
// another station, switching tabs or resizing the window needn't prompt.
QJsonArray persistentViews(const QJsonObject &workspace)
{
  QJsonArray views;
  for(const auto &item : workspace.value("views").toArray()) {
    auto entry = item.toObject();
    auto state = entry.value("state").toObject();
    for(const auto *key : {"plots", "splitters", "splitter", "tabs"}) state.remove(key);
    if(entry.value("type") == "tf")
      for(const auto *key : {"station", "response", "responses", "navigator"}) state.remove(key);
    entry["state"] = state;
    views.append(entry);
  }
  return views;
}
}

void ProjectSession::replace(const QString &file, ProjectFile::Contents &loaded)
{
  path = file;
  survey = std::move(loaded.survey);
  responses = std::move(loaded.responses);
  history.reset(survey);
}

void ProjectSession::save(const QString &file, const ProjectFile::PlotOptions &plots, const QJsonObject &workspace)
{
  ProjectFile::save(file, survey, responses, plots, workspace);
  path = file;
  rememberSavedView(plots, workspace);
}

void ProjectSession::rememberSavedView(const ProjectFile::PlotOptions &plots, const QJsonObject &workspace)
{
  savedPlots = ProjectFile::plotState(plots);
  savedViews = persistentViews(workspace);
  history.stack().setClean();
  responsesChanged = false;
}

bool ProjectSession::modified(const ProjectFile::PlotOptions &plots, const QJsonObject &workspace) const
{
  return survey && (path.isEmpty() || responsesChanged || !history.stack().isClean() ||
                    savedPlots != ProjectFile::plotState(plots) || savedViews != persistentViews(workspace));
}

void ProjectSession::addResponse(const std::string &name, MTSurveyData response)
{
  responses[name] = std::move(response);
  responsesChanged = true;
}
