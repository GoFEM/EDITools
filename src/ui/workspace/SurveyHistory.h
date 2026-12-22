#pragma once
#include "core/MTSurveyData.h"
#include <QUndoStack>
#include <functional>
#include <set>

// Record a completed transaction. The live survey keeps its identity on undo,
// including references to unaffected station objects held by plots.
class SurveyHistory {
public:
  using Names = std::set<std::string>;
  explicit SurveyHistory(std::function<void()> restored = {});
  void reset(std::shared_ptr<MTSurveyData> survey);
  bool recordMasks(const QString &description, const Names &stations = {});
  bool recordStations(const QString &description, const Names &stations);
  bool recordMarkers(const QString &description, const Names &stations, std::function<void()> refresh = {});
  bool recordActivity(const QString &description);
  bool recordRename(const QString &description, const std::string &before, const std::string &after);
  bool recordCoordinates(const QString &description);
  bool recordErrorFloor(const QString &description);
  bool recordDecimation(const QString &description);
  bool recordTerrain(const QString &description, std::function<void()> refresh = {});
  const QUndoStack &stack() const { return commands; }
  QUndoStack &stack() { return commands; }
  std::shared_ptr<MTSurveyData> original() const;
  std::shared_ptr<const MTSurveyData> snapshot() const;

private:
  using Exchange = std::function<void(MTSurveyData &, MTSurveyData &)>;
  class Command;
  bool push(const QString &description, Exchange exchange, std::function<void()> refresh = {});
  QUndoStack commands;
  std::shared_ptr<MTSurveyData> survey;
  std::shared_ptr<const MTSurveyData> initial;
  mutable std::shared_ptr<const MTSurveyData> cached;
  MTSurveyData previous;
  std::function<void()> restored;
};
