#pragma once
#include "core/AutoMask.h"
class QWidget;
class SurveyHistory;

// Review a single analysis pass, then apply checked candidates. Caller records history.
bool reviewAutoMasks(QWidget *parent, MTSurveyData &survey, const std::set<std::string> &selected,
                     bool linkTensorMasks, const ImpedanceAnalysis::RhoPlusOptions &rhoPlus = {},
                     AutoMask::Options *preferences = nullptr, bool *pairPreference = nullptr);

#include "ui/workspace/WorkspaceView.h"
#include <memory>
#include <functional>
class AutoMaskReview : public WorkspaceView {
  Q_OBJECT
public:
  AutoMaskReview(QWidget *parent, std::shared_ptr<MTSurveyData> survey, std::set<std::string> selected,
                 bool link, const AutoMask::Options &options, bool paired, std::function<void()> changed,
                 SurveyHistory *history = nullptr);
  ~AutoMaskReview() override;
  void setData(std::shared_ptr<MTSurveyData> survey);
  void selectStation(const QString &name) override;
  void analyzeCurrent();
  AutoMask::Options options() const;
  bool paired() const;
  QJsonObject saveViewState() const override;
  void restoreViewState(const QJsonObject &state) override;
signals:
  void inspectPolarity(const QString &name, const QString &evidence);
  void inspectDispersion(const QString &name, int component, bool phase, double frequency);
  void openSource(std::shared_ptr<MTSurveyData> source);
private:
  void refreshData(const std::shared_ptr<MTSurveyData> &survey, const Responses &) override { setData(survey); }
  struct Impl;
  std::unique_ptr<Impl> impl;
};
