#pragma once

#include "core/Dispersion.h"
#include "ui/workspace/WorkspaceView.h"

class CausalityWindow final : public WorkspaceView {
public:
  explicit CausalityWindow(QWidget *parent, const Dispersion::Options &options = {});
  ~CausalityWindow() override;
  void selectStation(const QString &name) override;
  void restoreViewState(const QJsonObject &state) override;
  void inspect(const QString &name, RealDataType component, bool phase, double frequency,
               const Dispersion::Options &options);

private:
  void refreshData(const std::shared_ptr<MTSurveyData> &survey, const Responses &) override;
  bool hasDeferredPlots() const override;
  struct Impl;
  std::unique_ptr<Impl> impl;
};
