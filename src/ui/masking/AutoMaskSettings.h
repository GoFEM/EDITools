#pragma once
#include "core/AutoMask.h"
#include <QObject>
#include <QStringList>
class QCheckBox;
class QDoubleSpinBox;
class QSpinBox;
class WorkspaceView;

// Shared settings editor for station workflow and detailed batch review.
class AutoMaskSettings : public QObject {
  Q_OBJECT
public:
  AutoMaskSettings(const AutoMask::Options &options, WorkspaceView &view);
  AutoMask::Options options() const;
  void setOptions(const AutoMask::Options &options);
  static QStringList criterionNames();
  static QStringList criterionHelp();
signals:
  void changed();
private:
  void updateVisibility();
  WorkspaceView &view;
  AutoMask::Options initial;
  std::array<QCheckBox *, 4> components;
  std::array<QCheckBox *, AutoMask::criterionCount> criteria;
  std::array<QDoubleSpinBox *, AutoMask::criterionCount> thresholds;
  QSpinBox *votes, *neighbours, *density;
  QDoubleSpinBox *gap, *radius, *tolerance, *departure, *agreement, *rhoError, *phaseError,
    *tipperError, *tipperDeparture, *tipperAgreement;
};
