#pragma once
#include "core/AutoMask.h"
#include <QObject>
#include <QStringList>
class QCheckBox;
class QComboBox;
class QDoubleSpinBox;
class QLineEdit;
class QLabel;
class QPushButton;
class QSpinBox;
class WorkspaceView;

// Shared settings editor for station workflow and detailed batch review.
class AutoMaskSettings : public QObject {
  Q_OBJECT
public:
  AutoMaskSettings(const AutoMask::Options &options, WorkspaceView &view);
  AutoMask::Options options() const;
  void setOptions(const AutoMask::Options &options);
  void setTipperFloor(double value);
  static QStringList criterionNames();
  static QStringList criterionHelp();
signals:
  void changed();
private:
  void setSensitivity(const AutoMask::Options &options);
  void updateControls();
  void loadReference(bool edi);
  WorkspaceView &view;
  QComboBox *preset;
  QComboBox *policy, *tipperAction;
  QCheckBox *sourceErrors, *shapes, *bandFits, *tipperPeaks, *polarity;
  QCheckBox *realImaginary, *amplitudePhase, *dispersionEdges;
  QDoubleSpinBox *dispersionSigma, *dispersionEdge;
  QLineEdit *extremeError;
  QSpinBox *bandSamples;
  QDoubleSpinBox *bandGap, *bandSpan, *bandFraction, *bandSigma, *peakDifference, *peakSigma, *peakSpacing;
  QLabel *tipperLimit, *coverage;
  QPushButton *mainEdi, *delivery, *clearReferences;
  double floor = 0.;
  std::shared_ptr<const AutoMask::ReferenceData> references;
  QCheckBox *multiscale, *empiricalScatter;
  std::array<QCheckBox *, 4> components;
  std::array<QCheckBox *, AutoMask::criterionCount> criteria;
  std::array<QDoubleSpinBox *, AutoMask::criterionCount> thresholds;
  QSpinBox *votes, *highConfidence, *neighbours, *density;
  QDoubleSpinBox *gap, *radius, *tolerance, *departure, *agreement, *rhoError, *phaseError,
    *tipperError, *tipperDeparture, *tipperAgreement;
};
