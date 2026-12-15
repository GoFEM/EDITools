#pragma once

#include "app/MainWindow.h"
#include "core/NativeMT.h"
#include "ui/workspace/WorkspaceView.h"
#include <QApplication>
#include <QDoubleSpinBox>
#include <QLabel>
#include <QLineEdit>
#include <QPushButton>
#include <QTableWidget>
#include <QTimer>
#include <cmath>
#include <sstream>

namespace UiFixtures {
void check(bool ok, const std::string &message);
void checkNear(double actual, double expected);

template<class T> T *widget(QWidget &parent, const char *name)
{
  auto *result = parent.findChild<T *>(name);
  if(!result) if(auto *view = dynamic_cast<WorkspaceView *>(&parent)) result = view->control<T>(name);
  check(result != nullptr, std::string("Missing control: ") + name);
  return result;
}

void map_gesture(QCustomPlot *plot, QPointF start, QPointF end, bool drag = false,
                 Qt::KeyboardModifiers modifiers = Qt::NoModifier);
bool discard_unsaved();
void file_action(QWidget &window, const char *name, const QStringList &paths);
void write(const QString &path, const std::string &contents);
void write_edi(const QString &path, const std::vector<double> &frequencies);
void write_project(const QString &path, const std::shared_ptr<MTSurveyData> &survey, unsigned version = 0);
std::string gofem_text(const std::vector<NativeMT::Observation> &rows);
double value(QCustomPlot &plot, int graph, double period);
void select_station(MainWindow &window, const QString &name);
QCheckBox *component_box(QCustomPlot &plot, int component);
void set_visibility(QCustomPlot &plot, int mask);
} // namespace UiFixtures
