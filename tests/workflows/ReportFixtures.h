#pragma once

#include "ui/SurveyReport.h"

class MainWindow;
class QDialog;

namespace UiFixtures {
QByteArray read_report(const QString &path);
void report_pages(const QString &path, unsigned expected);
void check_report_axes(const std::array<SurveyReport::Options::Axis, 4> &axes);
void export_report(MainWindow &window, const QString &path,
                   const std::array<SurveyReport::Options::Axis, 4> *expectedAxes = nullptr,
                   const std::function<void(QDialog &)> &configure = {}, int expectedPages = -1);
} // namespace UiFixtures
