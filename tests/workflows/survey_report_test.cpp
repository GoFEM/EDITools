#include "UiFixtures.h"
#include "ReportFixtures.h"
#include <QProcess>
#include <QStandardPaths>
#include <iomanip>

namespace {
using namespace UiFixtures;

void survey_reports(const QString &directory)
{
  // Period counts distinguish complete tensors, partial components, masks, and
  // missing values without counting real/imaginary parts as separate periods.
  const auto layoutInput = directory + "/report-periods.gofem";
  std::ostringstream layout;
  for(int f: {1, 16}) for(const auto *type: {"RealZxx", "ImagZxx", "RealZxy", "ImagZxy", "RealZyx", "ImagZyx", "RealZyy", "ImagZyy"})
    layout << type << ' ' << f << " Plane_wave LAYOUT 0 0\n";
  layout << "RealZxy 2 Plane_wave LAYOUT 1 .1\nImagZxy 2 Plane_wave LAYOUT 1 .1\n"
            "RealZyx 2 Plane_wave LAYOUT 1 .1\nImagZyx 2 Plane_wave LAYOUT 1 .1\n"
            "RealZxx 4 Plane_wave LAYOUT 1 .1\nRealTzx 8 Plane_wave LAYOUT 0 0\n";
  write(layoutInput, layout.str());
  MTSurveyData layoutSurvey; layoutSurvey.load_from_gofem(layoutInput.toStdString());
  auto &layoutStation = layoutSurvey.get_station_data("LAYOUT");
  layoutStation.set_data_mask(RealZxx, 4., false); layoutStation.set_data_mask(RealZxx, 16., false);
  const auto summary = SurveyReport::summarize_periods(layoutStation);
  check(summary.counts[0] == std::array<unsigned, 4>{{1, 2, 1, 1}}, "Wrong full/partial/masked/missing impedance period counts");
  check(summary.counts[1] == std::array<unsigned, 4>{{0, 1, 0, 4}}, "A lone finite tipper scalar must count as one partial period");
  check(summary.periods.size() == 5 && summary.periods.at(1.)[0] == SurveyReport::PeriodState::Full &&
        summary.periods.at(.25)[0] == SurveyReport::PeriodState::Masked, "Coverage must retain exact periods and all-masked entries");
  for(const auto &counts: summary.counts) check(counts[0] + counts[1] + counts[2] + counts[3] == 5, "Period categories must be exhaustive and disjoint");
  layoutStation.set_active(false);
  const auto disabledSummary = SurveyReport::summarize_periods(layoutStation);
  check(disabledSummary.counts[0] == std::array<unsigned, 4>{{0, 0, 4, 1}}, "Disabled periods must remain distinct from absent data");
  const auto input = directory + "/report-input.gofem";
  write(input, "RealZxy 1 Plane_wave MAP .002 .0001\nImagZxy 1 Plane_wave MAP .002 .0001\n"
               "RealZxy 2 Plane_wave MAP .003 .0001\nImagZxy 2 Plane_wave MAP .003 .0001\n"
               "RealTzx 1 Plane_wave NO_LOCATION .1 .01\nImagTzx 1 Plane_wave NO_LOCATION .2 .01\n");
  MTSurveyData survey; survey.load_from_gofem(input.toStdString());
  survey.get_station_data("MAP").set_position({{55., 9., 100.}});
  survey.get_station_data("MAP").set_data_mask(RealZxy, 2., false);
  survey.get_station_data("NO_LOCATION").set_position({{NAN, NAN, NAN}});
  survey.set_active_flag("NO_LOCATION", false);
  const auto masks = survey.get_station_data("MAP").impedance_mask();
  SurveyReport::Options options;
  std::vector<unsigned> progress;
  const auto all = directory + "/report-all.pdf";
  check(SurveyReport::write_pdf(all, survey, nullptr, options, [&](unsigned done, unsigned total) {
    check(total == 3, "Report progress has wrong page total"); progress.push_back(done); return true;
  }), "Report export failed");
  report_pages(all, 3); check(progress == std::vector<unsigned>({0, 1, 2, 3}), "Report progress missing pages");
  options.includeDisabled = false; options.responseName = "GoFEM response";
  options.errorBars = false; options.components[0].fill(false);
  MTSurveyData response; response.load_from_gofem(input.toStdString());
  const auto enabled = directory + "/report-enabled.pdf";
  check(SurveyReport::write_pdf(enabled, survey, &response, options), "Response report export failed"); report_pages(enabled, 2);
  const auto original = read_report(enabled);
  auto fixedOptions = options; fixedOptions.includeDisabled = true;
  fixedOptions.axes = {{{false, 10., 100.}, {true, 1234., 5678.}, {false, -.3, .3}, {false, -5., 5.}}};
  unsigned checkedPages = 0;
  check(SurveyReport::write_pdf(directory + "/report-ranges.pdf", survey, &response, fixedOptions, [&](unsigned done, unsigned) {
    if(done >= 2) { check_report_axes(fixedOptions.axes); ++checkedPages; }
    return true;
  }), "Fixed range export failed");
  check(checkedPages == 2, "Fixed ranges must persist across all station pages, including empty panels");
  check(!SurveyReport::write_pdf(enabled, survey, nullptr, options, [](unsigned done, unsigned) { return done < 1; }), "Report cancellation ignored");
  check(read_report(enabled) == original, "Cancellation replaced existing report");
  check(!survey.is_active("NO_LOCATION") && survey.get_station_data("MAP").impedance_mask() == masks, "Report changed source masks");
  auto selected = options; selected.overview = false; selected.stationPages = false;
  selected.phaseTensorMaps = true; selected.inductionMaps = true; selected.mapPeriods = {1., .5, 1.};
  selected.mapData = SurveyReport::Options::MapData::Both; selected.mapSettings.imaginary = true;
  unsigned mapPages = 0;
  check(SurveyReport::write_pdf(directory + "/report-maps.pdf", survey, &response, selected, [&](unsigned done, unsigned total) {
    check(total == 4, "Map periods should deduplicate and combine layers for each dataset");
    if(done) {
      ++mapPages; QCustomPlot *plot = nullptr;
      for(auto *top: QApplication::topLevelWidgets()) if(top->objectName() == "periodMapWindow") plot = top->findChild<QCustomPlot *>("periodMapPlot");
      check(plot, "Map renderer missing");
      check(plot->findChild<QCPItemLine *>("mapReferenceArrow"), "Combined map omitted the induction reference");
    }
    return true;
  }), "Map-only export failed");
  check(mapPages == 4, "Map-only progress missing pages"); report_pages(directory + "/report-maps.pdf", 4);
  // Inspect actual PDF text and metadata when Poppler tools are available.
  // Include all page types and paths from both platforms, regardless of host OS.
  const auto pdfText = QStandardPaths::findExecutable("pdftotext"), pdfInfo = QStandardPaths::findExecutable("pdfinfo");
  if(!pdfText.isEmpty() && !pdfInfo.isEmpty()) {
    auto privacy = selected; privacy.overview = true; privacy.stationPages = true; privacy.mapPeriods = {1.};
    for(const auto &label: QStringList{"/home/private-report-user/results/response.dat",
        "C:\\Users\\private-report-user\\results\\response.dat", "\\\\private-report-host\\results\\response.dat"}) {
      privacy.responseName = label;
      const auto path = directory + "/private-report-output.pdf";
      check(SurveyReport::write_pdf(path, survey, &response, privacy), "Privacy report export failed");
      for(const auto &tool: {pdfText, pdfInfo}) {
        QProcess process;
        process.start(tool, tool == pdfText ? QStringList{path, "-"} : QStringList{path});
        check(process.waitForFinished(10000) && process.exitStatus() == QProcess::NormalExit && process.exitCode() == 0, "Cannot inspect PDF privacy");
        const auto content = process.readAllStandardOutput();
        check(!content.contains("private-report-") && !content.contains("Source:") && !content.contains(directory.toUtf8()) &&
              !content.contains("/home/") && !content.contains("C:\\Users") && !content.contains("/mnt/"), "Local path or machine details leaked into PDF");
        if(tool == pdfText) check(content.contains("response.dat"), "Public response label missing from PDF");
      }
    }
  }
  selected.mapPeriods = {0.}; bool invalid = false;
  try { SurveyReport::write_pdf(enabled, survey, &response, selected); } catch(const std::invalid_argument &) { invalid = true; }
  check(invalid && read_report(enabled) == original, "Invalid map selection replaced destination");
  selected.mapPeriods = {1.}; invalid = false;
  try { SurveyReport::write_pdf(enabled, survey, nullptr, selected); } catch(const std::invalid_argument &) { invalid = true; }
  check(invalid, "Response maps accepted absent response");
  auto arrows = fixedOptions; arrows.overview = false; arrows.tipperArrows = true;
  arrows.components[2][1] = false; arrows.components[2][3] = false;
  check(SurveyReport::write_pdf(directory + "/report-arrows.pdf", survey, &response, arrows), "Repeated arrow station pages failed");
  report_pages(directory + "/report-arrows.pdf", 2);
  auto lines = options; lines.overview = false;
  check(SurveyReport::write_pdf(directory + "/report-lines.pdf", survey, nullptr, lines), "Station-only line export failed");
  report_pages(directory + "/report-lines.pdf", 1);
  const auto gapsPath = directory + "/tipper-gaps.gofem";
  write(gapsPath, "RealTzx 1 Plane_wave GAP .1 .01\nRealTzx 2 Plane_wave GAP .2 .02\nRealTzx 4 Plane_wave GAP .3 .03\n");
  MTSurveyData gaps; gaps.load_from_gofem(gapsPath.toStdString()); gaps.get_station_data("GAP").set_data_mask(RealTzx, 2., false);
  bool checkedGaps = false;
  check(SurveyReport::write_pdf(directory + "/tipper-gaps.pdf", gaps, nullptr, lines, [&](unsigned done, unsigned) {
    if(!done) return true;
    for(auto *top: QApplication::topLevelWidgets()) if(top->objectName() == "surveyReportPlot2") {
      auto *plot = dynamic_cast<QCustomPlot *>(top); const auto data = plot->graph(0)->data();
      check(data->size() == 3 && std::isnan(data->at(1)->value), "Masked tipper period did not break its line");
      for(int i = 0; i < plot->plottableCount(); ++i) {
        auto *bars = dynamic_cast<QCPErrorBars *>(plot->plottable(i));
        if(bars && bars->dataPlottable() == plot->graph(0)) {
          check(bars->data()->size() == 3 && std::isnan(bars->data()->at(1).errorPlus), "Mask gap shifted error bars");
          checkNear(bars->data()->at(0).errorPlus, .03); checkNear(bars->data()->at(2).errorPlus, .01); checkedGaps = true;
        }
      }
    }
    return true;
  }), "Tipper gap export failed"); check(checkedGaps, "Tipper line uncertainties were not inspected");
  survey.set_active_flag("MAP", false);
  bool rejected = false;
  try { SurveyReport::write_pdf(enabled, survey, nullptr, options); } catch(const std::runtime_error &) { rejected = true; }
  check(rejected && read_report(enabled) == original, "Empty selection must preserve existing destination");
}

} // namespace

void runTest(const QString &directory)
{
  survey_reports(directory);
}
