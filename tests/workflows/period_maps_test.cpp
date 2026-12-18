#include "UiFixtures.h"
#include "ui/maps/MapBackground.h"
#include "ui/analysis/PeriodMapWindow.h"
#include "core/FitStatistics.h"
#include "core/MTMapData.h"
#include "ui/SurveyReport.h"
#include <QDataStream>
#include <QDir>
#include <QJsonArray>
#include <iomanip>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/serialization/array.hpp>
#include <boost/serialization/complex.hpp>
#include <boost/serialization/shared_ptr.hpp>
#include <boost/serialization/vector.hpp>

namespace {
using namespace UiFixtures;

void map_backgrounds(const QString &directory)
{
  struct EnvironmentGuard {
    QByteArray previous = qgetenv("EDITOOLS_MAP_DATA_DIR");
    ~EnvironmentGuard() { if(previous.isNull()) qunsetenv("EDITOOLS_MAP_DATA_DIR"); else qputenv("EDITOOLS_MAP_DATA_DIR", previous); }
  } restoreEnvironment;
  qputenv("EDITOOLS_MAP_DATA_DIR", (directory + "/no-map-data").toUtf8());
  check(MapBackground::availableLayers() == 0, "Missing external data should disable geography");
  QWidget parent;
  auto *menu = MapBackground::button(&parent, 15, [](int) {})->menu();
  for(auto *action: menu->actions()) if(action->isCheckable() && action->data().toInt() <= 8) check(!action->isEnabled() && !action->isChecked(), "Unavailable layer action enabled");
  // Synthetic geometry keeps tests independent of optional third-party datasets.
  const auto maps = directory + "/external-maps"; check(QDir().mkpath(maps), "Cannot create test maps");
  QByteArray raw; QDataStream output(&raw, QIODevice::WriteOnly);
  output.setByteOrder(QDataStream::LittleEndian); output.setFloatingPointPrecision(QDataStream::SinglePrecision);
  output << quint32(1) << quint32(3) << float(-113.1) << float(37.9) << float(-113.) << float(38.) << float(-112.9) << float(38.1);
  for(const auto *name: {"coast", "countries", "states", "rivers", "lakes"}) {
    QFile file(maps + "/" + name + ".bin"); check(file.open(QIODevice::WriteOnly), "Cannot write test map"); file.write(qCompress(raw));
  }
  const auto corrupt = directory + "/corrupt-maps"; check(QDir().mkpath(corrupt), "Cannot create corrupt fixture");
  QFile broken(corrupt + "/coast.bin"); check(broken.open(QIODevice::WriteOnly), "Cannot create broken geometry");
  broken.write(qCompress(raw.left(8))); broken.close();
  qputenv("EDITOOLS_MAP_DATA_DIR", corrupt.toUtf8());
  check(MapBackground::availableLayers() == 0, "Truncated external data accepted");
  qputenv("EDITOOLS_MAP_DATA_DIR", maps.toUtf8());
  check(MapBackground::availableLayers() == 15, "External geometry not detected");

  QCustomPlot plot; plot.resize(800, 600);
  auto *background = new MapBackground(&plot);
  plot.xAxis->setRange(-125., -65.); plot.yAxis->setRange(25., 55.);
  auto render = [&] { return plot.toPixmap(800, 600).toImage(); };
  check(background->layers() == 15, "Available offline layers are not enabled by default");
  auto *defaults = MapBackground::button(&parent, background->layers(), [](int) {})->menu();
  for(auto *action: defaults->actions()) if(action->isCheckable())
    check(action->isChecked() == (action->data().toInt() <= 8), "Default layer controls differ from the map or enable online tiles");
  background->setLayers(0);
  const auto empty = render(); const auto x = plot.xAxis->range(), y = plot.yAxis->range();
  for(int layer: {1, 2, 4, 8}) {
    background->setLayers(layer);
    check(render() != empty, "External geography layer rendered no lines");
    check(plot.xAxis->range() == x && plot.yAxis->range() == y && plot.graphCount() == 0 && plot.itemCount() == 0,
          "Geography changed plot ranges or data items");
  }
  background->setLayers(0); check(render() == empty, "Disabling layers left geography behind");
  // A known state-boundary vertex must align with the station projection in
  // degrees, UTM metres, and centred UTM kilometres, including a southern zone.
  QFile file(maps + "/states.bin"); check(file.open(QIODevice::ReadOnly), "Missing test states");
  QDataStream input(qUncompress(file.readAll())); input.setByteOrder(QDataStream::LittleEndian); input.setFloatingPointPrecision(QDataStream::SinglePrecision);
  quint32 count; input >> count; std::array<double, 3> location{{NAN, NAN, 0.}};
  for(quint32 i = 0; i < count && !std::isfinite(location[0]); ++i) {
    quint32 size; input >> size;
    for(quint32 j = 0; j < size; ++j) {
      float lon, lat; input >> lon >> lat;
      if(lat > 36. && lat < 40. && lon > -115. && lon < -111.) location = {{lat, lon, 0.}};
    }
  }
  check(std::isfinite(location[0]), "No test boundary vertex");
  for(int mode = 0; mode < 5; ++mode) {
    SurveyCoordinates coordinates;
    // Continental surveys can place a valid station more than 30 degrees from
    // the common zone's central meridian; its background must still align.
    if(mode) coordinates = SurveyCoordinates::calculate({location}, mode == 4 ? 19 : 12, mode != 3, mode >= 2);
    const double scale = mode >= 2 ? .001 : 1.;
    const auto point = coordinates.transform({location}).front();
    const double extent = mode == 0 ? .015 : (mode >= 2 ? 1. : 1000.);
    plot.xAxis->setRange(point[1] * scale - extent, point[1] * scale + extent);
    plot.yAxis->setRange(point[0] * scale - extent, point[0] * scale + extent);
    background->setCoordinates(coordinates, scale); background->setLayers(MapBackground::States);
    plot.clearPlottables(); plot.clearItems(); const auto image = render();
    const int px = qRound(plot.xAxis->coordToPixel(point[1] * scale)), py = qRound(plot.yAxis->coordToPixel(point[0] * scale));
    bool hit = false;
    for(int dx = -3; dx <= 3; ++dx) for(int dy = -3; dy <= 3; ++dy) {
      const auto color = image.pixelColor(px + dx, py + dy);
      hit |= color.blue() > color.red() + 3 && color.red() < 230;
    }
    check(hit, "Boundary vertex misaligned with coordinate frame/origin/units");
  }
  check(plot.savePdf(directory + "/geography.pdf"), "Geography PDF failed");
}

void map_viewport(const std::shared_ptr<MTSurveyData> &survey)
{
  PeriodMapWindow map(nullptr);
  map.setData(survey, {});
  map.show();
  QApplication::processEvents();
  auto *plot = widget<QCustomPlot>(map, "periodMapPlot");
  const auto visible = [&] {
    int count = 0;
    for(const auto &point: *widget<QCPGraph>(*plot, "mapStations")->data())
      if(plot->xAxis->range().contains(point.key) && plot->yAxis->range().contains(point.value)) ++count;
    return count;
  };
  // Older projects stored just the four bounds, even if an inactive map
  // still had absolute UTM coordinates after the survey was centred.
  const auto x = plot->xAxis->range(), y = plot->yAxis->range();
  const QJsonObject oldPlots{{"periodMapPlot", QJsonArray{QJsonArray{x.lower, x.upper, y.lower, y.upper}}}};
  survey->set_coordinates(SurveyCoordinates::calculate(survey->geographic_locations(), 32, true, true));
  map.setData(survey, {});
  map.restoreViewState({{"plots", oldPlots}});
  QApplication::processEvents();
  check(visible() == 3 && plot->property("phaseTensorCount").toInt() == 2,
        "Legacy absolute UTM bounds hid the centred period map");

  // A real zoom on one station must survive a short panel, a tall panel,
  // a period change and a project round trip without accumulating margins.
  const auto center = widget<QCPItemLine>(*plot, "inductionReal_A")->start->coords();
  plot->xAxis->setRange(center.x(), .4, Qt::AlignCenter);
  plot->yAxis->setRange(center.y(), .4, Qt::AlignCenter);
  plot->replot();
  const auto zoom = map.saveViewState();
  check(visible() == 1, "Expected a zoom on one station");
  const auto viewport = plot->viewport();
  for(int i = 0; i < 3; ++i) {
    plot->setViewport(QRect(0, 0, 1200, 160)); plot->replot();
    plot->setViewport(QRect(0, 0, 420, 950)); plot->replot();
  }
  plot->setViewport(viewport); plot->replot();
  widget<QPushButton>(map, "mapNextPeriod")->click();
  check(visible() == 1 && map.saveViewState()["plots"] == zoom["plots"],
        "Layout changes or period navigation expanded a deliberate map zoom");
  widget<QPushButton>(map, "mapFitView")->click();
  check(visible() == 3, "Fit view did not recover all stations");
  map.restoreViewState(zoom);
  QApplication::processEvents();
  check(visible() == 1, "Restoring a valid partial map reset the zoom");
  checkNear(plot->xAxis->range().center(), center.x());
  checkNear(plot->yAxis->range().center(), center.y());
  checkNear(plot->xAxis->range().size() / plot->axisRect()->width(),
            plot->yAxis->range().size() / plot->axisRect()->height());

  // A small origin shift still leaves a station inside the previous zoom.
  // New snapshots identify the old frame even in this overlapping case.
  auto shifted = survey->coordinates();
  shifted.origin_easting += 50.;
  survey->set_coordinates(shifted);
  map.setData(survey, {});
  map.restoreViewState(zoom);
  QApplication::processEvents();
  check(visible() == 3, "Reused a close-up from a different UTM origin");
}

void period_maps(const QString &directory)
{
  MTMapData::PhaseTensor tensor;
  const double degrees = 180. / std::acos(-1.);
  check(MTMapData::phase_tensor({{2., 0., 0., 1.}}, tensor), "Diagonal tensor rejected");
  checkNear(tensor.phiMax, std::atan(2.) * degrees); checkNear(tensor.phiMin, 45.);
  checkNear(tensor.axisRatio, .5); checkNear(tensor.azimuth, 0.); checkNear(tensor.skew, 0.);
  check(MTMapData::phase_tensor({{1.75, std::sqrt(3.) / 4., std::sqrt(3.) / 4., 1.25}}, tensor), "Rotated tensor rejected");
  checkNear(tensor.azimuth, 30.); checkNear(tensor.axisRatio, .5);
  check(MTMapData::phase_tensor({{2., 1., 0., 1.}}, tensor), "Non-symmetric tensor rejected");
  // The ellipse's major direction is the eigenvector of Phi * transpose(Phi).
  checkNear(tensor.azimuth, .5 * std::atan2(2., 4.) * degrees);
  check(MTMapData::phase_tensor({{2., 0., 0., -1.}}, tensor), "Negative determinant tensor rejected");
  checkNear(tensor.phiMin, -45.); checkNear(tensor.axisRatio, .5);
  check(MTMapData::phase_tensor({{1., 0., 0., 1.}}, tensor), "Isotropic tensor rejected");
  checkNear(tensor.axisRatio, 1.);
  check(!MTMapData::phase_tensor({{0., 0., 0., 0.}}, tensor) &&
        !MTMapData::phase_tensor({{1., NAN, 0., 1.}}, tensor), "Undefined tensor produced an ellipse");
  check(MTMapData::nearest_period({0., NAN, 1.0001, 1., .1}, 1., .001) == 3 &&
        MTMapData::nearest_period({1.0001}, 1., .001) == 0 &&
        MTMapData::nearest_period({1.0001}, 1., 0.) == -1 &&
        MTMapData::nearest_period({1.}, 10., .25) == -1, "Period matching exceeded the tolerance");

  const auto observedPath = directory + "/map-observed.txt", responsePath = directory + "/map-response.gofem";
  auto rows = [](const std::string &station, const std::string &frequency) {
    std::ostringstream text;
    for(const auto *row: {"impedance_xx real 0", "impedance_xx imag 0", "impedance_xy real 1", "impedance_xy imag 1",
                         "impedance_yx real -1", "impedance_yx imag -2", "impedance_yy real 0", "impedance_yy imag 0",
                         "induction_x real .2", "induction_x imag .05", "induction_y real .1", "induction_y imag -.1"})
      text << frequency << ' ' << station << ' ' << row << " .01\n";
    return text.str();
  };
  write(observedPath, rows("A", "1") + rows("B", "1") + rows("A", ".1") + "1 C induction_x real .2 .01\n");
  std::istringstream responseRows(rows("A", "1"));
  write(responsePath, gofem_text(NativeMT::read_observations(responseRows)));
  auto survey = std::make_shared<MTSurveyData>();
  survey->load_from_native_responses(observedPath.toStdString());
  survey->get_station_data("A").set_position({{55., 9., 100.}});
  survey->get_station_data("B").set_position({{55.01, 9., 100.}});
  survey->get_station_data("C").set_position({{55., 9.02, 100.}});
  map_viewport(std::make_shared<MTSurveyData>(*survey));
  std::map<std::string, MTSurveyData> responses;
  responses[responsePath.toStdString()].load_from_gofem(responsePath.toStdString());

  SurveyReport::Options reportOptions;
  reportOptions.overview = false; reportOptions.stationPages = false;
  reportOptions.phaseTensorMaps = true; reportOptions.inductionMaps = true;
  reportOptions.mapData = SurveyReport::Options::MapData::Both; reportOptions.mapPeriods = {1., 10.};
  reportOptions.mapSettings.imaginary = true; reportOptions.responseName = "GoFEM";
  check(SurveyReport::write_pdf(directory + "/report-map-values.pdf", *survey, &responses.begin()->second, reportOptions, [&](unsigned done, unsigned total) {
    check(total == 4, "Wrong combined map page count"); if(!done) return true;
    QCustomPlot *page = nullptr;
    for(auto *top: QApplication::topLevelWidgets()) if(top->objectName() == "periodMapWindow") page = top->findChild<QCustomPlot *>("periodMapPlot");
    check(page, "Missing report map");
    const unsigned tensors[]{2, 1, 1, 0}, vectors[]{2, 1, 1, 0};
    check(page->property("phaseTensorCount").toUInt() == tensors[done - 1] && page->property("realVectorCount").toUInt() == vectors[done - 1] &&
          page->property("imagVectorCount").toUInt() == vectors[done - 1], "Report map changed data, period or selected layers");
    return true;
  }), "Map data report failed");

  auto station = survey->get_station_data("A");
  const auto index = MTMapData::nearest_period(station.frequencies(), 1., 0.);
  std::array<double, 2> vector;
  check(MTMapData::phase_tensor(station, index, tensor), "Impedance-derived tensor rejected");
  checkNear(tensor.axisRatio, .5); checkNear(tensor.azimuth, 0.);
  station.set_data_mask(RealZxx, 1., false);
  check(!MTMapData::phase_tensor(station, index, tensor), "Masked impedance entered the tensor map");
  station.set_data_mask(RealZxx, 1., true);
  station.set_data_mask(PTxy, 1., false);
  check(!MTMapData::phase_tensor(station, index, tensor), "Masked tensor entered the map");
  station.set_data_mask(PTxy, 1., true);
  station.set_data(1., {RealZxx, RealZxy, RealZyx, RealZyy}, {1., 2., 2., 4.}, {.01, .01, .01, .01});
  check(!MTMapData::phase_tensor(station, index, tensor), "Singular real impedance produced an ellipse");
  station.set_data(1., {RealTzx, RealTzy}, {0., 0.}, {.01, .01});
  check(MTMapData::induction_vector(station, index, false, vector), "Valid zero vector rejected");
  checkNear(vector[0], 0.); checkNear(vector[1], 0.);
  station.set_data_mask(RealTzy, 1., false);
  check(!MTMapData::induction_vector(station, index, false, vector), "Incomplete vector was plotted");
  check(!MTMapData::induction_vector(survey->get_station_data("C"), 0, false, vector), "Missing east component treated as zero");
  MTStationData explicitTensor;
  explicitTensor.set_size(1, true); explicitTensor.set_frequencies({1.});
  explicitTensor.set_data(1., {PTxx, PTxy, PTyx, PTyy}, {2., 0., 0., 1.}, {.01, .01, .01, .01});
  check(MTMapData::phase_tensor(explicitTensor, 0, tensor), "Explicit phase tensor without impedance was rejected");

  int maskChanges = 0;
  PeriodMapWindow window(nullptr, [&] { ++maskChanges; });
  window.setData(survey, responses); window.show(); QApplication::processEvents();
  auto *plot = widget<QCustomPlot>(window, "periodMapPlot");
  auto *period = widget<QComboBox>(window, "mapPeriod");
  auto *dataset = widget<QComboBox>(window, "mapDataset");
  checkNear(period->currentData().toDouble(), 1.);
  check(period->count() == 2 && dataset->count() == 2 && plot->property("phaseTensorCount").toUInt() == 2,
        "Default period map coverage is incorrect");
  auto *ellipse = widget<QCPCurve>(*plot, "phaseTensor_A");
  checkNear(ellipse->property("axisRatio").toDouble(), .5);
  auto *arrow = widget<QCPItemLine>(*plot, "inductionReal_A");
  const QPointF center = arrow->start->coords(), delta = arrow->end->coords() - center;
  const double size = widget<QDoubleSpinBox>(window, "mapArrowSize")->value();
  checkNear(delta.x(), -.1 * size); checkNear(delta.y(), -.2 * size);
  const auto majorPoint = ellipse->data()->constBegin();
  checkNear(majorPoint->key, center.x());
  checkNear(majorPoint->value - center.y(), .5 * widget<QDoubleSpinBox>(window, "mapEllipseSize")->value());
  check(!plot->findChild<QCPItemLine *>("inductionReal_C"), "Incomplete station vector displayed");
  widget<QComboBox>(window, "mapArrowConvention")->setCurrentIndex(1);
  arrow = widget<QCPItemLine>(*plot, "inductionReal_A");
  checkNear((arrow->end->coords() + delta - center).manhattanLength(), 0.);
  widget<QDoubleSpinBox>(window, "mapArrowSize")->setValue(size * 2.);
  arrow = widget<QCPItemLine>(*plot, "inductionReal_A");
  checkNear((arrow->end->coords() + 2. * delta - center).manhattanLength(), 0.);
  widget<QCheckBox>(window, "mapImagArrows")->setChecked(true);
  arrow = widget<QCPItemLine>(*plot, "inductionImag_A");
  checkNear(arrow->end->coords().x() - center.x(), -.1 * size * 2.);
  checkNear(arrow->end->coords().y() - center.y(), .05 * size * 2.);
  widget<QCheckBox>(window, "mapRealArrows")->setChecked(false);
  check(!plot->findChild<QCPItemLine *>("inductionReal_A") && plot->findChild<QCPCurve *>("phaseTensor_A"),
        "Arrow visibility affected phase tensors");
  widget<QCheckBox>(window, "mapImagArrows")->setChecked(false);
  check(!plot->legend->visible(), "Tensor-only map retained an empty arrow legend");
  widget<QCheckBox>(window, "mapImagArrows")->setChecked(true);
  widget<QCheckBox>(window, "mapPhaseTensors")->setChecked(false);
  check(!plot->findChild<QCPCurve *>("phaseTensor_A") && plot->findChild<QCPItemLine *>("inductionImag_A"),
        "Tensor visibility affected imaginary arrows");
  widget<QCheckBox>(window, "mapPhaseTensors")->setChecked(true);
  check(!plot->findChild<QCPItemText *>("periodMapLabel_A"), "Station names should start hidden");
  widget<QCheckBox>(window, "mapStationNames")->setChecked(true);
  check(widget<QCPItemText>(*plot, "periodMapLabel_A")->text() == "A", "Station label toggle failed");
  widget<QComboBox>(window, "mapColorMap")->setCurrentText("Grayscale");
  widget<QCheckBox>(window, "mapReverseColors")->setChecked(true);
  widget<QDoubleSpinBox>(window, "mapColorMin")->setValue(10.);
  widget<QDoubleSpinBox>(window, "mapColorMax")->setValue(60.);
  auto *scale = dynamic_cast<QCPColorScale *>(plot->plotLayout()->element(1, 1));
  check(scale && scale->dataRange() == QCPRange(10., 60.) &&
        scale->gradient() == QCPColorGradient(QCPColorGradient::gpGrayscale).inverted(), "Map colors did not follow controls");
  check(widget<QCPCurve>(*plot, "phaseTensor_A")->brush().color() == QColor(Qt::black), "Color limits do not clip to palette endpoints");
  widget<QPushButton>(window, "mapNextPeriod")->click();
  checkNear(period->currentData().toDouble(), 10.);
  check(plot->property("phaseTensorCount").toUInt() == 1, "Unavailable period was extrapolated");
  widget<QPushButton>(window, "mapPreviousPeriod")->click();

  // Selection works on glyphs and on center dots after masking. Only this period changes.
  auto &observedA = survey->get_station_data("A");
  const int otherIndex = MTMapData::nearest_period(observedA.frequencies(), 10., 0.);
  auto *mask = widget<QPushButton>(window, "mapMask");
  auto *unmask = widget<QPushButton>(window, "mapUnmask");
  auto *group = widget<QComboBox>(window, "mapMaskGroup");
  check(!mask->isEnabled(), "Mask enabled without selected stations");
  widget<QCheckBox>(window, "mapSelectStations")->setChecked(true);
  auto selectedCount = [&] { return widget<QCPGraph>(*plot, "mapSelectedStations")->data()->size(); };
  auto centerPixel = [&] { return QPointF(plot->xAxis->coordToPixel(center.x()), plot->yAxis->coordToPixel(center.y())); };
  auto arrowTip = widget<QCPItemLine>(*plot, "inductionImag_A")->end->pixelPosition();
  map_gesture(plot, arrowTip, arrowTip);
  check(selectedCount() == 1 && mask->isEnabled(), "Clicking an arrow did not select its station");
  mask->click();
  check(maskChanges == 1 && !observedA.tipper_mask()[0][index] && !observedA.tipper_mask()[3][index] &&
        observedA.tipper_mask()[0][otherIndex] && observedA.impedance_mask()[0][index] &&
        !plot->findChild<QCPItemLine *>("inductionImag_A") && plot->findChild<QCPCurve *>("phaseTensor_A"),
        "Tipper masking changed other periods/components or left masked arrows");
  check(FitStatistics::compare(*survey, responses.begin()->second, FitStatistics::ErrorSource::Response).total.count == 8,
        "Tipper masking did not exclude all four scalars from statistics");
  group->setCurrentIndex(1); mask->click();
  check(!observedA.impedance_mask()[0][index] && !observedA.phase_tensor_mask()[0][index] && observedA.impedance_mask()[0][otherIndex],
        "Default linked PT map masking did not affect Z at the same period");
  unmask->click();
  window.setLinkTensorMasks(false); mask->click();
  check(!observedA.phase_tensor_mask()[0][index] && observedA.impedance_mask()[0][index] &&
        !plot->findChild<QCPCurve *>("phaseTensor_A"), "Tensor-only mask changed impedance or retained the ellipse");
  // Round-trip the same station masks that projects serialize.
  std::stringstream savedMasks;
  { boost::archive::binary_oarchive archive(savedMasks); archive << *survey; }
  MTSurveyData restoredMasks;
  { boost::archive::binary_iarchive archive(savedMasks); archive >> restoredMasks; }
  check(!restoredMasks.get_station_data("A").phase_tensor_mask()[0][index] &&
        !restoredMasks.get_station_data("A").tipper_mask()[0][index], "Map masks were lost on serialization");
  widget<QPushButton>(window, "mapClearSelection")->click();
  map_gesture(plot, centerPixel(), centerPixel());
  check(selectedCount() == 1, "Masked station center could not be selected");
  unmask->click();
  group->setCurrentIndex(0); unmask->click();
  widget<QCheckBox>(window, "mapRealArrows")->setChecked(true);
  group->setCurrentIndex(2); mask->click();
  check(plot->findChild<QCPItemLine *>("inductionReal_A") && plot->findChild<QCPItemLine *>("inductionImag_A"),
        "Z/PT map masking removed independent induction vectors");
  check(!observedA.impedance_mask()[3][index] && !observedA.phase_tensor_mask()[3][index] &&
        observedA.impedance_mask()[3][otherIndex] && observedA.tipper_mask()[0][index],
        "Impedance + tensor masking changed the wrong components or period");
  check(FitStatistics::compare(*survey, responses.begin()->second, FitStatistics::ErrorSource::Response).total.count == 4,
        "Impedance masking did not exclude eight response scalars");
  unmask->click();
  // Ctrl-click toggles; dragging selects several centers, and disabled stations are skipped.
  map_gesture(plot, centerPixel(), centerPixel(), false, Qt::ControlModifier);
  check(selectedCount() == 0, "Ctrl-click did not remove the selected station");
  auto *bArrow = widget<QCPItemLine>(*plot, "inductionImag_B");
  const auto bPixel = bArrow->start->pixelPosition();
  map_gesture(plot, centerPixel() - QPointF(8, 8), centerPixel() + QPointF(8, 8), true);
  check(selectedCount() == 1, "Box selection failed");
  map_gesture(plot, bPixel, bPixel, false, Qt::ControlModifier);
  check(selectedCount() == 2, "Ctrl-click did not add a station");
  survey->set_active_flag("B", false); window.setData(survey, responses);
  mask->click(); survey->set_active_flag("B", true);
  check(survey->get_station_data("B").impedance_mask()[0][0], "Map masking modified a disabled station");
  unmask->click();
  widget<QPushButton>(window, "mapNextPeriod")->click();
  group->setCurrentIndex(0); mask->click();
  check(!observedA.tipper_mask()[0][otherIndex] && observedA.tipper_mask()[0][index] &&
        survey->get_station_data("B").tipper_mask()[0][0], "Masking extrapolated into an unavailable period");
  unmask->click(); widget<QPushButton>(window, "mapPreviousPeriod")->click();
  widget<QPushButton>(window, "mapClearSelection")->click();
  // An ellipse boundary is also a selection target.
  ellipse = widget<QCPCurve>(*plot, "phaseTensor_A");
  const auto edge = ellipse->data()->constBegin();
  const QPointF edgePixel(plot->xAxis->coordToPixel(edge->key), plot->yAxis->coordToPixel(edge->value));
  map_gesture(plot, edgePixel, edgePixel);
  check(selectedCount() == 1, "Clicking an ellipse did not select its station");
  dataset->setCurrentIndex(1);
  check(period->count() == 1 && plot->property("phaseTensorCount").toUInt() == 1, "Response map did not update");
  group->setCurrentIndex(2); mask->click();
  check(!observedA.impedance_mask()[0][index] && plot->property("phaseTensorCount").toUInt() == 1 &&
        responses.begin()->second.get_station_data("A").impedance_mask()[0][0],
        "Masking from a computed map modified the response instead of the observations");
  unmask->click();
  widget<QCheckBox>(window, "mapSelectStations")->setChecked(false);
  check(plot->interactions().testFlag(QCP::iRangeDrag), "Turning selection off did not restore panning");
  survey->set_active_flag("A", false);
  window.setData(survey, responses);
  check(dataset->currentIndex() == 1 && plot->property("phaseTensorCount").toUInt() == 0,
        "Refresh ignored disabled station or changed dataset selection");
  survey->set_active_flag("A", true);
  // A station away from the central meridian uses geographic north, not grid north.
  survey->get_station_data("A").set_position({{55., 12., 100.}});
  window.setData(survey, responses);
  widget<QCheckBox>(window, "mapRealArrows")->setChecked(true);
  arrow = widget<QCPItemLine>(*plot, "inductionReal_A");
  const auto projection = SurveyCoordinates::suggested(survey->geographic_locations());
  const auto northPoints = projection.transform({{{55., 12., 100.}}, {{55.00001, 12., 100.}}});
  const QPointF north(northPoints[1][1] - northPoints[0][1], northPoints[1][0] - northPoints[0][0]);
  const auto unitNorth = north / std::hypot(north.x(), north.y());
  const auto expected = widget<QDoubleSpinBox>(window, "mapArrowSize")->value() *
    (.2 * unitNorth + .1 * QPointF(unitNorth.y(), -unitNorth.x()));
  checkNear((arrow->end->coords() - arrow->start->coords() - expected).manhattanLength(), 0.);
  check(scale->dataRange() == QCPRange(10., 60.), "Refreshing maps reset color limits");
  window.resize(1300, 800); QApplication::processEvents(); plot->replot();
  checkNear(plot->xAxis->range().size() / plot->axisRect()->width(), plot->yAxis->range().size() / plot->axisRect()->height());
  const auto xRange = plot->xAxis->range(), yRange = plot->yAxis->range();
  file_action(window, "mapSavePdf", {directory + "/period-map.pdf"});
  check(QFileInfo(directory + "/period-map.pdf").size() > 1000 &&
        plot->xAxis->range() == xRange && plot->yAxis->range() == yRange, "PDF export changed the map view");
  window.setData({}, {});
  check(plot->property("phaseTensorCount").toUInt() == 0 && selectedCount() == 0 && !mask->isEnabled(),
        "Empty survey retained old map data or selections");

  // Close frequencies must not cause the first tolerance match to be masked instead.
  write(observedPath, rows("A", "1") + rows("A", "1.0005"));
  auto closeSurvey = std::make_shared<MTSurveyData>();
  closeSurvey->load_from_native_responses(observedPath.toStdString());
  auto &closeStation = closeSurvey->get_station_data("A");
  closeStation.set_position({{55., 9., 100.}});
  window.setData(closeSurvey, {});
  for(const auto &point: *widget<QCPCurve>(*plot, "phaseTensor_A")->data())
    check(plot->xAxis->range().contains(point.key) && plot->yAxis->range().contains(point.value),
          "Single-station fit clipped its ellipse");
  period->setCurrentIndex(0);
  checkNear(period->currentData().toDouble(), 1. / 1.0005);
  widget<QCheckBox>(window, "mapSelectStations")->setChecked(true);
  const auto closeCenter = widget<QCPItemLine>(*plot, "inductionReal_A")->start->pixelPosition();
  map_gesture(plot, closeCenter, closeCenter);
  group->setCurrentIndex(0); mask->click();
  const int exactIndex = MTMapData::nearest_period(closeStation.frequencies(), 1. / 1.0005, 0.);
  const int neighborIndex = MTMapData::nearest_period(closeStation.frequencies(), 1., 0.);
  check(!closeStation.tipper_mask()[0][exactIndex] && closeStation.tipper_mask()[0][neighborIndex],
        "Map masked a nearby frequency instead of the selected frequency");

  // A finite but extreme vector must remain inspectable without collapsing
  // the entire survey to a dot in the interactive map or report.
  write(observedPath, rows("West", "1") + rows("Center", "1") + rows("East", "1"));
  auto wide = std::make_shared<MTSurveyData>();
  wide->load_from_native_responses(observedPath.toStdString());
  wide->get_station_data("West").set_position({{42., -124., 100.}});
  wide->get_station_data("Center").set_position({{35., -96., 100.}});
  wide->get_station_data("East").set_position({{45., -68., 100.}});
  wide->get_station_data("Center").set_data(1., {RealTzx, RealTzy}, {2e6, -1e6}, {.01, .01});
  PeriodMapWindow wideMap(nullptr); wideMap.setData(wide, {}); wideMap.show(); QApplication::processEvents();
  auto *widePlot = widget<QCustomPlot>(wideMap, "periodMapPlot");
  const auto checkExtent = [](QCustomPlot *map) {
    check(map->xAxis->range().size() < 20000. && map->yAxis->range().size() < 20000.,
          "Outlier glyph expanded the map beyond the survey");
    for(const auto &point: *widget<QCPGraph>(*map, "mapStations")->data())
      check(map->xAxis->range().contains(point.key) && map->yAxis->range().contains(point.value),
            "Fitted map clipped a station");
  };
  checkExtent(widePlot);
  auto *outlier = widget<QCPItemLine>(*widePlot, "inductionReal_Center");
  check(outlier->property("north").toDouble() == 2e6, "Map silently changed the outlier value");
  widget<QPushButton>(wideMap, "mapFitView")->click(); checkExtent(widePlot);
  SurveyReport::Options wideReport; wideReport.overview = false; wideReport.stationPages = false;
  wideReport.phaseTensorMaps = true; wideReport.inductionMaps = true; wideReport.mapPeriods = {1.};
  check(SurveyReport::write_pdf(directory + "/wide-map.pdf", *wide, nullptr, wideReport, [&](unsigned done, unsigned) {
    if(done) for(auto *top: QApplication::topLevelWidgets())
      if(auto *map = top->findChild<QCustomPlot *>("periodMapPlot")) checkExtent(map);
    return true;
  }), "Continental map report failed");
  widget<QCheckBox>(wideMap, "mapSelectStations")->setChecked(true);
  const auto outlierCenter = outlier->start->pixelPosition();
  map_gesture(widePlot, outlierCenter, outlierCenter);
  widget<QPushButton>(wideMap, "mapMask")->click();
  check(!wide->get_station_data("Center").tipper_mask()[0][0] &&
        wide->get_station_data("West").tipper_mask()[0][0], "Outlier could not be masked from its map location");

  // Scalar maps use local complex impedances, not means of rho or phase.
  auto &centerStation = wide->get_station_data("Center");
  centerStation.set_data(1., {RealZxx, ImagZxx, RealZxy, ImagZxy, RealZyx, ImagZyx, RealZyy, ImagZyy},
                        {.2, .1, 2., 3., -4., -2., .7, -.2}, std::vector<double>(8, .01));
  wideMap.setData(wide, {});
  auto *colorBy = widget<QComboBox>(wideMap, "mapColorBy");
  auto *wideScale = dynamic_cast<QCPColorScale *>(widePlot->plotLayout()->element(1, 1));
  using Complex = std::complex<double>;
  const Complex xx(.2, .1), xy(2., 3.), yx(-4., -2.), yy(.7, -.2);
  const std::array<Complex, 4> expectedZ{{xy, -yx, (xy - yx) / 2., std::sqrt((xx*xx + xy*xy + yx*yx + yy*yy) / 2.)}};
  for(int mode = 3; mode < 11; ++mode) {
    colorBy->setCurrentIndex(mode);
    const bool rho = mode < 7;
    const auto z = expectedZ[(mode - 3) % 4];
    const double expected = rho ? std::norm(z) / (8e-7 * std::pow(std::acos(-1.), 2)) : std::arg(z) * degrees;
    auto *marker = widget<QCPItemTracer>(*widePlot, "impedanceMarker_Center");
    checkNear(marker->property("value").toDouble(), expected);
    check(wideScale->visible() && wideScale->dataScaleType() == (rho ? QCPAxis::stLogarithmic : QCPAxis::stLinear),
          "Scalar map used the wrong color scale");
    check(widget<QCPCurve>(*widePlot, "phaseTensor_Center")->brush().style() == Qt::NoBrush,
          "Scalar map left a conflicting filled tensor color");
  }
  colorBy->setCurrentIndex(7); // XY phase remains visible without YX or diagonals.
  centerStation.set_data_mask(RealZyx, 1., false, false); wideMap.setData(wide, {});
  check(widePlot->findChild<QCPItemTracer *>("impedanceMarker_Center"), "XY map required unrelated components");
  for(int mode: {8, 9, 10}) {
    colorBy->setCurrentIndex(mode);
    check(!widePlot->findChild<QCPItemTracer *>("impedanceMarker_Center"), "Scalar map included a masked required component");
  }
  centerStation.set_data_mask(RealZyx, 1., true, false);
  centerStation.set_data_mask(RealZxx, 1., false, false); wideMap.setData(wide, {});
  check(!widePlot->findChild<QCPItemTracer *>("impedanceMarker_Center"), "SSQ replaced a masked diagonal with zero");
  colorBy->setCurrentIndex(9);
  check(widePlot->findChild<QCPItemTracer *>("impedanceMarker_Center"), "Berdichevsky map required diagonal data");
  centerStation.set_data_mask(RealZxx, 1., true, false);
  widget<QCheckBox>(wideMap, "mapPhaseTensors")->setChecked(false);
  colorBy->setCurrentIndex(3);
  check(wideScale->visible() && !widePlot->findChild<QCPCurve *>("phaseTensor_Center"),
        "Scalar colors depended on ellipse visibility");
  widget<QDoubleSpinBox>(wideMap, "mapArrowWidth")->setValue(.4);
  widget<QDoubleSpinBox>(wideMap, "mapColorMin")->setValue(1000.);
  widget<QDoubleSpinBox>(wideMap, "mapColorMax")->setValue(1e7);
  const auto settings = wideMap.displaySettings();
  {
    PeriodMapWindow restored(nullptr);
    restored.setData(wide, {});
    restored.restoreViewState(wideMap.saveViewState());
    const auto rho = restored.displaySettings();
    check(rho.colorBy == 3 && rho.colorMin == 1000. && rho.colorMax == 1e7,
          "Restored resistivity map clipped its limits to a phase range");
    colorBy->setCurrentIndex(7);
    restored.restoreViewState(wideMap.saveViewState());
    check(restored.displaySettings().colorBy == 7, "Restored XY phase as XY resistivity");
    wideMap.setDisplaySettings(settings);
  }
  wideReport.useMapSettings = true; wideReport.mapSettings = settings;
  check(SurveyReport::write_pdf(directory + "/scalar-map.pdf", *wide, nullptr, wideReport, [&](unsigned done, unsigned) {
    if(done) for(auto *top: QApplication::topLevelWidgets()) if(top != &wideMap && top != &window)
      if(auto *map = top->findChild<QCustomPlot *>("periodMapPlot")) {
        const auto *scale = dynamic_cast<QCPColorScale *>(map->plotLayout()->element(1, 1));
        check(scale && scale->dataScaleType() == QCPAxis::stLogarithmic && scale->dataRange() == QCPRange(1000., 1e7),
              "Report lost scalar map range or logarithmic scale");
        checkNear(widget<QCPItemLine>(*map, "inductionReal_West")->pen().widthF(), .4);
        check(map->property("impedanceMarkerCount").toUInt() == 3, "Report lost scalar markers");
      }
    return true;
  }), "Scalar map report failed");
  colorBy->setCurrentIndex(0);
  check(!widePlot->findChild<QCPItemTracer *>("impedanceMarker_Center") && !wideScale->visible(),
        "Switching to hidden tensors retained scalar markers or legend");
}

} // namespace

void runTest(const QString &directory)
{
  map_backgrounds(directory);
  period_maps(directory);
}
