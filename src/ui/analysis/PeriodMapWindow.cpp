#include "ui/maps/MapBackground.h"
#include "ui/maps/StationMarkers.h"
#include "ui/maps/SurveyMapPlot.h"
#include <QTableWidget>
#include <QHeaderView>
#include "ui/plots/PlotColorMaps.h"
#include "ui/FileLabels.h"
#include "ui/analysis/PeriodMapWindow.h"
#include "ui/workspace/StationSelection.h"
#include "ui/ToolTips.h"
#include "core/ImpedanceAnalysis.h"
#include <QFileDialog>
#include <QMessageBox>
#include <QPushButton>
#include <QSignalBlocker>
#include <QVBoxLayout>
#include <algorithm>
#include <cmath>

namespace {
QColor arrowColor(bool imaginary) { return imaginary ? QColor("#c2410c") : QColor("#111827"); }

// Keep impedance values on the scientific color scale. The outline carries
// the station marker, even when the displayed data come from a response.
class ImpedanceMarker final : public QCPItemTracer {
public:
  ImpedanceMarker(QCustomPlot *plot, const StationMarker &marker) : QCPItemTracer(plot), marker(marker) {}
private:
  void draw(QCPPainter *painter) override {
    if(!marker.custom()) return QCPItemTracer::draw(painter);
    auto symbol = StationMarkers::quantitative(marker, brush().color());
    symbol.applyTo(painter, pen());
    symbol.drawShape(painter, position->pixelPosition());
  }
  StationMarker marker;
};
}

PeriodMapWindow::PeriodMapWindow(QWidget *parent, std::function<void()> changed, bool central)
  : WorkspaceView(parent), observationsChanged(std::move(changed))
{
  setObjectName("periodMapWindow");
  setWindowTitle(tr("Period maps"));
  resize(1200, 1000);
  auto *layout = new QVBoxLayout(this);

  dataset = new QComboBox(this); dataset->setObjectName("mapDataset");

  period = new QComboBox(this); period->setObjectName("mapPeriod");

  Tools top{{tr("Data"), dataset}, {tr("Period (s)"), period}};
  for(int direction: {-1, 1}) {
    auto *button = new QPushButton(direction < 0 ? tr("Previous") : tr("Next"), this);
    button->setObjectName(direction < 0 ? "mapPreviousPeriod" : "mapNextPeriod");
    top.emplace_back(button);
    connect(button, &QPushButton::clicked, this, [this, direction] {
      if(period->count()) period->setCurrentIndex(std::max(0, std::min(period->count() - 1, period->currentIndex() + direction)));
    });
  }
  auto *fit = new QPushButton(tr("Fit view"), this); fit->setObjectName("mapFitView");
  fit->setToolTip(tr("Fit the station locations. Extreme arrows or ellipses do not expand the view; their values remain available for inspection and masking."));
  auto *pdf = new QPushButton(tr("Save PDF…"), this); pdf->setObjectName("mapSavePdf");

  auto addLayer = [&](QCheckBox *&box, const QString &text, const QString &name, bool checked) {
    box = new QCheckBox(text, this); box->setObjectName(name); box->setChecked(checked);
  };
  addLayer(tensors, tr("Phase tensors"), "mapPhaseTensors", true);
  addLayer(realArrows, tr("Real arrows"), "mapRealArrows", true);
  addLayer(imagArrows, tr("Imaginary arrows"), "mapImagArrows", false);
  addLayer(names, tr("Station names"), "mapStationNames", false);

  tolerance = new QDoubleSpinBox(this); tolerance->setObjectName("mapPeriodTolerance");
  tolerance->setRange(0., 25.); tolerance->setDecimals(3); tolerance->setValue(.1); tolerance->setKeyboardTracking(false);
  ToolTips::set(tolerance, tr("Use each station's closest period within this percentage of the selected period. No interpolation or extrapolation. Missing, incomplete and masked data are omitted; valid zero vectors are counted but have no arrowhead."));

  convention = new QComboBox(this); convention->setObjectName("mapArrowConvention");
  convention->addItems({tr("Parkinson (−T)"), tr("Wiese (+T)")});
  ToolTips::set(convention, tr("Parkinson reverses the stored tipper sign; Wiese keeps it. The sign applies to both real and imaginary arrows. Tzx is north and Tzy is east, accounting for the projection's direction of true north."));

  auto sizeControl = [&](const QString &name, double value) {
    auto *spin = new QDoubleSpinBox(this); spin->setObjectName(name);
    spin->setRange(.001, 100000.); spin->setDecimals(3); spin->setValue(value);
    spin->setSingleStep(.1); spin->setKeyboardTracking(false); return spin;
  };
  ellipseSize = sizeControl("mapEllipseSize", .5);
  arrowSize = sizeControl("mapArrowSize", 1.);
  ToolTips::set(ellipseSize, tr("Major-axis diameter. Ellipses have equal major diameters; their minor/major ratio is |Φmin/Φmax|. Orientation is clockwise from geographic north. Singular or undefined tensors are omitted."));

  ToolTips::set(arrowSize, tr("Arrow length for a tipper magnitude |T| = 1. The map reference arrow shows |T| = 0.5."));

  arrowWidth = new QDoubleSpinBox(this); arrowWidth->setObjectName("mapArrowWidth");
  arrowWidth->setRange(.2, 3.); arrowWidth->setDecimals(1); arrowWidth->setSingleStep(.1);
  arrowWidth->setValue(.7); arrowWidth->setKeyboardTracking(false);
  ToolTips::set(arrowWidth, tr("Induction arrow line width in pixels. Arrowheads scale with the stroke; smaller values reduce clutter."));

  colorBy = new QComboBox(this); colorBy->setObjectName("mapColorBy");
  colorBy->addItems({tr("φmax (°)"), tr("φmin (°)"), tr("Skew β (°)")});
  using Quantity = ImpedanceAnalysis::Quantity;
  for(bool rho: {true, false}) for(auto quantity: {Quantity::XY, Quantity::YX, Quantity::Berdichevsky, Quantity::SSQ}) {
    const QString name = quantity == Quantity::XY ? tr("XY") : quantity == Quantity::YX ? tr("YX") :
                         quantity == Quantity::Berdichevsky ? tr("Berdichevsky") : tr("SSQ");
    colorBy->addItem(rho ? tr("ρa %1 (Ω m)").arg(name) : tr("Phase %1 (°)").arg(name), int(quantity));
    colorBy->setItemData(colorBy->count() - 1, rho, Qt::UserRole + 1);
  }
  ToolTips::set(colorBy, tr("Tensor phases/skew color the ellipses. Impedance quantities color station markers, with optional tensor outlines and arrows. Resistivity uses logarithmic colors; phase uses linear colors.\nYX uses −Zyx so its phase is comparable with XY. Berdichevsky = (Zxy − Zyx)/2; SSQ = sqrt((Zxx² + Zxy² + Zyx² + Zyy²)/2), with phase in 0–180°. These are local station quantities, not spatial averages. Required components must be unmasked and finite; missing diagonals are not replaced by zero."));

  colorMap = new QComboBox(this); colorMap->setObjectName("mapColorMap");
  colorMap->addItems(PlotColorMaps::names());

  reverseColors = new QCheckBox(tr("Reverse"), this); reverseColors->setObjectName("mapReverseColors");

  colorMin = new QDoubleSpinBox(this); colorMin->setObjectName("mapColorMin");
  colorMax = new QDoubleSpinBox(this); colorMax->setObjectName("mapColorMax");
  for(auto *spin: {colorMin, colorMax}) {
    spin->setRange(-180., 180.); spin->setDecimals(2); spin->setKeyboardTracking(false);
  }
  for(auto *spin: {colorMin, colorMax}) ToolTips::set(spin, tr("Color range in the selected quantity's units: degrees or Ω m. Resistivity limits must be positive. Values outside the range use endpoint colors."));
  colorMin->setMaximum(179.99); colorMax->setMinimum(-179.99); colorMax->setValue(90.);

  selectMode = new QCheckBox(tr("Select stations"), this); selectMode->setObjectName("mapSelectStations");
  selectMode->setToolTip(tr("Click a station, arrow or ellipse; drag a box to select several stations. Ctrl-click toggles a station; Ctrl-drag adds stations. Turn off to pan."));

  maskGroup = new QComboBox(this); maskGroup->setObjectName("mapMaskGroup");
  maskGroup->addItems({tr("Tippers"), tr("Phase tensor"), tr("Impedance + tensor")});
  ToolTips::set(maskGroup, tr("Mask / Unmask edits observed data at the displayed period, within the tolerance, even while viewing a computed response. Computed responses are unchanged. Disabled stations and unmatched observed periods are skipped. Masked stations keep selectable center dots so they can be unmasked.\nTippers affects both directions and real/imaginary parts. Phase tensor affects all four tensor components and, when Data → Link Z / PT masks is on, all impedance components too. Impedance + tensor always affects both tensors and derived resistivity and phase."));

  maskButton = new QPushButton(tr("Mask"), this); maskButton->setObjectName("mapMask");
  unmaskButton = new QPushButton(tr("Unmask"), this); unmaskButton->setObjectName("mapUnmask");
  clearSelection = new QPushButton(tr("Clear selection"), this); clearSelection->setObjectName("mapClearSelection");
  for(auto *button: {maskButton, unmaskButton}) {
    button->setToolTip(maskGroup->toolTip()); button->setAccessibleDescription(maskGroup->accessibleDescription());
  }

  selectionSummary = new QLabel(this); selectionSummary->setObjectName("mapSelectionSummary");
  selectionSummary->setWordWrap(false);

  plot = new SurveyMapPlot(this); plot->setObjectName("periodMapPlot");
  background = new MapBackground(plot);
  auto *backgroundLayers = MapBackground::button(this, background->layers(), [this](int mask) { background->setLayers(mask); plot->replot(); });
  plot->setMinimumSize(650, 450);
  plot->setInteractions(QCP::iRangeDrag | QCP::iRangeZoom);
  plot->plotLayout()->insertRow(0);
  title = new QCPTextElement(plot, "", QFont(font().family(), 12, QFont::Bold));
  plot->plotLayout()->addElement(0, 0, title);
  colorScale = new QCPColorScale(plot); plot->plotLayout()->addElement(1, 1, colorScale);
  colorScale->setType(QCPAxis::atRight);
  note = new QCPTextElement(plot, "", QFont(font().family(), 9));
  plot->plotLayout()->addElement(2, 0, note);
  plot->xAxis->setLabel(tr("Easting (km)")); plot->yAxis->setLabel(tr("Northing (km)"));
  plot->legend->setVisible(true); plot->legend->setBrush(Qt::white);
  // The elevation scale occupies the upper right, even when the terrain is
  // switched on after the map has been drawn.
  plot->axisRect()->insetLayout()->setInsetAlignment(0, Qt::AlignLeft | Qt::AlignTop);
  if(!central) layout->addWidget(plot, 1);
  else {
    setCentralMaps({plot}, {}, tr("Map tools"));
    detailsTable = new QTableWidget(this); detailsTable->setObjectName("periodMapDetails");
    detailsTable->setColumnCount(2); detailsTable->setHorizontalHeaderLabels({tr("Station"), tr("Values at selected period")});
    detailsTable->horizontalHeader()->setStretchLastSection(true); detailsTable->setColumnWidth(0, 150);
    detailsTable->verticalHeader()->hide(); detailsTable->setWordWrap(false);
    detailsTable->setEditTriggers(QAbstractItemView::NoEditTriggers); detailsTable->setSelectionBehavior(QAbstractItemView::SelectRows);
    detailsTable->setSelectionMode(QAbstractItemView::SingleSelection);
    detailsTable->setToolTip(tr("The current station is bold. Click a row to select that station for map masking."));
    connect(detailsTable, &QTableWidget::itemSelectionChanged, this, [this] {
      const auto rows = detailsTable->selectionModel()->selectedRows();
      if(rows.isEmpty()) return;
      const int row = rows.front().row();
      if(row < 0 || !detailsTable->item(row, 0)) return;
      const auto name = detailsTable->item(row, 0)->text(); selectedStations = {name.toStdString()}; updateSelection(); emit stationActivated(name);
    });
    layout->addWidget(detailsTable, 1);
  }
  summary = new QLabel(this); summary->setObjectName("mapSummary"); summary->setWordWrap(true);
  layout->addWidget(summary);

  const auto updateSelectionMode = [this] {
    const bool selecting = selectMode->isChecked();
    plot->setSelectionRectMode(selecting ? QCP::srmCustom : QCP::srmNone);
    plot->setInteraction(QCP::iRangeDrag, !selecting);
    plot->setCursor(selecting ? Qt::CrossCursor : Qt::ArrowCursor);
    for(auto *control: std::vector<QWidget *>{maskGroup, maskButton, unmaskButton, clearSelection, selectionSummary}) setToolVisible(control, selecting);
  };
  connect(selectMode, &QCheckBox::toggled, this, updateSelectionMode);
  connect(plot, &QCustomPlot::mousePress, this, [this](QMouseEvent *event) {
    selectionStart = event->pos(); selectionDragged = false;
    selectionStarted = selectMode->isChecked() && event->button() == Qt::LeftButton &&
                       plot->axisRect()->rect().contains(selectionStart);
  });
  connect(plot, &QCustomPlot::mouseRelease, this, [this](QMouseEvent *event) {
    if(selectionStarted && !selectionDragged && event->button() == Qt::LeftButton)
      selectStations(QRect(event->pos(), event->pos()), event->modifiers().testFlag(Qt::ControlModifier), false);
  });
  connect(plot->selectionRect(), &QCPSelectionRect::accepted, this, [this](const QRect &rect, QMouseEvent *event) {
    if(selectionStarted && event->button() == Qt::LeftButton)
      selectStations(rect.normalized(), event->modifiers().testFlag(Qt::ControlModifier), true);
  });
  connect(maskButton, &QPushButton::clicked, this, [this] { setSelectedMasks(false); });
  connect(unmaskButton, &QPushButton::clicked, this, [this] { setSelectedMasks(true); });
  connect(clearSelection, &QPushButton::clicked, this, [this] {
    selectedStations.clear();
    if(detailsTable) detailsTable->clearSelection();
    updateSelection();
  });

  connect(plot, &QCustomPlot::afterLayout, this, [this] {
    const double width = plot->axisRect()->width(), height = plot->axisRect()->height();
    if(width <= 0. || height <= 0.) return;
    if(referenceArrow) {
      const auto start = referenceArrow->start->pixelPosition();
      referenceArrow->end->setCoords(plot->xAxis->pixelToCoord(start.x()) + .5 * arrowSize->value(),
                                     plot->yAxis->pixelToCoord(start.y()));
    }
  });
  connect(plot, &QCustomPlot::mouseMove, this, [this](QMouseEvent *event) {
    if((event->pos() - selectionStart).manhattanLength() > 3) selectionDragged = true;
    QString tooltip;
    double distance = 20.;
    for(const auto &site: sites) {
      const double dx = plot->xAxis->coordToPixel(site.position.x()) - event->pos().x();
      const double dy = plot->yAxis->coordToPixel(site.position.y()) - event->pos().y();
      if(std::hypot(dx, dy) < distance) { distance = std::hypot(dx, dy); tooltip = site.details; }
    }
    plot->setToolTip(tooltip);
  });
  connect(dataset, QOverload<int>::of(&QComboBox::currentIndexChanged), this, [this] { updatePeriods(); updateMap(); });
  connect(period, QOverload<int>::of(&QComboBox::currentIndexChanged), this, [this] { updateMap(); });
  for(auto *box: {names, tensors, realArrows, imagArrows, reverseColors})
    connect(box, &QCheckBox::toggled, this, [this] { updateMap(); });
  for(auto *spin: {tolerance, ellipseSize, arrowSize, arrowWidth})
    connect(spin, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, [this] { updateMap(); });
  for(auto *combo: {convention, colorMap})
    connect(combo, QOverload<int>::of(&QComboBox::currentIndexChanged), this, [this] { updateMap(); });
  connect(colorBy, QOverload<int>::of(&QComboBox::currentIndexChanged), this, [this] { resetColorRange(); updateMap(); });
  connect(colorMin, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, [this](double value) {
    if(value >= colorMax->value()) { const QSignalBlocker block(colorMax); colorMax->setValue(value + std::pow(10., -colorMax->decimals())); }
    updateMap();
  });
  connect(colorMax, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, [this](double value) {
    if(value <= colorMin->value()) { const QSignalBlocker block(colorMin); colorMin->setValue(value - std::pow(10., -colorMin->decimals())); }
    updateMap();
  });
  connect(fit, &QPushButton::clicked, this, [this] { fitView(); });
  connect(pdf, &QPushButton::clicked, this, [this] { savePdf(); });
  top.emplace_back(fit);
  top.emplace_back(pdf);
  addToolGroup(tr("Map tools"), tr("Data and period"), top);
  addToolGroup(tr("Map tools"), tr("Layers"),
               {tensors, realArrows, imagArrows, names, backgroundLayers, {tr("Tolerance (%)"), tolerance}});
  addToolGroup(tr("Map tools"), tr("Mask selection"),
               {selectMode, {tr("Mask group"), maskGroup}, maskButton, unmaskButton, clearSelection, selectionSummary});
  addToolGroup(tr("Map appearance"), tr("Symbols"),
               {{tr("Convention"), convention}, {tr("Ellipse (km)"), ellipseSize},
                {tr("Arrow scale (km)"), arrowSize}, {tr("Stroke"), arrowWidth}});
  addToolGroup(tr("Map appearance"), tr("Colors"),
               {{tr("Color by"), colorBy}, {tr("Colormap"), colorMap}, {tr("Min"), colorMin}, {tr("Max"), colorMax}, reverseColors});
  setExportButton("pdf", pdf);
  updateSelectionMode();
  // Fit first so missing or obsolete saved ranges have a usable fallback.
  setStateRefresh([this, updateSelectionMode] { updateSelectionMode(); updatePeriods(); updateMap(true); });

}

void PeriodMapWindow::restoreViewState(const QJsonObject &state)
{
  // Phase and resistivity use the same impedance component IDs. Restore the
  // quantity first so the range editors use its units and limits.
  auto restored = state;
  auto controls = state.value("controls").toObject();
  const auto quantity = controls.take(colorBy->objectName()).toObject();
  int index = colorBy->findText(quantity.value("text").toString());
  if(index < 0) index = quantity.value("index").toInt(-1);
  if(index >= 0 && index < colorBy->count()) {
    const QSignalBlocker block(colorBy);
    colorBy->setCurrentIndex(index);
    resetColorRange();
  }
  restored["controls"] = controls;
  WorkspaceView::restoreViewState(restored);
}

const MTSurveyData *PeriodMapWindow::source() const
{
  const auto key = dataset->currentData().toString();
  const auto found = responses.find(key);
  return key.isEmpty() ? survey.get() : (found == responses.end() ? nullptr : found->second);
}

void PeriodMapWindow::selectStation(const QString &name)
{
  if(!detailsTable) return;
  // Follow navigation without silently retargeting a map mask.
  const QSignalBlocker block(detailsTable);
  StationSelection::focusRow(detailsTable, name);
  if(selectedStations.size() != 1 || !selectedStations.count(name.toStdString())) detailsTable->clearSelection();
  for(int row = 0; row < detailsTable->rowCount(); ++row) {
    auto *item = detailsTable->item(row, 0);
    if(!item) continue;
    auto font = item->font();
    if(font.bold() == (row == detailsTable->currentRow())) continue;
    font.setBold(row == detailsTable->currentRow());
    item->setFont(font);
  }
}

void PeriodMapWindow::setData(const std::shared_ptr<MTSurveyData> &data,
                              const std::map<std::string, MTSurveyData> &loaded)
{
  const auto selected = dataset->currentData().toString();
  const auto previousSites = std::move(sites);
  if(survey != data) selectedStations.clear();
  survey = data; responses.clear(); sites.clear(); locationError.clear(); coordinatesDescription.clear(); originDescription.clear();
  {
    const QSignalBlocker block(dataset);
    dataset->clear(); dataset->addItem(tr("Observed data"), QString());
    for(const auto &entry: loaded) {
      const auto key = QString::fromStdString(entry.first);
      responses[key] = &entry.second;
      dataset->addItem(FileLabels::fileName(key), key);
      dataset->setItemData(dataset->count() - 1, key, Qt::ToolTipRole);
    }
    dataset->setCurrentIndex(std::max(0, dataset->findData(selected)));
  }
  background->setTopography(survey ? survey->topography() : Topography::State{});
  if(survey) {
    const auto stationNames = survey->get_stations_names();
    const auto geographic = survey->geographic_locations();
    std::vector<std::array<double, 3>> points;
    for(unsigned i = 0; i < geographic.size(); ++i) {
      if(!SurveyCoordinates::validForUTM(geographic[i])) continue;
      sites.push_back({stationNames[i], {}, {}, {}, {}});
      points.push_back(geographic[i]);
    }
    try {
      if(!points.empty()) {
        auto coordinates = survey->coordinates();
        if(!coordinates.utm) coordinates = SurveyCoordinates::suggested(points);
        const auto count = points.size();
        // A short step toward true north gives each station's local projected
        // direction, accounting for UTM meridian convergence.
        for(unsigned i = 0; i < count; ++i) {
          auto north = points[i]; north[0] += north[0] > 83.99998 ? -1e-5 : 1e-5; points.push_back(north);
        }
        const auto projected = coordinates.transform(points);
        for(unsigned i = 0; i < count; ++i) {
          sites[i].position = QPointF(projected[i][1] / 1000., projected[i][0] / 1000.);
          QPointF north(projected[i + count][1] - projected[i][1], projected[i + count][0] - projected[i][0]);
          if(points[i + count][0] < points[i][0]) north = -north;
          const double length = std::hypot(north.x(), north.y());
          if(!std::isfinite(length) || length == 0.) throw std::runtime_error("Cannot determine the local north direction.");
          sites[i].north = north / length;
          sites[i].east = QPointF(sites[i].north.y(), -sites[i].north.x());
        }
        renderedCoordinates = coordinates;
        background->setCoordinates(coordinates, .001);
        coordinatesDescription = tr("WGS84 / UTM %1%2%3").arg(coordinates.zone)
          .arg(coordinates.north ? "N" : "S").arg(coordinates.centered ? tr("; survey-centered offsets") : QString());
        originDescription = tr("UTM origin: E = %1 m, N = %2 m")
          .arg(coordinates.origin_easting, 0, 'f', 2).arg(coordinates.origin_northing, 0, 'f', 2);
        plot->xAxis->setLabel(coordinates.centered ? tr("East offset (km)") : tr("Easting (km)"));
        plot->yAxis->setLabel(coordinates.centered ? tr("North offset (km)") : tr("Northing (km)"));
      }
    } catch(const std::exception &error) {
      sites.clear(); locationError = QString::fromUtf8(error.what());
    }
  }
  if(sites.empty()) {
    renderedCoordinates = {};
    background->setCoordinates(renderedCoordinates);
    plot->xAxis->setLabel({});
    plot->yAxis->setLabel({});
  }
  bool geometryChanged = sites.size() != previousSites.size();
  for(auto it = selectedStations.begin(); it != selectedStations.end();) {
    if(std::none_of(sites.begin(), sites.end(), [&](const Site &site) { return site.name == *it; }))
      it = selectedStations.erase(it);
    else ++it;
  }
  for(unsigned i = 0; !geometryChanged && i < sites.size(); ++i)
    geometryChanged = sites[i].name != previousSites[i].name || sites[i].position != previousSites[i].position;
  if(geometryChanged && !sites.empty()) {
    std::vector<double> nearest;
    for(unsigned i = 0; i < sites.size(); ++i) {
      double distance = std::numeric_limits<double>::infinity();
      for(unsigned j = 0; j < sites.size(); ++j) if(i != j) {
        const auto delta = sites[i].position - sites[j].position;
        const double length = std::hypot(delta.x(), delta.y());
        if(length > 0.) distance = std::min(distance, length);
      }
      if(std::isfinite(distance)) nearest.push_back(distance);
    }
    std::sort(nearest.begin(), nearest.end());
    const double spacing = nearest.empty() ? 1. : nearest[nearest.size() / 2];
    const QSignalBlocker ellipseBlock(ellipseSize), arrowBlock(arrowSize);
    ellipseSize->setValue(spacing * .6); arrowSize->setValue(spacing * 1.5);
  }
  updatePeriods();
  updateMap(geometryChanged);
}

void PeriodMapWindow::updatePeriods()
{
  const double previous = period->currentData().isValid() ? period->currentData().toDouble() : 1.;
  const QSignalBlocker block(period);
  period->clear();
  if(!source()) return;
  double best = std::numeric_limits<double>::infinity();
  int selected = 0;
  for(double value: source()->get_unique_periods()) {
    if(!std::isfinite(value) || value <= 0.) continue;
    period->addItem(QString::number(value, 'g', 8), value);
    const double difference = std::abs(std::log(value / previous));
    if(difference < best) { best = difference; selected = period->count() - 1; }
  }
  period->setCurrentIndex(selected);
}

void PeriodMapWindow::resetColorRange()
{
  const QSignalBlocker minBlock(colorMin), maxBlock(colorMax);
  const bool rho = resistivityColors();
  for(auto *spin: {colorMin, colorMax}) {
    spin->setDecimals(rho ? 4 : 2);
    spin->setRange(rho ? .0001 : -180., rho ? 1e9 : 180.);
  }
  colorMin->setMaximum(rho ? 1e9 - .0001 : 179.99);
  colorMax->setMinimum(rho ? .0002 : -179.99);
  colorMin->setValue(rho ? 1. : colorBy->currentIndex() == 2 ? -10. : (colorBy->currentIndex() == 1 ? -90. : 0.));
  colorMax->setValue(rho ? 10000. : colorBy->currentIndex() == 2 ? 10. : 90.);
}

bool PeriodMapWindow::impedanceColors() const { return colorBy->currentData().isValid(); }
bool PeriodMapWindow::resistivityColors() const { return colorBy->currentData(Qt::UserRole + 1).toBool(); }

void PeriodMapWindow::drawEllipse(const Site &site, const MTMapData::PhaseTensor &tensor, double actualPeriod,
                                   QCPColorGradient &colors, const QCPRange &range)
{
  const double angle = tensor.azimuth * std::acos(-1.) / 180.;
  const auto major = site.north * std::cos(angle) + site.east * std::sin(angle);
  const auto minor = site.east * std::cos(angle) - site.north * std::sin(angle);
  QVector<double> order, x, y;
  for(int i = 0; i <= 96; ++i) {
    const double theta = i * 2. * std::acos(-1.) / 96.;
    const auto point = site.position + .5 * ellipseSize->value() *
      (major * std::cos(theta) + minor * (tensor.axisRatio * std::sin(theta)));
    order.push_back(i); x.push_back(point.x()); y.push_back(point.y());
  }
  auto *ellipse = new QCPCurve(plot->xAxis, plot->yAxis);
  ellipse->setObjectName("phaseTensor_" + QString::fromStdString(site.name));
  ellipse->setProperty("stationName", QString::fromStdString(site.name));
  ellipse->setProperty("phiMin", tensor.phiMin); ellipse->setProperty("phiMax", tensor.phiMax);
  ellipse->setProperty("skew", tensor.skew); ellipse->setProperty("azimuth", tensor.azimuth);
  ellipse->setProperty("axisRatio", tensor.axisRatio); ellipse->setProperty("period", actualPeriod);
  ellipse->setData(order, x, y); ellipse->setPen(QPen(QColor("#333333"), .8));
  const double value = colorBy->currentIndex() == 0 ? tensor.phiMax : (colorBy->currentIndex() == 1 ? tensor.phiMin : tensor.skew);
  ellipse->setBrush(impedanceColors() ? QBrush(Qt::NoBrush) : QBrush(QColor::fromRgb(colors.color(value, range))));
  ellipse->setSelectable(QCP::stNone); ellipse->removeFromLegend();
}

void PeriodMapWindow::drawArrow(const Site &site, const std::array<double, 2> &vector, bool imaginary, double actualPeriod)
{
  if(std::hypot(vector[0], vector[1]) == 0.) return; // A valid zero vector has no arrowhead.
  const double sign = convention->currentIndex() == 0 ? -1. : 1.;
  const auto end = site.position + sign * arrowSize->value() * (site.north * vector[0] + site.east * vector[1]);
  if(!std::isfinite(end.x()) || !std::isfinite(end.y())) return;
  auto *arrow = new QCPItemLine(plot);
  arrow->setLayer("axes");
  arrow->setObjectName((imaginary ? "inductionImag_" : "inductionReal_") + QString::fromStdString(site.name));
  arrow->setProperty("stationName", QString::fromStdString(site.name));
  arrow->setProperty("north", vector[0]); arrow->setProperty("east", vector[1]); arrow->setProperty("period", actualPeriod);
  arrow->setSelectable(false);
  arrow->start->setCoords(site.position); arrow->end->setCoords(end);
  arrow->setPen(QPen(arrowColor(imaginary), arrowWidth->value()));
  arrow->setHead(QCPLineEnding(QCPLineEnding::esSpikeArrow, 3. + arrowWidth->value(), 4. + 2. * arrowWidth->value()));
}

void PeriodMapWindow::updateMap(bool fit)
{
  const bool arrows = realArrows->isChecked() || imagArrows->isChecked();
  for(auto *control: std::vector<QWidget *>{convention, arrowSize, arrowWidth}) setToolVisible(control, arrows);
  setToolVisible(ellipseSize, tensors->isChecked());

  referenceArrow = nullptr;
  selectionGraph = nullptr;
  plot->clearPlottables(); plot->clearItems();
  auto colors = PlotColorMaps::gradient(colorMap->currentText());
  if(reverseColors->isChecked()) colors = colors.inverted();
  const QCPRange range(colorMin->value(), colorMax->value());
  colorScale->setDataScaleType(resistivityColors() ? QCPAxis::stLogarithmic : QCPAxis::stLinear);
  if(resistivityColors()) colorScale->axis()->setTicker(QSharedPointer<QCPAxisTickerLog>::create());
  else colorScale->axis()->setTicker(QSharedPointer<QCPAxisTicker>::create());
  colorScale->setGradient(colors); colorScale->setDataRange(range);
  colorScale->axis()->setLabel(colorBy->currentText());
  colorScale->setVisible(impedanceColors() || tensors->isChecked());
  const auto *data = source();
  const double requested = period->currentData().toDouble();
  unsigned nTensor = 0, nReal = 0, nImag = 0, nScalar = 0, matchingPeriods = 0;
  QVector<double> stationX, stationY;
  StationMarkers::Groups groups;
  int largest = 0;
  for(auto &site: sites) {
    stationX.push_back(site.position.x()); stationY.push_back(site.position.y());
    site.details = QString::fromStdString(site.name);
    const auto &style = survey->get_station_data(site.name).marker();
    if(style.custom()) {
      groups[style].append(site.position);
      largest = std::max(largest, style.size);
      site.details += "\n" + StationMarkers::name(style);
    }
    const auto *station = data && data->is_station_present(site.name) ? &data->get_station_data(site.name) : nullptr;
    const int index = station ? MTMapData::nearest_period(station->frequencies(), requested, tolerance->value() / 100.) : -1;
    if(index >= 0 && survey->is_active(site.name) && station->active()) {
      ++matchingPeriods;
      const double actual = 1. / station->frequencies()[index];
      site.details += tr("\nPeriod: %1 s").arg(actual, 0, 'g', 9);
      if(impedanceColors()) {
        const auto sample = ImpedanceAnalysis::sample(*station,
          ImpedanceAnalysis::Quantity(colorBy->currentData().toInt()), index);
        const double value = resistivityColors() ? sample.resistivity() : sample.phase();
        if(std::isfinite(value) && (!resistivityColors() || value > 0.)) {
          auto *marker = new ImpedanceMarker(plot, style);
          marker->setLayer("axes");
          marker->setObjectName("impedanceMarker_" + QString::fromStdString(site.name));
          marker->setProperty("stationName", QString::fromStdString(site.name));
          marker->setProperty("value", value); marker->setProperty("period", actual);
          marker->position->setType(QCPItemPosition::ptPlotCoords); marker->position->setCoords(site.position);
          marker->setStyle(QCPItemTracer::tsCircle); marker->setSize(8.);
          marker->setPen(QPen(QColor("#333333"), .5));
          marker->setBrush(QColor::fromRgb(colors.color(value, range, resistivityColors())));
          marker->setSelectable(false); ++nScalar;
          site.details += tr("\n%1: %2").arg(colorBy->currentText()).arg(value, 0, 'g', 6);
        } else site.details += tr("\n%1: masked or unavailable").arg(colorBy->currentText());
      }
      MTMapData::PhaseTensor tensor;
      if(MTMapData::phase_tensor(*station, index, tensor)) {
        site.details += tr("\nφmin: %1°; φmax: %2°\nβ: %3°; azimuth: %4°")
          .arg(tensor.phiMin, 0, 'f', 2).arg(tensor.phiMax, 0, 'f', 2).arg(tensor.skew, 0, 'f', 2).arg(tensor.azimuth, 0, 'f', 2);
        if(tensors->isChecked()) { drawEllipse(site, tensor, actual, colors, range); ++nTensor; }
      }
      for(bool imaginary: {false, true}) {
        std::array<double, 2> vector;
        if(MTMapData::induction_vector(*station, index, imaginary, vector)) {
          site.details += tr("\n%1 Tzx: %2; Tzy: %3").arg(imaginary ? tr("Im") : tr("Re"))
            .arg(vector[0], 0, 'g', 5).arg(vector[1], 0, 'g', 5);
          if((imaginary ? imagArrows : realArrows)->isChecked()) {
            drawArrow(site, vector, imaginary, actual);
            if(imaginary) ++nImag; else ++nReal;
          }
        }
      }
    } else site.details += tr("\nNo active data at this period within the tolerance.");
    if(names->isChecked()) {
      auto *label = new QCPItemText(plot); label->setObjectName("periodMapLabel_" + QString::fromStdString(site.name));
      label->position->setCoords(site.position); label->setText(QString::fromStdString(site.name));
      label->setPositionAlignment(Qt::AlignLeft | Qt::AlignBottom);
      label->setPadding(QMargins(style.custom() ? style.size / 2 + 2 : 4, 0, 0, 3));
      label->setFont(QFont(font().family(), 8)); label->setSelectable(false);
    }
  }
  auto *stations = plot->addGraph(); stations->setName(tr("Station")); stations->setData(stationX, stationY);
  stations->setObjectName("mapStations");
  stations->setLineStyle(QCPGraph::lsNone); stations->setScatterStyle(QCPScatterStyle(QCPScatterStyle::ssDisc, QColor("#888888"), 3));
  stations->setSelectable(QCP::stNone); stations->removeFromLegend();
  StationMarkers::draw(plot, groups);
  selectionGraph = plot->addGraph(); selectionGraph->setObjectName("mapSelectedStations");
  selectionGraph->setLayer("axes"); selectionGraph->setLineStyle(QCPGraph::lsNone);
  selectionGraph->setScatterStyle(QCPScatterStyle(QCPScatterStyle::ssCircle, QPen(QColor("#2563eb"), 2), Qt::NoBrush, 13));
  if(largest) selectionGraph->setScatterStyle(StationMarkers::selection(std::max(largest, 10), QColor("#2563eb")));
  selectionGraph->setSelectable(QCP::stNone); selectionGraph->removeFromLegend();
  plot->legend->setVisible(!groups.empty() || realArrows->isChecked() || imagArrows->isChecked());
  for(bool imaginary: {false, true}) if((imaginary ? imagArrows : realArrows)->isChecked()) {
    auto *key = plot->addGraph(); key->setName(imaginary ? tr("Imaginary induction") : tr("Real induction"));
    key->setPen(QPen(arrowColor(imaginary), arrowWidth->value())); key->setSelectable(QCP::stNone);
  }
  if(realArrows->isChecked() || imagArrows->isChecked()) {
    referenceArrow = new QCPItemLine(plot); referenceArrow->setObjectName("mapReferenceArrow");
    referenceArrow->start->setType(QCPItemPosition::ptAxisRectRatio); referenceArrow->start->setCoords(.07, .92);
    referenceArrow->setPen(QPen(arrowColor(false), arrowWidth->value()));
    referenceArrow->setHead(QCPLineEnding(QCPLineEnding::esSpikeArrow, 3. + arrowWidth->value(), 4. + 2. * arrowWidth->value())); referenceArrow->setSelectable(false);
    auto *label = new QCPItemText(plot); label->position->setParentAnchor(referenceArrow->start);
    label->position->setType(QCPItemPosition::ptAbsolute); label->position->setCoords(0., -14.);
    label->setText("|T| = 0.5"); label->setPositionAlignment(Qt::AlignLeft | Qt::AlignVCenter); label->setSelectable(false);
  }
  title->setText(tr("%1 — T = %2 s").arg(dataset->currentText()).arg(requested, 0, 'g', 8));
  note->setText(tr("%1   |   %2")
                .arg(coordinatesDescription + "\n" + originDescription).arg(convention->currentText()));
  summary->setText(!locationError.isEmpty() ? tr("Cannot project station locations: %1").arg(locationError) :
    (sites.empty() ? tr("Load stations with geographic locations.") :
     tr("%1/%2 stations · %3 tensors · %4 real / %5 imaginary vectors")
       .arg(matchingPeriods).arg(sites.size()).arg(nTensor).arg(nReal).arg(nImag)));
  plot->setProperty("phaseTensorCount", nTensor); plot->setProperty("realVectorCount", nReal); plot->setProperty("imagVectorCount", nImag);
  plot->setProperty("impedanceMarkerCount", nScalar);
  if(impedanceColors() && !sites.empty() && locationError.isEmpty())
    summary->setText(summary->text() + tr(" · %1 impedance markers").arg(nScalar));
  updateSelection(false);
  if(detailsTable) {
    const QSignalBlocker block(detailsTable);
    const auto current = detailsTable->currentRow() >= 0 && detailsTable->item(detailsTable->currentRow(), 0) ? detailsTable->item(detailsTable->currentRow(), 0)->text() : QString();
    detailsTable->setRowCount(int(sites.size()));
    for(unsigned i = 0; i < sites.size(); ++i) {
      const auto name = QString::fromStdString(sites[i].name);
      detailsTable->setItem(i, 0, new QTableWidgetItem(name));
      auto text = sites[i].details.section('\n', 1).replace('\n', "; ");
      detailsTable->setItem(i, 1, new QTableWidgetItem(text)); detailsTable->item(i, 1)->setToolTip(sites[i].details);
    }
    selectStation(current);
  }
  if(fit) fitView(); else plot->replot();
}

int PeriodMapWindow::observedIndex(const std::string &name) const
{
  if(!survey || !survey->is_station_present(name) || !survey->is_active(name)) return -1;
  return MTMapData::nearest_period(survey->get_station_data(name).frequencies(),
                                 period->currentData().toDouble(), tolerance->value() / 100.);
}

void PeriodMapWindow::selectStations(const QRect &rectangle, bool multiple, bool drag)
{
  std::set<std::string> found;
  double closest = 12.;
  for(const auto &site: sites) {
    const QPointF pixel(plot->xAxis->coordToPixel(site.position.x()), plot->yAxis->coordToPixel(site.position.y()));
    if(drag) {
      if(rectangle.contains(pixel.toPoint())) found.insert(site.name);
    } else {
      const auto offset = pixel - rectangle.topLeft();
      const double distance = std::hypot(offset.x(), offset.y());
      if(distance < closest) { closest = distance; found = {site.name}; }
    }
  }
  // Stations remain selectable after masking; glyphs can also be clicked away from their centers.
  if(!drag && found.empty()) {
    auto hit = [&](QCPLayerable *glyph) {
      const auto name = glyph->property("stationName");
      if(!name.isValid()) return;
      const double distance = glyph->selectTest(rectangle.topLeft(), false);
      if(distance >= 0. && distance < closest) { closest = distance; found = {name.toString().toStdString()}; }
    };
    for(int i = 0; i < plot->plottableCount(); ++i) hit(plot->plottable(i));
    for(int i = 0; i < plot->itemCount(); ++i) hit(plot->item(i));
  }
  if(!multiple) selectedStations = found;
  else for(const auto &name: found) {
    if(!drag && selectedStations.count(name)) selectedStations.erase(name);
    else selectedStations.insert(name);
  }
  if(detailsTable) detailsTable->clearSelection();
  updateSelection();
  if(!multiple && !drag && found.size() == 1) emit stationActivated(QString::fromStdString(*found.begin()));
}

void PeriodMapWindow::updateSelection(bool replot)
{
  QVector<double> x, y;
  unsigned eligible = 0;
  for(const auto &site: sites) if(selectedStations.count(site.name)) {
    x.push_back(site.position.x()); y.push_back(site.position.y());
    if(observedIndex(site.name) >= 0) ++eligible;
  }
  if(selectionGraph) selectionGraph->setData(x, y);
  maskButton->setEnabled(eligible > 0); unmaskButton->setEnabled(eligible > 0);
  clearSelection->setEnabled(!selectedStations.empty());
  selectionSummary->setText(tr("%1 selected · %2 editable")
                            .arg(selectedStations.size()).arg(eligible));
  if(replot) plot->replot();
}

void PeriodMapWindow::setSelectedMasks(bool enabled)
{
  bool changed = false;
  for(const auto &name: selectedStations) {
    const int index = observedIndex(name);
    if(index < 0) continue;
    auto &station = survey->get_station_data(name);
    const double frequency = station.frequencies()[index];
    std::vector<RealDataType> types = maskGroup->currentIndex() == 0 ?
      std::vector<RealDataType>{RealTzx, RealTzy} : std::vector<RealDataType>{PTxx, PTxy, PTyx, PTyy};
    if(maskGroup->currentIndex() == 2) types.insert(types.end(), {RealZxx, RealZxy, RealZyx, RealZyy});
    for(auto type: types) station.set_data_mask(type, frequency, enabled, linkTensorMasks);
    changed = true;
  }
  if(!changed) return;
  if(observationsChanged) observationsChanged();
  updateMap();
}

void PeriodMapWindow::fitView()
{
  // Leave room for an isolated station's ellipse and reference scale.
  plot->fitStations(.6 * std::max(ellipseSize->value(), arrowSize->value()));
  plot->replot();
}

PeriodMapWindow::DisplaySettings PeriodMapWindow::displaySettings() const
{
  DisplaySettings s;
  s.period = period->currentData().isValid() ? period->currentData().toDouble() : 1.;
  s.tolerancePercent = tolerance->value(); s.ellipseKm = ellipseSize->value(); s.arrowKm = arrowSize->value();
  s.arrowWidth = arrowWidth->value();
  s.colorMin = colorMin->value(); s.colorMax = colorMax->value(); s.convention = convention->currentIndex();
  s.mapLayers = background->layers();
  s.colorBy = colorBy->currentIndex(); s.colormap = colorMap->currentText(); s.names = names->isChecked();
  s.real = realArrows->isChecked(); s.imaginary = imagArrows->isChecked(); s.reverse = reverseColors->isChecked();
  return s;
}

void PeriodMapWindow::setDisplaySettings(const DisplaySettings &s)
{
  const QList<QObject *> controls{tolerance, ellipseSize, arrowSize, arrowWidth, colorMin, colorMax, convention, colorBy, colorMap, names, realArrows, imagArrows, reverseColors};
  std::vector<std::unique_ptr<QSignalBlocker>> blockers;
  for(auto *control: controls) blockers.emplace_back(new QSignalBlocker(control));
  background->setLayers(s.mapLayers);
  for(auto *action: control<QToolButton>("mapLayers")->menu()->actions()) if(action->isCheckable() && action->data().isValid()) {
    const QSignalBlocker block(action); action->setChecked(s.mapLayers & action->data().toInt());
  }
  tolerance->setValue(s.tolerancePercent); ellipseSize->setValue(s.ellipseKm); arrowSize->setValue(s.arrowKm);
  arrowWidth->setValue(s.arrowWidth);
  colorBy->setCurrentIndex(s.colorBy); resetColorRange();
  colorMin->setValue(s.colorMin); colorMax->setValue(s.colorMax); convention->setCurrentIndex(s.convention);
  colorMap->setCurrentText(s.colormap); names->setChecked(s.names);
  realArrows->setChecked(s.real); imagArrows->setChecked(s.imaginary); reverseColors->setChecked(s.reverse);
  updateMap(true);
}

QString PeriodMapWindow::renderReport(QCPPainter &painter, const QRect &rect, double seconds,
                                    bool phaseTensors, bool induction, const QString &responseKey)
{
  const auto s = displaySettings();
  {
    const QSignalBlocker dataBlock(dataset), periodBlock(period), tensorBlock(tensors), realBlock(realArrows), imagBlock(imagArrows);
    dataset->setCurrentIndex(std::max(0, dataset->findData(responseKey)));
    int index = period->findData(seconds);
    if(index < 0) { period->addItem(QString::number(seconds, 'g', 12), seconds); index = period->count() - 1; }
    period->setCurrentIndex(index); tensors->setChecked(phaseTensors);
    realArrows->setChecked(induction && s.real); imagArrows->setChecked(induction && s.imaginary);
  }
  updateMap(true);
  auto reportFont = [](int size) { QFont f("Sans Serif"); f.setPixelSize(size); return f; };
  note->setText(coordinatesDescription + "\n" + originDescription + (induction ? " | " + convention->currentText() : QString()));
  for(auto *axis: {plot->xAxis, plot->yAxis, colorScale->axis()}) {
    axis->setLabelFont(reportFont(16)); axis->setTickLabelFont(reportFont(14));
  }
  plot->legend->setFont(reportFont(14)); title->setFont(reportFont(18)); note->setFont(reportFont(13));
  painter.save(); painter.translate(rect.topLeft()); plot->toPainter(&painter, rect.width(), rect.height()); painter.restore();
  // Layer selection is per report page; retain real/imaginary choices for the next page.
  const QSignalBlocker realBlock(realArrows), imagBlock(imagArrows);
  realArrows->setChecked(s.real); imagArrows->setChecked(s.imaginary);
  return summary->text();
}

void PeriodMapWindow::savePdf()
{
  auto path = QFileDialog::getSaveFileName(this, tr("Save period map"), exportName("pdf"), tr("PDF (*.pdf)"));
  if(path.isEmpty()) return;
  if(!path.endsWith(".pdf", Qt::CaseInsensitive)) path += ".pdf";
  if(!plot->savePdf(path, 1100, 900)) QMessageBox::warning(this, tr("Save period map"), tr("Cannot write the PDF file."));
  plot->replot();
}
