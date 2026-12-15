#include "ui/analysis/profile/ProfileWindowImpl.h"
#include "ui/ToolTips.h"
#include "ui/plots/PlotColorMaps.h"
#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QLabel>
#include <QPushButton>
#include <QSignalBlocker>
#include <algorithm>
#include <cmath>

namespace {
QDoubleSpinBox *spin(QWidget *owner, const char *name, double low, double high, double value,
                     int decimals = 2) {
  auto *s = new QDoubleSpinBox(owner);
  s->setObjectName(name);
  s->setDecimals(decimals);
  s->setRange(low, high);
  s->setValue(value);
  s->setKeyboardTracking(false);
  return s;
}
QComboBox *combo(QWidget *owner, const char *name, const QStringList &items) {
  auto *c = new QComboBox(owner);
  c->setObjectName(name);
  c->addItems(items);
  return c;
}
} // namespace

void ProfileWindow::Impl::buildControls() {
  auto *w = owner;
  const auto page = tr("Profile tools");
  dataset = combo(w, "profileDataset", {});
  vertical = combo(w, "profileVertical", {tr("Period (s)"), tr("Frequency (Hz)")});
  periodMin = combo(w, "profilePeriodMin", {});
  periodMax = combo(w, "profilePeriodMax", {});
  ToolTips::set(periodMin, tr("Measured period range used by sections and rose diagrams. Frequency mode "
                              "changes the vertical axis, not the underlying selection."));

  periodMax->setToolTip(periodMin->toolTip());
  w->addToolGroup(page, tr("Data and periods"),
                  {{tr("Data"), dataset},
                   {tr("Vertical"), vertical},
                   {tr("Min (s)"), periodMin},
                   {tr("Max (s)"), periodMax}});

  drawing = new QCheckBox(tr("Draw line"), w);
  drawing->setObjectName("profileDraw");
  drawing->setChecked(true);
  drawing->setToolTip(tr("Click successive vertices on the map. Right-click to finish. Turn off Draw line "
                         "to pan. Undo removes the last vertex; Reverse changes the distance origin."));

  WorkspaceView::Tools tools{drawing};
  auto button = [&](const QString &text, const char *name, std::function<void()> action) {
    auto *b = new QPushButton(text, w);
    b->setObjectName(name);
    tools.emplace_back(b);
    QObject::connect(b, &QPushButton::clicked, w, std::move(action));
    return b;
  };
  button(tr("Undo vertex"), "profileUndo", [this] {
    if (!vertices.empty())
      vertices.pop_back();
    select();
  });
  button(tr("Reverse"), "profileReverse", [this] {
    std::reverse(vertices.begin(), vertices.end());
    select();
  });
  button(tr("Clear"), "profileClear", [this] {
    vertices.clear();
    select();
  });
  button(tr("Fit"), "profileFitMap", [this] { fitMap(); });
  w->addToolGroup(page, tr("Line"), tools);

  distance = spin(w, "profileDistance", 0., 100000., 1., 3);
  ToolTips::set(distance, tr("Maximum distance from the finite polyline, on each side and around its "
                             "endpoints. Default: median nonzero nearest-neighbour spacing of enabled survey "
                             "stations, in the displayed UTM projection. Wide surveys inherit that "
                             "projection's distortion. No station is included twice at bends or crossings."));
  auto *automatic = new QPushButton(tr("Auto"), w);
  automatic->setObjectName("profileAutoDistance");

  w->addToolGroup(page, tr("Corridor"), {{tr("Distance ± (km)"), distance}, automatic});
  QObject::connect(distance, QOverload<double>::of(&QDoubleSpinBox::valueChanged), w, [this] {
    automaticDistance = false;
    select();
  });
  QObject::connect(automatic, &QPushButton::clicked, w, [this] {
    automaticDistance = true;
    defaultDistance();
    select();
  });

  pdfButton = new QPushButton(tr("Save PDF…"), w);
  pdfButton->setObjectName("profileSavePdf");
  extractButton = new QPushButton(tr("Open as survey"), w);
  extractButton->setObjectName("profileExtract");
  extractButton->setToolTip(
      tr("Open a copy of the corridor stations with their original data and masks. Display "
         "rotation is not applied to the copied survey."));
  csvButton = new QPushButton(tr("Station CSV…"), w);
  csvButton->setObjectName("profileCsv");

  w->addToolGroup(page, tr("Output"), {extractButton, csvButton, pdfButton});
  QObject::connect(extractButton, &QPushButton::clicked, w, [this] { extractSurvey(); });
  QObject::connect(csvButton, &QPushButton::clicked, w, [this] { saveCsv(); });
  QObject::connect(pdfButton, &QPushButton::clicked, w, [this] { savePdf(); });
  w->setExportButton("pdf", pdfButton);
  w->setExportButton("csv", csvButton);

  buildAppearance();
  buildStrikeControls();

  QObject::connect(dataset, QOverload<int>::of(&QComboBox::currentIndexChanged), w, [this] {
    periods();
    plots(true);
  });
  QObject::connect(vertical, QOverload<int>::of(&QComboBox::currentIndexChanged), w, [this] { plots(true); });
  for (auto *c : {palette, quantities, tensorColor, roseBand, bins})
    QObject::connect(c, QOverload<int>::of(&QComboBox::currentIndexChanged), w, [this, c] {
      if (c == tensorColor) {
        QSignalBlocker a(tensorMin), b(tensorMax);
        tensorMin->setValue(c->currentIndex() == 2 ? -10. : c->currentIndex() == 1 ? -90. : 0.);
        tensorMax->setValue(c->currentIndex() == 2 ? 10. : 90.);
      }
      plots(false);
    });
  for (auto *c : {periodMin, periodMax})
    QObject::connect(c, QOverload<int>::of(&QComboBox::currentIndexChanged), w, [this, c] {
      if (periodMin->currentIndex() > periodMax->currentIndex()) {
        auto *other = c == periodMin ? periodMax : periodMin;
        QSignalBlocker b(other);
        other->setCurrentIndex(c->currentIndex());
      }
      bands();
      plots(true);
    });
  for (auto *c : {cells, equalStations, filterTensor, directions[0], directions[1], directions[2]})
    QObject::connect(c, &QCheckBox::toggled, w, [this] { plots(false); });
  for (auto *s :
       {gap, rhoMin, rhoMax, phaseMin, phaseMax, tensorMin, tensorMax, glyphSize, skew, ellipticity})
    QObject::connect(s, QOverload<double>::of(&QDoubleSpinBox::valueChanged), w, [this, s] {
      for (auto range : {std::make_pair(rhoMin, rhoMax), std::make_pair(phaseMin, phaseMax),
                         std::make_pair(tensorMin, tensorMax)})
        if (range.first->value() >= range.second->value()) {
          auto *other = s == range.first ? range.second : range.first;
          QSignalBlocker block(other);
          other->setValue(s->value() + (s == range.first ? 1. : -1.) * std::pow(10., -other->decimals()));
        }
      plots(false);
    });
}

void ProfileWindow::Impl::buildAppearance() {
  auto *w = owner;
  const auto page = tr("Profile appearance");
  palette = combo(w, "profilePalette", PlotColorMaps::names());
  quantities = combo(w, "profileQuantities", {tr("XY / YX"), tr("Berdichevsky / SSQ"), tr("Determinant")});
  quantities->setToolTip(
      tr("Uses the same complex impedance quantities and masks as impedance analysis. YX is sign-reversed. "
         "The "
         "Rotate to strike option changes the data axes; otherwise XY/YX remain the stored components."));
  cells = new QCheckBox(tr("Cells"), w);
  cells->setObjectName("profileCells");
  cells->setChecked(true);
  cells->setToolTip(tr("Color each measured sample's bounded cell. No interpolation. Turn off for sample "
                       "markers. Masked values and large station/period gaps stay blank. Stations with "
                       "identical along-profile offsets overlap; narrow the corridor to separate them."));
  gap = spin(w, "profileGap", 1.01, 100., 2.);
  ToolTips::set(gap, tr("Maximum period ratio spanned by one sample cell. Larger gaps remain blank; this "
                        "never fills missing or masked data."));

  w->addToolGroup(page, tr("Scalar sections"),
                  {{tr("Response"), quantities}, cells, {tr("Gap ratio"), gap}, {tr("Colormap"), palette}});
  rhoMin = spin(w, "profileRhoMin", .0001, 1e9 - 1, 1., 4);
  rhoMax = spin(w, "profileRhoMax", .0002, 1e9, 10000., 4);
  phaseMin = spin(w, "profilePhaseMin", -180., 179.99, 0.);
  phaseMax = spin(w, "profilePhaseMax", -179.99, 180., 90.);
  ToolTips::set(rhoMin, tr("Logarithmic color limits in Ω m."));
  ToolTips::set(phaseMin, tr("Linear color limits in degrees; out-of-range values use endpoint colors."));

  w->addToolGroup(page, tr("Color ranges"),
                  {{tr("ρa min"), rhoMin},
                   {tr("ρa max"), rhoMax},
                   {tr("Phase min"), phaseMin},
                   {tr("Phase max"), phaseMax}});
  tensorColor = combo(w, "profileTensorColor", {tr("φmax (°)"), tr("φmin (°)"), tr("Skew β (°)")});
  tensorMin = spin(w, "profileTensorMin", -180., 179.99, 0.);
  tensorMax = spin(w, "profileTensorMax", -179.99, 180., 90.);
  glyphSize = spin(w, "profileGlyphSize", 3., 80., 14., 0);
  ToolTips::set(glyphSize,
                tr("Ellipse major diameter in pixels. Geometry is independent of axis aspect ratio. "
                   "Up within each ellipse is the selected data x axis (north unless rotated); "
                   "right is +90°. Vertical "
                   "placement is period/frequency, not depth."));
  auto *tensorPalette = combo(w, "profileTensorPalette", PlotColorMaps::names());
  QObject::connect(tensorPalette, QOverload<int>::of(&QComboBox::currentIndexChanged), palette,
                   &QComboBox::setCurrentIndex);
  QObject::connect(palette, QOverload<int>::of(&QComboBox::currentIndexChanged), tensorPalette,
                   &QComboBox::setCurrentIndex);

  w->addToolGroup(page, tr("Phase tensors"),
                  {{tr("Color"), tensorColor},
                   {tr("Size"), glyphSize},
                   {tr("Min"), tensorMin},
                   {tr("Max"), tensorMax},
                   {tr("Colormap"), tensorPalette}});
}

void ProfileWindow::Impl::buildStrikeControls() {
  auto *w = owner;
  const auto page = tr("Strike tools");
  rotate = new QCheckBox(tr("Rotate to strike"), w);
  rotate->setObjectName("profileRotateStrike");
  rotate->setToolTip(tr(
      "Rotate the displayed data axes clockwise from geographic north, assuming stored x/y channels use "
      "north/east axes. The drawn line, station "
      "coordinates, original data, errors and masks stay unchanged. XY uses electric field parallel to the "
      "chosen strike axis. Phase-tensor strike has a 90° ambiguity; +90° swaps the axes."));
  strikeMode = combo(w, "profileStrikeMode", {tr("Auto (observed)"), tr("Manual")});
  strikeAngle = spin(w, "profileStrikeAngle", -181., 180., 0., 2);
  strikeAngle->setSuffix("°");
  ToolTips::set(strikeAngle,
                tr("Clockwise from north. Auto uses the selected corridor's observed phase tensors, "
                   "period range and rose band, with the skew/ellipticity thresholds and station "
                   "weighting below. Manual accepts a chosen angle."));
  swapStrike = new QPushButton("+90°", w);
  swapStrike->setObjectName("profileSwapStrike");
  strikeInfo = new QLabel(w);
  strikeInfo->setObjectName("profileStrikeInfo");

  w->addToolGroup(page, tr("Rotation"),
                  {rotate, strikeMode, {tr("Strike"), strikeAngle}, swapStrike, strikeInfo});

  const QStringList titles{tr("PT azimuth"), tr("Real tipper normal"), tr("Imaginary tipper normal")};
  for (unsigned i = 0; i < 3; ++i) {
    directions[i] = new QCheckBox(titles[i], w);
    directions[i]->setObjectName(QString("profileDirection%1").arg(i));
    directions[i]->setChecked(i < 2);
  }
  equalStations = new QCheckBox(tr("Equal stations"), w);
  equalStations->setObjectName("profileEqualStations");
  equalStations->setChecked(true);
  equalStations->setToolTip(tr(
      "Give each contributing station total weight one in roses and automatic strike, so denser period "
      "sampling does not dominate. "
      "Otherwise every valid station-period sample has equal weight. Roses are axial (0–180°), mirrored on "
      "the opposite side; PT strike has an additional 90° ambiguity. Tipper normals are perpendicular to "
      "the induction direction, not an independently determined geological strike."));

  w->addToolGroup(page, tr("Rose directions"), {directions[0], directions[1], directions[2], equalStations});

  roseBand = combo(w, "profileRoseBand", {});
  bins = combo(w, "profileRoseBins", {"5°", "10°", "15°", "30°"});
  bins->setCurrentIndex(1);
  filterTensor = new QCheckBox(tr("Filter PT"), w);
  filterTensor->setObjectName("profileFilterTensor");
  filterTensor->setChecked(true);
  skew = spin(w, "profileMaxSkew", 0., 90., 3.);
  ellipticity = spin(w, "profileMinEllipticity", 0., 1., .1);
  ToolTips::set(skew, tr("Auto strike and filtered PT rose: maximum absolute skew, in degrees. Does not "
                         "change masks or section visibility."));
  ToolTips::set(
      ellipticity,
      tr("Auto strike and filtered PT rose: (1 − axis ratio)/(1 + axis ratio). Nearly circular tensors "
         "have poorly defined "
         "azimuths. Exactly circular tensors and zero tipper vectors are always excluded from roses."));

  w->addToolGroup(page, tr("Quality and weighting"),
                  {{tr("Band"), roseBand},
                   {tr("Bins"), bins},
                   filterTensor,
                   {tr("|β| ≤"), skew},
                   {tr("Ellipticity ≥"), ellipticity}});
  QObject::connect(rotate, &QCheckBox::toggled, w, [this] { plots(false); });
  QObject::connect(strikeMode, QOverload<int>::of(&QComboBox::currentIndexChanged), w, [this] {
    if (strikeMode->currentIndex() == 1 && !manualStrikeSet) {
      manualStrike =
          std::isfinite(inferredStrike.degrees) ? inferredStrike.degrees + (swappedStrike ? 90. : 0.) : 0.;
      manualStrikeSet = true;
    }
    plots(false);
  });
  QObject::connect(strikeAngle, QOverload<double>::of(&QDoubleSpinBox::valueChanged), w,
                   [this](double angle) {
                     if (strikeMode->currentIndex() == 1) {
                       manualStrike = angle;
                       manualStrikeSet = true;
                       plots(false);
                     }
                   });
  QObject::connect(swapStrike, &QPushButton::clicked, w, [this] {
    if (strikeMode->currentIndex() == 0)
      swappedStrike = !swappedStrike;
    else
      manualStrike = std::remainder(manualStrike + 90., 180.);
    plots(false);
  });
}
