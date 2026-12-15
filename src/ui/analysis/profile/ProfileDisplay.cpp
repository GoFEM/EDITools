#include "ui/analysis/profile/ProfileWindowImpl.h"
#include "core/ImpedanceAnalysis.h"
#include "ui/plots/PlotColorMaps.h"
#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QGridLayout>
#include <QLabel>
#include <QPushButton>
#include <QSignalBlocker>
#include <QSplitter>
#include <QTabWidget>
#include <algorithm>
#include <cmath>

using Quantity = ImpedanceAnalysis::Quantity;

void ProfileWindow::Impl::buildDisplay(QSplitter *split) {
  auto *w = owner;
  auto *tabs = new QTabWidget(split);
  tabs->setObjectName("profileTabs");
  auto *scalarPage = new QWidget(tabs);
  auto *grid = new QGridLayout(scalarPage);
  for (unsigned i = 0; i < 4; ++i) {
    sections[i] = new ProfileSectionPlot(w);
    sections[i]->setObjectName(QString("profileSection%1").arg(i));
    grid->addWidget(sections[i], i / 2, i % 2);
  }
  tabs->addTab(scalarPage, tr("Resistivity / phase"));
  auto *tensorSplit = new QSplitter(Qt::Vertical, tabs);
  tensorSplit->setObjectName("profileTensorRoseSplit");
  tensors = new ProfileSectionPlot(w);
  tensors->setObjectName("profileTensorPlot");
  tensorSplit->addWidget(tensors);
  tabs->addTab(tensorSplit, tr("Phase tensors / strike"));
  roses = new ProfileRosePlot(tensorSplit);
  roses->setObjectName("profileRosePlot");
  tensorSplit->setSizes({450, 350});
  std::vector<ProfileSectionPlot *> linked(sections.begin(), sections.end());
  linked.push_back(tensors);
  for (auto *plot : linked)
    QObject::connect(plot, &ProfileSectionPlot::stationClicked, w,
                     [this](const QString &name) { highlight(name); });
  for (auto *plot : linked)
    for (bool horizontal : {true, false}) {
      auto *axis = horizontal ? plot->xAxis : plot->yAxis;
      QObject::connect(axis, QOverload<const QCPRange &>::of(&QCPAxis::rangeChanged), w,
                       [this, linked, plot, horizontal](const QCPRange &range) {
                         if (updatingPlots)
                           return;
                         updatingPlots = true;
                         for (auto *other : linked)
                           if (other != plot) {
                             (horizontal ? other->xAxis : other->yAxis)->setRange(range);
                             other->replot(QCustomPlot::rpQueuedReplot);
                           }
                         updatingPlots = false;
                       });
    }
}
bool ProfileWindow::Impl::inRoseBand(double period) const {
  if (roseBand->currentIndex() <= 0)
    return true;
  const int decade = roseBand->currentData().toInt();
  return period >= std::pow(10., decade) * (1. - 1e-10) && period < std::pow(10., decade + 1) * (1. - 1e-10);
}
bool ProfileWindow::Impl::tensorForStrike(const MTMapData::PhaseTensor &tensor) const {
  const double shape = (1. - tensor.axisRatio) / (1. + tensor.axisRatio);
  return shape > 1e-8 && shape >= ellipticity->value() && std::abs(tensor.skew) <= skew->value();
}
QString ProfileWindow::Impl::frame() const {
  if (!rotate->isChecked())
    return tr("geographic north");
  return std::isfinite(rotation) ? tr("strike %1° clockwise from north").arg(rotation, 0, 'f', 2)
                                 : tr("strike unavailable");
}
void ProfileWindow::Impl::updateStrike(double low, double high) {
  const bool rotating = rotate->isChecked(), automaticMode = strikeMode->currentIndex() == 0;
  for (auto *control : std::vector<QWidget *>{strikeMode, swapStrike, strikeInfo})
    owner->setToolVisible(control, rotating);
  owner->setToolVisible(strikeAngle, rotating && !automaticMode);
  const bool quality = filterTensor->isChecked() || (rotating && automaticMode);
  owner->setToolVisible(skew, quality);
  owner->setToolVisible(ellipticity, quality);
  owner->setToolVisible(gap, cells->isChecked());

  std::vector<ProfileAnalysis::Direction> directions;
  if (survey)
    for (const auto &site : offsets) {
      const auto &station = survey->get_station_data(site.name);
      for (unsigned f = 0; f < station.frequencies().size(); ++f) {
        const double period = 1. / station.frequencies()[f];
        MTMapData::PhaseTensor tensor;
        if (!std::isfinite(period) || period < low * (1. - 1e-10) || period > high * (1. + 1e-10) ||
            !inRoseBand(period))
          continue;
        if (MTMapData::phase_tensor(station, f, tensor) && tensorForStrike(tensor))
          directions.push_back({site.name, tensor.azimuth});
      }
    }
  inferredStrike = ProfileAnalysis::estimateStrike(directions, equalStations->isChecked());
  const bool automatic = strikeMode->currentIndex() == 0;
  const double chosen = automatic ? inferredStrike.degrees + (swappedStrike ? 90. : 0.) : manualStrike;
  {
    QSignalBlocker block(strikeAngle);
    strikeAngle->setMinimum(automatic ? -181. : -180.);
    strikeAngle->setSpecialValueText(automatic ? QStringLiteral("—") : QString());
    strikeAngle->setReadOnly(automatic);
    strikeAngle->setValue(std::isfinite(chosen) ? chosen : -181.);
  }
  swapStrike->setEnabled(std::isfinite(chosen));
  rotation = rotate->isChecked() ? chosen : 0.;
  strikeInfo->setText(
      automatic ? (!std::isfinite(chosen)
                       ? tr("No estimate — choose Manual")
                       : tr("%1 sites · R₄ %2%3")
                             .arg(inferredStrike.stations)
                             .arg(inferredStrike.concentration, 0, 'f', 2)
                             .arg(inferredStrike.concentration < .25 ? tr(" · weak agreement") : QString()))
                : tr("Manual axes"));
  strikeInfo->setToolTip(
      tr("Observed phase tensors: %1 samples from %2 stations. The fourth circular moment averages "
         "principal axes modulo 90°. R₄ measures directional agreement, not statistical confidence. +90° "
         "chooses the other ambiguous axis. Skew and ellipticity thresholds always apply to automatic "
         "strike, even when the rose filter is off.")
          .arg(inferredStrike.samples)
          .arg(inferredStrike.stations));
  status->setText(vertices.size() < 2
                      ? tr("Click at least two map vertices to define a profile. Right-click to finish.")
                      : tr("%1 stations · %2 km profile · ±%3 km corridor · UTM distances · data x axis: %4")
                            .arg(offsets.size())
                            .arg(ProfileAnalysis::length(vertices), 0, 'f', 2)
                            .arg(distance->value(), 0, 'f', 3)
                            .arg(frame()));
  pdfButton->setEnabled(!offsets.empty() && std::isfinite(rotation));
}
void ProfileWindow::Impl::plots(bool fit) {
  updatingPlots = true;
  std::array<std::vector<ProfileGlyph>, 5> data;
  std::array<std::vector<ProfileAnalysis::Direction>, 3> angles;
  const auto *active = source();
  const double low = periodMin->currentData().toDouble(), high = periodMax->currentData().toDouble();
  updateStrike(low, high);
  const bool frequency = vertical->currentIndex() == 1;
  const std::array<Quantity, 2> components =
      quantities->currentIndex() == 0 ? std::array<Quantity, 2>{{Quantity::XY, Quantity::YX}}
      : quantities->currentIndex() == 1
          ? std::array<Quantity, 2>{{Quantity::Berdichevsky, Quantity::SSQ}}
          : std::array<Quantity, 2>{{Quantity::Determinant, Quantity::Determinant}};
  std::vector<double> along;
  for (const auto &s : offsets)
    along.push_back(s.along);
  const auto horizontal = ProfileAnalysis::cells(along, stationSpacing);
  for (auto *plot : sections)
    plot->setStations(offsets, stationSpacing);
  tensors->setStations(offsets, stationSpacing);
  for (unsigned i = 0; i < offsets.size(); ++i) {
    const auto &offset = offsets[i];
    if (!std::isfinite(rotation) || !active || !active->is_station_present(offset.name))
      continue;
    const auto &station = active->get_station_data(offset.name);
    if (!station.active())
      continue;
    std::vector<std::pair<double, unsigned>> periods;
    for (unsigned f = 0; f < station.frequencies().size(); ++f) {
      double p = 1. / station.frequencies()[f];
      if (std::isfinite(p) && p > 0.)
        periods.emplace_back(std::log10(p), f);
    }
    std::sort(periods.begin(), periods.end());
    std::vector<double> logs;
    for (const auto &p : periods)
      logs.push_back(p.first);
    const auto bounds = ProfileAnalysis::cells(logs, std::log10(gap->value()));
    for (unsigned j = 0; j < periods.size(); ++j) {
      const double p = std::pow(10., periods[j].first);
      if (p < low * (1. - 1e-10) || p > high * (1. + 1e-10))
        continue;
      const unsigned f = periods[j].second;
      ProfileGlyph glyph{QString::fromStdString(offset.name),
                         offset.along,
                         p,
                         horizontal[i][0],
                         horizontal[i][1],
                         bounds[j][0],
                         bounds[j][1],
                         NAN,
                         {}};
      for (unsigned c = 0; c < (components[0] == components[1] ? 1u : 2u); ++c) {
        const auto sample = ImpedanceAnalysis::sample(station, components[c], f, rotation);
        glyph.value = sample.resistivity();
        if (std::isfinite(glyph.value) && glyph.value > 0.)
          data[c].push_back(glyph);
        glyph.value = sample.phase();
        if (std::isfinite(glyph.value))
          data[c + 2].push_back(glyph);
      }
      const bool tensor = MTMapData::phase_tensor(station, f, glyph.tensor);
      if (tensor) {
        glyph.tensor.azimuth = std::fmod(glyph.tensor.azimuth - rotation + 540., 180.);
        glyph.value = tensorColor->currentIndex() == 0   ? glyph.tensor.phiMax
                      : tensorColor->currentIndex() == 1 ? glyph.tensor.phiMin
                                                         : glyph.tensor.skew;
        data[4].push_back(glyph);
      }
      if (!inRoseBand(p))
        continue;
      if (tensor && glyph.tensor.axisRatio < 1. - 1e-8 &&
          (!filterTensor->isChecked() || tensorForStrike(glyph.tensor)))
        angles[0].push_back({offset.name, glyph.tensor.azimuth});
      for (unsigned component = 0; component < 2; ++component) {
        std::array<double, 2> v;
        if (MTMapData::induction_vector(station, f, component == 1, v) && std::hypot(v[0], v[1]) > 1e-12)
          angles[component + 1].push_back(
              {offset.name, std::atan2(v[1], v[0]) * 180. / std::acos(-1.) + 90. - rotation});
      }
    }
  }
  auto colors = PlotColorMaps::gradient(palette->currentText());
  for (unsigned i = 0; i < 4; ++i) {
    const bool rho = i < 2;
    sections[i]->setVisible(i % 2 == 0 || quantities->currentIndex() != 2);
    const auto title =
        QString(rho ? "ρa %1 (Ω m)" : "Phase %1 (°)")
            .arg(QString::fromUtf8(ImpedanceAnalysis::name(components[i % 2])) +
                 (rotate->isChecked() && quantities->currentIndex() == 0 ? QStringLiteral("′") : QString()));
    sections[i]->setSamples(
        std::move(data[i]), frequency, false, cells->isChecked(), glyphSize->value(), title, colors,
        rho ? QCPRange(rhoMin->value(), rhoMax->value()) : QCPRange(phaseMin->value(), phaseMax->value()),
        rho);
  }
  tensors->setReference(frame());
  tensors->setSamples(std::move(data[4]), frequency, true, false, glyphSize->value(),
                      tensorColor->currentText(), colors, QCPRange(tensorMin->value(), tensorMax->value()),
                      false);
  if (fit) {
    const double left = along.empty() ? 0. : along.front() - .5 * stationSpacing;
    const double right = along.empty() ? 1. : along.back() + .5 * stationSpacing;
    const double bottom = low > 0. ? low / std::sqrt(gap->value()) : .1;
    const double top = high > 0. ? high * std::sqrt(gap->value()) : 100.;
    std::vector<ProfileSectionPlot *> linked(sections.begin(), sections.end());
    linked.push_back(tensors);
    for (auto *plot : linked) {
      plot->xAxis->setRange(left, right);
      plot->yAxis->setRange(frequency ? 1. / top : bottom, frequency ? 1. / bottom : top);
      plot->replot();
    }
  }
  updatingPlots = false;
  std::vector<ProfileRosePlot::Panel> panels;
  const unsigned binValues[]{5, 10, 15, 30};

  for (unsigned i = 0; i < 3; ++i)
    if (directions[i]->isChecked())
      panels.push_back(
          {directions[i]->text(), QColor::fromRgb(colors.color(.2 + .3 * i, QCPRange(0., 1.))),
           ProfileAnalysis::rose(angles[i], binValues[bins->currentIndex()], equalStations->isChecked())});
  roses->setPanels(std::move(panels),
                   tr("%1 · %2–%3 s · 0° = %4")
                       .arg(roseBand->currentText())
                       .arg(low, 0, 'g', 5)
                       .arg(high, 0, 'g', 5)
                       .arg(frame()),
                   rotate->isChecked());
}
