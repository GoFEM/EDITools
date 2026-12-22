/*
 * The EDI Tools application.
 *
 * Copyright (C) 2024 Alexander Grayver
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#include "ui/plots/MTDataPlot.h"
#include "ui/masking/AutoMaskDisplay.h"
#include <QCheckBox>
#include <QSignalBlocker>
#include <QStyleOptionButton>
#include <algorithm>
#include <functional>

namespace {
bool suppressPhase(const std::vector<dvector> &rho, unsigned component, unsigned sample)
{
  // Phase-only responses have no companion resistivity and remain visible.
  return !rho.empty() && std::isfinite(rho[component][sample]) && rho[component][sample] <= 1e-9;
}

// Native checkboxes handle mouse, keyboard and accessibility on screen. The
// legend item draws the same controls when QCustomPlot exports without widgets.
class ComponentLegendItem : public QCPPlottableLegendItem
{
public:
  ComponentLegendItem(QCPLegend *legend, QCPGraph *graph, int component,
                      const std::function<void(bool)> &toggle)
    : QCPPlottableLegendItem(legend, graph), m_checkBox(new QCheckBox(legend->parentPlot()))
  {
    m_checkBox->setObjectName("componentVisibility" + QString::number(component));
    m_checkBox->setFont(font());
    setSelectable(false);
    sync();
    QObject::connect(m_checkBox, &QCheckBox::toggled, m_checkBox, toggle);
    QObject::connect(legend->parentPlot(), &QCustomPlot::afterReplot, m_checkBox, [this] {
      m_checkBox->setGeometry(rect());
      m_checkBox->setVisible(realVisibility());
      m_checkBox->raise();
    });
  }

  ~ComponentLegendItem() override { delete m_checkBox.data(); }

  void sync()
  {
    const QSignalBlocker block(m_checkBox);
    m_checkBox->setChecked(mPlottable->visible());
    m_checkBox->setText(mPlottable->name());
    m_checkBox->setAccessibleName(QObject::tr("Show %1").arg(mPlottable->name()));
    m_checkBox->setToolTip(QObject::tr("Show or hide %1 points, error bars and response curves on this plot.")
                             .arg(mPlottable->name()));
    auto palette = m_checkBox->palette();
    const auto *graph = static_cast<QCPGraph *>(mPlottable);
    palette.setColor(QPalette::WindowText, graph->visible() ? graph->scatterStyle().pen().color() : QColor("#808080"));
    m_checkBox->setPalette(palette);
  }

protected:
  QSize minimumOuterSizeHint() const override
  {
    return m_checkBox->sizeHint() + QSize(mMargins.left() + mMargins.right(), mMargins.top() + mMargins.bottom());
  }

  void draw(QCPPainter *painter) override
  {
    if(!painter->modes().testFlag(QCPPainter::pmNoCaching)) return;
    QStyleOptionButton option;
    option.initFrom(m_checkBox);
    option.rect = rect();
    option.text = m_checkBox->text();
    option.state &= ~(QStyle::State_On | QStyle::State_Off | QStyle::State_HasFocus | QStyle::State_MouseOver);
    option.state |= m_checkBox->isChecked() ? QStyle::State_On : QStyle::State_Off;
    painter->save();
    painter->setFont(m_checkBox->font());
    m_checkBox->style()->drawControl(QStyle::CE_CheckBox, &option, painter, m_checkBox);
    painter->restore();
  }

private:
  QPointer<QCheckBox> m_checkBox;
};
}

namespace PlotColors
{
namespace
{
const QColor &componentXX()
{
  static const QColor color("#579BC9");
  return color;
}

const QColor &componentXY()
{
  static const QColor color("#1D5FA2");
  return color;
}

const QColor &componentYX()
{
  static const QColor color("#B45309");
  return color;
}

const QColor &componentYY()
{
  static const QColor color("#D08738");
  return color;
}
}

const std::vector<QColor> &componentColors()
{
  // Tensor rows form two hue families: XX/XY blue, YX/YY orange.
  // Keep the off-diagonal components darker than their diagonal partners.
  static const std::vector<QColor> colors = {
    componentXX(),
    componentXY(),
    componentYX(),
    componentYY()
  };
  return colors;
}

const std::vector<QColor> &tipperScalarColors()
{
  // Preserve the established tipper palette independently of impedance colors.
  static const std::vector<QColor> colors = {
    QColor("#2563EB"),
    QColor("#D97706"),
    QColor("#60A5FA"),
    QColor("#FBBF24")
  };
  return colors;
}

QColor masked()
{
  static const QColor color("#9CA3AF");
  return color;
}

QColor tipperReal()
{
  static const QColor color("#111827");
  return color;
}

QColor tipperImaginary()
{
  static const QColor color("#6B7280");
  return color;
}

QColor tipperMasked()
{
  static const QColor color("#BFC4CC");
  return color;
}
}

MTDataPlot::MTDataPlot(QCustomPlot *plot):
  m_associated_plot(nullptr), m_plot(plot), m_data(nullptr),
  m_yAxisAutoscale(true), m_fixedYRange(plot->yAxis->range())
{
  m_contextMenu = new QMenu(m_plot);
  m_contextMenu->addAction(tr("Mask"), this, &MTDataPlot::maskSelectedData);
  m_contextMenu->addAction(tr("Inverted Mask"), this, &MTDataPlot::invMaskSelectedData);
  m_contextMenu->addAction(tr("Unmask"), this, &MTDataPlot::unmaskSelectedData);

  m_plot->setFocusPolicy(Qt::StrongFocus);

  connect(m_plot, SIGNAL(mouseMove(QMouseEvent*)), this, SLOT(showPointToolTip(QMouseEvent*)));
}

MTDataPlot::~MTDataPlot() = default;

void MTDataPlot::set_associated_plot(MTDataPlot &plot)
{
  m_associated_plot = &plot;
}

void MTDataPlot::set_split_components(bool split)
{
  if(split == bool(m_diagonalAxes)) return;
  if(split) {
    m_diagonalAxes = new QCPAxisRect(m_plot);
    m_plot->plotLayout()->addElement(0, 1, m_diagonalAxes);
    auto *x = m_diagonalAxes->axis(QCPAxis::atBottom);
    auto *y = m_diagonalAxes->axis(QCPAxis::atLeft);
    x->setScaleType(QCPAxis::stLogarithmic);
    x->setTicker(m_plot->xAxis->ticker()); x->setLabel(m_plot->xAxis->label());
    x->setRange(m_plot->xAxis->range());
    y->setScaleType(m_plot->yAxis->scaleType()); y->setTicker(m_plot->yAxis->ticker());
    y->setLabel(m_plot->yAxis->label());
    connect(m_plot->xAxis, qOverload<const QCPRange &>(&QCPAxis::rangeChanged), x,
            qOverload<const QCPRange &>(&QCPAxis::setRange));
    connect(x, qOverload<const QCPRange &>(&QCPAxis::rangeChanged), m_plot->xAxis,
            qOverload<const QCPRange &>(&QCPAxis::setRange));
    m_diagonalLegend = new QCPLegend;
    m_diagonalLegend->setBrush(m_plot->legend->brush());
    m_diagonalAxes->insetLayout()->addElement(m_diagonalLegend, Qt::AlignLeft | Qt::AlignTop);
  }
  for(int i = 0; i < m_plot->graphCount(); ++i) {
    const bool diagonal = split && (i % 4 == 0 || i % 4 == 3);
    auto *x = diagonal ? m_diagonalAxes->axis(QCPAxis::atBottom) : m_plot->xAxis;
    auto *y = diagonal ? m_diagonalAxes->axis(QCPAxis::atLeft) : m_plot->yAxis;
    m_plot->graph(i)->setKeyAxis(x); m_plot->graph(i)->setValueAxis(y);
    if(i < int(m_errorBars.size())) {
      m_errorBars[i]->setKeyAxis(x); m_errorBars[i]->setValueAxis(y);
    }
  }
  if(!split) {
    m_plot->plotLayout()->remove(m_diagonalAxes);
    m_plot->plotLayout()->simplify();
    m_diagonalAxes = nullptr; m_diagonalLegend = nullptr;
  }
  rebuild_component_legend({0, 1, 2, 3});
}

void MTDataPlot::set_error_bars_visible(bool on)
{
  m_errorBarsVisible = on;
  apply_component_visibility();
}

void MTDataPlot::set_component_visibility(const std::array<bool, 4> &visible)
{
  m_componentVisible = visible;
  apply_component_visibility();
  m_plot->replot();
}

void MTDataPlot::set_legend_component_visible(unsigned component, bool visible)
{
  auto components = m_componentVisible;
  components.at(component) = visible;
  set_component_visibility(components);
  emit componentVisibilityChanged();
}

void MTDataPlot::rebuild_component_legend(const std::vector<int> &graphIndices)
{
  m_plot->legend->clearItems();
  if(m_diagonalLegend) m_diagonalLegend->clearItems();
  for(int component: graphIndices) {
    auto *legend = m_diagonalLegend && (component == 0 || component == 3) ? m_diagonalLegend : m_plot->legend;
    legend->addItem(new ComponentLegendItem(legend, m_plot->graph(component), component,
      [this, component](bool visible) { set_legend_component_visible(component, visible); }));
  }
}

void MTDataPlot::update_component_legend()
{
  for(auto *legend: {m_plot->legend, m_diagonalLegend}) if(legend)
    for(int i = 0; i < legend->itemCount(); ++i)
      if(auto *item = dynamic_cast<ComponentLegendItem *>(legend->item(i))) item->sync();
}

void MTDataPlot::apply_component_visibility()
{
  for(int i = 0; i < m_plot->graphCount(); ++i) {
    auto *graph = m_plot->graph(i);
    const bool visible = m_componentVisible[i % 4];
    graph->setVisible(visible);
    // Rectangle selection tests hidden graphs too. Only visible observations
    // (active or masked) may be selected; calculated responses stay read-only.
    graph->setSelectable(visible && i < static_cast<int>(m_errorBars.size())
                         ? QCP::stMultipleDataRanges : QCP::stNone);
    if(!visible) graph->setSelection(QCPDataSelection());
  }
  for(unsigned i = 0; i < m_errorBars.size(); ++i)
    m_errorBars[i]->setVisible(m_errorBarsVisible && m_componentVisible[i % 4]);
  update_component_legend();
}

void MTDataPlot::set_masking_mode(bool on)
{
  if(on)
    m_plot->setSelectionRectMode(QCP::srmSelect);
  else
    m_plot->setSelectionRectMode(QCP::srmNone);
}

void MTDataPlot::set_y_axis_autoscale(bool on, bool diagonal)
{
  (diagonal ? m_diagonalAutoscale : m_yAxisAutoscale) = on;
}

bool MTDataPlot::y_axis_autoscale(bool diagonal) const
{
  return diagonal ? m_diagonalAutoscale : m_yAxisAutoscale;
}

void MTDataPlot::set_y_axis_range(double lower, double upper, bool diagonal)
{
  (diagonal ? m_fixedDiagonalRange : m_fixedYRange) = QCPRange(lower, upper);
}

QCPRange MTDataPlot::y_axis_range(bool diagonal) const
{
  if(diagonal && m_diagonalAxes)
    return m_diagonalAutoscale ? m_diagonalAxes->axis(QCPAxis::atLeft)->range() : m_fixedDiagonalRange;
  return m_yAxisAutoscale ? m_plot->yAxis->range() : m_fixedYRange;
}

QCPRange MTDataPlot::fixed_y_axis_range(bool diagonal) const
{
  return diagonal ? m_fixedDiagonalRange : m_fixedYRange;
}

void MTDataPlot::set_view_style(const TFViewStyle &style)
{
  m_viewStyle = style;
  for(int i = 0; i < m_plot->graphCount(); ++i) {
    auto *graph = m_plot->graph(i);
    const auto color = QColor(QString::fromStdString(style.colors[i >= 4 && i < 8 ? 4 : i % 4]));
    auto pen = graph->pen(); pen.setColor(color); pen.setWidthF(style.lineWidth); graph->setPen(pen);
    if(i < 8) {
      auto scatter = graph->scatterStyle();
      scatter.setPen(QPen(color));
      scatter.setBrush(i < 4 ? QBrush(color) : QBrush(Qt::NoBrush));
      scatter.setSize(style.markerSize); graph->setScatterStyle(scatter);
      auto selected = graph->selectionDecorator()->scatterStyle();
      selected.setSize(style.markerSize + 4.);
      graph->selectionDecorator()->setScatterStyle(selected, QCPScatterStyle::spSize);
      m_errorBars[i]->setPen(QPen(color, style.lineWidth));
    }
  }
  update_component_legend();
  m_plot->replot(QCustomPlot::rpQueuedReplot);
}

void MTDataPlot::dataSelected(bool selected)
{
  if(!selected)
    return;

  m_plot->replot();
}

void MTDataPlot::plotContextRequest(QPoint pos)
{
  m_contextMenu->popup(m_plot->mapToGlobal(pos));
}

void MTDataPlot::showPointToolTip(QMouseEvent *event)
{
  auto *rect = m_plot->axisRectAt(event->pos());
  if(!rect) return;
  double x = rect->axis(QCPAxis::atBottom)->pixelToCoord(event->pos().x());
  double y = rect->axis(QCPAxis::atLeft)->pixelToCoord(event->pos().y());

  QStringList tips;
  for(const auto &hint : m_reviewHints) {
    if(rect != hint.axis) continue;
    if(std::isfinite(hint.value)) {
      if(std::abs(rect->axis(QCPAxis::atBottom)->coordToPixel(hint.first)-event->pos().x()) <= 7 &&
         std::abs(rect->axis(QCPAxis::atLeft)->coordToPixel(hint.value)-event->pos().y()) <= 7)
        tips.prepend(hint.text);
    } else if(x >= hint.first/1.055 && x <= hint.last*1.055) tips.append(hint.text);
  }
  tips.removeDuplicates();
  m_plot->setToolTip(tips.empty() ? QString("X: %1\nY: %2").arg(x).arg(y) : tips.join("\n\n"));
}

std::vector<RealDataType> MTDataPlot::get_graph_data_types(const QCPGraph *graph) const
{
  auto itype = m_name2type.find(graph->name().toStdString());
  if(itype == m_name2type.end())
    return {};

  return {itype->second};
}

void MTDataPlot::set_graph_data(const std::vector<std::vector<bool>> &mask,
                                const std::vector<dvector> &data,
                                const std::vector<dvector> &data_err,
                                const dvector &frequencies,
                                const std::vector<dvector> &phaseResistivity)
{
  // QCPGraph sorts by period, but QCPErrorBars follows insertion order.
  // Sort once for every component and keep the values and errors together.
  std::vector<unsigned> order;
  for(unsigned j = 0; j < frequencies.size(); ++j)
    if(std::isfinite(frequencies[j]) && frequencies[j] > 0. && std::isfinite(1. / frequencies[j]))
      order.push_back(j);
  std::sort(order.begin(), order.end(), [&](unsigned a, unsigned b) {
    return frequencies[a] > frequencies[b];
  });
  for(unsigned i = 0; i < data.size(); ++i) {
    QVector<double> x[2], y[2], errors[2];
    for(unsigned j : order) {
      if(suppressPhase(phaseResistivity, i, j)) continue;
      const int masked = !mask[i][j];
      x[masked].push_back(1. / frequencies[j]);
      y[masked].push_back(data[i][j]);
      errors[masked].push_back(data_err[i][j]);
    }
    for(unsigned masked : {0u, 1u}) {
      const auto index = i + masked * data.size();
      m_plot->graph(index)->setData(x[masked], y[masked], true);
      m_errorBars[index]->setData(errors[masked]);
    }
  }
}

void MTDataPlot::set_graph_responses(const std::vector<dvector> &data,
                                     const dvector &frequencies,
                                     const std::vector<dvector> &phaseResistivity)
{
  for(unsigned i = 0; i < data.size(); ++i) {
    QVector<double> x, y;
    bool has_values = false;
    for(unsigned j = 0; j < frequencies.size(); ++j) {
      if(!std::isfinite(frequencies[j]) || frequencies[j] <= 0. || !std::isfinite(1. / frequencies[j])) continue;
      x.push_back(1. / frequencies[j]);
      const bool valid = std::isfinite(data[i][j]) && !suppressPhase(phaseResistivity, i, j);
      y.push_back(valid ? data[i][j] : std::numeric_limits<double>::quiet_NaN());
      has_values |= valid;
    }
    if(!has_values) { x.clear(); y.clear(); }
    m_plot->graph(i + data.size()*2)->setData(x, y);
  }
}

void MTDataPlot::clear_predicted_data()
{
  for(int i = static_cast<int>(m_errorBars.size()); i < m_plot->graphCount(); ++i)
    m_plot->graph(i)->data()->clear();
}

void MTDataPlot::set_layout_generic(const std::vector<QString> &data_graph_names,
                                    const std::vector<QString> &masked_graph_names)
{
  const auto &colors = PlotColors::componentColors();
  const QColor maskedColor = PlotColors::masked();

  for(unsigned i = 0; i < data_graph_names.size(); ++i)
  {
    QCPGraph* graph = m_plot->addGraph();
    graph->setName(data_graph_names[i]);
    graph->setLineStyle(QCPGraph::lsNone);
    graph->setScatterStyle(QCPScatterStyle(QCPScatterStyle::ssCircle, colors[i], colors[i], 5));
    graph->setSelectable(QCP::stMultipleDataRanges);

    QCPScatterStyle style = graph->selectionDecorator()->scatterStyle();
    style.setSize(9);
    graph->selectionDecorator()->setScatterStyle(style, QCPScatterStyle::spSize);
    graph->selectionDecorator()->setUsedScatterProperties(QCPScatterStyle::spSize);

    connect(graph, SIGNAL(selectionChanged(bool)),
            this, SLOT(dataSelected(bool)));

    m_errorBars.push_back(new QCPErrorBars(m_plot->xAxis, m_plot->yAxis));
    m_errorBars.back()->removeFromLegend();
    m_errorBars.back()->setPen(QPen(colors[i]));
    m_errorBars.back()->setSelectable(QCP::stNone);
    m_errorBars.back()->setDataPlottable(graph);
  }

  for(unsigned i = 0; i < masked_graph_names.size(); ++i)
  {
    QCPGraph* graph = m_plot->addGraph();
    graph->setName(masked_graph_names[i]);
    graph->setLineStyle(QCPGraph::lsNone);
    graph->setScatterStyle(QCPScatterStyle(QCPScatterStyle::ssCircle, maskedColor, 5));
    graph->setSelectable(QCP::stMultipleDataRanges);
    graph->selectionDecorator()->setScatterStyle(QCPScatterStyle(QCPScatterStyle::ssCircle, maskedColor, 8));
    graph->removeFromLegend();

    QCPScatterStyle style = graph->selectionDecorator()->scatterStyle();
    style.setSize(9);
    graph->selectionDecorator()->setScatterStyle(style, QCPScatterStyle::spSize);
    graph->selectionDecorator()->setUsedScatterProperties(QCPScatterStyle::spSize);

    connect(graph, SIGNAL(selectionChanged(bool)), this, SLOT(dataSelected(bool)));

    m_errorBars.push_back(new QCPErrorBars(m_plot->xAxis, m_plot->yAxis));
    m_errorBars.back()->removeFromLegend();
    m_errorBars.back()->setPen(QPen(maskedColor));
    m_errorBars.back()->setSelectable(QCP::stNone);
    m_errorBars.back()->setDataPlottable(graph);
  }

  for(unsigned i = 0; i < data_graph_names.size(); ++i)
  {
    QCPGraph* graph = m_plot->addGraph();
    graph->setName(data_graph_names[i] + " Predicted");
    graph->setLineStyle(QCPGraph::lsLine);
    graph->setPen(colors[i]);
    graph->setSelectable(QCP::stNone);
    graph->removeFromLegend();
  }

  m_plot->setNoAntialiasingOnDrag(true);
  m_plot->setInteractions(QCP::iRangeDrag | QCP::iRangeZoom | QCP::iSelectPlottables | QCP::iMultiSelect);
  m_plot->setSelectionRectMode(QCP::srmSelect);

  m_plot->legend->setVisible(true);
  m_plot->legend->setBrush(QBrush(QColor(255,255,255,100)));
  m_plot->axisRect()->insetLayout()->setInsetAlignment(0, Qt::AlignLeft|Qt::AlignTop); //
  rebuild_component_legend({0, 1, 2, 3});

  m_plot->setContextMenuPolicy(Qt::CustomContextMenu);
  connect(m_plot, SIGNAL(customContextMenuRequested(QPoint)), this, SLOT(plotContextRequest(QPoint)));
}

void MTDataPlot::apply_axis_ranges(bool rescaleAxes, bool useDefaultYRange,
                                   const QCPRange &defaultYRange)
{
  if(rescaleAxes && std::any_of(m_componentVisible.begin(), m_componentVisible.end(), [](bool visible) { return visible; }))
  {
    m_plot->xAxis->rescale(true);
    if(m_diagonalAxes) {
      auto *x = m_diagonalAxes->axis(QCPAxis::atBottom);
      // Include periods that only have diagonal observations.
      QCPRange range = m_plot->xAxis->range();
      x->rescale(true); range.expand(x->range()); m_plot->xAxis->setRange(range);
    }
    QCPRange xrange = m_plot->xAxis->range();
    m_plot->xAxis->setRange(xrange.lower / 2., xrange.upper * 2.);

    if(m_yAxisAutoscale)
    {
      if(useDefaultYRange)
        m_plot->yAxis->setRange(defaultYRange);
      else
        m_plot->yAxis->rescale(true);
    }
  }

  if(!m_yAxisAutoscale)
    m_plot->yAxis->setRange(m_fixedYRange);
  if(m_diagonalAxes) {
    auto *y = m_diagonalAxes->axis(QCPAxis::atLeft);
    if(!m_diagonalAutoscale) y->setRange(m_fixedDiagonalRange);
    else if(rescaleAxes) {
      if(useDefaultYRange) y->setRange(-180, 180);
      else y->rescale(true);
    }
  }
}

void MTDataPlot::mask_selected_data(bool on)
{
  if(!m_data) return;
  QList<QCPGraph*> selectedGraphs = m_plot->selectedGraphs();
  for(auto &graph: selectedGraphs)
  {
    if(!graph->visible() || graph->selectable() == QCP::stNone)
      continue;
    QCPDataSelection selection = graph->selection();
    std::set<RealDataType> types;
    for(auto type: get_graph_data_types(graph)) {
      const auto targets = MTStationData::mask_edit_types(type, m_linkTensorMasks);
      types.insert(targets.begin(), targets.end());
    }
    if(types.empty())
      continue;

    for (QCPDataRange dataRange: selection.dataRanges())
    {
      auto begin = graph->data()->at(dataRange.begin());
      auto end = graph->data()->at(dataRange.end());
      for (auto it = begin; it != end; ++it)
      {
        for(const auto type: types)
          m_data->set_data_mask(type, 1. / it->key, on);
      }
    }
  }

  set_observed_data(*m_data, false);
  if(m_associated_plot)
    m_associated_plot->set_observed_data(*m_associated_plot->m_data, false);
  emit observationsChanged();
}

void MTDataPlot::clear_observed_data()
{
  set_mask_preview({});
  m_data = nullptr;
  for(int i=0; i<m_plot->graphCount(); ++i) m_plot->graph(i)->data()->clear();
  for(auto *bars: m_errorBars) bars->data()->clear();
  m_plot->replot();
}

void MTDataPlot::set_mask_preview(const std::vector<std::pair<RealDataType, double>> &edits, const AutoMask::Result *review)
{
  for(auto *item : m_maskPreview) m_plot->removeItem(item);
  m_maskPreview.clear();
  m_reviewHints.clear();
  m_plot->setToolTip({});
  const auto overlays = review ? AutoMaskDisplay::overlays(*review) : std::vector<AutoMaskDisplay::Overlay>{};
  std::set<std::pair<QCPAxisRect *, unsigned>> shown;
  // The first four graphs hold observed components, including arrow anchors.
  // Read their displayed values so phase wrapping and tipper arrow mode match.
  for(int i = 0; i < std::min(4, m_plot->graphCount()); ++i) {
    auto *graph = m_plot->graph(i); if(!graph->visible()) continue;
    const auto types = get_graph_data_types(graph);
    std::set<double> periods;
    const auto displays = [&](RealDataType component) {
      return std::any_of(types.begin(), types.end(), [&](RealDataType type) {
      const bool z = (component >= RealZxx && component <= ImagZyy) &&
                     ((type >= RhoZxx && type <= PhsZyy) || (type >= RealZxx && type <= ImagZyy));
      const bool t = (component == RealTzx || component == RealTzy) &&
                     (type == RealTzx || type == RealTzy || type == ImagTzx || type == ImagTzy);
      return component == type || ((z || t) && type_to_column_table.at(component) == type_to_column_table.at(type));
      });
    };
    auto *axis = graph->keyAxis()->axisRect();
    for(unsigned n = 0; n < overlays.size(); ++n) {
      const auto &band = overlays[n];
      if(!displays(band.component) || !shown.emplace(axis, n).second) continue;
      m_maskPreview.push_back(AutoMaskDisplay::shade(m_plot, axis, band.first, band.last, band.stripe));
      m_reviewHints.push_back({axis, band.first, band.last, NAN, band.help});
    }
    if(review) for(const auto &p : review->points) {
      if(!displays(p.component)) continue;
      const double period = 1./p.frequency;
      auto hit = graph->data()->findBegin(period, false);
      if(hit == graph->data()->constEnd() || std::abs(hit->key-period) > 1.e-12*period || !std::isfinite(hit->value)) continue;
      QString text = tr("%1 · %2 Hz · %3 s").arg(AutoMask::componentName(p.component)).arg(p.frequency, 0, 'g', 8).arg(period, 0, 'g', 8);
      if(!p.reason.empty()) text += "\n" + QString::fromStdString(p.reason);
      if(!p.sources.empty()) text += "\n" + AutoMaskDisplay::sourceText(p);
      m_reviewHints.push_back({axis, period, period, hit->value, text});
    }
    for(const auto &edit : edits) if(displays(edit.first)) periods.insert(1./edit.second);
    for(double period : periods) {
      auto point = graph->data()->findBegin(period, false);
      if(point == graph->data()->constEnd() || std::abs(point->key-period) > 1e-12*period || !std::isfinite(point->value)) continue;
      auto *marker = new QCPItemTracer(m_plot); marker->setObjectName("autoMaskMarker");
      marker->setStyle(QCPItemTracer::tsCircle); marker->setSize(12); marker->setPen(QPen(QColor("#DC2626"), 2));
      marker->setSelectable(false); marker->position->setType(QCPItemPosition::ptPlotCoords);
      marker->position->setAxes(graph->keyAxis(), graph->valueAxis());
      marker->setClipAxisRect(graph->keyAxis()->axisRect());
      marker->position->setCoords(point->key, point->value); m_maskPreview.push_back(marker);
    }
  }
  m_plot->replot(QCustomPlot::rpQueuedReplot);
}

void MTDataPlot::maskSelectedData()
{
  mask_selected_data(false);
}

void MTDataPlot::invMaskSelectedData()
{
  if(!m_data) return;
  const auto &frequencies = m_data->frequencies();
  std::map<RealDataType, std::vector<bool>> selected;
  for(auto *graph: m_plot->selectedGraphs()) {
    if(!graph->visible() || graph->selectable() == QCP::stNone)
      continue;
    const auto types = get_graph_data_types(graph);
    for(auto type: types) if(!selected.count(type)) selected[type].assign(frequencies.size(), false);
    for(const auto &range: graph->selection().dataRanges()) {
      for(auto point = graph->data()->at(range.begin()); point != graph->data()->at(range.end()); ++point) {
        const double frequency = 1. / point->key;
        int closestIndex = -1; double closest = 1e-3;
        for(unsigned i = 0; i < frequencies.size(); ++i) {
          const double distance = std::abs(frequency - frequencies[i]) / frequencies[i];
          if(distance < closest) { closest = distance; closestIndex = i; }
        }
        if(closestIndex >= 0) for(auto type: types) selected[type][closestIndex] = true;
      }
    }
  }
  // A masked input wins over an unmask when selections share a paired diagonal,
  // a real/imaginary mask or a linked PT/Z entry. Plan before modifying data.
  std::map<RealDataType, std::vector<bool>> related;
  for(const auto &entry: selected) {
    for(auto type: MTStationData::mask_edit_types(entry.first, m_linkTensorMasks)) {
      if(!related.count(type)) related[type].assign(frequencies.size(), true);
      for(unsigned i = 0; i < frequencies.size(); ++i) related[type][i] = related[type][i] && entry.second[i];
    }
  }
  for(const auto &entry: related)
    for(unsigned i = 0; i < frequencies.size(); ++i) m_data->set_data_mask(entry.first, frequencies[i], entry.second[i]);

  set_observed_data(*m_data, false);

  if(m_associated_plot)
    m_associated_plot->set_observed_data(*m_associated_plot->m_data, false);
  emit observationsChanged();
}

void MTDataPlot::unmaskSelectedData()
{
  mask_selected_data(true);
}
