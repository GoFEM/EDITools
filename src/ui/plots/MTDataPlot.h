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

#ifndef MT_DATA_PLOT_H
#define MT_DATA_PLOT_H

#include "qcustomplot.h"

#include "core/MTStationData.h"
#include "ui/plots/TFViewStyle.h"

namespace AutoMask { struct Result; }

namespace PlotColors
{
  const std::vector<QColor> &componentColors();
  const std::vector<QColor> &tipperScalarColors();
  QColor masked();
  QColor tipperReal();
  QColor tipperImaginary();
  QColor tipperMasked();
}

class MyCustomPlot: public QCustomPlot
{
public:
  MyCustomPlot(QWidget *parent):
    QCustomPlot(parent)
  {}

  void  keyPressEvent(QKeyEvent *event)
  {
    if(event->key() == Qt::Key_X)
      for(auto *rect: axisRects()) rect->setRangeZoomAxes(nullptr, rect->axis(QCPAxis::atLeft));
    else if(event->key() == Qt::Key_D)
      setSelectionRectMode(QCP::srmNone);

    QCustomPlot::keyPressEvent(event);
  }

  void keyReleaseEvent(QKeyEvent *event)
  {
    if(event->key() == Qt::Key_X)
      for(auto *rect: axisRects()) rect->setRangeZoomAxes(rect->axis(QCPAxis::atBottom), rect->axis(QCPAxis::atLeft));
    else if(event->key() == Qt::Key_D)
      setSelectionRectMode(QCP::srmSelect);

    QCustomPlot::keyReleaseEvent(event);
  }
};

class MTDataPlot: public QObject
{
  Q_OBJECT

public:
  MTDataPlot(QCustomPlot* plot);
  virtual ~MTDataPlot();

  virtual void set_observed_data(MTStationData &data, bool rescaleAxes = true) = 0;
  virtual void set_predicted_data(const MTStationData &data, bool rescaleAxes = false) = 0;
  virtual void clear_predicted_data();
  virtual void clear_observed_data();
  void set_mask_preview(const std::vector<std::pair<RealDataType, double>> &edits,
                        const AutoMask::Result *review = nullptr);

  void set_associated_plot(MTDataPlot &plot);
  void set_split_components(bool split);
  virtual void set_view_style(const TFViewStyle &style);

  void set_error_bars_visible(bool on);
  void set_component_visibility(const std::array<bool, 4> &visible);
  const std::array<bool, 4> &component_visibility() const { return m_componentVisible; }
  void set_masking_mode(bool on);
  void set_link_tensor_masks(bool on) { m_linkTensorMasks = on; }
  void set_y_axis_autoscale(bool on, bool diagonal = false);
  bool y_axis_autoscale(bool diagonal = false) const;
  void set_y_axis_range(double lower, double upper, bool diagonal = false);
  QCPRange y_axis_range(bool diagonal = false) const;
  QCPRange fixed_y_axis_range(bool diagonal = false) const;

signals:
  void observationsChanged();
  void componentVisibilityChanged();

public slots:
  void maskSelectedData();
  void invMaskSelectedData();
  void unmaskSelectedData();
  void dataSelected(bool selected);
  void plotContextRequest(QPoint pos);
  virtual void showPointToolTip(QMouseEvent* event);

protected:
  QColor view_color(unsigned index) const { return QColor(QString::fromStdString(m_viewStyle.colors.at(index))); }
  virtual void apply_component_visibility();
  virtual void set_legend_component_visible(unsigned component, bool visible);
  void rebuild_component_legend(const std::vector<int> &graphIndices);
  void update_component_legend();
  virtual std::vector<RealDataType> get_graph_data_types(const QCPGraph *graph) const;

  void set_graph_data(const std::vector<std::vector<bool>> &mask,
                      const std::vector<dvector> &data,
                      const std::vector<dvector> &data_err,
                      const dvector &frequencies,
                      const std::vector<dvector> &phaseResistivity = {});

  void set_graph_responses(const std::vector<dvector> &data,
                           const dvector &frequencies,
                           const std::vector<dvector> &phaseResistivity = {});

  void set_layout_generic(const std::vector<QString> &data_graph_names,
                          const std::vector<QString> &masked_graph_names);

  void apply_axis_ranges(bool rescaleAxes, bool useDefaultYRange = false,
                         const QCPRange &defaultYRange = QCPRange());

  void mask_selected_data(bool on);

protected:
  MTDataPlot* m_associated_plot;
  QCustomPlot* m_plot;
  QMenu* m_contextMenu;

  MTStationData *m_data;

  std::vector<QCPErrorBars*> m_errorBars;

  std::map<std::string, RealDataType> m_name2type;

  bool m_yAxisAutoscale;
  QCPRange m_fixedYRange;
  bool m_diagonalAutoscale = true;
  QCPRange m_fixedDiagonalRange{.1, 1000.};
  TFViewStyle m_viewStyle;
  std::array<bool, 4> m_componentVisible{{true, true, true, true}};
  bool m_errorBarsVisible = true;
  bool m_linkTensorMasks = true;
  std::vector<QCPAbstractItem *> m_maskPreview;
  struct ReviewHint {
    QCPAxisRect *axis;
    double first, last, value;
    QString text;
  };
  std::vector<ReviewHint> m_reviewHints;
  QCPAxisRect *m_diagonalAxes = nullptr;
  QCPLegend *m_diagonalLegend = nullptr;
};

#endif
