#include "ui/maps/SurveyMapPlot.h"
#include <algorithm>

SurveyMapPlot::SurveyMapPlot(QWidget *parent) : QCustomPlot(parent)
{
  connect(this, &QCustomPlot::afterLayout, this, &SurveyMapPlot::equalizeScale);
}

SurveyMapPlot::Extent SurveyMapPlot::requestedExtent() const
{
  // Dragging and wheel zoom change the axes directly.
  const Extent current{xAxis->range(), yAxis->range()};
  return current.x == displayed.x && current.y == displayed.y ? requested : current;
}

void SurveyMapPlot::setExtent(const Extent &extent)
{
  requested = displayed = extent;
  xAxis->setRange(extent.x);
  yAxis->setRange(extent.y);
}

void SurveyMapPlot::equalizeScale()
{
  const double width = axisRect()->width(), height = axisRect()->height();
  if(width <= 0. || height <= 0.) return;
  // A hidden tab can be only a few pixels high. Fitting the last displayed
  // ranges again on the next resize would permanently zoom the survey out.
  requested = requestedExtent();
  const auto beforeX = xAxis->range(), beforeY = yAxis->range();
  if(requested.x.size() / width > requested.y.size() / height) {
    xAxis->setRange(requested.x);
    yAxis->setRange(requested.y.center(), requested.x.size() * height / width, Qt::AlignCenter);
  } else {
    yAxis->setRange(requested.y);
    xAxis->setRange(requested.x.center(), requested.y.size() * width / height, Qt::AlignCenter);
  }
  displayed = {xAxis->range(), yAxis->range()};
  // The initial layout calculated ticks before the final panel size was known.
  if(displayed.x != beforeX || displayed.y != beforeY)
    axisRect()->update(QCPLayoutElement::upPreparation);
}

void SurveyMapPlot::fitStations(double minimumMargin)
{
  // Only the station graphs define the survey. Tensor curves and induction
  // arrows can be arbitrarily large. A line or single station also needs a
  // definite extent on both axes independent of the previous zoom.
  Extent bounds;
  bool found = false;
  for(int i = 0; i < graphCount(); ++i)
    for(const auto &point: *graph(i)->data()) {
      if(!found) {
        bounds = {{point.key, point.key}, {point.value, point.value}};
        found = true;
      } else {
        bounds.x.expand(point.key);
        bounds.y.expand(point.value);
      }
    }
  if(!found) {
    setExtent({{-1., 1.}, {-1., 1.}});
    return;
  }
  const double span = std::max({bounds.x.size(), bounds.y.size(), .1});
  const double margin = std::max(.08 * span, minimumMargin);
  setExtent({{bounds.x.lower - margin, bounds.x.upper + margin},
             {bounds.y.lower - margin, bounds.y.upper + margin}});
}

bool SurveyMapPlot::containsStation(const Extent &extent) const
{
  for(int i = 0; i < graphCount(); ++i)
    for(const auto &point: *graph(i)->data())
      if(extent.x.contains(point.key) && extent.y.contains(point.value)) return true;
  return false;
}
