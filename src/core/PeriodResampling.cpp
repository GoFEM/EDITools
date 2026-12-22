#include "core/PeriodResampling.h"
#include <algorithm>
#include <cmath>
#include <iterator>
#include <stdexcept>

namespace {
using namespace PeriodResampling;
const double missing = std::numeric_limits<double>::quiet_NaN();
bool same_period(double a, double b) { return std::abs(a - b) <= 32. * std::numeric_limits<double>::epsilon() * std::max(a, b); }
bool finite(std::complex<double> z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
bool valid_error(double e) { return std::isfinite(e) && e >= 0.; }
struct Point {
  double period, error, imagError;
  std::complex<double> value;
  bool enabled;
  unsigned index;
  bool hasValue;
};
struct Value {
  std::complex<double> value{missing, missing};
  double error = missing, imagError = missing;
  Record record;
};

// Periods are sorted once per station. Only complete enabled samples can
// bracket a target. Masked samples still matter for exact hits and barriers.
struct Series {
  std::vector<Point> points;
  std::vector<unsigned> usable;
  std::vector<double> masked;

  void index() {
    for(unsigned i = 0; i < points.size(); ++i) {
      const auto &p = points[i];
      if(!p.enabled) masked.push_back(p.period);
      else if(finite(p.value)) usable.push_back(i);
    }
  }

  std::vector<Point>::const_iterator first(double target) const {
    return std::lower_bound(points.begin(), points.end(), target, [](const Point &p, double t) {
      return p.period < t && !same_period(p.period, t);
    });
  }

  bool tensor_masked(const Record &record, bool barriers) const {
    const auto exact = std::lower_bound(masked.begin(), masked.end(), record.period, [](double p, double t) {
      return p < t && !same_period(p, t);
    });
    if(exact != masked.end() && same_period(*exact, record.period)) return true;
    if(!barriers) return false;
    const auto it = std::lower_bound(masked.begin(), masked.end(), record.lower);
    return it != masked.end() && *it <= record.upper;
  }
};

Value interpolate(const Series &series, double target, const Options &options)
{
  Value result;
  result.record.period = target;
  for(auto it = series.first(target); it != series.points.end() && same_period(it->period, target); ++it) {
    if(it->enabled && !it->hasValue) continue;
    result.value = it->value; result.error = it->error; result.imagError = it->imagError;
    result.record.lower = result.record.upper = it->period;
    result.record.status = !it->enabled ? Status::Masked : (finite(it->value) ? Status::Existing : Status::Missing);
    return result;
  }
  const auto &usable = series.usable;
  const auto upper = std::lower_bound(usable.begin(), usable.end(), target, [&](unsigned i, double t) {
    return series.points[i].period < t;
  });
  if(upper == usable.begin() || upper == usable.end()) {
    result.record.status = usable.empty() ? Status::Missing : Status::Outside;
    return result;
  }
  const auto &left = series.points[*std::prev(upper)], &right = series.points[*upper];
  result.record.lower = left.period; result.record.upper = right.period;
  if(options.maskedBarriers) {
    const auto mask = std::upper_bound(series.masked.begin(), series.masked.end(), left.period);
    if(mask != series.masked.end() && *mask < right.period) {
      result.record.status = Status::Masked; return result;
    }
  }
  const double span = std::log(right.period) - std::log(left.period);
  if(span > std::log(options.maximumRatio) + 32. * std::numeric_limits<double>::epsilon()) {
    result.record.status = Status::Gap; return result;
  }
  if(!valid_error(left.error) || !valid_error(right.error) ||
     !valid_error(left.imagError) || !valid_error(right.imagError)) {
    result.record.status = Status::InvalidError; return result;
  }
  const double weight = (std::log(target) - std::log(left.period)) / span;
  result.value = (1. - weight) * left.value + weight * right.value;
  result.error = (1. - weight) * left.error + weight * right.error;
  result.imagError = (1. - weight) * left.imagError + weight * right.imagError;
  result.record.status = finite(result.value) && valid_error(result.error) && valid_error(result.imagError)
                       ? Status::Interpolated : Status::Missing;
  return result;
}
}

// Keep access to the station's raw errors and masks here so exact samples can be copied losslessly.
struct PeriodResamplingAccess {
  using Grid = std::vector<std::pair<double, unsigned>>;
  static Grid grid(const MTStationData &s) {
    Grid result;
    result.reserve(s.freqs.size());
    for(unsigned i = 0; i < s.freqs.size(); ++i) {
      if(!std::isfinite(s.freqs[i]) || s.freqs[i] <= 0.) continue;
      const double period = 1. / s.freqs[i];
      if(std::isfinite(period) && period > 0.) result.emplace_back(period, i);
    }
    std::sort(result.begin(), result.end());
    return result;
  }
  static std::vector<Point> points(const MTStationData &s, unsigned c, const Grid &grid) {
    std::vector<Point> result;
    result.reserve(grid.size());
    for(const auto &item: grid) {
      const auto period = item.first;
      const auto i = item.second;
      if(c < 4) result.push_back({period, s.Z_err_floor[c][i], s.Z_imag_err_floor[c][i], s.Z[c][i], s.Z_mask[c][i], i,
                                 std::isfinite(s.Z[c][i].real()) || std::isfinite(s.Z[c][i].imag())});
      else if(c < 6) result.push_back({period, s.T_err_floor[c-4][i], s.T_imag_err_floor[c-4][i], s.T[c-4][i], s.T_mask[c-4][i], i,
                                      std::isfinite(s.T[c-4][i].real()) || std::isfinite(s.T[c-4][i].imag())});
      else result.push_back({period, s.PT_err[c-6][i], 0., {s.PT[c-6][i], 0.}, s.PT_mask[c-6][i], i, std::isfinite(s.PT[c-6][i])});
    }
    return result;
  }
  static void copy_sample(MTStationData &out, unsigned to, const MTStationData &in, unsigned from,
                          std::array<Value, 10> &values) {
    for(unsigned c = 0; c < 10; ++c) {
      bool preserve = false;
      if(c < 4) {
        preserve = !in.Z_mask[c][from] || std::isfinite(in.Z[c][from].real()) || std::isfinite(in.Z[c][from].imag());
        if(preserve) {
          out.Z[c][to] = in.Z[c][from]; out.Z_err[c][to] = in.Z_err[c][from];
          out.Z_imag_err[c][to] = in.Z_imag_err[c][from];
          out.Z_imag_err_floor[c][to] = in.Z_imag_err_floor[c][from];
          out.Z_err_floor[c][to] = in.Z_err_floor[c][from]; out.Z_mask[c][to] = in.Z_mask[c][from];
        }
        if(!in.Z_mask[c][from] || std::isfinite(in.Rho[c][from])) {
          out.Rho[c][to] = in.Rho[c][from]; out.Rho_err[c][to] = in.Rho_err[c][from]; out.Z_mask[c][to] = in.Z_mask[c][from];
        }
        if(!in.Z_mask[c][from] || std::isfinite(in.Phs[c][from])) {
          out.Phs[c][to] = in.Phs[c][from]; out.Phs_err[c][to] = in.Phs_err[c][from]; out.Z_mask[c][to] = in.Z_mask[c][from];
        }
      } else if(c < 6) {
        const auto k = c - 4;
        preserve = !in.T_mask[k][from] || std::isfinite(in.T[k][from].real()) || std::isfinite(in.T[k][from].imag());
        if(preserve) {
          out.T[k][to] = in.T[k][from]; out.T_err[k][to] = in.T_err[k][from];
          out.T_imag_err[k][to] = in.T_imag_err[k][from];
          out.T_imag_err_floor[k][to] = in.T_imag_err_floor[k][from];
          out.T_err_floor[k][to] = in.T_err_floor[k][from]; out.T_mask[k][to] = in.T_mask[k][from];
        }
      } else {
        const auto k = c - 6;
        preserve = !in.PT_mask[k][from] || std::isfinite(in.PT[k][from]);
        if(preserve) { out.PT[k][to] = in.PT[k][from]; out.PT_err[k][to] = in.PT_err[k][from]; out.PT_mask[k][to] = in.PT_mask[k][from]; }
      }
      if(preserve) {
        auto &record = values[c].record;
        record.lower = record.upper = 1. / in.freqs[from];
        const bool enabled = c < 4 ? in.Z_mask[c][from] : (c < 6 ? in.T_mask[c-4][from] : in.PT_mask[c-6][from]);
        const bool complete = c < 4 ? finite(in.Z[c][from]) : (c < 6 ? finite(in.T[c-4][from]) : std::isfinite(in.PT[c-6][from]));
        record.status = !enabled ? Status::Masked : (complete ? Status::Existing : Status::Missing);
      }
    }
  }
  static std::shared_ptr<MTSurveyData> run(const MTSurveyData &source, const std::vector<double> &targets,
                                        const Options &options, const std::set<std::string> &selection) {
    auto result = std::make_shared<MTSurveyData>(source);
    if(selection.empty()) result->m_survey_name = source.get_survey_name() + " (resampled)";
    auto &rows = result->m_response_observations;
    rows.erase(std::remove_if(rows.begin(), rows.end(), [&](const MTResponseData::Scalar &row) {
      return selection.empty() || selection.count(row.receiver);
    }), rows.end());
    result->m_resampling_source = std::make_shared<MTSurveyData>(source);
    result->m_resampling_info = {};
    auto &info = result->m_resampling_info;
    info.method = "Linear real/imaginary transfer functions versus log(period); weighted endpoint standard errors";
    info.maximumRatio = options.maximumRatio; info.maskedBarriers = options.maskedBarriers; info.periods = targets;
    std::set<double> frequencies;
    for(double p: targets) frequencies.insert(1. / p);
    for(auto &entry: result->m_stations_data) {
      if(!selection.empty() && !selection.count(entry.first)) continue;
      const auto &input = source.get_station_data(entry.first);
      const auto periods = grid(input);
      std::array<Series, 10> series;
      bool hasImpedance = false;
      for(unsigned c = 0; c < 10; ++c) {
        series[c].points = points(input, c, periods);
        series[c].index();
        if(c < 4) for(const auto &p: series[c].points) hasImpedance |= p.hasValue;
      }
      MTStationData output;
      output.set_size(frequencies.size(), true); output.set_frequencies(frequencies);
      output.station_name = input.station_name; output.file_name = input.file_name;
      output.set_marker(input.marker());
      output.location = input.location; output.is_active = input.is_active; output.error_floor = input.error_floor;
      std::vector<std::array<Value, 10>> values(output.freqs.size());
      for(unsigned f = 0; f < output.freqs.size(); ++f) {
        const double target = 1. / output.freqs[f];
        for(unsigned c = 0; c < 10; ++c) {
          auto &v = values[f][c];
          if(c >= 6 && hasImpedance) v.record.period = target;
          else v = interpolate(series[c], target, options);
          v.record.station = entry.first; v.record.component = c;
          const bool enabled = available(v.record.status);
          if(c < 4) {
            output.Z[c][f] = enabled ? v.value : std::complex<double>(missing, missing);
            output.Z_err[c][f] = output.Z_err_floor[c][f] = v.error;
            output.Z_imag_err[c][f] = output.Z_imag_err_floor[c][f] = v.imagError;
            output.Z_mask[c][f] = enabled;
          } else if(c < 6) {
            output.T[c-4][f] = enabled ? v.value : std::complex<double>(missing, missing);
            output.T_err[c-4][f] = output.T_err_floor[c-4][f] = v.error;
            output.T_imag_err[c-4][f] = output.T_imag_err_floor[c-4][f] = v.imagError;
            output.T_mask[c-4][f] = enabled;
          }
        }
      }
      output.calculate_apparent_resistivity(); output.calculate_phase(); output.calculate_phase_tensor();
      for(unsigned f = 0; f < output.freqs.size(); ++f)
        output.propagate_errors(f, {true, true, true, true});
      for(unsigned f = 0; f < output.freqs.size(); ++f) {
        const double target = 1. / output.freqs[f];
        auto &v = values[f];
        for(unsigned c = 6; c < 10; ++c) {
          if(hasImpedance) {
            Record record = v[c].record;
            record.lower = target; record.upper = target; record.status = Status::Derived;
            for(unsigned z = 0; z < 4; ++z) {
              if(!available(v[z].record.status)) record.status = v[z].record.status;
              if(v[z].record.lower > 0.) record.lower = std::min(record.lower, v[z].record.lower);
              record.upper = std::max(record.upper, v[z].record.upper);
            }
            // Tensor masks are independent of impedance masks and must survive derivation.
            if(series[c].tensor_masked(record, options.maskedBarriers)) record.status = Status::Masked;
            const double a = output.Z[0][f].real(), b = output.Z[1][f].real();
            const double cc = output.Z[2][f].real(), d = output.Z[3][f].real();
            const double scale = std::max({std::abs(a), std::abs(b), std::abs(cc), std::abs(d)});
            if(available(record.status) && (!(scale > 0.) || !std::isfinite(output.PT[c-6][f]) ||
               std::abs((a / scale) * (d / scale) - (b / scale) * (cc / scale)) < 1e-12)) record.status = Status::Missing;
            output.PT_mask[c-6][f] = available(record.status);
            if(!available(record.status)) output.PT[c-6][f] = missing;
            v[c].record = record;
          } else {
            output.PT[c-6][f] = available(v[c].record.status) ? v[c].value.real() : missing;
            output.PT_err[c-6][f] = v[c].error;
            output.PT_mask[c-6][f] = available(v[c].record.status);
            // A directly supplied tensor needs no impedance, whose masks must remain enabled for maps.
            output.Z_mask[c-6][f] = true;
          }
        }
        const auto exact = series[0].first(target);
        if(exact != series[0].points.end() && same_period(exact->period, target))
          copy_sample(output, f, input, exact->index, v);
        for(const auto &item: v) info.records.push_back(item.record);
      }
      entry.second = std::move(output);
    }
    return result;
  }
};

namespace PeriodResampling {
const char *component_name(unsigned c) {
  static const char *names[] = {"Zxx", "Zxy", "Zyx", "Zyy", "Tzx", "Tzy", "PTxx", "PTxy", "PTyx", "PTyy"};
  if(c >= 10) throw std::invalid_argument("Invalid component.");
  return names[c];
}
const char *status_name(Status s) {
  switch(s) {
    case Status::Existing: return "Existing";
    case Status::Interpolated: return "Interpolated";
    case Status::Derived: return "Derived from impedance";
    case Status::Masked: return "Masked / mask barrier";
    case Status::Outside: return "Outside component range";
    case Status::Gap: return "Gap too large";
    case Status::InvalidError: return "Invalid endpoint error";
    default: return "Missing / incomplete";
  }
}
bool available(Status s) { return s == Status::Existing || s == Status::Interpolated || s == Status::Derived; }
std::vector<double> validate_periods(std::vector<double> periods) {
  if(periods.empty() || periods.size() > 2000) throw std::invalid_argument("Specify between 1 and 2000 target periods.");
  for(double p: periods) if(!std::isfinite(p) || p <= 0. || !std::isfinite(1. / p) || 1. / p <= 0.)
    throw std::invalid_argument("Periods must be finite, positive seconds with representable frequencies.");
  std::sort(periods.begin(), periods.end());
  periods.erase(std::unique(periods.begin(), periods.end(), same_period), periods.end());
  return periods;
}
std::vector<double> logarithmic_grid(double minimum, double maximum, unsigned pointsPerDecade) {
  validate_periods({minimum, maximum});
  if(maximum < minimum || pointsPerDecade < 1) throw std::invalid_argument("Set ordered period limits and at least one point per decade.");
  const double steps = (std::log10(maximum) - std::log10(minimum)) * pointsPerDecade;
  if(steps > 1999.) throw std::invalid_argument("Grid exceeds 2000 periods; reduce density or range.");
  std::vector<double> result;
  for(unsigned i = 0; i <= static_cast<unsigned>(steps); ++i)
    result.push_back(std::exp(std::log(minimum) + std::log(10.) * double(i) / pointsPerDecade));
  if(!same_period(result.back(), maximum)) result.push_back(maximum);
  else result.back() = maximum;
  return validate_periods(result);
}
std::vector<Sample> layout(const MTStationData &station, unsigned c) {
  component_name(c);
  std::vector<Sample> result;
  for(const auto &p: PeriodResamplingAccess::points(station, c, PeriodResamplingAccess::grid(station)))
    result.push_back({p.period, !station.active() || !p.enabled ? Status::Masked : (finite(p.value) ? Status::Existing : Status::Missing)});
  return result;
}
std::set<std::string> savedSelection(const MTSurveyData &survey) {
  std::set<std::string> names;
  for(const auto &row : survey.resampling_info().records) names.insert(row.station);
  if(auto *source = survey.resampling_source()) {
    if(names.size() == source->n_stations() && std::all_of(names.begin(), names.end(),
       [&](const std::string &name) { return source->is_station_present(name); })) names.clear();
  }
  return names;
}

GridChanges gridChanges(const MTSurveyData &survey) {
  const auto *source = survey.resampling_source();
  if(!source) throw std::invalid_argument("No saved source in this survey.");
  const auto &info = survey.resampling_info();
  const auto original = resample(*source, info.periods, {info.maximumRatio, info.maskedBarriers}, savedSelection(survey));
  GridChanges changes;
  const auto same = [](double a, double b) {
    return a == b || (std::isnan(a) && std::isnan(b)) ||
      (std::isfinite(a) && std::isfinite(b) && std::abs(a-b) <= 1.e-10 * std::max(std::abs(a), std::abs(b)));
  };
  for(const auto &name : original->get_stations_names()) {
    if(!survey.is_station_present(name)) { ++changes.layout; continue; }
    const auto &before = original->get_station_data(name), &now = survey.get_station_data(name);
    changes.activity += before.active() != now.active();
    if(before.frequencies() != now.frequencies()) { ++changes.layout; continue; }
    const auto grid = PeriodResamplingAccess::grid(before);
    for(unsigned c = 0; c < 10; ++c) {
      const auto a = PeriodResamplingAccess::points(before, c, grid);
      const auto b = PeriodResamplingAccess::points(now, c, grid);
      for(std::size_t i = 0; i < a.size(); ++i) {
        changes.masks += a[i].enabled != b[i].enabled;
        changes.values += !same(a[i].value.real(), b[i].value.real()) || !same(a[i].value.imag(), b[i].value.imag());
        changes.errors += !same(a[i].error, b[i].error) || !same(a[i].imagError, b[i].imagError);
      }
    }
  }
  for(const auto &name : survey.get_stations_names()) changes.layout += !original->is_station_present(name);
  return changes;
}

std::shared_ptr<MTSurveyData> resample(const MTSurveyData &source, const std::vector<double> &periods,
                                     const Options &options, const std::set<std::string> &selection) {
  const auto targets = validate_periods(periods);
  if(!std::isfinite(options.maximumRatio) || options.maximumRatio <= 1.) throw std::invalid_argument("Maximum bounding-period ratio must exceed 1.");
  if(source.n_stations() == 0) throw std::invalid_argument("Load a survey before resampling.");
  for(const auto &name: selection) if(!source.is_station_present(name))
    throw std::invalid_argument("Selected station is not present in the survey.");
  const auto count = selection.empty() ? source.n_stations() : selection.size();
  if(static_cast<double>(count) * targets.size() > 200000.) throw std::invalid_argument("Preview exceeds 200000 station-period cells; reduce the target grid.");
  return PeriodResamplingAccess::run(source, targets, options, selection);
}
}
