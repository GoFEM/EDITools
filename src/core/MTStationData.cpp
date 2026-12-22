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

#include "core/MTStationData.h"

#include <algorithm>
#include <math.h>

#include <Eigen/Dense>

using dcomplex = std::complex<double>;

const double mu0 = 4.*M_PI*1e-7;

const std::map<RealDataType, unsigned> type_to_column_table =
{
  {RhoZxx, 0}, {PhsZxx, 0},
  {RhoZxy, 1}, {PhsZxy, 1},
  {RhoZyx, 2}, {PhsZyx, 2},
  {RhoZyy, 3}, {PhsZyy, 3},
  {RealZxx, 0}, {ImagZxx, 0},
  {RealZxy, 1}, {ImagZxy, 1},
  {RealZyx, 2}, {ImagZyx, 2},
  {RealZyy, 3}, {ImagZyy, 3},
  {RealTzy, 1}, {ImagTzy, 1},
  {RealTzx, 0}, {ImagTzx, 0},
  {PTxx, 0}, {PTxy, 1},
  {PTyx, 2}, {PTyy, 3}
};

std::string MTStationData::name() const
{
  return station_name;
}

void MTStationData::set_name(std::string new_name)
{
  station_name = new_name;
}

std::string MTStationData::file_path() const
{
  return file_name;
}

const std::array<double, 3> &MTStationData::position() const
{
  return location;
}

bool MTStationData::active() const
{
  return is_active;
}

void MTStationData::set_active(bool flag)
{
  is_active = flag;
}

const dvector &MTStationData::frequencies() const
{
  return freqs;
}

void MTStationData::set_frequencies(const std::set<double> &fvalues)
{
  if(freqs.size() != fvalues.size())
    throw std::runtime_error("Size mismatch.");

  freqs = std::vector<double>(fvalues.begin(), fvalues.end());
}

bool MTStationData::scalar_value(RealDataType type, unsigned f, double &value, double &error) const
{
  return scalar_sample(type, f, value, error) && std::isfinite(value);
}

bool MTStationData::scalar_sample(RealDataType type, unsigned f, double &value, double &error) const
{
  if(!is_active || f >= freqs.size()) return false;
  const auto column = type_to_column_table.find(type);
  if(column == type_to_column_table.end()) return false;
  const auto c = column->second;
  switch(type) {
  case RealZxx: case RealZxy: case RealZyx: case RealZyy:
  case ImagZxx: case ImagZxy: case ImagZyx: case ImagZyy: {
    if(!Z_mask[c][f]) return false;
    const bool real = type == RealZxx || type == RealZxy || type == RealZyx || type == RealZyy;
    value = real ? Z[c][f].real() : Z[c][f].imag();
    error = (real ? Z_err_floor : Z_imag_err_floor)[c][f];
    break;
  }
  case RealTzx: case RealTzy: case ImagTzx: case ImagTzy: {
    if(!T_mask[c][f]) return false;
    const bool real = type == RealTzx || type == RealTzy;
    value = real ? T[c][f].real() : T[c][f].imag();
    error = (real ? T_err_floor : T_imag_err_floor)[c][f];
    break;
  }
  case PTxx: case PTxy: case PTyx: case PTyy:
    if(!PT_mask[c][f]) return false;
    value = PT[c][f]; error = PT_err[c][f];
    break;
  case RhoZxx: case RhoZxy: case RhoZyx: case RhoZyy:
    if(!Z_mask[c][f]) return false;
    value = Rho[c][f]; error = Rho_err[c][f];
    break;
  case PhsZxx: case PhsZxy: case PhsZyx: case PhsZyy:
    if(!Z_mask[c][f]) return false;
    value = Phs[c][f]; error = Phs_err[c][f];
    break;
  default: return false;
  }
  return true;
}

void MTStationData::set_data(double frequency,
                             const std::vector<RealDataType> &types,
                             const std::vector<double> &values,
                             const std::vector<double> &errors)
{
  if(types.size() != values.size() || types.size() != errors.size())
    throw std::invalid_argument("Data types, values and errors must have the same length.");

  // Prefer the exact key so distinct, closely spaced response frequencies do
  // not overwrite one another. Keep the legacy tolerance for other callers.
  auto it = std::find(freqs.begin(), freqs.end(), frequency);
  if(it == freqs.end())
    it = std::find_if(freqs.begin(), freqs.end(), [frequency](double f) {
      return std::abs(f - frequency) < 1e-10;
    });
  if(it == freqs.end())
    return;
  const auto index = std::distance(freqs.begin(), it);
  for(unsigned i = 0; i < types.size(); ++i)
    set_scalar(types[i], index, values[i], errors[i]);
}

void MTStationData::set_scalar(RealDataType type, unsigned index, double value, double error)
{
  if(index >= freqs.size()) throw std::out_of_range("Invalid station frequency index.");
  const auto column = type_to_column_table.find(type);
  if(column == type_to_column_table.end()) return;
  const unsigned c = column->second;
  switch(type) {
  case RealZxx: case RealZxy: case RealZyx: case RealZyy:
    Z[c][index].real(value); Z_err_floor[c][index] = Z_err[c][index] = error; break;
  case ImagZxx: case ImagZxy: case ImagZyx: case ImagZyy:
    Z[c][index].imag(value); Z_imag_err_floor[c][index] = Z_imag_err[c][index] = error; break;
  case RealTzx: case RealTzy:
    T[c][index].real(value); T_err_floor[c][index] = T_err[c][index] = error; break;
  case ImagTzx: case ImagTzy:
    T[c][index].imag(value); T_imag_err_floor[c][index] = T_imag_err[c][index] = error; break;
  case PTxx: case PTxy: case PTyx: case PTyy:
    PT[c][index] = value; PT_err[c][index] = error; break;
  case RhoZxx: case RhoZxy: case RhoZyx: case RhoZyy:
    Rho[c][index] = value; Rho_err[c][index] = error; break;
  case PhsZxx: case PhsZxy: case PhsZyx: case PhsZyy:
    Phs[c][index] = value; Phs_err[c][index] = error; break;
  default: break;
  }
}

std::vector<std::vector<bool>> MTStationData::impedance_mask(bool includeInactive) const
{
  if(is_active || includeInactive)
    return Z_mask;
  else
  {
    auto mask = Z_mask;
    for(auto &m: mask)
      std::fill(m.begin(), m.end(), false);

    return mask;
  }
}

std::vector<std::vector<bool> > MTStationData::tipper_mask(bool includeInactive) const
{
  std::vector<std::vector<bool>> mask(4);
  mask[0] = T_mask[0];
  mask[1] = T_mask[1];
  mask[2] = T_mask[0];
  mask[3] = T_mask[1];

  if(!is_active && !includeInactive)
  {
    for(auto &m: mask)
      std::fill(m.begin(), m.end(), false);
  }

  return mask;
}

std::vector<std::vector<bool> > MTStationData::phase_tensor_mask(bool includeInactive) const
{
  if(is_active || includeInactive)
    return PT_mask;
  else
  {
    auto mask = PT_mask;
    for(auto &m: mask)
      std::fill(m.begin(), m.end(), false);

    return mask;
  }
}

void MTStationData::set_size(const unsigned n_frequencies, bool missing_values)
{
  edi_empty_error = {};
  freqs.assign(n_frequencies, 0.);

  const double initial = missing_values ? std::numeric_limits<double>::quiet_NaN() : 0.;
  Z.assign(4, cvector(n_frequencies, dcomplex(initial, initial)));
  T.assign(2, cvector(n_frequencies, dcomplex(initial, initial)));
  Rho.assign(4, dvector(n_frequencies, initial));
  Phs.assign(4, dvector(n_frequencies, initial));
  PT.assign(4, dvector(n_frequencies, initial));

  Z_err.assign(4, dvector(n_frequencies));
  T_err.assign(2, dvector(n_frequencies));
  Rho_err.assign(4, dvector(n_frequencies));
  Phs_err.assign(4, dvector(n_frequencies));
  PT_err.assign(4, dvector(n_frequencies));
  T_imag_err_floor = T_imag_err = T_err_floor = T_err;
  Z_imag_err_floor = Z_imag_err = Z_err_floor = Z_err;
  error_floor = 0.;

  Z_mask.assign(4, std::vector<bool>(n_frequencies, true));
  T_mask.assign(2, std::vector<bool>(n_frequencies, true));
  PT_mask.assign(4, std::vector<bool>(n_frequencies, true));

  is_active = true;
}

void MTStationData::decimate()
{
  freqs = decimate_vector(freqs);

  for(size_t i = 0; i < T.size(); ++i)
  {
    T[i] = decimate_vector(T[i]);
    T_err[i] = decimate_vector(T_err[i]);
    T_err_floor[i] = decimate_vector(T_err_floor[i]);
    T_imag_err[i] = decimate_vector(T_imag_err[i]);
    T_imag_err_floor[i] = decimate_vector(T_imag_err_floor[i]);
    T_mask[i] = decimate_vector(T_mask[i]);
  }

  for(size_t i = 0; i < Z.size(); ++i)
  {
    Z[i] = decimate_vector(Z[i]);
    Z_err[i] = decimate_vector(Z_err[i]);
    Z_err_floor[i] = decimate_vector(Z_err_floor[i]);
    Z_imag_err[i] = decimate_vector(Z_imag_err[i]);
    Z_imag_err_floor[i] = decimate_vector(Z_imag_err_floor[i]);
    Z_mask[i] = decimate_vector(Z_mask[i]);

    Rho[i] = decimate_vector(Rho[i]);
    Phs[i] = decimate_vector(Phs[i]);
    Rho_err[i] = decimate_vector(Rho_err[i]);
    Phs_err[i] = decimate_vector(Phs_err[i]);

    PT[i] = decimate_vector(PT[i]);
    PT_err[i] = decimate_vector(PT_err[i]);
    PT_mask[i] = decimate_vector(PT_mask[i]);
  }
}

void MTStationData::get_apparent_resistivity(std::vector<dvector> &data,
                                             std::vector<dvector> &error) const
{
  data = Rho;
  error = Rho_err;
}

void MTStationData::get_phase(std::vector<dvector> &data,
                              std::vector<dvector> &error) const
{
  data = Phs;
  error = Phs_err;
}

void MTStationData::get_tipper(std::vector<dvector> &data,
                               std::vector<dvector> &error) const
{
  data.assign(4, dvector(freqs.size()));

  for(unsigned i = 0; i < freqs.size(); ++i)
  {
    data[0][i] = T[0][i].real();
    data[1][i] = T[1][i].real();
    data[2][i] = T[0][i].imag();
    data[3][i] = T[1][i].imag();
  }

  error = {T_err_floor[0], T_err_floor[1], T_imag_err_floor[0], T_imag_err_floor[1]};
}

void MTStationData::get_phase_tensor(std::vector<dvector> &data,
                                     std::vector<dvector> &error) const
{
  data = PT;
  error = PT_err;
}

void MTStationData::calculate_apparent_resistivity()
{
  for(unsigned i = 0; i < Rho.size(); ++i)
    for(unsigned fidx = 0; fidx < freqs.size(); ++fidx)
      Rho[i][fidx] = 1. / (mu0 * 2. * M_PI * freqs[fidx]) * pow(std::abs(Z[i][fidx]), 2.);
}

void MTStationData::reverse_polarity(const std::array<bool, 5> &channels)
{
  const auto sign = [&channels](unsigned i) { return channels[i] ? -1 : 1; };
  for(unsigned c = 0; c < 4; ++c) {
    const int zsign = sign(c / 2) * sign(2 + c % 2);
    const int ptsign = sign(2 + c / 2) * sign(2 + c % 2);
    for(unsigned f = 0; f < freqs.size(); ++f) {
      if(zsign < 0) {
        Z[c][f] = -Z[c][f];
        if(std::isfinite(Phs[c][f])) Phs[c][f] = std::remainder(Phs[c][f] + 180., 360.);
      }
      if(ptsign < 0) PT[c][f] = -PT[c][f];
    }
  }
  for(unsigned c = 0; c < 2; ++c)
    if(sign(4) * sign(2 + c) < 0)
      for(auto &value : T[c]) value = -value;
}

void MTStationData::calculate_phase()
{
  for(unsigned i = 0; i < Rho.size(); ++i)
    for(unsigned fidx = 0; fidx < freqs.size(); ++fidx)
      Phs[i][fidx] = 180. / M_PI * atan2(Z[i][fidx].imag(), Z[i][fidx].real());
}

namespace {
Eigen::Matrix2d inverse_real(const std::vector<cvector> &z, unsigned f)
{
  Eigen::Matrix2d x;
  x << z[0][f].real(), z[1][f].real(), z[2][f].real(), z[3][f].real();
  return x.inverse();
}
}

void MTStationData::calculate_phase_tensor()
{
  for(unsigned f = 0; f < freqs.size(); ++f) {
    Eigen::Matrix2d y;
    y << Z[0][f].imag(), Z[1][f].imag(), Z[2][f].imag(), Z[3][f].imag();
    const Eigen::Matrix2d phi = inverse_real(Z, f) * y;
    for(unsigned c = 0; c < 4; ++c)
      PT[c][f] = phi(c / 2, c % 2);
  }
}

void MTStationData::set_error_floor(double val)
{
  // Imports also need the initial derived uncertainties, even at 0%.
  apply_error_floor({val}, true);
}

void MTStationData::load_shared_errors()
{
  // Some legacy projects stored just the absolute floor for tipper errors.
  for(size_t c = 0; c < T_err.size(); ++c)
    for(size_t f = 0; f < T_err[c].size(); ++f) {
      auto &effective = T_err_floor.at(c).at(f);
      const double measured = T_err[c][f];
      if(std::isfinite(effective))
        effective = measured >= 0. ? std::max(measured, effective) : measured;
    }
  Z_imag_err = Z_err;
  Z_imag_err_floor = Z_err_floor;
  T_imag_err = T_err;
  T_imag_err_floor = T_err_floor;
}

// Preview and application visit the same scalars. Never read through
// scalar_value here: a survey-wide floor also applies behind masks.
template<class Station, class Visit>
void MTStationData::visit_errors(Station &s, unsigned f, Visit visit)
{
  const double period = 1. / s.freqs[f];
  const auto scalar = [&](unsigned c, bool tipper, double reference, double value, double reported, auto &current) {
    const bool valid = std::isfinite(value) && std::isfinite(reported) && reported >= 0.;
    visit(ErrorFloor::Sample{period, reported, current, reference, tipper}, valid, current, c);
  };
  for(unsigned row = 0; row < 2; ++row) {
    scalar(row, true, 1., s.T[row][f].real(), s.T_err[row][f], s.T_err_floor[row][f]);
    scalar(row, true, 1., s.T[row][f].imag(), s.T_imag_err[row][f], s.T_imag_err_floor[row][f]);
    const double reference = std::abs(s.Z[row + 1][f]);
    for(unsigned c = 2 * row; c < 2 * row + 2; ++c) {
      scalar(c, false, reference, s.Z[c][f].real(), s.Z_err[c][f], s.Z_err_floor[c][f]);
      scalar(c, false, reference, s.Z[c][f].imag(), s.Z_imag_err[c][f], s.Z_imag_err_floor[c][f]);
    }
  }
}

bool MTStationData::measurement_error(RealDataType type, unsigned f, ErrorFloor::Sample &sample) const
{
  if(f >= freqs.size()) return false;
  bool tipper = false, imag = false;
  switch(type) {
    case RealZxx: case RealZxy: case RealZyx: case RealZyy: break;
    case ImagZxx: case ImagZxy: case ImagZyx: case ImagZyy: imag = true; break;
    case RealTzx: case RealTzy: tipper = true; break;
    case ImagTzx: case ImagTzy: tipper = true; imag = true; break;
    default: return false;
  }
  const auto c = type_to_column_table.at(type);
  const auto value = (tipper ? T : Z)[c][f];
  if(!std::isfinite(imag ? value.imag() : value.real())) return false;
  const auto &reported = tipper ? (imag ? T_imag_err : T_err) : (imag ? Z_imag_err : Z_err);
  const auto &current = tipper ? (imag ? T_imag_err_floor : T_err_floor) : (imag ? Z_imag_err_floor : Z_err_floor);
  sample = {1. / freqs[f], reported[c][f], current[c][f], tipper ? 1. : std::abs(Z[c/2+1][f]), tipper};
  return true;
}

bool MTStationData::matches_edi_empty(const ErrorFloor::Sample &sample) const
{
  const double marker = edi_empty_error[sample.tipper ? 1 : 0];
  return marker > 0. && std::isfinite(sample.reported) &&
         std::abs(sample.reported - marker) <= 1.e-10 * marker;
}

std::vector<ErrorFloor::Sample> MTStationData::error_samples() const
{
  std::vector<ErrorFloor::Sample> result;
  result.reserve(12 * freqs.size());
  for(unsigned f = 0; f < freqs.size(); ++f)
    visit_errors(*this, f, [&](const ErrorFloor::Sample &sample, bool valid, double, unsigned) {
      if(valid) result.push_back(sample);
    });
  return result;
}

void MTStationData::set_error_floor(const ErrorFloor::Options &options)
{
  apply_error_floor(options, false);
}

void MTStationData::apply_error_floor(const ErrorFloor::Options &options, bool initialize)
{
  options.validate();
  for(unsigned f = 0; f < freqs.size(); ++f) {
    std::array<bool, 4> changed{};
    visit_errors(*this, f, [&](const ErrorFloor::Sample &sample, bool valid, double &current, unsigned c) {
      const double next = valid ? sample.adjusted(options) : sample.reported;
      if(!initialize) {
        if(!valid || current == next) return;
        // Keep the exact stored floor when only the platform rounding of
        // |Z| differs. Interpolated samples may still need a genuine raise.
        if(error_floor == options.fraction && current != sample.reported && next != sample.reported &&
           sample.replaced() == (next < sample.reported) &&
           std::abs(current - next) <= 4. * std::numeric_limits<double>::epsilon() * next) return;
      }
      current = next;
      if(!sample.tipper) changed[c] = true;
    });
    propagate_errors(f, changed);
  }
  error_floor = options.fraction;
}

const std::vector<RealDataType> &MTStationData::linked_mask_types(RealDataType type)
{
  static const std::vector<RealDataType> none;
  static const std::vector<RealDataType> impedance{RealZxx, RealZxy, RealZyx, RealZyy};
  static const std::vector<RealDataType> tensor{PTxx, PTxy, PTyx, PTyy};
  switch(type) {
  case PTxx: case PTxy: case PTyx: case PTyy: return impedance;
  case RealZxx: case RealZxy: case RealZyx: case RealZyy:
  case ImagZxx: case ImagZxy: case ImagZyx: case ImagZyy:
  case RhoZxx: case RhoZxy: case RhoZyx: case RhoZyy:
  case PhsZxx: case PhsZxy: case PhsZyx: case PhsZyy: return tensor;
  default: return none;
  }
}

std::vector<RealDataType> MTStationData::mask_edit_types(RealDataType type, bool linkTensorMasks,
                                                      bool pairDiagonals)
{
  const std::array<RealDataType, 4> impedance{{RealZxx, RealZxy, RealZyx, RealZyy}};
  std::vector<RealDataType> targets;
  switch(type) {
  case RealZxx: case RealZxy: case RealZyx: case RealZyy:
  case ImagZxx: case ImagZxy: case ImagZyx: case ImagZyy:
  case RhoZxx: case RhoZxy: case RhoZyx: case RhoZyy:
  case PhsZxx: case PhsZxy: case PhsZyx: case PhsZyy: {
    const auto column = type_to_column_table.at(type);
    targets.push_back(impedance[column]);
    if(pairDiagonals && (column == 1 || column == 2))
      targets.push_back(column == 1 ? RealZxx : RealZyy);
    break;
  }
  case RealTzx: case ImagTzx: targets.push_back(RealTzx); break;
  case RealTzy: case ImagTzy: targets.push_back(RealTzy); break;
  case PTxx: case PTxy: case PTyx: case PTyy: targets.push_back(type); break;
  default: return targets;
  }
  if(linkTensorMasks) {
    const auto &linked = linked_mask_types(type);
    targets.insert(targets.end(), linked.begin(), linked.end());
  }
  return targets;
}

std::vector<bool> &MTStationData::mask_for(RealDataType type)
{
  const auto it = type_to_column_table.find(type);
  if(it == type_to_column_table.end()) throw std::invalid_argument("Unsupported data type.");
  const unsigned column = it->second;
  switch(type) {
  case RealTzx: case RealTzy: case ImagTzx: case ImagTzy: return T_mask[column];
  case PTxx: case PTxy: case PTyx: case PTyy: return PT_mask[column];
  default: return Z_mask[column];
  }
}

void MTStationData::mask_type(RealDataType type, bool on, bool linkTensorMasks)
{
  auto &mask = mask_for(type);
  std::fill(mask.begin(), mask.end(), on);
  if(linkTensorMasks) for(auto related: linked_mask_types(type)) mask_type(related, on, false);
}

void MTStationData::set_data_mask(RealDataType type, double frequency, bool on, bool linkTensorMasks)
{
  auto &mask = mask_for(type);
  auto match = std::find(freqs.begin(), freqs.end(), frequency);
  if(match == freqs.end()) {
    double closest = 1e-3;
    for(auto it = freqs.begin(); it != freqs.end(); ++it) {
      const double distance = std::abs(frequency - *it) / *it;
      if(distance < closest) { closest = distance; match = it; }
    }
  }
  if(match == freqs.end()) return;
  const auto index = std::distance(freqs.begin(), match);
  mask[index] = on;
  if(linkTensorMasks) for(auto related: linked_mask_types(type)) set_data_mask(related, freqs[index], on, false);
}

std::set<RealDataType> MTStationData::active_types() const
{
  std::set<RealDataType> types;

  auto add = [&](const std::vector<std::vector<bool>> &masks, std::initializer_list<RealDataType> names) {
    unsigned i = 0;
    for(auto name: names) {
      if(i >= masks.size()) break;
      const auto &mask = masks[i++];
      if(std::find(mask.begin(), mask.end(), true) != mask.end()) types.insert(name);
    }
  };
  add(Z_mask, {RealZxx, RealZxy, RealZyx, RealZyy});
  add(T_mask, {RealTzx, RealTzy});
  add(PT_mask, {PTxx, PTxy, PTyx, PTyy});
  return types;
}

void MTStationData::propagate_errors(unsigned f, const std::array<bool, 4> &components)
{
  if(std::none_of(components.begin(), components.end(), [](bool changed) { return changed; })) return;
  for(unsigned c = 0; c < Z.size(); ++c) {
    if(!components[c]) continue;
    const auto z = Z[c][f];
    const double sx = Z_err_floor[c][f], sy = Z_imag_err_floor[c][f];
    Rho_err[c][f] = std::hypot(z.real() * sx, z.imag() * sy) / (mu0 * M_PI * freqs[f]);
    Phs_err[c][f] = 180. / M_PI * std::hypot(z.imag() * sx, z.real() * sy) / std::norm(z);
  }

  // For Phi = X^-1 Y, dPhi = X^-1 (dY - dX Phi). Each real and imaginary
  // measurement contributes independently, even when their errors differ.
  const auto inverse = inverse_real(Z, f);
  for(unsigned k = 0; k < 2; ++k)
    for(unsigned l = 0; l < 2; ++l) {
      double error = 0.;
      for(unsigned i = 0; i < 2; ++i) {
        error = std::hypot(error, inverse(k,i) * Z_imag_err_floor[2*i + l][f]);
        for(unsigned j = 0; j < 2; ++j)
          error = std::hypot(error, inverse(k,i) * PT[2*j + l][f] * Z_err_floor[2*i + j][f]);
      }
      PT_err[2*k + l][f] = error;
    }
}
