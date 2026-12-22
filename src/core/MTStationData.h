#ifndef MT_STATION_DATA_H
#define MT_STATION_DATA_H

#include <string>
#include <vector>
#include <array>
#include <complex>
#include <map>
#include <set>
#include <limits>

#include <boost/serialization/access.hpp>
#include <boost/serialization/array.hpp>
#include <boost/serialization/complex.hpp>
#include <boost/serialization/string.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/serialization/version.hpp>

#include "core/Datum.h"
#include "core/ErrorFloor.h"
#include "core/StationMarker.h"

using dvector = std::vector<double>;
using cvector = std::vector<std::complex<double>>;

// Shared, read-only mapping from supported scalar types to tensor/vector columns.
extern const std::map<RealDataType, unsigned> type_to_column_table;


class MTStationData
{
  friend class boost::serialization::access;
  friend class EDIFileReader;
  friend class SurveyHistory;
  friend class MTSurveyData;
  friend struct NativeMTStationAccess;
  friend struct PeriodResamplingAccess;
  friend struct EDIPeriodMergeAccess;
  friend struct ProjectStationFields;

private:
  std::string station_name;
  std::string file_name;
  StationMarker station_marker;

  std::vector<double> freqs;
  std::array<double, 3> location{{std::numeric_limits<double>::quiet_NaN(),
                                std::numeric_limits<double>::quiet_NaN(),
                                std::numeric_limits<double>::quiet_NaN()}};

  std::vector<cvector> Z;
  // The original error fields hold the real part. Masks still apply to the pair.
  std::vector<dvector> Z_err, Z_err_floor, Z_imag_err, Z_imag_err_floor;

  std::vector<cvector> T;
  std::vector<dvector> T_err, T_err_floor, T_imag_err, T_imag_err_floor;

  std::vector<dvector> Rho, Phs, PT;
  std::vector<dvector> Rho_err, Phs_err, PT_err;

  std::vector<std::vector<bool>> Z_mask, T_mask, PT_mask;

  double error_floor = 0.;
  // Standard errors corresponding to the square of a declared EDI EMPTY
  // value, after unit conversion. Zero when no declaration was available.
  std::array<double, 2> edi_empty_error{};

  bool is_active = true;

public:
  MTStationData() = default;

  std::string name() const;
  void set_name(std::string new_name);
  const StationMarker &marker() const { return station_marker; }
  void set_marker(const StationMarker &marker) { station_marker = marker; }

  std::string file_path() const;
  const std::array<double, 3> &position() const;
  void set_position(const std::array<double, 3> &position) { location = position; }

  bool active() const;
  void set_active(bool flag);

  const dvector &frequencies() const;
  // Returns false for masked or missing scalars. Error validation is left to
  // the caller so comparisons can choose observed or inversion errors.
  bool scalar_value(RealDataType type, unsigned frequency_index, double &value, double &error) const;

  void set_frequencies(const std::set<double> &fvalues);
  // Fill a raw sample on an initialized frequency grid before deriving curves.
  void set_scalar(RealDataType type, unsigned index, double value, double error);
  void set_data(double frequency,
                const std::vector<RealDataType> &types,
                const std::vector<double> &values,
                const std::vector<double> &errors);

  // Plot masks suppress disabled stations; editors can request stored flags.
  std::vector<std::vector<bool>> impedance_mask(bool includeInactive = false) const;
  std::vector<std::vector<bool>> tipper_mask(bool includeInactive = false) const;
  std::vector<std::vector<bool>> phase_tensor_mask(bool includeInactive = false) const;

  // Initialize all arrays and masks, replacing any previously loaded samples.
  void set_size(const unsigned n_frequencies, bool missing_values = false);

  void decimate();

  void get_apparent_resistivity(std::vector<dvector> &data,
                                std::vector<dvector> &error) const;

  void get_phase(std::vector<dvector> &data,
                 std::vector<dvector> &error) const;

  void get_tipper(std::vector<dvector> &data,
                  std::vector<dvector> &error) const;

  void get_phase_tensor(std::vector<dvector> &data,
                        std::vector<dvector> &error) const;

  // Calculate transfer functions using stored impedance tensor
  void calculate_apparent_resistivity();
  void calculate_phase();
  void calculate_phase_tensor();

  void set_error_floor(double val);
  void set_error_floor(const ErrorFloor::Options &options);
  double error_floor_fraction() const { return error_floor; }
  // Valid reported scalar errors, including masked and disabled data.
  std::vector<ErrorFloor::Sample> error_samples() const;
  // Original and effective scalar errors, including behind a mask. Returns
  // false for missing measurements and derived quantities.
  bool measurement_error(RealDataType type, unsigned index, ErrorFloor::Sample &sample) const;
  bool matches_edi_empty(const ErrorFloor::Sample &sample) const;

  // Sensor sign correction in the stored x/y basis, at every period (including
  // masked samples). Errors, error floors, masks and apparent resistivity stay
  // unchanged. Phi transforms as Dh Phi Dh; electric reversals cancel in Phi.
  void reverse_polarity(const std::array<bool, 5> &channels); // Ex, Ey, Hx, Hy, Hz

  // Optional UI linkage follows Phi = Re(Z)^-1 Im(Z): a complex Z component
  // relates to every PT entry, and any PT entry to all complex Z components.
  // Apply only to the opposite tensor, without recursive propagation.
  void mask_type(RealDataType type, bool on, bool linkTensorMasks = false);
  void set_data_mask(RealDataType type, double frequency, bool on, bool linkTensorMasks = false);
  static const std::vector<RealDataType> &linked_mask_types(RealDataType type);
  // Editor targets pair XY with XX and YX with YY independently of Z/PT links.
  // Canonical mask types ensure shared real/imaginary and
  // resistivity/phase masks are combined before applying inverted selections.
  static std::vector<RealDataType> mask_edit_types(RealDataType type, bool linkTensorMasks,
                                                 bool pairDiagonals = true);

  std::set<RealDataType> active_types() const;

private:
  template<class U>
  std::vector<U> decimate_vector(const std::vector<U> &vec);


  // Export distinguishes masked entries from non-finite sample values.
  bool scalar_sample(RealDataType type, unsigned index, double &value, double &error) const;
  std::vector<bool> &mask_for(RealDataType type);
  void load_shared_errors();
  template<class Station, class Visit>
  static void visit_errors(Station &station, unsigned frequency, Visit visit);
  void apply_error_floor(const ErrorFloor::Options &options, bool initialize);
  void propagate_errors(unsigned frequency, const std::array<bool, 4> &components);

  template<class Archive>
  void serialize(Archive & ar, const unsigned int version)
  {
      ar & station_name;
      ar & file_name;
      ar & freqs;
      ar & location;
      ar & Z;
      ar & Z_err;
      ar & Z_err_floor;
      ar & T;
      ar & T_err;
      ar & T_err_floor;
      ar & Rho;
      ar & Phs;
      ar & PT;
      ar & Rho_err;
      ar & Phs_err;
      ar & PT_err;
      ar & T_mask;
      ar & Z_mask;
      ar & PT_mask;
      ar & is_active;
      ar & error_floor;
      if(version >= 1)
        ar & Z_imag_err & Z_imag_err_floor & T_imag_err & T_imag_err_floor;
      else if(Archive::is_loading::value)
        load_shared_errors();
      if(Archive::is_loading::value) {
        edi_empty_error = {};
        station_marker = {};
      }
  }
};

BOOST_CLASS_VERSION(MTStationData, 1)

template<class U>
std::vector<U> MTStationData::decimate_vector(const std::vector<U> &vec)
{
  std::vector<U> vec_dec;
  vec_dec.reserve(vec.size() / 2);

  for(size_t i = 0; i < vec.size(); i += 2)
    vec_dec.push_back(vec[i]);

  return vec_dec;
}

#endif // MT_STATION_DATA_H
