#ifndef SOLVER_PIC_H
#define SOLVER_PIC_H

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <random>
#include <ranges>
#include <vector>

#include "Arithmetics.h"
#include "DedicatedThreadPool.h"
#include "Parameters.h"
#include "Timer.h"

template <typename T>
struct PIC_State {
    using value_type = T;
    using complex_type = std::complex<value_type>;
    static constexpr complex_type imag_unit{0., 1.};

    struct Marker {
        value_type eta;
        const value_type v_para;
        const value_type v_perp;
        complex_type weight;

        Marker& operator=(const Marker& other) {
            eta = other.eta;
            weight = other.weight;
            return *this;
        }
    };

    struct MarkerExtra {
        const bool is_electron;
        const bool include_flr;
        const value_type thermal_speed;
        const value_type density_field_scale;
        const value_type parallel_current_field_scale;
        const value_type magnetic_drift_frequency_scale;
        const value_type velocity_dependence_of_magnetic_drift_frequency;
        const value_type diamagnetic_drift_frequency;
        value_type p_weight;
        value_type bessel_j0;
        value_type bessel_dj0;
        complex_type drift_center_pull_back_operator;

        MarkerExtra& operator=(const MarkerExtra& other) {
            p_weight = other.p_weight;
            bessel_j0 = other.bessel_j0;
            bessel_dj0 = other.bessel_dj0;
            drift_center_pull_back_operator =
                other.drift_center_pull_back_operator;
            return *this;
        }
    };

    using marker_container_type = std::vector<Marker>;
    using extra_container_type = std::vector<MarkerExtra>;
    using field_type = std::vector<complex_type>;

    // wrapper class for expression template
    struct velocity_type : util::ExpressionTemplate {
        std::vector<complex_type> data;

        velocity_type(std::size_t n) : data(n) {}

        decltype(auto) operator[](std::size_t idx) const { return data[idx]; }
        decltype(auto) operator[](std::size_t idx) { return data[idx]; }
    };

    PIC_State(const Parameters& para_input, std::size_t marker_num_per_cell)
        : para(para_input),
          cell_width(2 * para.length / para.npoints),
          inv_qR(1. / (para.q * para.R)),
          inv_vt(1. / para.vt),
          flr_dj0_prefactor(-para.b_theta * para.shat * para.shat),
          ion_marker_count(marker_num_per_cell * para.npoints),
          electron_marker_count(para.kinetic_electron ? ion_marker_count : 0),
          markers(initialize_marker()),
          marker_extras(initialize_marker_extras()),
          flr_gamma0(cal_flr_gamma0()),
          quasi_neutrality_coef(cal_quasi_neutrality_coef()),
          ampere_coef(cal_ampere_coef()),
          delta_phi(initialize_field(para.npoints)),
          delta_a_parallel(initialize_field(para.npoints)) {}

    PIC_State& operator=(const PIC_State& other) {
        markers = other.markers;
        marker_extras = other.marker_extras;
        delta_phi = other.delta_phi;
        delta_a_parallel = other.delta_a_parallel;
        marker_cache_valid = other.marker_cache_valid;
        return *this;
    }

    inline auto initial_velocity_storage() const {
        return velocity_type(marker_num());
    }

    void put_velocity(velocity_type& vs) const {
        auto& thread_pool = DedicatedThreadPool<void>::get_instance();
        const auto thread_count =
            std::max<std::size_t>(1, thread_pool.thread_num());
        const auto task_count =
            std::max<std::size_t>(1, std::min(marker_num(), thread_count * 8));

        auto cal_velocity = [this, &vs](std::size_t begin, std::size_t end) {
            for (std::size_t i = begin; i < end; ++i) {
                const auto& [eta, v_para, v_perp, weight] = markers[i];
                const auto& [is_electron,
                             include_flr,
                             thermal_speed,
                             density_field_scale,
                             parallel_current_field_scale,
                             magnetic_drift_frequency_scale,
                             omega_dv,
                             omega_st,
                             p_weight,
                             j0_cached,
                             dj0_cached,
                             dc_pb_cached] = marker_extras[i];

                const auto x_perp = v_perp / thermal_speed;
                const auto shat_eta = para.shat * eta;
                const auto sb =
                    std::sqrt(para.b_theta * (1. + shat_eta * shat_eta));
                const auto j0 = marker_cache_valid
                                    ? j0_cached
                                    : (include_flr ? bessel_j0(x_perp * sb)
                                                   : 1.0);
                const auto dj0 = include_flr
                                     ? (marker_cache_valid
                                            ? dj0_cached
                                            : flr_dj0_prefactor * x_perp * eta *
                                                  bessel_j1(x_perp * sb) /
                                                  sb)
                                     : 0.0;

                const auto [cell_idx, cell_w] = locate(eta);
                const auto phi = interpolate(delta_phi, cell_idx, cell_w);
                const auto dphi = differentiate(delta_phi, cell_idx, cell_w);
                const auto v_para_hat = v_para * inv_vt;

                complex_type chi = phi;
                complex_type dchi = dphi;
                if (is_electromagnetic()) {
                    const auto delta_a_parallel_interp =
                        interpolate(delta_a_parallel, cell_idx, cell_w);
                    const auto d_delta_a_parallel =
                        differentiate(delta_a_parallel, cell_idx, cell_w);
                    chi -= v_para_hat * delta_a_parallel_interp;
                    dchi -= v_para_hat * d_delta_a_parallel;
                }

                const auto omega_d_local =
                    omega_d(eta, magnetic_drift_frequency_scale);
                const auto field_scale = is_electron ? -1. / para.tau : 1.0;
                if (para.drift_center_transformation_switch) {
                    const auto dc_pb = marker_cache_valid
                                           ? dc_pb_cached
                                           : std::exp(complex_type{
                                                 0.,
                                                 -omega_d_integral(
                                                     eta, v_para,
                                                     magnetic_drift_frequency_scale) *
                                                     omega_dv});
                    vs[i] =
                        p_weight * std::conj(dc_pb) *
                        (imag_unit *
                             ((omega_st - omega_d_local * omega_dv) * j0 *
                              (field_scale * chi)) -
                         v_para * inv_qR *
                               (j0 * (field_scale * dchi) +
                                dj0 * (field_scale * chi)));
                } else {
                    vs[i] =
                        -weight * omega_d_local * omega_dv * imag_unit +
                        p_weight *
                            (imag_unit *
                                 ((omega_st - omega_d_local * omega_dv) * j0 *
                                    (field_scale * chi)) -
                             v_para * inv_qR *
                                   (j0 * (field_scale * dchi) +
                                    dj0 * (field_scale * chi)));
                }
            }
        };

        auto& timer = Timer::get_timer();
        timer.start_timing("Particle Pushing");
        std::vector<std::future<void>> res;
        res.reserve(task_count > 0 ? task_count - 1 : 0);
        const auto block_size = marker_num() / task_count;
        const auto remain_size = marker_num() % task_count;
        for (std::size_t i = 0; i + 1 < task_count; ++i) {
            res.push_back(thread_pool.queue_task([&, i]() {
                cal_velocity(i * block_size + (i < remain_size ? i : remain_size),
                             (i + 1) * block_size +
                                 (i < remain_size ? i + 1 : remain_size));
            }));
        }

        cal_velocity((task_count - 1) * block_size +
                         (task_count - 1 < remain_size ? task_count - 1
                                                       : remain_size),
                     marker_num());
        for (auto& f : res) { f.get(); }
        timer.pause_timing("Particle Pushing");
    }

    template <typename U>
    void update(U&& velocity, value_type dt) {
        auto& timer = Timer::get_timer();
        timer.start_timing("Particle Pushing");
        for (std::size_t i = 0; i < marker_num(); ++i) {
            auto& eta = markers[i].eta;
            eta = bound(eta + markers[i].v_para * dt * inv_qR);
            markers[i].weight += velocity[i] * dt;
        }
        timer.pause_timing("Particle Pushing");

        timer.start_timing("Field Solve");
        solve_field();
        timer.pause_timing("Field Solve");
    }

    template <typename U>
    auto get_update_err(U&& velocity, value_type dt) {
        value_type err{};
        value_type total{};
        // TODO: Find a better way to estimate error
        for (std::size_t i = 0; i < marker_num(); ++i) {
            err += std::real(velocity[i] * dt * std::conj(velocity[i] * dt));
            total +=
                std::real(markers[i].weight * std::conj(markers[i].weight));
        }
        return std::sqrt(err / total);
    }

    // properties

    auto marker_num() const noexcept { return markers.size(); }

    // diagnostic

    const auto& current_delta_phi() const { return delta_phi; }

    auto output_field() const {
        if (!is_electromagnetic()) { return delta_phi; }

        field_type combined;
        combined.reserve(delta_phi.size() + delta_a_parallel.size());
        combined.insert(combined.end(), delta_phi.begin(), delta_phi.end());
        combined.insert(combined.end(), delta_a_parallel.begin(),
                        delta_a_parallel.end());
        return combined;
    }

   private:
    auto initialize_marker() {
        marker_container_type initial_markers;
        initial_markers.reserve(ion_marker_count + electron_marker_count);

        auto&& gen = random_gen();

        std::uniform_real_distribution<value_type> uniform_eta(-para.length,
                                                               para.length);
        std::normal_distribution<value_type> normal_w(0.0, 1.0e-8);
        auto append_species_markers = [&](std::size_t count,
                                          value_type thermal_speed) {
            std::normal_distribution<value_type> normal_vpara(
                0, thermal_speed / std::sqrt(para.water_bag_weight_vpara));
            std::normal_distribution<value_type> normal_vperp(
                0, thermal_speed / std::sqrt(para.water_bag_weight_vperp));
            for (std::size_t idx = 0; idx < count; ++idx) {
                initial_markers.push_back(
                    {.eta = uniform_eta(gen),
                     .v_para = normal_vpara(gen),
                     .v_perp = std::abs(normal_vperp(gen)),
                     .weight = complex_type{normal_w(gen), normal_w(gen)}});
            }
        };

        append_species_markers(ion_marker_count, para.vt);
        if (para.kinetic_electron) {
            append_species_markers(electron_marker_count,
                                   para.electron_thermal_speed);
        }

        return initial_markers;
    }

    void normalize_species_weights(extra_container_type& extras,
                                   std::size_t begin,
                                   std::size_t end) const {
        value_type sum = 0;
        for (std::size_t idx = begin; idx < end; ++idx) {
            sum += extras[idx].p_weight;
        }

        const auto normalization = 2 * para.length / sum;
        for (std::size_t idx = begin; idx < end; ++idx) {
            extras[idx].p_weight *= normalization;
        }
    }

    auto initialize_marker_extras() {
        extra_container_type initial_extrasa;
        initial_extrasa.reserve(marker_num());

        auto append_species_extras = [&](std::size_t begin,
                                         std::size_t end,
                                         bool is_electron,
                                         bool include_flr,
                                         value_type thermal_speed,
                                         value_type density_field_scale,
                                         value_type parallel_current_field_scale,
                                         value_type magnetic_drift_frequency_scale,
                                         value_type diamagnetic_frequency_base,
                                         value_type eta_gradient) {
            for (std::size_t idx = begin; idx < end; ++idx) {
                const auto& [eta, v_para, v_perp, weight] = markers[idx];
                initial_extrasa.push_back(
                    {.is_electron = is_electron,
                     .include_flr = include_flr,
                     .thermal_speed = thermal_speed,
                     .density_field_scale = density_field_scale,
                     .parallel_current_field_scale =
                         parallel_current_field_scale,
                     .magnetic_drift_frequency_scale =
                         magnetic_drift_frequency_scale,
                     .velocity_dependence_of_magnetic_drift_frequency =
                         (v_para * v_para + .5 * v_perp * v_perp) /
                         (2. * thermal_speed * thermal_speed),
                      .diamagnetic_drift_frequency =
                          diamagnetic_frequency_base *
                          (1. + eta_gradient *
                                    ((v_para * v_para + v_perp * v_perp) /
                                         (2. * thermal_speed * thermal_speed) -
                                     1.5)),
                      .p_weight =
                          v_perp *
                          std::exp(
                              -(v_para * v_para *
                                    (1 - para.water_bag_weight_vpara) +
                                v_perp * v_perp *
                                    (1 - para.water_bag_weight_vperp)) /
                              (2 * thermal_speed * thermal_speed)),
                      .bessel_j0 = 0,
                      .bessel_dj0 = 0,
                      .drift_center_pull_back_operator = {0, 0}});
            }
        };

        append_species_extras(0, ion_marker_count, false, true, para.vt, 1.0,
                              1.0, 1.0, para.omega_s_i, para.eta_i);
        if (para.kinetic_electron) {
            append_species_extras(ion_marker_count,
                                  ion_marker_count + electron_marker_count,
                                  true,
                                  false,
                                  para.electron_thermal_speed,
                                  1.0,
                                  1.0,
                                  para.omega_s_e / para.omega_s_i,
                                  para.omega_s_e,
                                  para.eta_e);
        }

        normalize_species_weights(initial_extrasa, 0, ion_marker_count);
        if (para.kinetic_electron) {
            normalize_species_weights(initial_extrasa, ion_marker_count,
                                      ion_marker_count + electron_marker_count);
        }

        return initial_extrasa;
    }
    auto initialize_field(std::size_t n) {
        field_type initial_field(n);

        return initial_field;
    }

    auto inline locate(auto eta) const {
        std::size_t idx = (eta + para.length) / cell_width;
        value_type w = (eta + para.length) / cell_width - idx;
        return std::make_pair(idx, w);
    }

    void solve_field() {
        auto& thread_pool = DedicatedThreadPool<void>::get_instance();
        const auto thread_count =
            std::max<std::size_t>(1, thread_pool.thread_num());
        const auto batch_count =
            std::max<std::size_t>(1, std::min(marker_num(), thread_count * 2));

        const auto nf = delta_phi.size();
        // buffer
        static std::vector<complex_type> buffer(batch_count * nf);
        static std::vector<complex_type> parallel_current_buffer(batch_count * nf);
        if (buffer.size() != batch_count * nf) { buffer.resize(batch_count * nf); }
        if (parallel_current_buffer.size() != batch_count * nf) {
            parallel_current_buffer.resize(batch_count * nf);
        }

        // calculate density
        auto cal_density = [this](std::size_t begin, std::size_t end,
                                  std::size_t buffer_begin) {
            std::fill_n(buffer.begin() + buffer_begin, delta_phi.size(),
                        complex_type{});
            std::fill_n(parallel_current_buffer.begin() + buffer_begin,
                        delta_phi.size(), complex_type{});
            for (std::size_t i = begin; i < end; ++i) {
                const auto& [eta, v_para, v_perp, weight] = markers[i];
                auto& [is_electron,
                       include_flr,
                       thermal_speed,
                       density_field_scale,
                       parallel_current_field_scale,
                       magnetic_drift_frequency_scale,
                       omega_dv,
                       omega_st,
                       p_weight,
                       j0,
                       dj0,
                       dc_pb] = marker_extras[i];

                const auto x_perp = v_perp / thermal_speed;
                const auto shat_eta = para.shat * eta;
                const auto sb =
                    std::sqrt(para.b_theta * (1. + shat_eta * shat_eta));
                j0 = include_flr ? bessel_j0(x_perp * sb) : 1.0;
                dj0 = include_flr ? flr_dj0_prefactor * x_perp * eta *
                                        bessel_j1(x_perp * sb) / sb
                                  : 0.0;
                if (para.drift_center_transformation_switch) {
                    dc_pb = std::exp(complex_type{
                        0.,
                        -omega_d_integral(eta, v_para,
                                          magnetic_drift_frequency_scale) *
                            omega_dv});
                }

                const auto den = para.drift_center_transformation_switch
                                     ? j0 * weight * dc_pb
                                     : j0 * weight;
                const auto density_moment =
                    (is_electron ? -1.0 : 1.0) * density_field_scale * den;
                const auto parallel_current_moment =
                    (is_electron ? -1.0 : 1.0) * parallel_current_field_scale *
                    (v_para * inv_vt) * den;

                const auto [cell_idx, cell_w] = locate(eta);
                const auto left_weight = 1. - cell_w;

                // left grid point
                buffer[buffer_begin + cell_idx] += density_moment * left_weight;
                parallel_current_buffer[buffer_begin + cell_idx] +=
                    parallel_current_moment * left_weight;
                buffer[buffer_begin + (cell_idx + 1) % delta_phi.size()] +=
                    density_moment * cell_w;
                parallel_current_buffer
                    [buffer_begin + (cell_idx + 1) % delta_phi.size()] +=
                    parallel_current_moment * cell_w;
            }
        };

        std::vector<std::future<void>> res;
        res.reserve(batch_count > 0 ? batch_count - 1 : 0);
        const auto batch_size = marker_num() / batch_count;
        const auto remain_size = marker_num() % batch_count;
        for (std::size_t i = 0; i + 1 < batch_count; ++i) {
            res.push_back(thread_pool.queue_task([&, i]() {
                cal_density(
                    i * batch_size + (i < remain_size ? i : remain_size),
                    (i + 1) * batch_size +
                        (i < remain_size ? i + 1 : remain_size),
                    i * nf);
            }));
        }
        cal_density((batch_count - 1) * batch_size +
                        (batch_count - 1 < remain_size ? batch_count - 1
                                                       : remain_size),
                    marker_num(), (batch_count - 1) * nf);
#if 0
    constexpr std::size_t reduce_size =
      4;  // batch_count should be a power of this number
    // std::vector<std::future<void>> reduce_res;
    // NOTE: Reservation is necessary here since I do not lock this vector
    // when visiting it in other threads
    res.reserve((batch_count * reduce_size - 1) / (reduce_size - 1));
    for (std::size_t i = 0, current_level_idx = 0,
	   current_level_task_count = batch_count / reduce_size;
	 i < (batch_count - 1) / (reduce_size - 1);
	 ++i, ++current_level_idx) {
      if (current_level_idx == current_level_task_count) {
	current_level_task_count /= reduce_size;
	current_level_idx = 0;
      }
      res.push_back(thread_pool.queue_task([&, current_level_idx,
					    current_level_task_count]() {
	// wait for previous tasks
	std::size_t last_level_begin =
	  (batch_count - current_level_task_count * reduce_size) *
	  reduce_size / (reduce_size - 1);
	for (std::size_t j = 0; j < reduce_size; ++j) {
	  res[last_level_begin + current_level_idx * reduce_size + j]
	    .get();
	}
	std::size_t block_length =
	  batch_count / current_level_task_count * nf;
	for (std::size_t j = 1; j < reduce_size; ++j) {
	  for (std::size_t k = 0; k < nf; ++k) {
	    buffer[current_level_idx * block_length + k] +=
	      buffer[current_level_idx * block_length +
		     j * block_length / reduce_size + k];
	  }
	}
      }));
    }

    res.back().get();
    for (std::size_t idx = 0; idx < nf; ++idx) {
      delta_phi[idx] = buffer[idx] * quasi_neutrality_coef[idx];
    }
#else
        for (auto& f : res) { f.get(); }
        for (std::size_t idx = 0; idx < nf; ++idx) { delta_phi[idx] = 0; }
        for (std::size_t idx = 0; idx < nf; ++idx) {
            delta_a_parallel[idx] = 0;
        }
        for (std::size_t i = 0; i < batch_count; ++i) {
            for (std::size_t idx = 0; idx < nf; ++idx) {
                delta_phi[idx] += buffer[i * nf + idx];
                delta_a_parallel[idx] += parallel_current_buffer[i * nf + idx];
            }
        }

        for (std::size_t idx = 0; idx < nf; ++idx) {
            delta_phi[idx] *= quasi_neutrality_coef[idx];
            if (is_electromagnetic()) {
                delta_a_parallel[idx] *= ampere_coef[idx];
            }
        }
        marker_cache_valid = true;
#endif
    }

    static decltype(auto) random_gen() {
        static std::mt19937 gen{std::random_device{}()};
        return gen;
    }

    static value_type bessel_j0(value_type x) { return ::j0(x); }

    static value_type bessel_j1(value_type x) { return ::j1(x); }

    inline auto omega_d(auto eta, auto scale) const {
        return scale * para.omega_d_bar * para.g_function(eta);
    }

    inline auto omega_d_integral(auto eta, auto v_para, auto scale) const {
        return (para.q * para.R / v_para) * scale * para.omega_d_bar *
               para.g_integration_f(eta);
    }

    inline bool is_electromagnetic() const {
        return std::fpclassify(para.beta_e) != FP_ZERO;
    }

    auto interpolate(const field_type& values,
                     std::size_t cell_idx,
                     value_type cell_w) const {
        const auto nf = values.size();
        return (1. - cell_w) * values[cell_idx] +
               cell_w * values[(cell_idx + 1) % nf];
    }

    auto differentiate(const field_type& values,
                       std::size_t cell_idx,
                       value_type cell_w) const {
        const auto nf = values.size();
        return ((1. - cell_w) *
                    (values[(cell_idx + 1) % nf] -
                     values[(cell_idx + nf - 1) % nf]) +
                cell_w * (values[(cell_idx + 2) % nf] - values[cell_idx])) /
               (2. * cell_width);
    }

    inline auto cal_flr_gamma0() const {
        std::vector<value_type> gamma0(para.npoints);
        for (std::size_t idx = 0; idx < gamma0.size(); ++idx) {
            const auto b =
                para.b_theta *
                (1. +
                 std::pow(para.shat * (idx * cell_width - para.length), 2));
            gamma0[idx] = std::cyl_bessel_i(0, b) * std::exp(-b);
        }
        return gamma0;
    }

    inline auto cal_quasi_neutrality_coef() const {
        std::vector<value_type> gamma0(para.npoints);
        for (std::size_t idx = 0; idx < gamma0.size(); ++idx) {
            // Adiabatic-electron model:
            //     (1 + 1/tau - Gamma0_i) delta_phi = delta_n_i
            // Drift-kinetic-electron model:
            //     (1 - Gamma0_i) delta_phi = delta_n_i - delta_n_e
            // ---------------------------
            //             ||
            //             ||
            //          gamma0 now equals the inverse of this coefficient
            //          (with
            //              proper normalization)
            const auto coefficient =
                para.kinetic_electron ? (1. - flr_gamma0[idx])
                                      : (1. + 1. / para.tau - flr_gamma0[idx]);
            gamma0[idx] = 1. / (coefficient * cell_width);
        }
        return gamma0;
    }

    inline auto cal_ampere_coef() const {
        std::vector<value_type> coef(para.npoints);
        if (!is_electromagnetic()) { return coef; }

        // SI-normalized parallel Ampere law for shifted d_j weights with
        // drift-kinetic electrons (Gamma0_e = 1):
        //     [(2 tau / beta_e) b_i + (m_i / m_e + Gamma0_i)] a_parallel
        //       = U_i^K - U_e^K.
        // Use Parameters::bi here so the electromagnetic solve includes the
        // same theta/alpha geometry as the eigen solver; alpha is beta-dependent
        // and cannot be dropped.
        for (std::size_t idx = 0; idx < coef.size(); ++idx) {
            const auto eta = idx * cell_width - para.length;
            const auto b = para.bi(eta);
            const auto coefficient =
                (2. * para.tau / para.beta_e) * b +
                (para.mass_ratio + flr_gamma0[idx]);
            coef[idx] = 1. / (coefficient * cell_width);
        }
        return coef;
    }

    inline auto bound(auto eta) {
        eta = std::fmod(eta + para.length, 2 * para.length);
        return eta < 0 ? eta + para.length : eta - para.length;
    }

    const Parameters& para;
    const value_type cell_width;
    const value_type inv_qR;
    const value_type inv_vt;
    const value_type flr_dj0_prefactor;
    const std::size_t ion_marker_count;
    const std::size_t electron_marker_count;
    marker_container_type markers;
    extra_container_type marker_extras;
    const std::vector<value_type> flr_gamma0;
    const std::vector<value_type> quasi_neutrality_coef;
    const std::vector<value_type> ampere_coef;
    field_type delta_phi;
    field_type delta_a_parallel;
    bool marker_cache_valid = false;
};

template <typename T>
struct Integrator {
    using state_type = T;
    using value_type = typename state_type::value_type;
    using velocity_type = typename state_type::velocity_type;
    static constexpr std::size_t order = 3;

    Integrator(state_type& initial_state,
               value_type upper_err_bound = 1.e-7,
               value_type lower_err_bound = 1.e-10)
        : current_dt(0.1),
          state(initial_state),
          upper_err_bound_(upper_err_bound),
          lower_err_bound_(lower_err_bound),
          intermediates(([&]<auto... p_idx>(std::index_sequence<p_idx...>) {
              return std::array<velocity_type, order>{
                  ((void)p_idx, state.initial_velocity_storage())...};
          })(std::make_index_sequence<order>{})) {}

    void step(value_type dt) {
        ([&]<auto... p_idx>(std::index_sequence<p_idx...>) {
            (([&]<auto... k_idx>(std::index_sequence<k_idx...>) {
                 constexpr auto p = p_idx;
                 state.put_velocity(intermediates[p]);
                 state.update((... + (coef[p][k_idx] * intermediates[k_idx])),
                              coef[p][p + 1] * dt);
             })(std::make_index_sequence<p_idx + 1>{}),
             ...);
        })(std::make_index_sequence<order>{});
    }

    auto step_adaptive() {
        auto state_current = state;

        value_type err{};
        while (true) {
            step(current_dt);
            err = ([&]<auto... k_idx>(std::index_sequence<k_idx...>) {
                return state.get_update_err(
                    (... + (coef[order][k_idx] * intermediates[k_idx])),
                    current_dt);
            })(std::make_index_sequence<3>{});
            if (err < upper_err_bound_) { break; }
            current_dt *= .5;
            state = state_current;
        }

        auto step_dt = current_dt;
        if (err < lower_err_bound_) { current_dt *= 2.; }

        return step_dt;
    }

   private:
    value_type current_dt;
    state_type& state;
    value_type upper_err_bound_;
    value_type lower_err_bound_;
    std::array<velocity_type, 3> intermediates;

    static inline constexpr std::array<std::array<double, 4>, 4> coef{
        {{1, 0.62653829327080},
         {0, 1, -0.55111240553326},
         {0, 1.5220585509963, -0.52205855099628, 0.92457411226246},
         {1., 0.13686116839369, -1.1368611683937}}};
};

namespace util {

auto calculate_omega(const auto& diagnostics, auto dt) {
    const std::size_t begin = diagnostics.size() / 2;
    std::vector<double> times;
    std::vector<double> log_amplitudes;
    std::vector<double> phases;
    times.reserve(diagnostics.size() - begin);
    log_amplitudes.reserve(diagnostics.size() - begin);
    phases.reserve(diagnostics.size() - begin);

    double phase_offset = 0;
    double prev_phase = 0;
    bool is_first = true;
    for (std::size_t idx = begin; idx < diagnostics.size(); ++idx) {
        const auto& signal = diagnostics[idx];
        const auto amplitude = std::abs(signal);
        if (amplitude <= 0) { continue; }

        auto phase = std::arg(signal);
        if (!is_first) {
            auto delta_phase = phase - prev_phase;
            if (delta_phase > std::numbers::pi) {
                phase_offset -= 2. * std::numbers::pi;
            } else if (delta_phase < -std::numbers::pi) {
                phase_offset += 2. * std::numbers::pi;
            }
        }
        is_first = false;
        prev_phase = phase;

        times.push_back((idx - begin) * dt);
        log_amplitudes.push_back(std::log(amplitude));
        phases.push_back(phase + phase_offset);
    }

    auto linear_fit_slope = [](const auto& xs, const auto& ys) {
        if (xs.size() < 2) { return typename std::remove_cvref_t<decltype(xs)>::value_type{}; }
        const auto mean_x = std::accumulate(xs.begin(), xs.end(), 0.0) / xs.size();
        const auto mean_y = std::accumulate(ys.begin(), ys.end(), 0.0) / ys.size();
        double num{};
        double den{};
        for (std::size_t idx = 0; idx < xs.size(); ++idx) {
            num += (xs[idx] - mean_x) * (ys[idx] - mean_y);
            den += (xs[idx] - mean_x) * (xs[idx] - mean_x);
        }
        return den > 0 ? num / den : 0.0;
    };

    const auto gamma = linear_fit_slope(times, log_amplitudes);
    const auto omega = linear_fit_slope(times, phases);
    return std::complex<decltype(dt)>{omega, gamma};
}

}  // namespace util

#endif  // SOLVER_PIC_H
