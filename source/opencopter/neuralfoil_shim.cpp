// C shim between the D airfoil model (opencopter.airfoilmodels.neuralfoil) and
// libNeuralFoil's C++ API.
//
// D cannot bind std::vector-heavy C++ interfaces directly, so this file exposes
// a small extern "C" surface over flat arrays. Every entry point catches C++
// exceptions: an exception unwinding into D frames is undefined behaviour.
//
// When OpenCOPTER is configured without libNeuralFoil
// (OPENCOPTER_HAVE_LIBNEURALFOIL=0) the same symbols are still defined, so the
// D side always links; oc_nf_available() returns 0 and the constructors fail
// with a clear message instead.

#include <atomic>
#include <cstddef>
#include <cstring>
#include <exception>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#ifndef OPENCOPTER_HAVE_LIBNEURALFOIL
#define OPENCOPTER_HAVE_LIBNEURALFOIL 0
#endif

#if OPENCOPTER_HAVE_LIBNEURALFOIL
#include "neuralfoil.h"
#endif

namespace {
thread_local std::string last_error;

void set_error(const char* msg) { last_error = msg ? msg : ""; }
}  // namespace

extern "C" {

/// 1 when this build links libNeuralFoil, 0 otherwise.
int oc_nf_available() { return OPENCOPTER_HAVE_LIBNEURALFOIL; }

/// Message describing the most recent failure on this thread.
const char* oc_nf_last_error() { return last_error.c_str(); }

/// Directory holding the NeuralFoil weight archives in this build's source
/// tree, or "" when unknown.
const char* oc_nf_default_resource_dir() {
#if OPENCOPTER_HAVE_LIBNEURALFOIL && defined(OPENCOPTER_LIBNEURALFOIL_RESOURCE_DIR)
  return OPENCOPTER_LIBNEURALFOIL_RESOURCE_DIR;
#else
  return "";
#endif
}

/// Load a NeuralFoil network. Returns an opaque handle, or null on failure.
void* oc_nf_model_load(const char* data_file, const char* scale_file) {
#if OPENCOPTER_HAVE_LIBNEURALFOIL
  try {
    auto model = std::make_unique<nf::neuralfoil>();
    if (!model->load(data_file ? data_file : "", scale_file ? scale_file : "")) {
      set_error("libNeuralFoil failed to load its weight or scale archive");
      return nullptr;
    }
    return model.release();
  } catch (const std::exception& e) {
    set_error(e.what());
    return nullptr;
  } catch (...) {
    set_error("unknown exception loading libNeuralFoil model");
    return nullptr;
  }
#else
  (void)data_file;
  (void)scale_file;
  set_error("OpenCOPTER was built without libNeuralFoil support");
  return nullptr;
#endif
}

void oc_nf_model_free(void* model) {
#if OPENCOPTER_HAVE_LIBNEURALFOIL
  delete static_cast<nf::neuralfoil*>(model);
#else
  (void)model;
#endif
}

/// Normalize airfoil coordinates (Selig order: TE, upper surface, LE, lower
/// surface, TE) with libNeuralFoil's own preprocessing, then fit Kulfan CST
/// parameters. `upper` and `lower` must each hold `n_weights` doubles.
/// Returns 0 on success.
int oc_nf_fit_cst(const double* x, const double* y, size_t n, int n_weights,
                  double* upper, double* lower, double* le_weight,
                  double* te_thickness) {
#if OPENCOPTER_HAVE_LIBNEURALFOIL
  try {
    if (n < 3 || n_weights < 1) {
      set_error("CST fit needs at least three coordinates and one weight per side");
      return 1;
    }
    std::vector<std::vector<double>> coords(n, std::vector<double>(2));
    for (size_t i = 0; i < n; ++i) {
      coords[i][0] = x[i];
      coords[i][1] = y[i];
    }
    std::vector<std::vector<double>> normalized;
    nf::AirfoilNormalizer normalizer;
    normalizer.normalize_airfoil(normalized, coords, true);
    if (normalized.size() < 3) {
      set_error("libNeuralFoil normalization returned too few points");
      return 2;
    }
    nf::KulfanCST kulfan;
    kulfan.fit_kulfan(normalized, n_weights);
    if (kulfan.m_Upper_Weights.size() != static_cast<size_t>(n_weights) ||
        kulfan.m_Lower_Weights.size() != static_cast<size_t>(n_weights)) {
      set_error("libNeuralFoil CST fit returned an unexpected weight count");
      return 3;
    }
    std::memcpy(upper, kulfan.m_Upper_Weights.data(), sizeof(double) * n_weights);
    std::memcpy(lower, kulfan.m_Lower_Weights.data(), sizeof(double) * n_weights);
    *le_weight = kulfan.m_LE_Weight;
    *te_thickness = kulfan.m_TE_Thickness;
    return 0;
  } catch (const std::exception& e) {
    set_error(e.what());
    return 4;
  } catch (...) {
    set_error("unknown exception in libNeuralFoil CST fit");
    return 4;
  }
#else
  (void)x; (void)y; (void)n; (void)n_weights; (void)upper; (void)lower;
  (void)le_weight; (void)te_thickness;
  set_error("OpenCOPTER was built without libNeuralFoil support");
  return 5;
#endif
}

/// Evaluate the network at one operating point. Thread-safe for a shared
/// model: nf::neuralfoil::evaluate is const and keeps no mutable state.
/// Returns 0 on success.
int oc_nf_evaluate(const void* model, const double* upper, const double* lower,
                   int n_weights, double le_weight, double te_thickness,
                   double alpha_rad, double reynolds, double n_crit,
                   double xtr_upper, double xtr_lower, double* confidence,
                   double* cl, double* cd, double* cm) {
#if OPENCOPTER_HAVE_LIBNEURALFOIL
  try {
    if (!model) {
      set_error("null libNeuralFoil model");
      return 1;
    }
    const std::vector<double> up(upper, upper + n_weights);
    const std::vector<double> lo(lower, lower + n_weights);
    double top_xtr = 0.0;
    double bot_xtr = 0.0;
    static_cast<const nf::neuralfoil*>(model)->evaluate(
        *confidence, *cl, *cd, *cm, top_xtr, bot_xtr, up, lo, le_weight,
        te_thickness, alpha_rad, reynolds, n_crit, xtr_upper, xtr_lower);
    return 0;
  } catch (const std::exception& e) {
    set_error(e.what());
    return 2;
  } catch (...) {
    set_error("unknown exception in libNeuralFoil evaluation");
    return 2;
  }
#else
  (void)model; (void)upper; (void)lower; (void)n_weights; (void)le_weight;
  (void)te_thickness; (void)alpha_rad; (void)reynolds; (void)n_crit;
  (void)xtr_upper; (void)xtr_lower; (void)confidence; (void)cl; (void)cd;
  (void)cm;
  set_error("OpenCOPTER was built without libNeuralFoil support");
  return 3;
#endif
}

/// Evaluate the network on an (alpha, Reynolds) grid. Output index is
/// `j * n_alpha + i` for reynolds[j], alphas[i] (one contiguous column per
/// Reynolds number). Columns are spread over `n_threads` std::threads (0 = one
/// per hardware thread). The work is threaded here rather than in D because
/// druntime's threads are not usable when libopencopter is loaded by a C host
/// that never initializes the D runtime. Returns 0 on success.
int oc_nf_evaluate_grid(const void* model, const double* upper, const double* lower,
                        int n_weights, double le_weight, double te_thickness,
                        const double* alphas, size_t n_alpha,
                        const double* reynolds, size_t n_re,
                        double n_crit, double xtr_upper, double xtr_lower,
                        double* cl, double* cd, double* cm, int n_threads) {
#if OPENCOPTER_HAVE_LIBNEURALFOIL
  if (!model) {
    set_error("null libNeuralFoil model");
    return 1;
  }
  try {
    const auto* net = static_cast<const nf::neuralfoil*>(model);
    const std::vector<double> up(upper, upper + n_weights);
    const std::vector<double> lo(lower, lower + n_weights);

    std::atomic<size_t> next_column{0};
    std::atomic<bool> failed{false};
    std::mutex error_mutex;
    std::string first_error;

    auto worker = [&]() {
      try {
        for (size_t j = next_column++; j < n_re && !failed; j = next_column++) {
          for (size_t i = 0; i < n_alpha; ++i) {
            const size_t k = j * n_alpha + i;
            double confidence = 0.0;
            double top_xtr = 0.0;
            double bot_xtr = 0.0;
            net->evaluate(confidence, cl[k], cd[k], cm[k], top_xtr, bot_xtr, up,
                          lo, le_weight, te_thickness, alphas[i], reynolds[j],
                          n_crit, xtr_upper, xtr_lower);
          }
        }
      } catch (const std::exception& e) {
        std::lock_guard<std::mutex> lock(error_mutex);
        if (!failed.exchange(true)) first_error = e.what();
      } catch (...) {
        std::lock_guard<std::mutex> lock(error_mutex);
        if (!failed.exchange(true)) first_error = "unknown exception in libNeuralFoil evaluation";
      }
    };

    size_t threads = n_threads > 0 ? static_cast<size_t>(n_threads)
                                   : std::thread::hardware_concurrency();
    if (threads == 0) threads = 1;
    if (threads > n_re) threads = n_re;
    std::vector<std::thread> pool;
    pool.reserve(threads - 1);
    struct JoinWorkers {
      std::vector<std::thread>& workers;
      ~JoinWorkers() {
        for (auto& thread : workers) {
          if (thread.joinable()) thread.join();
        }
      }
    };
    {
      JoinWorkers join{pool};
      try {
        for (size_t t = 1; t < threads; ++t) pool.emplace_back(worker);
      } catch (...) {
        failed = true;
        throw;
      }
      worker();
    }

    if (failed) {
      set_error(first_error.c_str());
      return 2;
    }
    return 0;
  } catch (const std::exception& e) {
    set_error(e.what());
    return 3;
  } catch (...) {
    set_error("unknown exception in libNeuralFoil grid evaluation");
    return 3;
  }
#else
  (void)model; (void)upper; (void)lower; (void)n_weights; (void)le_weight;
  (void)te_thickness; (void)alphas; (void)n_alpha; (void)reynolds; (void)n_re;
  (void)n_crit; (void)xtr_upper; (void)xtr_lower; (void)cl; (void)cd; (void)cm;
  (void)n_threads;
  set_error("OpenCOPTER was built without libNeuralFoil support");
  return 4;
#endif
}

}  // extern "C"
