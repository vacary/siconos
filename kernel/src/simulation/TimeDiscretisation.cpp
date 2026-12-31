// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "TimeDiscretisation.hpp"

#include <cmath>
#include <limits>

#include "SiconosException.hpp"
#include "Tools.hpp"

void siconos::simulation::TimeDiscretisation::setTimeFunctions() {
  if (gmp_is_on_) {
    timeStep = [this](std::size_t k = 0) {
      mpf_mul_ui(_tkp1, _hgmp, k + 1);
      mpf_mul_ui(_tk, _hgmp, k);
      mpf_add(_tk, _tk, _t0gmp);
      mpf_add(_tkp1, _tkp1, _t0gmp);
      return mpf_get_d(_tkp1) - mpf_get_d(_tk);
    };  // FP : why don't we only return _hgmp supposed to be constant ???
    getTk = [this](std::size_t indx) {
      mpf_mul_ui(_tk, _hgmp, indx);
      mpf_add(_tk, _tk, _t0gmp);
      return mpf_get_d(_tk);
    };
  } else if (step_is_controlled_) {
    timeStep = [this](std::size_t k) {
      return k < time_steps_.size() ? time_steps_[k] : default_time_step_;
    };
    getTk = [this](std::size_t indx) -> double {
      if (indx < time_instants_.size()) return time_instants_[indx];
      return anchor_time_ + default_time_step_ * static_cast<double>(indx - anchor_index_);
    };
  } else if (step_is_constant_) {
    timeStep = [this](std::size_t = 0) { return default_time_step_; };
    getTk = [this](std::size_t indx) -> double {
      return t0_ + default_time_step_ * static_cast<double>(indx);
    };
  } else {
    // 'at' to throw exception if the requested index does not exist.
    timeStep = [this](std::size_t k) {
      return time_instants_.at(k + 1) - time_instants_.at(k);
    };
    getTk = [this](std::size_t indx) { return time_instants_.at(indx); };
  }
}

siconos::simulation::TimeDiscretisation::TimeDiscretisation(double t0, double h)
    : default_time_step_(h), t0_(t0) {
  mpf_init(_hgmp);
  mpf_init(_tkp1);
  mpf_init(_tk);
  mpf_init(_t0gmp);
  setTimeFunctions();
}

siconos::simulation::TimeDiscretisation::TimeDiscretisation(double t0, std::string hstr)
    : TimeDiscretisation{t0, 0.} {
  gmp_is_on_ = true;
  mpf_set_str(_hgmp, hstr.c_str(), 10);
  mpf_set_d(_t0gmp, t0);
  setTimeFunctions();
}

siconos::simulation::TimeDiscretisation::TimeDiscretisation(unsigned int nSteps, double t0,
                                                            double T)
    : TimeDiscretisation{t0, (T - t0) / nSteps} {}

siconos::simulation::TimeDiscretisation::TimeDiscretisation(const std::vector<double>& tk)
    : TimeDiscretisation{tk.at(0), 0.} {
  assert(tk.size() > 1 && "Please provide a vector which size is at least 2.");
  time_instants_ = tk;
  step_is_constant_ = false;
  setTimeFunctions();
}

// Copy constructor: the functions timeStep and getTk refer to the attributes of their own
// object, they are built for the copy and not copied.
siconos::simulation::TimeDiscretisation::TimeDiscretisation(const TimeDiscretisation& td)
    : default_time_step_{td.default_time_step_},
      time_instants_{td.time_instants_},
      time_steps_{td.time_steps_},
      step_is_controlled_{td.step_is_controlled_},
      anchor_index_{td.anchor_index_},
      anchor_time_{td.anchor_time_},
      t0_{td.t0_},
      step_is_constant_{td.step_is_constant_},
      gmp_is_on_{td.gmp_is_on_} {
  mpf_init_set(_hgmp, td._hgmp);
  mpf_init_set(_tkp1, td._tkp1);
  mpf_init_set(_tk, td._tk);
  mpf_init_set(_t0gmp, td._t0gmp);
  setTimeFunctions();
}

// --- Destructor ---
siconos::simulation::TimeDiscretisation::~TimeDiscretisation() noexcept {
  mpf_clear(_hgmp);
  mpf_clear(_tkp1);
  mpf_clear(_tk);
  mpf_clear(_t0gmp);
}

// --- Other functions ---
void siconos::simulation::TimeDiscretisation::setTimeStep(std::size_t k, double h, double T) {
  if (gmp_is_on_ || (!step_is_constant_ && !step_is_controlled_))
    THROW_EXCEPTION(
        "TimeDiscretisation::setTimeStep: the discretisation must be built with t0 and h.");
  if (!(h > 0.)) THROW_EXCEPTION("TimeDiscretisation::setTimeStep: h must be positive.");
  if (!step_is_controlled_) {
    anchor_time_ = t0_;
    step_is_constant_ = false;
    step_is_controlled_ = true;
    setTimeFunctions();
  }
  // the steps before k have the previous length
  while (time_instants_.size() < k + 1) time_instants_.push_back(getTk(time_instants_.size()));
  while (time_steps_.size() < k) time_steps_.push_back(default_time_step_);
  time_instants_.resize(k + 1);
  time_steps_.resize(k);
  const double tk = time_instants_[k];
  if (h != default_time_step_ || anchor_index_ > k) {  // or back to a previous instant
    default_time_step_ = h;
    anchor_index_ = k;
    anchor_time_ = tk;
  }
  double tkp1 = getTk(k + 1);
  constexpr double eps = std::numeric_limits<double>::epsilon();
  if (tkp1 > T + 1e-10 * h) h = T - tk;
  // the events manager ignores the instants after T + 100 eps
  if (tkp1 > T + 100. * eps) tkp1 = T;
  time_instants_.push_back(tkp1);
  time_steps_.push_back(h);
}

void siconos::simulation::TimeDiscretisation::display() const {
  if (hConst()) {
    std::cout << "====> Fixed time-step time discretisation :" << std::endl;
    std::cout << " the current timestep is " << timeStep(0) << "\n";
  } else
    std::cout << "====> Variable time-step time discretisation.\n";
  std::cout << "====\n";
}
