#pragma once

#include "fof/types.hpp"

namespace fof {

// Instantaneous spherical flow. R is an angular velocity, not a rotation matrix.
Vec3 predict_flow(const Vec3& d, double mu, const Vec3& t, const Vec3& R);

// The numerical core accepts observations and options only; it cannot access truth.
// Unsuccessful estimates may contain the last complete candidate, but success()
// remains false and callers must not include those candidates in success statistics.
Estimate solve(const ObservationSet& observations, const SolverOptions& options = {});

} // namespace fof
