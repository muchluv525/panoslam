#pragma once

#include <Eigen/Core>
#include <array>
#include <vector>

namespace ORB_SLAM3 {
namespace solver {

// 5-point Essential solver on unit bearing vectors.
// It returns multiple candidate essential matrices for a minimal set of 5 correspondences.
//
// API matches src/Essential5ptBearings.cc in this project.
class Essential5ptBearings {
public:
    // b1: bearings in camera-1 (unit vectors)
    // b2: bearings in camera-2 (unit vectors)
    // E_solutions: output candidate essential matrices (3x3)
    //
    // num_random_seeds / altproj_iters are used by the internal alternating-projection solver.
    // uniq_fro_eps removes near-duplicate solutions (Frobenius norm).
    bool Solve(const std::array<Eigen::Vector3f, 5>& b1,
               const std::array<Eigen::Vector3f, 5>& b2,
               std::vector<Eigen::Matrix3f>& E_solutions,
               int num_random_seeds = 8,
               int altproj_iters = 8,
               float uniq_fro_eps = 1e-3f);
};

} // namespace solver

// Convenience alias: allows using ORB_SLAM3::Essential5ptBearings in call sites.
using Essential5ptBearings = solver::Essential5ptBearings;

} // namespace ORB_SLAM3
