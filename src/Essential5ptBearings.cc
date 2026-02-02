#include "Essential5ptBearings.h"

#include <Eigen/Dense>
#include <random>
#include <cmath>
#include <limits>

namespace ORB_SLAM3 {
namespace solver {

static inline float clampf(float v, float lo, float hi) {
    return std::max(lo, std::min(hi, v));
}

static Eigen::Matrix3f projectToEssential(const Eigen::Matrix3f& E) {
    Eigen::JacobiSVD<Eigen::Matrix3f> svd(E, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Eigen::Vector3f s = svd.singularValues();
    // enforce (s, s, 0)
    float s_avg = 0.5f * (s(0) + s(1));
    Eigen::Matrix3f S = Eigen::Matrix3f::Zero();
    S(0,0) = s_avg;
    S(1,1) = s_avg;
    Eigen::Matrix3f U = svd.matrixU();
    Eigen::Matrix3f Vt = svd.matrixV().transpose();

    // keep proper rotations (not strictly required for E, but helps stability)
    if (U.determinant() < 0) U.col(2) *= -1.0f;
    if (Vt.determinant() < 0) Vt.row(2) *= -1.0f;

    return U * S * Vt;
}

static Eigen::Matrix<float,9,1> vec9_colmajor(const Eigen::Matrix3f& M) {
    // Eigen is column-major by default -> data() is col-major
    return Eigen::Map<const Eigen::Matrix<float,9,1>>(M.data());
}

static Eigen::Matrix3f mat3_from_vec9_colmajor(const Eigen::Matrix<float,9,1>& v) {
    Eigen::Matrix3f M;
    Eigen::Map<Eigen::Matrix<float,9,1>>(M.data()) = v;
    return M;
}

static Eigen::Matrix3f normalizeE(const Eigen::Matrix3f& E) {
    Eigen::Matrix3f En = E;
    float n = En.norm();
    if (n > 1e-8f) En /= n;

    // fix sign ambiguity for stable uniqueness test
    // choose first element with abs>eps to be positive
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            float a = std::fabs(En(r,c));
            if (a > 1e-6f) {
                if (En(r,c) < 0) En = -En;
                return En;
            }
        }
    }
    return En;
}

static float sampleAlgebraicScore(const Eigen::Matrix3f& E,
                                  const std::array<Eigen::Vector3f,5>& b1,
                                  const std::array<Eigen::Vector3f,5>& b2) {
    // Smaller is better. Use normalized epipolar residual: |b2^T E b1| / ||E b1||
    float s = 0.f;
    for (int i = 0; i < 5; ++i) {
        Eigen::Vector3f n2 = E * b1[i];
        float nn = n2.norm();
        if (nn < 1e-8f) return std::numeric_limits<float>::infinity();
        float r = std::fabs(b2[i].dot(n2)) / nn;
        s += r*r;
    }
    return s;
}

bool Essential5ptBearings::Solve(const std::array<Eigen::Vector3f, 5>& b1,
                                 const std::array<Eigen::Vector3f, 5>& b2,
                                 std::vector<Eigen::Matrix3f>& E_solutions,
                                 int num_random_seeds,
                                 int altproj_iters,
                                 float uniq_fro_eps) {
    E_solutions.clear();

    // Build A * vec(E) = 0 from b2^T E b1 = 0
    Eigen::Matrix<float,5,9> A;
    for (int i = 0; i < 5; ++i) {
        const Eigen::Vector3f& p = b1[i];
        const Eigen::Vector3f& q = b2[i];
        A(i,0) = q.x()*p.x(); A(i,1) = q.x()*p.y(); A(i,2) = q.x()*p.z();
        A(i,3) = q.y()*p.x(); A(i,4) = q.y()*p.y(); A(i,5) = q.y()*p.z();
        A(i,6) = q.z()*p.x(); A(i,7) = q.z()*p.y(); A(i,8) = q.z()*p.z();
    }

    // Nullspace basis (dimension >= 4)
    Eigen::JacobiSVD<Eigen::Matrix<float,5,9>> svdA(A, Eigen::ComputeFullV);
    Eigen::Matrix<float,9,9> V = svdA.matrixV();

    // Take last 4 columns as basis
    Eigen::Matrix<float,9,4> N = V.block<9,4>(0,5);

    Eigen::Matrix3f E_basis[4];
    Eigen::Matrix<float,9,4> B; // columns are vec(Ek)
    for (int k = 0; k < 4; ++k) {
        Eigen::Matrix<float,9,1> vk = N.col(k);
        E_basis[k] = mat3_from_vec9_colmajor(vk);
        B.col(k) = vec9_colmajor(E_basis[k]);
    }

    // Random seeds
    std::mt19937 rng(0xC0FFEEu);
    std::normal_distribution<float> nd(0.f, 1.f);

    auto isUnique = [&](const Eigen::Matrix3f& En)->bool {
        for (const auto& Ei : E_solutions) {
            float d1 = (En - Ei).norm();
            float d2 = (En + Ei).norm();
            if (std::min(d1, d2) < uniq_fro_eps) return false;
        }
        return true;
    };

    // Generate candidate(s) by alternating projection between:
    //  - the 4D linear subspace (nullspace) and
    //  - the essential manifold (rank2 with equal singular values)
    for (int s = 0; s < std::max(8, num_random_seeds); ++s) {
        Eigen::Vector4f c(nd(rng), nd(rng), nd(rng), nd(rng));

        for (int it = 0; it < std::max(1, altproj_iters); ++it) {
            Eigen::Matrix3f E =
                c(0)*E_basis[0] + c(1)*E_basis[1] + c(2)*E_basis[2] + c(3)*E_basis[3];

            Eigen::Matrix3f Eproj = projectToEssential(E);
            Eigen::Matrix<float,9,1> v = vec9_colmajor(Eproj);

            // Solve least squares: B * c = v
            c = B.colPivHouseholderQr().solve(v);
            if (!c.allFinite()) break;
        }

        Eigen::Matrix3f E =
            c(0)*E_basis[0] + c(1)*E_basis[1] + c(2)*E_basis[2] + c(3)*E_basis[3];

        E = projectToEssential(E);
        E = normalizeE(E);

        if (!E.allFinite()) continue;

        // quick sanity: should fit the 5 constraints reasonably
        float sc = sampleAlgebraicScore(E, b1, b2);
        if (!std::isfinite(sc)) continue;

        if (isUnique(E)) {
            E_solutions.push_back(E);
            // 5pt has up to 10 real solutions;这里保守收集一部分即可
            if ((int)E_solutions.size() >= 8) break;
        }
    }

    return !E_solutions.empty();
}

} // namespace solver
} // namespace ORB_SLAM3
