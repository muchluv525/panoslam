/**
* This file is part of ORB-SLAM3
*
* Copyright (C) 2017-2021 Carlos Campos, Richard Elvira, Juan J. Gómez Rodríguez, José M.M. Montiel and Juan D. Tardós, University of Zaragoza.
* Copyright (C) 2014-2016 Raúl Mur-Artal, José M.M. Montiel and Juan D. Tardós, University of Zaragoza.
*
* ORB-SLAM3 is free software: you can redistribute it and/or modify it under the terms of the GNU General Public
* License as published by the Free Software Foundation, either version 3 of the License, or
* (at your option) any later version.
*
* ORB-SLAM3 is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even
* the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
* GNU General Public License for more details.
*
* You should have received a copy of the GNU General Public License along with ORB-SLAM3.
* If not, see <http://www.gnu.org/licenses/>.
*/


#include "LocalMapping.h"
#include "LoopClosing.h"
#include "ORBmatcher.h"
#include "Optimizer.h"
#include "Converter.h"
#include "GeometricTools.h"
#include "PipeOverlay.h"
#include "CycleDebug.h"

#include<mutex>
#include<chrono>
#include <fstream>
#include <cstdlib>
#include <string>
#include <cctype>
#include <iomanip>

// Pipe / tunnel scale stabilization (monocular, experimental)
#include <unordered_set>
#include <unordered_map>
#include <algorithm>
#include <numeric>
#include <cmath>

namespace ORB_SLAM3
{

// Pipe radius soft-constraint injection into Local BA (implemented in Optimizer.cc)
void SetPipeBAConstraint(const Eigen::Vector3f& center_w, const Eigen::Vector3f& axis_unit, float r_ref,
                         const std::vector<MapPoint*>& mps, float sigma_r);
void ClearPipeBAConstraint();


namespace
{
// --------------------
// Pipe / tunnel helpers (experimental)
// --------------------
static constexpr int kPipeDebugLogs = 1;

inline bool IsPipeRadiusBAEnabledByEnv()
{
    const char* v = std::getenv("ORB_PIPE_BA");

    // Default OFF. This avoids silently using pipe radius constraint
    // when comparing pure pano VIO against pipe-constrained results.
    if(!v)
        return false;

    std::string s(v);
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c)
                   {
                       return static_cast<char>(std::tolower(c));
                   });

    return s == "1" || s == "true" || s == "on" || s == "yes";
}

// Axis fitting: number of covisibility KFs used for PCA.
static constexpr int   kPipeAxisKFCount = 15;

// Cross-section slice thickness (meters, in world scale of current map).
static constexpr float kPipeSliceThicknessM = 0.5f;

// MapPoint selection
static constexpr int   kPipeMinObs = 3;
static constexpr int   kPipeMinSectionPtsInit = 200;
static constexpr int   kPipeMinSectionPts = 80;

// Circle fit quality gating
static constexpr float kPipeMaxFitRMSEAbs = 0.05f;   // meters
static constexpr float kPipeMaxFitRMSERel = 0.10f;   // fraction of radius

// Reference radius initialization (require consecutive stable fits)
static constexpr int   kPipeInitConsecutive   = 7;
static constexpr float kPipeInitRadiusRelTol  = 0.05f;   // 10% relative difference
static constexpr float kPipeInitAxisCosTol    = 0.9848f; // cos(10 deg)

struct PipeScaleState
{
    bool initialized = false;
    float r_ref = 0.f;       // reference radius
    float r_last_good = 0.f; // last accepted radius

    // Last axis direction accepted by gating (unit vector)
    bool has_last_good_axis = false;
    Eigen::Vector3f last_good_axis = Eigen::Vector3f::Zero();

    // Initialization staging: require several consecutive stable estimates
    int init_count = 0;
    float init_r_prev = 0.f;
    Eigen::Vector3f init_axis_prev = Eigen::Vector3f::Zero();
};

static std::unordered_map<Map*, PipeScaleState> g_pipeStateByMap;

// Pano VIO initialization guard:
// ORB-SLAM3's original monocular-inertial initialization resets the active map
// immediately when the recent KF translation excitation is too small. For
// equirectangular pipe/tunnel sequences, a few consecutive local KFs can have
// small visual translation even when tracking is still healthy, so require the
// small-motion condition to persist for several checks before declaring bad IMU.
static std::unordered_map<Map*, int> g_imuInitSmallMotionCountByMap;

inline int EnvIntValueLocalMapping(const char* name, const int default_value)
{
    const char* v = std::getenv(name);
    if(!v) return default_value;
    try
    {
        return std::stoi(std::string(v));
    }
    catch(...)
    {
        return default_value;
    }
}

inline int PanoImuSmallMotionResetCount()
{
    // Default 10: not a relaxed IMU criterion, only debounces the original
    // reset decision so one or two near-stationary KF triplets do not kill a map.
    return std::max(1, EnvIntValueLocalMapping("ORB_PANO_IMU_SMALL_MOTION_RESET_COUNT", 10));
}

inline int& GetImuInitSmallMotionCount(Map* pMap)
{
    return g_imuInitSmallMotionCountByMap[pMap];
}

inline PipeScaleState& GetPipeState(Map* pMap)
{
    return g_pipeStateByMap[pMap];
}

inline void ResetPipeStateAll()
{
    g_pipeStateByMap.clear();
    g_imuInitSmallMotionCountByMap.clear();
    PipeOverlayBuffer::Instance().Invalidate();
}

inline float MedianInPlace(std::vector<float> &v)
{
    if(v.empty()) return 0.f;
    const size_t mid = v.size()/2;
    std::nth_element(v.begin(), v.begin()+mid, v.end());
    float m = v[mid];
    if(v.size()%2==0)
    {
        std::nth_element(v.begin(), v.begin()+mid-1, v.end());
        m = 0.5f*(m + v[mid-1]);
    }
    return m;
}

inline void OrthonormalBasisFromAxis(const Eigen::Vector3f &a_unit, Eigen::Vector3f &u, Eigen::Vector3f &v)
{
    Eigen::Vector3f ref = (std::fabs(a_unit.z()) < 0.9f) ? Eigen::Vector3f(0.f,0.f,1.f) : Eigen::Vector3f(0.f,1.f,0.f);
    u = a_unit.cross(ref);
    if(u.norm() < 1e-6f)
    {
        ref = Eigen::Vector3f(1.f,0.f,0.f);
        u = a_unit.cross(ref);
    }
    u.normalize();
    v = a_unit.cross(u);
    v.normalize();
}

// stella_vslam aligned: bearing-based triangulation for equirectangular cameras
// Solves for closest point between two rays using perpendicularity conditions
// b1_c1, b2_c2: unit bearing vectors in respective camera coordinates
// Tcw1, Tcw2: camera-to-world transforms (3x4)
// Returns 3D point in world coordinates
inline bool TriangulateBearings(const Eigen::Vector3f &b1_c1,
                                const Eigen::Vector3f &b2_c2,
                                const Eigen::Matrix<float,3,4> &Tcw1,
                                const Eigen::Matrix<float,3,4> &Tcw2,
                                Eigen::Vector3f &x3D_w)
{
    // Extract rotation and translation from Tcw (camera-to-world)
    // Note: Tcw is actually Twc format in our usage (world-to-camera would be inverse)
    // Let's be careful: eigTcw1 = sophTcw1.matrix3x4() where sophTcw = GetPose() returns Tcw
    // So Tcw * [Xw; 1] = Xc, meaning Rcw * Xw + tcw = Xc
    // We need camera centers in world: Ow = -Rcw.T * tcw
    
    const Eigen::Matrix3f Rcw1 = Tcw1.block<3,3>(0,0);
    const Eigen::Vector3f tcw1 = Tcw1.col(3);
    const Eigen::Matrix3f Rwc1 = Rcw1.transpose();
    const Eigen::Vector3f Ow1 = -Rwc1 * tcw1;
    
    const Eigen::Matrix3f Rcw2 = Tcw2.block<3,3>(0,0);
    const Eigen::Vector3f tcw2 = Tcw2.col(3);
    const Eigen::Matrix3f Rwc2 = Rcw2.transpose();
    const Eigen::Vector3f Ow2 = -Rwc2 * tcw2;
    
    // Transform bearing vectors to world coordinates
    const Eigen::Vector3f d1 = (Rwc1 * b1_c1).normalized();
    const Eigen::Vector3f d2 = (Rwc2 * b2_c2).normalized();
    
    // Solve for ray intersection: find s,t such that |P1 - P2| is minimized
    // P1 = Ow1 + s*d1, P2 = Ow2 + t*d2
    // Using perpendicularity: (P1-P2)·d1 = 0, (P1-P2)·d2 = 0
    
    const float d1d1 = d1.dot(d1);  // = 1 (unit vector)
    const float d2d2 = d2.dot(d2);  // = 1 (unit vector)
    const float d1d2 = d1.dot(d2);
    
    // Matrix: [d1d1, -d1d2] [s]   [d1·(Ow2-Ow1)]
    //         [d1d2, -d2d2] [t] = [d2·(Ow2-Ow1)]
    Eigen::Matrix2f M;
    M(0,0) = d1d1;  M(0,1) = -d1d2;
    M(1,0) = d1d2;  M(1,1) = -d2d2;
    
    const float det = M.determinant();
    if (std::fabs(det) < 1e-8f) return false;  // Parallel rays
    
    const Eigen::Vector3f delta = Ow2 - Ow1;
    Eigen::Vector2f rhs;
    rhs(0) = d1.dot(delta);
    rhs(1) = d2.dot(delta);
    
    const Eigen::Vector2f st = M.inverse() * rhs;
    const float s = st(0);
    const float t = st(1);
    
    const Eigen::Vector3f P1 = Ow1 + s * d1;
    const Eigen::Vector3f P2 = Ow2 + t * d2;
    
    x3D_w = 0.5f * (P1 + P2);
    
    if (!std::isfinite(x3D_w.x()) || !std::isfinite(x3D_w.y()) || !std::isfinite(x3D_w.z())) 
        return false;
    
    return true;
}

inline bool FitAxisFromLocalMapPointsCylinderDir(const std::vector<KeyFrame*> &vKFs,
                                                 Eigen::Vector3f &a_unit)
{
    // -------- parameters (tune if needed) --------
    const int   kMinPts        = 500;     // minimum unique points
    const int   kOuterIters    = 12;      // axis optimization iterations
    const float kStepInitDeg   = 6.0f;    // initial search step (deg)
    const float kStepMinDeg    = 0.4f;    // min search step (deg)
    const float kStepShrink    = 0.6f;    // shrink factor when no improvement
    const float kTrimKeep      = 0.70f;   // keep best 70% residuals for score (trimmed RMS)
    const float kHuberDelta    = 0.03f;   // huber delta in meters on radius residual (depends on your scale)
    // --------------------------------------------

    // 1) Collect unique MapPoints from local keyframes
    std::unordered_set<MapPoint*> seen;
    std::vector<Eigen::Vector3f> pts;
    pts.reserve(6000);

    for(KeyFrame* pKF : vKFs)
    {
        if(!pKF || pKF->isBad()) continue;
        const std::vector<MapPoint*> vMPs = pKF->GetMapPointMatches();
        for(MapPoint* pMP : vMPs)
        {
            if(!pMP || pMP->isBad()) continue;
            if(pMP->Observations() < kPipeMinObs) continue;
            if(!seen.insert(pMP).second) continue;

            const Eigen::Vector3f P = pMP->GetWorldPos();
            if(!std::isfinite(P.x()) || !std::isfinite(P.y()) || !std::isfinite(P.z())) continue;
            pts.push_back(P);
        }
    }

    if((int)pts.size() < kMinPts) return false;

    // Helper: PCA axis (seed)
    auto PCAAxis = [&](const std::vector<Eigen::Vector3f> &X, Eigen::Vector3f &axis, Eigen::Vector3f &mean)->bool
    {
        mean.setZero();
        for(const auto &p : X) mean += p;
        mean /= float(X.size());

        Eigen::Matrix3f C = Eigen::Matrix3f::Zero();
        for(const auto &p : X)
        {
            const Eigen::Vector3f d = p - mean;
            C.noalias() += d * d.transpose();
        }

        Eigen::SelfAdjointEigenSolver<Eigen::Matrix3f> es(C);
        if(es.info() != Eigen::Success) return false;
        axis = es.eigenvectors().col(2);
        if(axis.norm() < 1e-9f) return false;
        axis.normalize();
        return axis.allFinite();
    };

    // Helper: robust 2D circle fit (IRLS on algebraic Kasa; returns rms of radius residual)
    auto RobustCircleFit2D = [&](const std::vector<Eigen::Vector2f> &q,
                                 Eigen::Vector2f &c, float &r, float &score)->bool
    {
        const int N = (int)q.size();
        if(N < 80) return false;

        // Initial Kasa fit: solve A*[D,E,F]^T = b  with:
        // x^2 + y^2 + D x + E y + F = 0  => center = (-D/2, -E/2)
        auto SolveKasa = [&](const std::vector<int> &idx, Eigen::Vector2f &cc, float &rr)->bool
        {
            Eigen::Matrix3f ATA = Eigen::Matrix3f::Zero();
            Eigen::Vector3f ATb = Eigen::Vector3f::Zero();

            for(int id : idx)
            {
                const float x = q[id].x();
                const float y = q[id].y();
                const float b = -(x*x + y*y);
                Eigen::Vector3f a(x, y, 1.f);
                ATA.noalias() += a * a.transpose();
                ATb.noalias() += a * b;
            }

            Eigen::Vector3f sol = ATA.ldlt().solve(ATb);
            if(!sol.allFinite()) return false;

            const float D = sol[0], E = sol[1], F = sol[2];
            const float cx = -0.5f * D;
            const float cy = -0.5f * E;
            const float r2 = cx*cx + cy*cy - F;
            if(!(r2 > 1e-10f)) return false;

            cc = Eigen::Vector2f(cx, cy);
            rr = std::sqrt(r2);
            return std::isfinite(rr);
        };

        std::vector<int> idx(N);
        for(int i=0;i<N;++i) idx[i]=i;

        // Initial
        if(!SolveKasa(idx, c, r)) return false;

        // IRLS refine (a few iterations)
        for(int it=0; it<5; ++it)
        {
            // Compute residuals
            std::vector<float> res(N);
            res.reserve(N);
            for(int i=0;i<N;++i)
            {
                const float di = (q[i] - c).norm();
                res[i] = di - r;
            }

            // Robust weights (Huber)
            std::vector<float> w(N, 1.f);
            for(int i=0;i<N;++i)
            {
                const float a = std::fabs(res[i]);
                if(a > kHuberDelta) w[i] = kHuberDelta / (a + 1e-12f);
            }

            // Weighted Kasa: build normal equations
            Eigen::Matrix3f ATA = Eigen::Matrix3f::Zero();
            Eigen::Vector3f ATb = Eigen::Vector3f::Zero();
            for(int i=0;i<N;++i)
            {
                const float x = q[i].x();
                const float y = q[i].y();
                const float b = -(x*x + y*y);
                Eigen::Vector3f arow(x, y, 1.f);
                const float wi = w[i];
                ATA.noalias() += wi * (arow * arow.transpose());
                ATb.noalias() += wi * (arow * b);
            }

            Eigen::Vector3f sol = ATA.ldlt().solve(ATb);
            if(!sol.allFinite()) break;

            const float D = sol[0], E = sol[1], F = sol[2];
            const float cx = -0.5f * D;
            const float cy = -0.5f * E;
            const float r2 = cx*cx + cy*cy - F;
            if(!(r2 > 1e-10f)) break;

            c = Eigen::Vector2f(cx, cy);
            r = std::sqrt(r2);
        }

        // Final score: trimmed RMS of radius residuals
        std::vector<float> absres;
        absres.reserve(N);
        for(int i=0;i<N;++i)
        {
            const float di = (q[i] - c).norm();
            absres.push_back(std::fabs(di - r));
        }
        std::nth_element(absres.begin(),
                         absres.begin() + (int)(kTrimKeep * absres.size()),
                         absres.end());
        const float thresh = absres[(int)(kTrimKeep * absres.size())];

        double sum2 = 0.0;
        int cnt = 0;
        for(int i=0;i<N;++i)
        {
            const float di = (q[i] - c).norm();
            const float e  = di - r;
            if(std::fabs(e) <= thresh)
            {
                sum2 += double(e) * double(e);
                ++cnt;
            }
        }
        if(cnt < 80) return false;

        score = std::sqrt(sum2 / double(cnt));
        return std::isfinite(score);
    };

    // Helper: objective for a given axis a (lower is better)
    auto AxisScore = [&](const Eigen::Vector3f &a)->float
    {
        Eigen::Vector3f a_unit = a;
        if(a_unit.norm() < 1e-9f) return 1e9f;
        a_unit.normalize();

        Eigen::Vector3f u, v;
        OrthonormalBasisFromAxis(a_unit, u, v);

        // Project all points to plane coords (u,v), relative origin doesn't matter for circle fit
        std::vector<Eigen::Vector2f> q;
        q.reserve(pts.size());
        for(const auto &P : pts)
        {
            q.emplace_back(u.dot(P), v.dot(P));
        }

        Eigen::Vector2f c2;
        float r = 0.f;
        float score = 1e9f;
        if(!RobustCircleFit2D(q, c2, r, score)) return 1e9f;

        // Additional penalty: degenerate/too small radius
        if(!(r > 1e-4f) || !std::isfinite(r)) return 1e9f;
        return score;
    };

    // 2) Seed axis from PCA on points
    Eigen::Vector3f mean;
    if(!PCAAxis(pts, a_unit, mean)) return false;

    // 3) Local axis optimization around the seed:
    // coordinate descent on the sphere using small rotations about two orthogonal directions
    float bestScore = AxisScore(a_unit);
    if(!(bestScore < 1e8f)) return false;

    float stepDeg = kStepInitDeg;

    for(int it=0; it<kOuterIters && stepDeg >= kStepMinDeg; ++it)
    {
        const float step = stepDeg * float(M_PI) / 180.f;

        // Build tangent basis at current axis
        Eigen::Vector3f b1, b2;
        OrthonormalBasisFromAxis(a_unit, b1, b2);

        auto rotate = [&](const Eigen::Vector3f &axis, const Eigen::Vector3f &k, float ang)->Eigen::Vector3f
        {
            // Rodrigues rotation: axis rotated around k by ang
            Eigen::Vector3f k_u = k.normalized();
            const float c = std::cos(ang);
            const float s = std::sin(ang);
            return (axis * c) + (k_u.cross(axis) * s) + (k_u * (k_u.dot(axis)) * (1.f - c));
        };

        Eigen::Vector3f cand[4] = {
            rotate(a_unit, b1, +step),
            rotate(a_unit, b1, -step),
            rotate(a_unit, b2, +step),
            rotate(a_unit, b2, -step)
        };

        bool improved = false;
        Eigen::Vector3f bestAxis = a_unit;

        for(int k=0;k<4;++k)
        {
            Eigen::Vector3f a = cand[k];
            if(a.norm() < 1e-9f) continue;
            a.normalize();
            // keep sign consistent
            if(a.dot(a_unit) < 0.f) a = -a;

            const float sc = AxisScore(a);
            if(sc + 1e-6f < bestScore)
            {
                bestScore = sc;
                bestAxis = a;
                improved = true;
            }
        }

        if(improved)
        {
            a_unit = bestAxis;
        }
        else
        {
            stepDeg *= kStepShrink; // shrink step if stuck
        }
    }

    return a_unit.allFinite();
}

inline bool FitAxisFromKeyFrameCentersPCA(const std::vector<KeyFrame*> &vKFs, Eigen::Vector3f &a_unit)
{
    std::vector<Eigen::Vector3f> centers;
    centers.reserve(vKFs.size());
    Eigen::Vector3f mean = Eigen::Vector3f::Zero();
    for(KeyFrame* pKF : vKFs)
    {
        if(!pKF || pKF->isBad()) continue;
        const Eigen::Vector3f c = pKF->GetCameraCenter();
        centers.push_back(c);
        mean += c;
    }
    if(centers.size() < 3) return false;
    mean /= float(centers.size());

    Eigen::Matrix3f C = Eigen::Matrix3f::Zero();
    for(const auto &c : centers)
    {
        const Eigen::Vector3f d = c - mean;
        C += d * d.transpose();
    }

    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3f> es(C);
    if(es.info() != Eigen::Success) return false;
    a_unit = es.eigenvectors().col(2).normalized();
    return true;
}

// Algebraic circle fit in 2D (Kåsa)
inline bool FitCircle2D_Kasa(const std::vector<Eigen::Vector2f> &pts,
                             Eigen::Vector2f &center,
                             float &radius,
                             float &rmse)
{
    if(pts.size() < 6) return false;
    Eigen::MatrixXf A(pts.size(), 3);
    Eigen::VectorXf b(pts.size());
    for(size_t i=0;i<pts.size();++i)
    {
        const float x = pts[i].x();
        const float y = pts[i].y();
        A(i,0) = x;
        A(i,1) = y;
        A(i,2) = 1.f;
        b(i) = -(x*x + y*y);
    }
    const Eigen::Vector3f p = A.colPivHouseholderQr().solve(b);
    const float D = p(0), E = p(1), F = p(2);
    center = Eigen::Vector2f(-0.5f*D, -0.5f*E);
    const float rr = (D*D + E*E)*0.25f - F;
    if(!std::isfinite(rr) || rr <= 1e-8f) return false;
    radius = std::sqrt(rr);

    double se = 0.0;
    for(const auto &pt : pts)
    {
        const float d = (pt - center).norm();
        const float e = d - radius;
        se += double(e)*double(e);
    }
    rmse = float(std::sqrt(se / std::max<size_t>(1, pts.size())));
    return std::isfinite(radius) && std::isfinite(rmse);
}

struct PipeSection
{
    bool valid = false;
    float r_est = 0.f;
    float fit_rmse = 0.f;
    int n = 0;
    Eigen::Vector2f center2 = Eigen::Vector2f::Zero();
    Eigen::Vector3f u = Eigen::Vector3f::UnitX();
    Eigen::Vector3f v = Eigen::Vector3f::UnitY();
    Eigen::Vector3f circle_center_w = Eigen::Vector3f::Zero();
    std::vector<MapPoint*> mps; // MapPoints used for constraint (subset near fitted ring)
};



inline float ComputeMaxGapDegFromMps(const std::vector<MapPoint*> &mps,
                                    const Eigen::Vector3f &center_w,
                                    const Eigen::Vector3f &a_unit,
                                    const Eigen::Vector3f &u,
                                    const Eigen::Vector3f &v)
{
    if(mps.size() < 30) return 360.f;
    std::vector<float> ang;
    ang.reserve(mps.size());
    for(MapPoint* pMP : mps)
    {
        if(!pMP || pMP->isBad()) continue;
        const Eigen::Vector3f P = pMP->GetWorldPos();
        if(!P.allFinite()) continue;
        Eigen::Vector3f d = P - center_w;
        d = d - a_unit * (a_unit.dot(d));
        const float x = u.dot(d);
        const float y = v.dot(d);
        float a = std::atan2(y, x);
        if(a < 0.f) a += 2.f * float(M_PI);
        ang.push_back(a);
    }
    if(ang.size() < 30) return 360.f;
    std::sort(ang.begin(), ang.end());
    float maxGap = 0.f;
    for(size_t i=1;i<ang.size();++i)
        maxGap = std::max(maxGap, ang[i]-ang[i-1]);
    maxGap = std::max(maxGap, (ang.front() + 2.f*float(M_PI)) - ang.back());
    return maxGap * 180.f / float(M_PI);
}

inline PipeSection EstimateSectionCircleAtSlice(const Eigen::Vector3f &C,
                                                const std::vector<KeyFrame*> &localKFs,
                                                const Eigen::Vector3f &a_unit)
{
    // Same logic as EstimateSectionCircleAtKF, but the slice plane is fixed at C.
    PipeSection out;
    const float half_h = 0.5f * kPipeSliceThicknessM;

    Eigen::Vector3f u, v;
    OrthonormalBasisFromAxis(a_unit, u, v);

    std::unordered_set<MapPoint*> seen;
    std::vector<Eigen::Vector2f> pts2;
    std::vector<MapPoint*> mps2;
    pts2.reserve(1000);
    mps2.reserve(1000);

    for(KeyFrame* kf : localKFs)
    {
        if(!kf || kf->isBad()) continue;
        const std::vector<MapPoint*> vMPs = kf->GetMapPointMatches();
        for(MapPoint* pMP : vMPs)
        {
            if(!pMP || pMP->isBad()) continue;
            if(pMP->Observations() < kPipeMinObs) continue;
            if(!seen.insert(pMP).second) continue;

            const Eigen::Vector3f P = pMP->GetWorldPos();
            const float t = a_unit.dot(P - C);
            if(std::fabs(t) > half_h) continue;

            Eigen::Vector3f dp = P - C;
            dp = dp - a_unit * (a_unit.dot(dp));
            const float x = u.dot(dp);
            const float y = v.dot(dp);
            if(!std::isfinite(x) || !std::isfinite(y)) continue;
            pts2.emplace_back(x, y);
            mps2.push_back(pMP);
        }
    }

    out.n = int(pts2.size());
    if(out.n < kPipeMinSectionPts) return out;

    Eigen::Vector2f c2;
    float r = 0.f;
    float rmse = 0.f;
    if(!FitCircle2D_Kasa(pts2, c2, r, rmse)) return out;
    if(r <= 1e-6f || !std::isfinite(r)) return out;

    if(rmse > kPipeMaxFitRMSEAbs && rmse > kPipeMaxFitRMSERel * r) return out;

    const float band = std::max(0.03f, 0.10f * r);
    std::vector<MapPoint*> mps_keep;
    mps_keep.reserve(mps2.size());
    for(size_t i=0;i<pts2.size() && i<mps2.size();++i)
    {
        const float d = (pts2[i] - c2).norm();
        if(std::fabs(d - r) <= band)
            mps_keep.push_back(mps2[i]);
    }
    if(int(mps_keep.size()) < kPipeMinSectionPts) return out;

    out.valid = true;
    out.r_est = r;
    out.fit_rmse = rmse;
    out.center2 = c2;
    out.n = int(mps_keep.size());
    out.mps = std::move(mps_keep);
    out.u = u;
    out.v = v;
    out.circle_center_w = C + u*c2.x() + v*c2.y();
    return out;
}
inline PipeSection EstimateSectionCircleAtKF(KeyFrame* pKF,
                                             const std::vector<KeyFrame*> &localKFs,
                                             const Eigen::Vector3f &a_unit)
{
    PipeSection out;
    if(!pKF) return out;
    const Eigen::Vector3f C = pKF->GetCameraCenter();
    const float half_h = 0.5f * kPipeSliceThicknessM;

    Eigen::Vector3f u, v;
    OrthonormalBasisFromAxis(a_unit, u, v);

    std::unordered_set<MapPoint*> seen;
    std::vector<Eigen::Vector2f> pts2;
    std::vector<MapPoint*> mps2;
    pts2.reserve(1000);
    mps2.reserve(1000);

    for(KeyFrame* kf : localKFs)
    {
        if(!kf || kf->isBad()) continue;
        const std::vector<MapPoint*> vMPs = kf->GetMapPointMatches();
        for(MapPoint* pMP : vMPs)
        {
            if(!pMP || pMP->isBad()) continue;
            if(pMP->Observations() < kPipeMinObs) continue;
            if(!seen.insert(pMP).second) continue;

            const Eigen::Vector3f P = pMP->GetWorldPos();
            // Slice plane is perpendicular to axis and passes through current KF center.
            const float t = a_unit.dot(P - C);
            if(std::fabs(t) > half_h) continue;

            Eigen::Vector3f dp = P - C;
            dp = dp - a_unit * (a_unit.dot(dp));
            const float x = u.dot(dp);
            const float y = v.dot(dp);
            if(!std::isfinite(x) || !std::isfinite(y)) continue;
            pts2.emplace_back(x, y);
            mps2.push_back(pMP);
        }
    }

    out.n = int(pts2.size());
    if(out.n < kPipeMinSectionPts) return out;

    Eigen::Vector2f c2;
    float r = 0.f;
    float rmse = 0.f;
    if(!FitCircle2D_Kasa(pts2, c2, r, rmse)) return out;
    if(r <= 1e-6f || !std::isfinite(r)) return out;

    // Quality gate (simple)
    if(rmse > kPipeMaxFitRMSEAbs && rmse > kPipeMaxFitRMSERel * r) return out;

    // Keep only points close to the fitted ring (reduce outliers for BA constraint)
    const float band = std::max(0.03f, 0.10f * r);
    std::vector<MapPoint*> mps_keep;
    mps_keep.reserve(mps2.size());
    for(size_t i=0;i<pts2.size() && i<mps2.size();++i)
    {
        const float d = (pts2[i] - c2).norm();
        if(std::fabs(d - r) <= band)
            mps_keep.push_back(mps2[i]);
    }
    if(int(mps_keep.size()) < kPipeMinSectionPts) return out;

    out.valid = true;
    out.r_est = r;
    out.fit_rmse = rmse;
    out.center2 = c2;
    out.n = int(mps_keep.size());
    out.mps = std::move(mps_keep);
    out.u = u;
    out.v = v;
    out.circle_center_w = C + u*c2.x() + v*c2.y();
    return out;
}

} // anonymous namespace

LocalMapping::LocalMapping(System* pSys, Atlas *pAtlas, const float bMonocular, bool bInertial, const string &_strSeqName):
    mpSystem(pSys), mbMonocular(bMonocular), mbInertial(bInertial), mbResetRequested(false), mbResetRequestedActiveMap(false), mbFinishRequested(false), mbFinished(true), mpAtlas(pAtlas), bInitializing(false),
    mbAbortBA(false), mbStopped(false), mbStopRequested(false), mbNotStop(false), mbAcceptKeyFrames(true),
    mIdxInit(0), mScale(1.0), mInitSect(0), mbNotBA1(true), mbNotBA2(true), mIdxIteration(0), infoInertial(Eigen::MatrixXd::Zero(9,9))
{
    mnMatchesInliers = 0;

    mbBadImu = false;

    mTinit = 0.f;

    mNumLM = 0;
    mNumKFCulling=0;

#ifdef REGISTER_TIMES
    nLBA_exec = 0;
    nLBA_abort = 0;
#endif

}

void LocalMapping::SetLoopCloser(LoopClosing* pLoopCloser)
{
    mpLoopCloser = pLoopCloser;
}

void LocalMapping::SetTracker(Tracking *pTracker)
{
    mpTracker=pTracker;
}

void LocalMapping::Run()
{
    mbFinished = false;

    while(1)
    {
        // Tracking will see that Local Mapping is busy
        SetAcceptKeyFrames(false);

        // Check if there are keyframes in the queue
        if(CheckNewKeyFrames() && !mbBadImu)
        {
#ifdef REGISTER_TIMES
            double timeLBA_ms = 0;
            double timeKFCulling_ms = 0;

            std::chrono::steady_clock::time_point time_StartProcessKF = std::chrono::steady_clock::now();
#endif
            // BoW conversion and insertion in Map
            ProcessNewKeyFrame();
#ifdef REGISTER_TIMES
            std::chrono::steady_clock::time_point time_EndProcessKF = std::chrono::steady_clock::now();

            double timeProcessKF = std::chrono::duration_cast<std::chrono::duration<double,std::milli> >(time_EndProcessKF - time_StartProcessKF).count();
            vdKFInsert_ms.push_back(timeProcessKF);
#endif

            // Check recent MapPoints
            MapPointCulling();
#ifdef REGISTER_TIMES
            std::chrono::steady_clock::time_point time_EndMPCulling = std::chrono::steady_clock::now();

            double timeMPCulling = std::chrono::duration_cast<std::chrono::duration<double,std::milli> >(time_EndMPCulling - time_EndProcessKF).count();
            vdMPCulling_ms.push_back(timeMPCulling);
#endif

            // Triangulate new MapPoints
            CreateNewMapPoints();

            mbAbortBA = false;

            if(!CheckNewKeyFrames())
            {
                // Find more matches in neighbor keyframes and fuse point duplications
                SearchInNeighbors();
            }

#ifdef REGISTER_TIMES
            std::chrono::steady_clock::time_point time_EndMPCreation = std::chrono::steady_clock::now();

            double timeMPCreation = std::chrono::duration_cast<std::chrono::duration<double,std::milli> >(time_EndMPCreation - time_EndMPCulling).count();
            vdMPCreation_ms.push_back(timeMPCreation);
#endif

            bool b_doneLBA = false;
            int num_FixedKF_BA = 0;
            int num_OptKF_BA = 0;
            int num_MPs_BA = 0;
            int num_edges_BA = 0;

            if(!CheckNewKeyFrames() && !stopRequested())
            {
                if(mpAtlas->KeyFramesInMap()>2)
                {

                    if(mbInertial && mpCurrentKeyFrame->GetMap()->isImuInitialized())
                    {
                        Map* pCurrentMap = mpCurrentKeyFrame->GetMap();

                        float dist = (mpCurrentKeyFrame->mPrevKF->GetCameraCenter() - mpCurrentKeyFrame->GetCameraCenter()).norm() +
                                (mpCurrentKeyFrame->mPrevKF->mPrevKF->GetCameraCenter() - mpCurrentKeyFrame->mPrevKF->GetCameraCenter()).norm();

                        const float dt = mpCurrentKeyFrame->mTimeStamp - mpCurrentKeyFrame->mPrevKF->mTimeStamp;
                        if(dist>0.05)
                            mTinit += dt;

                        if(!pCurrentMap->GetIniertialBA2())
                        {
                            int &nSmallMotionCount = GetImuInitSmallMotionCount(pCurrentMap);
                            const int nSmallMotionResetCount = PanoImuSmallMotionResetCount();

                            if((mTinit<10.f) && (dist<0.02))
                            {
                                ++nSmallMotionCount;

                                cout << fixed << setprecision(6)
                                     << "[IMU-INIT-MOTION-WARN] "
                                     << "KF=" << mpCurrentKeyFrame->mnId
                                     << " t=" << mpCurrentKeyFrame->mTimeStamp
                                     << " dist=" << dist
                                     << " dt=" << dt
                                     << " mTinit=" << mTinit
                                     << " smallCount=" << nSmallMotionCount
                                     << " resetCount=" << nSmallMotionResetCount
                                     << " BA1=" << pCurrentMap->GetIniertialBA1()
                                     << " BA2=" << pCurrentMap->GetIniertialBA2()
                                     << " imuInit=" << pCurrentMap->isImuInitialized()
                                     << endl;

                                if(nSmallMotionCount >= nSmallMotionResetCount)
                                {
                                    cout << "Not enough motion for initializing. Reseting..." << endl;
                                    unique_lock<mutex> lock(mMutexReset);
                                    mbResetRequestedActiveMap = true;
                                    mpMapToReset = pCurrentMap;
                                    mbBadImu = true;
                                }
                            }
                            else
                            {
                                if(nSmallMotionCount > 0)
                                {
                                    cout << fixed << setprecision(6)
                                         << "[IMU-INIT-MOTION-RECOVER] "
                                         << "KF=" << mpCurrentKeyFrame->mnId
                                         << " t=" << mpCurrentKeyFrame->mTimeStamp
                                         << " dist=" << dist
                                         << " mTinit=" << mTinit
                                         << " smallCount=" << nSmallMotionCount
                                         << endl;
                                }
                                nSmallMotionCount = 0;
                            }
                        }

                                                // --------------------
                        // Pipe / tunnel radius constraint for BA (monocular only, inertial/non-inertial)
                        // Pre-BA: fit cross-section circle -> r_est (UI only).
                        // Post-BA: refit at the SAME slice plane -> r_ba (used for drawing).
                        // Before enabling constraint we gate the pre-BA fit by:
                        //   1) axis similarity to last accepted axis (cos>=0.90)
                        //   2) radius within [0.9, 1.1]*r_ref
                        //   3) angular coverage: max gap <= 315 deg (covered arc > 45 deg)
                        // --------------------
                        bool bPipeConstraintEnabled = false;
                        bool bPipeHasContext = false;
                        PipeOverlayState pipeOst;
                        Eigen::Vector3f pipeSliceRefPre = Eigen::Vector3f::Zero();
                        std::vector<KeyFrame*> pipeLocalKFs;
                        Eigen::Vector3f pipeAxisUnit = Eigen::Vector3f::Zero();

                        if(mbMonocular && mbInertial && IsPipeRadiusBAEnabledByEnv())
                        {
                            Map* pMapPipe = mpCurrentKeyFrame->GetMap();
                            PipeScaleState &pst = GetPipeState(pMapPipe);

                            // Local KFs: current + top covisible
                            pipeLocalKFs.reserve(kPipeAxisKFCount+1);
                            pipeLocalKFs.push_back(mpCurrentKeyFrame);
                            const std::vector<KeyFrame*> cov = mpCurrentKeyFrame->GetVectorCovisibleKeyFrames();
                            for(size_t i=0; i<cov.size() && int(pipeLocalKFs.size())<kPipeAxisKFCount+1; ++i)
                                pipeLocalKFs.push_back(cov[i]);

                            // Fit axis direction
                            if(FitAxisFromLocalMapPointsCylinderDir(pipeLocalKFs, pipeAxisUnit) || FitAxisFromKeyFrameCentersPCA(pipeLocalKFs, pipeAxisUnit))
                            {
                                pipeSliceRefPre = mpCurrentKeyFrame->GetCameraCenter();
                                PipeSection sec_pre = EstimateSectionCircleAtSlice(pipeSliceRefPre, pipeLocalKFs, pipeAxisUnit);

                                // Prepare overlay (pre-BA)
                                PipeOverlayState ost;
                                ost.kf_id = mpCurrentKeyFrame->mnId;
                                ost.a_unit = pipeAxisUnit;
                                ost.slice_ref = pipeSliceRefPre;
                                ost.u = sec_pre.u;
                                ost.v = sec_pre.v;
                                ost.circle_center = sec_pre.circle_center_w;
                                ost.r_ref = pst.r_ref;
                                ost.r_est = sec_pre.r_est;
                                ost.r_ba = 0.f;
                                ost.circle_center_ba = Eigen::Vector3f::Zero();
                                ost.s_applied = 1.f;
                                ost.slice_points = sec_pre.n;
                                ost.fit_rmse = sec_pre.fit_rmse;
                                ost.slice_points_ba = 0;
                                ost.fit_rmse_ba = 0.f;

                                // Initialize reference radius (require consecutive stable fits)
                                if(sec_pre.valid && !pst.initialized)
                                {
                                    if(sec_pre.n >= kPipeMinSectionPtsInit && std::isfinite(sec_pre.r_est) && sec_pre.r_est > 1e-6f)
                                    {
                                        bool ok = true;
                                        if(pst.init_count > 0)
                                        {
                                            const float rprev = pst.init_r_prev;
                                            if(rprev > 1e-6f)
                                            {
                                                const float rel = std::fabs(sec_pre.r_est - rprev) / rprev;
                                                if(rel > kPipeInitRadiusRelTol) ok = false;
                                            }
                                            else ok = false;

                                            const float c = std::fabs(pipeAxisUnit.dot(pst.init_axis_prev));
                                            if(c < kPipeInitAxisCosTol) ok = false;
                                        }

                                        if(ok) pst.init_count++;
                                        else pst.init_count = 1;

                                        pst.init_r_prev = sec_pre.r_est;
                                        pst.init_axis_prev = pipeAxisUnit;

                                        if(kPipeDebugLogs)
                                            std::cout << "[PipeScale] init-cand: KF=" << mpCurrentKeyFrame->mnId
                                                      << " r=" << sec_pre.r_est
                                                      << " pts=" << sec_pre.n
                                                      << " rmse=" << sec_pre.fit_rmse
                                                      << " streak=" << pst.init_count
                                                      << std::endl;

                                        if(pst.init_count >= kPipeInitConsecutive)
                                        {
                                            pst.initialized = true;
                                            pst.r_ref = sec_pre.r_est;
                                            pst.r_last_good = sec_pre.r_est;
                                            pst.has_last_good_axis = true;
                                            pst.last_good_axis = pipeAxisUnit;
                                            pst.init_count = 0;

                                            if(kPipeDebugLogs)
                                                std::cout << "[PipeScale] init: KF=" << mpCurrentKeyFrame->mnId
                                                          << " r_ref=" << pst.r_ref
                                                          << " pts=" << sec_pre.n
                                                          << " rmse=" << sec_pre.fit_rmse
                                                          << std::endl;
                                        }
                                    }
                                }

                                // Gate for enabling constraint
                                // Gate for enabling constraint
                                float axisCos = 0.f;
                                float maxGapDeg = 360.f;
                                bool gate = false;

                                // 这三个原来在 if 里面是 const bool，现在提到外面，方便日志输出
                                bool passAxis = false;
                                bool passR = false;
                                bool passCov = false;
                                // GatE条件参数
                                if(sec_pre.valid && pst.initialized)
                                {
                                    const Eigen::Vector3f a_ref = (pst.has_last_good_axis ? pst.last_good_axis : pipeAxisUnit);
                                    axisCos = std::fabs(pipeAxisUnit.dot(a_ref));
                                    passAxis = (axisCos >= 0.50f);

                                    passR = (sec_pre.r_est >= 0.90f*pst.r_ref) && (sec_pre.r_est <= 1.10f*pst.r_ref);

                                    maxGapDeg = ComputeMaxGapDegFromMps(sec_pre.mps, sec_pre.circle_center_w, pipeAxisUnit, sec_pre.u, sec_pre.v);
                                    passCov = (maxGapDeg <= 180.0f);

                                    gate = passAxis && passR && passCov;
                                }

                                const bool cycle_dbg = ORB_SLAM3::cycle::DebugEnabled();

                                // ---- 在这里加一行“总览日志”（不管过不过都打印一次） ----
                                if(cycle_dbg)
                                {
                                std::cout << "[PipeGate] KF=" << mpCurrentKeyFrame->mnId
                                        << " secValid=" << (sec_pre.valid ? 1 : 0)
                                        << " refInit=" << (pst.initialized ? 1 : 0)
                                        << " n_pre=" << sec_pre.n
                                        << " rmse=" << sec_pre.fit_rmse
                                        << " r_ref=" << pst.r_ref
                                        << " r_pre=" << sec_pre.r_est
                                        << " axisCos=" << axisCos << " passAxis=" << (passAxis?1:0)
                                        << " maxGapDeg=" << maxGapDeg << " passCov=" << (passCov?1:0)
                                        << " passR=" << (passR?1:0)
                                        << " gate=" << (gate?1:0)
                                        << std::endl;
                                }


                                // Push pre-BA overlay (r_est only)
                                if(sec_pre.valid)
                                {
                                    PipeOverlayBuffer::Instance().Set(ost);
                                    pipeOst = ost;
                                    bPipeHasContext = true;
                                }
                                else
                                {
                                    PipeOverlayBuffer::Instance().Invalidate();
                                }

                                if(gate && !sec_pre.mps.empty())
                                {
                                    const float sigma = 0.02f * pst.r_ref;

                                    if(cycle_dbg)
                                    {
                                    std::cout << "[Pipe] enable constraint"
                                            << " KF=" << mpCurrentKeyFrame->mnId
                                            << " sigma=" << sigma
                                            << " pts=" << sec_pre.mps.size()
                                            << std::endl;
                                    }

                                    ORB_SLAM3::SetPipeBAConstraint(sec_pre.circle_center_w, pipeAxisUnit, pst.r_ref, sec_pre.mps, sigma);
                                    bPipeConstraintEnabled = true;

                                    pst.has_last_good_axis = true;
                                    pst.last_good_axis = pipeAxisUnit;
                                    pst.r_last_good = sec_pre.r_est;
                                }
                                else
                                {
                                    if(cycle_dbg)
                                    {
                                    std::cout << "[Pipe] DISABLE constraint"
                                            << " KF=" << mpCurrentKeyFrame->mnId
                                            << " gate=" << (gate?1:0)
                                            << " mpsEmpty=" << (sec_pre.mps.empty()?1:0)
                                            << std::endl;
                                    }
                                }

                                if(cycle_dbg)
                                {
                                // Minimal log (pre-BA)
                                static std::ofstream ofsAxis;
                                static bool axisFileInited = false;
                                if(!axisFileInited)
                                {
                                    ofsAxis.open(ORB_SLAM3::cycle::PipeAxisKFCsvPath().c_str(), std::ios::out);
                                    ofsAxis << "kf_id,ax,ay,az,r_ref,r_pre,rmse_pre,n_pre,axis_cos,max_gap_deg,gate,ref_inited\n";
                                    axisFileInited = true;
                                }
                                ofsAxis << mpCurrentKeyFrame->mnId << ","
                                        << pipeAxisUnit.x() << "," << pipeAxisUnit.y() << "," << pipeAxisUnit.z() << ","
                                        << pst.r_ref << "," << sec_pre.r_est << ","
                                        << sec_pre.fit_rmse << "," << sec_pre.n << ","
                                        << axisCos << "," << maxGapDeg << ","
                                        << (gate ? 1 : 0) << "," << (pst.initialized ? 1 : 0) << "\n";
                                }
}
                        }
                        bool bLarge = ((mpTracker->GetMatchesInliers()>75)&&mbMonocular)||((mpTracker->GetMatchesInliers()>100)&&!mbMonocular);
                        Optimizer::LocalInertialBA(mpCurrentKeyFrame, &mbAbortBA, mpCurrentKeyFrame->GetMap(),num_FixedKF_BA,num_OptKF_BA,num_MPs_BA,num_edges_BA, bLarge, !mpCurrentKeyFrame->GetMap()->GetIniertialBA2());
                        if(bPipeConstraintEnabled) ORB_SLAM3::ClearPipeBAConstraint();

                        // Post-BA refit at the same slice plane (for drawing)
                        if(bPipeHasContext)
                        {
                            PipeSection sec_ba = EstimateSectionCircleAtSlice(pipeSliceRefPre, pipeLocalKFs, pipeAxisUnit);
                            if(sec_ba.valid)
                            {
                                pipeOst.r_ba = sec_ba.r_est;
                                pipeOst.circle_center_ba = sec_ba.circle_center_w;
                                pipeOst.slice_points_ba = sec_ba.n;
                                pipeOst.fit_rmse_ba = sec_ba.fit_rmse;

                                // Use BA-post circle for drawing
                                pipeOst.u = sec_ba.u;
                                pipeOst.v = sec_ba.v;
                                pipeOst.circle_center = sec_ba.circle_center_w;
                                pipeOst.slice_points = sec_ba.n;
                                pipeOst.fit_rmse = sec_ba.fit_rmse;

                                PipeOverlayBuffer::Instance().Set(pipeOst);
                            }
                            else
                            {
                                // Keep pre-BA overlay (r_ba stays 0), so UI still shows r_est
                                PipeOverlayBuffer::Instance().Set(pipeOst);
                            }
                        }


                        b_doneLBA = true;
                    }
                    else
                    {
                        
                                                // --------------------
                        // Pipe / tunnel radius constraint for BA (monocular only, non-inertial)
                        // Pre-BA: fit cross-section circle -> r_est (UI only).
                        // Post-BA: refit at the SAME slice plane -> r_ba (used for drawing).
                        // Before enabling constraint we gate the pre-BA fit by:
                        //   1) axis similarity to last accepted axis (cos>=0.90)
                        //   2) radius within [0.9, 1.1]*r_ref
                        //   3) angular coverage: max gap <= 315 deg (covered arc > 45 deg)
                        // --------------------
                        bool bPipeConstraintEnabled = false;
                        bool bPipeHasContext = false;
                        PipeOverlayState pipeOst;
                        Eigen::Vector3f pipeSliceRefPre = Eigen::Vector3f::Zero();
                        std::vector<KeyFrame*> pipeLocalKFs;
                        Eigen::Vector3f pipeAxisUnit = Eigen::Vector3f::Zero();

                        if(mbMonocular && !mbInertial && IsPipeRadiusBAEnabledByEnv())
                        {
                            Map* pMapPipe = mpCurrentKeyFrame->GetMap();
                            PipeScaleState &pst = GetPipeState(pMapPipe);

                            // Local KFs: current + top covisible
                            pipeLocalKFs.reserve(kPipeAxisKFCount+1);
                            pipeLocalKFs.push_back(mpCurrentKeyFrame);
                            const std::vector<KeyFrame*> cov = mpCurrentKeyFrame->GetVectorCovisibleKeyFrames();
                            for(size_t i=0; i<cov.size() && int(pipeLocalKFs.size())<kPipeAxisKFCount+1; ++i)
                                pipeLocalKFs.push_back(cov[i]);

                            // Fit axis direction
                            if(FitAxisFromLocalMapPointsCylinderDir(pipeLocalKFs, pipeAxisUnit) || FitAxisFromKeyFrameCentersPCA(pipeLocalKFs, pipeAxisUnit))
                            {
                                pipeSliceRefPre = mpCurrentKeyFrame->GetCameraCenter();
                                PipeSection sec_pre = EstimateSectionCircleAtSlice(pipeSliceRefPre, pipeLocalKFs, pipeAxisUnit);

                                // Prepare overlay (pre-BA)
                                PipeOverlayState ost;
                                ost.kf_id = mpCurrentKeyFrame->mnId;
                                ost.a_unit = pipeAxisUnit;
                                ost.slice_ref = pipeSliceRefPre;
                                ost.u = sec_pre.u;
                                ost.v = sec_pre.v;
                                ost.circle_center = sec_pre.circle_center_w;
                                ost.r_ref = pst.r_ref;
                                ost.r_est = sec_pre.r_est;
                                ost.r_ba = 0.f;
                                ost.circle_center_ba = Eigen::Vector3f::Zero();
                                ost.s_applied = 1.f;
                                ost.slice_points = sec_pre.n;
                                ost.fit_rmse = sec_pre.fit_rmse;
                                ost.slice_points_ba = 0;
                                ost.fit_rmse_ba = 0.f;

                                // Initialize reference radius (require consecutive stable fits)
                                if(sec_pre.valid && !pst.initialized)
                                {
                                    if(sec_pre.n >= kPipeMinSectionPtsInit && std::isfinite(sec_pre.r_est) && sec_pre.r_est > 1e-6f)
                                    {
                                        bool ok = true;
                                        if(pst.init_count > 0)
                                        {
                                            const float rprev = pst.init_r_prev;
                                            if(rprev > 1e-6f)
                                            {
                                                const float rel = std::fabs(sec_pre.r_est - rprev) / rprev;
                                                if(rel > kPipeInitRadiusRelTol) ok = false;
                                            }
                                            else ok = false;

                                            const float c = std::fabs(pipeAxisUnit.dot(pst.init_axis_prev));
                                            if(c < kPipeInitAxisCosTol) ok = false;
                                        }

                                        if(ok) pst.init_count++;
                                        else pst.init_count = 1;

                                        pst.init_r_prev = sec_pre.r_est;
                                        pst.init_axis_prev = pipeAxisUnit;

                                        if(kPipeDebugLogs)
                                            std::cout << "[PipeScale] init-cand: KF=" << mpCurrentKeyFrame->mnId
                                                      << " r=" << sec_pre.r_est
                                                      << " pts=" << sec_pre.n
                                                      << " rmse=" << sec_pre.fit_rmse
                                                      << " streak=" << pst.init_count
                                                      << std::endl;

                                        if(pst.init_count >= kPipeInitConsecutive)
                                        {
                                            pst.initialized = true;
                                            pst.r_ref = sec_pre.r_est;
                                            pst.r_last_good = sec_pre.r_est;
                                            pst.has_last_good_axis = true;
                                            pst.last_good_axis = pipeAxisUnit;
                                            pst.init_count = 0;

                                            if(kPipeDebugLogs)
                                                std::cout << "[PipeScale] init: KF=" << mpCurrentKeyFrame->mnId
                                                          << " r_ref=" << pst.r_ref
                                                          << " pts=" << sec_pre.n
                                                          << " rmse=" << sec_pre.fit_rmse
                                                          << std::endl;
                                        }
                                    }
                                }

                                // Gate for enabling constraint
                                // Gate for enabling constraint
                                float axisCos = 0.f;
                                float maxGapDeg = 360.f;
                                bool gate = false;

                                // 这三个原来在 if 里面是 const bool，现在提到外面，方便日志输出
                                bool passAxis = false;
                                bool passR = false;
                                bool passCov = false;
                                // GatE条件参数
                                if(sec_pre.valid && pst.initialized)
                                {
                                    const Eigen::Vector3f a_ref = (pst.has_last_good_axis ? pst.last_good_axis : pipeAxisUnit);
                                    axisCos = std::fabs(pipeAxisUnit.dot(a_ref));
                                    passAxis = (axisCos >= 0.50f);

                                    passR = (sec_pre.r_est >= 0.90f*pst.r_ref) && (sec_pre.r_est <= 1.10f*pst.r_ref);

                                    maxGapDeg = ComputeMaxGapDegFromMps(sec_pre.mps, sec_pre.circle_center_w, pipeAxisUnit, sec_pre.u, sec_pre.v);
                                    passCov = (maxGapDeg <= 180.0f);

                                    gate = passAxis && passR && passCov;
                                }

                                const bool cycle_dbg = ORB_SLAM3::cycle::DebugEnabled();

                                // ---- 在这里加一行“总览日志”（不管过不过都打印一次） ----
                                if(cycle_dbg)
                                {
                                std::cout << "[PipeGate] KF=" << mpCurrentKeyFrame->mnId
                                        << " secValid=" << (sec_pre.valid ? 1 : 0)
                                        << " refInit=" << (pst.initialized ? 1 : 0)
                                        << " n_pre=" << sec_pre.n
                                        << " rmse=" << sec_pre.fit_rmse
                                        << " r_ref=" << pst.r_ref
                                        << " r_pre=" << sec_pre.r_est
                                        << " axisCos=" << axisCos << " passAxis=" << (passAxis?1:0)
                                        << " maxGapDeg=" << maxGapDeg << " passCov=" << (passCov?1:0)
                                        << " passR=" << (passR?1:0)
                                        << " gate=" << (gate?1:0)
                                        << std::endl;
                                }


                                // Push pre-BA overlay (r_est only)
                                if(sec_pre.valid)
                                {
                                    PipeOverlayBuffer::Instance().Set(ost);
                                    pipeOst = ost;
                                    bPipeHasContext = true;
                                }
                                else
                                {
                                    PipeOverlayBuffer::Instance().Invalidate();
                                }

                                if(gate && !sec_pre.mps.empty())
                                {
                                    const float sigma = 0.02f * pst.r_ref;

                                    if(cycle_dbg)
                                    {
                                    std::cout << "[Pipe] enable constraint"
                                            << " KF=" << mpCurrentKeyFrame->mnId
                                            << " sigma=" << sigma
                                            << " pts=" << sec_pre.mps.size()
                                            << std::endl;
                                    }

                                    ORB_SLAM3::SetPipeBAConstraint(sec_pre.circle_center_w, pipeAxisUnit, pst.r_ref, sec_pre.mps, sigma);
                                    bPipeConstraintEnabled = true;

                                    pst.has_last_good_axis = true;
                                    pst.last_good_axis = pipeAxisUnit;
                                    pst.r_last_good = sec_pre.r_est;
                                }
                                else
                                {
                                    if(cycle_dbg)
                                    {
                                    std::cout << "[Pipe] DISABLE constraint"
                                            << " KF=" << mpCurrentKeyFrame->mnId
                                            << " gate=" << (gate?1:0)
                                            << " mpsEmpty=" << (sec_pre.mps.empty()?1:0)
                                            << std::endl;
                                    }
                                }

                                if(cycle_dbg)
                                {
                                // Minimal log (pre-BA)
                                static std::ofstream ofsAxis;
                                static bool axisFileInited = false;
                                if(!axisFileInited)
                                {
                                    ofsAxis.open(ORB_SLAM3::cycle::PipeAxisKFCsvPath().c_str(), std::ios::out);
                                    ofsAxis << "kf_id,ax,ay,az,r_ref,r_pre,rmse_pre,n_pre,axis_cos,max_gap_deg,gate,ref_inited\n";
                                    axisFileInited = true;
                                }
                                ofsAxis << mpCurrentKeyFrame->mnId << ","
                                        << pipeAxisUnit.x() << "," << pipeAxisUnit.y() << "," << pipeAxisUnit.z() << ","
                                        << pst.r_ref << "," << sec_pre.r_est << ","
                                        << sec_pre.fit_rmse << "," << sec_pre.n << ","
                                        << axisCos << "," << maxGapDeg << ","
                                        << (gate ? 1 : 0) << "," << (pst.initialized ? 1 : 0) << "\n";
                                }
}
                        }
                        Optimizer::LocalBundleAdjustment(mpCurrentKeyFrame,&mbAbortBA, mpCurrentKeyFrame->GetMap(),num_FixedKF_BA,num_OptKF_BA,num_MPs_BA,num_edges_BA);
                        if(bPipeConstraintEnabled) ORB_SLAM3::ClearPipeBAConstraint();

                        // Post-BA refit at the same slice plane (for drawing)
                        if(bPipeHasContext)
                        {
                            PipeSection sec_ba = EstimateSectionCircleAtSlice(pipeSliceRefPre, pipeLocalKFs, pipeAxisUnit);
                            if(sec_ba.valid)
                            {
                                pipeOst.r_ba = sec_ba.r_est;
                                pipeOst.circle_center_ba = sec_ba.circle_center_w;
                                pipeOst.slice_points_ba = sec_ba.n;
                                pipeOst.fit_rmse_ba = sec_ba.fit_rmse;

                                // Use BA-post circle for drawing
                                pipeOst.u = sec_ba.u;
                                pipeOst.v = sec_ba.v;
                                pipeOst.circle_center = sec_ba.circle_center_w;
                                pipeOst.slice_points = sec_ba.n;
                                pipeOst.fit_rmse = sec_ba.fit_rmse;

                                PipeOverlayBuffer::Instance().Set(pipeOst);
                            }
                            else
                            {
                                // Keep pre-BA overlay (r_ba stays 0), so UI still shows r_est
                                PipeOverlayBuffer::Instance().Set(pipeOst);
                            }
                        }


                        b_doneLBA = true;
                    }

                }
#ifdef REGISTER_TIMES
                std::chrono::steady_clock::time_point time_EndLBA = std::chrono::steady_clock::now();

                if(b_doneLBA)
                {
                    timeLBA_ms = std::chrono::duration_cast<std::chrono::duration<double,std::milli> >(time_EndLBA - time_EndMPCreation).count();
                    vdLBA_ms.push_back(timeLBA_ms);

                    nLBA_exec += 1;
                    if(mbAbortBA)
                    {
                        nLBA_abort += 1;
                    }
                    vnLBA_edges.push_back(num_edges_BA);
                    vnLBA_KFopt.push_back(num_OptKF_BA);
                    vnLBA_KFfixed.push_back(num_FixedKF_BA);
                    vnLBA_MPs.push_back(num_MPs_BA);
                }

#endif

                // Initialize IMU here
                if(!mpCurrentKeyFrame->GetMap()->isImuInitialized() && mbInertial)
                {
                    if (mbMonocular)
                        InitializeIMU(1e2, 1e10, true);
                    else
                        InitializeIMU(1e2, 1e5, true);
                }

                // Check redundant local Keyframes
                KeyFrameCulling();

#ifdef REGISTER_TIMES
                std::chrono::steady_clock::time_point time_EndKFCulling = std::chrono::steady_clock::now();

                timeKFCulling_ms = std::chrono::duration_cast<std::chrono::duration<double,std::milli> >(time_EndKFCulling - time_EndLBA).count();
                vdKFCulling_ms.push_back(timeKFCulling_ms);
#endif

                if ((mTinit<50.0f) && mbInertial)
                {
                    if(mpCurrentKeyFrame->GetMap()->isImuInitialized() && mpTracker->mState==Tracking::OK) // Enter here everytime local-mapping is called
                    {
                        if(!mpCurrentKeyFrame->GetMap()->GetIniertialBA1()){
                            if (mTinit>5.0f)
                            {
                                cout << "start VIBA 1" << endl;
                                mpCurrentKeyFrame->GetMap()->SetIniertialBA1();
                                if (mbMonocular)
                                    InitializeIMU(1.f, 1e5, true);
                                else
                                    InitializeIMU(1.f, 1e5, true);

                                cout << "end VIBA 1" << endl;
                            }
                        }
                        else if(!mpCurrentKeyFrame->GetMap()->GetIniertialBA2()){
                            if (mTinit>15.0f){
                                cout << "start VIBA 2" << endl;
                                mpCurrentKeyFrame->GetMap()->SetIniertialBA2();
                                if (mbMonocular)
                                    InitializeIMU(0.f, 0.f, true);
                                else
                                    InitializeIMU(0.f, 0.f, true);

                                cout << "end VIBA 2" << endl;
                            }
                        }

                        // scale refinement
                        if (((mpAtlas->KeyFramesInMap())<=200) &&
                                ((mTinit>25.0f && mTinit<25.5f)||
                                (mTinit>35.0f && mTinit<35.5f)||
                                (mTinit>45.0f && mTinit<45.5f)||
                                (mTinit>55.0f && mTinit<55.5f)||
                                (mTinit>65.0f && mTinit<65.5f)||
                                (mTinit>75.0f && mTinit<75.5f))){
                            if (mbMonocular)
                                ScaleRefinement();
                        }
                    }
                }
            }

#ifdef REGISTER_TIMES
            vdLBASync_ms.push_back(timeKFCulling_ms);
            vdKFCullingSync_ms.push_back(timeKFCulling_ms);
#endif

            mpLoopCloser->InsertKeyFrame(mpCurrentKeyFrame);

#ifdef REGISTER_TIMES
            std::chrono::steady_clock::time_point time_EndLocalMap = std::chrono::steady_clock::now();

            double timeLocalMap = std::chrono::duration_cast<std::chrono::duration<double,std::milli> >(time_EndLocalMap - time_StartProcessKF).count();
            vdLMTotal_ms.push_back(timeLocalMap);
#endif
        }
        else if(Stop() && !mbBadImu)
        {
            // Safe area to stop
            while(isStopped() && !CheckFinish())
            {
                usleep(3000);
            }
            if(CheckFinish())
                break;
        }

        ResetIfRequested();

        // Tracking will see that Local Mapping is busy
        SetAcceptKeyFrames(true);

        if(CheckFinish())
            break;

        usleep(3000);
    }

    SetFinish();
}

void LocalMapping::InsertKeyFrame(KeyFrame *pKF)
{
    unique_lock<mutex> lock(mMutexNewKFs);
    mlNewKeyFrames.push_back(pKF);
    mbAbortBA=true;
}


bool LocalMapping::CheckNewKeyFrames()
{
    unique_lock<mutex> lock(mMutexNewKFs);
    return(!mlNewKeyFrames.empty());
}

void LocalMapping::ProcessNewKeyFrame()
{
    {
        unique_lock<mutex> lock(mMutexNewKFs);
        mpCurrentKeyFrame = mlNewKeyFrames.front();
        mlNewKeyFrames.pop_front();
    }

    // Compute Bags of Words structures
    mpCurrentKeyFrame->ComputeBoW();

    // Associate MapPoints to the new keyframe and update normal and descriptor
    const vector<MapPoint*> vpMapPointMatches = mpCurrentKeyFrame->GetMapPointMatches();

    for(size_t i=0; i<vpMapPointMatches.size(); i++)
    {
        MapPoint* pMP = vpMapPointMatches[i];
        if(pMP)
        {
            if(!pMP->isBad())
            {
                if(!pMP->IsInKeyFrame(mpCurrentKeyFrame))
                {
                    pMP->AddObservation(mpCurrentKeyFrame, i);
                    pMP->UpdateNormalAndDepth();
                    pMP->ComputeDistinctiveDescriptors();
                }
                else // this can only happen for new stereo points inserted by the Tracking
                {
                    mlpRecentAddedMapPoints.push_back(pMP);
                }
            }
        }
    }

    // Update links in the Covisibility Graph
    mpCurrentKeyFrame->UpdateConnections();

    // Insert Keyframe in Map
    mpAtlas->AddKeyFrame(mpCurrentKeyFrame);
}

void LocalMapping::EmptyQueue()
{
    while(CheckNewKeyFrames())
        ProcessNewKeyFrame();
}

void LocalMapping::MapPointCulling()
{
    // Check Recent Added MapPoints
    list<MapPoint*>::iterator lit = mlpRecentAddedMapPoints.begin();
    const unsigned long int nCurrentKFid = mpCurrentKeyFrame->mnId;

    int nThObs;
    if(mbMonocular)
        nThObs = 2;
    else
        nThObs = 3;
    const int cnThObs = nThObs;

    int borrar = mlpRecentAddedMapPoints.size();

    while(lit!=mlpRecentAddedMapPoints.end())
    {
        MapPoint* pMP = *lit;

        if(pMP->isBad())
            lit = mlpRecentAddedMapPoints.erase(lit);
        else if(pMP->GetFoundRatio()<0.25f)
        {
            pMP->SetBadFlag();
            lit = mlpRecentAddedMapPoints.erase(lit);
        }
        else if(((int)nCurrentKFid-(int)pMP->mnFirstKFid)>=2 && pMP->Observations()<=cnThObs)
        {
            pMP->SetBadFlag();
            lit = mlpRecentAddedMapPoints.erase(lit);
        }
        else if(((int)nCurrentKFid-(int)pMP->mnFirstKFid)>=3)
            lit = mlpRecentAddedMapPoints.erase(lit);
        else
        {
            lit++;
            borrar--;
        }
    }
}


void LocalMapping::CreateNewMapPoints()
{
    // Retrieve neighbor keyframes in covisibility graph
    int nn = 10;
    // For stereo inertial case
    if(mbMonocular)
        nn=30;
    vector<KeyFrame*> vpNeighKFs = mpCurrentKeyFrame->GetBestCovisibilityKeyFrames(nn);

    if (mbInertial)
    {
        KeyFrame* pKF = mpCurrentKeyFrame;
        int count=0;
        while((vpNeighKFs.size()<=nn)&&(pKF->mPrevKF)&&(count++<nn))
        {
            vector<KeyFrame*>::iterator it = std::find(vpNeighKFs.begin(), vpNeighKFs.end(), pKF->mPrevKF);
            if(it==vpNeighKFs.end())
                vpNeighKFs.push_back(pKF->mPrevKF);
            pKF = pKF->mPrevKF;
        }
    }

    float th = 0.6f;

    ORBmatcher matcher(th,false);

    Sophus::SE3<float> sophTcw1 = mpCurrentKeyFrame->GetPose();
    Eigen::Matrix<float,3,4> eigTcw1 = sophTcw1.matrix3x4();
    Eigen::Matrix<float,3,3> Rcw1 = eigTcw1.block<3,3>(0,0);
    Eigen::Matrix<float,3,3> Rwc1 = Rcw1.transpose();
    Eigen::Vector3f tcw1 = sophTcw1.translation();
    Eigen::Vector3f Ow1 = mpCurrentKeyFrame->GetCameraCenter();

    const float &fx1 = mpCurrentKeyFrame->fx;
    const float &fy1 = mpCurrentKeyFrame->fy;
    const float &cx1 = mpCurrentKeyFrame->cx;
    const float &cy1 = mpCurrentKeyFrame->cy;
    const float &invfx1 = mpCurrentKeyFrame->invfx;
    const float &invfy1 = mpCurrentKeyFrame->invfy;

    const float ratioFactor = 1.5f*mpCurrentKeyFrame->mfScaleFactor;
    int countStereo = 0;
    int countStereoGoodProj = 0;
    int countStereoAttempt = 0;
    int totalStereoPts = 0;
    // Search matches with epipolar restriction and triangulate
    for(size_t i=0; i<vpNeighKFs.size(); i++)
    {
        if(i>0 && CheckNewKeyFrames())
            return;

        KeyFrame* pKF2 = vpNeighKFs[i];

        GeometricCamera* pCamera1 = mpCurrentKeyFrame->mpCamera, *pCamera2 = pKF2->mpCamera;

        // Check first that baseline is not too short
        Eigen::Vector3f Ow2 = pKF2->GetCameraCenter();
        Eigen::Vector3f vBaseline = Ow2-Ow1;
        const float baseline = vBaseline.norm();

        if(!mbMonocular)
        {
            if(baseline<pKF2->mb)
                continue;
        }
        else
        {
            const bool isEquirectCam = (mpCurrentKeyFrame->mpCamera && 
                mpCurrentKeyFrame->mpCamera->GetType() == GeometricCamera::CAM_EQUIRECTANGULAR);
            
            if(isEquirectCam)
            {
                // Equirectangular: use very small minimum baseline
                // Rely on reprojection error and parallax checks for quality control
                const float minBaseline = 0.001f;  // 1mm minimum
                if(baseline < minBaseline)
                    continue;
            }
            else
            {
                const float medianDepthKF2 = pKF2->ComputeSceneMedianDepth(2);
                if(medianDepthKF2 <= 0)
                    continue;
                const float ratioBaselineDepth = baseline/medianDepthKF2;
                if(ratioBaselineDepth < 0.01f)
                    continue;
            }
        }

        // Search matches that fullfil epipolar constraint
        vector<pair<size_t,size_t> > vMatchedIndices;
        bool bCoarse = mbInertial && mpTracker->mState==Tracking::RECENTLY_LOST && mpCurrentKeyFrame->GetMap()->GetIniertialBA2();

        matcher.SearchForTriangulation(mpCurrentKeyFrame,pKF2,vMatchedIndices,false,bCoarse);

        Sophus::SE3<float> sophTcw2 = pKF2->GetPose();
        Eigen::Matrix<float,3,4> eigTcw2 = sophTcw2.matrix3x4();
        Eigen::Matrix<float,3,3> Rcw2 = eigTcw2.block<3,3>(0,0);
        Eigen::Matrix<float,3,3> Rwc2 = Rcw2.transpose();
        Eigen::Vector3f tcw2 = sophTcw2.translation();

        const float &fx2 = pKF2->fx;
        const float &fy2 = pKF2->fy;
        const float &cx2 = pKF2->cx;
        const float &cy2 = pKF2->cy;
        const float &invfx2 = pKF2->invfx;
        const float &invfy2 = pKF2->invfy;

        // Triangulate each match
        const int nmatches = vMatchedIndices.size();
        for(int ikp=0; ikp<nmatches; ikp++)
        {
            const int &idx1 = vMatchedIndices[ikp].first;
            const int &idx2 = vMatchedIndices[ikp].second;

            const cv::KeyPoint &kp1 = (mpCurrentKeyFrame -> NLeft == -1) ? mpCurrentKeyFrame->mvKeysUn[idx1]
                                                                         : (idx1 < mpCurrentKeyFrame -> NLeft) ? mpCurrentKeyFrame -> mvKeys[idx1]
                                                                                                               : mpCurrentKeyFrame -> mvKeysRight[idx1 - mpCurrentKeyFrame -> NLeft];
            const float kp1_ur=mpCurrentKeyFrame->mvuRight[idx1];
            bool bStereo1 = (!mpCurrentKeyFrame->mpCamera2 && kp1_ur>=0);
            const bool bRight1 = (mpCurrentKeyFrame -> NLeft == -1 || idx1 < mpCurrentKeyFrame -> NLeft) ? false
                                                                                                         : true;

            const cv::KeyPoint &kp2 = (pKF2 -> NLeft == -1) ? pKF2->mvKeysUn[idx2]
                                                            : (idx2 < pKF2 -> NLeft) ? pKF2 -> mvKeys[idx2]
                                                                                     : pKF2 -> mvKeysRight[idx2 - pKF2 -> NLeft];

            const float kp2_ur = pKF2->mvuRight[idx2];
            bool bStereo2 = (!pKF2->mpCamera2 && kp2_ur>=0);
            const bool bRight2 = (pKF2 -> NLeft == -1 || idx2 < pKF2 -> NLeft) ? false
                                                                               : true;

            if(mpCurrentKeyFrame->mpCamera2 && pKF2->mpCamera2){
                if(bRight1 && bRight2){
                    sophTcw1 = mpCurrentKeyFrame->GetRightPose();
                    Ow1 = mpCurrentKeyFrame->GetRightCameraCenter();

                    sophTcw2 = pKF2->GetRightPose();
                    Ow2 = pKF2->GetRightCameraCenter();

                    pCamera1 = mpCurrentKeyFrame->mpCamera2;
                    pCamera2 = pKF2->mpCamera2;
                }
                else if(bRight1 && !bRight2){
                    sophTcw1 = mpCurrentKeyFrame->GetRightPose();
                    Ow1 = mpCurrentKeyFrame->GetRightCameraCenter();

                    sophTcw2 = pKF2->GetPose();
                    Ow2 = pKF2->GetCameraCenter();

                    pCamera1 = mpCurrentKeyFrame->mpCamera2;
                    pCamera2 = pKF2->mpCamera;
                }
                else if(!bRight1 && bRight2){
                    sophTcw1 = mpCurrentKeyFrame->GetPose();
                    Ow1 = mpCurrentKeyFrame->GetCameraCenter();

                    sophTcw2 = pKF2->GetRightPose();
                    Ow2 = pKF2->GetRightCameraCenter();

                    pCamera1 = mpCurrentKeyFrame->mpCamera;
                    pCamera2 = pKF2->mpCamera2;
                }
                else{
                    sophTcw1 = mpCurrentKeyFrame->GetPose();
                    Ow1 = mpCurrentKeyFrame->GetCameraCenter();

                    sophTcw2 = pKF2->GetPose();
                    Ow2 = pKF2->GetCameraCenter();

                    pCamera1 = mpCurrentKeyFrame->mpCamera;
                    pCamera2 = pKF2->mpCamera;
                }
                eigTcw1 = sophTcw1.matrix3x4();
                Rcw1 = eigTcw1.block<3,3>(0,0);
                Rwc1 = Rcw1.transpose();
                tcw1 = sophTcw1.translation();

                eigTcw2 = sophTcw2.matrix3x4();
                Rcw2 = eigTcw2.block<3,3>(0,0);
                Rwc2 = Rcw2.transpose();
                tcw2 = sophTcw2.translation();
            }

            // Check parallax between rays
            Eigen::Vector3f xn1 = pCamera1->unprojectEig(kp1.pt);
            Eigen::Vector3f xn2 = pCamera2->unprojectEig(kp2.pt);

            Eigen::Vector3f ray1 = Rwc1 * xn1;
            Eigen::Vector3f ray2 = Rwc2 * xn2;
            const float cosParallaxRays = ray1.dot(ray2)/(ray1.norm() * ray2.norm());

            float cosParallaxStereo = cosParallaxRays+1;
            float cosParallaxStereo1 = cosParallaxStereo;
            float cosParallaxStereo2 = cosParallaxStereo;

            if(bStereo1)
                cosParallaxStereo1 = cos(2*atan2(mpCurrentKeyFrame->mb/2,mpCurrentKeyFrame->mvDepth[idx1]));
            else if(bStereo2)
                cosParallaxStereo2 = cos(2*atan2(pKF2->mb/2,pKF2->mvDepth[idx2]));

            if (bStereo1 || bStereo2) totalStereoPts++;
            
            cosParallaxStereo = min(cosParallaxStereo1,cosParallaxStereo2);

            Eigen::Vector3f x3D;

            bool goodProj = false;
            bool bPointStereo = false;
            
            // stella_vslam aligned: relax parallax check for equirectangular
            const bool isEquirect = (pCamera1 && pCamera1->GetType() == GeometricCamera::CAM_EQUIRECTANGULAR);
            // For equirect: use same threshold as initialization (0.1°)
            // cos(0.1°) ≈ 0.999998, cos(0.2°) ≈ 0.999994
            const float cosParallaxThr = isEquirect ? 0.999998f : (mbInertial ? 0.9996f : 0.9998f);
            // For equirect: allow back-facing (cos < 0), check |cos| < threshold
            const bool parallaxOK = isEquirect ? (std::fabs(cosParallaxRays) < cosParallaxThr)
                                               : (cosParallaxRays > 0 && cosParallaxRays < cosParallaxThr);
            
            if(cosParallaxRays<cosParallaxStereo && (bStereo1 || bStereo2 || parallaxOK))
            {
                // stella_vslam aligned: use bearing-based triangulation for equirectangular
                // DLT (GeometricTools::Triangulate) expects normalized image coords (x/z, y/z, 1)
                // but equirect unprojectEig returns bearing vectors with arbitrary z
                if(isEquirect)
                {
                    // Use bearing-based triangulation (ray intersection in world coords)
                    goodProj = TriangulateBearings(xn1, xn2, eigTcw1, eigTcw2, x3D);
                }
                else
                {
                    goodProj = GeometricTools::Triangulate(xn1, xn2, eigTcw1, eigTcw2, x3D);
                }
                if(!goodProj)
                    continue;
            }
            else if(bStereo1 && cosParallaxStereo1<cosParallaxStereo2)
            {
                countStereoAttempt++;
                bPointStereo = true;
                goodProj = mpCurrentKeyFrame->UnprojectStereo(idx1, x3D);
            }
            else if(bStereo2 && cosParallaxStereo2<cosParallaxStereo1)
            {
                countStereoAttempt++;
                bPointStereo = true;
                goodProj = pKF2->UnprojectStereo(idx2, x3D);
            }
            else
            {
                continue; //No stereo and very low parallax
            }

            if(goodProj && bPointStereo)
                countStereoGoodProj++;

            if(!goodProj)
                continue;

            //Check triangulation in front of cameras
            // stella_vslam aligned: skip positive depth check for equirectangular (360° FOV)
            const bool isEquirect1 = (pCamera1 && pCamera1->GetType() == GeometricCamera::CAM_EQUIRECTANGULAR);
            const bool isEquirect2 = (pCamera2 && pCamera2->GetType() == GeometricCamera::CAM_EQUIRECTANGULAR);
            
            float z1 = Rcw1.row(2).dot(x3D) + tcw1(2);
            if(!isEquirect1 && z1<=0)
                continue;

            float z2 = Rcw2.row(2).dot(x3D) + tcw2(2);
            if(!isEquirect2 && z2<=0)
                continue;

            //Check reprojection error in first keyframe
            const float &sigmaSquare1 = mpCurrentKeyFrame->mvLevelSigma2[kp1.octave];
            const float x1 = Rcw1.row(0).dot(x3D)+tcw1(0);
            const float y1 = Rcw1.row(1).dot(x3D)+tcw1(1);
            const float invz1 = 1.0/z1;

            if(!bStereo1)
            {
                // stella_vslam aligned: use bearing angle error for equirectangular
                // This matches the initialization phase (TwoViewReconstruction) exactly
                if(isEquirect1)
                {
                    // Compute bearing angle error (same as BearingReprojAngle in init)
                    Eigen::Vector3f X_c1(x1, y1, z1);
                    const float norm1 = X_c1.norm();
                    if(norm1 < 1e-8f) continue;
                    Eigen::Vector3f b_proj = X_c1 / norm1;
                    Eigen::Vector3f b_obs = pCamera1->unprojectEig(kp1.pt);
                    const float b_obs_norm = b_obs.norm();
                    if(b_obs_norm > 1e-8f) b_obs /= b_obs_norm;
                    
                    float cos_err = b_proj.dot(b_obs);
                    cos_err = std::min(1.0f, std::max(-1.0f, cos_err));
                    const float angle_err = std::acos(cos_err);
                    
                    // Threshold: 2° * sqrt(sigmaSquare) to match initialization
                    // reproj_err_thr in init = 2.0 * M_PI / 180.0 ≈ 0.035 rad
                    const float angle_thr = 2.0f * static_cast<float>(M_PI) / 180.0f * 
                                           std::sqrt(std::max(sigmaSquare1, 1.0f));
                    if(angle_err > angle_thr)
                        continue;
                }
                else
                {
                    cv::Point2f uv1 = pCamera1->project(cv::Point3f(x1,y1,z1));
                    float errX1 = uv1.x - kp1.pt.x;
                    float errY1 = uv1.y - kp1.pt.y;
                    if((errX1*errX1+errY1*errY1)>5.991*sigmaSquare1)
                        continue;
                }
            }
            else
            {
                float u1 = fx1*x1*invz1+cx1;
                float u1_r = u1 - mpCurrentKeyFrame->mbf*invz1;
                float v1 = fy1*y1*invz1+cy1;
                float errX1 = u1 - kp1.pt.x;
                float errY1 = v1 - kp1.pt.y;
                float errX1_r = u1_r - kp1_ur;
                if((errX1*errX1+errY1*errY1+errX1_r*errX1_r)>7.8*sigmaSquare1)
                    continue;
            }

            //Check reprojection error in second keyframe
            const float sigmaSquare2 = pKF2->mvLevelSigma2[kp2.octave];
            const float x2 = Rcw2.row(0).dot(x3D)+tcw2(0);
            const float y2 = Rcw2.row(1).dot(x3D)+tcw2(1);
            const float invz2 = 1.0/z2;
            if(!bStereo2)
            {
                // stella_vslam aligned: use bearing angle error for equirectangular
                if(isEquirect2)
                {
                    // Compute bearing angle error (same as BearingReprojAngle in init)
                    Eigen::Vector3f X_c2(x2, y2, z2);
                    const float norm2 = X_c2.norm();
                    if(norm2 < 1e-8f) continue;
                    Eigen::Vector3f b_proj = X_c2 / norm2;
                    Eigen::Vector3f b_obs = pCamera2->unprojectEig(kp2.pt);
                    const float b_obs_norm = b_obs.norm();
                    if(b_obs_norm > 1e-8f) b_obs /= b_obs_norm;
                    
                    float cos_err = b_proj.dot(b_obs);
                    cos_err = std::min(1.0f, std::max(-1.0f, cos_err));
                    const float angle_err = std::acos(cos_err);
                    
                    // Threshold: 2° * sqrt(sigmaSquare) to match initialization
                    const float angle_thr = 2.0f * static_cast<float>(M_PI) / 180.0f * 
                                           std::sqrt(std::max(sigmaSquare2, 1.0f));
                    if(angle_err > angle_thr)
                        continue;
                }
                else
                {
                    cv::Point2f uv2 = pCamera2->project(cv::Point3f(x2,y2,z2));
                    float errX2 = uv2.x - kp2.pt.x;
                    float errY2 = uv2.y - kp2.pt.y;
                    if((errX2*errX2+errY2*errY2)>5.991*sigmaSquare2)
                        continue;
                }
            }
            else
            {
                float u2 = fx2*x2*invz2+cx2;
                float u2_r = u2 - mpCurrentKeyFrame->mbf*invz2;
                float v2 = fy2*y2*invz2+cy2;
                float errX2 = u2 - kp2.pt.x;
                float errY2 = v2 - kp2.pt.y;
                float errX2_r = u2_r - kp2_ur;
                if((errX2*errX2+errY2*errY2+errX2_r*errX2_r)>7.8*sigmaSquare2)
                    continue;
            }

            //Check scale consistency
            Eigen::Vector3f normal1 = x3D - Ow1;
            float dist1 = normal1.norm();

            Eigen::Vector3f normal2 = x3D - Ow2;
            float dist2 = normal2.norm();

            if(dist1==0 || dist2==0)
                continue;

            if(mbFarPoints && (dist1>=mThFarPoints||dist2>=mThFarPoints)) // MODIFICATION
                continue;

            const float ratioDist = dist2/dist1;
            const float ratioOctave = mpCurrentKeyFrame->mvScaleFactors[kp1.octave]/pKF2->mvScaleFactors[kp2.octave];

            // stella_vslam aligned: skip scale consistency check for equirectangular
            // This check assumes perspective projection (feature scale ~ 1/depth)
            // which doesn't hold for 360° panoramic cameras
            if(!isEquirect1 && !isEquirect2)
            {
                if(ratioDist*ratioFactor<ratioOctave || ratioDist>ratioOctave*ratioFactor)
                    continue;
            }

            // Triangulation is succesfull
            MapPoint* pMP = new MapPoint(x3D, mpCurrentKeyFrame, mpAtlas->GetCurrentMap());
            if (bPointStereo)
                countStereo++;
            
            pMP->AddObservation(mpCurrentKeyFrame,idx1);
            pMP->AddObservation(pKF2,idx2);

            mpCurrentKeyFrame->AddMapPoint(pMP,idx1);
            pKF2->AddMapPoint(pMP,idx2);

            pMP->ComputeDistinctiveDescriptors();

            pMP->UpdateNormalAndDepth();

            mpAtlas->AddMapPoint(pMP);
            mlpRecentAddedMapPoints.push_back(pMP);
        }
    }
}

void LocalMapping::SearchInNeighbors()
{
    // Retrieve neighbor keyframes
    int nn = 10;
    if(mbMonocular)
        nn=30;
    const vector<KeyFrame*> vpNeighKFs = mpCurrentKeyFrame->GetBestCovisibilityKeyFrames(nn);
    vector<KeyFrame*> vpTargetKFs;
    for(vector<KeyFrame*>::const_iterator vit=vpNeighKFs.begin(), vend=vpNeighKFs.end(); vit!=vend; vit++)
    {
        KeyFrame* pKFi = *vit;
        if(pKFi->isBad() || pKFi->mnFuseTargetForKF == mpCurrentKeyFrame->mnId)
            continue;
        vpTargetKFs.push_back(pKFi);
        pKFi->mnFuseTargetForKF = mpCurrentKeyFrame->mnId;
    }

    // Add some covisible of covisible
    // Extend to some second neighbors if abort is not requested
    for(int i=0, imax=vpTargetKFs.size(); i<imax; i++)
    {
        const vector<KeyFrame*> vpSecondNeighKFs = vpTargetKFs[i]->GetBestCovisibilityKeyFrames(20);
        for(vector<KeyFrame*>::const_iterator vit2=vpSecondNeighKFs.begin(), vend2=vpSecondNeighKFs.end(); vit2!=vend2; vit2++)
        {
            KeyFrame* pKFi2 = *vit2;
            if(pKFi2->isBad() || pKFi2->mnFuseTargetForKF==mpCurrentKeyFrame->mnId || pKFi2->mnId==mpCurrentKeyFrame->mnId)
                continue;
            vpTargetKFs.push_back(pKFi2);
            pKFi2->mnFuseTargetForKF=mpCurrentKeyFrame->mnId;
        }
        if (mbAbortBA)
            break;
    }

    // Extend to temporal neighbors
    if(mbInertial)
    {
        KeyFrame* pKFi = mpCurrentKeyFrame->mPrevKF;
        while(vpTargetKFs.size()<20 && pKFi)
        {
            if(pKFi->isBad() || pKFi->mnFuseTargetForKF==mpCurrentKeyFrame->mnId)
            {
                pKFi = pKFi->mPrevKF;
                continue;
            }
            vpTargetKFs.push_back(pKFi);
            pKFi->mnFuseTargetForKF=mpCurrentKeyFrame->mnId;
            pKFi = pKFi->mPrevKF;
        }
    }

    // Search matches by projection from current KF in target KFs
    ORBmatcher matcher;
    vector<MapPoint*> vpMapPointMatches = mpCurrentKeyFrame->GetMapPointMatches();
    for(vector<KeyFrame*>::iterator vit=vpTargetKFs.begin(), vend=vpTargetKFs.end(); vit!=vend; vit++)
    {
        KeyFrame* pKFi = *vit;

        matcher.Fuse(pKFi,vpMapPointMatches);
        if(pKFi->NLeft != -1) matcher.Fuse(pKFi,vpMapPointMatches,true);
    }


    if (mbAbortBA)
        return;

    // Search matches by projection from target KFs in current KF
    vector<MapPoint*> vpFuseCandidates;
    vpFuseCandidates.reserve(vpTargetKFs.size()*vpMapPointMatches.size());

    for(vector<KeyFrame*>::iterator vitKF=vpTargetKFs.begin(), vendKF=vpTargetKFs.end(); vitKF!=vendKF; vitKF++)
    {
        KeyFrame* pKFi = *vitKF;

        vector<MapPoint*> vpMapPointsKFi = pKFi->GetMapPointMatches();

        for(vector<MapPoint*>::iterator vitMP=vpMapPointsKFi.begin(), vendMP=vpMapPointsKFi.end(); vitMP!=vendMP; vitMP++)
        {
            MapPoint* pMP = *vitMP;
            if(!pMP)
                continue;
            if(pMP->isBad() || pMP->mnFuseCandidateForKF == mpCurrentKeyFrame->mnId)
                continue;
            pMP->mnFuseCandidateForKF = mpCurrentKeyFrame->mnId;
            vpFuseCandidates.push_back(pMP);
        }
    }

    matcher.Fuse(mpCurrentKeyFrame,vpFuseCandidates);
    if(mpCurrentKeyFrame->NLeft != -1) matcher.Fuse(mpCurrentKeyFrame,vpFuseCandidates,true);


    // Update points
    vpMapPointMatches = mpCurrentKeyFrame->GetMapPointMatches();
    for(size_t i=0, iend=vpMapPointMatches.size(); i<iend; i++)
    {
        MapPoint* pMP=vpMapPointMatches[i];
        if(pMP)
        {
            if(!pMP->isBad())
            {
                pMP->ComputeDistinctiveDescriptors();
                pMP->UpdateNormalAndDepth();
            }
        }
    }

    // Update connections in covisibility graph
    mpCurrentKeyFrame->UpdateConnections();
}

void LocalMapping::RequestStop()
{
    unique_lock<mutex> lock(mMutexStop);
    mbStopRequested = true;
    unique_lock<mutex> lock2(mMutexNewKFs);
    mbAbortBA = true;
}

bool LocalMapping::Stop()
{
    unique_lock<mutex> lock(mMutexStop);
    if(mbStopRequested && !mbNotStop)
    {
        mbStopped = true;
        cout << "Local Mapping STOP" << endl;
        return true;
    }

    return false;
}

bool LocalMapping::isStopped()
{
    unique_lock<mutex> lock(mMutexStop);
    return mbStopped;
}

bool LocalMapping::stopRequested()
{
    unique_lock<mutex> lock(mMutexStop);
    return mbStopRequested;
}

void LocalMapping::Release()
{
    unique_lock<mutex> lock(mMutexStop);
    unique_lock<mutex> lock2(mMutexFinish);
    if(mbFinished)
        return;
    mbStopped = false;
    mbStopRequested = false;
    for(list<KeyFrame*>::iterator lit = mlNewKeyFrames.begin(), lend=mlNewKeyFrames.end(); lit!=lend; lit++)
        delete *lit;
    mlNewKeyFrames.clear();

    cout << "Local Mapping RELEASE" << endl;
}

bool LocalMapping::AcceptKeyFrames()
{
    unique_lock<mutex> lock(mMutexAccept);
    return mbAcceptKeyFrames;
}

void LocalMapping::SetAcceptKeyFrames(bool flag)
{
    unique_lock<mutex> lock(mMutexAccept);
    mbAcceptKeyFrames=flag;
}

bool LocalMapping::SetNotStop(bool flag)
{
    unique_lock<mutex> lock(mMutexStop);

    if(flag && mbStopped)
        return false;

    mbNotStop = flag;

    return true;
}

void LocalMapping::InterruptBA()
{
    mbAbortBA = true;
}

void LocalMapping::KeyFrameCulling()
{
    // Check redundant keyframes (only local keyframes)
    // A keyframe is considered redundant if the 90% of the MapPoints it sees, are seen
    // in at least other 3 keyframes (in the same or finer scale)
    // We only consider close stereo points
    const int Nd = 21;
    mpCurrentKeyFrame->UpdateBestCovisibles();
    vector<KeyFrame*> vpLocalKeyFrames = mpCurrentKeyFrame->GetVectorCovisibleKeyFrames();

    float redundant_th;
    if(!mbInertial)
        redundant_th = 0.9;
    else if (mbMonocular)
        redundant_th = 0.9;
    else
        redundant_th = 0.5;

    const bool bInitImu = mpAtlas->isImuInitialized();
    int count=0;

    // Compoute last KF from optimizable window:
    unsigned int last_ID;
    if (mbInertial)
    {
        int count = 0;
        KeyFrame* aux_KF = mpCurrentKeyFrame;
        while(count<Nd && aux_KF->mPrevKF)
        {
            aux_KF = aux_KF->mPrevKF;
            count++;
        }
        last_ID = aux_KF->mnId;
    }



    for(vector<KeyFrame*>::iterator vit=vpLocalKeyFrames.begin(), vend=vpLocalKeyFrames.end(); vit!=vend; vit++)
    {
        count++;
        KeyFrame* pKF = *vit;

        if((pKF->mnId==pKF->GetMap()->GetInitKFid()) || pKF->isBad())
            continue;
        const vector<MapPoint*> vpMapPoints = pKF->GetMapPointMatches();

        int nObs = 3;
        const int thObs=nObs;
        int nRedundantObservations=0;
        int nMPs=0;
        for(size_t i=0, iend=vpMapPoints.size(); i<iend; i++)
        {
            MapPoint* pMP = vpMapPoints[i];
            if(pMP)
            {
                if(!pMP->isBad())
                {
                    if(!mbMonocular)
                    {
                        if(pKF->mvDepth[i]>pKF->mThDepth || pKF->mvDepth[i]<0)
                            continue;
                    }

                    nMPs++;
                    if(pMP->Observations()>thObs)
                    {
                        const int &scaleLevel = (pKF -> NLeft == -1) ? pKF->mvKeysUn[i].octave
                                                                     : (i < pKF -> NLeft) ? pKF -> mvKeys[i].octave
                                                                                          : pKF -> mvKeysRight[i].octave;
                        const map<KeyFrame*, tuple<int,int>> observations = pMP->GetObservations();
                        int nObs=0;
                        for(map<KeyFrame*, tuple<int,int>>::const_iterator mit=observations.begin(), mend=observations.end(); mit!=mend; mit++)
                        {
                            KeyFrame* pKFi = mit->first;
                            if(pKFi==pKF)
                                continue;
                            tuple<int,int> indexes = mit->second;
                            int leftIndex = get<0>(indexes), rightIndex = get<1>(indexes);
                            int scaleLeveli = -1;
                            if(pKFi -> NLeft == -1)
                                scaleLeveli = pKFi->mvKeysUn[leftIndex].octave;
                            else {
                                if (leftIndex != -1) {
                                    scaleLeveli = pKFi->mvKeys[leftIndex].octave;
                                }
                                if (rightIndex != -1) {
                                    int rightLevel = pKFi->mvKeysRight[rightIndex - pKFi->NLeft].octave;
                                    scaleLeveli = (scaleLeveli == -1 || scaleLeveli > rightLevel) ? rightLevel
                                                                                                  : scaleLeveli;
                                }
                            }

                            if(scaleLeveli<=scaleLevel+1)
                            {
                                nObs++;
                                if(nObs>thObs)
                                    break;
                            }
                        }
                        if(nObs>thObs)
                        {
                            nRedundantObservations++;
                        }
                    }
                }
            }
        }

        if(nRedundantObservations>redundant_th*nMPs)
        {
            if (mbInertial)
            {
                if (mpAtlas->KeyFramesInMap()<=Nd)
                    continue;

                if(pKF->mnId>(mpCurrentKeyFrame->mnId-2))
                    continue;

                if(pKF->mPrevKF && pKF->mNextKF)
                {
                    const float t = pKF->mNextKF->mTimeStamp-pKF->mPrevKF->mTimeStamp;

                    if((bInitImu && (pKF->mnId<last_ID) && t<3.) || (t<0.5))
                    {
                        pKF->mNextKF->mpImuPreintegrated->MergePrevious(pKF->mpImuPreintegrated);
                        pKF->mNextKF->mPrevKF = pKF->mPrevKF;
                        pKF->mPrevKF->mNextKF = pKF->mNextKF;
                        pKF->mNextKF = NULL;
                        pKF->mPrevKF = NULL;
                        pKF->SetBadFlag();
                    }
                    else if(!mpCurrentKeyFrame->GetMap()->GetIniertialBA2() && ((pKF->GetImuPosition()-pKF->mPrevKF->GetImuPosition()).norm()<0.02) && (t<3))
                    {
                        pKF->mNextKF->mpImuPreintegrated->MergePrevious(pKF->mpImuPreintegrated);
                        pKF->mNextKF->mPrevKF = pKF->mPrevKF;
                        pKF->mPrevKF->mNextKF = pKF->mNextKF;
                        pKF->mNextKF = NULL;
                        pKF->mPrevKF = NULL;
                        pKF->SetBadFlag();
                    }
                }
            }
            else
            {
                pKF->SetBadFlag();
            }
        }
        if((count > 20 && mbAbortBA) || count>100)
        {
            break;
        }
    }
}

void LocalMapping::RequestReset()
{
    {
        unique_lock<mutex> lock(mMutexReset);
        cout << "LM: Map reset recieved" << endl;
        mbResetRequested = true;
    }
    cout << "LM: Map reset, waiting..." << endl;

    while(1)
    {
        {
            unique_lock<mutex> lock2(mMutexReset);
            if(!mbResetRequested)
                break;
        }
        usleep(3000);
    }
    cout << "LM: Map reset, Done!!!" << endl;
}

void LocalMapping::RequestResetActiveMap(Map* pMap)
{
    {
        unique_lock<mutex> lock(mMutexReset);
        cout << "LM: Active map reset recieved" << endl;
        mbResetRequestedActiveMap = true;
        mpMapToReset = pMap;
    }
    cout << "LM: Active map reset, waiting..." << endl;

    while(1)
    {
        {
            unique_lock<mutex> lock2(mMutexReset);
            if(!mbResetRequestedActiveMap)
                break;
        }
        usleep(3000);
    }
    cout << "LM: Active map reset, Done!!!" << endl;
}

void LocalMapping::ResetIfRequested()
{
    bool executed_reset = false;
    {
        unique_lock<mutex> lock(mMutexReset);
        if(mbResetRequested)
        {
            executed_reset = true;

            cout << "LM: Reseting Atlas in Local Mapping..." << endl;
            mlNewKeyFrames.clear();
            mlpRecentAddedMapPoints.clear();
            mbResetRequested = false;
            mbResetRequestedActiveMap = false;

            // Inertial parameters
            mTinit = 0.f;
            mbNotBA2 = true;
            mbNotBA1 = true;
            mbBadImu=false;

            mIdxInit=0;

            // Pipe scale state (debug/scale correction)
            ResetPipeStateAll();

            cout << "LM: End reseting Local Mapping..." << endl;
        }

        if(mbResetRequestedActiveMap) {
            executed_reset = true;
            cout << "LM: Reseting current map in Local Mapping..." << endl;
            mlNewKeyFrames.clear();
            mlpRecentAddedMapPoints.clear();

            // Inertial parameters
            mTinit = 0.f;
            mbNotBA2 = true;
            mbNotBA1 = true;
            mbBadImu=false;

            mbResetRequested = false;
            mbResetRequestedActiveMap = false;

            // Pipe scale state (debug/scale correction)
            ResetPipeStateAll();
            cout << "LM: End reseting Local Mapping..." << endl;
        }
    }
    if(executed_reset)
        cout << "LM: Reset free the mutex" << endl;

}

void LocalMapping::RequestFinish()
{
    unique_lock<mutex> lock(mMutexFinish);
    mbFinishRequested = true;
}

bool LocalMapping::CheckFinish()
{
    unique_lock<mutex> lock(mMutexFinish);
    return mbFinishRequested;
}

void LocalMapping::SetFinish()
{
    unique_lock<mutex> lock(mMutexFinish);
    mbFinished = true;    
    unique_lock<mutex> lock2(mMutexStop);
    mbStopped = true;
}

bool LocalMapping::isFinished()
{
    unique_lock<mutex> lock(mMutexFinish);
    return mbFinished;
}

void LocalMapping::InitializeIMU(float priorG, float priorA, bool bFIBA)
{
    if (mbResetRequested)
        return;

    float minTime;
    int nMinKF;
    if (mbMonocular)
    {
        minTime = 2.0;
        nMinKF = 10;
    }
    else
    {
        minTime = 1.0;
        nMinKF = 10;
    }


    if(mpAtlas->KeyFramesInMap()<nMinKF)
        return;

    // Retrieve all keyframe in temporal order
    list<KeyFrame*> lpKF;
    KeyFrame* pKF = mpCurrentKeyFrame;
    while(pKF->mPrevKF)
    {
        lpKF.push_front(pKF);
        pKF = pKF->mPrevKF;
    }
    lpKF.push_front(pKF);
    vector<KeyFrame*> vpKF(lpKF.begin(),lpKF.end());

    if(vpKF.size()<nMinKF)
        return;

    mFirstTs=vpKF.front()->mTimeStamp;
    if(mpCurrentKeyFrame->mTimeStamp-mFirstTs<minTime)
        return;

    bInitializing = true;

    while(CheckNewKeyFrames())
    {
        ProcessNewKeyFrame();
        vpKF.push_back(mpCurrentKeyFrame);
        lpKF.push_back(mpCurrentKeyFrame);
    }

    const int N = vpKF.size();
    IMU::Bias b(0,0,0,0,0,0);

    // Compute and KF velocities mRwg estimation
    if (!mpCurrentKeyFrame->GetMap()->isImuInitialized())
    {
        Eigen::Matrix3f Rwg;
        Eigen::Vector3f dirG;
        dirG.setZero();
        for(vector<KeyFrame*>::iterator itKF = vpKF.begin(); itKF!=vpKF.end(); itKF++)
        {
            if (!(*itKF)->mpImuPreintegrated)
                continue;
            if (!(*itKF)->mPrevKF)
                continue;

            dirG -= (*itKF)->mPrevKF->GetImuRotation() * (*itKF)->mpImuPreintegrated->GetUpdatedDeltaVelocity();
            Eigen::Vector3f _vel = ((*itKF)->GetImuPosition() - (*itKF)->mPrevKF->GetImuPosition())/(*itKF)->mpImuPreintegrated->dT;
            (*itKF)->SetVelocity(_vel);
            (*itKF)->mPrevKF->SetVelocity(_vel);
        }

        dirG = dirG/dirG.norm();
        Eigen::Vector3f gI(0.0f, 0.0f, -1.0f);
        Eigen::Vector3f v = gI.cross(dirG);
        const float nv = v.norm();
        const float cosg = gI.dot(dirG);
        const float ang = acos(cosg);
        Eigen::Vector3f vzg = v*ang/nv;
        Rwg = Sophus::SO3f::exp(vzg).matrix();
        mRwg = Rwg.cast<double>();
        mTinit = mpCurrentKeyFrame->mTimeStamp-mFirstTs;
    }
    else
    {
        mRwg = Eigen::Matrix3d::Identity();
        mbg = mpCurrentKeyFrame->GetGyroBias().cast<double>();
        mba = mpCurrentKeyFrame->GetAccBias().cast<double>();
    }

    mScale=1.0;

    mInitTime = mpTracker->mLastFrame.mTimeStamp-vpKF.front()->mTimeStamp;

    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    Optimizer::InertialOptimization(mpAtlas->GetCurrentMap(), mRwg, mScale, mbg, mba, mbMonocular, infoInertial, false, false, priorG, priorA);

    std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();

    if (mScale<1e-1)
    {
        cout << "scale too small" << endl;
        bInitializing=false;
        return;
    }

    // Before this line we are not changing the map
    {
        unique_lock<mutex> lock(mpAtlas->GetCurrentMap()->mMutexMapUpdate);
        if ((fabs(mScale - 1.f) > 0.00001) || !mbMonocular) {
            Sophus::SE3f Twg(mRwg.cast<float>().transpose(), Eigen::Vector3f::Zero());
            mpAtlas->GetCurrentMap()->ApplyScaledRotation(Twg, mScale, true);
            mpTracker->UpdateFrameIMU(mScale, vpKF[0]->GetImuBias(), mpCurrentKeyFrame);
        }

        // Check if initialization OK.
        // ORB-SLAM3 originally marks only the KFs used in the current IMU
        // initialization window. In pano VIO, older KFs in the active map can
        // still enter later ScaleRefinement/GBA traversal, producing
        // "KF x not set to inertial!!" and weakening the inertial chain.
        // Once initialization succeeds, mark every KF in the active map as
        // inertial. Edges still require valid preintegration, so this does not
        // invent IMU measurements; it only keeps the pose/velocity/bias state
        // consistent for all KFs belonging to this inertial map.
        if (!mpAtlas->isImuInitialized())
        {
            const std::vector<KeyFrame*> vpAllKFs = mpAtlas->GetCurrentMap()->GetAllKeyFrames();
            for(KeyFrame* pKF2 : vpAllKFs)
            {
                if(pKF2 && !pKF2->isBad())
                    pKF2->bImu = true;
            }
        }
    }

    mpTracker->UpdateFrameIMU(1.0,vpKF[0]->GetImuBias(),mpCurrentKeyFrame);
    if (!mpAtlas->isImuInitialized())
    {
        mpAtlas->SetImuInitialized();
        mpTracker->t0IMU = mpTracker->mCurrentFrame.mTimeStamp;
        mpCurrentKeyFrame->bImu = true;
    }

    std::chrono::steady_clock::time_point t4 = std::chrono::steady_clock::now();
    if (bFIBA)
    {
        if (priorA!=0.f)
            Optimizer::FullInertialBA(mpAtlas->GetCurrentMap(), 100, false, mpCurrentKeyFrame->mnId, NULL, true, priorG, priorA);
        else
            Optimizer::FullInertialBA(mpAtlas->GetCurrentMap(), 100, false, mpCurrentKeyFrame->mnId, NULL, false);
    }

    std::chrono::steady_clock::time_point t5 = std::chrono::steady_clock::now();

    Verbose::PrintMess("Global Bundle Adjustment finished\nUpdating map ...", Verbose::VERBOSITY_NORMAL);

    // Get Map Mutex
    unique_lock<mutex> lock(mpAtlas->GetCurrentMap()->mMutexMapUpdate);

    unsigned long GBAid = mpCurrentKeyFrame->mnId;

    // Process keyframes in the queue
    while(CheckNewKeyFrames())
    {
        ProcessNewKeyFrame();
        vpKF.push_back(mpCurrentKeyFrame);
        lpKF.push_back(mpCurrentKeyFrame);
    }

    // Correct keyframes starting at map first keyframe
    list<KeyFrame*> lpKFtoCheck(mpAtlas->GetCurrentMap()->mvpKeyFrameOrigins.begin(),mpAtlas->GetCurrentMap()->mvpKeyFrameOrigins.end());

    while(!lpKFtoCheck.empty())
    {
        KeyFrame* pKF = lpKFtoCheck.front();
        const set<KeyFrame*> sChilds = pKF->GetChilds();
        Sophus::SE3f Twc = pKF->GetPoseInverse();
        for(set<KeyFrame*>::const_iterator sit=sChilds.begin();sit!=sChilds.end();sit++)
        {
            KeyFrame* pChild = *sit;
            if(!pChild || pChild->isBad())
                continue;

            if(pChild->mnBAGlobalForKF!=GBAid)
            {
                Sophus::SE3f Tchildc = pChild->GetPose() * Twc;
                pChild->mTcwGBA = Tchildc * pKF->mTcwGBA;

                Sophus::SO3f Rcor = pChild->mTcwGBA.so3().inverse() * pChild->GetPose().so3();
                if(pChild->isVelocitySet()){
                    pChild->mVwbGBA = Rcor * pChild->GetVelocity();
                }
                else {
                    Verbose::PrintMess("Child velocity empty!! ", Verbose::VERBOSITY_NORMAL);
                }

                pChild->mBiasGBA = pChild->GetImuBias();
                pChild->mnBAGlobalForKF = GBAid;

            }
            lpKFtoCheck.push_back(pChild);
        }

        pKF->mTcwBefGBA = pKF->GetPose();
        pKF->SetPose(pKF->mTcwGBA);

        if(pKF->bImu)
        {
            pKF->mVwbBefGBA = pKF->GetVelocity();
            pKF->SetVelocity(pKF->mVwbGBA);
            pKF->SetNewBias(pKF->mBiasGBA);
        } else {
            cout << "KF " << pKF->mnId << " not set to inertial!! \n";
        }

        lpKFtoCheck.pop_front();
    }

    // Correct MapPoints
    const vector<MapPoint*> vpMPs = mpAtlas->GetCurrentMap()->GetAllMapPoints();

    for(size_t i=0; i<vpMPs.size(); i++)
    {
        MapPoint* pMP = vpMPs[i];

        if(pMP->isBad())
            continue;

        if(pMP->mnBAGlobalForKF==GBAid)
        {
            // If optimized by Global BA, just update
            pMP->SetWorldPos(pMP->mPosGBA);
        }
        else
        {
            // Update according to the correction of its reference keyframe
            KeyFrame* pRefKF = pMP->GetReferenceKeyFrame();

            if(pRefKF->mnBAGlobalForKF!=GBAid)
                continue;

            // Map to non-corrected camera
            Eigen::Vector3f Xc = pRefKF->mTcwBefGBA * pMP->GetWorldPos();

            // Backproject using corrected camera
            pMP->SetWorldPos(pRefKF->GetPoseInverse() * Xc);
        }
    }

    Verbose::PrintMess("Map updated!", Verbose::VERBOSITY_NORMAL);

    mnKFs=vpKF.size();
    mIdxInit++;

    for(list<KeyFrame*>::iterator lit = mlNewKeyFrames.begin(), lend=mlNewKeyFrames.end(); lit!=lend; lit++)
    {
        (*lit)->SetBadFlag();
        delete *lit;
    }
    mlNewKeyFrames.clear();

    mpTracker->mState=Tracking::OK;
    bInitializing = false;

    mpCurrentKeyFrame->GetMap()->IncreaseChangeIndex();

    return;
}

void LocalMapping::ScaleRefinement()
{
    // Minimum number of keyframes to compute a solution
    // Minimum time (seconds) between first and last keyframe to compute a solution. Make the difference between monocular and stereo
    // unique_lock<mutex> lock0(mMutexImuInit);
    if (mbResetRequested)
        return;

    // Retrieve all keyframes in temporal order
    list<KeyFrame*> lpKF;
    KeyFrame* pKF = mpCurrentKeyFrame;
    while(pKF->mPrevKF)
    {
        lpKF.push_front(pKF);
        pKF = pKF->mPrevKF;
    }
    lpKF.push_front(pKF);
    vector<KeyFrame*> vpKF(lpKF.begin(),lpKF.end());

    while(CheckNewKeyFrames())
    {
        ProcessNewKeyFrame();
        vpKF.push_back(mpCurrentKeyFrame);
        lpKF.push_back(mpCurrentKeyFrame);
    }

    const int N = vpKF.size();

    mRwg = Eigen::Matrix3d::Identity();
    mScale=1.0;

    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    Optimizer::InertialOptimization(mpAtlas->GetCurrentMap(), mRwg, mScale);
    std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();

    if (mScale<1e-1) // 1e-1
    {
        cout << "scale too small" << endl;
        bInitializing=false;
        return;
    }
    
    Sophus::SO3d so3wg(mRwg);
    // Before this line we are not changing the map
    unique_lock<mutex> lock(mpAtlas->GetCurrentMap()->mMutexMapUpdate);
    std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
    if ((fabs(mScale-1.f)>0.002)||!mbMonocular)
    {
        Sophus::SE3f Tgw(mRwg.cast<float>().transpose(),Eigen::Vector3f::Zero());
        mpAtlas->GetCurrentMap()->ApplyScaledRotation(Tgw,mScale,true);
        mpTracker->UpdateFrameIMU(mScale,mpCurrentKeyFrame->GetImuBias(),mpCurrentKeyFrame);
    }
    std::chrono::steady_clock::time_point t3 = std::chrono::steady_clock::now();

    for(list<KeyFrame*>::iterator lit = mlNewKeyFrames.begin(), lend=mlNewKeyFrames.end(); lit!=lend; lit++)
    {
        (*lit)->SetBadFlag();
        delete *lit;
    }
    mlNewKeyFrames.clear();

    double t_inertial_only = std::chrono::duration_cast<std::chrono::duration<double> >(t1 - t0).count();

    // To perform pose-inertial opt w.r.t. last keyframe
    mpCurrentKeyFrame->GetMap()->IncreaseChangeIndex();

    return;
}



bool LocalMapping::IsInitializing()
{
    return bInitializing;
}


double LocalMapping::GetCurrKFTime()
{

    if (mpCurrentKeyFrame)
    {
        return mpCurrentKeyFrame->mTimeStamp;
    }
    else
        return 0.0;
}

KeyFrame* LocalMapping::GetCurrKF()
{
    return mpCurrentKeyFrame;
}

} //namespace ORB_SLAM