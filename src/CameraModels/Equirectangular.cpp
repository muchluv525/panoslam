#include "Equirectangular.h"
#include <iostream>
#include <cmath>

// Stella-vslam aligned: bearing-based two-view reconstruction
// Forward declare here so we don't need to modify headers.
namespace ORB_SLAM3 {
bool ReconstructFromBearingsEquirect(const std::vector<Eigen::Vector3f> &bearings1,
                                    const std::vector<Eigen::Vector3f> &bearings2,
                                    const std::vector<int> &vMatches12,
                                    Sophus::SE3f &T21,
                                    std::vector<cv::Point3f> &vP3D,
                                    std::vector<bool> &vbTriangulated,
                                    float cos_angle_thr,
                                    float reproj_err_thr,
                                    int num_ransac_iters,
                                    int min_num_triangulated,
                                    float parallax_deg_thr);
} // namespace ORB_SLAM3

namespace ORB_SLAM3 {

static inline Eigen::Vector3d normalizeVec(const Eigen::Vector3d& v)
{
    const double n = v.norm();
    if(n <= 1e-12) return Eigen::Vector3d(0,0,1);
    return v / n;
}

static inline Eigen::Matrix3f skew(const Eigen::Vector3f& t)
{
    Eigen::Matrix3f tx;
    tx <<     0.f, -t.z(),  t.y(),
           t.z(),     0.f, -t.x(),
          -t.y(),  t.x(),    0.f;
    return tx;
}

Equirectangular::Equirectangular(const std::vector<float> &_vParameters)
    : GeometricCamera(_vParameters)
{
    if(mvParameters.size() < 2)
    {
        std::cerr << "[Equirectangular] Need parameters [width, height]\n";
        exit(-1);
    }

    // set id/type (align with your GeometricCamera style)
    mnId = nNextId++;
    mnType = CAM_EQUIRECTANGULAR; // 你已经在 GeometricCamera.h 里加了这个常量
}

inline Eigen::Vector3d Equirectangular::bearingImpl(double u, double v) const
{
    const double W = (double)width();
    const double H = (double)height();

    // theta: [-pi, pi], phi: [-pi/2, pi/2]
    const double theta = ((u / W) - 0.5) * (2.0*M_PI);
    const double phi   = (0.5 - (v / H)) * M_PI;

    // ORB-SLAM3 typical camera frame: x right, y down, z forward
    const double x =  std::cos(phi) * std::sin(theta);
    const double y = -std::sin(phi);                  // y down
    const double z =  std::cos(phi) * std::cos(theta);

    return normalizeVec(Eigen::Vector3d(x,y,z));
}

inline Eigen::Vector2d Equirectangular::projectImpl(const Eigen::Vector3d& Xc) const
{
    const double W = (double)width();
    const double H = (double)height();

    const Eigen::Vector3d b = normalizeVec(Xc);

    const double theta = std::atan2(b.x(), b.z()); // [-pi, pi]
    const double phi   = std::asin(-b.y());        // [-pi/2, pi/2] (y down)

    const double u = (theta / (2.0*M_PI) + 0.5) * W;
    const double v = (0.5 - phi / M_PI) * H;

    return Eigen::Vector2d(u,v);
}

cv::Point2f Equirectangular::project(const cv::Point3f &p3D)
{
    const Eigen::Vector2d uv = projectImpl(Eigen::Vector3d(p3D.x, p3D.y, p3D.z));
    return cv::Point2f((float)uv.x(), (float)uv.y());
}

Eigen::Vector2d Equirectangular::project(const Eigen::Vector3d & v3D)
{
    return projectImpl(v3D);
}

Eigen::Vector2f Equirectangular::project(const Eigen::Vector3f & v3D)
{
    return projectImpl(v3D.cast<double>()).cast<float>();
}

Eigen::Vector2f Equirectangular::projectMat(const cv::Point3f& p3D)
{
    const Eigen::Vector2d uv = projectImpl(Eigen::Vector3d(p3D.x, p3D.y, p3D.z));
    return uv.cast<float>();
}

float Equirectangular::uncertainty2(const Eigen::Matrix<double,2,1> &p2D)
{
    (void)p2D;
    return 1.0f; // 先给常数，后面需要再建模
}

Eigen::Vector3f Equirectangular::unprojectEig(const cv::Point2f &p2D)
{
    return bearingImpl(p2D.x, p2D.y).cast<float>();
}

cv::Point3f Equirectangular::unproject(const cv::Point2f &p2D)
{
    const Eigen::Vector3d b = bearingImpl(p2D.x, p2D.y);
    return cv::Point3f((float)b.x(), (float)b.y(), (float)b.z());
}

Eigen::Matrix<double,2,3> Equirectangular::projectJac(const Eigen::Vector3d& v3D)
{
    // numeric Jacobian (simple & safe now)
    const double eps = 1e-6;
    Eigen::Matrix<double,2,3> J;
    const Eigen::Vector2d f0 = projectImpl(v3D);
    for(int k=0;k<3;k++)
    {
        Eigen::Vector3d d = v3D;
        d[k] += eps;
        const Eigen::Vector2d f1 = projectImpl(d);
        J.col(k) = (f1 - f0) / eps;
    }
    return J;
}

cv::Mat Equirectangular::toK()
{
    // Not meaningful; keep compatibility
    return cv::Mat::eye(3,3,CV_32F);
}

Eigen::Matrix3f Equirectangular::toK_()
{
    return Eigen::Matrix3f::Identity();
}

bool Equirectangular::epipolarConstrain(GeometricCamera* otherCamera,
                                        const cv::KeyPoint& kp1, const cv::KeyPoint& kp2,
                                        const Eigen::Matrix3f& R12, const Eigen::Vector3f& t12,
                                        const float sigmaLevel, const float unc)
{
    if(!otherCamera) return false;

    // Stella-vslam aligned: bidirectional epipolar check on bearing vectors
    // E = [t]x R, check both b2^T E b1 and b1^T E^T b2
    const Eigen::Vector3f b1 = this->unprojectEig(kp1.pt);
    const Eigen::Vector3f b2 = otherCamera->unprojectEig(kp2.pt);

    const Eigen::Matrix3f E = skew(t12) * R12;
    
    // Stella-vslam style: compute cos-angle error in both directions
    // Direction 1: E * b1 gives epipolar plane normal in cam2
    const Eigen::Vector3f n2 = E * b1;
    const float norm2 = n2.norm();
    const float cos_err_2 = (norm2 > 1e-8f) ? (std::fabs(b2.dot(n2)) / norm2) : 1.0f;
    
    // Direction 2: E^T * b2 gives epipolar plane normal in cam1
    const Eigen::Vector3f n1 = E.transpose() * b2;
    const float norm1 = n1.norm();
    const float cos_err_1 = (norm1 > 1e-8f) ? (std::fabs(b1.dot(n1)) / norm1) : 1.0f;
    
    // Take worst (maximum) error
    const float worst_cos_err = std::max(cos_err_1, cos_err_2);
    
    // Threshold: stella uses cos(1°) ≈ 0.01745 as sin, so cos_thr ≈ sin(1°) ≈ 0.01745
    // Scale by sigma level for robustness
    const float cos_thr = std::sin(1.0f * static_cast<float>(M_PI) / 180.0f) * 
                          (3.0f * std::sqrt(std::max(sigmaLevel, 1e-6f)));
    
    return (worst_cos_err < cos_thr);
}

bool Equirectangular::matchAndtriangulate(const cv::KeyPoint& kp1, const cv::KeyPoint& kp2, GeometricCamera* pOther,
                                          Sophus::SE3f& Tcw1, Sophus::SE3f& Tcw2,
                                          const float sigmaLevel1, const float sigmaLevel2,
                                          Eigen::Vector3f& x3Dtriangulated)
{
    (void)sigmaLevel1; (void)sigmaLevel2;
    if(!pOther) return false;

    const Eigen::Vector3f b1c = this->unprojectEig(kp1.pt);
    const Eigen::Vector3f b2c = pOther->unprojectEig(kp2.pt);

    const Sophus::SE3f Twc1 = Tcw1.inverse();
    const Sophus::SE3f Twc2 = Tcw2.inverse();
    const Eigen::Vector3f O1 = Twc1.translation();
    const Eigen::Vector3f O2 = Twc2.translation();
    const Eigen::Matrix3f Rwc1 = Twc1.rotationMatrix();
    const Eigen::Matrix3f Rwc2 = Twc2.rotationMatrix();

    const Eigen::Vector3f d1 = (Rwc1 * b1c).normalized();
    const Eigen::Vector3f d2 = (Rwc2 * b2c).normalized();

    const Eigen::Vector3f w = O2 - O1;
    const float a = d1.dot(d1);
    const float b = d1.dot(d2);
    const float c = d2.dot(d2);
    const float d = d1.dot(w);
    const float e = d2.dot(w);
    const float denom = a*c - b*b;
    if(std::fabs(denom) < 1e-8f) return false;

    const float s = (d*c - b*e) / denom;
    const float t = (a*e - b*d) / denom;

    const Eigen::Vector3f P1 = O1 + s*d1;
    const Eigen::Vector3f P2 = O2 + t*d2;
    const Eigen::Vector3f Pw = 0.5f*(P1 + P2);

    // Stella-vslam aligned: equirectangular does not enforce positive depth.
    // Keep the check only for non-equirect (pinhole-like) cameras.
    const bool thisE = (this->GetType() == CAM_EQUIRECTANGULAR);
    const bool otherE = (pOther && pOther->GetType() == CAM_EQUIRECTANGULAR);
    if(!(thisE || otherE)) {
        const Eigen::Vector3f Xc1 = (Tcw1 * Pw);
        const Eigen::Vector3f Xc2 = (Tcw2 * Pw);
        if(Xc1.z() <= 0.f || Xc2.z() <= 0.f) return false;
    }

    x3Dtriangulated = Pw;
    return true;
}

bool Equirectangular::ReconstructWithTwoViews(const std::vector<cv::KeyPoint>& vKeys1,
                                              const std::vector<cv::KeyPoint>& vKeys2,
                                              const std::vector<int> &vMatches12,
                                              Sophus::SE3f &T21,
                                              std::vector<cv::Point3f> &vP3D,
                                              std::vector<bool> &vbTriangulated)
{
    // Stella-vslam aligned initialization for equirectangular:
    // - use bearing vectors as primary observations
    // - estimate relative pose via Essential(5pt) on bearings with RANSAC
    // - triangulate with two rays; do NOT enforce positive depth (depth_is_positive=false)

    // Build bearings
    std::vector<Eigen::Vector3f> bearings1(vKeys1.size());
    std::vector<Eigen::Vector3f> bearings2(vKeys2.size());
    for (size_t i = 0; i < vKeys1.size(); ++i) {
        Eigen::Vector3f b = unprojectEig(vKeys1[i].pt);
        const float n = b.norm();
        bearings1[i] = (n > 0.f) ? (b / n) : Eigen::Vector3f(0,0,1);
    }
    for (size_t j = 0; j < vKeys2.size(); ++j) {
        Eigen::Vector3f b = unprojectEig(vKeys2[j].pt);
        const float n = b.norm();
        bearings2[j] = (n > 0.f) ? (b / n) : Eigen::Vector3f(0,0,1);
    }

    // Stella-vslam default parameters (from bearing_vector constructor):
    // - num_ransac_iters = 100
    // - min_num_triangulated = 50
    // - parallax_deg_thr = 1.0
    // - reproj_err_thr = 4.0 (pixels, but we use bearing angle ~0.07 rad for 2048-width equirect)
    // - cos_angle_thr = cos(1°) ≈ 0.99985 for epipolar check
    
    constexpr float kDegToRad = static_cast<float>(M_PI / 180.0);
    
    // Stella-vslam uses cos(1°) as epipolar threshold
    const float cos_angle_thr = std::cos(1.0f * kDegToRad);  // ~0.99985
    
        // reproj_err_thr: stella uses 4.0 pixels in image space.
    // In this ORB-SLAM3 bearing-vector initializer, we gate by bearing angle.
    // Approximate the pixel threshold to an angular threshold on the unit sphere.
    const float reproj_px_thr = 4.0f;
    const float du = reproj_px_thr * (2.0f * static_cast<float>(M_PI) / static_cast<float>(width()));
    const float dv = reproj_px_thr * (static_cast<float>(M_PI) / static_cast<float>(height()));
    const float reproj_err_thr = std::sqrt(du * du + dv * dv);

    const int num_ransac_iters = 100;      // stella default
    const int min_num_triangulated = 50;  // stella default
    const float parallax_deg_thr = 1.0f;  // stella default



    return ReconstructFromBearingsEquirect(bearings1, bearings2, vMatches12,
                                          T21, vP3D, vbTriangulated,
                                          cos_angle_thr, reproj_err_thr, 
                                          num_ransac_iters, min_num_triangulated,
                                          parallax_deg_thr);
}

} // namespace ORB_SLAM3