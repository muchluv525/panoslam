#include "Equirectangular.h"
#include <iostream>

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

    // b2^T [t]x R b1 ~ 0
    const Eigen::Vector3f b1 = this->unprojectEig(kp1.pt);
    const Eigen::Vector3f b2 = otherCamera->unprojectEig(kp2.pt);

    const Eigen::Matrix3f E = skew(t12) * R12;
    const float err = b2.transpose() * E * b1;

    const float th = 3.0f * sigmaLevel * std::sqrt(std::max(unc, 1e-6f));
    return (std::fabs(err) < th);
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

    // depth check (Zc>0)
    const Eigen::Vector3f Xc1 = (Tcw1 * Pw);
    const Eigen::Vector3f Xc2 = (Tcw2 * Pw);
    if(Xc1.z() <= 0.f || Xc2.z() <= 0.f) return false;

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
    // 你还没改初始化：这里先返回 false 保证能编译/运行
    (void)vKeys1; (void)vKeys2; (void)vMatches12; (void)T21; (void)vP3D; (void)vbTriangulated;
    std::cerr << "[Equirectangular] ReconstructWithTwoViews not implemented yet.\n";
    return false;
}

} // namespace ORB_SLAM3
