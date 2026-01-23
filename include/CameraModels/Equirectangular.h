#pragma once

#include <vector>
#include <cmath>

#include <opencv2/core/core.hpp>
#include <opencv2/features2d/features2d.hpp>

#include <Eigen/Geometry>
#include <sophus/se3.hpp>

#include "GeometricCamera.h"

namespace ORB_SLAM3 {

class Equirectangular : public GeometricCamera
{
public:
    // parameters: [width, height]
    Equirectangular(const std::vector<float> &_vParameters);
    ~Equirectangular() override {}

    // ===== GeometricCamera interface (must match exactly) =====
    cv::Point2f project(const cv::Point3f &p3D) override;
    Eigen::Vector2d project(const Eigen::Vector3d & v3D) override;
    Eigen::Vector2f project(const Eigen::Vector3f & v3D) override;
    Eigen::Vector2f projectMat(const cv::Point3f& p3D) override;

    float uncertainty2(const Eigen::Matrix<double,2,1> &p2D) override;

    Eigen::Vector3f unprojectEig(const cv::Point2f &p2D) override;
    cv::Point3f unproject(const cv::Point2f &p2D) override;

    Eigen::Matrix<double,2,3> projectJac(const Eigen::Vector3d& v3D) override;

    bool ReconstructWithTwoViews(const std::vector<cv::KeyPoint>& vKeys1,
                                 const std::vector<cv::KeyPoint>& vKeys2,
                                 const std::vector<int> &vMatches12,
                                 Sophus::SE3f &T21,
                                 std::vector<cv::Point3f> &vP3D,
                                 std::vector<bool> &vbTriangulated) override;

    cv::Mat toK() override;
    Eigen::Matrix3f toK_() override;

    bool epipolarConstrain(GeometricCamera* otherCamera,
                           const cv::KeyPoint& kp1, const cv::KeyPoint& kp2,
                           const Eigen::Matrix3f& R12, const Eigen::Vector3f& t12,
                           const float sigmaLevel, const float unc) override;

    bool matchAndtriangulate(const cv::KeyPoint& kp1, const cv::KeyPoint& kp2, GeometricCamera* pOther,
                             Sophus::SE3f& Tcw1, Sophus::SE3f& Tcw2,
                             const float sigmaLevel1, const float sigmaLevel2,
                             Eigen::Vector3f& x3Dtriangulated) override;

private:
    inline Eigen::Vector2d projectImpl(const Eigen::Vector3d& Xc) const;
    inline Eigen::Vector3d bearingImpl(double u, double v) const;

    inline float width()  const { return mvParameters[0]; }
    inline float height() const { return mvParameters[1]; }
};

} // namespace ORB_SLAM3
