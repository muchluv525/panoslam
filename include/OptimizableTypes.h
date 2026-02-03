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

#ifndef ORB_SLAM3_OPTIMIZABLETYPES_H
#define ORB_SLAM3_OPTIMIZABLETYPES_H

#include "Thirdparty/g2o/g2o/core/base_unary_edge.h"
#include <Thirdparty/g2o/g2o/types/types_six_dof_expmap.h>
#include <Thirdparty/g2o/g2o/types/sim3.h>

#include <Eigen/Geometry>
#include <cmath>
#include <include/CameraModels/GeometricCamera.h>


namespace ORB_SLAM3 {
inline bool IsEquirect(const GeometricCamera* cam)
{
    return cam && (cam->GetType() == GeometricCamera::CAM_EQUIRECTANGULAR);
}

inline double WrapToHalfRange(double du, double W)
{
    if (W <= 0.0) return du;

    // Bring into (-W, W)
    du = std::fmod(du, W);

    // Choose the shortest delta in [-W/2, W/2]
    if (du >  0.5 * W) du -= W;
    if (du < -0.5 * W) du += W;
    return du;
}

inline double WrapDuIfEquirect(double du, GeometricCamera* cam)
{
    if(!IsEquirect(cam)) return du;

    const double W = cam->getParameter(0); // equirect: param[0]=width
    return WrapToHalfRange(du, W);
}

class  EdgeSE3ProjectXYZOnlyPose: public  g2o::BaseUnaryEdge<2, Eigen::Vector2d, g2o::VertexSE3Expmap>{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    EdgeSE3ProjectXYZOnlyPose(){}

    bool read(std::istream& is);

    bool write(std::ostream& os) const;

    void computeError()  {
        const g2o::VertexSE3Expmap* v1 = static_cast<const g2o::VertexSE3Expmap*>(_vertices[0]);
        Eigen::Vector2d obs(_measurement);
        _error = obs - pCamera->project(v1->estimate().map(Xw));
        _error[0] = WrapDuIfEquirect(_error[0], pCamera);
    }

    bool isDepthPositive() {
        const g2o::VertexSE3Expmap* v1 = static_cast<const g2o::VertexSE3Expmap*>(_vertices[0]);
        if(IsEquirect(pCamera)) return true;
        return (v1->estimate().map(Xw))(2) > 0.0;
    }


    virtual void linearizeOplus();

    Eigen::Vector3d Xw;
    GeometricCamera* pCamera;
};

class  EdgeSE3ProjectXYZOnlyPoseToBody: public  g2o::BaseUnaryEdge<2, Eigen::Vector2d, g2o::VertexSE3Expmap>{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    EdgeSE3ProjectXYZOnlyPoseToBody(){}

    bool read(std::istream& is);

    bool write(std::ostream& os) const;

    void computeError()  {
        const g2o::VertexSE3Expmap* v1 = static_cast<const g2o::VertexSE3Expmap*>(_vertices[0]);
        Eigen::Vector2d obs(_measurement);
        _error = obs - pCamera->project((mTrl * v1->estimate()).map(Xw));
        _error[0] = WrapDuIfEquirect(_error[0], pCamera);
    }

    bool isDepthPositive() {
        const g2o::VertexSE3Expmap* v1 = static_cast<const g2o::VertexSE3Expmap*>(_vertices[0]);
        if(IsEquirect(pCamera)) return true;
        return ((mTrl * v1->estimate()).map(Xw))(2)>0.0;
    }


    virtual void linearizeOplus();

    Eigen::Vector3d Xw;
    GeometricCamera* pCamera;

    g2o::SE3Quat mTrl;
};

class  EdgeSE3ProjectXYZ: public  g2o::BaseBinaryEdge<2, Eigen::Vector2d, g2o::VertexSBAPointXYZ, g2o::VertexSE3Expmap>{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    EdgeSE3ProjectXYZ();

    bool read(std::istream& is);

    bool write(std::ostream& os) const;

    void computeError()  {
        const g2o::VertexSE3Expmap* v1 = static_cast<const g2o::VertexSE3Expmap*>(_vertices[1]);
        const g2o::VertexSBAPointXYZ* v2 = static_cast<const g2o::VertexSBAPointXYZ*>(_vertices[0]);
        Eigen::Vector2d obs(_measurement);
        _error = obs - pCamera->project(v1->estimate().map(v2->estimate()));
        _error[0] = WrapDuIfEquirect(_error[0], pCamera);
    }

    bool isDepthPositive() {
        const g2o::VertexSE3Expmap* v1 = static_cast<const g2o::VertexSE3Expmap*>(_vertices[1]);
        const g2o::VertexSBAPointXYZ* v2 = static_cast<const g2o::VertexSBAPointXYZ*>(_vertices[0]);
        if(IsEquirect(pCamera)) return true;
        return ((v1->estimate().map(v2->estimate()))(2)>0.0);
    }

    virtual void linearizeOplus();

    GeometricCamera* pCamera;
};

class  EdgeSE3ProjectXYZToBody: public  g2o::BaseBinaryEdge<2, Eigen::Vector2d, g2o::VertexSBAPointXYZ, g2o::VertexSE3Expmap>{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    EdgeSE3ProjectXYZToBody();

    bool read(std::istream& is);

    bool write(std::ostream& os) const;

    void computeError()  {
        const g2o::VertexSE3Expmap* v1 = static_cast<const g2o::VertexSE3Expmap*>(_vertices[1]);
        const g2o::VertexSBAPointXYZ* v2 = static_cast<const g2o::VertexSBAPointXYZ*>(_vertices[0]);
        Eigen::Vector2d obs(_measurement);
        _error = obs - pCamera->project((mTrl * v1->estimate()).map(v2->estimate()));
        _error[0] = WrapDuIfEquirect(_error[0], pCamera);
    }

    bool isDepthPositive() {
        const g2o::VertexSE3Expmap* v1 = static_cast<const g2o::VertexSE3Expmap*>(_vertices[1]);
        const g2o::VertexSBAPointXYZ* v2 = static_cast<const g2o::VertexSBAPointXYZ*>(_vertices[0]);
        if(IsEquirect(pCamera)) return true;
        return ((mTrl * v1->estimate()).map(v2->estimate()))(2)>0.0;
    }

    virtual void linearizeOplus();

    GeometricCamera* pCamera;
    g2o::SE3Quat mTrl;
};

class VertexSim3Expmap : public g2o::BaseVertex<7, g2o::Sim3>
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
    VertexSim3Expmap();
    virtual bool read(std::istream& is);
    virtual bool write(std::ostream& os) const;

    virtual void setToOriginImpl() {
        _estimate = g2o::Sim3();
    }

    virtual void oplusImpl(const double* update_)
    {
        Eigen::Map<g2o::Vector7d> update(const_cast<double*>(update_));

        if (_fix_scale)
            update[6] = 0;

        g2o::Sim3 s(update);
        setEstimate(s*estimate());
    }

    GeometricCamera* pCamera1, *pCamera2;

    bool _fix_scale;
};


class EdgeSim3ProjectXYZ : public  g2o::BaseBinaryEdge<2, Eigen::Vector2d, g2o::VertexSBAPointXYZ, ORB_SLAM3::VertexSim3Expmap>
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
    EdgeSim3ProjectXYZ();
    virtual bool read(std::istream& is);
    virtual bool write(std::ostream& os) const;

    void computeError()
    {
        const ORB_SLAM3::VertexSim3Expmap* v1 = static_cast<const ORB_SLAM3::VertexSim3Expmap*>(_vertices[1]);
        const g2o::VertexSBAPointXYZ* v2 = static_cast<const g2o::VertexSBAPointXYZ*>(_vertices[0]);

        Eigen::Vector2d obs(_measurement);
        _error = obs - v1->pCamera1->project(v1->estimate().map(v2->estimate()));
        _error[0] = WrapDuIfEquirect(_error[0], v1->pCamera1);
    }

    // virtual void linearizeOplus();

};

class EdgeInverseSim3ProjectXYZ : public  g2o::BaseBinaryEdge<2, Eigen::Vector2d,  g2o::VertexSBAPointXYZ, VertexSim3Expmap>
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
    EdgeInverseSim3ProjectXYZ();
    virtual bool read(std::istream& is);
    virtual bool write(std::ostream& os) const;

    void computeError()
    {
        const ORB_SLAM3::VertexSim3Expmap* v1 = static_cast<const ORB_SLAM3::VertexSim3Expmap*>(_vertices[1]);
        const g2o::VertexSBAPointXYZ* v2 = static_cast<const g2o::VertexSBAPointXYZ*>(_vertices[0]);

        Eigen::Vector2d obs(_measurement);
        _error = obs - v1->pCamera2->project((v1->estimate().inverse().map(v2->estimate())));
        _error[0] = WrapDuIfEquirect(_error[0], v1->pCamera2);
    }

    // virtual void linearizeOplus();

};

// ==================== Equirectangular pixel-space edges (Stella-vslam aligned) ====================
// These edges use pixel coordinates for equirectangular cameras.
// Error is computed in pixel space: obs_pixel - project(Xc)
// Projection: theta = atan2(x,z), phi = -asin(y/L) -> (u,v)

// Helper function: equirectangular projection (3D camera coords -> 2D pixel)
inline Eigen::Vector2d projectEquirect(const Eigen::Vector3d& Xc, double cols, double rows) {
    const double L = Xc.norm();
    if (L < 1e-8) return Eigen::Vector2d(cols / 2.0, rows / 2.0);

    const double theta = std::atan2(Xc(0), Xc(2));           // [-pi, pi]
    const double phi = -std::asin(Xc(1) / L);                // [-pi/2, pi/2]

    // u in [0, cols) (wrap at seam)
    double u = cols * (0.5 + theta / (2.0 * M_PI));
    if (cols > 0.0) {
        // theta=+pi yields u==cols; map to 0
        u = std::fmod(u, cols);
        if (u < 0.0) u += cols;
    }

    const double v = rows * (0.5 - phi / M_PI);

    return Eigen::Vector2d(u, v);
}

class EdgeSE3ProjectEquirectOnlyPose : public g2o::BaseUnaryEdge<2, Eigen::Vector2d, g2o::VertexSE3Expmap>
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    EdgeSE3ProjectEquirectOnlyPose() {}

    bool read(std::istream& is);
    bool write(std::ostream& os) const;

    void computeError() {
        const g2o::VertexSE3Expmap* v1 = static_cast<const g2o::VertexSE3Expmap*>(_vertices[0]);

        // Transform point to camera frame
        Eigen::Vector3d Xc = v1->estimate().map(Xw);
        
        // Project to pixel coordinates
        Eigen::Vector2d pred_pixel = projectEquirect(Xc, cols, rows);
        
        // Pixel-space error (stella-vslam aligned)
        _error = _measurement - pred_pixel;
        
        // Handle wrap-around at image boundary
        const double W = (cols > 0.0) ? cols : (pCamera ? pCamera->getParameter(0) : 0.0);

        _error[0] = WrapToHalfRange(_error[0], W);
}

    bool isDepthPositive() {
        return true;  // Equirectangular cameras don't enforce positive depth
    }

    virtual void linearizeOplus();

    Eigen::Vector3d Xw;           // 3D point in world coordinates
    GeometricCamera* pCamera;     // Camera pointer
    double cols, rows;            // Image dimensions
};

class EdgeSE3ProjectEquirectOnlyPoseToBody : public g2o::BaseUnaryEdge<2, Eigen::Vector2d, g2o::VertexSE3Expmap>
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    EdgeSE3ProjectEquirectOnlyPoseToBody() {}

    bool read(std::istream& is);
    bool write(std::ostream& os) const;

    void computeError() {
        const g2o::VertexSE3Expmap* v1 = static_cast<const g2o::VertexSE3Expmap*>(_vertices[0]);

        // Transform to body frame, then apply extrinsic
        Eigen::Vector3d Xc = (mTrl * v1->estimate()).map(Xw);
        
        // Project to pixel coordinates
        Eigen::Vector2d pred_pixel = projectEquirect(Xc, cols, rows);
        
        // Pixel-space error
        _error = _measurement - pred_pixel;
        
        // Handle wrap-around
        const double W = (cols > 0.0) ? cols : (pCamera ? pCamera->getParameter(0) : 0.0);

        _error[0] = WrapToHalfRange(_error[0], W);
}

    bool isDepthPositive() { return true; }

    virtual void linearizeOplus();

    Eigen::Vector3d Xw;
    GeometricCamera* pCamera;
    g2o::SE3Quat mTrl;
    double cols, rows;
};

class EdgeSE3ProjectEquirect : public g2o::BaseBinaryEdge<2, Eigen::Vector2d, g2o::VertexSBAPointXYZ, g2o::VertexSE3Expmap>
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    EdgeSE3ProjectEquirect();

    bool read(std::istream& is);
    bool write(std::ostream& os) const;

    void computeError() {
        const g2o::VertexSE3Expmap* vPose = static_cast<const g2o::VertexSE3Expmap*>(_vertices[1]);
        const g2o::VertexSBAPointXYZ* vPoint = static_cast<const g2o::VertexSBAPointXYZ*>(_vertices[0]);

        Eigen::Vector3d Xc = vPose->estimate().map(vPoint->estimate());
        
        // Project to pixel coordinates
        Eigen::Vector2d pred_pixel = projectEquirect(Xc, cols, rows);
        
        // Pixel-space error
        _error = _measurement - pred_pixel;
        
        // Handle wrap-around
        const double W = (cols > 0.0) ? cols : (pCamera ? pCamera->getParameter(0) : 0.0);

        _error[0] = WrapToHalfRange(_error[0], W);
}

    bool isDepthPositive() { return true; }

    virtual void linearizeOplus();

    GeometricCamera* pCamera;
    double cols, rows;
};

class EdgeSE3ProjectEquirectToBody : public g2o::BaseBinaryEdge<2, Eigen::Vector2d, g2o::VertexSBAPointXYZ, g2o::VertexSE3Expmap>
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    EdgeSE3ProjectEquirectToBody();

    bool read(std::istream& is);
    bool write(std::ostream& os) const;

    void computeError() {
        const g2o::VertexSE3Expmap* vPose = static_cast<const g2o::VertexSE3Expmap*>(_vertices[1]);
        const g2o::VertexSBAPointXYZ* vPoint = static_cast<const g2o::VertexSBAPointXYZ*>(_vertices[0]);

        Eigen::Vector3d Xc = (mTrl * vPose->estimate()).map(vPoint->estimate());
        
        // Project to pixel coordinates
        Eigen::Vector2d pred_pixel = projectEquirect(Xc, cols, rows);
        
        // Pixel-space error
        _error = _measurement - pred_pixel;
        
        // Handle wrap-around
        const double W = (cols > 0.0) ? cols : (pCamera ? pCamera->getParameter(0) : 0.0);

        _error[0] = WrapToHalfRange(_error[0], W);
}

    bool isDepthPositive() { return true; }

    virtual void linearizeOplus();

    GeometricCamera* pCamera;
    g2o::SE3Quat mTrl;
    double cols, rows;
};

// Keep old bearing-based edges for backward compatibility (deprecated)
class EdgeSE3ProjectBearingOnlyPose : public g2o::BaseUnaryEdge<2, Eigen::Vector3d, g2o::VertexSE3Expmap>
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    EdgeSE3ProjectBearingOnlyPose() {}

    bool read(std::istream& is);
    bool write(std::ostream& os) const;

    void computeError() {
        const g2o::VertexSE3Expmap* v1 = static_cast<const g2o::VertexSE3Expmap*>(_vertices[0]);

        // Transform point to camera frame
        Eigen::Vector3d Xc = v1->estimate().map(Xw);
        double norm = Xc.norm();
        if (norm < 1e-8) {
            _error.setZero();
            return;
        }

        // Predicted bearing (unit vector)
        Eigen::Vector3d pred_bearing = Xc / norm;

        // Observed bearing (measurement, already normalized)
        const Eigen::Vector3d& obs_bearing = _measurement;

        // Tangent plane error: project error onto plane perpendicular to obs_bearing
        Eigen::Vector3d raw_error = pred_bearing - obs_bearing;
        double radial_component = raw_error.dot(obs_bearing);
        Eigen::Vector3d tangent_error = raw_error - radial_component * obs_bearing;

        _error[0] = tangent_error[0];
        _error[1] = tangent_error[1];
    }

    bool isDepthPositive() {
        return true;  // Equirectangular cameras don't enforce positive depth
    }

    virtual void linearizeOplus();

    Eigen::Vector3d Xw;           // 3D point in world coordinates
    GeometricCamera* pCamera;     // Camera pointer (for type checking)
};

class EdgeSE3ProjectBearingOnlyPoseToBody : public g2o::BaseUnaryEdge<2, Eigen::Vector3d, g2o::VertexSE3Expmap>
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    EdgeSE3ProjectBearingOnlyPoseToBody() {}

    bool read(std::istream& is);
    bool write(std::ostream& os) const;

    void computeError() {
        const g2o::VertexSE3Expmap* v1 = static_cast<const g2o::VertexSE3Expmap*>(_vertices[0]);

        // Transform to body frame, then apply extrinsic
        Eigen::Vector3d Xc = (mTrl * v1->estimate()).map(Xw);
        double norm = Xc.norm();
        if (norm < 1e-8) {
            _error.setZero();
            return;
        }

        Eigen::Vector3d pred_bearing = Xc / norm;
        const Eigen::Vector3d& obs_bearing = _measurement;

        Eigen::Vector3d raw_error = pred_bearing - obs_bearing;
        double radial_component = raw_error.dot(obs_bearing);
        Eigen::Vector3d tangent_error = raw_error - radial_component * obs_bearing;

        _error[0] = tangent_error[0];
        _error[1] = tangent_error[1];
    }

    bool isDepthPositive() { return true; }

    virtual void linearizeOplus();

    Eigen::Vector3d Xw;
    GeometricCamera* pCamera;
    g2o::SE3Quat mTrl;  // Transform from left to right camera
};

class EdgeSE3ProjectBearing : public g2o::BaseBinaryEdge<2, Eigen::Vector3d, g2o::VertexSBAPointXYZ, g2o::VertexSE3Expmap>
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    EdgeSE3ProjectBearing();

    bool read(std::istream& is);
    bool write(std::ostream& os) const;

    void computeError() {
        const g2o::VertexSE3Expmap* vPose = static_cast<const g2o::VertexSE3Expmap*>(_vertices[1]);
        const g2o::VertexSBAPointXYZ* vPoint = static_cast<const g2o::VertexSBAPointXYZ*>(_vertices[0]);

        Eigen::Vector3d Xc = vPose->estimate().map(vPoint->estimate());
        double norm = Xc.norm();
        if (norm < 1e-8) {
            _error.setZero();
            return;
        }

        Eigen::Vector3d pred_bearing = Xc / norm;
        const Eigen::Vector3d& obs_bearing = _measurement;

        Eigen::Vector3d raw_error = pred_bearing - obs_bearing;
        double radial_component = raw_error.dot(obs_bearing);
        Eigen::Vector3d tangent_error = raw_error - radial_component * obs_bearing;

        _error[0] = tangent_error[0];
        _error[1] = tangent_error[1];
    }

    bool isDepthPositive() { return true; }

    virtual void linearizeOplus();

    GeometricCamera* pCamera;
};

class EdgeSE3ProjectBearingToBody : public g2o::BaseBinaryEdge<2, Eigen::Vector3d, g2o::VertexSBAPointXYZ, g2o::VertexSE3Expmap>
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    EdgeSE3ProjectBearingToBody();

    bool read(std::istream& is);
    bool write(std::ostream& os) const;

    void computeError() {
        const g2o::VertexSE3Expmap* vPose = static_cast<const g2o::VertexSE3Expmap*>(_vertices[1]);
        const g2o::VertexSBAPointXYZ* vPoint = static_cast<const g2o::VertexSBAPointXYZ*>(_vertices[0]);

        Eigen::Vector3d Xc = (mTrl * vPose->estimate()).map(vPoint->estimate());
        double norm = Xc.norm();
        if (norm < 1e-8) {
            _error.setZero();
            return;
        }

        Eigen::Vector3d pred_bearing = Xc / norm;
        const Eigen::Vector3d& obs_bearing = _measurement;

        Eigen::Vector3d raw_error = pred_bearing - obs_bearing;
        double radial_component = raw_error.dot(obs_bearing);
        Eigen::Vector3d tangent_error = raw_error - radial_component * obs_bearing;

        _error[0] = tangent_error[0];
        _error[1] = tangent_error[1];
    }

    bool isDepthPositive() { return true; }

    virtual void linearizeOplus();

    GeometricCamera* pCamera;
    g2o::SE3Quat mTrl;
};

}

#endif //ORB_SLAM3_OPTIMIZABLETYPES_H
