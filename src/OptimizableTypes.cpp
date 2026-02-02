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

#include "OptimizableTypes.h"

namespace ORB_SLAM3 {
    bool EdgeSE3ProjectXYZOnlyPose::read(std::istream& is){
        for (int i=0; i<2; i++){
            is >> _measurement[i];
        }
        for (int i=0; i<2; i++)
            for (int j=i; j<2; j++) {
                is >> information()(i,j);
                if (i!=j)
                    information()(j,i)=information()(i,j);
            }
        return true;
    }

    bool EdgeSE3ProjectXYZOnlyPose::write(std::ostream& os) const {

        for (int i=0; i<2; i++){
            os << measurement()[i] << " ";
        }

        for (int i=0; i<2; i++)
            for (int j=i; j<2; j++){
                os << " " <<  information()(i,j);
            }
        return os.good();
    }


    void EdgeSE3ProjectXYZOnlyPose::linearizeOplus() {
        g2o::VertexSE3Expmap * vi = static_cast<g2o::VertexSE3Expmap *>(_vertices[0]);
        Eigen::Vector3d xyz_trans = vi->estimate().map(Xw);

        double x = xyz_trans[0];
        double y = xyz_trans[1];
        double z = xyz_trans[2];

        Eigen::Matrix<double,3,6> SE3deriv;
        SE3deriv << 0.f, z,   -y, 1.f, 0.f, 0.f,
                     -z , 0.f, x, 0.f, 1.f, 0.f,
                     y ,  -x , 0.f, 0.f, 0.f, 1.f;

        _jacobianOplusXi = -pCamera->projectJac(xyz_trans) * SE3deriv;
    }

    bool EdgeSE3ProjectXYZOnlyPoseToBody::read(std::istream& is){
        for (int i=0; i<2; i++){
            is >> _measurement[i];
        }
        for (int i=0; i<2; i++)
            for (int j=i; j<2; j++) {
                is >> information()(i,j);
                if (i!=j)
                    information()(j,i)=information()(i,j);
            }
        return true;
    }

    bool EdgeSE3ProjectXYZOnlyPoseToBody::write(std::ostream& os) const {

        for (int i=0; i<2; i++){
            os << measurement()[i] << " ";
        }

        for (int i=0; i<2; i++)
            for (int j=i; j<2; j++){
                os << " " <<  information()(i,j);
            }
        return os.good();
    }

    void EdgeSE3ProjectXYZOnlyPoseToBody::linearizeOplus() {
        g2o::VertexSE3Expmap * vi = static_cast<g2o::VertexSE3Expmap *>(_vertices[0]);
        g2o::SE3Quat T_lw(vi->estimate());
        Eigen::Vector3d X_l = T_lw.map(Xw);
        Eigen::Vector3d X_r = mTrl.map(T_lw.map(Xw));

        double x_w = X_l[0];
        double y_w = X_l[1];
        double z_w = X_l[2];

        Eigen::Matrix<double,3,6> SE3deriv;
        SE3deriv << 0.f, z_w,   -y_w, 1.f, 0.f, 0.f,
                -z_w , 0.f, x_w, 0.f, 1.f, 0.f,
                y_w ,  -x_w , 0.f, 0.f, 0.f, 1.f;

        _jacobianOplusXi = -pCamera->projectJac(X_r) * mTrl.rotation().toRotationMatrix() * SE3deriv;
    }

    EdgeSE3ProjectXYZ::EdgeSE3ProjectXYZ() : BaseBinaryEdge<2, Eigen::Vector2d, g2o::VertexSBAPointXYZ, g2o::VertexSE3Expmap>() {
    }

    bool EdgeSE3ProjectXYZ::read(std::istream& is){
        for (int i=0; i<2; i++){
            is >> _measurement[i];
        }
        for (int i=0; i<2; i++)
            for (int j=i; j<2; j++) {
                is >> information()(i,j);
                if (i!=j)
                    information()(j,i)=information()(i,j);
            }
        return true;
    }

    bool EdgeSE3ProjectXYZ::write(std::ostream& os) const {

        for (int i=0; i<2; i++){
            os << measurement()[i] << " ";
        }

        for (int i=0; i<2; i++)
            for (int j=i; j<2; j++){
                os << " " <<  information()(i,j);
            }
        return os.good();
    }


    void EdgeSE3ProjectXYZ::linearizeOplus() {
        g2o::VertexSE3Expmap * vj = static_cast<g2o::VertexSE3Expmap *>(_vertices[1]);
        g2o::SE3Quat T(vj->estimate());
        g2o::VertexSBAPointXYZ* vi = static_cast<g2o::VertexSBAPointXYZ*>(_vertices[0]);
        Eigen::Vector3d xyz = vi->estimate();
        Eigen::Vector3d xyz_trans = T.map(xyz);

        double x = xyz_trans[0];
        double y = xyz_trans[1];
        double z = xyz_trans[2];

        auto projectJac = -pCamera->projectJac(xyz_trans);

        _jacobianOplusXi =  projectJac * T.rotation().toRotationMatrix();

        Eigen::Matrix<double,3,6> SE3deriv;
        SE3deriv << 0.f, z,   -y, 1.f, 0.f, 0.f,
                -z , 0.f, x, 0.f, 1.f, 0.f,
                y ,  -x , 0.f, 0.f, 0.f, 1.f;

        _jacobianOplusXj = projectJac * SE3deriv;
    }

    EdgeSE3ProjectXYZToBody::EdgeSE3ProjectXYZToBody() : BaseBinaryEdge<2, Eigen::Vector2d, g2o::VertexSBAPointXYZ, g2o::VertexSE3Expmap>() {
    }

    bool EdgeSE3ProjectXYZToBody::read(std::istream& is){
        for (int i=0; i<2; i++){
            is >> _measurement[i];
        }
        for (int i=0; i<2; i++)
            for (int j=i; j<2; j++) {
                is >> information()(i,j);
                if (i!=j)
                    information()(j,i)=information()(i,j);
            }
        return true;
    }

    bool EdgeSE3ProjectXYZToBody::write(std::ostream& os) const {

        for (int i=0; i<2; i++){
            os << measurement()[i] << " ";
        }

        for (int i=0; i<2; i++)
            for (int j=i; j<2; j++){
                os << " " <<  information()(i,j);
            }
        return os.good();
    }


    void EdgeSE3ProjectXYZToBody::linearizeOplus() {
        g2o::VertexSE3Expmap * vj = static_cast<g2o::VertexSE3Expmap *>(_vertices[1]);
        g2o::SE3Quat T_lw(vj->estimate());
        g2o::SE3Quat T_rw = mTrl * T_lw;
        g2o::VertexSBAPointXYZ* vi = static_cast<g2o::VertexSBAPointXYZ*>(_vertices[0]);
        Eigen::Vector3d X_w = vi->estimate();
        Eigen::Vector3d X_l = T_lw.map(X_w);
        Eigen::Vector3d X_r = mTrl.map(T_lw.map(X_w));

        _jacobianOplusXi =  -pCamera->projectJac(X_r) * T_rw.rotation().toRotationMatrix();

        double x = X_l[0];
        double y = X_l[1];
        double z = X_l[2];

        Eigen::Matrix<double,3,6> SE3deriv;
        SE3deriv << 0.f, z,   -y, 1.f, 0.f, 0.f,
                -z , 0.f, x, 0.f, 1.f, 0.f,
                y ,  -x , 0.f, 0.f, 0.f, 1.f;

        _jacobianOplusXj = -pCamera->projectJac(X_r) * mTrl.rotation().toRotationMatrix() * SE3deriv;
    }


    VertexSim3Expmap::VertexSim3Expmap() : BaseVertex<7, g2o::Sim3>()
    {
        _marginalized=false;
        _fix_scale = false;
    }

    bool VertexSim3Expmap::read(std::istream& is)
    {
        g2o::Vector7d cam2world;
        for (int i=0; i<6; i++){
            is >> cam2world[i];
        }
        is >> cam2world[6];

        float nextParam;
        for(size_t i = 0; i < pCamera1->size(); i++){
            is >> nextParam;
            pCamera1->setParameter(nextParam,i);
        }

        for(size_t i = 0; i < pCamera2->size(); i++){
            is >> nextParam;
            pCamera2->setParameter(nextParam,i);
        }

        setEstimate(g2o::Sim3(cam2world).inverse());
        return true;
    }

    bool VertexSim3Expmap::write(std::ostream& os) const
    {
        g2o::Sim3 cam2world(estimate().inverse());
        g2o::Vector7d lv=cam2world.log();
        for (int i=0; i<7; i++){
            os << lv[i] << " ";
        }

        for(size_t i = 0; i < pCamera1->size(); i++){
            os << pCamera1->getParameter(i) << " ";
        }

        for(size_t i = 0; i < pCamera2->size(); i++){
            os << pCamera2->getParameter(i) << " ";
        }

        return os.good();
    }

    EdgeSim3ProjectXYZ::EdgeSim3ProjectXYZ() :
            g2o::BaseBinaryEdge<2, Eigen::Vector2d, g2o::VertexSBAPointXYZ, VertexSim3Expmap>()
    {
    }

    bool EdgeSim3ProjectXYZ::read(std::istream& is)
    {
        for (int i=0; i<2; i++)
        {
            is >> _measurement[i];
        }

        for (int i=0; i<2; i++)
            for (int j=i; j<2; j++) {
                is >> information()(i,j);
                if (i!=j)
                    information()(j,i)=information()(i,j);
            }
        return true;
    }

    bool EdgeSim3ProjectXYZ::write(std::ostream& os) const
    {
        for (int i=0; i<2; i++){
            os  << _measurement[i] << " ";
        }

        for (int i=0; i<2; i++)
            for (int j=i; j<2; j++){
                os << " " <<  information()(i,j);
            }
        return os.good();
    }

    EdgeInverseSim3ProjectXYZ::EdgeInverseSim3ProjectXYZ() :
            g2o::BaseBinaryEdge<2, Eigen::Vector2d, g2o::VertexSBAPointXYZ, VertexSim3Expmap>()
    {
    }

    bool EdgeInverseSim3ProjectXYZ::read(std::istream& is)
    {
        for (int i=0; i<2; i++)
        {
            is >> _measurement[i];
        }

        for (int i=0; i<2; i++)
            for (int j=i; j<2; j++) {
                is >> information()(i,j);
                if (i!=j)
                    information()(j,i)=information()(i,j);
            }
        return true;
    }

    bool EdgeInverseSim3ProjectXYZ::write(std::ostream& os) const
    {
        for (int i=0; i<2; i++){
            os  << _measurement[i] << " ";
        }

        for (int i=0; i<2; i++)
            for (int j=i; j<2; j++){
                os << " " <<  information()(i,j);
            }
        return os.good();
    }

    // ==================== Equirectangular pixel-space edge implementations (Stella-vslam aligned) ====================

    // Helper: Jacobian of equirectangular projection (stella-vslam aligned)
    // Projection: theta = atan2(x,z), phi = -asin(y/L)
    //             u = cols*(0.5 + theta/(2*PI)), v = rows*(0.5 - phi/PI)
    // This returns d(pred)/d(Xc), i.e., d(u,v)/d(x,y,z)
    static Eigen::Matrix<double, 2, 3> projectEquirectJac(const Eigen::Vector3d& Xc, double cols, double rows) {
        const double x = Xc(0), y = Xc(1), z = Xc(2);
        const double L = Xc.norm();
        const double L2 = L * L;
        const double xz2 = x * x + z * z;
        
        if (L < 1e-8 || xz2 < 1e-8) {
            return Eigen::Matrix<double, 2, 3>::Zero();
        }
        
        const double sqrt_xz2 = std::sqrt(xz2);
        
        Eigen::Matrix<double, 2, 3> J;
        // du/d(x,y,z): d(cols*(0.5 + atan2(x,z)/(2*PI)))/d(x,y,z)
        J(0, 0) = (cols / (2.0 * M_PI)) * z / xz2;
        J(0, 1) = 0.0;
        J(0, 2) = -(cols / (2.0 * M_PI)) * x / xz2;
        
        // dv/d(x,y,z): d(rows*(0.5 + asin(y/L)/PI))/d(x,y,z)
        // v = rows*(0.5 - phi/PI) where phi = -asin(y/L)
        // so v = rows*(0.5 + asin(y/L)/PI)
        // d(asin(y/L))/d(y) = sqrt(x^2+z^2)/L^2  (positive)
        // d(asin(y/L))/d(x) = -xy/(L^2*sqrt(x^2+z^2))  (negative when xy>0)
        // d(asin(y/L))/d(z) = -yz/(L^2*sqrt(x^2+z^2))  (negative when yz>0)
        J(1, 0) = -(rows / M_PI) * x * y / (L2 * sqrt_xz2);
        J(1, 1) = (rows / M_PI) * sqrt_xz2 / L2;
        J(1, 2) = -(rows / M_PI) * z * y / (L2 * sqrt_xz2);
        
        return J;
    }

    bool EdgeSE3ProjectEquirectOnlyPose::read(std::istream& is) {
        for (int i = 0; i < 2; i++) {
            is >> _measurement[i];
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                is >> information()(i, j);
                if (i != j) information()(j, i) = information()(i, j);
            }
        return true;
    }

    bool EdgeSE3ProjectEquirectOnlyPose::write(std::ostream& os) const {
        for (int i = 0; i < 2; i++) {
            os << measurement()[i] << " ";
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                os << " " << information()(i, j);
            }
        return os.good();
    }

    void EdgeSE3ProjectEquirectOnlyPose::linearizeOplus() {
        g2o::VertexSE3Expmap* vi = static_cast<g2o::VertexSE3Expmap*>(_vertices[0]);
        Eigen::Vector3d Xc = vi->estimate().map(Xw);
        
        double x = Xc[0], y = Xc[1], z = Xc[2];
        
        Eigen::Matrix<double, 3, 6> SE3deriv;
        SE3deriv << 0.0, z, -y, 1.0, 0.0, 0.0,
                    -z, 0.0, x, 0.0, 1.0, 0.0,
                    y, -x, 0.0, 0.0, 0.0, 1.0;
        
        _jacobianOplusXi = -projectEquirectJac(Xc, cols, rows) * SE3deriv;
    }

    bool EdgeSE3ProjectEquirectOnlyPoseToBody::read(std::istream& is) {
        for (int i = 0; i < 2; i++) {
            is >> _measurement[i];
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                is >> information()(i, j);
                if (i != j) information()(j, i) = information()(i, j);
            }
        return true;
    }

    bool EdgeSE3ProjectEquirectOnlyPoseToBody::write(std::ostream& os) const {
        for (int i = 0; i < 2; i++) {
            os << measurement()[i] << " ";
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                os << " " << information()(i, j);
            }
        return os.good();
    }

    void EdgeSE3ProjectEquirectOnlyPoseToBody::linearizeOplus() {
        g2o::VertexSE3Expmap* vi = static_cast<g2o::VertexSE3Expmap*>(_vertices[0]);
        g2o::SE3Quat T_lw(vi->estimate());
        Eigen::Vector3d X_l = T_lw.map(Xw);
        Eigen::Vector3d Xc = mTrl.map(X_l);
        
        double x = X_l[0], y = X_l[1], z = X_l[2];
        
        Eigen::Matrix<double, 3, 6> SE3deriv;
        SE3deriv << 0.0, z, -y, 1.0, 0.0, 0.0,
                    -z, 0.0, x, 0.0, 1.0, 0.0,
                    y, -x, 0.0, 0.0, 0.0, 1.0;
        
        _jacobianOplusXi = -projectEquirectJac(Xc, cols, rows) * mTrl.rotation().toRotationMatrix() * SE3deriv;
    }

    EdgeSE3ProjectEquirect::EdgeSE3ProjectEquirect()
        : BaseBinaryEdge<2, Eigen::Vector2d, g2o::VertexSBAPointXYZ, g2o::VertexSE3Expmap>() {
    }

    bool EdgeSE3ProjectEquirect::read(std::istream& is) {
        for (int i = 0; i < 2; i++) {
            is >> _measurement[i];
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                is >> information()(i, j);
                if (i != j) information()(j, i) = information()(i, j);
            }
        return true;
    }

    bool EdgeSE3ProjectEquirect::write(std::ostream& os) const {
        for (int i = 0; i < 2; i++) {
            os << measurement()[i] << " ";
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                os << " " << information()(i, j);
            }
        return os.good();
    }

    void EdgeSE3ProjectEquirect::linearizeOplus() {
        g2o::VertexSE3Expmap* vj = static_cast<g2o::VertexSE3Expmap*>(_vertices[1]);
        g2o::SE3Quat T(vj->estimate());
        g2o::VertexSBAPointXYZ* vi = static_cast<g2o::VertexSBAPointXYZ*>(_vertices[0]);
        Eigen::Vector3d xyz = vi->estimate();
        Eigen::Vector3d Xc = T.map(xyz);
        
        double x = Xc[0], y = Xc[1], z = Xc[2];
        
        auto projJac = -projectEquirectJac(Xc, cols, rows);
        
        Eigen::Matrix<double, 3, 6> SE3deriv;
        SE3deriv << 0.0, z, -y, 1.0, 0.0, 0.0,
                    -z, 0.0, x, 0.0, 1.0, 0.0,
                    y, -x, 0.0, 0.0, 0.0, 1.0;
        
        _jacobianOplusXi = projJac * T.rotation().toRotationMatrix();
        _jacobianOplusXj = projJac * SE3deriv;
    }

    EdgeSE3ProjectEquirectToBody::EdgeSE3ProjectEquirectToBody()
        : BaseBinaryEdge<2, Eigen::Vector2d, g2o::VertexSBAPointXYZ, g2o::VertexSE3Expmap>() {
    }

    bool EdgeSE3ProjectEquirectToBody::read(std::istream& is) {
        for (int i = 0; i < 2; i++) {
            is >> _measurement[i];
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                is >> information()(i, j);
                if (i != j) information()(j, i) = information()(i, j);
            }
        return true;
    }

    bool EdgeSE3ProjectEquirectToBody::write(std::ostream& os) const {
        for (int i = 0; i < 2; i++) {
            os << measurement()[i] << " ";
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                os << " " << information()(i, j);
            }
        return os.good();
    }

    void EdgeSE3ProjectEquirectToBody::linearizeOplus() {
        g2o::VertexSE3Expmap* vj = static_cast<g2o::VertexSE3Expmap*>(_vertices[1]);
        g2o::SE3Quat T(vj->estimate());
        g2o::VertexSBAPointXYZ* vi = static_cast<g2o::VertexSBAPointXYZ*>(_vertices[0]);
        Eigen::Vector3d xyz = vi->estimate();
        Eigen::Vector3d X_l = T.map(xyz);
        Eigen::Vector3d Xc = mTrl.map(X_l);
        
        double x = X_l[0], y = X_l[1], z = X_l[2];
        
        auto projJac = -projectEquirectJac(Xc, cols, rows);
        Eigen::Matrix3d Rrl = mTrl.rotation().toRotationMatrix();
        
        Eigen::Matrix<double, 3, 6> SE3deriv;
        SE3deriv << 0.0, z, -y, 1.0, 0.0, 0.0,
                    -z, 0.0, x, 0.0, 1.0, 0.0,
                    y, -x, 0.0, 0.0, 0.0, 1.0;
        
        _jacobianOplusXi = projJac * Rrl * T.rotation().toRotationMatrix();
        _jacobianOplusXj = projJac * Rrl * SE3deriv;
    }

    // ==================== Bearing-based edge implementations (deprecated) ====================

    bool EdgeSE3ProjectBearingOnlyPose::read(std::istream& is) {
        for (int i = 0; i < 3; i++) {
            is >> _measurement[i];
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                is >> information()(i, j);
                if (i != j)
                    information()(j, i) = information()(i, j);
            }
        return true;
    }

    bool EdgeSE3ProjectBearingOnlyPose::write(std::ostream& os) const {
        for (int i = 0; i < 3; i++) {
            os << measurement()[i] << " ";
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                os << " " << information()(i, j);
            }
        return os.good();
    }

    void EdgeSE3ProjectBearingOnlyPose::linearizeOplus() {
        g2o::VertexSE3Expmap* vi = static_cast<g2o::VertexSE3Expmap*>(_vertices[0]);
        Eigen::Vector3d Xc = vi->estimate().map(Xw);

        double x = Xc[0];
        double y = Xc[1];
        double z = Xc[2];
        double norm = Xc.norm();

        if (norm < 1e-8) {
            _jacobianOplusXi.setZero();
            return;
        }

        // SE3 perturbation derivative: d(Xc)/d(delta_xi)
        Eigen::Matrix<double, 3, 6> SE3deriv;
        SE3deriv << 0.0,  z,   -y, 1.0, 0.0, 0.0,
                    -z,  0.0,   x, 0.0, 1.0, 0.0,
                     y,   -x, 0.0, 0.0, 0.0, 1.0;

        // Normalization Jacobian: d(b)/d(Xc) = (I - b*b^T) / ||Xc||
        Eigen::Vector3d b_pred = Xc / norm;
        Eigen::Matrix3d Jnorm = (Eigen::Matrix3d::Identity() - b_pred * b_pred.transpose()) / norm;

        // Tangent plane projection: d(e)/d(b) = (I - b_obs*b_obs^T)[:2,:]
        const Eigen::Vector3d& b_obs = _measurement;
        Eigen::Matrix3d P = Eigen::Matrix3d::Identity() - b_obs * b_obs.transpose();
        Eigen::Matrix<double, 2, 3> JprojTangent = P.topRows<2>();

        // Chain rule
        _jacobianOplusXi = JprojTangent * Jnorm * SE3deriv;
    }

    bool EdgeSE3ProjectBearingOnlyPoseToBody::read(std::istream& is) {
        for (int i = 0; i < 3; i++) {
            is >> _measurement[i];
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                is >> information()(i, j);
                if (i != j)
                    information()(j, i) = information()(i, j);
            }
        return true;
    }

    bool EdgeSE3ProjectBearingOnlyPoseToBody::write(std::ostream& os) const {
        for (int i = 0; i < 3; i++) {
            os << measurement()[i] << " ";
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                os << " " << information()(i, j);
            }
        return os.good();
    }

    void EdgeSE3ProjectBearingOnlyPoseToBody::linearizeOplus() {
        g2o::VertexSE3Expmap* vi = static_cast<g2o::VertexSE3Expmap*>(_vertices[0]);
        g2o::SE3Quat T_lw(vi->estimate());
        Eigen::Vector3d X_l = T_lw.map(Xw);
        Eigen::Vector3d Xc = mTrl.map(X_l);

        double x_l = X_l[0];
        double y_l = X_l[1];
        double z_l = X_l[2];
        double norm = Xc.norm();

        if (norm < 1e-8) {
            _jacobianOplusXi.setZero();
            return;
        }

        Eigen::Matrix<double, 3, 6> SE3deriv;
        SE3deriv << 0.0, z_l,  -y_l, 1.0, 0.0, 0.0,
                   -z_l, 0.0,   x_l, 0.0, 1.0, 0.0,
                    y_l, -x_l,  0.0, 0.0, 0.0, 1.0;

        Eigen::Vector3d b_pred = Xc / norm;
        Eigen::Matrix3d Jnorm = (Eigen::Matrix3d::Identity() - b_pred * b_pred.transpose()) / norm;

        const Eigen::Vector3d& b_obs = _measurement;
        Eigen::Matrix3d P = Eigen::Matrix3d::Identity() - b_obs * b_obs.transpose();
        Eigen::Matrix<double, 2, 3> JprojTangent = P.topRows<2>();

        _jacobianOplusXi = JprojTangent * Jnorm * mTrl.rotation().toRotationMatrix() * SE3deriv;
    }

    EdgeSE3ProjectBearing::EdgeSE3ProjectBearing()
        : BaseBinaryEdge<2, Eigen::Vector3d, g2o::VertexSBAPointXYZ, g2o::VertexSE3Expmap>() {
    }

    bool EdgeSE3ProjectBearing::read(std::istream& is) {
        for (int i = 0; i < 3; i++) {
            is >> _measurement[i];
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                is >> information()(i, j);
                if (i != j)
                    information()(j, i) = information()(i, j);
            }
        return true;
    }

    bool EdgeSE3ProjectBearing::write(std::ostream& os) const {
        for (int i = 0; i < 3; i++) {
            os << measurement()[i] << " ";
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                os << " " << information()(i, j);
            }
        return os.good();
    }

    void EdgeSE3ProjectBearing::linearizeOplus() {
        g2o::VertexSE3Expmap* vPose = static_cast<g2o::VertexSE3Expmap*>(_vertices[1]);
        g2o::VertexSBAPointXYZ* vPoint = static_cast<g2o::VertexSBAPointXYZ*>(_vertices[0]);

        Eigen::Vector3d Pw = vPoint->estimate();
        g2o::SE3Quat T(vPose->estimate());
        Eigen::Vector3d Xc = T.map(Pw);

        double x = Xc[0];
        double y = Xc[1];
        double z = Xc[2];
        double norm = Xc.norm();

        if (norm < 1e-8) {
            _jacobianOplusXi.setZero();
            _jacobianOplusXj.setZero();
            return;
        }

        Eigen::Vector3d b_pred = Xc / norm;
        Eigen::Matrix3d Jnorm = (Eigen::Matrix3d::Identity() - b_pred * b_pred.transpose()) / norm;

        const Eigen::Vector3d& b_obs = _measurement;
        Eigen::Matrix3d P = Eigen::Matrix3d::Identity() - b_obs * b_obs.transpose();
        Eigen::Matrix<double, 2, 3> JprojTangent = P.topRows<2>();

        // Jacobian w.r.t. point: d(Xc)/d(Pw) = R
        _jacobianOplusXi = JprojTangent * Jnorm * T.rotation().toRotationMatrix();

        // Jacobian w.r.t. pose
        Eigen::Matrix<double, 3, 6> SE3deriv;
        SE3deriv << 0.0,  z,   -y, 1.0, 0.0, 0.0,
                    -z,  0.0,   x, 0.0, 1.0, 0.0,
                     y,   -x, 0.0, 0.0, 0.0, 1.0;
        _jacobianOplusXj = JprojTangent * Jnorm * SE3deriv;
    }

    EdgeSE3ProjectBearingToBody::EdgeSE3ProjectBearingToBody()
        : BaseBinaryEdge<2, Eigen::Vector3d, g2o::VertexSBAPointXYZ, g2o::VertexSE3Expmap>() {
    }

    bool EdgeSE3ProjectBearingToBody::read(std::istream& is) {
        for (int i = 0; i < 3; i++) {
            is >> _measurement[i];
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                is >> information()(i, j);
                if (i != j)
                    information()(j, i) = information()(i, j);
            }
        return true;
    }

    bool EdgeSE3ProjectBearingToBody::write(std::ostream& os) const {
        for (int i = 0; i < 3; i++) {
            os << measurement()[i] << " ";
        }
        for (int i = 0; i < 2; i++)
            for (int j = i; j < 2; j++) {
                os << " " << information()(i, j);
            }
        return os.good();
    }

    void EdgeSE3ProjectBearingToBody::linearizeOplus() {
        g2o::VertexSE3Expmap* vPose = static_cast<g2o::VertexSE3Expmap*>(_vertices[1]);
        g2o::VertexSBAPointXYZ* vPoint = static_cast<g2o::VertexSBAPointXYZ*>(_vertices[0]);

        Eigen::Vector3d Pw = vPoint->estimate();
        g2o::SE3Quat T_lw(vPose->estimate());
        g2o::SE3Quat T_rw = mTrl * T_lw;
        Eigen::Vector3d X_l = T_lw.map(Pw);
        Eigen::Vector3d Xc = mTrl.map(X_l);

        double x_l = X_l[0];
        double y_l = X_l[1];
        double z_l = X_l[2];
        double norm = Xc.norm();

        if (norm < 1e-8) {
            _jacobianOplusXi.setZero();
            _jacobianOplusXj.setZero();
            return;
        }

        Eigen::Vector3d b_pred = Xc / norm;
        Eigen::Matrix3d Jnorm = (Eigen::Matrix3d::Identity() - b_pred * b_pred.transpose()) / norm;

        const Eigen::Vector3d& b_obs = _measurement;
        Eigen::Matrix3d P = Eigen::Matrix3d::Identity() - b_obs * b_obs.transpose();
        Eigen::Matrix<double, 2, 3> JprojTangent = P.topRows<2>();

        // Jacobian w.r.t. point
        _jacobianOplusXi = JprojTangent * Jnorm * T_rw.rotation().toRotationMatrix();

        // Jacobian w.r.t. pose
        Eigen::Matrix<double, 3, 6> SE3deriv;
        SE3deriv << 0.0, z_l,  -y_l, 1.0, 0.0, 0.0,
                   -z_l, 0.0,   x_l, 0.0, 1.0, 0.0,
                    y_l, -x_l,  0.0, 0.0, 0.0, 1.0;
        _jacobianOplusXj = JprojTangent * Jnorm * mTrl.rotation().toRotationMatrix() * SE3deriv;
    }

}
