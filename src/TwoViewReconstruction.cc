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

#include "TwoViewReconstruction.h"

#include "Converter.h"
#include "GeometricTools.h"

#include "Thirdparty/DBoW2/DUtils/Random.h"

#include<thread>
#include "Essential5ptBearings.h"  
#include <Eigen/Dense>
#include <limits>
#include <numeric>
#include <algorithm>
#include <cmath>
#include <random>
#include <unordered_set>


using namespace std;
namespace ORB_SLAM3
{
    TwoViewReconstruction::TwoViewReconstruction(const Eigen::Matrix3f& k, float sigma, int iterations)
    {
        mK = k;

        mSigma = sigma;
        mSigma2 = sigma*sigma;
        mMaxIterations = iterations;
    }

    bool TwoViewReconstruction::Reconstruct(const std::vector<cv::KeyPoint>& vKeys1, const std::vector<cv::KeyPoint>& vKeys2, const vector<int> &vMatches12,
                                             Sophus::SE3f &T21, vector<cv::Point3f> &vP3D, vector<bool> &vbTriangulated)
    {
        mvKeys1.clear();
        mvKeys2.clear();

        mvKeys1 = vKeys1;
        mvKeys2 = vKeys2;

        // Fill structures with current keypoints and matches with reference frame
        // Reference Frame: 1, Current Frame: 2
        mvMatches12.clear();
        mvMatches12.reserve(mvKeys2.size());
        mvbMatched1.resize(mvKeys1.size());
        for(size_t i=0, iend=vMatches12.size();i<iend; i++)
        {
            if(vMatches12[i]>=0)
            {
                mvMatches12.push_back(make_pair(i,vMatches12[i]));
                mvbMatched1[i]=true;
            }
            else
                mvbMatched1[i]=false;
        }

        const int N = mvMatches12.size();

        // Indices for minimum set selection
        vector<size_t> vAllIndices;
        vAllIndices.reserve(N);
        vector<size_t> vAvailableIndices;

        for(int i=0; i<N; i++)
        {
            vAllIndices.push_back(i);
        }

        // Generate sets of 8 points for each RANSAC iteration
        mvSets = vector< vector<size_t> >(mMaxIterations,vector<size_t>(8,0));

        DUtils::Random::SeedRandOnce(0);

        for(int it=0; it<mMaxIterations; it++)
        {
            vAvailableIndices = vAllIndices;

            // Select a minimum set
            for(size_t j=0; j<8; j++)
            {
                int randi = DUtils::Random::RandomInt(0,vAvailableIndices.size()-1);
                int idx = vAvailableIndices[randi];

                mvSets[it][j] = idx;

                vAvailableIndices[randi] = vAvailableIndices.back();
                vAvailableIndices.pop_back();
            }
        }

        // Launch threads to compute in parallel a fundamental matrix and a homography
        vector<bool> vbMatchesInliersH, vbMatchesInliersF;
        float SH, SF;
        Eigen::Matrix3f H, F;

        thread threadH(&TwoViewReconstruction::FindHomography,this,ref(vbMatchesInliersH), ref(SH), ref(H));
        thread threadF(&TwoViewReconstruction::FindFundamental,this,ref(vbMatchesInliersF), ref(SF), ref(F));

        // Wait until both threads have finished
        threadH.join();
        threadF.join();

        // Compute ratio of scores
        if(SH+SF == 0.f) return false;
        float RH = SH/(SH+SF);

        float minParallax = 1.0;

        // Try to reconstruct from homography or fundamental depending on the ratio (0.40-0.45)
        if(RH>0.50) // if(RH>0.40)
        {
            //cout << "Initialization from Homography" << endl;
            return ReconstructH(vbMatchesInliersH,H, mK,T21,vP3D,vbTriangulated,minParallax,50);
        }
        else //if(pF_HF>0.6)
        {
            //cout << "Initialization from Fundamental" << endl;
            return ReconstructF(vbMatchesInliersF,F,mK,T21,vP3D,vbTriangulated,minParallax,50);
        }
    }

    void TwoViewReconstruction::FindHomography(vector<bool> &vbMatchesInliers, float &score, Eigen::Matrix3f &H21)
    {
        // Number of putative matches
        const int N = mvMatches12.size();

        // Normalize coordinates
        vector<cv::Point2f> vPn1, vPn2;
        Eigen::Matrix3f T1, T2;
        Normalize(mvKeys1,vPn1, T1);
        Normalize(mvKeys2,vPn2, T2);
        Eigen::Matrix3f T2inv = T2.inverse();

        // Best Results variables
        score = 0.0;
        vbMatchesInliers = vector<bool>(N,false);

        // Iteration variables
        vector<cv::Point2f> vPn1i(8);
        vector<cv::Point2f> vPn2i(8);
        Eigen::Matrix3f H21i, H12i;
        vector<bool> vbCurrentInliers(N,false);
        float currentScore;

        // Perform all RANSAC iterations and save the solution with highest score
        for(int it=0; it<mMaxIterations; it++)
        {
            // Select a minimum set
            for(size_t j=0; j<8; j++)
            {
                int idx = mvSets[it][j];

                vPn1i[j] = vPn1[mvMatches12[idx].first];
                vPn2i[j] = vPn2[mvMatches12[idx].second];
            }

            Eigen::Matrix3f Hn = ComputeH21(vPn1i,vPn2i);
            H21i = T2inv * Hn * T1;
            H12i = H21i.inverse();

            currentScore = CheckHomography(H21i, H12i, vbCurrentInliers, mSigma);

            if(currentScore>score)
            {
                H21 = H21i;
                vbMatchesInliers = vbCurrentInliers;
                score = currentScore;
            }
        }
    }


    void TwoViewReconstruction::FindFundamental(vector<bool> &vbMatchesInliers, float &score, Eigen::Matrix3f &F21)
    {
        // Number of putative matches
        const int N = vbMatchesInliers.size();

        // Normalize coordinates
        vector<cv::Point2f> vPn1, vPn2;
        Eigen::Matrix3f T1, T2;
        Normalize(mvKeys1,vPn1, T1);
        Normalize(mvKeys2,vPn2, T2);
        Eigen::Matrix3f T2t = T2.transpose();

        // Best Results variables
        score = 0.0;
        vbMatchesInliers = vector<bool>(N,false);

        // Iteration variables
        vector<cv::Point2f> vPn1i(8);
        vector<cv::Point2f> vPn2i(8);
        Eigen::Matrix3f F21i;
        vector<bool> vbCurrentInliers(N,false);
        float currentScore;

        // Perform all RANSAC iterations and save the solution with highest score
        for(int it=0; it<mMaxIterations; it++)
        {
            // Select a minimum set
            for(int j=0; j<8; j++)
            {
                int idx = mvSets[it][j];

                vPn1i[j] = vPn1[mvMatches12[idx].first];
                vPn2i[j] = vPn2[mvMatches12[idx].second];
            }

            Eigen::Matrix3f Fn = ComputeF21(vPn1i,vPn2i);

            F21i = T2t * Fn * T1;

            currentScore = CheckFundamental(F21i, vbCurrentInliers, mSigma);

            if(currentScore>score)
            {
                F21 = F21i;
                vbMatchesInliers = vbCurrentInliers;
                score = currentScore;
            }
        }
    }

    Eigen::Matrix3f TwoViewReconstruction::ComputeH21(const vector<cv::Point2f> &vP1, const vector<cv::Point2f> &vP2)
    {
        const int N = vP1.size();

        Eigen::MatrixXf A(2*N, 9);

        for(int i=0; i<N; i++)
        {
            const float u1 = vP1[i].x;
            const float v1 = vP1[i].y;
            const float u2 = vP2[i].x;
            const float v2 = vP2[i].y;

            A(2*i,0) = 0.0;
            A(2*i,1) = 0.0;
            A(2*i,2) = 0.0;
            A(2*i,3) = -u1;
            A(2*i,4) = -v1;
            A(2*i,5) = -1;
            A(2*i,6) = v2*u1;
            A(2*i,7) = v2*v1;
            A(2*i,8) = v2;

            A(2*i+1,0) = u1;
            A(2*i+1,1) = v1;
            A(2*i+1,2) = 1;
            A(2*i+1,3) = 0.0;
            A(2*i+1,4) = 0.0;
            A(2*i+1,5) = 0.0;
            A(2*i+1,6) = -u2*u1;
            A(2*i+1,7) = -u2*v1;
            A(2*i+1,8) = -u2;

        }

        Eigen::JacobiSVD<Eigen::MatrixXf> svd(A, Eigen::ComputeFullV);

        Eigen::Matrix<float,3,3,Eigen::RowMajor> H(svd.matrixV().col(8).data());

        return H;
    }

    Eigen::Matrix3f TwoViewReconstruction::ComputeF21(const vector<cv::Point2f> &vP1,const vector<cv::Point2f> &vP2)
    {
        const int N = vP1.size();

        Eigen::MatrixXf A(N, 9);

        for(int i=0; i<N; i++)
        {
            const float u1 = vP1[i].x;
            const float v1 = vP1[i].y;
            const float u2 = vP2[i].x;
            const float v2 = vP2[i].y;

            A(i,0) = u2*u1;
            A(i,1) = u2*v1;
            A(i,2) = u2;
            A(i,3) = v2*u1;
            A(i,4) = v2*v1;
            A(i,5) = v2;
            A(i,6) = u1;
            A(i,7) = v1;
            A(i,8) = 1;
        }

        Eigen::JacobiSVD<Eigen::MatrixXf> svd(A, Eigen::ComputeFullU | Eigen::ComputeFullV);

        Eigen::Matrix<float,3,3,Eigen::RowMajor> Fpre(svd.matrixV().col(8).data());

        Eigen::JacobiSVD<Eigen::Matrix3f> svd2(Fpre, Eigen::ComputeFullU | Eigen::ComputeFullV);

        Eigen::Vector3f w = svd2.singularValues();
        w(2) = 0;

        return svd2.matrixU() * Eigen::DiagonalMatrix<float,3>(w) * svd2.matrixV().transpose();
    }

    float TwoViewReconstruction::CheckHomography(const Eigen::Matrix3f &H21, const Eigen::Matrix3f &H12, vector<bool> &vbMatchesInliers, float sigma)
    {
        const int N = mvMatches12.size();

        const float h11 = H21(0,0);
        const float h12 = H21(0,1);
        const float h13 = H21(0,2);
        const float h21 = H21(1,0);
        const float h22 = H21(1,1);
        const float h23 = H21(1,2);
        const float h31 = H21(2,0);
        const float h32 = H21(2,1);
        const float h33 = H21(2,2);

        const float h11inv = H12(0,0);
        const float h12inv = H12(0,1);
        const float h13inv = H12(0,2);
        const float h21inv = H12(1,0);
        const float h22inv = H12(1,1);
        const float h23inv = H12(1,2);
        const float h31inv = H12(2,0);
        const float h32inv = H12(2,1);
        const float h33inv = H12(2,2);

        vbMatchesInliers.resize(N);

        float score = 0;

        const float th = 5.991;

        const float invSigmaSquare = 1.0/(sigma*sigma);

        for(int i=0; i<N; i++)
        {
            bool bIn = true;

            const cv::KeyPoint &kp1 = mvKeys1[mvMatches12[i].first];
            const cv::KeyPoint &kp2 = mvKeys2[mvMatches12[i].second];

            const float u1 = kp1.pt.x;
            const float v1 = kp1.pt.y;
            const float u2 = kp2.pt.x;
            const float v2 = kp2.pt.y;

            // Reprojection error in first image
            // x2in1 = H12*x2

            const float w2in1inv = 1.0/(h31inv*u2+h32inv*v2+h33inv);
            const float u2in1 = (h11inv*u2+h12inv*v2+h13inv)*w2in1inv;
            const float v2in1 = (h21inv*u2+h22inv*v2+h23inv)*w2in1inv;

            const float squareDist1 = (u1-u2in1)*(u1-u2in1)+(v1-v2in1)*(v1-v2in1);

            const float chiSquare1 = squareDist1*invSigmaSquare;

            if(chiSquare1>th)
                bIn = false;
            else
                score += th - chiSquare1;

            // Reprojection error in second image
            // x1in2 = H21*x1

            const float w1in2inv = 1.0/(h31*u1+h32*v1+h33);
            const float u1in2 = (h11*u1+h12*v1+h13)*w1in2inv;
            const float v1in2 = (h21*u1+h22*v1+h23)*w1in2inv;

            const float squareDist2 = (u2-u1in2)*(u2-u1in2)+(v2-v1in2)*(v2-v1in2);

            const float chiSquare2 = squareDist2*invSigmaSquare;

            if(chiSquare2>th)
                bIn = false;
            else
                score += th - chiSquare2;

            if(bIn)
                vbMatchesInliers[i]=true;
            else
                vbMatchesInliers[i]=false;
        }

        return score;
    }

    float TwoViewReconstruction::CheckFundamental(const Eigen::Matrix3f &F21, vector<bool> &vbMatchesInliers, float sigma)
    {
        const int N = mvMatches12.size();

        const float f11 = F21(0,0);
        const float f12 = F21(0,1);
        const float f13 = F21(0,2);
        const float f21 = F21(1,0);
        const float f22 = F21(1,1);
        const float f23 = F21(1,2);
        const float f31 = F21(2,0);
        const float f32 = F21(2,1);
        const float f33 = F21(2,2);

        vbMatchesInliers.resize(N);

        float score = 0;

        const float th = 3.841;
        const float thScore = 5.991;

        const float invSigmaSquare = 1.0/(sigma*sigma);

        for(int i=0; i<N; i++)
        {
            bool bIn = true;

            const cv::KeyPoint &kp1 = mvKeys1[mvMatches12[i].first];
            const cv::KeyPoint &kp2 = mvKeys2[mvMatches12[i].second];

            const float u1 = kp1.pt.x;
            const float v1 = kp1.pt.y;
            const float u2 = kp2.pt.x;
            const float v2 = kp2.pt.y;

            // Reprojection error in second image
            // l2=F21x1=(a2,b2,c2)

            const float a2 = f11*u1+f12*v1+f13;
            const float b2 = f21*u1+f22*v1+f23;
            const float c2 = f31*u1+f32*v1+f33;

            const float num2 = a2*u2+b2*v2+c2;

            const float squareDist1 = num2*num2/(a2*a2+b2*b2);

            const float chiSquare1 = squareDist1*invSigmaSquare;

            if(chiSquare1>th)
                bIn = false;
            else
                score += thScore - chiSquare1;

            // Reprojection error in second image
            // l1 =x2tF21=(a1,b1,c1)

            const float a1 = f11*u2+f21*v2+f31;
            const float b1 = f12*u2+f22*v2+f32;
            const float c1 = f13*u2+f23*v2+f33;

            const float num1 = a1*u1+b1*v1+c1;

            const float squareDist2 = num1*num1/(a1*a1+b1*b1);

            const float chiSquare2 = squareDist2*invSigmaSquare;

            if(chiSquare2>th)
                bIn = false;
            else
                score += thScore - chiSquare2;

            if(bIn)
                vbMatchesInliers[i]=true;
            else
                vbMatchesInliers[i]=false;
        }

        return score;
    }

    bool TwoViewReconstruction::ReconstructF(vector<bool> &vbMatchesInliers, Eigen::Matrix3f &F21, Eigen::Matrix3f &K,
                                             Sophus::SE3f &T21, vector<cv::Point3f> &vP3D, vector<bool> &vbTriangulated, float minParallax, int minTriangulated)
    {
        int N=0;
        for(size_t i=0, iend = vbMatchesInliers.size() ; i<iend; i++)
            if(vbMatchesInliers[i])
                N++;

        // Compute Essential Matrix from Fundamental Matrix
        Eigen::Matrix3f E21 = K.transpose() * F21 * K;

        Eigen::Matrix3f R1, R2;
        Eigen::Vector3f t;

        // Recover the 4 motion hypotheses
        DecomposeE(E21,R1,R2,t);

        Eigen::Vector3f t1 = t;
        Eigen::Vector3f t2 = -t;

        // Reconstruct with the 4 hyphoteses and check
        vector<cv::Point3f> vP3D1, vP3D2, vP3D3, vP3D4;
        vector<bool> vbTriangulated1,vbTriangulated2,vbTriangulated3, vbTriangulated4;
        float parallax1,parallax2, parallax3, parallax4;

        int nGood1 = CheckRT(R1,t1,mvKeys1,mvKeys2,mvMatches12,vbMatchesInliers,K, vP3D1, 4.0*mSigma2, vbTriangulated1, parallax1);
        int nGood2 = CheckRT(R2,t1,mvKeys1,mvKeys2,mvMatches12,vbMatchesInliers,K, vP3D2, 4.0*mSigma2, vbTriangulated2, parallax2);
        int nGood3 = CheckRT(R1,t2,mvKeys1,mvKeys2,mvMatches12,vbMatchesInliers,K, vP3D3, 4.0*mSigma2, vbTriangulated3, parallax3);
        int nGood4 = CheckRT(R2,t2,mvKeys1,mvKeys2,mvMatches12,vbMatchesInliers,K, vP3D4, 4.0*mSigma2, vbTriangulated4, parallax4);

        int maxGood = max(nGood1,max(nGood2,max(nGood3,nGood4)));

        int nMinGood = max(static_cast<int>(0.9*N),minTriangulated);

        int nsimilar = 0;
        if(nGood1>0.7*maxGood)
            nsimilar++;
        if(nGood2>0.7*maxGood)
            nsimilar++;
        if(nGood3>0.7*maxGood)
            nsimilar++;
        if(nGood4>0.7*maxGood)
            nsimilar++;

        // If there is not a clear winner or not enough triangulated points reject initialization
        if(maxGood<nMinGood || nsimilar>1)
        {
            return false;
        }

        // If best reconstruction has enough parallax initialize
        if(maxGood==nGood1)
        {
            if(parallax1>minParallax)
            {
                vP3D = vP3D1;
                vbTriangulated = vbTriangulated1;

                T21 = Sophus::SE3f(R1, t1);
                return true;
            }
        }else if(maxGood==nGood2)
        {
            if(parallax2>minParallax)
            {
                vP3D = vP3D2;
                vbTriangulated = vbTriangulated2;

                T21 = Sophus::SE3f(R2, t1);
                return true;
            }
        }else if(maxGood==nGood3)
        {
            if(parallax3>minParallax)
            {
                vP3D = vP3D3;
                vbTriangulated = vbTriangulated3;

                T21 = Sophus::SE3f(R1, t2);
                return true;
            }
        }else if(maxGood==nGood4)
        {
            if(parallax4>minParallax)
            {
                vP3D = vP3D4;
                vbTriangulated = vbTriangulated4;

                T21 = Sophus::SE3f(R2, t2);
                return true;
            }
        }

        return false;
    }

    bool TwoViewReconstruction::ReconstructH(vector<bool> &vbMatchesInliers, Eigen::Matrix3f &H21, Eigen::Matrix3f &K,
                                             Sophus::SE3f &T21, vector<cv::Point3f> &vP3D, vector<bool> &vbTriangulated, float minParallax, int minTriangulated)
    {
        int N=0;
        for(size_t i=0, iend = vbMatchesInliers.size() ; i<iend; i++)
            if(vbMatchesInliers[i])
                N++;

        // We recover 8 motion hypotheses using the method of Faugeras et al.
        // Motion and structure from motion in a piecewise planar environment.
        // International Journal of Pattern Recognition and Artificial Intelligence, 1988
        Eigen::Matrix3f invK = K.inverse();
        Eigen::Matrix3f A = invK * H21 * K;

        Eigen::JacobiSVD<Eigen::Matrix3f> svd(A, Eigen::ComputeFullU | Eigen::ComputeFullV);
        Eigen::Matrix3f U = svd.matrixU();
        Eigen::Matrix3f V = svd.matrixV();
        Eigen::Matrix3f Vt = V.transpose();
        Eigen::Vector3f w = svd.singularValues();

        float s = U.determinant() * Vt.determinant();

        float d1 = w(0);
        float d2 = w(1);
        float d3 = w(2);

        if(d1/d2<1.00001 || d2/d3<1.00001)
        {
            return false;
        }

        vector<Eigen::Matrix3f> vR;
        vector<Eigen::Vector3f> vt, vn;
        vR.reserve(8);
        vt.reserve(8);
        vn.reserve(8);

        //n'=[x1 0 x3] 4 posibilities e1=e3=1, e1=1 e3=-1, e1=-1 e3=1, e1=e3=-1
        float aux1 = sqrt((d1*d1-d2*d2)/(d1*d1-d3*d3));
        float aux3 = sqrt((d2*d2-d3*d3)/(d1*d1-d3*d3));
        float x1[] = {aux1,aux1,-aux1,-aux1};
        float x3[] = {aux3,-aux3,aux3,-aux3};

        //case d'=d2
        float aux_stheta = sqrt((d1*d1-d2*d2)*(d2*d2-d3*d3))/((d1+d3)*d2);

        float ctheta = (d2*d2+d1*d3)/((d1+d3)*d2);
        float stheta[] = {aux_stheta, -aux_stheta, -aux_stheta, aux_stheta};

        for(int i=0; i<4; i++)
        {
            Eigen::Matrix3f Rp;
            Rp.setZero();
            Rp(0,0) = ctheta;
            Rp(0,2) = -stheta[i];
            Rp(1,1) = 1.f;
            Rp(2,0) = stheta[i];
            Rp(2,2) = ctheta;

            Eigen::Matrix3f R = s*U*Rp*Vt;
            vR.push_back(R);

            Eigen::Vector3f tp;
            tp(0) = x1[i];
            tp(1) = 0;
            tp(2) = -x3[i];
            tp *= d1-d3;

            Eigen::Vector3f t = U*tp;
            vt.push_back(t / t.norm());

            Eigen::Vector3f np;
            np(0) = x1[i];
            np(1) = 0;
            np(2) = x3[i];

            Eigen::Vector3f n = V*np;
            if(n(2) < 0)
                n = -n;
            vn.push_back(n);
        }

        //case d'=-d2
        float aux_sphi = sqrt((d1*d1-d2*d2)*(d2*d2-d3*d3))/((d1-d3)*d2);

        float cphi = (d1*d3-d2*d2)/((d1-d3)*d2);
        float sphi[] = {aux_sphi, -aux_sphi, -aux_sphi, aux_sphi};

        for(int i=0; i<4; i++)
        {
            Eigen::Matrix3f Rp;
            Rp.setZero();
            Rp(0,0) = cphi;
            Rp(0,2) = sphi[i];
            Rp(1,1) = -1;
            Rp(2,0) = sphi[i];
            Rp(2,2) = -cphi;

            Eigen::Matrix3f R = s*U*Rp*Vt;
            vR.push_back(R);

            Eigen::Vector3f tp;
            tp(0) = x1[i];
            tp(1) = 0;
            tp(2) = x3[i];
            tp *= d1+d3;

            Eigen::Vector3f t = U*tp;
            vt.push_back(t / t.norm());

            Eigen::Vector3f np;
            np(0) = x1[i];
            np(1) = 0;
            np(2) = x3[i];

            Eigen::Vector3f n = V*np;
            if(n(2) < 0)
                n = -n;
            vn.push_back(n);
        }


        int bestGood = 0;
        int secondBestGood = 0;
        int bestSolutionIdx = -1;
        float bestParallax = -1;
        vector<cv::Point3f> bestP3D;
        vector<bool> bestTriangulated;

        // Instead of applying the visibility constraints proposed in the Faugeras' paper (which could fail for points seen with low parallax)
        // We reconstruct all hypotheses and check in terms of triangulated points and parallax
        for(size_t i=0; i<8; i++)
        {
            float parallaxi;
            vector<cv::Point3f> vP3Di;
            vector<bool> vbTriangulatedi;
            int nGood = CheckRT(vR[i],vt[i],mvKeys1,mvKeys2,mvMatches12,vbMatchesInliers,K,vP3Di, 4.0*mSigma2, vbTriangulatedi, parallaxi);

            if(nGood>bestGood)
            {
                secondBestGood = bestGood;
                bestGood = nGood;
                bestSolutionIdx = i;
                bestParallax = parallaxi;
                bestP3D = vP3Di;
                bestTriangulated = vbTriangulatedi;
            }
            else if(nGood>secondBestGood)
            {
                secondBestGood = nGood;
            }
        }


        if(secondBestGood<0.75*bestGood && bestParallax>=minParallax && bestGood>minTriangulated && bestGood>0.9*N)
        {
            T21 = Sophus::SE3f(vR[bestSolutionIdx], vt[bestSolutionIdx]);
            vbTriangulated = bestTriangulated;

            return true;
        }

        return false;
    }


    void TwoViewReconstruction::Normalize(const vector<cv::KeyPoint> &vKeys, vector<cv::Point2f> &vNormalizedPoints, Eigen::Matrix3f &T)
    {
        float meanX = 0;
        float meanY = 0;
        const int N = vKeys.size();

        vNormalizedPoints.resize(N);

        for(int i=0; i<N; i++)
        {
            meanX += vKeys[i].pt.x;
            meanY += vKeys[i].pt.y;
        }

        meanX = meanX/N;
        meanY = meanY/N;

        float meanDevX = 0;
        float meanDevY = 0;

        for(int i=0; i<N; i++)
        {
            vNormalizedPoints[i].x = vKeys[i].pt.x - meanX;
            vNormalizedPoints[i].y = vKeys[i].pt.y - meanY;

            meanDevX += fabs(vNormalizedPoints[i].x);
            meanDevY += fabs(vNormalizedPoints[i].y);
        }

        meanDevX = meanDevX/N;
        meanDevY = meanDevY/N;

        float sX = 1.0/meanDevX;
        float sY = 1.0/meanDevY;

        for(int i=0; i<N; i++)
        {
            vNormalizedPoints[i].x = vNormalizedPoints[i].x * sX;
            vNormalizedPoints[i].y = vNormalizedPoints[i].y * sY;
        }

        T.setZero();
        T(0,0) = sX;
        T(1,1) = sY;
        T(0,2) = -meanX*sX;
        T(1,2) = -meanY*sY;
        T(2,2) = 1.f;
    }

    int TwoViewReconstruction::CheckRT(const Eigen::Matrix3f &R, const Eigen::Vector3f &t, const vector<cv::KeyPoint> &vKeys1, const vector<cv::KeyPoint> &vKeys2,
                                       const vector<Match> &vMatches12, vector<bool> &vbMatchesInliers,
                                       const Eigen::Matrix3f &K, vector<cv::Point3f> &vP3D, float th2, vector<bool> &vbGood, float &parallax)
    {
        // Calibration parameters
        const float fx = K(0,0);
        const float fy = K(1,1);
        const float cx = K(0,2);
        const float cy = K(1,2);

        vbGood = vector<bool>(vKeys1.size(),false);
        vP3D.resize(vKeys1.size());

        vector<float> vCosParallax;
        vCosParallax.reserve(vKeys1.size());

        // Camera 1 Projection Matrix K[I|0]
        Eigen::Matrix<float,3,4> P1;
        P1.setZero();
        P1.block<3,3>(0,0) = K;

        Eigen::Vector3f O1;
        O1.setZero();

        // Camera 2 Projection Matrix K[R|t]
        Eigen::Matrix<float,3,4> P2;
        P2.block<3,3>(0,0) = R;
        P2.block<3,1>(0,3) = t;
        P2 = K * P2;

        Eigen::Vector3f O2 = -R.transpose() * t;

        int nGood=0;

        for(size_t i=0, iend=vMatches12.size();i<iend;i++)
        {
            if(!vbMatchesInliers[i])
                continue;

            const cv::KeyPoint &kp1 = vKeys1[vMatches12[i].first];
            const cv::KeyPoint &kp2 = vKeys2[vMatches12[i].second];

            Eigen::Vector3f p3dC1;
            Eigen::Vector3f x_p1(kp1.pt.x, kp1.pt.y, 1);
            Eigen::Vector3f x_p2(kp2.pt.x, kp2.pt.y, 1);

            GeometricTools::Triangulate(x_p1, x_p2, P1, P2, p3dC1);


            if(!isfinite(p3dC1(0)) || !isfinite(p3dC1(1)) || !isfinite(p3dC1(2)))
            {
                vbGood[vMatches12[i].first]=false;
                continue;
            }

            // Check parallax
            Eigen::Vector3f normal1 = p3dC1 - O1;
            float dist1 = normal1.norm();

            Eigen::Vector3f normal2 = p3dC1 - O2;
            float dist2 = normal2.norm();

            float cosParallax = normal1.dot(normal2) / (dist1*dist2);

            // Check depth in front of first camera (only if enough parallax, as "infinite" points can easily go to negative depth)
            if(p3dC1(2)<=0 && cosParallax<0.99998)
                continue;

            // Check depth in front of second camera (only if enough parallax, as "infinite" points can easily go to negative depth)
            Eigen::Vector3f p3dC2 = R * p3dC1 + t;

            if(p3dC2(2)<=0 && cosParallax<0.99998)
                continue;

            // Check reprojection error in first image
            float im1x, im1y;
            float invZ1 = 1.0/p3dC1(2);
            im1x = fx*p3dC1(0)*invZ1+cx;
            im1y = fy*p3dC1(1)*invZ1+cy;

            float squareError1 = (im1x-kp1.pt.x)*(im1x-kp1.pt.x)+(im1y-kp1.pt.y)*(im1y-kp1.pt.y);

            if(squareError1>th2)
                continue;

            // Check reprojection error in second image
            float im2x, im2y;
            float invZ2 = 1.0/p3dC2(2);
            im2x = fx*p3dC2(0)*invZ2+cx;
            im2y = fy*p3dC2(1)*invZ2+cy;

            float squareError2 = (im2x-kp2.pt.x)*(im2x-kp2.pt.x)+(im2y-kp2.pt.y)*(im2y-kp2.pt.y);

            if(squareError2>th2)
                continue;

            vCosParallax.push_back(cosParallax);
            vP3D[vMatches12[i].first] = cv::Point3f(p3dC1(0), p3dC1(1), p3dC1(2));
            nGood++;

            if(cosParallax<0.99998)
                vbGood[vMatches12[i].first]=true;
        }

        if(nGood>0)
        {
            sort(vCosParallax.begin(),vCosParallax.end());

            size_t idx = min(50,int(vCosParallax.size()-1));
            parallax = acos(vCosParallax[idx])*180/CV_PI;
        }
        else
            parallax=0;

        return nGood;
    }

    void TwoViewReconstruction::DecomposeE(const Eigen::Matrix3f &E, Eigen::Matrix3f &R1, Eigen::Matrix3f &R2, Eigen::Vector3f &t)
    {

        Eigen::JacobiSVD<Eigen::Matrix3f> svd(E, Eigen::ComputeFullU | Eigen::ComputeFullV);

        Eigen::Matrix3f U = svd.matrixU();
        Eigen::Matrix3f Vt = svd.matrixV().transpose();

        t = U.col(2);
        t = t / t.norm();

        Eigen::Matrix3f W;
        W.setZero();
        W(0,1) = -1;
        W(1,0) = 1;
        W(2,2) = 1;

        R1 = U * W * Vt;
        if(R1.determinant() < 0)
            R1 = -R1;

        R2 = U * W.transpose() * Vt;
        if(R2.determinant() < 0)
            R2 = -R2;
    }


/*
 * ===================== Equirectangular / bearing-vector Two-View Reconstruction =====================
 *
 * This implementation follows the stella_vslam design choice for equirectangular / central cameras:
 *   - Use Essential matrix on bearing vectors (epipolar constraint: b2^T E b1 = 0)
 *   - Do NOT enforce positive depth / cheirality for candidate selection (depth_is_positive=false)
 *   - Triangulate from two bearing rays (least-squares closest point of two lines)
 *
 * NOTE:
 *   - ORB-SLAM3 original initializer (Homography/Fundamental on image plane) remains unchanged above.
 *   - This bearing-based API is exposed as FREE FUNCTIONS (no header change required).
 *   - Wire it from your Equirectangular camera's ReconstructWithTwoViews(...) using Frame::mvBearings.
 */

namespace {

inline float clampf(const float v, const float lo, const float hi) {
    return std::max(lo, std::min(hi, v));
}

inline Eigen::Matrix3f Skew(const Eigen::Vector3f &t) {
    Eigen::Matrix3f tx;
    tx <<     0.f, -t.z(),  t.y(),
           t.z(),     0.f, -t.x(),
          -t.y(),  t.x(),    0.f;
    return tx;
}

// Compute Essential matrix from >=8 bearing correspondences using normalized 8-point algorithm on b2^T E b1 = 0.
// Bearings must be unit vectors.
static bool ComputeEssential8pt(const std::vector<Eigen::Vector3f> &b1,
                               const std::vector<Eigen::Vector3f> &b2,
                               Eigen::Matrix3f &E_out) {
    const int N = static_cast<int>(b1.size());
    if (N < 8 || b2.size() != b1.size()) return false;

    Eigen::MatrixXf A(N, 9);
    for (int i = 0; i < N; ++i) {
        const Eigen::Vector3f &p = b1[i];
        const Eigen::Vector3f &q = b2[i];
        // row = vec(q * p^T) = [q.x*p.x, q.x*p.y, q.x*p.z, q.y*p.x, ... , q.z*p.z]
        A(i,0) = q.x()*p.x(); A(i,1) = q.x()*p.y(); A(i,2) = q.x()*p.z();
        A(i,3) = q.y()*p.x(); A(i,4) = q.y()*p.y(); A(i,5) = q.y()*p.z();
        A(i,6) = q.z()*p.x(); A(i,7) = q.z()*p.y(); A(i,8) = q.z()*p.z();
    }

    Eigen::JacobiSVD<Eigen::MatrixXf> svdA(A, Eigen::ComputeFullV);
    Eigen::VectorXf e = svdA.matrixV().col(8); // smallest singular value
    Eigen::Matrix3f E;
    E << e(0), e(1), e(2),
         e(3), e(4), e(5),
         e(6), e(7), e(8);

    // Enforce essential constraints: rank 2 with equal first two singular values
    Eigen::JacobiSVD<Eigen::Matrix3f> svdE(E, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Eigen::Vector3f s = svdE.singularValues();
    const float s_avg = 0.5f * (s(0) + s(1));
    Eigen::Matrix3f S = Eigen::Matrix3f::Zero();
    S(0,0) = s_avg;
    S(1,1) = s_avg;
    // S(2,2) = 0
    E_out = svdE.matrixU() * S * svdE.matrixV().transpose();
    return true;
}

// Stella-vslam aligned: compute epipolar cosine distance for BOTH directions.
// Stella-vslam aligned: compute cos(angle_to_epipolar_plane) using cross product.
// Returns the MINIMUM of cos_in_1 and cos_in_2 (worst case).
// cos = |n × b| / |n| = sin(angle_to_normal) = cos(angle_to_plane)
// Larger value = bearing closer to epipolar plane = better match.
// Inlier if: cos_angle_thr < worst_cos (i.e., angle_to_plane < threshold)
inline float EpipolarCosAngleBidirectional(const Eigen::Matrix3f &E, const Eigen::Vector3f &b1, const Eigen::Vector3f &b2) {
    // Direction 1: epipolar plane normal in cam1 = E^T * b2
    const Eigen::Vector3f Et_b2 = E.transpose() * b2;
    const float norm1 = Et_b2.norm();
    // cos(angle_to_plane) = sin(angle_to_normal) = |n × b| / |n|
    const float cos_in_1 = (norm1 > 1e-8f) ? (Et_b2.cross(b1).norm() / norm1) : 0.f;
    
    // Direction 2: epipolar plane normal in cam2 = E * b1
    const Eigen::Vector3f E_b1 = E * b1;
    const float norm2 = E_b1.norm();
    const float cos_in_2 = (norm2 > 1e-8f) ? (E_b1.cross(b2).norm() / norm2) : 0.f;
    
    // Stella-vslam: worst_cos = min(cos_in_1, cos_in_2)
    // Inlier when: cos_angle_thr < worst_cos
    return std::min(cos_in_1, cos_in_2);
}

// Triangulate point in camera-1 coordinates from two bearing rays and T21 (x2 = R21*x1 + t21).
static bool TriangulateBearingsLS(const Eigen::Vector3f &b1_c1,
                                 const Eigen::Vector3f &b2_c2,
                                 const Eigen::Matrix3f &R21,
                                 const Eigen::Vector3f &t21,
                                 Eigen::Vector3f &X_c1) {
    // Camera2 center in camera1 coordinates
    const Eigen::Vector3f C2 = -R21.transpose() * t21;
    const Eigen::Vector3f d1 = b1_c1;                     // already unit
    const Eigen::Vector3f d2 = R21.transpose() * b2_c2;   // bearing2 expressed in cam1

    const float d1d1 = d1.dot(d1);
    const float d2d2 = d2.dot(d2);
    const float d1d2 = d1.dot(d2);

    // Stella-vslam aligned: solve for ray intersection using perpendicularity conditions
    // (P1-P2)·b1 = 0 and (P1-P2)·b2 = 0 leads to this system
    Eigen::Matrix2f M;
    M(0,0) = d1d1;  M(0,1) = -d1d2;
    M(1,0) = d1d2;  M(1,1) = -d2d2;

    const float det = M.determinant();
    if (std::fabs(det) < 1e-8f) return false;

    Eigen::Vector2f rhs;
    rhs(0) = d1.dot(C2);
    rhs(1) = d2.dot(C2);

    const Eigen::Vector2f lamb = M.inverse() * rhs;
    const float lambda1 = lamb(0);
    const float lambda2 = lamb(1);

    const Eigen::Vector3f P1 = lambda1 * d1;
    const Eigen::Vector3f P2 = C2 + lambda2 * d2;

    X_c1 = 0.5f * (P1 + P2);

    if (!std::isfinite(X_c1.x()) || !std::isfinite(X_c1.y()) || !std::isfinite(X_c1.z())) return false;
    return true;
}

inline float BearingReprojAngle(const Eigen::Vector3f &b_obs, const Eigen::Vector3f &b_pred_unit) {
    return std::acos(clampf(b_obs.dot(b_pred_unit), -1.f, 1.f));
}


// -----------------------------------------------------------------------------
// Stella-vslam aligned essential matrix estimation on bearing vectors
// - Minimal solver: Stewenius et al. 5-point (libmv-derived) on unit bearings
// - RANSAC sampling: uniform without replacement (min set size = 5)
// - Inlier check: epipolar-plane angle threshold = 1 deg (same as stella-vslam)
// -----------------------------------------------------------------------------

template<typename T>
using eigen_aligned_vector = std::vector<T, Eigen::aligned_allocator<T>>;

using Mat10_t = Eigen::Matrix<double, 10, 10>;
using Vec20_t = Eigen::Matrix<double, 1, 20>;

// Polynomial coefficients (GrLex order)
// [xxx xxy xyy yyy xxz xyz yyz xzz yzz zzz xx xy yy xz yz zz x y z 1]
enum {
    coeff_xxx,
    coeff_xxy,
    coeff_xyy,
    coeff_yyy,
    coeff_xxz,
    coeff_xyz,
    coeff_yyz,
    coeff_xzz,
    coeff_yzz,
    coeff_zzz,
    coeff_xx,
    coeff_xy,
    coeff_yy,
    coeff_xz,
    coeff_yz,
    coeff_zz,
    coeff_x,
    coeff_y,
    coeff_z,
    coeff_1
};

static Eigen::Matrix<double, 9, 4> FindNullspaceOfEpipolarConstraint(const eigen_aligned_vector<Eigen::Vector3d>& x1,
                                                                    const eigen_aligned_vector<Eigen::Vector3d>& x2,
                                                                    bool& success) {
    Eigen::Matrix<double, 9, 9> epipolar_constraint = Eigen::Matrix<double, 9, 9>::Zero();
    for (size_t i = 0; i < x1.size(); ++i) {
        epipolar_constraint.row(static_cast<int>(i))
            << x2.at(i)(0) * x1.at(i).transpose(),
               x2.at(i)(1) * x1.at(i).transpose(),
               x2.at(i)(2) * x1.at(i).transpose();
    }

    success = false;

    if (x1.size() == 5) {
        const Eigen::FullPivLU<Eigen::Matrix<double, 9, 9>> lu(epipolar_constraint);
        const int dim_kernel = lu.dimensionOfKernel();
        success = (dim_kernel >= 4);
        if (!success) {
            return Eigen::Matrix<double, 9, 4>::Zero();
        }
        const Eigen::MatrixXd ker = lu.kernel(); // 9 x dim_kernel
        Eigen::Matrix<double, 9, 4> ns;
        ns.col(0) = ker.col(0);
        ns.col(1) = ker.col(1);
        ns.col(2) = ker.col(2);
        ns.col(3) = ker.col(3);
        return ns;
    }
    else {
        const Eigen::JacobiSVD<Eigen::Matrix<double, 9, 9>> svd(
            epipolar_constraint.transpose() * epipolar_constraint, Eigen::ComputeFullV);
        success = true;
        return svd.matrixV().rightCols<4>();
    }
}

/**
 * Multiply two degree-one polynomials of variables x, y, z.
 * using GrLex order
 * [... xx xy yy xz yz zz x y z 1]
 */
static Vec20_t DegOnePolyProduct(const Vec20_t& poly1, const Vec20_t& poly2) {
    Vec20_t product = Vec20_t::Zero();

    product(coeff_xx) = poly1(coeff_x) * poly2(coeff_x);
    product(coeff_xy) = poly1(coeff_x) * poly2(coeff_y) + poly1(coeff_y) * poly2(coeff_x);
    product(coeff_xz) = poly1(coeff_x) * poly2(coeff_z) + poly1(coeff_z) * poly2(coeff_x);
    product(coeff_yy) = poly1(coeff_y) * poly2(coeff_y);
    product(coeff_yz) = poly1(coeff_y) * poly2(coeff_z) + poly1(coeff_z) * poly2(coeff_y);
    product(coeff_zz) = poly1(coeff_z) * poly2(coeff_z);
    product(coeff_x)  = poly1(coeff_x) * poly2(coeff_1) + poly1(coeff_1) * poly2(coeff_x);
    product(coeff_y)  = poly1(coeff_y) * poly2(coeff_1) + poly1(coeff_1) * poly2(coeff_y);
    product(coeff_z)  = poly1(coeff_z) * poly2(coeff_1) + poly1(coeff_1) * poly2(coeff_z);
    product(coeff_1)  = poly1(coeff_1) * poly2(coeff_1);

    return product;
}

/**
 * Multiply a 2-deg poly, poly1 and a 1-deg poly, poly2 (in x, y, z) using GrLex order
 * [xxx xxy xyy yyy xxz xyz yyz xzz yzz zzz xx xy yy xz yz zz x y z 1]
 */
static Vec20_t DegTwoPolyProduct(const Vec20_t& poly1, const Vec20_t& poly2) {
    Vec20_t product = Vec20_t::Zero();

    product(coeff_xxx) = poly1(coeff_xx) * poly2(coeff_x);
    product(coeff_xxy) = poly1(coeff_xx) * poly2(coeff_y) + poly1(coeff_xy) * poly2(coeff_x);
    product(coeff_xxz) = poly1(coeff_xx) * poly2(coeff_z) + poly1(coeff_xz) * poly2(coeff_x);
    product(coeff_xyy) = poly1(coeff_xy) * poly2(coeff_y) + poly1(coeff_yy) * poly2(coeff_x);
    product(coeff_xyz) = poly1(coeff_xy) * poly2(coeff_z) + poly1(coeff_yz) * poly2(coeff_x) + poly1(coeff_xz) * poly2(coeff_y);
    product(coeff_xzz) = poly1(coeff_xz) * poly2(coeff_z) + poly1(coeff_zz) * poly2(coeff_x);
    product(coeff_yyy) = poly1(coeff_yy) * poly2(coeff_y);
    product(coeff_yyz) = poly1(coeff_yy) * poly2(coeff_z) + poly1(coeff_yz) * poly2(coeff_y);
    product(coeff_yzz) = poly1(coeff_yz) * poly2(coeff_z) + poly1(coeff_zz) * poly2(coeff_y);
    product(coeff_zzz) = poly1(coeff_zz) * poly2(coeff_z);

    product(coeff_xx) = poly1(coeff_xx) * poly2(coeff_1) + poly1(coeff_x) * poly2(coeff_x);
    product(coeff_xy) = poly1(coeff_xy) * poly2(coeff_1) + poly1(coeff_x) * poly2(coeff_y) + poly1(coeff_y) * poly2(coeff_x);
    product(coeff_xz) = poly1(coeff_xz) * poly2(coeff_1) + poly1(coeff_x) * poly2(coeff_z) + poly1(coeff_z) * poly2(coeff_x);
    product(coeff_yy) = poly1(coeff_yy) * poly2(coeff_1) + poly1(coeff_y) * poly2(coeff_y);
    product(coeff_yz) = poly1(coeff_yz) * poly2(coeff_1) + poly1(coeff_y) * poly2(coeff_z) + poly1(coeff_z) * poly2(coeff_y);
    product(coeff_zz) = poly1(coeff_zz) * poly2(coeff_1) + poly1(coeff_z) * poly2(coeff_z);

    product(coeff_x)  = poly1(coeff_x) * poly2(coeff_1) + poly1(coeff_1) * poly2(coeff_x);
    product(coeff_y)  = poly1(coeff_y) * poly2(coeff_1) + poly1(coeff_1) * poly2(coeff_y);
    product(coeff_z)  = poly1(coeff_z) * poly2(coeff_1) + poly1(coeff_1) * poly2(coeff_z);
    product(coeff_1)  = poly1(coeff_1) * poly2(coeff_1);

    return product;
}

static Eigen::Matrix<double, 10, 20> FormPolynomialConstraintMatrix(const Eigen::Matrix<double, 9, 4>& E_basis) {
    Vec20_t E[3][3];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            E[i][j] = Vec20_t::Zero();
            E[i][j](coeff_x) = E_basis(3 * i + j, 0);
            E[i][j](coeff_y) = E_basis(3 * i + j, 1);
            E[i][j](coeff_z) = E_basis(3 * i + j, 2);
            E[i][j](coeff_1) = E_basis(3 * i + j, 3);
        }
    }

    Eigen::Matrix<double, 10, 20> M;
    int mrow = 0;

    // det(E) = 0
    M.row(mrow++) =
        DegTwoPolyProduct(DegOnePolyProduct(E[0][1], E[1][2]) - DegOnePolyProduct(E[0][2], E[1][1]), E[2][0]) +
        DegTwoPolyProduct(DegOnePolyProduct(E[0][2], E[1][0]) - DegOnePolyProduct(E[0][0], E[1][2]), E[2][1]) +
        DegTwoPolyProduct(DegOnePolyProduct(E[0][0], E[1][1]) - DegOnePolyProduct(E[0][1], E[1][0]), E[2][2]);

    // trace constraint: EEtE - 1/2 trace(EEt)E = 0
    Vec20_t EET[3][3];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            if (i <= j) {
                EET[i][j] = DegOnePolyProduct(E[i][0], E[j][0]) +
                            DegOnePolyProduct(E[i][1], E[j][1]) +
                            DegOnePolyProduct(E[i][2], E[j][2]);
            }
            else {
                EET[i][j] = EET[j][i];
            }
        }
    }

    Vec20_t trace = 0.5 * (EET[0][0] + EET[1][1] + EET[2][2]);

    Vec20_t trace_constraint[3][3];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            trace_constraint[i][j] = EET[i][j];
        }
    }
    for (int i = 0; i < 3; ++i) {
        trace_constraint[i][i] -= trace;
    }

    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            M.row(mrow++) =
                DegTwoPolyProduct(trace_constraint[i][0], E[0][j]) +
                DegTwoPolyProduct(trace_constraint[i][1], E[1][j]) +
                DegTwoPolyProduct(trace_constraint[i][2], E[2][j]);
        }
    }

    return M;
}

class EssentialSolverBearingsStewenius {
public:
    EssentialSolverBearingsStewenius(const std::vector<Eigen::Vector3f>& bearings_1,
                                     const std::vector<Eigen::Vector3f>& bearings_2,
                                     const std::vector<std::pair<int,int>>& matches_12,
                                     bool use_fixed_seed = false)
        : bearings_1_(bearings_1), bearings_2_(bearings_2), matches_12_(matches_12) {
        if (use_fixed_seed) {
            random_engine_.seed(0u);
        }
        else {
            std::random_device rd;
            random_engine_.seed(rd());
        }
    }

    void FindViaRansac(const unsigned int max_num_iter, const bool recompute = false, const unsigned int min_set_size = 5) {
        const auto num_matches = static_cast<unsigned int>(matches_12_.size());

        if (num_matches < min_set_size) {
            solution_is_valid_ = false;
            return;
        }

        best_cost_ = std::numeric_limits<float>::max();
        is_inlier_match_ = std::vector<bool>(num_matches, false);

        eigen_aligned_vector<Eigen::Vector3d> min_set_bearings_1(min_set_size);
        eigen_aligned_vector<Eigen::Vector3d> min_set_bearings_2(min_set_size);

        std::vector<bool> is_inlier_match_in_sac(num_matches, false);

        for (unsigned int iter = 0; iter < max_num_iter; ++iter) {
            // 1) sample without replacement
            const auto indices = CreateRandomArray(min_set_size, 0U, num_matches - 1U);

            for (unsigned int i = 0; i < min_set_size; ++i) {
                const auto idx = indices.at(i);
                const auto& m = matches_12_.at(idx);
                min_set_bearings_1.at(i) = bearings_1_.at(m.first).cast<double>();
                min_set_bearings_2.at(i) = bearings_2_.at(m.second).cast<double>();
            }

            // 2) minimal (5pt) -> up to 10 candidate E's
            std::vector<Eigen::Matrix3f> E_mats;
            if (min_set_size < 8) {
                E_mats = ComputeE21Minimal(min_set_bearings_1, min_set_bearings_2);
            }
            else {
                E_mats.push_back(ComputeE21Nonminimal(min_set_bearings_1, min_set_bearings_2));
            }

            for (const auto& E_in_sac : E_mats) {
                float cost_in_sac = 0.f;
                const unsigned int num_inliers = CheckInliers(E_in_sac, is_inlier_match_in_sac, cost_in_sac);

                if (num_inliers > min_set_size && best_cost_ > cost_in_sac) {
                    best_cost_ = cost_in_sac;
                    best_E_21_ = E_in_sac;
                    is_inlier_match_ = is_inlier_match_in_sac;
                }
            }
        }

        solution_is_valid_ = (best_cost_ < std::numeric_limits<float>::max());

        // Stella-vslam bearing initializer calls recompute=false, so we keep this off by default.
        (void)recompute;
    }

    bool SolutionIsValid() const { return solution_is_valid_; }

    Eigen::Matrix3f GetBestE21() const { return best_E_21_; }

    std::vector<bool> GetInlierMatches() const { return is_inlier_match_; }

private:
    std::vector<unsigned int> CreateRandomArray(const unsigned int n, const unsigned int min_v, const unsigned int max_v) {
        std::uniform_int_distribution<unsigned int> uni(min_v, max_v);
        std::unordered_set<unsigned int> used;
        used.reserve(n * 2);
        std::vector<unsigned int> indices;
        indices.reserve(n);
        while (indices.size() < n) {
            const unsigned int v = uni(random_engine_);
            if (used.insert(v).second) {
                indices.push_back(v);
            }
        }
        return indices;
    }

    static Eigen::Matrix3f ComputeE21Nonminimal(const eigen_aligned_vector<Eigen::Vector3d>& bearings_1,
                                                const eigen_aligned_vector<Eigen::Vector3d>& bearings_2) {
        assert(bearings_1.size() == bearings_2.size());
        const auto num_points = static_cast<int>(bearings_1.size());

        Eigen::Matrix<double, Eigen::Dynamic, 9> A(num_points, 9);
        for (int i = 0; i < num_points; ++i) {
            A.block<1,3>(i,0) = bearings_2.at(i)(0) * bearings_1.at(i).transpose();
            A.block<1,3>(i,3) = bearings_2.at(i)(1) * bearings_1.at(i).transpose();
            A.block<1,3>(i,6) = bearings_2.at(i)(2) * bearings_1.at(i).transpose();
        }

        const Eigen::JacobiSVD<Eigen::Matrix<double, Eigen::Dynamic, 9>> init_svd(A, Eigen::ComputeFullV);
        const Eigen::Matrix<double, 9, 1> v = init_svd.matrixV().col(8);
        const Eigen::Matrix3d init_E_21 = Eigen::Map<const Eigen::Matrix<double,3,3>>(v.data()).transpose();

        const Eigen::JacobiSVD<Eigen::Matrix3d> svd(init_E_21, Eigen::ComputeFullU | Eigen::ComputeFullV);
        const Eigen::Matrix3d& U = svd.matrixU();
        Eigen::Vector3d lambda = svd.singularValues();
        const Eigen::Matrix3d& V = svd.matrixV();

        lambda(2) = 0.0;
        const Eigen::Matrix3d E_21 = U * lambda.asDiagonal() * V.transpose();
        return E_21.cast<float>();
    }

    static std::vector<Eigen::Matrix3f> ComputeE21Minimal(const eigen_aligned_vector<Eigen::Vector3d>& x1,
                                                          const eigen_aligned_vector<Eigen::Vector3d>& x2) {
        std::vector<Eigen::Matrix3f> E_mats;
        E_mats.reserve(10);

        bool success = false;
        const Eigen::Matrix<double, 9, 4> E_basis = FindNullspaceOfEpipolarConstraint(x1, x2, success);
        if (!success) {
            return E_mats;
        }

        const Eigen::Matrix<double, 10, 20> constraint_matrix = FormPolynomialConstraintMatrix(E_basis);

        Eigen::FullPivLU<Mat10_t> c_lu(constraint_matrix.block<10, 10>(0, 0));
        const Mat10_t eliminated_matrix = c_lu.solve(constraint_matrix.block<10, 10>(0, 10));

        Mat10_t action_matrix = Mat10_t::Zero();
        action_matrix.block<3, 10>(0, 0) = eliminated_matrix.block<3, 10>(0, 0);
        action_matrix.row(3) = eliminated_matrix.row(4);
        action_matrix.row(4) = eliminated_matrix.row(5);
        action_matrix.row(5) = eliminated_matrix.row(7);
        action_matrix(6, 0) = -1.0;
        action_matrix(7, 1) = -1.0;
        action_matrix(8, 3) = -1.0;
        action_matrix(9, 6) = -1.0;

        Eigen::EigenSolver<Mat10_t> eigensolver(action_matrix);
        const auto& eig_vecs = eigensolver.eigenvectors();
        const auto& eig_vals = eigensolver.eigenvalues();

        for (int s = 0; s < 10; ++s) {
            if (eig_vals(s).imag() != 0) {
                continue;
            }
            Eigen::Matrix3d E;
            Eigen::Map<Eigen::Matrix<double, 9, 1>>(E.data()) = E_basis * eig_vecs.col(s).tail<4>().real();
            E_mats.emplace_back(E.transpose().cast<float>());
        }

        return E_mats;
    }

    unsigned int CheckInliers(const Eigen::Matrix3f& E_21, std::vector<bool>& is_inlier_match, float& cost) const {
        unsigned int num_inliers = 0;
        const auto num_points = static_cast<unsigned int>(matches_12_.size());

        is_inlier_match.assign(num_points, false);
        cost = 0.f;

        // Stella-vslam: 1 deg threshold in bearing-to-epipolar-plane angle
        const float cos_angle_thr = std::cos(1.0f * static_cast<float>(M_PI) / 180.0f);

        const Eigen::Matrix3f E_12 = E_21.transpose();

        for (unsigned int i = 0; i < num_points; ++i) {
            const auto& m = matches_12_.at(i);
            const Eigen::Vector3f& bearing_1 = bearings_1_.at(m.first);
            const Eigen::Vector3f& bearing_2 = bearings_2_.at(m.second);

            const Eigen::Vector3f epiplane_in_2 = E_21 * bearing_1;
            const float n2 = epiplane_in_2.norm();
            const float cos_in_2 = (n2 > 1e-8f) ? (epiplane_in_2.cross(bearing_2).norm() / n2) : 0.f;

            const Eigen::Vector3f epiplane_in_1 = E_12 * bearing_2;
            const float n1 = epiplane_in_1.norm();
            const float cos_in_1 = (n1 > 1e-8f) ? (epiplane_in_1.cross(bearing_1).norm() / n1) : 0.f;

            const float worst_cos_angle = std::min(cos_in_1, cos_in_2);

            if (cos_angle_thr < worst_cos_angle) {
                is_inlier_match.at(i) = true;
                cost += 1.0f - worst_cos_angle;
                num_inliers++;
            }
            else {
                is_inlier_match.at(i) = false;
                cost += 1.0f - cos_angle_thr;
            }
        }

        return num_inliers;
    }

    const std::vector<Eigen::Vector3f>& bearings_1_;
    const std::vector<Eigen::Vector3f>& bearings_2_;
    const std::vector<std::pair<int,int>>& matches_12_;

    bool solution_is_valid_ = false;
    float best_cost_ = 0.f;
    Eigen::Matrix3f best_E_21_ = Eigen::Matrix3f::Zero();
    std::vector<bool> is_inlier_match_;
    std::mt19937 random_engine_;
};


} // anonymous namespace


bool ReconstructFromBearingsEquirect(const std::vector<Eigen::Vector3f> &bearings1,
                                    const std::vector<Eigen::Vector3f> &bearings2,
                                    const std::vector<int> &vMatches12,
                                    Sophus::SE3f &T21,
                                    std::vector<cv::Point3f> &vP3D,
                                    std::vector<bool> &vbTriangulated,
                                    const float cos_angle_thr,
                                    const float reproj_err_thr,
                                    const int num_ransac_iters,
                                    const int min_num_triangulated,
                                    const float parallax_deg_thr)
{
    // Stella-vslam aligned initialization for equirectangular cameras.
    // Key design choices:
    //   1. Use bearing vectors as primary observations
    //   2. Essential matrix estimation via 5-point RANSAC
    //   3. Bidirectional epipolar cos-angle check (stella-vslam style)
    //   4. Do NOT enforce positive depth (depth_is_positive = false)
    //   5. Bearing-space reprojection error check
    
    // Output arrays are aligned to frame-1 keypoints (same as ORB-SLAM3 original initializer).
    vP3D.assign(bearings1.size(), cv::Point3f(0,0,0));
    vbTriangulated.assign(bearings1.size(), false);

    if (bearings1.empty() || bearings2.empty()) return false;

    // Build match list: (idx1 in frame1, idx2 in frame2)
    std::vector<std::pair<int,int>> matches;
    matches.reserve(std::min(vMatches12.size(), bearings1.size()));

    const int N1 = static_cast<int>(bearings1.size());
    const int N2 = static_cast<int>(bearings2.size());
    const int M  = static_cast<int>(vMatches12.size());

    for (int i1 = 0; i1 < M; ++i1) {
        if (i1 < 0 || i1 >= N1) continue;
        const int i2 = vMatches12[i1];
        if (i2 < 0 || i2 >= N2) continue;
        matches.emplace_back(i1, i2);
    }
    const int N = static_cast<int>(matches.size());
    
    // Stella-vslam: min_num_valid_pts check
    if (N < min_num_triangulated) {
        std::cout << "[PANO_INIT] Not enough matches: " << N << " < " << min_num_triangulated << std::endl;
        return false;
    }

    
    // Stella-vslam aligned: estimate E with Stewenius 5-point + RANSAC directly on bearing vectors
    // (no "front-facing" filtering; sampling and scoring follow stella-vslam)
    EssentialSolverBearingsStewenius essential_solver(bearings1, bearings2, matches, /*use_fixed_seed=*/false);
    essential_solver.FindViaRansac(static_cast<unsigned int>(num_ransac_iters), /*recompute=*/false, /*min_set_size=*/5);

    if (!essential_solver.SolutionIsValid()) {
        std::cout << "[PANO_INIT] 5pt RANSAC failed to find a valid E" << std::endl;
        return false;
    }

    const Eigen::Matrix3f bestE = essential_solver.GetBestE21();
    const std::vector<bool> inliers = essential_solver.GetInlierMatches();

    int bestInliers = 0;
    std::vector<char> bestMask(N, 0);
    for (int i = 0; i < N; ++i) {
        if (inliers.at(static_cast<size_t>(i))) {
            bestMask[i] = 1;
            bestInliers++;
        }
    }

    std::cout << "[PANO_INIT] RANSAC bestInliers=" << bestInliers << "/" << N << std::endl;
    if (bestInliers < min_num_triangulated) {
        std::cout << "[PANO_INIT] Failed: bestInliers < min_num_triangulated" << std::endl;
        return false;
    }

// Decompose E to candidates
    Eigen::JacobiSVD<Eigen::Matrix3f> svd(bestE, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Eigen::Matrix3f U = svd.matrixU();
    Eigen::Matrix3f Vt = svd.matrixV().transpose();
    if (U.determinant() < 0) U = -U;
    if (Vt.determinant() < 0) Vt = -Vt;

    Eigen::Matrix3f W;
    W << 0.f,-1.f,0.f,
         1.f, 0.f,0.f,
         0.f, 0.f,1.f;

    Eigen::Matrix3f R1 = U * W * Vt;
    Eigen::Matrix3f R2 = U * W.transpose() * Vt;
    if (R1.determinant() < 0) R1 = -R1;
    if (R2.determinant() < 0) R2 = -R2;

    Eigen::Vector3f t = U.col(2);
    if (t.norm() < 1e-8f) return false;
    t.normalize();

    struct Candidate {
        Eigen::Matrix3f R;
        Eigen::Vector3f t;
    };
    std::vector<Candidate> cands = {
        {R1,  t},
        {R1, -t},
        {R2,  t},
        {R2, -t}
    };

    int bestGood = -1;
    float bestParallax = 0.f;
    Sophus::SE3f bestT21;
    std::vector<cv::Point3f> bestP3D(bearings1.size(), cv::Point3f(0,0,0));
    std::vector<bool> bestTri(bearings1.size(), false);
    
    // Stella-vslam aligned: record valid_pts for each hypothesis for ambiguity check
    std::vector<int> candGoodCounts;
    candGoodCounts.reserve(cands.size());

    // Evaluate candidates (stella-style for equirect: do NOT enforce positive depth strictly; use bearing reprojection gates)
    // Stella-vslam: reproj_err_thr is in pixels, convert to bearing angle for equirectangular
    // Approximate: 1 pixel ≈ 2*PI / image_width radians for equirect
    // For generality, we use reproj_err_thr as bearing angle threshold directly (in radians)
    const float reproj_angle_thr = reproj_err_thr;
    (void)parallax_deg_thr; // Will be used in final check
    
    for (const auto &cand : cands) {
        const Eigen::Matrix3f &R21 = cand.R;
        const Eigen::Vector3f &t21 = cand.t;

        int good = 0;
        std::vector<float> cosParallax;
        cosParallax.reserve(bestInliers);

        std::vector<cv::Point3f> P3Dtmp(bearings1.size(), cv::Point3f(0,0,0));
        std::vector<bool> Tritmp(bearings1.size(), false);

        for (int i = 0; i < N; ++i) {
            if (!bestMask[i]) continue;
            const auto &m = matches[i];
            const int i1 = m.first;
            const int i2 = m.second;

            const Eigen::Vector3f &b1 = bearings1[i1];
            const Eigen::Vector3f &b2 = bearings2[i2];

            Eigen::Vector3f X1;
            if (!TriangulateBearingsLS(b1, b2, R21, t21, X1)) continue;

            // Stella-vslam: do NOT enforce positive depth for equirectangular
            // (depth_is_positive = false in stella config)
            
            // Reprojection check as bearing angles
            const float X1_norm = X1.norm();
            if (X1_norm < 1e-8f) continue;
            Eigen::Vector3f b1p = X1 / X1_norm;
            
            Eigen::Vector3f X2 = R21 * X1 + t21;
            const float X2_norm = X2.norm();
            if (X2_norm < 1e-8f) continue;
            Eigen::Vector3f b2p = X2 / X2_norm;

            const float ang1 = BearingReprojAngle(b1, b1p);
            const float ang2 = BearingReprojAngle(b2, b2p);
            if (ang1 > reproj_angle_thr || ang2 > reproj_angle_thr) continue;

            // Parallax (angle between rays in world frame)
            const Eigen::Vector3f b2_in_1 = (R21.transpose() * b2).normalized();
            const float cpar = clampf(b1.dot(b2_in_1), -1.f, 1.f);
            cosParallax.push_back(cpar);

            P3Dtmp[i1] = cv::Point3f(X1.x(), X1.y(), X1.z());
            Tritmp[i1] = true;
            good++;
        }
        
        // Record good count for ambiguity check
        candGoodCounts.push_back(good);

        float parallaxDeg = 0.f;
        if (!cosParallax.empty()) {
            std::sort(cosParallax.begin(), cosParallax.end());
            const int idx = std::min(50, static_cast<int>(cosParallax.size()) - 1);
            parallaxDeg = std::acos(cosParallax[idx]) * 180.f / static_cast<float>(M_PI);
        }

        if (good > bestGood || (good == bestGood && parallaxDeg > bestParallax)) {
            bestGood = good;
            bestParallax = parallaxDeg;
            bestT21 = Sophus::SE3f(R21, t21);
            bestP3D.swap(P3Dtmp);
            bestTri.swap(Tritmp);
        }
    }
    
    // Stella-vslam aligned: reject if most plausible hypothesis is unclear
    // Count how many hypotheses have good > 0.8 * bestGood
    int numSimilar = 0;
    for (int g : candGoodCounts) {
        if (g > static_cast<int>(0.8f * bestGood)) {
            numSimilar++;
        }
    }
    if (numSimilar > 1) {
        std::cout << "[PANO_INIT] Failed: ambiguous hypothesis (" << numSimilar 
                  << " candidates have good > 0.8*best=" << static_cast<int>(0.8f * bestGood) << ")" << std::endl;
        return false;
    }

    // Stella-vslam style final checks:
    // 1. bestGood >= min_num_triangulated
    // 2. bestParallax >= parallax_deg_thr
    std::cout << "[PANO_INIT] Final: triangulated=" << bestGood 
              << " parallax=" << bestParallax << "deg" << std::endl;
              
    if (bestGood < min_num_triangulated) {
        std::cout << "[PANO_INIT] Failed: triangulated < min_num_triangulated (" 
                  << bestGood << " < " << min_num_triangulated << ")" << std::endl;
        return false;
    }
    
    if (bestParallax < parallax_deg_thr) {
        std::cout << "[PANO_INIT] Failed: parallax < parallax_deg_thr ("
                  << bestParallax << " < " << parallax_deg_thr << ")" << std::endl;
        return false;
    }

    T21 = bestT21;
    vP3D.swap(bestP3D);
    vbTriangulated.swap(bestTri);
    return true;
}

} //namespace ORB_SLAM