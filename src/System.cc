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



#include "System.h"
#include "Converter.h"
#include "Frame.h"
#include <opencv2/aruco.hpp>
#include <opencv2/imgcodecs.hpp>
#include <Eigen/Dense>
#include <unordered_map>
#include <unordered_set>
#include <chrono>
#include <algorithm>
#include <cctype>
#include <thread>
#include <pangolin/pangolin.h>
#include <iomanip>
#include <openssl/md5.h>
#include <boost/serialization/base_object.hpp>
#include <boost/serialization/string.hpp>
#include <boost/archive/text_iarchive.hpp>
#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>

namespace ORB_SLAM3
{

namespace
{
static inline double Rad2Deg(double r) { return r * 180.0 / M_PI; }

static bool TriangulateLeastSquares(
    const std::vector<Eigen::Vector3d>& rays,
    const std::vector<Eigen::Vector3d>& centers,
    Eigen::Vector3d& X)
{
    const size_t n = rays.size();
    if(n < 2) return false;

    Eigen::MatrixXd A(3 * n, 3);
    Eigen::VectorXd b(3 * n);
    for(size_t i = 0; i < n; ++i)
    {
        const Eigen::Vector3d& r = rays[i];
        Eigen::Matrix3d R = Eigen::Matrix3d::Identity() - r * r.transpose();
        A.block<3,3>(3 * i, 0) = R;
        b.segment<3>(3 * i) = R * centers[i];
    }

    X = A.jacobiSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(b);
    return X.allFinite();
}

static double RayAngularErrorDeg(const Eigen::Vector3d& ray,
                                 const Eigen::Vector3d& C,
                                 const Eigen::Vector3d& X)
{
    Eigen::Vector3d v = X - C;
    const double nv = v.norm();
    if(nv < 1e-12) return 1e9;
    v /= nv;

    double c = v.dot(ray);
    if(c >  1.0) c =  1.0;
    if(c < -1.0) c = -1.0;

    return Rad2Deg(std::acos(c));
}

static double MaxParallaxDeg(const std::vector<Eigen::Vector3d>& rays,
                             const std::vector<int>& idxs)
{
    double max_deg = 0.0;
    for(size_t a = 0; a < idxs.size(); ++a)
    {
        for(size_t b = a + 1; b < idxs.size(); ++b)
        {
            const int ia = idxs[a];
            const int ib = idxs[b];
            double c = rays[ia].dot(rays[ib]);
            if(c >  1.0) c =  1.0;
            if(c < -1.0) c = -1.0;
            double deg = Rad2Deg(std::acos(c));
            if(deg > max_deg) max_deg = deg;
        }
    }
    return max_deg;
}

static bool TriangulateRobustStrict(
    const std::vector<Eigen::Vector3d>& rays,
    const std::vector<Eigen::Vector3d>& centers,
    Eigen::Vector3d& X_best,
    std::vector<int>* out_inliers,
    int ransac_iters,
    double inlier_ang_deg,
    double min_parallax_deg,
    int min_inliers)
{
    const int N = (int)rays.size();
    if(N < 2) return false;

    auto cheirality_ok = [&](int i, const Eigen::Vector3d& X)->bool
    {
        Eigen::Vector3d dir = X - centers[i];
        return dir.dot(rays[i]) > 0.0;
    };

    std::mt19937 rng(0x1234567);
    std::uniform_int_distribution<int> uni(0, N - 1);

    std::vector<int> best_inliers;
    Eigen::Vector3d best_X(0,0,0);

    for(int it = 0; it < ransac_iters; ++it)
    {
        int i = uni(rng);
        int j = uni(rng);
        if(i == j) continue;

        // Parallax gate (two-sample)
        double c = rays[i].dot(rays[j]);
        if(c >  1.0) c =  1.0;
        if(c < -1.0) c = -1.0;
        double para = Rad2Deg(std::acos(c));
        if(para < min_parallax_deg) continue;

        // Hypothesis from 2 obs
        Eigen::Vector3d X;
        {
            std::vector<Eigen::Vector3d> r2{rays[i], rays[j]};
            std::vector<Eigen::Vector3d> c2{centers[i], centers[j]};
            if(!TriangulateLeastSquares(r2, c2, X)) continue;
        }
        if(!cheirality_ok(i, X) || !cheirality_ok(j, X)) continue;

        std::vector<int> inliers;
        inliers.reserve(N);
        for(int k = 0; k < N; ++k)
        {
            if(!cheirality_ok(k, X)) continue;
            const double ang = RayAngularErrorDeg(rays[k], centers[k], X);
            if(ang <= inlier_ang_deg)
                inliers.push_back(k);
        }

        if(inliers.size() > best_inliers.size())
        {
            best_inliers.swap(inliers);
            best_X = X;
        }
    }

    if((int)best_inliers.size() < std::max(2, min_inliers))
        return false;

    // Inlier parallax check
    const double max_para = MaxParallaxDeg(rays, best_inliers);
    if(max_para < min_parallax_deg)
        return false;

    // Refine with all inliers
    {
        std::vector<Eigen::Vector3d> r_in, c_in;
        r_in.reserve(best_inliers.size());
        c_in.reserve(best_inliers.size());
        for(int idx : best_inliers)
        {
            r_in.push_back(rays[idx]);
            c_in.push_back(centers[idx]);
        }
        if(!TriangulateLeastSquares(r_in, c_in, X_best))
            return false;
    }

    // Final re-check inliers after refine
    std::vector<int> final_in;
    final_in.reserve(best_inliers.size());
    for(int idx : best_inliers)
    {
        if(!cheirality_ok(idx, X_best)) continue;
        const double ang = RayAngularErrorDeg(rays[idx], centers[idx], X_best);
        if(ang <= inlier_ang_deg)
            final_in.push_back(idx);
    }

    if((int)final_in.size() < std::max(2, min_inliers))
        return false;

    if(out_inliers) *out_inliers = std::move(final_in);
    return true;
}

static double MeanAngularErrorDeg(const std::vector<Eigen::Vector3d>& rays,
                                  const std::vector<Eigen::Vector3d>& centers,
                                  const Eigen::Vector3d& X,
                                  const std::vector<int>& inliers)
{
    if(inliers.empty()) return 1e9;
    double sum = 0.0;
    for(int idx : inliers)
        sum += RayAngularErrorDeg(rays[idx], centers[idx], X);
    return sum / (double)inliers.size();
}
} // anonymous namespace
namespace
{
static inline std::string ToUpperCopy(std::string s)
{
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c){ return (unsigned char)std::toupper(c); });
    return s;
}

// Parse string like: "6x6_1000-20" or "DICT_6X6_1000-20"
static inline bool ParseArucoIdString(const std::string &idStr, std::string &dictNameOut, int &markerIdOut)
{
    dictNameOut.clear();
    markerIdOut = -1;
    if(idStr.empty()) return false;
    const size_t pos = idStr.rfind('-');
    if(pos == std::string::npos || pos==0 || pos+1>=idStr.size()) return false;
    dictNameOut = idStr.substr(0,pos);
    try { markerIdOut = std::stoi(idStr.substr(pos+1)); }
    catch(...) { return false; }

    while(!dictNameOut.empty() && std::isspace((unsigned char)dictNameOut.front())) dictNameOut.erase(dictNameOut.begin());
    while(!dictNameOut.empty() && std::isspace((unsigned char)dictNameOut.back())) dictNameOut.pop_back();

    return markerIdOut >= 0 && !dictNameOut.empty();
}

static inline int ArucoDictFromName(const std::string &dictName)
{
    std::string s = ToUpperCopy(dictName);
    if(s.rfind("DICT_",0)==0) s = s.substr(5);

    using cv::aruco::PREDEFINED_DICTIONARY_NAME;
    if(s=="4X4_50") return (int)PREDEFINED_DICTIONARY_NAME::DICT_4X4_50;
    if(s=="4X4_100") return (int)PREDEFINED_DICTIONARY_NAME::DICT_4X4_100;
    if(s=="4X4_250") return (int)PREDEFINED_DICTIONARY_NAME::DICT_4X4_250;
    if(s=="4X4_1000") return (int)PREDEFINED_DICTIONARY_NAME::DICT_4X4_1000;

    if(s=="5X5_50") return (int)PREDEFINED_DICTIONARY_NAME::DICT_5X5_50;
    if(s=="5X5_100") return (int)PREDEFINED_DICTIONARY_NAME::DICT_5X5_100;
    if(s=="5X5_250") return (int)PREDEFINED_DICTIONARY_NAME::DICT_5X5_250;
    if(s=="5X5_1000") return (int)PREDEFINED_DICTIONARY_NAME::DICT_5X5_1000;

    if(s=="6X6_50") return (int)PREDEFINED_DICTIONARY_NAME::DICT_6X6_50;
    if(s=="6X6_100") return (int)PREDEFINED_DICTIONARY_NAME::DICT_6X6_100;
    if(s=="6X6_250") return (int)PREDEFINED_DICTIONARY_NAME::DICT_6X6_250;
    if(s=="6X6_1000") return (int)PREDEFINED_DICTIONARY_NAME::DICT_6X6_1000;

    if(s=="7X7_50") return (int)PREDEFINED_DICTIONARY_NAME::DICT_7X7_50;
    if(s=="7X7_100") return (int)PREDEFINED_DICTIONARY_NAME::DICT_7X7_100;
    if(s=="7X7_250") return (int)PREDEFINED_DICTIONARY_NAME::DICT_7X7_250;
    if(s=="7X7_1000") return (int)PREDEFINED_DICTIONARY_NAME::DICT_7X7_1000;

    if(s=="ARUCO_ORIGINAL" || s=="ORIGINAL") return (int)PREDEFINED_DICTIONARY_NAME::DICT_ARUCO_ORIGINAL;

    if(s=="APRILTAG_16H5") return (int)PREDEFINED_DICTIONARY_NAME::DICT_APRILTAG_16h5;
    if(s=="APRILTAG_25H9") return (int)PREDEFINED_DICTIONARY_NAME::DICT_APRILTAG_25h9;
    if(s=="APRILTAG_36H10") return (int)PREDEFINED_DICTIONARY_NAME::DICT_APRILTAG_36h10;
    if(s=="APRILTAG_36H11") return (int)PREDEFINED_DICTIONARY_NAME::DICT_APRILTAG_36h11;

    return -1;
}

static inline Eigen::Vector3d PixelToRayPinhole(double x, double y, double fx, double fy, double cx, double cy)
{
    Eigen::Vector3d ray((x - cx) / fx, (y - cy) / fy, 1.0);
    ray.normalize();
    return ray;
}

// Keep identical behavior to your external project: return true before reprojection-error check.
static inline bool TriangulateRobust(
    const std::vector<Eigen::Vector3d>& rays,
    const std::vector<Eigen::Vector3d>& centers,
    Eigen::Vector3d& point3D,
    double min_angle_deg = 1,
    double max_reproj_error = 4.0)
{
    const size_t n = rays.size();
    if (n < 2) return false;

    Eigen::MatrixXd A(3 * n, 3);
    Eigen::VectorXd b(3 * n);
    for (size_t i = 0; i < n; ++i) {
        Eigen::Matrix3d R = Eigen::Matrix3d::Identity() - rays[i] * rays[i].transpose();
        A.block<3, 3>((int)(3 * i), 0) = R;
        b.segment<3>((int)(3 * i)) = R * centers[i];
    }
    point3D = A.jacobiSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(b);

    for (size_t i = 0; i < n; ++i) {
        Eigen::Vector3d dir = point3D - centers[i];
        if (dir.dot(rays[i]) < 0.0) return false;
    }

    return true;

    // unreachable (kept to match your external code)
    double total = 0.0;
    for (size_t i = 0; i < n; ++i) {
        Eigen::Vector3d diff = (point3D - centers[i]);
        Eigen::Vector3d proj = rays[i] * diff.dot(rays[i]);
        total += (diff - proj).norm();
    }
    double avg = total / n;
    return avg <= max_reproj_error * 0.05;
}

} // anonymous namespace

Verbose::eLevel Verbose::th = Verbose::VERBOSITY_NORMAL;

System::System(const string &strVocFile, const string &strSettingsFile, const eSensor sensor,
               const bool bUseViewer, const int initFr, const string &strSequence):
    mSensor(sensor), mpViewer(static_cast<Viewer*>(NULL)), mbReset(false), mbResetActiveMap(false),
    mbActivateLocalizationMode(false), mbDeactivateLocalizationMode(false), mbShutDown(false)
{
    // Output welcome message
    cout << endl <<
    "ORB-SLAM3 Copyright (C) 2017-2020 Carlos Campos, Richard Elvira, Juan J. Gómez, José M.M. Montiel and Juan D. Tardós, University of Zaragoza." << endl <<
    "ORB-SLAM2 Copyright (C) 2014-2016 Raúl Mur-Artal, José M.M. Montiel and Juan D. Tardós, University of Zaragoza." << endl <<
    "This program comes with ABSOLUTELY NO WARRANTY;" << endl  <<
    "This is free software, and you are welcome to redistribute it" << endl <<
    "under certain conditions. See LICENSE.txt." << endl << endl;

    cout << "Input sensor was set to: ";

    if(mSensor==MONOCULAR)
        cout << "Monocular" << endl;
    else if(mSensor==STEREO)
        cout << "Stereo" << endl;
    else if(mSensor==RGBD)
        cout << "RGB-D" << endl;
    else if(mSensor==IMU_MONOCULAR)
        cout << "Monocular-Inertial" << endl;
    else if(mSensor==IMU_STEREO)
        cout << "Stereo-Inertial" << endl;
    else if(mSensor==IMU_RGBD)
        cout << "RGB-D-Inertial" << endl;

    //Check settings file
    cv::FileStorage fsSettings(strSettingsFile.c_str(), cv::FileStorage::READ);
    cv::FileNode nEnable = fsSettings["Aruco.Enable"];
    cv::FileNode nWidth  = fsSettings["Aruco.Width"];
    cv::FileNode nID     = fsSettings["Aruco.ID"];

    mbArucoScaleEnable = (!nEnable.empty() && (int)nEnable != 0);
    mArucoWidthM       = (!nWidth.empty() ? (float)nWidth : 0.0f);
    mArucoIdStr        = (!nID.empty() ? (std::string)nID : std::string());
    std::string dictName;
    int markerId = -1;
    if(ParseArucoIdString(mArucoIdStr, dictName, markerId))
        mArucoMarkerId = markerId;
    else
        mArucoMarkerId = -1;

    std::cout << "[ARUCO] cache enable=" << mbArucoScaleEnable
          << " width=" << mArucoWidthM
          << " idStr='" << mArucoIdStr << "' id=" << mArucoMarkerId << std::endl;
    if(!fsSettings.isOpened())
    {
       cerr << "Failed to open settings file at: " << strSettingsFile << endl;
       exit(-1);
    }

    cv::FileNode node = fsSettings["File.version"];
    if(!node.empty() && node.isString() && node.string() == "1.0"){
        settings_ = new Settings(strSettingsFile,mSensor);

        mStrLoadAtlasFromFile = settings_->atlasLoadFile();
        mStrSaveAtlasToFile = settings_->atlasSaveFile();

        cout << (*settings_) << endl;
    }
    else{
        settings_ = nullptr;
        cv::FileNode node = fsSettings["System.LoadAtlasFromFile"];
        if(!node.empty() && node.isString())
        {
            mStrLoadAtlasFromFile = (string)node;
        }

        node = fsSettings["System.SaveAtlasToFile"];
        if(!node.empty() && node.isString())
        {
            mStrSaveAtlasToFile = (string)node;
        }
    }

    node = fsSettings["loopClosing"];
    bool activeLC = true;
    if(!node.empty())
    {
        activeLC = static_cast<int>(fsSettings["loopClosing"]) != 0;
    }

    mStrVocabularyFilePath = strVocFile;

    bool loadedAtlas = false;

    if(mStrLoadAtlasFromFile.empty())
    {
        //Load ORB Vocabulary
        cout << endl << "Loading ORB Vocabulary. This could take a while..." << endl;

        mpVocabulary = new ORBVocabulary();
        bool bVocLoad = mpVocabulary->loadFromTextFile(strVocFile);
        if(!bVocLoad)
        {
            cerr << "Wrong path to vocabulary. " << endl;
            cerr << "Falied to open at: " << strVocFile << endl;
            exit(-1);
        }
        cout << "Vocabulary loaded!" << endl << endl;

        //Create KeyFrame Database
        mpKeyFrameDatabase = new KeyFrameDatabase(*mpVocabulary);

        //Create the Atlas
        cout << "Initialization of Atlas from scratch " << endl;
        mpAtlas = new Atlas(0);
    }
    else
    {
        //Load ORB Vocabulary
        cout << endl << "Loading ORB Vocabulary. This could take a while..." << endl;

        mpVocabulary = new ORBVocabulary();
        bool bVocLoad = mpVocabulary->loadFromTextFile(strVocFile);
        if(!bVocLoad)
        {
            cerr << "Wrong path to vocabulary. " << endl;
            cerr << "Falied to open at: " << strVocFile << endl;
            exit(-1);
        }
        cout << "Vocabulary loaded!" << endl << endl;

        //Create KeyFrame Database
        mpKeyFrameDatabase = new KeyFrameDatabase(*mpVocabulary);

        cout << "Load File" << endl;

        // Load the file with an earlier session
        //clock_t start = clock();
        cout << "Initialization of Atlas from file: " << mStrLoadAtlasFromFile << endl;
        bool isRead = LoadAtlas(FileType::BINARY_FILE);

        if(!isRead)
        {
            cout << "Error to load the file, please try with other session file or vocabulary file" << endl;
            exit(-1);
        }
        //mpKeyFrameDatabase = new KeyFrameDatabase(*mpVocabulary);


        //cout << "KF in DB: " << mpKeyFrameDatabase->mnNumKFs << "; words: " << mpKeyFrameDatabase->mnNumWords << endl;

        loadedAtlas = true;

        mpAtlas->CreateNewMap();

        //clock_t timeElapsed = clock() - start;
        //unsigned msElapsed = timeElapsed / (CLOCKS_PER_SEC / 1000);
        //cout << "Binary file read in " << msElapsed << " ms" << endl;

        //usleep(10*1000*1000);
    }


    if (mSensor==IMU_STEREO || mSensor==IMU_MONOCULAR || mSensor==IMU_RGBD)
        mpAtlas->SetInertialSensor();

    //Create Drawers. These are used by the Viewer
    mpFrameDrawer = new FrameDrawer(mpAtlas);
    mpMapDrawer = new MapDrawer(mpAtlas, strSettingsFile, settings_);

    //Initialize the Tracking thread
    //(it will live in the main thread of execution, the one that called this constructor)
    cout << "Seq. Name: " << strSequence << endl;
    mpTracker = new Tracking(this, mpVocabulary, mpFrameDrawer, mpMapDrawer,
                             mpAtlas, mpKeyFrameDatabase, strSettingsFile, mSensor, settings_, strSequence);

    // Initialize preprocessing mask if configured
    if(settings_ && settings_->hasMask()) {
        cv::Size imSize = settings_->newImSize();
        Frame::InitMask(imSize.width, imSize.height, settings_->maskRects());
    }

    //Initialize the Local Mapping thread and launch
    mpLocalMapper = new LocalMapping(this, mpAtlas, mSensor==MONOCULAR || mSensor==IMU_MONOCULAR,
                                     mSensor==IMU_MONOCULAR || mSensor==IMU_STEREO || mSensor==IMU_RGBD, strSequence);
    mptLocalMapping = new thread(&ORB_SLAM3::LocalMapping::Run,mpLocalMapper);
    mpLocalMapper->mInitFr = initFr;
    if(settings_)
        mpLocalMapper->mThFarPoints = settings_->thFarPoints();
    else
        mpLocalMapper->mThFarPoints = fsSettings["thFarPoints"];
    if(mpLocalMapper->mThFarPoints!=0)
    {
        cout << "Discard points further than " << mpLocalMapper->mThFarPoints << " m from current camera" << endl;
        mpLocalMapper->mbFarPoints = true;
    }
    else
        mpLocalMapper->mbFarPoints = false;

    //Initialize the Loop Closing thread and launch
    // mSensor!=MONOCULAR && mSensor!=IMU_MONOCULAR
    mpLoopCloser = new LoopClosing(mpAtlas, mpKeyFrameDatabase, mpVocabulary, mSensor!=MONOCULAR, activeLC); // mSensor!=MONOCULAR);
    mptLoopClosing = new thread(&ORB_SLAM3::LoopClosing::Run, mpLoopCloser);

    //Set pointers between threads
    mpTracker->SetLocalMapper(mpLocalMapper);
    mpTracker->SetLoopClosing(mpLoopCloser);

    mpLocalMapper->SetTracker(mpTracker);
    mpLocalMapper->SetLoopCloser(mpLoopCloser);

    mpLoopCloser->SetTracker(mpTracker);
    mpLoopCloser->SetLocalMapper(mpLocalMapper);

    //usleep(10*1000*1000);

    //Initialize the Viewer thread and launch
    if(bUseViewer)
    //if(false) // TODO
    {
        mpViewer = new Viewer(this, mpFrameDrawer,mpMapDrawer,mpTracker,strSettingsFile,settings_);
        mptViewer = new thread(&Viewer::Run, mpViewer);
        mpTracker->SetViewer(mpViewer);
        mpLoopCloser->mpViewer = mpViewer;
        mpViewer->both = mpFrameDrawer->both;
    }

    // Fix verbosity
    Verbose::SetTh(Verbose::VERBOSITY_QUIET);

}

Sophus::SE3f System::TrackStereo(const cv::Mat &imLeft, const cv::Mat &imRight, const double &timestamp, const vector<IMU::Point>& vImuMeas, string filename)
{
    if(mSensor!=STEREO && mSensor!=IMU_STEREO)
    {
        cerr << "ERROR: you called TrackStereo but input sensor was not set to Stereo nor Stereo-Inertial." << endl;
        exit(-1);
    }

    cv::Mat imLeftToFeed, imRightToFeed;
    if(settings_ && settings_->needToRectify()){
        cv::Mat M1l = settings_->M1l();
        cv::Mat M2l = settings_->M2l();
        cv::Mat M1r = settings_->M1r();
        cv::Mat M2r = settings_->M2r();

        cv::remap(imLeft, imLeftToFeed, M1l, M2l, cv::INTER_LINEAR);
        cv::remap(imRight, imRightToFeed, M1r, M2r, cv::INTER_LINEAR);
    }
    else if(settings_ && settings_->needToResize()){
        cv::resize(imLeft,imLeftToFeed,settings_->newImSize());
        cv::resize(imRight,imRightToFeed,settings_->newImSize());
    }
    else{
        imLeftToFeed = imLeft.clone();
        imRightToFeed = imRight.clone();
    }

    // Check mode change
    {
        unique_lock<mutex> lock(mMutexMode);
        if(mbActivateLocalizationMode)
        {
            mpLocalMapper->RequestStop();

            // Wait until Local Mapping has effectively stopped
            while(!mpLocalMapper->isStopped())
            {
                usleep(1000);
            }

            mpTracker->InformOnlyTracking(true);
            mbActivateLocalizationMode = false;
        }
        if(mbDeactivateLocalizationMode)
        {
            mpTracker->InformOnlyTracking(false);
            mpLocalMapper->Release();
            mbDeactivateLocalizationMode = false;
        }
    }

    // Check reset
    {
        unique_lock<mutex> lock(mMutexReset);
        if(mbReset)
        {
            mpTracker->Reset();
            mbReset = false;
            mbResetActiveMap = false;
        }
        else if(mbResetActiveMap)
        {
            mpTracker->ResetActiveMap();
            mbResetActiveMap = false;
        }
    }

    if (mSensor == System::IMU_STEREO)
        for(size_t i_imu = 0; i_imu < vImuMeas.size(); i_imu++)
            mpTracker->GrabImuData(vImuMeas[i_imu]);

    // std::cout << "start GrabImageStereo" << std::endl;
    Sophus::SE3f Tcw = mpTracker->GrabImageStereo(imLeftToFeed,imRightToFeed,timestamp,filename);

    // std::cout << "out grabber" << std::endl;

    unique_lock<mutex> lock2(mMutexState);
    mTrackingState = mpTracker->mState;
    mTrackedMapPoints = mpTracker->mCurrentFrame.mvpMapPoints;
    mTrackedKeyPointsUn = mpTracker->mCurrentFrame.mvKeysUn;

    return Tcw;
}

Sophus::SE3f System::TrackRGBD(const cv::Mat &im, const cv::Mat &depthmap, const double &timestamp, const vector<IMU::Point>& vImuMeas, string filename)
{
    if(mSensor!=RGBD  && mSensor!=IMU_RGBD)
    {
        cerr << "ERROR: you called TrackRGBD but input sensor was not set to RGBD." << endl;
        exit(-1);
    }

    cv::Mat imToFeed = im.clone();
    cv::Mat imDepthToFeed = depthmap.clone();
    if(settings_ && settings_->needToResize()){
        cv::Mat resizedIm;
        cv::resize(im,resizedIm,settings_->newImSize());
        imToFeed = resizedIm;

        cv::resize(depthmap,imDepthToFeed,settings_->newImSize());
    }

    // Check mode change
    {
        unique_lock<mutex> lock(mMutexMode);
        if(mbActivateLocalizationMode)
        {
            mpLocalMapper->RequestStop();

            // Wait until Local Mapping has effectively stopped
            while(!mpLocalMapper->isStopped())
            {
                usleep(1000);
            }

            mpTracker->InformOnlyTracking(true);
            mbActivateLocalizationMode = false;
        }
        if(mbDeactivateLocalizationMode)
        {
            mpTracker->InformOnlyTracking(false);
            mpLocalMapper->Release();
            mbDeactivateLocalizationMode = false;
        }
    }

    // Check reset
    {
        unique_lock<mutex> lock(mMutexReset);
        if(mbReset)
        {
            mpTracker->Reset();
            mbReset = false;
            mbResetActiveMap = false;
        }
        else if(mbResetActiveMap)
        {
            mpTracker->ResetActiveMap();
            mbResetActiveMap = false;
        }
    }

    if (mSensor == System::IMU_RGBD)
        for(size_t i_imu = 0; i_imu < vImuMeas.size(); i_imu++)
            mpTracker->GrabImuData(vImuMeas[i_imu]);

    Sophus::SE3f Tcw = mpTracker->GrabImageRGBD(imToFeed,imDepthToFeed,timestamp,filename);

    unique_lock<mutex> lock2(mMutexState);
    mTrackingState = mpTracker->mState;
    mTrackedMapPoints = mpTracker->mCurrentFrame.mvpMapPoints;
    mTrackedKeyPointsUn = mpTracker->mCurrentFrame.mvKeysUn;
    return Tcw;
}

Sophus::SE3f System::TrackMonocular(const cv::Mat &im, const double &timestamp, const vector<IMU::Point>& vImuMeas, string filename)
{

    {
        unique_lock<mutex> lock(mMutexReset);
        if(mbShutDown)
            return Sophus::SE3f();
    }

    if(mSensor!=MONOCULAR && mSensor!=IMU_MONOCULAR)
    {
        cerr << "ERROR: you called TrackMonocular but input sensor was not set to Monocular nor Monocular-Inertial." << endl;
        exit(-1);
    }

    cv::Mat imToFeed = im.clone();
    if(settings_ && settings_->needToResize()){
        cv::Mat resizedIm;
        cv::resize(im,resizedIm,settings_->newImSize());
        imToFeed = resizedIm;
    }

    // Check mode change
    {
        unique_lock<mutex> lock(mMutexMode);
        if(mbActivateLocalizationMode)
        {
            mpLocalMapper->RequestStop();

            // Wait until Local Mapping has effectively stopped
            while(!mpLocalMapper->isStopped())
            {
                usleep(1000);
            }

            mpTracker->InformOnlyTracking(true);
            mbActivateLocalizationMode = false;
        }
        if(mbDeactivateLocalizationMode)
        {
            mpTracker->InformOnlyTracking(false);
            mpLocalMapper->Release();
            mbDeactivateLocalizationMode = false;
        }
    }

    // Check reset
    {
        unique_lock<mutex> lock(mMutexReset);
        if(mbReset)
        {
            mpTracker->Reset();
            mbReset = false;
            mbResetActiveMap = false;
        }
        else if(mbResetActiveMap)
        {
            cout << "SYSTEM-> Reseting active map in monocular case" << endl;
            mpTracker->ResetActiveMap();
            mbResetActiveMap = false;
        }
    }

    if (mSensor == System::IMU_MONOCULAR)
        for(size_t i_imu = 0; i_imu < vImuMeas.size(); i_imu++)
            mpTracker->GrabImuData(vImuMeas[i_imu]);

    Sophus::SE3f Tcw = mpTracker->GrabImageMonocular(imToFeed,timestamp,filename);

    unique_lock<mutex> lock2(mMutexState);
    mTrackingState = mpTracker->mState;
    mTrackedMapPoints = mpTracker->mCurrentFrame.mvpMapPoints;
    mTrackedKeyPointsUn = mpTracker->mCurrentFrame.mvKeysUn;

    return Tcw;
}



void System::ActivateLocalizationMode()
{
    unique_lock<mutex> lock(mMutexMode);
    mbActivateLocalizationMode = true;
}

void System::DeactivateLocalizationMode()
{
    unique_lock<mutex> lock(mMutexMode);
    mbDeactivateLocalizationMode = true;
}

bool System::MapChanged()
{
    static int n=0;
    int curn = mpAtlas->GetLastBigChangeIdx();
    if(n<curn)
    {
        n=curn;
        return true;
    }
    else
        return false;
}

void System::Reset()
{
    unique_lock<mutex> lock(mMutexReset);
    mbReset = true;
}

void System::ResetActiveMap()
{
    unique_lock<mutex> lock(mMutexReset);
    mbResetActiveMap = true;
}


// ==============================
// ArUco-based scale recovery
// ==============================
// NOTE: You must add declarations + members in System.h:
//   struct ArucoKFRecord { unsigned long kf_id; double timestamp; std::string image_path; };
//   std::mutex mMutexArucoKF; std::vector<ArucoKFRecord> mvArucoKFRecords;
//   std::atomic<bool> mbArucoScaleApplied{false};   // optional
//   void RegisterArucoKeyFrame(unsigned long kf_id, double ts, const std::string& img);
//   bool RecoverScaleFromArucoAndApply();
//   bool ApplyScaleToAtlas(double scale);
//   bool EstimateScaleFromSingleArucoEdge01_ORB(const std::vector<KeyFrame*>& kfs, int aruco_id, double real_edge_length, double& out_scale) const;

void System::RegisterArucoKeyFrame(unsigned long kf_id, double ts, const std::string& img, const cv::Mat& gray)
{
    if(gray.empty())
        return;

    std::unique_lock<std::mutex> lock(mMutexArucoKF);

    // Optional: avoid duplicate consecutive records for the same KF
    if(!mvArucoKFRecords.empty() && mvArucoKFRecords.back().kf_id == kf_id)
        return;

    ArucoKFRecord r;
    r.kf_id = kf_id;
    r.timestamp = ts;
    r.image_path = img;
    r.gray = gray.clone(); // IMPORTANT: clone to own the pixels
    mvArucoKFRecords.push_back(std::move(r));
}

bool System::EstimateScaleFromSingleArucoEdge01_ORB(
    const std::vector<KeyFrame*>& kfs,
    const std::unordered_map<unsigned long, cv::Mat>& kfgray,
    int aruco_id,
    double real_edge_length,
    double& out_scale) const
{
    std::cout << "\n========== [ARUCO] EstimateScaleFromSingleArucoEdge01 ==========\n"
              << "aruco_id         : " << aruco_id << "   (allowed: 17 or 20)\n"
              << "edge (corner 0-1)\n"
              << "real_edge_length : " << real_edge_length << " (m)\n";

    // keep your hard rule (17/20)
    if(!(aruco_id == 17 || aruco_id == 20))
    {
        std::cerr << "[ARUCO][ERROR] aruco_id must be 17 or 20\n";
        return false;
    }
    if(real_edge_length <= 0.0)
    {
        std::cerr << "[ARUCO][ERROR] real_edge_length must be > 0\n";
        return false;
    }
    if(kfs.size() < 2)
    {
        std::cerr << "[ARUCO][ERROR] need >=2 KeyFrames\n";
        return false;
    }

    // Dictionary: fixed 6x6_1000 to match your ID "6x6_1000-17"
    cv::Ptr<cv::aruco::Dictionary> dict =
        cv::aruco::getPredefinedDictionary(cv::aruco::DICT_6X6_1000);
    cv::Ptr<cv::aruco::DetectorParameters> params =
        cv::aruco::DetectorParameters::create();

    // Collect observations (corner0 and corner1) as (ray_w, Cw)
    std::vector<Eigen::Vector3d> rays0, centers0;
    std::vector<Eigen::Vector3d> rays1, centers1;

    int frames_total = 0;
    int frames_cache_ok = 0;
    int frames_with_any = 0;
    int frames_with_target = 0;

    rays0.reserve(kfs.size());
    rays1.reserve(kfs.size());
    centers0.reserve(kfs.size());
    centers1.reserve(kfs.size());

    for(KeyFrame* pKF : kfs)
    {
        ++frames_total;
        if(!pKF) continue;

        // get cached gray by KF id
        cv::Mat frame;
        auto itg = kfgray.find(pKF->mnId);
        if(itg != kfgray.end()) frame = itg->second;
        if(frame.empty()) continue;
        ++frames_cache_ok;

        std::vector<int> ids;
        std::vector<std::vector<cv::Point2f>> corners;
        cv::aruco::detectMarkers(frame, dict, corners, ids, params);

        if(ids.empty()) continue;
        ++frames_with_any;

        int m_idx = -1;
        for(size_t k = 0; k < ids.size(); ++k)
        {
            if(ids[k] == aruco_id) { m_idx = (int)k; break; }
        }
        if(m_idx < 0) continue;
        if((int)corners[m_idx].size() != 4) continue;
        ++frames_with_target;

        const cv::Point2f p0 = corners[m_idx][0];
        const cv::Point2f p1 = corners[m_idx][1];

        // Intrinsics from KeyFrame (ORB-SLAM3 stores these)
        const double fx = (double)pKF->fx;
        const double fy = (double)pKF->fy;
        const double cx = (double)pKF->cx;
        const double cy = (double)pKF->cy;

        // pixel -> ray in camera frame
        Eigen::Vector3d ray0_cam((p0.x - cx) / fx, (p0.y - cy) / fy, 1.0);
        Eigen::Vector3d ray1_cam((p1.x - cx) / fx, (p1.y - cy) / fy, 1.0);
        ray0_cam.normalize();
        ray1_cam.normalize();

        // pose: Tcw (world -> cam)
        Sophus::SE3f Tcw = pKF->GetPose();
        const Eigen::Matrix3d Rcw = Tcw.rotationMatrix().cast<double>();
        const Eigen::Vector3d tcw = Tcw.translation().cast<double>();

        // camera center in world: Cw = -Rcw^T * tcw
        const Eigen::Vector3d Cw = -Rcw.transpose() * tcw;

        // ray in world: Rwc * ray_cam
        const Eigen::Matrix3d Rwc = Rcw.transpose();
        Eigen::Vector3d ray0_w = (Rwc * ray0_cam).normalized();
        Eigen::Vector3d ray1_w = (Rwc * ray1_cam).normalized();

        rays0.push_back(ray0_w);
        centers0.push_back(Cw);
        rays1.push_back(ray1_w);
        centers1.push_back(Cw);
    }

    std::cout << "[ARUCO] KF total=" << frames_total
              << ", cache_ok=" << frames_cache_ok
              << ", with_any_marker=" << frames_with_any
              << ", with_target=" << frames_with_target
              << "\n";

    if(rays0.size() < 2 || rays1.size() < 2)
    {
        std::cerr << "[ARUCO][ERROR] not enough observations after detection.\n";
        return false;
    }

    // strict triangulation parameters (tune here)
    const int ransac_iters = 160;
    const double inlier_ang_deg = 2.0;
    const double min_parallax_deg = 2.0;
    const int min_inliers = 8;

    Eigen::Vector3d P0(0,0,0), P1(0,0,0);
    std::vector<int> in0, in1;

    const bool ok0 = TriangulateRobustStrict(rays0, centers0, P0, &in0,
                                            ransac_iters, inlier_ang_deg,
                                            min_parallax_deg, min_inliers);
    const bool ok1 = TriangulateRobustStrict(rays1, centers1, P1, &in1,
                                            ransac_iters, inlier_ang_deg,
                                            min_parallax_deg, min_inliers);

    if(!ok0 || !ok1)
    {
        std::cerr << "[ARUCO][ERROR] strict triangulation failed. ok0=" << ok0
                  << " ok1=" << ok1 << "\n";
        return false;
    }

    const double para0 = MaxParallaxDeg(rays0, in0);
    const double para1 = MaxParallaxDeg(rays1, in1);
    const double mean0 = MeanAngularErrorDeg(rays0, centers0, P0, in0);
    const double mean1 = MeanAngularErrorDeg(rays1, centers1, P1, in1);

    std::cout << "[ARUCO][TRI] corner0 inliers=" << in0.size()
              << " maxParallaxDeg=" << para0
              << " meanAngDeg=" << mean0
              << "\n";
    std::cout << "[ARUCO][TRI] corner1 inliers=" << in1.size()
              << " maxParallaxDeg=" << para1
              << " meanAngDeg=" << mean1
              << "\n";

    // intersection refine to make P0/P1 more consistent
    std::unordered_set<int> set0;
    set0.reserve(in0.size() * 2 + 1);
    for(int idx : in0) set0.insert(idx);

    std::vector<int> inter;
    inter.reserve(std::min(in0.size(), in1.size()));
    for(int idx : in1)
        if(set0.count(idx)) inter.push_back(idx);

    std::cout << "[ARUCO][TRI] inlier_intersection=" << inter.size() << "\n";

    if(inter.size() >= 6)
    {
        // refine with intersection only
        std::vector<Eigen::Vector3d> r0i, c0i, r1i, c1i;
        r0i.reserve(inter.size());
        c0i.reserve(inter.size());
        r1i.reserve(inter.size());
        c1i.reserve(inter.size());
        for(int idx : inter)
        {
            r0i.push_back(rays0[idx]); c0i.push_back(centers0[idx]);
            r1i.push_back(rays1[idx]); c1i.push_back(centers1[idx]);
        }
        Eigen::Vector3d P0i, P1i;
        if(TriangulateLeastSquares(r0i, c0i, P0i) && TriangulateLeastSquares(r1i, c1i, P1i))
        {
            P0 = P0i;
            P1 = P1i;
            const double mean0i = MeanAngularErrorDeg(rays0, centers0, P0, inter);
            const double mean1i = MeanAngularErrorDeg(rays1, centers1, P1, inter);
            std::cout << "[ARUCO][TRI] refined_with_intersection meanAng0Deg="
                      << mean0i << " meanAng1Deg=" << mean1i << "\n";
        }
    }

    const double d_rec = (P0 - P1).norm();
    if(d_rec < 1e-9)
    {
        std::cerr << "[ARUCO][ERROR] reconstructed edge length too small.\n";
        return false;
    }

    out_scale = real_edge_length / d_rec;
    std::cout << "[ARUCO] reconstructed_edge=" << d_rec
              << " m, scale=" << out_scale << "\n";
    std::cout << "[ARUCO][CHK] scaled_edge=" << d_rec * out_scale
              << " (should be " << real_edge_length << ")\n";

    return true;
}

bool System::ApplyScaleToAtlas(double scale)
{
    if(scale <= 0.0) return false;

    std::vector<Map*> maps = mpAtlas->GetAllMaps();
    for(Map* pMap : maps)
    {
        if(!pMap) continue;
        // identity rotation+translation, only scale
        pMap->ApplyScaledRotation(Sophus::SE3f(), (float)scale, false);
    }
    return true;
}

bool System::RecoverScaleFromArucoAndApply()
{
    // Only meaningful for pure-vision monocular runs
    if(mSensor != MONOCULAR)
    {
        std::cerr << "[ARUCO] Sensor is not MONOCULAR. Skip scale recovery.\n";
        return false;
    }

    // ----------------------------------------------------
    // Use cached config (works for BOTH Settings(v1.0) and legacy %YAML:1.0)
    // IMPORTANT: you must fill these members in System ctor:
    //   mbArucoScaleEnable, mArucoWidthM, mArucoIdStr
    // ----------------------------------------------------
    const bool  enable  = mbArucoScaleEnable;
    const float width_m = mArucoWidthM;
    const std::string idStr = mArucoIdStr;

    if(!enable)
    {
        std::cerr << "[ARUCO] Aruco disabled (cached). Skip scale recovery.\n";
        return false;
    }
    if(width_m <= 0.0f)
    {
        std::cerr << "[ARUCO][ERROR] Aruco.Width <= 0 (cached).\n";
        return false;
    }
    if(idStr.empty())
    {
        std::cerr << "[ARUCO][ERROR] Aruco.ID is empty (cached).\n";
        return false;
    }

    // Parse ID (keep your existing parse function)
    std::string dictName;
    int markerId = -1;
    if(!ParseArucoIdString(idStr, dictName, markerId))
    {
        std::cerr << "[ARUCO][ERROR] Failed to parse Aruco.ID: '" << idStr
                  << "' (expected like '6x6_1000-20')\n";
        return false;
    }

    // Collect recorded KFs (includes cached grayscale images)
    std::vector<ArucoKFRecord> recs;
    {
        std::unique_lock<std::mutex> lock(mMutexArucoKF);
        recs = mvArucoKFRecords;
    }
    if(recs.size() < 2)
    {
        std::cerr << "[ARUCO] Not enough recorded KeyFrames. Need >=2, got "
                  << recs.size() << "\n";
        return false;
    }

    // Build kf_id -> grayscale image cache (do NOT clone again; Mat is ref-counted)
    std::unordered_map<unsigned long, cv::Mat> kfgray;
    kfgray.reserve(recs.size());
    for(const auto& r : recs)
    {
        if(!r.gray.empty())
            kfgray[r.kf_id] = r.gray;
    }
    if(kfgray.size() < 2)
    {
        std::cerr << "[ARUCO] Not enough cached grayscale images. cache="
                  << kfgray.size() << "\n";
        return false;
    }

    // Map kf_id -> KeyFrame*
    std::vector<KeyFrame*> allKFs = mpAtlas->GetAllKeyFrames();
    std::unordered_map<unsigned long, KeyFrame*> id2kf;
    id2kf.reserve(allKFs.size());
    for(KeyFrame* kf : allKFs)
        if(kf) id2kf[kf->mnId] = kf;

    std::vector<KeyFrame*> used;
    used.reserve(recs.size());
    for(const auto& r : recs)
    {
        auto it = id2kf.find(r.kf_id);
        if(it != id2kf.end() && it->second)
            used.push_back(it->second);
    }
    if(used.size() < 2)
    {
        std::cerr << "[ARUCO] Recorded KF ids not found in Atlas. used="
                  << used.size() << "\n";
        return false;
    }

    double scale = 1.0;
    if(!EstimateScaleFromSingleArucoEdge01_ORB(used, kfgray, markerId, (double)width_m, scale))
    {
        std::cerr << "[ARUCO] Scale estimation failed.\n";
        return false;
    }

    std::cout << "[ARUCO] Applying scale to Atlas: " << scale << "\n";
    if(!ApplyScaleToAtlas(scale))
    {
        std::cerr << "[ARUCO] ApplyScaleToAtlas failed.\n";
        return false;
    }
    return true;
}

void System::Shutdown()
{
    {
        unique_lock<mutex> lock(mMutexReset);
        mbShutDown = true;
    }

    cout << "Shutdown" << endl;

    mpLocalMapper->RequestFinish();
    mpLoopCloser->RequestFinish();

    // Wait until all threads have effectively stopped (needed before scaling/saving the map)
    {
        int iters = 0;
        while(!mpLocalMapper->isFinished() || !mpLoopCloser->isFinished() || mpLoopCloser->isRunningGBA())
        {
            if(iters % 200 == 0)
            {
                if(!mpLocalMapper->isFinished()) cout << "mpLocalMapper is not finished" << endl;
                if(!mpLoopCloser->isFinished())  cout << "mpLoopCloser is not finished" << endl;
                if(mpLoopCloser->isRunningGBA()) cout << "mpLoopCloser is running GBA" << endl;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
            ++iters;
            // safety break to avoid infinite wait in abnormal cases
            if(iters > 20000) // about 100s at 5ms
            {
                cout << "Shutdown: waiting too long, continue anyway..." << endl;
                break;
            }
        }
    }

    // Recover monocular scale from ArUco and apply to the whole Atlas BEFORE saving
    RecoverScaleFromArucoAndApply();

    
if(mpViewer)
{
    mpViewer->RequestFinish();
    while(!mpViewer->isFinished())
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
}

    // Wait until all thread have effectively stopped
    /*while(!mpLocalMapper->isFinished() || !mpLoopCloser->isFinished() || mpLoopCloser->isRunningGBA())
    {
        if(!mpLocalMapper->isFinished())
            cout << "mpLocalMapper is not finished" << endl;*/
        /*if(!mpLoopCloser->isFinished())
            cout << "mpLoopCloser is not finished" << endl;
        if(mpLoopCloser->isRunningGBA()){
            cout << "mpLoopCloser is running GBA" << endl;
            cout << "break anyway..." << endl;
            break;
        }*/
        /*std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }*/

    if(!mStrSaveAtlasToFile.empty())
    {
        Verbose::PrintMess("Atlas saving to file " + mStrSaveAtlasToFile, Verbose::VERBOSITY_NORMAL);
        SaveAtlas(FileType::BINARY_FILE);
    }

    /*if(mpViewer)
        pangolin::BindToContext("ORB-SLAM2: Map Viewer");*/

#ifdef REGISTER_TIMES
    mpTracker->PrintTimeStats();
#endif


}

bool System::isShutDown() {
    unique_lock<mutex> lock(mMutexReset);
    return mbShutDown;
}

void System::SaveTrajectoryTUM(const string &filename)
{
    cout << endl << "Saving camera trajectory to " << filename << " ..." << endl;
    if(mSensor==MONOCULAR)
    {
        cerr << "ERROR: SaveTrajectoryTUM cannot be used for monocular." << endl;
        return;
    }

    vector<KeyFrame*> vpKFs = mpAtlas->GetAllKeyFrames();
    sort(vpKFs.begin(),vpKFs.end(),KeyFrame::lId);

    // Transform all keyframes so that the first keyframe is at the origin.
    // After a loop closure the first keyframe might not be at the origin.
    Sophus::SE3f Two = vpKFs[0]->GetPoseInverse();

    ofstream f;
    f.open(filename.c_str());
    f << fixed;

    // Frame pose is stored relative to its reference keyframe (which is optimized by BA and pose graph).
    // We need to get first the keyframe pose and then concatenate the relative transformation.
    // Frames not localized (tracking failure) are not saved.

    // For each frame we have a reference keyframe (lRit), the timestamp (lT) and a flag
    // which is true when tracking failed (lbL).
    list<ORB_SLAM3::KeyFrame*>::iterator lRit = mpTracker->mlpReferences.begin();
    list<double>::iterator lT = mpTracker->mlFrameTimes.begin();
    list<bool>::iterator lbL = mpTracker->mlbLost.begin();
    for(list<Sophus::SE3f>::iterator lit=mpTracker->mlRelativeFramePoses.begin(),
        lend=mpTracker->mlRelativeFramePoses.end();lit!=lend;lit++, lRit++, lT++, lbL++)
    {
        if(*lbL)
            continue;

        KeyFrame* pKF = *lRit;

        Sophus::SE3f Trw;

        // If the reference keyframe was culled, traverse the spanning tree to get a suitable keyframe.
        while(pKF->isBad())
        {
            Trw = Trw * pKF->mTcp;
            pKF = pKF->GetParent();
        }

        Trw = Trw * pKF->GetPose() * Two;

        Sophus::SE3f Tcw = (*lit) * Trw;
        Sophus::SE3f Twc = Tcw.inverse();

        Eigen::Vector3f twc = Twc.translation();
        Eigen::Quaternionf q = Twc.unit_quaternion();

        f << setprecision(6) << *lT << " " <<  setprecision(9) << twc(0) << " " << twc(1) << " " << twc(2) << " " << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << endl;
    }
    f.close();
    // cout << endl << "trajectory saved!" << endl;
}

void System::SaveKeyFrameTrajectoryTUM(const string &filename)
{
    cout << endl << "Saving keyframe trajectory to " << filename << " ..." << endl;

    vector<KeyFrame*> vpKFs = mpAtlas->GetAllKeyFrames();
    sort(vpKFs.begin(),vpKFs.end(),KeyFrame::lId);

    // Transform all keyframes so that the first keyframe is at the origin.
    // After a loop closure the first keyframe might not be at the origin.
    ofstream f;
    f.open(filename.c_str());
    f << fixed;

    for(size_t i=0; i<vpKFs.size(); i++)
    {
        KeyFrame* pKF = vpKFs[i];

       // pKF->SetPose(pKF->GetPose()*Two);

        if(pKF->isBad())
            continue;

        Sophus::SE3f Twc = pKF->GetPoseInverse();
        Eigen::Quaternionf q = Twc.unit_quaternion();
        Eigen::Vector3f t = Twc.translation();
        f << setprecision(6) << pKF->mTimeStamp << setprecision(7) << " " << t(0) << " " << t(1) << " " << t(2)
          << " " << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << endl;

    }

    f.close();
}

void System::SaveTrajectoryEuRoC(const string &filename)
{

    cout << endl << "Saving trajectory to " << filename << " ..." << endl;
    /*if(mSensor==MONOCULAR)
    {
        cerr << "ERROR: SaveTrajectoryEuRoC cannot be used for monocular." << endl;
        return;
    }*/

    vector<Map*> vpMaps = mpAtlas->GetAllMaps();
    int numMaxKFs = 0;
    Map* pBiggerMap;
    std::cout << "There are " << std::to_string(vpMaps.size()) << " maps in the atlas" << std::endl;
    for(Map* pMap :vpMaps)
    {
        std::cout << "  Map " << std::to_string(pMap->GetId()) << " has " << std::to_string(pMap->GetAllKeyFrames().size()) << " KFs" << std::endl;
        if(pMap->GetAllKeyFrames().size() > numMaxKFs)
        {
            numMaxKFs = pMap->GetAllKeyFrames().size();
            pBiggerMap = pMap;
        }
    }

    vector<KeyFrame*> vpKFs = pBiggerMap->GetAllKeyFrames();
    sort(vpKFs.begin(),vpKFs.end(),KeyFrame::lId);

    // Transform all keyframes so that the first keyframe is at the origin.
    // After a loop closure the first keyframe might not be at the origin.
    Sophus::SE3f Twb; // Can be word to cam0 or world to b depending on IMU or not.
    if (mSensor==IMU_MONOCULAR || mSensor==IMU_STEREO || mSensor==IMU_RGBD)
        Twb = vpKFs[0]->GetImuPose();
    else
        Twb = vpKFs[0]->GetPoseInverse();

    ofstream f;
    f.open(filename.c_str());
    // cout << "file open" << endl;
    f << fixed;

    // Frame pose is stored relative to its reference keyframe (which is optimized by BA and pose graph).
    // We need to get first the keyframe pose and then concatenate the relative transformation.
    // Frames not localized (tracking failure) are not saved.

    // For each frame we have a reference keyframe (lRit), the timestamp (lT) and a flag
    // which is true when tracking failed (lbL).
    list<ORB_SLAM3::KeyFrame*>::iterator lRit = mpTracker->mlpReferences.begin();
    list<double>::iterator lT = mpTracker->mlFrameTimes.begin();
    list<bool>::iterator lbL = mpTracker->mlbLost.begin();

    //cout << "size mlpReferences: " << mpTracker->mlpReferences.size() << endl;
    //cout << "size mlRelativeFramePoses: " << mpTracker->mlRelativeFramePoses.size() << endl;
    //cout << "size mpTracker->mlFrameTimes: " << mpTracker->mlFrameTimes.size() << endl;
    //cout << "size mpTracker->mlbLost: " << mpTracker->mlbLost.size() << endl;


    for(auto lit=mpTracker->mlRelativeFramePoses.begin(),
        lend=mpTracker->mlRelativeFramePoses.end();lit!=lend;lit++, lRit++, lT++, lbL++)
    {
        //cout << "1" << endl;
        if(*lbL)
            continue;


        KeyFrame* pKF = *lRit;
        //cout << "KF: " << pKF->mnId << endl;

        Sophus::SE3f Trw;

        // If the reference keyframe was culled, traverse the spanning tree to get a suitable keyframe.
        if (!pKF)
            continue;

        //cout << "2.5" << endl;

        while(pKF->isBad())
        {
            //cout << " 2.bad" << endl;
            Trw = Trw * pKF->mTcp;
            pKF = pKF->GetParent();
            //cout << "--Parent KF: " << pKF->mnId << endl;
        }

        if(!pKF || pKF->GetMap() != pBiggerMap)
        {
            //cout << "--Parent KF is from another map" << endl;
            continue;
        }

        //cout << "3" << endl;

        Trw = Trw * pKF->GetPose()*Twb; // Tcp*Tpw*Twb0=Tcb0 where b0 is the new world reference

        // cout << "4" << endl;

        if (mSensor == IMU_MONOCULAR || mSensor == IMU_STEREO || mSensor==IMU_RGBD)
        {
            Sophus::SE3f Twb = (pKF->mImuCalib.mTbc * (*lit) * Trw).inverse();
            Eigen::Quaternionf q = Twb.unit_quaternion();
            Eigen::Vector3f twb = Twb.translation();
            f << setprecision(6) << 1e9*(*lT) << " " <<  setprecision(9) << twb(0) << " " << twb(1) << " " << twb(2) << " " << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << endl;
        }
        else
        {
            Sophus::SE3f Twc = ((*lit)*Trw).inverse();
            Eigen::Quaternionf q = Twc.unit_quaternion();
            Eigen::Vector3f twc = Twc.translation();
            f << setprecision(6) << 1e9*(*lT) << " " <<  setprecision(9) << twc(0) << " " << twc(1) << " " << twc(2) << " " << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << endl;
        }

        // cout << "5" << endl;
    }
    //cout << "end saving trajectory" << endl;
    f.close();
    cout << endl << "End of saving trajectory to " << filename << " ..." << endl;
}

void System::SaveTrajectoryEuRoC(const string &filename, Map* pMap)
{

    cout << endl << "Saving trajectory of map " << pMap->GetId() << " to " << filename << " ..." << endl;
    /*if(mSensor==MONOCULAR)
    {
        cerr << "ERROR: SaveTrajectoryEuRoC cannot be used for monocular." << endl;
        return;
    }*/

    int numMaxKFs = 0;

    vector<KeyFrame*> vpKFs = pMap->GetAllKeyFrames();
    sort(vpKFs.begin(),vpKFs.end(),KeyFrame::lId);

    // Transform all keyframes so that the first keyframe is at the origin.
    // After a loop closure the first keyframe might not be at the origin.
    Sophus::SE3f Twb; // Can be word to cam0 or world to b dependingo on IMU or not.
    if (mSensor==IMU_MONOCULAR || mSensor==IMU_STEREO || mSensor==IMU_RGBD)
        Twb = vpKFs[0]->GetImuPose();
    else
        Twb = vpKFs[0]->GetPoseInverse();

    ofstream f;
    f.open(filename.c_str());
    // cout << "file open" << endl;
    f << fixed;

    // Frame pose is stored relative to its reference keyframe (which is optimized by BA and pose graph).
    // We need to get first the keyframe pose and then concatenate the relative transformation.
    // Frames not localized (tracking failure) are not saved.

    // For each frame we have a reference keyframe (lRit), the timestamp (lT) and a flag
    // which is true when tracking failed (lbL).
    list<ORB_SLAM3::KeyFrame*>::iterator lRit = mpTracker->mlpReferences.begin();
    list<double>::iterator lT = mpTracker->mlFrameTimes.begin();
    list<bool>::iterator lbL = mpTracker->mlbLost.begin();

    //cout << "size mlpReferences: " << mpTracker->mlpReferences.size() << endl;
    //cout << "size mlRelativeFramePoses: " << mpTracker->mlRelativeFramePoses.size() << endl;
    //cout << "size mpTracker->mlFrameTimes: " << mpTracker->mlFrameTimes.size() << endl;
    //cout << "size mpTracker->mlbLost: " << mpTracker->mlbLost.size() << endl;


    for(auto lit=mpTracker->mlRelativeFramePoses.begin(),
        lend=mpTracker->mlRelativeFramePoses.end();lit!=lend;lit++, lRit++, lT++, lbL++)
    {
        //cout << "1" << endl;
        if(*lbL)
            continue;


        KeyFrame* pKF = *lRit;
        //cout << "KF: " << pKF->mnId << endl;

        Sophus::SE3f Trw;

        // If the reference keyframe was culled, traverse the spanning tree to get a suitable keyframe.
        if (!pKF)
            continue;

        //cout << "2.5" << endl;

        while(pKF->isBad())
        {
            //cout << " 2.bad" << endl;
            Trw = Trw * pKF->mTcp;
            pKF = pKF->GetParent();
            //cout << "--Parent KF: " << pKF->mnId << endl;
        }

        if(!pKF || pKF->GetMap() != pMap)
        {
            //cout << "--Parent KF is from another map" << endl;
            continue;
        }

        //cout << "3" << endl;

        Trw = Trw * pKF->GetPose()*Twb; // Tcp*Tpw*Twb0=Tcb0 where b0 is the new world reference

        // cout << "4" << endl;

        if (mSensor == IMU_MONOCULAR || mSensor == IMU_STEREO || mSensor==IMU_RGBD)
        {
            Sophus::SE3f Twb = (pKF->mImuCalib.mTbc * (*lit) * Trw).inverse();
            Eigen::Quaternionf q = Twb.unit_quaternion();
            Eigen::Vector3f twb = Twb.translation();
            f << setprecision(6) << 1e9*(*lT) << " " <<  setprecision(9) << twb(0) << " " << twb(1) << " " << twb(2) << " " << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << endl;
        }
        else
        {
            Sophus::SE3f Twc = ((*lit)*Trw).inverse();
            Eigen::Quaternionf q = Twc.unit_quaternion();
            Eigen::Vector3f twc = Twc.translation();
            f << setprecision(6) << 1e9*(*lT) << " " <<  setprecision(9) << twc(0) << " " << twc(1) << " " << twc(2) << " " << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << endl;
        }

        // cout << "5" << endl;
    }
    //cout << "end saving trajectory" << endl;
    f.close();
    cout << endl << "End of saving trajectory to " << filename << " ..." << endl;
}

/*void System::SaveTrajectoryEuRoC(const string &filename)
{

    cout << endl << "Saving trajectory to " << filename << " ..." << endl;
    if(mSensor==MONOCULAR)
    {
        cerr << "ERROR: SaveTrajectoryEuRoC cannot be used for monocular." << endl;
        return;
    }

    vector<Map*> vpMaps = mpAtlas->GetAllMaps();
    Map* pBiggerMap;
    int numMaxKFs = 0;
    for(Map* pMap :vpMaps)
    {
        if(pMap->GetAllKeyFrames().size() > numMaxKFs)
        {
            numMaxKFs = pMap->GetAllKeyFrames().size();
            pBiggerMap = pMap;
        }
    }

    vector<KeyFrame*> vpKFs = pBiggerMap->GetAllKeyFrames();
    sort(vpKFs.begin(),vpKFs.end(),KeyFrame::lId);

    // Transform all keyframes so that the first keyframe is at the origin.
    // After a loop closure the first keyframe might not be at the origin.
    Sophus::SE3f Twb; // Can be word to cam0 or world to b dependingo on IMU or not.
    if (mSensor==IMU_MONOCULAR || mSensor==IMU_STEREO || mSensor==IMU_RGBD)
        Twb = vpKFs[0]->GetImuPose_();
    else
        Twb = vpKFs[0]->GetPoseInverse_();

    ofstream f;
    f.open(filename.c_str());
    // cout << "file open" << endl;
    f << fixed;

    // Frame pose is stored relative to its reference keyframe (which is optimized by BA and pose graph).
    // We need to get first the keyframe pose and then concatenate the relative transformation.
    // Frames not localized (tracking failure) are not saved.

    // For each frame we have a reference keyframe (lRit), the timestamp (lT) and a flag
    // which is true when tracking failed (lbL).
    list<ORB_SLAM3::KeyFrame*>::iterator lRit = mpTracker->mlpReferences.begin();
    list<double>::iterator lT = mpTracker->mlFrameTimes.begin();
    list<bool>::iterator lbL = mpTracker->mlbLost.begin();

    //cout << "size mlpReferences: " << mpTracker->mlpReferences.size() << endl;
    //cout << "size mlRelativeFramePoses: " << mpTracker->mlRelativeFramePoses.size() << endl;
    //cout << "size mpTracker->mlFrameTimes: " << mpTracker->mlFrameTimes.size() << endl;
    //cout << "size mpTracker->mlbLost: " << mpTracker->mlbLost.size() << endl;


    for(list<Sophus::SE3f>::iterator lit=mpTracker->mlRelativeFramePoses.begin(),
        lend=mpTracker->mlRelativeFramePoses.end();lit!=lend;lit++, lRit++, lT++, lbL++)
    {
        //cout << "1" << endl;
        if(*lbL)
            continue;


        KeyFrame* pKF = *lRit;
        //cout << "KF: " << pKF->mnId << endl;

        Sophus::SE3f Trw;

        // If the reference keyframe was culled, traverse the spanning tree to get a suitable keyframe.
        if (!pKF)
            continue;

        //cout << "2.5" << endl;

        while(pKF->isBad())
        {
            //cout << " 2.bad" << endl;
            Trw = Trw * pKF->mTcp;
            pKF = pKF->GetParent();
            //cout << "--Parent KF: " << pKF->mnId << endl;
        }

        if(!pKF || pKF->GetMap() != pBiggerMap)
        {
            //cout << "--Parent KF is from another map" << endl;
            continue;
        }

        //cout << "3" << endl;

        Trw = Trw * pKF->GetPose()*Twb; // Tcp*Tpw*Twb0=Tcb0 where b0 is the new world reference

        // cout << "4" << endl;


        if (mSensor == IMU_MONOCULAR || mSensor == IMU_STEREO || mSensor==IMU_RGBD)
        {
            Sophus::SE3f Tbw = pKF->mImuCalib.Tbc_ * (*lit) * Trw;
            Sophus::SE3f Twb = Tbw.inverse();

            Eigen::Vector3f twb = Twb.translation();
            Eigen::Quaternionf q = Twb.unit_quaternion();
            f << setprecision(6) << 1e9*(*lT) << " " <<  setprecision(9) << twb(0) << " " << twb(1) << " " << twb(2) << " " << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << endl;
        }
        else
        {
            Sophus::SE3f Tcw = (*lit) * Trw;
            Sophus::SE3f Twc = Tcw.inverse();

            Eigen::Vector3f twc = Twc.translation();
            Eigen::Quaternionf q = Twc.unit_quaternion();
            f << setprecision(6) << 1e9*(*lT) << " " <<  setprecision(9) << twc(0) << " " << twc(1) << " " << twc(2) << " " << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << endl;
        }

        // cout << "5" << endl;
    }
    //cout << "end saving trajectory" << endl;
    f.close();
    cout << endl << "End of saving trajectory to " << filename << " ..." << endl;
}*/


/*void System::SaveKeyFrameTrajectoryEuRoC_old(const string &filename)
{
    cout << endl << "Saving keyframe trajectory to " << filename << " ..." << endl;

    vector<Map*> vpMaps = mpAtlas->GetAllMaps();
    Map* pBiggerMap;
    int numMaxKFs = 0;
    for(Map* pMap :vpMaps)
    {
        if(pMap->GetAllKeyFrames().size() > numMaxKFs)
        {
            numMaxKFs = pMap->GetAllKeyFrames().size();
            pBiggerMap = pMap;
        }
    }

    vector<KeyFrame*> vpKFs = pBiggerMap->GetAllKeyFrames();
    sort(vpKFs.begin(),vpKFs.end(),KeyFrame::lId);

    // Transform all keyframes so that the first keyframe is at the origin.
    // After a loop closure the first keyframe might not be at the origin.
    ofstream f;
    f.open(filename.c_str());
    f << fixed;

    for(size_t i=0; i<vpKFs.size(); i++)
    {
        KeyFrame* pKF = vpKFs[i];

       // pKF->SetPose(pKF->GetPose()*Two);

        if(pKF->isBad())
            continue;
        if (mSensor == IMU_MONOCULAR || mSensor == IMU_STEREO || mSensor==IMU_RGBD)
        {
            cv::Mat R = pKF->GetImuRotation().t();
            vector<float> q = Converter::toQuaternion(R);
            cv::Mat twb = pKF->GetImuPosition();
            f << setprecision(6) << 1e9*pKF->mTimeStamp  << " " <<  setprecision(9) << twb.at<float>(0) << " " << twb.at<float>(1) << " " << twb.at<float>(2) << " " << q[0] << " " << q[1] << " " << q[2] << " " << q[3] << endl;

        }
        else
        {
            cv::Mat R = pKF->GetRotation();
            vector<float> q = Converter::toQuaternion(R);
            cv::Mat t = pKF->GetCameraCenter();
            f << setprecision(6) << 1e9*pKF->mTimeStamp << " " <<  setprecision(9) << t.at<float>(0) << " " << t.at<float>(1) << " " << t.at<float>(2) << " " << q[0] << " " << q[1] << " " << q[2] << " " << q[3] << endl;
        }
    }
    f.close();
}*/

void System::SaveKeyFrameTrajectoryEuRoC(const string &filename)
{
    cout << endl << "Saving keyframe trajectory to " << filename << " ..." << endl;

    vector<Map*> vpMaps = mpAtlas->GetAllMaps();
    Map* pBiggerMap;
    int numMaxKFs = 0;
    for(Map* pMap :vpMaps)
    {
        if(pMap && pMap->GetAllKeyFrames().size() > numMaxKFs)
        {
            numMaxKFs = pMap->GetAllKeyFrames().size();
            pBiggerMap = pMap;
        }
    }

    if(!pBiggerMap)
    {
        std::cout << "There is not a map!!" << std::endl;
        return;
    }

    vector<KeyFrame*> vpKFs = pBiggerMap->GetAllKeyFrames();
    sort(vpKFs.begin(),vpKFs.end(),KeyFrame::lId);

    // Transform all keyframes so that the first keyframe is at the origin.
    // After a loop closure the first keyframe might not be at the origin.
    ofstream f;
    f.open(filename.c_str());
    f << fixed;

    for(size_t i=0; i<vpKFs.size(); i++)
    {
        KeyFrame* pKF = vpKFs[i];

       // pKF->SetPose(pKF->GetPose()*Two);

        if(!pKF || pKF->isBad())
            continue;
        if (mSensor == IMU_MONOCULAR || mSensor == IMU_STEREO || mSensor==IMU_RGBD)
        {
            Sophus::SE3f Twb = pKF->GetImuPose();
            Eigen::Quaternionf q = Twb.unit_quaternion();
            Eigen::Vector3f twb = Twb.translation();
            f << setprecision(6) << 1e9*pKF->mTimeStamp  << " " <<  setprecision(9) << twb(0) << " " << twb(1) << " " << twb(2) << " " << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << endl;

        }
        else
        {
            Sophus::SE3f Twc = pKF->GetPoseInverse();
            Eigen::Quaternionf q = Twc.unit_quaternion();
            Eigen::Vector3f t = Twc.translation();
            f << setprecision(6) << 1e9*pKF->mTimeStamp << " " <<  setprecision(9) << t(0) << " " << t(1) << " " << t(2) << " " << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << endl;
        }
    }
    f.close();
}

void System::SaveKeyFrameTrajectoryEuRoC(const string &filename, Map* pMap)
{
    cout << endl << "Saving keyframe trajectory of map " << pMap->GetId() << " to " << filename << " ..." << endl;

    vector<KeyFrame*> vpKFs = pMap->GetAllKeyFrames();
    sort(vpKFs.begin(),vpKFs.end(),KeyFrame::lId);

    // Transform all keyframes so that the first keyframe is at the origin.
    // After a loop closure the first keyframe might not be at the origin.
    ofstream f;
    f.open(filename.c_str());
    f << fixed;

    for(size_t i=0; i<vpKFs.size(); i++)
    {
        KeyFrame* pKF = vpKFs[i];

        if(!pKF || pKF->isBad())
            continue;
        if (mSensor == IMU_MONOCULAR || mSensor == IMU_STEREO || mSensor==IMU_RGBD)
        {
            Sophus::SE3f Twb = pKF->GetImuPose();
            Eigen::Quaternionf q = Twb.unit_quaternion();
            Eigen::Vector3f twb = Twb.translation();
            f << setprecision(6) << 1e9*pKF->mTimeStamp  << " " <<  setprecision(9) << twb(0) << " " << twb(1) << " " << twb(2) << " " << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << endl;

        }
        else
        {
            Sophus::SE3f Twc = pKF->GetPoseInverse();
            Eigen::Quaternionf q = Twc.unit_quaternion();
            Eigen::Vector3f t = Twc.translation();
            f << setprecision(6) << 1e9*pKF->mTimeStamp << " " <<  setprecision(9) << t(0) << " " << t(1) << " " << t(2) << " " << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << endl;
        }
    }
    f.close();
}

/*void System::SaveTrajectoryKITTI(const string &filename)
{
    cout << endl << "Saving camera trajectory to " << filename << " ..." << endl;
    if(mSensor==MONOCULAR)
    {
        cerr << "ERROR: SaveTrajectoryKITTI cannot be used for monocular." << endl;
        return;
    }

    vector<KeyFrame*> vpKFs = mpAtlas->GetAllKeyFrames();
    sort(vpKFs.begin(),vpKFs.end(),KeyFrame::lId);

    // Transform all keyframes so that the first keyframe is at the origin.
    // After a loop closure the first keyframe might not be at the origin.
    cv::Mat Two = vpKFs[0]->GetPoseInverse();

    ofstream f;
    f.open(filename.c_str());
    f << fixed;

    // Frame pose is stored relative to its reference keyframe (which is optimized by BA and pose graph).
    // We need to get first the keyframe pose and then concatenate the relative transformation.
    // Frames not localized (tracking failure) are not saved.

    // For each frame we have a reference keyframe (lRit), the timestamp (lT) and a flag
    // which is true when tracking failed (lbL).
    list<ORB_SLAM3::KeyFrame*>::iterator lRit = mpTracker->mlpReferences.begin();
    list<double>::iterator lT = mpTracker->mlFrameTimes.begin();
    for(list<cv::Mat>::iterator lit=mpTracker->mlRelativeFramePoses.begin(), lend=mpTracker->mlRelativeFramePoses.end();lit!=lend;lit++, lRit++, lT++)
    {
        ORB_SLAM3::KeyFrame* pKF = *lRit;

        cv::Mat Trw = cv::Mat::eye(4,4,CV_32F);

        while(pKF->isBad())
        {
            Trw = Trw * Converter::toCvMat(pKF->mTcp.matrix());
            pKF = pKF->GetParent();
        }

        Trw = Trw * pKF->GetPoseCv() * Two;

        cv::Mat Tcw = (*lit)*Trw;
        cv::Mat Rwc = Tcw.rowRange(0,3).colRange(0,3).t();
        cv::Mat twc = -Rwc*Tcw.rowRange(0,3).col(3);

        f << setprecision(9) << Rwc.at<float>(0,0) << " " << Rwc.at<float>(0,1)  << " " << Rwc.at<float>(0,2) << " "  << twc.at<float>(0) << " " <<
             Rwc.at<float>(1,0) << " " << Rwc.at<float>(1,1)  << " " << Rwc.at<float>(1,2) << " "  << twc.at<float>(1) << " " <<
             Rwc.at<float>(2,0) << " " << Rwc.at<float>(2,1)  << " " << Rwc.at<float>(2,2) << " "  << twc.at<float>(2) << endl;
    }
    f.close();
}*/

void System::SaveTrajectoryKITTI(const string &filename)
{
    cout << endl << "Saving camera trajectory to " << filename << " ..." << endl;
    if(mSensor==MONOCULAR)
    {
        cerr << "ERROR: SaveTrajectoryKITTI cannot be used for monocular." << endl;
        return;
    }

    vector<KeyFrame*> vpKFs = mpAtlas->GetAllKeyFrames();
    sort(vpKFs.begin(),vpKFs.end(),KeyFrame::lId);

    // Transform all keyframes so that the first keyframe is at the origin.
    // After a loop closure the first keyframe might not be at the origin.
    Sophus::SE3f Tow = vpKFs[0]->GetPoseInverse();

    ofstream f;
    f.open(filename.c_str());
    f << fixed;

    // Frame pose is stored relative to its reference keyframe (which is optimized by BA and pose graph).
    // We need to get first the keyframe pose and then concatenate the relative transformation.
    // Frames not localized (tracking failure) are not saved.

    // For each frame we have a reference keyframe (lRit), the timestamp (lT) and a flag
    // which is true when tracking failed (lbL).
    list<ORB_SLAM3::KeyFrame*>::iterator lRit = mpTracker->mlpReferences.begin();
    list<double>::iterator lT = mpTracker->mlFrameTimes.begin();
    for(list<Sophus::SE3f>::iterator lit=mpTracker->mlRelativeFramePoses.begin(),
        lend=mpTracker->mlRelativeFramePoses.end();lit!=lend;lit++, lRit++, lT++)
    {
        ORB_SLAM3::KeyFrame* pKF = *lRit;

        Sophus::SE3f Trw;

        if(!pKF)
            continue;

        while(pKF->isBad())
        {
            Trw = Trw * pKF->mTcp;
            pKF = pKF->GetParent();
        }

        Trw = Trw * pKF->GetPose() * Tow;

        Sophus::SE3f Tcw = (*lit) * Trw;
        Sophus::SE3f Twc = Tcw.inverse();
        Eigen::Matrix3f Rwc = Twc.rotationMatrix();
        Eigen::Vector3f twc = Twc.translation();

        f << setprecision(9) << Rwc(0,0) << " " << Rwc(0,1)  << " " << Rwc(0,2) << " "  << twc(0) << " " <<
             Rwc(1,0) << " " << Rwc(1,1)  << " " << Rwc(1,2) << " "  << twc(1) << " " <<
             Rwc(2,0) << " " << Rwc(2,1)  << " " << Rwc(2,2) << " "  << twc(2) << endl;
    }
    f.close();
}


void System::SaveDebugData(const int &initIdx)
{
    // 0. Save initialization trajectory
    SaveTrajectoryEuRoC("init_FrameTrajectoy_" +to_string(mpLocalMapper->mInitSect)+ "_" + to_string(initIdx)+".txt");

    // 1. Save scale
    ofstream f;
    f.open("init_Scale_" + to_string(mpLocalMapper->mInitSect) + ".txt", ios_base::app);
    f << fixed;
    f << mpLocalMapper->mScale << endl;
    f.close();

    // 2. Save gravity direction
    f.open("init_GDir_" +to_string(mpLocalMapper->mInitSect)+ ".txt", ios_base::app);
    f << fixed;
    f << mpLocalMapper->mRwg(0,0) << "," << mpLocalMapper->mRwg(0,1) << "," << mpLocalMapper->mRwg(0,2) << endl;
    f << mpLocalMapper->mRwg(1,0) << "," << mpLocalMapper->mRwg(1,1) << "," << mpLocalMapper->mRwg(1,2) << endl;
    f << mpLocalMapper->mRwg(2,0) << "," << mpLocalMapper->mRwg(2,1) << "," << mpLocalMapper->mRwg(2,2) << endl;
    f.close();

    // 3. Save computational cost
    f.open("init_CompCost_" +to_string(mpLocalMapper->mInitSect)+ ".txt", ios_base::app);
    f << fixed;
    f << mpLocalMapper->mCostTime << endl;
    f.close();

    // 4. Save biases
    f.open("init_Biases_" +to_string(mpLocalMapper->mInitSect)+ ".txt", ios_base::app);
    f << fixed;
    f << mpLocalMapper->mbg(0) << "," << mpLocalMapper->mbg(1) << "," << mpLocalMapper->mbg(2) << endl;
    f << mpLocalMapper->mba(0) << "," << mpLocalMapper->mba(1) << "," << mpLocalMapper->mba(2) << endl;
    f.close();

    // 5. Save covariance matrix
    f.open("init_CovMatrix_" +to_string(mpLocalMapper->mInitSect)+ "_" +to_string(initIdx)+".txt", ios_base::app);
    f << fixed;
    for(int i=0; i<mpLocalMapper->mcovInertial.rows(); i++)
    {
        for(int j=0; j<mpLocalMapper->mcovInertial.cols(); j++)
        {
            if(j!=0)
                f << ",";
            f << setprecision(15) << mpLocalMapper->mcovInertial(i,j);
        }
        f << endl;
    }
    f.close();

    // 6. Save initialization time
    f.open("init_Time_" +to_string(mpLocalMapper->mInitSect)+ ".txt", ios_base::app);
    f << fixed;
    f << mpLocalMapper->mInitTime << endl;
    f.close();
}


int System::GetTrackingState()
{
    unique_lock<mutex> lock(mMutexState);
    return mTrackingState;
}

vector<MapPoint*> System::GetTrackedMapPoints()
{
    unique_lock<mutex> lock(mMutexState);
    return mTrackedMapPoints;
}

vector<cv::KeyPoint> System::GetTrackedKeyPointsUn()
{
    unique_lock<mutex> lock(mMutexState);
    return mTrackedKeyPointsUn;
}

double System::GetTimeFromIMUInit()
{
    double aux = mpLocalMapper->GetCurrKFTime()-mpLocalMapper->mFirstTs;
    if ((aux>0.) && mpAtlas->isImuInitialized())
        return mpLocalMapper->GetCurrKFTime()-mpLocalMapper->mFirstTs;
    else
        return 0.f;
}

bool System::isLost()
{
    if (!mpAtlas->isImuInitialized())
        return false;
    else
    {
        if ((mpTracker->mState==Tracking::LOST)) //||(mpTracker->mState==Tracking::RECENTLY_LOST))
            return true;
        else
            return false;
    }
}


bool System::isFinished()
{
    return (GetTimeFromIMUInit()>0.1);
}

void System::ChangeDataset()
{
    if(mpAtlas->GetCurrentMap()->KeyFramesInMap() < 12)
    {
        mpTracker->ResetActiveMap();
    }
    else
    {
        mpTracker->CreateMapInAtlas();
    }

    mpTracker->NewDataset();
}

float System::GetImageScale()
{
    return mpTracker->GetImageScale();
}

#ifdef REGISTER_TIMES
void System::InsertRectTime(double& time)
{
    mpTracker->vdRectStereo_ms.push_back(time);
}

void System::InsertResizeTime(double& time)
{
    mpTracker->vdResizeImage_ms.push_back(time);
}

void System::InsertTrackTime(double& time)
{
    mpTracker->vdTrackTotal_ms.push_back(time);
}
#endif

void System::SaveAtlas(int type){
    if(!mStrSaveAtlasToFile.empty())
    {
        //clock_t start = clock();

        // Save the current session
        mpAtlas->PreSave();

        string pathSaveFileName = "./";
        pathSaveFileName = pathSaveFileName.append(mStrSaveAtlasToFile);
        pathSaveFileName = pathSaveFileName.append(".osa");

        string strVocabularyChecksum = CalculateCheckSum(mStrVocabularyFilePath,TEXT_FILE);
        std::size_t found = mStrVocabularyFilePath.find_last_of("/\\");
        string strVocabularyName = mStrVocabularyFilePath.substr(found+1);

        if(type == TEXT_FILE) // File text
        {
            cout << "Starting to write the save text file " << endl;
            std::remove(pathSaveFileName.c_str());
            std::ofstream ofs(pathSaveFileName, std::ios::binary);
            boost::archive::text_oarchive oa(ofs);

            oa << strVocabularyName;
            oa << strVocabularyChecksum;
            oa << mpAtlas;
            cout << "End to write the save text file" << endl;
        }
        else if(type == BINARY_FILE) // File binary
        {
            cout << "Starting to write the save binary file" << endl;
            std::remove(pathSaveFileName.c_str());
            std::ofstream ofs(pathSaveFileName, std::ios::binary);
            boost::archive::binary_oarchive oa(ofs);
            oa << strVocabularyName;
            oa << strVocabularyChecksum;
            oa << mpAtlas;
            cout << "End to write save binary file" << endl;
        }
    }
}

bool System::LoadAtlas(int type)
{
    string strFileVoc, strVocChecksum;
    bool isRead = false;

    string pathLoadFileName = "./";
    pathLoadFileName = pathLoadFileName.append(mStrLoadAtlasFromFile);
    pathLoadFileName = pathLoadFileName.append(".osa");

    if(type == TEXT_FILE) // File text
    {
        cout << "Starting to read the save text file " << endl;
        std::ifstream ifs(pathLoadFileName, std::ios::binary);
        if(!ifs.good())
        {
            cout << "Load file not found" << endl;
            return false;
        }
        boost::archive::text_iarchive ia(ifs);
        ia >> strFileVoc;
        ia >> strVocChecksum;
        ia >> mpAtlas;
        cout << "End to load the save text file " << endl;
        isRead = true;
    }
    else if(type == BINARY_FILE) // File binary
    {
        cout << "Starting to read the save binary file"  << endl;
        std::ifstream ifs(pathLoadFileName, std::ios::binary);
        if(!ifs.good())
        {
            cout << "Load file not found" << endl;
            return false;
        }
        boost::archive::binary_iarchive ia(ifs);
        ia >> strFileVoc;
        ia >> strVocChecksum;
        ia >> mpAtlas;
        cout << "End to load the save binary file" << endl;
        isRead = true;
    }

    if(isRead)
    {
        //Check if the vocabulary is the same
        string strInputVocabularyChecksum = CalculateCheckSum(mStrVocabularyFilePath,TEXT_FILE);

        if(strInputVocabularyChecksum.compare(strVocChecksum) != 0)
        {
            cout << "The vocabulary load isn't the same which the load session was created " << endl;
            cout << "-Vocabulary name: " << strFileVoc << endl;
            return false; // Both are differents
        }

        mpAtlas->SetKeyFrameDababase(mpKeyFrameDatabase);
        mpAtlas->SetORBVocabulary(mpVocabulary);
        mpAtlas->PostLoad();

        return true;
    }
    return false;
}

string System::CalculateCheckSum(string filename, int type)
{
    string checksum = "";

    unsigned char c[MD5_DIGEST_LENGTH];

    std::ios_base::openmode flags = std::ios::in;
    if(type == BINARY_FILE) // Binary file
        flags = std::ios::in | std::ios::binary;

    ifstream f(filename.c_str(), flags);
    if ( !f.is_open() )
    {
        cout << "[E] Unable to open the in file " << filename << " for Md5 hash." << endl;
        return checksum;
    }

    MD5_CTX md5Context;
    char buffer[1024];

    MD5_Init (&md5Context);
    while ( int count = f.readsome(buffer, sizeof(buffer)))
    {
        MD5_Update(&md5Context, buffer, count);
    }

    f.close();

    MD5_Final(c, &md5Context );

    for(int i = 0; i < MD5_DIGEST_LENGTH; i++)
    {
        char aux[10];
        sprintf(aux,"%02x", c[i]);
        checksum = checksum + aux;
    }

    return checksum;
}

} //namespace ORB_SLAM
