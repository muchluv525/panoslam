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


#include<iostream>
#include<algorithm>
#include<fstream>
#include<chrono>
#include <ctime>
#include <sstream>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <cmath>

#ifdef _WIN32
#include <windows.h>
#else
#include <unistd.h>
#endif

#include<opencv2/core/core.hpp>
#include<opencv2/core/persistence.hpp>

#include<System.h>
#include "ImuTypes.h"

using namespace std;

void LoadImages(const string &strImagePath, const string &strPathTimes,
                vector<string> &vstrImages, vector<double> &vTimeStamps);

void LoadIMU(const string &strImuPath, vector<double> &vTimeStamps, vector<cv::Point3f> &vAcc, vector<cv::Point3f> &vGyro);

double ttrack_tot = 0;

static double GetEnvDouble(const char* name, double default_value)
{
    const char* v = std::getenv(name);
    if(!v) return default_value;
    try { return std::stod(std::string(v)); }
    catch(...) { return default_value; }
}

static int ReadOptionalIntFromConfig(const std::string& settings_path,
                                     const std::vector<std::string>& keys,
                                     const int defaultValue,
                                     const std::string& printableName)
{
    cv::FileStorage fs(settings_path, cv::FileStorage::READ);
    if(!fs.isOpened())
    {
        cerr << "[WARN] Cannot open settings file to read " << printableName
             << ": " << settings_path << endl;
        return defaultValue;
    }

    cv::FileNode node;
    std::string usedKey;
    for(const std::string& key : keys)
    {
        node = fs[key];
        if(!node.empty())
        {
            usedKey = key;
            break;
        }
    }

    if(node.empty())
        return defaultValue;

    int v = defaultValue;
    if(node.isInt())
        v = (int)node;
    else if(node.isReal())
        v = (int)std::lround((double)node.real());
    else
    {
        cerr << "[ERROR] " << printableName << " must be an integer (>=0). YAML key: "
             << usedKey << endl;
        exit(-1);
    }

    if(v < 0) v = 0;
    return v;
}

static int ReadStartFrameFromConfig(const std::string& settings_path)
{
    return ReadOptionalIntFromConfig(settings_path,
                                     {"System.StartFrame", "system.startframe",
                                      "Camera.StartFrame", "Camera.startFrame", "camera.startframe"},
                                     0,
                                     "System.StartFrame");
}

int main(int argc, char *argv[])
{

    if(argc < 5)
    {
        cerr << endl
             << "Usage: ./mono_inertial_euroc "
             << "path_to_vocabulary path_to_settings "
             << "path_to_sequence_folder_1 path_to_times_file_1 "
             << "(path_to_sequence_folder_2 path_to_times_file_2 ... path_to_sequence_folder_N path_to_times_file_N) "
             << "[trajectory_name]" << endl
             << endl
             << "Strict pano-VIO diagnostic build:" << endl
             << "  - no visual fallback" << endl
             << "  - no relaxed IMU tracking gate" << endl
             << "  - optional time scan via ORB_IMAGE_TIME_OFFSET_SEC" << endl
             << endl
             << "Examples:" << endl
             << "  ./mono_inertial_euroc ORBvoc.txt pano_imu.yaml dataset times.txt" << endl
             << "  ORB_IMAGE_TIME_OFFSET_SEC=0.02 ./mono_inertial_euroc ORBvoc.txt pano_imu.yaml dataset times.txt pano_vio_dt002" << endl
             << endl;
        return 1;
    }

    const int argc_effective = argc;
    const int num_seq = (argc_effective-3)/2;
    cout << "num_seq = " << num_seq << endl;
    bool bFileName= (((argc_effective-3) % 2) == 1);
    string file_name;
    if (bFileName)
    {
        file_name = string(argv[argc_effective-1]);
        cout << "file name: " << file_name << endl;
    }

    const double imageTimeOffsetSec = GetEnvDouble("ORB_IMAGE_TIME_OFFSET_SEC", 0.0);
    cout << "[TIME-OFFSET] ORB_IMAGE_TIME_OFFSET_SEC=" << imageTimeOffsetSec << " sec" << endl;

    // System.StartFrame is the original image index to start from.
    // 0 = first frame. For VIO, IMU start is also reset to this frame's shifted timestamp.
    const int startFrameCfg = ReadStartFrameFromConfig(string(argv[2]));
    cout << "[START-FRAME] System.StartFrame=" << startFrameCfg << " (0 means first frame)" << endl;

    // Load all sequences:
    int seq;
    vector< vector<string> > vstrImageFilenames;
    vector< vector<double> > vTimestampsCam;
    vector< vector<cv::Point3f> > vAcc, vGyro;
    vector< vector<double> > vTimestampsImu;
    vector<int> nImages;
    vector<int> nImu;
    vector<int> first_imu(num_seq,0);
    vector<int> start_frame(num_seq,0);

    vstrImageFilenames.resize(num_seq);
    vTimestampsCam.resize(num_seq);
    vAcc.resize(num_seq);
    vGyro.resize(num_seq);
    vTimestampsImu.resize(num_seq);
    nImages.resize(num_seq);
    nImu.resize(num_seq);

    int tot_images = 0;
    for (seq = 0; seq<num_seq; seq++)
    {
        cout << "Loading images for sequence " << seq << "...";

        string pathSeq(argv[(2*seq) + 3]);
        string pathTimeStamps(argv[(2*seq) + 4]);

        string pathCam0 = pathSeq + "/mav0/cam0/data";
        string pathImu = pathSeq + "/mav0/imu0/data.csv";

        LoadImages(pathCam0, pathTimeStamps, vstrImageFilenames[seq], vTimestampsCam[seq]);
        cout << "LOADED!" << endl;

        cout << "Loading IMU for sequence " << seq << "...";
        LoadIMU(pathImu, vTimestampsImu[seq], vAcc[seq], vGyro[seq]);
        cout << "LOADED!" << endl;

        nImages[seq] = vstrImageFilenames[seq].size();
        nImu[seq] = vTimestampsImu[seq].size();

        if((nImages[seq]<=0)||(nImu[seq]<=0))
        {
            cerr << "ERROR: Failed to load images or IMU for sequence" << seq << endl;
            return 1;
        }

        if(startFrameCfg >= nImages[seq])
        {
            cerr << "[START-FRAME] ERROR: System.StartFrame=" << startFrameCfg
                 << " is out of range for sequence " << seq
                 << ". Total images=" << nImages[seq]
                 << ", valid range=[0, " << (nImages[seq]-1) << "]" << endl;
            return 1;
        }

        start_frame[seq] = std::max(0, startFrameCfg);
        tot_images += (nImages[seq] - start_frame[seq]);

        // Find first imu to be considered.
        // IMPORTANT for time-offset scan and System.StartFrame:
        // If the image timestamp passed to SLAM is shifted by ORB_IMAGE_TIME_OFFSET_SEC,
        // the IMU selection boundary must use the same shifted timestamp. Otherwise positive
        // offsets make the image time later than the last IMU sample we feed to Tracking.
        const double firstCamTimeForImu = vTimestampsCam[seq][start_frame[seq]] + imageTimeOffsetSec;

        while(first_imu[seq] < nImu[seq] &&
              vTimestampsImu[seq][first_imu[seq]] <= firstCamTimeForImu)
        {
            first_imu[seq]++;
        }

        // ORB-SLAM3 EuRoC loader convention: keep one IMU sample just before the first frame,
        // so the first interval has a valid starting sample. Clamp for large negative offsets.
        first_imu[seq]--;
        if(first_imu[seq] < 0)
            first_imu[seq] = 0;

        if(first_imu[seq] >= nImu[seq])
        {
            cerr << "[TIME-OFFSET] ERROR: first_imu out of range for sequence " << seq
                 << ". firstCamTimeForImu=" << fixed << setprecision(9) << firstCamTimeForImu
                 << ", imu_range=[" << vTimestampsImu[seq].front()
                 << ", " << vTimestampsImu[seq].back() << "]" << endl;
            return 1;
        }

        cout << "[TIME-OFFSET] seq=" << seq
             << " start_frame=" << start_frame[seq]
             << " first_cam_raw=" << fixed << setprecision(9) << vTimestampsCam[seq][start_frame[seq]]
             << " first_cam_slam=" << firstCamTimeForImu
             << " first_imu_idx=" << first_imu[seq]
             << " first_imu_time=" << vTimestampsImu[seq][first_imu[seq]]
             << endl;

    }

    // Vector for tracking time statistics
    vector<float> vTimesTrack;
    vTimesTrack.resize(tot_images);

    cout.precision(17);

    // Create SLAM system. It initializes all system threads and gets ready to process frames.
    ORB_SLAM3::System SLAM(argv[1],argv[2],ORB_SLAM3::System::IMU_MONOCULAR, true);
    float imageScale = SLAM.GetImageScale();

    double t_resize = 0.f;
    double t_track = 0.f;

    int proccIm=0;
    int globalTrackIdx = 0;
    for (seq = 0; seq<num_seq; seq++)
    {

        // Main loop
        cv::Mat im;
        vector<ORB_SLAM3::IMU::Point> vImuMeas;
        proccIm = 0;
        const int seqStartFrame = start_frame[seq];
        for(int ni=seqStartFrame; ni<nImages[seq]; ni++, proccIm++)
        {
            // Read image from file
            im = cv::imread(vstrImageFilenames[seq][ni],cv::IMREAD_UNCHANGED); //CV_LOAD_IMAGE_UNCHANGED);

            const double tframe_raw = vTimestampsCam[seq][ni];
            const double tframe = tframe_raw + imageTimeOffsetSec;

            if(im.empty())
            {
                cerr << endl << "Failed to load image at: "
                     <<  vstrImageFilenames[seq][ni] << endl;
                return 1;
            }

            if(imageScale != 1.f)
            {
#ifdef REGISTER_TIMES
    #ifdef COMPILEDWITHC11
                std::chrono::steady_clock::time_point t_Start_Resize = std::chrono::steady_clock::now();
    #else
                std::chrono::monotonic_clock::time_point t_Start_Resize = std::chrono::monotonic_clock::now();
    #endif
#endif
                int width = im.cols * imageScale;
                int height = im.rows * imageScale;
                cv::resize(im, im, cv::Size(width, height));
#ifdef REGISTER_TIMES
    #ifdef COMPILEDWITHC11
                std::chrono::steady_clock::time_point t_End_Resize = std::chrono::steady_clock::now();
    #else
                std::chrono::monotonic_clock::time_point t_End_Resize = std::chrono::monotonic_clock::now();
    #endif
                t_resize = std::chrono::duration_cast<std::chrono::duration<double,std::milli> >(t_End_Resize - t_Start_Resize).count();
                SLAM.InsertResizeTime(t_resize);
#endif
            }

            // Load IMU measurements up to the SAME timestamp passed to SLAM.
            // tframe is already corrected by ORB_IMAGE_TIME_OFFSET_SEC.
            vImuMeas.clear();

            if(proccIm > 0)
            {
                const int imu_start_idx = first_imu[seq];

                while(first_imu[seq] < nImu[seq] &&
                      vTimestampsImu[seq][first_imu[seq]] <= tframe)
                {
                    vImuMeas.push_back(ORB_SLAM3::IMU::Point(
                        vAcc[seq][first_imu[seq]].x,
                        vAcc[seq][first_imu[seq]].y,
                        vAcc[seq][first_imu[seq]].z,
                        vGyro[seq][first_imu[seq]].x,
                        vGyro[seq][first_imu[seq]].y,
                        vGyro[seq][first_imu[seq]].z,
                        vTimestampsImu[seq][first_imu[seq]]));
                    first_imu[seq]++;
                }

                if(vImuMeas.empty())
                {
                    cerr << "[TIME-OFFSET] WARN: no IMU measurements for frame " << ni
                         << " seq=" << seq
                         << " tframe_raw=" << fixed << setprecision(9) << tframe_raw
                         << " tframe_slam=" << tframe
                         << " imu_start_idx=" << imu_start_idx
                         << " first_imu_idx=" << first_imu[seq]
                         << " imu_range=[" << vTimestampsImu[seq].front()
                         << ", " << vTimestampsImu[seq].back() << "]"
                         << endl;
                }
                else if(first_imu[seq] >= nImu[seq])
                {
                    cerr << "[TIME-OFFSET] WARN: reached end of IMU buffer at frame " << ni
                         << " seq=" << seq
                         << " tframe_slam=" << fixed << setprecision(9) << tframe
                         << " last_imu_time=" << vTimestampsImu[seq].back()
                         << endl;
                }
            }

    #ifdef COMPILEDWITHC11
            std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
    #else
            std::chrono::monotonic_clock::time_point t1 = std::chrono::monotonic_clock::now();
    #endif

            // Pass the image to the SLAM system
            // cout << "tframe = " << tframe << endl;
            SLAM.TrackMonocular(im, tframe, vImuMeas);

    #ifdef COMPILEDWITHC11
            std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
    #else
            std::chrono::monotonic_clock::time_point t2 = std::chrono::monotonic_clock::now();
    #endif

#ifdef REGISTER_TIMES
            t_track = t_resize + std::chrono::duration_cast<std::chrono::duration<double,std::milli> >(t2 - t1).count();
            SLAM.InsertTrackTime(t_track);
#endif

            double ttrack= std::chrono::duration_cast<std::chrono::duration<double> >(t2 - t1).count();
            ttrack_tot += ttrack;
            // std::cout << "ttrack: " << ttrack << std::endl;

            if(globalTrackIdx < static_cast<int>(vTimesTrack.size()))
                vTimesTrack[globalTrackIdx] = ttrack;
            globalTrackIdx++;

            // Wait to load the next frame. Use raw camera timestamps here: this only
            // controls playback speed and must not mix raw and shifted timestamps.
            double T=0;
            if(ni<nImages[seq]-1)
                T = vTimestampsCam[seq][ni+1]-tframe_raw;
            else if(ni>seqStartFrame)
                T = tframe_raw-vTimestampsCam[seq][ni-1];

            if(T > 0.0 && ttrack<T)
                usleep((T-ttrack)*1e6); // 1e6
        }
        if(seq < num_seq - 1)
        {
            cout << "Changing the dataset" << endl;

            SLAM.ChangeDataset();
        }
    }

    // Stop all threads
    SLAM.Shutdown();

    // Save camera trajectory
    if (bFileName)
    {
        const string kf_file =  "kf_" + file_name + ".txt";
        const string f_file =  "f_" + file_name + ".txt";
        SLAM.SaveTrajectoryEuRoC(f_file);
        SLAM.SaveKeyFrameTrajectoryEuRoC(kf_file);
    }
    else
    {
        SLAM.SaveTrajectoryEuRoC("CameraTrajectory.txt");
        SLAM.SaveKeyFrameTrajectoryEuRoC("KeyFrameTrajectory.txt");
    }

    return 0;
}

void LoadImages(const string &strImagePath, const string &strPathTimes,
                vector<string> &vstrImages, vector<double> &vTimeStamps)
{
    ifstream fTimes;
    fTimes.open(strPathTimes.c_str());
    vTimeStamps.reserve(5000);
    vstrImages.reserve(5000);
    while(!fTimes.eof())
    {
        string s;
        getline(fTimes,s);
        if(!s.empty())
        {
            stringstream ss;
            ss << s;
            vstrImages.push_back(strImagePath + "/" + ss.str() + ".png");
            double t;
            ss >> t;
            vTimeStamps.push_back(t/1e9);

        }
    }
}

void LoadIMU(const string &strImuPath, vector<double> &vTimeStamps, vector<cv::Point3f> &vAcc, vector<cv::Point3f> &vGyro)
{
    ifstream fImu;
    fImu.open(strImuPath.c_str());
    vTimeStamps.reserve(5000);
    vAcc.reserve(5000);
    vGyro.reserve(5000);

    if(!fImu.is_open())
    {
        cerr << "[LoadIMU] ERROR: cannot open IMU file: " << strImuPath << endl;
        return;
    }

    size_t nLine = 0;
    size_t nSkip = 0;

    while(!fImu.eof())
    {
        string s;
        getline(fImu,s);
        ++nLine;

        // trim left spaces
        size_t first = s.find_first_not_of(" \t\r\n");
        if(first == string::npos)
            continue;
        s = s.substr(first);

        // skip EuRoC comment header or normal CSV header
        if(s.empty() || s[0] == '#')
            continue;

        // If the first non-space char is not part of a number, treat as header.
        // Example:
        // Timestamp[nanosec],gx[rad/s],gy[rad/s],gz[rad/s],ax[m/s^2],ay[m/s^2],az[m/s^2],Unix time[nanosec]
        const char c0 = s[0];
        if(!((c0 >= '0' && c0 <= '9') || c0 == '-' || c0 == '+' || c0 == '.'))
            continue;

        vector<double> data;
        data.reserve(8);

        string item;
        stringstream ss(s);
        bool bBadLine = false;
        while(getline(ss, item, ','))
        {
            // trim token
            size_t a = item.find_first_not_of(" \t\r\n");
            size_t b = item.find_last_not_of(" \t\r\n");
            if(a == string::npos)
            {
                bBadLine = true;
                break;
            }
            item = item.substr(a, b - a + 1);

            try
            {
                data.push_back(stod(item));
            }
            catch(...)
            {
                bBadLine = true;
                break;
            }
        }

        // Need at least: timestamp,gx,gy,gz,ax,ay,az
        // If there is an 8th column, e.g. Unix time[nanosec], ignore it.
        if(bBadLine || data.size() < 7)
        {
            ++nSkip;
            if(nSkip <= 5)
                cerr << "[LoadIMU] skip invalid line " << nLine << ": " << s << endl;
            continue;
        }

        vTimeStamps.push_back(data[0]/1e9);
        vAcc.push_back(cv::Point3f(data[4],data[5],data[6]));
        vGyro.push_back(cv::Point3f(data[1],data[2],data[3]));
    }

    cout << "[LoadIMU] loaded " << vTimeStamps.size() << " imu samples";
    if(!vTimeStamps.empty())
        cout << ", time range = [" << fixed << setprecision(9) << vTimeStamps.front() << ", " << vTimeStamps.back() << "]";
    if(nSkip > 0)
        cout << ", skipped = " << nSkip;
    cout << endl;
}