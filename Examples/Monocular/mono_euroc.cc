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
#include<cmath>
#include<sstream>
#include<unistd.h>

#include<opencv2/core/core.hpp>
#include<opencv2/core/persistence.hpp>

#include<System.h>

using namespace std;

void LoadImages(const string &strImagePath, const string &strPathTimes,
                vector<string> &vstrImages, vector<double> &vTimeStamps,
                const int startFrame,
                const int frameSkip);

// Read optional integer config key from YAML.
// Used by:
//   System.StartFrame  : original image index to start from, 0 = first frame
//   Camera.frameskip   : skip N frames between processed frames, 0 = no subsampling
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

static int ReadFrameSkipFromConfig(const std::string& settings_path)
{
    return ReadOptionalIntFromConfig(settings_path,
                                     {"Camera.frameskip", "camera.frameskip"},
                                     0,
                                     "Camera.frameskip");
}

static int ReadStartFrameFromConfig(const std::string& settings_path)
{
    return ReadOptionalIntFromConfig(settings_path,
                                     {"System.StartFrame", "system.startframe",
                                      "Camera.StartFrame", "Camera.startFrame", "camera.startframe"},
                                     0,
                                     "System.StartFrame");
}

int main(int argc, char **argv)
{  
    if(argc < 5)
    {
        cerr << endl << "Usage: ./mono_euroc path_to_vocabulary path_to_settings path_to_sequence_folder_1 path_to_times_file_1 (path_to_image_folder_2 path_to_times_file_2 ... path_to_image_folder_N path_to_times_file_N) (trajectory_file_name)" << endl;
        return 1;
    }

    // Optional start frame and frame skipping.
    //  - System.StartFrame: original image index to start from, 0 = first frame
    //  - Camera.frameskip : skip N frames between processed frames after StartFrame
    const int startFrame = ReadStartFrameFromConfig(string(argv[2]));
    const int frameSkip = ReadFrameSkipFromConfig(string(argv[2]));

    cout << "[INFO] System.StartFrame = " << startFrame << " (0 means first frame)" << endl;
    if(frameSkip > 0)
        cout << "[INFO] Camera.frameskip = " << frameSkip << " (keep every " << (frameSkip+1)
             << "th frame after System.StartFrame)" << endl;

    const int num_seq = (argc-3)/2;
    cout << "num_seq = " << num_seq << endl;
    bool bFileName= (((argc-3) % 2) == 1);
    string file_name;
    if (bFileName)
    {
        file_name = string(argv[argc-1]);
        cout << "file name: " << file_name << endl;
    }

    // Load all sequences:
    int seq;
    vector< vector<string> > vstrImageFilenames;
    vector< vector<double> > vTimestampsCam;
    vector<int> nImages;

    vstrImageFilenames.resize(num_seq);
    vTimestampsCam.resize(num_seq);
    nImages.resize(num_seq);

    int tot_images = 0;
    for (seq = 0; seq<num_seq; seq++)
    {
        cout << "Loading images for sequence " << seq << "...";
        LoadImages(string(argv[(2*seq)+3]) + "/mav0/cam0/data", string(argv[(2*seq)+4]),
                   vstrImageFilenames[seq], vTimestampsCam[seq], startFrame, frameSkip);
        cout << "LOADED!" << endl;

        nImages[seq] = vstrImageFilenames[seq].size();
        if(nImages[seq] <= 0)
        {
            cerr << "[ERROR] No images left after applying System.StartFrame=" << startFrame
                 << " and Camera.frameskip=" << frameSkip << " for sequence " << seq << endl;
            return 1;
        }
        tot_images += nImages[seq];
    }

    // Vector for tracking time statistics
    vector<float> vTimesTrack;
    vTimesTrack.resize(tot_images);

    cout << endl << "-------" << endl;
    cout.precision(17);


    int fps = 20;
    float dT = 1.f/fps;
    // Create SLAM system. It initializes all system threads and gets ready to process frames.
    ORB_SLAM3::System SLAM(argv[1],argv[2],ORB_SLAM3::System::MONOCULAR, true);
    float imageScale = SLAM.GetImageScale();

    double t_resize = 0.f;
    double t_track = 0.f;

    for (seq = 0; seq<num_seq; seq++)
    {

        // Main loop
        cv::Mat im;
        int proccIm = 0;
        for(int ni=0; ni<nImages[seq]; ni++, proccIm++)
        {

            // Read image from file
            im = cv::imread(vstrImageFilenames[seq][ni],cv::IMREAD_UNCHANGED); //,CV_LOAD_IMAGE_UNCHANGED);
            double tframe = vTimestampsCam[seq][ni];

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

    #ifdef COMPILEDWITHC11
            std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
    #else
            std::chrono::monotonic_clock::time_point t1 = std::chrono::monotonic_clock::now();
    #endif

            // Pass the image to the SLAM system
            // cout << "tframe = " << tframe << endl;
            SLAM.TrackMonocular(im,tframe); // TODO change to monocular_inertial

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

            vTimesTrack[ni]=ttrack;

            // Wait to load the next frame
            double T=0;
            if(ni<nImages[seq]-1)
                T = vTimestampsCam[seq][ni+1]-tframe;
            else if(ni>0)
                T = tframe-vTimestampsCam[seq][ni-1];

            //std::cout << "T: " << T << std::endl;
            //std::cout << "ttrack: " << ttrack << std::endl;

            if(ttrack<T) {
                //std::cout << "usleep: " << (dT-ttrack) << std::endl;
                usleep((T-ttrack)*1e6); // 1e6
            }
        }

        if(seq < num_seq - 1)
        {
            string kf_file_submap =  "./SubMaps/kf_SubMap_" + std::to_string(seq) + ".txt";
            string f_file_submap =  "./SubMaps/f_SubMap_" + std::to_string(seq) + ".txt";
            SLAM.SaveTrajectoryEuRoC(f_file_submap);
            SLAM.SaveKeyFrameTrajectoryEuRoC(kf_file_submap);

            cout << "Changing the dataset" << endl;

            SLAM.ChangeDataset();
        }

    }
    std::cout << "Finished. Press ENTER to exit..." << std::endl;
    std::cin.get();
    // Stop all threads
    SLAM.Shutdown();

    // Save camera trajectory
    if (bFileName)
    {
        const string kf_file =  "kf_" + string(argv[argc-1]) + ".txt";
        const string f_file =  "f_" + string(argv[argc-1]) + ".txt";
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
                vector<string> &vstrImages, vector<double> &vTimeStamps,
                const int startFrame,
                const int frameSkip)
{
    ifstream fTimes;
    fTimes.open(strPathTimes.c_str());
    if(!fTimes.is_open())
    {
        cerr << "[ERROR] Cannot open times file: " << strPathTimes << endl;
        exit(-1);
    }

    vTimeStamps.reserve(5000);
    vstrImages.reserve(5000);

    const int start = std::max(0, startFrame);
    const int step = std::max(0, frameSkip) + 1;
    int rawCount = 0;
    int keptCount = 0;

    while(!fTimes.eof())
    {
        string s;
        getline(fTimes,s);
        if(!s.empty())
        {
            const int rawIndex = rawCount;
            ++rawCount;

            // System.StartFrame is defined on the original times-file frame index.
            if(rawIndex < start)
                continue;

            // Camera.frameskip is applied after System.StartFrame.
            // Example: StartFrame=300, frameskip=1 keeps raw frames 300,302,304...
            if(((rawIndex - start) % step) != 0)
                continue;

            stringstream ss;
            ss << s;

            // EuRoC: each line is a timestamp in nanoseconds; the image filename is "<timestamp>.png"
            string ts_str;
            ss >> ts_str;
            if(ts_str.empty())
                continue;

            long long t_ns = 0;
            try {
                t_ns = std::stoll(ts_str);
            } catch(...) {
                // Fallback: keep old behavior (use the whole line as filename, and parse double for time)
                vstrImages.push_back(strImagePath + "/" + s + ".png");
                double t = 0.0;
                ss.clear();
                ss.str(s);
                ss >> t;
                vTimeStamps.push_back(t*1e-9);
                ++keptCount;
                continue;
            }

            vstrImages.push_back(strImagePath + "/" + ts_str + ".png");
            vTimeStamps.push_back((double)t_ns*1e-9);
            ++keptCount;
        }
    }

    if(startFrame > 0 || frameSkip > 0)
    {
        cout << "\n[INFO] LoadImages: raw frames=" << rawCount
             << ", start_frame=" << start
             << ", kept=" << keptCount
             << ", step=" << step << endl;
    }
}