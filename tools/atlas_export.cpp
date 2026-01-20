#include <iostream>
#include <fstream>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <stdexcept>

#include "System.h"
#include "Atlas.h"
#include "Map.h"
#include "KeyFrame.h"
#include "MapPoint.h"

#include <Eigen/Core>
#include <Eigen/Geometry>

using namespace std;

static inline Eigen::Quaterniond RotToQuat(const Eigen::Matrix3d &R)
{
    Eigen::Quaterniond q(R);
    q.normalize();
    return q;
}

static ORB_SLAM3::Map* PickBestMap(ORB_SLAM3::Atlas* pAtlas)
{
    auto maps = pAtlas->GetAllMaps();
    ORB_SLAM3::Map* best = nullptr;
    size_t bestKFs = 0;

    for(auto* m : maps)
    {
        if(!m) continue;
        auto kfs = m->GetAllKeyFrames();
        size_t n = 0;
        for(auto* kf : kfs) if(kf && !kf->isBad()) n++;
        if(n > bestKFs)
        {
            bestKFs = n;
            best = m;
        }
    }
    return best ? best : pAtlas->GetCurrentMap();
}

static void ExportMapPointsPLY(ORB_SLAM3::Map* pMap, const std::string& plyPath)
{
    auto vMPs = pMap->GetAllMapPoints();
    std::vector<ORB_SLAM3::MapPoint*> pts;
    pts.reserve(vMPs.size());
    for(auto* mp : vMPs) if(mp && !mp->isBad()) pts.push_back(mp);

    std::ofstream ofs(plyPath);
    if(!ofs.is_open()) throw std::runtime_error("Cannot open " + plyPath);

    ofs << "ply\nformat ascii 1.0\n";
    ofs << "element vertex " << pts.size() << "\n";
    ofs << "property float x\nproperty float y\nproperty float z\n";
    ofs << "end_header\n";
    ofs << std::fixed << std::setprecision(6);

    for(auto* mp : pts)
    {
        Eigen::Vector3f P = mp->GetWorldPos();
        ofs << P.x() << " " << P.y() << " " << P.z() << "\n";
    }
    std::cerr << "[export] points: " << pts.size() << " -> " << plyPath << "\n";
}

static void ExportKeyFrameTrajectoryTUM(ORB_SLAM3::Map* pMap, const std::string& tumPath)
{
    auto vKFs = pMap->GetAllKeyFrames();
    std::vector<ORB_SLAM3::KeyFrame*> kfs;
    kfs.reserve(vKFs.size());
    for(auto* kf : vKFs) if(kf && !kf->isBad()) kfs.push_back(kf);

    std::sort(kfs.begin(), kfs.end(),
              [](ORB_SLAM3::KeyFrame* a, ORB_SLAM3::KeyFrame* b){ return a->mnId < b->mnId; });

    std::ofstream ofs(tumPath);
    if(!ofs.is_open()) throw std::runtime_error("Cannot open " + tumPath);

    ofs << std::fixed << std::setprecision(6);
    for(auto* kf : kfs)
    {
        Sophus::SE3f Tcw = kf->GetPose();
        Sophus::SE3f Twc = Tcw.inverse();

        Eigen::Matrix3d R = Twc.rotationMatrix().cast<double>();
        Eigen::Vector3d t = Twc.translation().cast<double>();
        Eigen::Quaterniond q = RotToQuat(R);

        double ts = kf->mTimeStamp;

        ofs << ts << " "
            << t.x() << " " << t.y() << " " << t.z() << " "
            << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << "\n";
    }
    std::cerr << "[export] keyframes: " << kfs.size() << " -> " << tumPath << "\n";
}

int main(int argc, char** argv)
{
    if(argc < 5)
    {
        std::cerr << "Usage:\n  " << argv[0] << " <ORBvoc.txt> <settings.yaml> <out_map.ply> <out_kf_tum.txt>\n"
                  << "Note: settings.yaml must contain System.LoadAtlasFromFile, and you should run from the directory\n"
                  << "      that contains ./<LoadAtlasFromFile>.osa (or create a symlink).\n";
        return 1;
    }

    const std::string voc = argv[1];
    const std::string yaml = argv[2];
    const std::string outPly = argv[3];
    const std::string outTum = argv[4];

    // 关键：viewer=false，避免你之前“加载后继续跑”触发的崩溃路径
    ORB_SLAM3::System SLAM(voc, yaml, ORB_SLAM3::System::MONOCULAR, false);

    // LoadAtlas 只接收 type，文件名从 yaml 的 System.LoadAtlasFromFile 来
    ORB_SLAM3::Atlas* pAtlas = SLAM.GetAtlasPtr();
    if(!pAtlas)
    {
        std::cerr << "[export] Atlas is null.\n";
        return 3;
    }

    ORB_SLAM3::Map* pMap = PickBestMap(pAtlas);
    if(!pMap)
    {
        std::cerr << "[export] Map is null.\n";
        return 4;
    }

    try {
        ExportMapPointsPLY(pMap, outPly);
        ExportKeyFrameTrajectoryTUM(pMap, outTum);
    } catch(const std::exception& e) {
        std::cerr << "[export] exception: " << e.what() << "\n";
        return 5;
    }

    SLAM.Shutdown();
    return 0;
}
