#pragma once
#include <mutex>
#include <string>
#include <fstream>
#include <sstream>
#include <iostream>

namespace ORB_SLAM3 {
namespace cycle {

// One switch to rule them all: Cycle.debug
struct DebugConfig {
  bool debug = false;  // when false: NO PipeGate/PipeBA logs, NO pipe_axis_kf.csv creation/writes

  // CSV path for pipe_axis_kf.csv (only used when debug==true)
  std::string pipe_axis_kf_csv_path = "pipe_axis_kf.csv";
};

inline DebugConfig& Cfg() {
  static DebugConfig cfg;
  return cfg;
}

inline void SetDebug(bool en) { Cfg().debug = en; }
inline bool DebugEnabled() { return Cfg().debug; }

inline void SetPipeAxisKFCsvPath(const std::string& p) {
  if(!p.empty()) Cfg().pipe_axis_kf_csv_path = p;
}
inline const std::string& PipeAxisKFCsvPath() { return Cfg().pipe_axis_kf_csv_path; }

// -------- Debug log macro (uses Cycle.debug only) --------
#define CYCLE_DEBUG_ON() (ORB_SLAM3::cycle::DebugEnabled())
#define CYCLE_DLOG(expr_stream) \
  do { \
    if (CYCLE_DEBUG_ON()) { \
      std::ostringstream _oss; \
      _oss << expr_stream; \
      std::cerr << _oss.str() << std::endl; \
    } \
  } while(0)

// -------- pipe_axis_kf.csv writer (thread-safe; created only when Cycle.debug==true) --------
inline std::mutex& PipeAxisCsvMutex() { static std::mutex m; return m; }
inline bool& PipeAxisHeaderWritten() { static bool written = false; return written; }

inline bool FileIsEmptyOrMissing(const std::string& path) {
  std::ifstream ifs(path.c_str(), std::ios::in);
  if (!ifs.good()) return true;
  return (ifs.peek() == std::ifstream::traits_type::eof());
}

// Call this at the point you currently print [PipeGate]/[PipeBA].
// If Cycle.debug==0, this is a no-op (no file created).
inline void WritePipeAxisKFCsv(
    long kf_id,
    double timestamp,
    int secValid, int refInit,
    int n_pre,
    double rmse,
    double r_ref, double r_pre,
    double axisCos,
    double maxGapDeg,
    int passAxis, int passCov, int passR, int gate,
    double sigma,
    int pts,
    double mean_abs_e_pre,
    double mean_abs_e_post)
{
  if (!Cfg().debug) return;

  std::lock_guard<std::mutex> lk(PipeAxisCsvMutex());
  const std::string& path = Cfg().pipe_axis_kf_csv_path;

  // Open in append mode; if file doesn't exist it will be created (only when debug==true)
  std::ofstream ofs(path.c_str(), std::ios::out | std::ios::app);
  if (!ofs.good()) return;

  // Write header once per process. If the file exists but empty, also write header.
  if (!PipeAxisHeaderWritten()) {
    if (FileIsEmptyOrMissing(path)) {
      ofs << "kf_id,timestamp,secValid,refInit,n_pre,rmse,"
             "r_ref,r_pre,axisCos,maxGapDeg,passAxis,passCov,passR,gate,"
             "sigma,pts,mean_abs_e_pre,mean_abs_e_post\n";
    }
    PipeAxisHeaderWritten() = true;
  }

  ofs << kf_id << "," << timestamp << ","
      << secValid << "," << refInit << ","
      << n_pre << "," << rmse << ","
      << r_ref << "," << r_pre << ","
      << axisCos << "," << maxGapDeg << ","
      << passAxis << "," << passCov << "," << passR << "," << gate << ","
      << sigma << "," << pts << ","
      << mean_abs_e_pre << "," << mean_abs_e_post
      << "\n";
}

} // namespace cycle
} // namespace ORB_SLAM3
