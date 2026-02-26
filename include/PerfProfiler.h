#pragma once
#include <atomic>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>

// ===========================
// Build switch
// ===========================
#ifndef PERF_ENABLE
#define PERF_ENABLE 1
#endif

namespace perf {

using Clock = std::chrono::steady_clock;

// 你可以按自己 pipeline 继续加 Step
enum class Step : int {
  FrameTotal = 0,

  // Tracking
  Preprocess,
  ORBExtract,
  InitOrReloc,
  Match,
  PoseOptimize,
  UpdateMotionModel,
  DecideKeyFrame,
  CreateKeyFrame,

  // LocalMapping
  LocalMap_Total,
  LocalMap_ProcessNewKF,
  LocalMap_MapPointCulling,
  LocalMap_CreateNewMP,
  LocalMap_LocalBA,

  // LoopClosing
  Loop_Total,
  Loop_Detect,
  Loop_Sim3,
  Loop_Correct,
  Loop_GlobalBA,

  COUNT
};

static inline const char* StepName(Step s) {
  switch (s) {
    case Step::FrameTotal: return "FrameTotal";
    case Step::Preprocess: return "Preprocess";
    case Step::ORBExtract: return "ORBExtract";
    case Step::InitOrReloc: return "InitOrReloc";
    case Step::Match: return "Match";
    case Step::PoseOptimize: return "PoseOptimize";
    case Step::UpdateMotionModel: return "UpdateMotionModel";
    case Step::DecideKeyFrame: return "DecideKeyFrame";
    case Step::CreateKeyFrame: return "CreateKeyFrame";

    case Step::LocalMap_Total: return "LocalMap_Total";
    case Step::LocalMap_ProcessNewKF: return "LocalMap_ProcessNewKF";
    case Step::LocalMap_MapPointCulling: return "LocalMap_MapPointCulling";
    case Step::LocalMap_CreateNewMP: return "LocalMap_CreateNewMP";
    case Step::LocalMap_LocalBA: return "LocalMap_LocalBA";

    case Step::Loop_Total: return "Loop_Total";
    case Step::Loop_Detect: return "Loop_Detect";
    case Step::Loop_Sim3: return "Loop_Sim3";
    case Step::Loop_Correct: return "Loop_Correct";
    case Step::Loop_GlobalBA: return "Loop_GlobalBA";
    default: return "Unknown";
  }
}

struct Stat {
  std::atomic<uint64_t> count{0};
  std::atomic<uint64_t> total_us{0};
  std::atomic<uint64_t> max_us{0};
};

struct FrameRecord {
  uint64_t frame_id = 0;
  double timestamp = 0.0;
  std::array<uint32_t, static_cast<int>(Step::COUNT)> us{};
};

class Profiler {
public:
  static Profiler& Get() {
    static Profiler inst;
    return inst;
  }

  void SetThreadName(const char* name) {
#if PERF_ENABLE
    std::lock_guard<std::mutex> lk(mu_);
    thread_name_[std::this_thread::get_id()] = name ? name : "Unnamed";
#else
    (void)name;
#endif
  }

  // 1Hz 打印一次 summary（建议每帧调用，但只会 1Hz 输出）
  void TickPrint1Hz() {
#if PERF_ENABLE
    auto now = Clock::now();
    const auto dt_ms = std::chrono::duration_cast<std::chrono::milliseconds>(now - last_print_).count();
    if (dt_ms < 1000) return;
    last_print_ = now;
    PrintSummary();
#endif
  }

  // Tracking 每帧 begin/end（写 CSV）
  void FrameBegin(uint64_t frame_id, double timestamp) {
#if PERF_ENABLE
    TLFrame().frame_id = frame_id;
    TLFrame().timestamp = timestamp;
    TLFrame().us.fill(0);
#else
    (void)frame_id; (void)timestamp;
#endif
  }

  void FrameEndToCSV() {
#if PERF_ENABLE
    if (!csv_) return;
    std::lock_guard<std::mutex> lk(csv_mu_);
    std::fprintf(csv_, "%llu,%.9f",
                 (unsigned long long)TLFrame().frame_id,
                 TLFrame().timestamp);
    for (int i = 0; i < (int)Step::COUNT; ++i) std::fprintf(csv_, ",%u", TLFrame().us[i]);
    std::fprintf(csv_, "\n");
    std::fflush(csv_);
#endif
  }

  void EnableCSV(const std::string& path) {
#if PERF_ENABLE
    std::lock_guard<std::mutex> lk(csv_mu_);
    if (csv_) std::fclose(csv_);
    csv_ = std::fopen(path.c_str(), "w");
    if (csv_) {
      std::fprintf(csv_, "frame_id,timestamp");
      for (int i = 0; i < (int)Step::COUNT; ++i) std::fprintf(csv_, ",%s_us", StepName((Step)i));
      std::fprintf(csv_, "\n");
      std::fflush(csv_);
    }
#else
    (void)path;
#endif
  }

  inline void Add(Step s, uint64_t us) {
#if PERF_ENABLE
    auto& st = stats_[static_cast<int>(s)];
    st.count.fetch_add(1, std::memory_order_relaxed);
    st.total_us.fetch_add(us, std::memory_order_relaxed);
    // max: CAS
    uint64_t cur = st.max_us.load(std::memory_order_relaxed);
    while (us > cur && !st.max_us.compare_exchange_weak(cur, us, std::memory_order_relaxed)) {}
#else
    (void)s; (void)us;
#endif
  }

  inline void AddToFrame(Step s, uint64_t us) {
#if PERF_ENABLE
    TLFrame().us[static_cast<int>(s)] += (uint32_t)us;
#else
    (void)s; (void)us;
#endif
  }

private:
static FrameRecord& TLFrame() {
  static thread_local FrameRecord fr{};
  return fr;
}

  Profiler() = default;

  void PrintSummary() {
#if PERF_ENABLE
    std::string tname = "Thread";
    {
      std::lock_guard<std::mutex> lk(mu_);
      auto it = thread_name_.find(std::this_thread::get_id());
      if (it != thread_name_.end()) tname = it->second;
    }

    std::fprintf(stderr, "\n[Perf][%s] summary (avg/max ms)\n", tname.c_str());
    for (int i = 0; i < (int)Step::COUNT; ++i) {
      const auto& st = stats_[i];
      uint64_t c = st.count.load(std::memory_order_relaxed);
      if (c == 0) continue;
      uint64_t total = st.total_us.load(std::memory_order_relaxed);
      uint64_t mx = st.max_us.load(std::memory_order_relaxed);
      double avg_ms = (double)total / (double)c / 1000.0;
      double max_ms = (double)mx / 1000.0;
      std::fprintf(stderr, "  %-22s  %8.3f / %8.3f   (n=%llu)\n",
                   StepName((Step)i), avg_ms, max_ms, (unsigned long long)c);
    }
    std::fflush(stderr);
#endif
  }

private:
  std::mutex mu_;
  std::unordered_map<std::thread::id, std::string> thread_name_;
  std::array<Stat, (int)Step::COUNT> stats_{};

  Clock::time_point last_print_ = Clock::now();

  // CSV
  std::mutex csv_mu_;
  std::FILE* csv_ = nullptr;

  // thread_local 当前帧
};
// RAII scope timer
class Scope {
public:
  explicit Scope(Step step) : step_(step), t0_(Clock::now()) {}
  ~Scope() {
#if PERF_ENABLE
    auto t1 = Clock::now();
    uint64_t us = (uint64_t)std::chrono::duration_cast<std::chrono::microseconds>(t1 - t0_).count();
    auto& P = Profiler::Get();
    P.Add(step_, us);
    P.AddToFrame(step_, us);
#endif
  }

private:
  Step step_;
  Clock::time_point t0_;
};

} // namespace perf

#if PERF_ENABLE
  #define PERF_SET_THREAD_NAME(name) ::perf::Profiler::Get().SetThreadName(name)
  #define PERF_SCOPE(step) ::perf::Scope _perf_scope_##__LINE__(step)
  #define PERF_FRAME_BEGIN(fid, ts) ::perf::Profiler::Get().FrameBegin((fid), (ts))
  #define PERF_FRAME_END_CSV() ::perf::Profiler::Get().FrameEndToCSV()
  #define PERF_PRINT_1HZ() ::perf::Profiler::Get().TickPrint1Hz()
#else
  #define PERF_SET_THREAD_NAME(name) ((void)0)
  #define PERF_SCOPE(step) ((void)0)
  #define PERF_FRAME_BEGIN(fid, ts) ((void)0)
  #define PERF_FRAME_END_CSV() ((void)0)
  #define PERF_PRINT_1HZ() ((void)0)
#endif
