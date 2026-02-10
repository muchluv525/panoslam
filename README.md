# ORB-SLAM3 Pano + PipeScale + ArUcoScale（orbslam3pano）

> 基于 ORB-SLAM3 的工程化改造版本（面向管道/隧道全景巡检场景）：
> - **全景（Equirectangular）单目**支持（bearing-vector 管线，水平 wrap-around 友好）
> - **管道半径软约束（PipeScale）**：在 Local BA 中注入“点到轴距离≈参考半径”的约束，抑制长直管道中的尺度漂移/竖直抖动
> - **ArUco 码恢复单目尺度（ArUcoScale）**：利用已知尺寸的 ArUco 标记，在关机保存 Atlas 前对整张地图做一次尺度统一

---

## 目录

- [1. 环境与依赖（Ubuntu 24.04）](#1-环境与依赖ubuntu-2404)
- [2. 获取源码](#2-获取源码)
- [3. （可选但推荐）编译并安装 Pangolin](#3-可选但推荐编译并安装-pangolin)
- [4. 构建 ORB-SLAM3](#4-构建-orb-slam3)
- [5. YAML 参数字段（Pano / PipeScale / ArUcoScale）](#5-yaml-参数字段pano--pipescale--arucoscale)
- [6. 功能实现策略（关键点）](#6-功能实现策略关键点)
  - [6.1 全景（Equirectangular）支持](#61-全景equirectangular支持)
  - [6.2 管道半径约束（PipeScale）](#62-管道半径约束pipescale)
  - [6.3 ArUco 恢复尺度（ArUcoScale）](#63-aruco-恢复尺度arucoscale)
- [7. Viewer（Pangolin 窗口）确认与排查](#7-viewerpangolin-窗口确认与排查)
- [8. 调试相关常见坑](#8-调试相关常见坑)
- [9. 附：常用检查命令](#9-附常用检查命令)
- [10. 参考](#10-参考)

---

## 1. 环境与依赖（Ubuntu 24.04）

> 说明：踩坑主要集中在 **Pangolin / OpenGL / X11 / DISPLAY**。下面给的是“能编译、能弹 Viewer、少踩坑”的组合。

### 1.1 基础工具链（编译必备）
```bash
sudo apt update
sudo apt install -y build-essential cmake git pkg-config
```

### 1.2 ORB-SLAM3 核心依赖（建议一次装齐）
```bash
sudo apt install -y   libeigen3-dev   libopencv-dev   python3 python3-dev python3-numpy
```

- Ubuntu 24.04 默认 OpenCV 通常够用（避免 /usr/local 自编译 OpenCV 与 apt 冲突）。
- 如果你启用了 **ArUcoScale**（需要 `opencv_aruco`），建议额外安装：
```bash
sudo apt install -y libopencv-contrib-dev
```

### 1.3 Viewer / Pangolin 相关依赖（OpenGL + X11）
```bash
sudo apt install -y   libepoxy-dev libglew-dev   libgl1-mesa-dev libegl1-mesa-dev   libx11-dev libxi-dev libxrandr-dev libxxf86vm-dev
```

> 如果你在 Wayland 会话里经常遇到窗口问题，建议切换到 Xorg/X11 再试：  
> `echo $XDG_SESSION_TYPE` 应显示 `x11`

### 1.4（可选）常用排障工具
```bash
sudo apt install -y   htop gdb strace lsof   mesa-utils
```

---

## 2. 获取源码

```bash
mkdir -p ~/zzx/slam && cd ~/zzx/slam
git clone https://github.com/muchluv525/orbslam3_circle.git
cd orbslam3_circle
```

---

## 3. （可选但推荐）编译并安装 Pangolin

### 3.1 在 Thirdparty 里构建并安装（推荐与本工程保持一致）

```bash
cd ~/zzx/slam/orbslam3_circle/Thirdparty
# 如果 Thirdparty 里已经有 Pangolin 目录就直接用；没有就 clone 一份
# git clone https://github.com/stevenlovegrove/Pangolin.git

cd Pangolin
mkdir -p build && cd build
cmake ..   -DCMAKE_BUILD_TYPE=Release   -DCMAKE_INSTALL_PREFIX=../install
make -j$(nproc)
make install
```

### 3.2（可选）运行时找不到 Pangolin 动态库怎么办？
如果运行 ORB-SLAM3 时提示找不到 `libpango_*.so`，先试：
```bash
export LD_LIBRARY_PATH=~/zzx/slam/orbslam3_circle/Thirdparty/Pangolin/install/lib:$LD_LIBRARY_PATH
```

---

## 4. 构建 ORB-SLAM3

### 4.1 正常编译
```bash
cd ~/zzx/slam/orbslam3_circle
mkdir -p build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make -j$(nproc)
```

### 4.2 显式指定 Pangolin（你这次用到过）
> 注意大小写：应是 **Pangolin_DIR**（不是 `pangolin_DIR`）

```bash
cd ~/zzx/slam/orbslam3_circle/build
cmake ..   -DCMAKE_BUILD_TYPE=Release   -DPangolin_DIR=/home/zzx/zzx/slam/orbslam3_circle/Thirdparty/Pangolin/install/lib/cmake/Pangolin
make -j$(nproc)
```

### 4.3（记录）C++ 标准从 C++11 调整为 C++14（Ubuntu 24.04 更稳）
你执行过（快速替换）：
```bash
sed -i 's/++11/++14/g' CMakeLists.txt
```

更稳妥（推荐写进 CMakeLists）：
```cmake
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
```

---

## 5. YAML 参数字段（Pano / PipeScale / ArUcoScale）

下面给出三类新增/相关配置字段：

### 5.1 全景相机（Equirectangular）
```yaml
# Camera
Camera.type: "Equirectangular"
Camera.width:  1920     # 原始输入图宽（像素）
Camera.height: 960      # 原始输入图高（像素）

# 可选：缩放输入图以提速（Tracking.cc 会用它同步缩放相机 width/height）
Camera.imageScale: 1.0

# 其他 ORB-SLAM3 常规字段（示意，按你的工程保留）
Camera.fps: 30
Camera.RGB: 1

ORBextractor.nFeatures: 2000
ORBextractor.scaleFactor: 1.2
ORBextractor.nLevels: 8
ORBextractor.iniThFAST: 20
ORBextractor.minThFAST: 7
```

### 5.2 ArUcoScale（尺度恢复）
```yaml
# ArUco scale recovery
Aruco.Enable: 1
Aruco.Width:  0.20            # marker 边长（米），对应 corner0-corner1 的真实距离
Aruco.ID:     "6x6_1000-20"   # 格式：<dict>-<id>，例如 6x6_1000-17 / 6x6_1000-20
```

> 依赖提醒：需要 OpenCV 的 `aruco` 模块（通常意味着 **opencv_contrib**），优先 `sudo apt install libopencv-contrib-dev`。

### 5.3 PipeScale（半径约束，推荐字段名）
```yaml
PipeScale.Enable: 1

# Axis fitting
PipeScale.AxisKFCount: 15

# Cross-section slice
PipeScale.SliceThicknessM: 0.5

# MapPoint selection
PipeScale.MinObs: 3
PipeScale.MinSectionPtsInit: 200
PipeScale.MinSectionPts: 80

# Circle fit quality gate
PipeScale.MaxFitRMSEAbsM: 0.05
PipeScale.MaxFitRMSERel: 0.10

# Reference radius init
PipeScale.InitConsecutive: 3
PipeScale.InitRadiusRelTol: 0.10
PipeScale.InitAxisCosTol: 0.9848   # cos(10deg)

# Enable gate（示意：你的当前代码常见门限是 axisCos>=0.50, radius in [0.9,1.1], maxGapDeg<=180）
PipeScale.GateAxisCos: 0.50
PipeScale.GateRadiusRelMin: 0.90
PipeScale.GateRadiusRelMax: 1.10
PipeScale.GateMaxGapDeg: 180.0

# Constraint weight
PipeScale.SigmaRatio: 0.02         # sigma = SigmaRatio * r_ref
```

---

## 6. 功能实现策略（关键点）

### 6.1 全景（Equirectangular）支持

#### 6.1.1 相机模型与投影/反投影
- 新增 **Equirectangular** 相机模型（以图像 `width/height` 作为标定参数），核心是：
  - `pixel (u,v) -> bearing (unit ray)`
  - `bearing -> pixel`
- 与 pinhole 不同：全景像素到光线是球面映射，通常**不使用传统 K、畸变参数**（取决于你的实现）。

相关代码位置（示例）：
- `CameraModels/Equirectangular.*`：bearing / project / jacobian / epipolarConstrain
- `Tracking.cc`：从 YAML 创建 Equirectangular 相机（读取 `Camera.width/height`）

#### 6.1.2 特征网格与匹配的“水平环绕”处理
- 全景图像在 **u 方向是周期的**（0 与 width-1 相邻）。
- 在 Frame 的网格索引、近邻搜索、窗口匹配里增加 **WrapU / WrapDeltaU** 逻辑，避免跨边界匹配失败。

相关代码位置（示例）：
- `Frame.cc`：`WrapU(...) / WrapDeltaU(...)`、网格分配与取点时的环绕处理

#### 6.1.3 两视图初始化：基于 bearing 的几何
- 全景初始化用 bearing 向量做几何：
  - 5pt / E 矩阵（bearing 版本）
  - bearing 的对极约束检查（双向）
  - bearing 的三角化与尺度一致性检查

相关代码位置（示例）：
- `Essential5ptBearings.cc`
- `TwoViewReconstruction.cc`
- `GeometricTools.cc`

> ⚠️ 当前代码注释明确：**Equirectangular 仅支持 MONOCULAR**（不含 IMU 单目等模式）。

---

### 6.2 管道半径约束（PipeScale）

> 目标：在“长直、纹理弱、尺度易漂”的管道环境中，利用“管道近似圆柱”这一先验，让 Local BA 更稳。

#### 6.2.1 约束的数学形式
对局部窗口内的一批 MapPoint 增加软约束：
\[
\text{dist}(P, \text{axis}) \approx r_{ref}
\]

- `axis`：当前局部估计的管道轴线方向（单位向量）
- `r_ref`：参考半径（由连续稳定的截面拟合自动初始化）
- `dist(P, axis)`：点到轴线的最短距离

实现上通常是：
- **LocalMapping** 里决定是否启用约束 + 提供 axis/center/r_ref/参与点集
- **Optimizer(LocalBA)** 里为这些点追加 g2o Edge（例如 `EdgePipeRadiusPosePoint`）

相关代码位置（示例）：
- `LocalMapping.cc`：轴线拟合、截面点筛选、圆拟合、gate、调用 `SetPipeBAConstraint(...)`
- `Optimizer.cc`：Pipe 半径边与 LocalBA 注入
- `MapDrawer.cc` / `Viewer.cc`：调试 overlay/UI

#### 6.2.2 轴线与截面圆的估计（典型流程）
- 局部关键帧集合：当前 KF + 若干共视 KF（PCA 估轴 或 MapPoint 协方差估轴）。
- 选取一个切片平面（通常用当前相机中心作为 slice reference），在一定厚度内收集 MapPoint。
- 将这些点投影到截面平面上，做 **圆拟合** 得到：`r_est / circle_center / rmse / coverage`。

#### 6.2.3 参考半径 r_ref 的自动初始化（建议）
初期不直接启用约束；先要求“连续多帧拟合稳定”后初始化：
- 拟合点数足够
- 相邻半径相对变化小于阈值
- 轴线方向一致（cos 夹角阈值）

#### 6.2.4 Gate（启用约束的判定）
每次 Local BA 前，用拟合结果 gate：
- `passAxis`：轴方向与“最近一次可信轴”一致（cos 阈值）
- `passR`：`r_est` 在 `[0.9, 1.1] * r_ref` 之间
- `passCov`：截面角覆盖足够（例如用最大缺口角 `maxGapDeg` 约束）

通过后：
- measurement：`r_ref`
- 为选定 MapPoint 注入 PipeRadius 边
- `sigma = sigmaRatio * r_ref` 作为权重尺度

#### 6.2.5 调试输出与 UI
控制台常见关键日志：
- `[PipeScale] init-cand / init`
- `[PipeGate] ... passAxis/passR/passCov ... gate=`
- `[Pipe] enable constraint / DISABLE constraint`
- `[PipeBA] ... mean|e|_pre/_post`

Viewer 中可显示（只读）调试变量（按你的实现为准）：
- `menu.Pipe_r_ref / menu.Pipe_r_est / menu.Pipe_r_ba`
- `menu.Pipe_s / menu.Pipe_rmse / menu.Pipe_slice_pts`

---

### 6.3 ArUco 恢复尺度（ArUcoScale）

> 目标：单目运行后，利用“已知尺寸的 ArUco marker”把整张 Atlas 缩放到真实尺度。

#### 6.3.1 工作流（推荐放在 Shutdown 前）
1. **Tracking** 每帧在灰度图上 `detectMarkers`，若检测到目标 ID，记录当前 KeyFrame 与观测。
2. **System::Shutdown()**（保存 Atlas 之前）执行：
   - 从记录到的多个 KeyFrame 里，提取 marker 的两个角点（corner0/corner1）像素坐标
   - 像素 -> 光线（当前实现常见是 `fx/fy/cx/cy` 的 pinhole 形式）
   - 两个角点分别做多视角三角化，得到 `P0, P1`
   - 用已知真实边长 `real_edge_length` 计算尺度：`scale = real / ||P0-P1||`
   - 对 Atlas/Map 做整体缩放

相关代码位置（示例）：
- `Settings.cc`：读取 `Aruco.Enable / Aruco.Width / Aruco.ID`
- `Tracking.cc`：检测/筛选目标 marker，注册 KeyFrame 记录
- `System.cc`：`RecoverScaleFromArucoAndApply()` + 三角化 + `ApplyScaleToAtlas()`

#### 6.3.2 重要限制（务必看）
- 当前实现里常见为：字典固定 `DICT_6X6_1000`，并且可能硬编码只允许 marker id 为 **17 或 20**（便于你现场固定标定板）。
- 当前实现的“像素 -> ray”若仍走 `fx/fy/cx/cy`，则更适合 pinhole/鱼眼；  
  若你要在 **Equirectangular** 下做 ArUco 尺度恢复，需要把像素转 ray 的部分改为调用相机模型的 `unproject`（bearing）。

---

## 7. Viewer（Pangolin 窗口）确认与排查

### 7.1 快速确认二进制是否链接了 Pangolin（你用过）
```bash
ldd Examples/Monocular/mono_euroc | grep -i pango
```

看到类似：
- `libpango_display.so.0`
- `libpango_opengl.so.0`
- `libpango_core.so.0`
- `libpango_vars.so.0`

说明：Pangolin 的库名前缀是 `pango_`，容易和系统 pango（字体渲染库）混淆，但你可以通过 **路径** 判断是否指向你安装的 Pangolin（如 `Thirdparty/Pangolin/install/lib/...`）。

### 7.2 “HelloPangolin 没有那个文件或目录”
一般是你在错误的目录找可执行文件。HelloPangolin 通常在 **Pangolin 的 build 目录**下：
```bash
# 示例：按你实际 Pangolin 路径为准
~/zzx/slam/orbslam3_circle/Thirdparty/Pangolin/build/examples/HelloPangolin/HelloPangolin
```

### 7.3 “Pangolin X11: Failed to open X display” —— DISPLAY 不对/不通
```bash
echo $DISPLAY            # :1
echo $XDG_SESSION_TYPE   # x11
```

- `DISPLAY=:0` 会失败
- `DISPLAY=:1` 可弹窗（说明正确 DISPLAY 是 `:1`）

所以运行 ORB-SLAM3 时也要对齐：
```bash
cd ~/zzx/slam/orbslam3_circle
export DISPLAY=:1
./Examples/Monocular/mono_euroc Vocabulary/ORBvoc.txt /path/to/1.yaml /path/to/seq /path/to/times.txt
```

### 7.4 “程序跑完了但没看到 viewer” —— 常见原因清单
1) **DISPLAY 没对齐（最常见）**  
2) **窗口跑到别的桌面/屏幕**（多显示器/多 workspace）  
3) **Viewer 线程未启用（bUseViewer=false）**  
4) **Conda/base 环境动态库干扰**  
```bash
conda deactivate
export DISPLAY=:1
./Examples/Monocular/mono_euroc ...
```

---

## 8. 调试相关常见坑

### 8.1 `strace -p <pid>`：`ptrace(PTRACE_SEIZE): Operation not permitted`
原因：Linux 的 Yama ptrace 限制（`kernel.yama.ptrace_scope`）。

**方式 A：临时放开（重启后恢复）**
```bash
sudo sysctl kernel.yama.ptrace_scope=0
# 或：
echo 0 | sudo tee /proc/sys/kernel/yama/ptrace_scope
```

**方式 B：永久放开（谨慎）**
```bash
echo "kernel.yama.ptrace_scope=0" | sudo tee /etc/sysctl.d/10-ptrace.conf
sudo sysctl --system
```

---

## 9. 附：常用检查命令

### 9.1 查看 OpenCV 版本与来源
```bash
pkg-config --modversion opencv4
ldconfig -p | grep -i opencv | head
```

### 9.2 检查 Pangolin 动态库是否可见
```bash
ldconfig -p | grep -i pango | head
```
如果你安装在自定义目录（非 /usr/lib 或 /usr/local/lib），用：
```bash
echo $LD_LIBRARY_PATH
```

### 9.3 检查会话类型与显示号
```bash
echo $XDG_SESSION_TYPE
echo $DISPLAY
```

### 9.4 检查 `opencv_aruco` 是否存在（用于 ArUcoScale）
```bash
ldconfig -p | grep -i opencv_aruco
```

---

## 10. 参考

- ORB-SLAM3 官方仓库：https://github.com/UZ-SLAMLab/ORB_SLAM3
- Ubuntu 24.04 部署参考：https://github.com/kyzira/ORB-SLAM3-Ubuntu-24.04
- stella-vslam 官方仓库： https://github.com/stella-cv/stella_vslam.git（全景slam思路）