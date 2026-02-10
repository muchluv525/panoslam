# ORB-SLAM3 on Ubuntu 24.04 部署与踩坑记录（zzx 版本）

> 适用环境：Ubuntu 24.04（X11 桌面），手动 `cmake && make` 构建 ORB-SLAM3  
> 目标：把“需要的依赖 + 构建步骤 + 常见问题与解法”固化成一份可复用的 README

---

## 目录
- [1. 依赖清单](#1-依赖清单)
- [2. 获取源码](#2-获取源码)
- [3. （可选但推荐）编译并安装 Pangolin](#3-可选但推荐编译并安装-pangolin)
- [4. 构建 ORB-SLAM3](#4-构建-orb-slam3)
- [5. 本项目已做过的关键改动记录](#5-本项目已做过的关键改动记录)
- [6. Viewer（Pangolin 窗口）确认与排查](#6-viewerpangolin-窗口确认与排查)
- [7. 调试相关常见坑](#7-调试相关常见坑)
- [8. 附：常用检查命令](#8-附常用检查命令)
- [9. 参考](#9-参考)

---

## 1. 依赖清单

> 说明：你这次踩坑主要集中在 **Pangolin / OpenGL / X11 / DISPLAY**。下面给的是“能编译、能弹 Viewer、少踩坑”的组合。

### 1.1 基础工具链（编译必备）
```bash
sudo apt update
sudo apt install -y build-essential cmake git pkg-config
```

### 1.2 ORB-SLAM3 核心依赖（强烈建议一次装齐）
```bash
sudo apt install -y \
  libeigen3-dev \
  libopencv-dev \
  python3 python3-dev python3-numpy
```

- `libopencv-dev`：Ubuntu 24.04 默认 OpenCV 4.6.0，优先用系统版更省事（避免 /usr/local 自编译 OpenCV 与 apt 冲突）。
- `python3-numpy`：评估脚本/工具经常会用到（不是编译 ORB-SLAM3 必需，但很常用）。

### 1.3 Viewer / Pangolin 相关依赖（OpenGL + X11）
```bash
sudo apt install -y \
  libepoxy-dev libglew-dev \
  libgl1-mesa-dev libegl1-mesa-dev \
  libx11-dev libxi-dev libxrandr-dev libxxf86vm-dev
```

> 如果你在 Wayland 会话里经常遇到窗口问题，建议切换到 Xorg/X11 再试：
> `echo $XDG_SESSION_TYPE` 应显示 `x11`

### 1.4（可选）常用排障工具
```bash
sudo apt install -y \
  htop gdb strace lsof \
  mesa-utils
```

---

## 2. 获取源码

```bash
mkdir -p ~/zzx/slam && cd ~/zzx/slam
git clone https://github.com/UZ-SLAMLab/ORB_SLAM3.git ORB_SLAM3
cd ORB_SLAM3
```

---

## 3. （可选但推荐）编译并安装 Pangolin

> 你这次的 Pangolin 安装在：
> `/home/zzx/zzx/slam/ORB_SLAM3/Thirdparty/Pangolin/install`

### 3.1 在 Thirdparty 里构建并安装（推荐与本工程保持一致）

```bash
cd ~/zzx/slam/ORB_SLAM3/Thirdparty
# 如果 Thirdparty 里已经有 Pangolin 目录就直接用；没有就 clone 一份
# git clone https://github.com/stevenlovegrove/Pangolin.git

cd Pangolin
mkdir -p build && cd build
cmake .. \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX=../install
make -j$(nproc)
make install
```

### 3.2（可选）运行时找不到 Pangolin 动态库怎么办？
如果运行 ORB-SLAM3 时提示找不到 `libpango_*.so`，先试：
```bash
export LD_LIBRARY_PATH=~/zzx/slam/ORB_SLAM3/Thirdparty/Pangolin/install/lib:$LD_LIBRARY_PATH
```

---

## 4. 构建 ORB-SLAM3

### 4.1 正常编译（你这次走通的方式）
```bash
cd ~/zzx/slam/ORB_SLAM3
mkdir -p build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make -j$(nproc)
```

### 4.2 显式指定 Pangolin（你这次用到过）
> 注意大小写：应是 **Pangolin_DIR**（不是 `pangolin_DIR`）

```bash
cd ~/zzx/slam/ORB_SLAM3/build
cmake .. \
  -DCMAKE_BUILD_TYPE=Release \
  -DPangolin_DIR=/home/zzx/zzx/slam/ORB_SLAM3/Thirdparty/Pangolin/install/lib/cmake/Pangolin
make -j$(nproc)
```

---

## 5. 本项目已做过的关键改动记录

### 5.1 C++ 标准从 C++11 调整为 C++14（Ubuntu 24.04 更稳）
你执行过（快速替换）：
```bash
sed -i 's/++11/++14/g' CMakeLists.txt
```

更稳妥（推荐写进 CMakeLists）：
```cmake
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
```

现象：24.04 的 GCC 版本更高，第三方库/工程更容易对 C++ 标准有要求；你最终也看到过 “Using flag -std=c++14.”。

### 5.2 CMake 变量名大小写：`Pangolin_DIR` 才可能生效
你第一次用了：
```bash
-Dpangolin_DIR=...
```
CMake 会提示：
- `pangolin_DIR` 未被工程使用（`Manually-specified variables were not used`）

改成：
```bash
-DPangolin_DIR=...
```
就不再报“未使用变量”的 warning 了。

---

## 6. Viewer（Pangolin 窗口）确认与排查

### 6.1 快速确认二进制是否链接了 Pangolin（你用过）
```bash
ldd Examples/Monocular/mono_euroc | grep -i pango
```

你看到类似（说明确实链接了 Pangolin 的库）：
- `libpango_display.so.0`
- `libpango_opengl.so.0`
- `libpango_core.so.0`
- `libpango_vars.so.0`

说明：Pangolin 的库名前缀是 `pango_`，容易和系统 pango（字体渲染库）混淆，但你可以通过 **路径** 判断是否指向你安装的 Pangolin（如 `Thirdparty/Pangolin/install/lib/...`）。

### 6.2 “HelloPangolin 没有那个文件或目录”
一般是你在错误的目录找可执行文件。HelloPangolin 通常在 **Pangolin 的 build 目录**下：
```bash
# 示例：按你实际 Pangolin 路径为准
~/zzx/slam/ORB_SLAM3/Thirdparty/Pangolin/build/examples/HelloPangolin/HelloPangolin
```

### 6.3 “Pangolin X11: Failed to open X display” —— DISPLAY 不对/不通
你现场验证过：
```bash
echo $DISPLAY            # :1
echo $XDG_SESSION_TYPE   # x11
```

- `DISPLAY=:0` 会失败
- `DISPLAY=:1` 可弹窗（说明正确 DISPLAY 是 `:1`）

所以运行 ORB-SLAM3 时也要对齐：
```bash
cd ~/zzx/slam/ORB_SLAM3
export DISPLAY=:1
./Examples/Monocular/mono_euroc Vocabulary/ORBvoc.txt /path/to/1.yaml /path/to/seq /path/to/times.txt
```

常见触发场景：
- 多 X server（本地桌面不在 `:0`）
- SSH/远程（没做 X11 转发）
- Wayland 会话（建议切到 Xorg/X11 再试）

### 6.4 “程序跑完了但没看到 viewer” —— 本次对话最像的原因清单
当你看到输出直接 `Shutdown` 并保存轨迹，但没看到窗口，最常见是：

1) **DISPLAY 没对齐（最常见）**  
   HelloPangolin 只有 `DISPLAY=:1` 才能弹窗，那么 ORB-SLAM3 也必须 `export DISPLAY=:1`。

2) **窗口跑到别的桌面/屏幕，体感像“没有窗口”**  
   尤其是多显示器/多 workspace 的情况下。

3) **Viewer 线程未启用（bUseViewer=false）**  
   ORB-SLAM3 `System` 构造函数有 `bUseViewer` 参数；如果你的示例/自改 main 里传了 `false`，就不会起 viewer。

4) **Conda/base 环境动态库干扰（你当时一直在 (base)）**  
   有时 conda 会影响 `libstdc++` / OpenGL 相关库加载。建议对比一次系统环境：
   ```bash
   conda deactivate
   export DISPLAY=:1
   ./Examples/Monocular/mono_euroc ...
   ```

---

## 7. 调试相关常见坑

### 7.1 `strace -p <pid>`：`ptrace(PTRACE_SEIZE): Operation not permitted`
你遇到过：对正在运行的进程 `strace -p` 被拒绝。  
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

## 8. 附：常用检查命令

### 8.1 查看 OpenCV 版本与来源
```bash
pkg-config --modversion opencv4
ldconfig -p | grep -i opencv | head
```

### 8.2 检查 Pangolin 动态库是否可见
```bash
ldconfig -p | grep -i pango | head
```
如果你安装在自定义目录（非 /usr/lib 或 /usr/local/lib），用：
```bash
echo $LD_LIBRARY_PATH
```

### 8.3 检查会话类型与显示号
```bash
echo $XDG_SESSION_TYPE
echo $DISPLAY
```

---

## 9. 参考
- ORB-SLAM3 官方仓库：https://github.com/UZ-SLAMLab/ORB_SLAM3
- 你参考的 Ubuntu 24.04 部署项目：https://github.com/kyzira/ORB-SLAM3-Ubuntu-24.04
