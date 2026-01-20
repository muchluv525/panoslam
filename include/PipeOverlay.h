/**
 * PipeOverlay.h
 *
 * Lightweight debug overlay buffer to visualize the pipe radius constraint.
 *
 * This is intentionally self-contained (does not modify Map/Tracking headers).
 * LocalMapping updates the overlay (axis, reference radius, latest estimate).
 * FrameDrawer reads the overlay and renders:
 *   - green circle (expected pipe cross-section after scaling)
 *   - blue points near the circle
 *   - text with radii/scale
 */

#pragma once

#include <Eigen/Core>
#include <mutex>

namespace ORB_SLAM3 {

struct PipeOverlayState
{
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    bool valid = false;
    unsigned long kf_id = 0;

    // Axis direction in world coordinates (unit). Only indicates the local pipe direction.
    Eigen::Vector3f a_unit = Eigen::Vector3f(0,0,1);

    // Slice plane reference (usually current KF camera center) in world.
    // Slice plane: a·(X - slice_ref) = 0
    Eigen::Vector3f slice_ref = Eigen::Vector3f::Zero();

    // Orthonormal basis (u,v) spanning the slice plane.
    Eigen::Vector3f u = Eigen::Vector3f(1,0,0);
    Eigen::Vector3f v = Eigen::Vector3f(0,1,0);

    // Fitted circle center in world (on the slice plane).
    Eigen::Vector3f circle_center = Eigen::Vector3f::Zero();

    // Reference radius (after correction) and latest estimated radius (before correction)
    float r_ref = 0.f;
    float r_est = 0.f;
    float s_applied = 1.f;
    float r_ba = 0.f;                                             // BA 后半径（post）
    Eigen::Vector3f circle_center_ba = Eigen::Vector3f::Zero();    // BA 后圆心（post）
    int   slice_points_ba = 0;
    float fit_rmse_ba = 0.f;
    // Debug stats
    int slice_points = 0;
    float fit_rmse = 0.f;
};

class PipeOverlayBuffer
{
public:
    static PipeOverlayBuffer& Instance()
    {
        static PipeOverlayBuffer inst;
        return inst;
    }

    void Set(const PipeOverlayState& st)
    {
        std::lock_guard<std::mutex> lock(mMutex);
        mState = st;
        mState.valid = true;
    }

    PipeOverlayState Get() const
    {
        std::lock_guard<std::mutex> lock(mMutex);
        return mState;
    }

    // Convenience overload for legacy call sites: Get(out)
    bool Get(PipeOverlayState &out) const
    {
        out = Get();
        return out.valid;
    }

    void Invalidate()
    {
        std::lock_guard<std::mutex> lock(mMutex);
        mState.valid = false;
    }

private:
    PipeOverlayBuffer() = default;
    PipeOverlayBuffer(const PipeOverlayBuffer&) = delete;
    PipeOverlayBuffer& operator=(const PipeOverlayBuffer&) = delete;

    mutable std::mutex mMutex;
    PipeOverlayState mState;
};

} // namespace ORB_SLAM3
