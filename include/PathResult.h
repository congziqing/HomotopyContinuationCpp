#pragma once

#include "PathTracker.h"

namespace HomotopyContinuation {

// PathResult for storing the result of a single path tracking
template <typename T>
struct PathResult {
    std::vector<T> solution;
    PathTrackerCode return_code;
    double accuracy;
    double t;
    int steps;
    bool is_real;
    bool is_singular;
    
    // Constructor
    PathResult(const std::vector<T>& sol = std::vector<T>(),
              PathTrackerCode code = PathTrackerCode::TRACKING,
              double acc = 0.0,
              double t_val = 1.0,
              int step_count = 0,
              bool real = false,
              bool singular = false)
        : solution(sol),
          return_code(code),
          accuracy(acc),
          t(t_val),
          steps(step_count),
          is_real(real),
          is_singular(singular) {}
    
    // Helper methods
    bool isSuccess() const { return HomotopyContinuation::isSuccess(return_code); }
    bool isTerminated() const { return HomotopyContinuation::isTerminated(return_code); }
    bool isInvalidStartValue() const { return HomotopyContinuation::isInvalidStartValue(return_code); }
};

} // namespace HomotopyContinuation
