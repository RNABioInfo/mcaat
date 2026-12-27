#ifndef MCAAT_CONFIG_STOPWATCH_H_
#define MCAAT_CONFIG_STOPWATCH_H_

#include <chrono>
#include <iosfwd>

namespace mcaat {

/// Measures the time since its construction.
class Stopwatch {
  public:
    /// Seconds since the construction.
    double Seconds() const;

  private:
    using Clock = std::chrono::high_resolution_clock;

    Clock::time_point start_ = Clock::now();
};

/// Prints the elapsed seconds with one decimal. The stream keeps this number format.
std::ostream& operator<<(std::ostream& out, const Stopwatch& stopwatch);

}  // namespace mcaat

#endif  // MCAAT_CONFIG_STOPWATCH_H_
