#include "config/stopwatch.h"

#include <iomanip>
#include <ostream>

namespace mcaat {

double Stopwatch::Seconds() const {
    return std::chrono::duration<double>(Clock::now() - start_).count();
}

std::ostream& operator<<(std::ostream& out, const Stopwatch& stopwatch) {
    return out << std::fixed << std::setprecision(1) << stopwatch.Seconds();
}

}  // namespace mcaat
