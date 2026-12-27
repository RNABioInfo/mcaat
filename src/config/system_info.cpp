#include "config/system_info.h"

#ifdef __linux__
#include <sys/sysinfo.h>
#elif defined(_WIN32)
#include <windows.h>
#elif defined(__APPLE__)
#include <cstdint>
#include <sys/sysctl.h>
#endif

#include "config/value_parser.h"

namespace mcaat {

double TotalSystemRamGb() {
    double total_bytes = 0.0;

#ifdef __linux__
    struct sysinfo mem_info;
    if (sysinfo(&mem_info) == 0) {
        total_bytes = static_cast<double>(mem_info.totalram) * mem_info.mem_unit;
    }
#elif defined(_WIN32)
    MEMORYSTATUSEX mem_info;
    mem_info.dwLength = sizeof(MEMORYSTATUSEX);
    if (GlobalMemoryStatusEx(&mem_info)) {
        total_bytes = static_cast<double>(mem_info.ullTotalPhys);
    }
#elif defined(__APPLE__)
    int mib[2] = {CTL_HW, HW_MEMSIZE};
    int64_t mem_size;
    size_t size = sizeof(mem_size);
    if (sysctl(mib, 2, &mem_size, &size, nullptr, 0) == 0) {
        total_bytes = static_cast<double>(mem_size);
    }
#endif

    return total_bytes / kBytesPerGb;
}

}  // namespace mcaat
