#ifndef MCAAT_CRISPR_ARRAYS_ARRAY_WRITER_H_
#define MCAAT_CRISPR_ARRAYS_ARRAY_WRITER_H_

#include <string>
#include <vector>

#include "crispr_arrays/crispr_array.h"

namespace mcaat {

/// Start of the names of all array files.
constexpr char kArrayFilePrefix[] = "CRISPR_Arrays_";

/// Writes the arrays to `CRISPR_Arrays_<n>.txt` in the folder. Starts a new file when the
/// next array would bring the current file above 10000 lines, not counting the header. Without
/// arrays, it writes one file that contains only the header. It does not report files that it
/// cannot write.
///
/// Format of one array, read back by array_file_reader:
///
///     >Array_1  spacers=2
///     <consensus repeat>
///             <observed repeat, or dashes when equal><TAB><spacer>
///             ...
///     <empty line>
void WriteArrays(const std::vector<CrisprArray>& arrays, const std::string& output_folder);

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_ARRAY_WRITER_H_
