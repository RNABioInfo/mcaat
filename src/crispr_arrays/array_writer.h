#ifndef MCAAT_CRISPR_ARRAYS_ARRAY_WRITER_H_
#define MCAAT_CRISPR_ARRAYS_ARRAY_WRITER_H_

#include <string>
#include <vector>

#include "crispr_arrays/crispr_array.h"

namespace mcaat {

/// Start of the names of all array files.
constexpr char kArrayFilePrefix[] = "CRISPR_Arrays_";

/// Writes the arrays to `CRISPR_Arrays_<n>.txt` in the folder. Starts a new file before an array
/// that would bring the current one above 10000 lines without its header. Writes one file with only
/// a header when there are no arrays. A file that cannot be written is not reported.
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
