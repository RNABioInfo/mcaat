#ifndef MCAAT_CRISPR_ARRAYS_ARRAY_FILE_READER_H_
#define MCAAT_CRISPR_ARRAYS_ARRAY_FILE_READER_H_

#include <string>
#include <vector>

#include "sdbg/sdbg.h"

#include "crispr_arrays/mapped_array.h"

namespace mcaat {

/// Reads one array file (format: see array_writer.h) and maps its sequences to the graph.
/// Arrays that are not in the graph are kept, with an empty repeat path.
/// Returns nothing when the file cannot be opened.
std::vector<MappedArray> ReadMappedArrays(const std::string& arrays_file, const SDBG& sdbg);

/// Reads all CRISPR_Arrays_*.txt files of the folder in lexicographic order.
std::vector<MappedArray> ReadMappedArraysFromFolder(const std::string& arrays_folder,
                                                    const SDBG& sdbg);

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_ARRAY_FILE_READER_H_
