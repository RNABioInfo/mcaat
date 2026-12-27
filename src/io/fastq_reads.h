#ifndef MCAAT_IO_FASTQ_READS_H_
#define MCAAT_IO_FASTQ_READS_H_

#include <optional>
#include <string>
#include <vector>

#include "sdbg/sdbg.h"

#include "graph/graph_types.h"

namespace mcaat {

/// Maps the reads that start or end in one of the cycles to node paths. Reads of at most 2 * k
/// bases are left out. The second file holds the reverse complement mates of a read pair.
/// A k-mer that is not in the graph becomes SDBG::kNullID, so a path has no gaps. Lower case and
/// unknown bases count as T. A file that cannot be read is reported to stderr and gives no reads.
std::vector<NodePath> MapReads(const SDBG& sdbg, const std::string& fastq_file_1,
                               const std::optional<std::string>& fastq_file_2,
                               const std::vector<NodePath>& cycles);

}  // namespace mcaat

#endif  // MCAAT_IO_FASTQ_READS_H_
