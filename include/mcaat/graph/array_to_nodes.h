#ifndef ARRAY_TO_NODES_H
#define ARRAY_TO_NODES_H

/**
 * @file array_to_nodes.h
 * @brief Bridge from MCAAT CRISPR array output files to SDBG node paths.
 *
 * Parses CRISPR_Arrays_N.txt files produced by PostProcessor and maps
 * each repeat consensus and spacer sequence back to SDBG node IDs via
 * SDBG::IndexBinarySearch, producing CRISPRPostProcessor::FilteredArray
 * structs ready for CasWorkflow::DetectAllCassettesFromFiltered.
 *
 * Output file format (written by PostProcessor):
 *   # comment lines
 *   >Array_N  spacers=M
 *   REPEATCONSENSUS
 *           REPEAT_VARIANT<TAB>SPACER
 *           REPEAT_VARIANT<TAB>SPACER
 *   (blank line)
 *   >Array_N+1 ...
 */

#include "mcaat/cas/filtered_array.h"
#include "sdbg/sdbg.h"
#include <string>
#include <vector>
#include <cstdint>

// ── Encoding ─────────────────────────────────────────────────────────────────

/**
 * @brief Encode a DNA character to SDBG alphabet (A=1, C=2, G=3, T=4).
 * @return 0 for any non-ACGT character (signals an invalid base).
 */
uint8_t EncodeBase(char c);

// ── Core mapping ─────────────────────────────────────────────────────────────

/**
 * @brief Map a DNA sequence to an ordered list of SDBG node IDs.
 *
 * Slides a k-mer window of width sdbg.k() across @p seq, encodes each
 * k-mer, and calls SDBG::IndexBinarySearch to find the corresponding
 * edge/node.  K-mers that contain non-ACGT bases or are absent from the
 * graph are silently skipped (path may have gaps).
 *
 * @param seq  DNA string (any case, ACGT only).
 * @param sdbg The succinct de Bruijn graph to query.
 * @return     Vector of valid node IDs, one per found k-mer.
 */
std::vector<uint64_t> SequenceToNodePath(const std::string& seq,
                                                 const SDBG& sdbg);

// ── File parser ───────────────────────────────────────────────────────────────

/**
 * @brief Parse one CRISPR_Arrays_N.txt file and populate FilteredArray structs.
 *
 * For each array in the file:
 *   - repeat_sequence  = consensus line (non-indented line after '>Array_N')
 *   - repeat_path      = SequenceToNodePath(repeat_sequence)
 *   - spacer_node_paths= one entry per spacer (tab-separated field on indented lines)
 *
 * Arrays whose repeat_path is empty (e.g. consensus not in the graph) are
 * included with an empty repeat_path so CasWorkflow can decide what to do.
 *
 * @param arrays_file Path to a single CRISPR_Arrays_N.txt file.
 * @param sdbg        The succinct de Bruijn graph.
 * @return            Vector of FilteredArray, one per array in the file.
 */
std::vector<CRISPRPostProcessor::FilteredArray>
BuildFilteredArrays(const std::string& arrays_file, const SDBG& sdbg);

// ── Directory scan ────────────────────────────────────────────────────────────

/**
 * @brief Collect FilteredArrays from all CRISPR_Arrays_*.txt files in a directory.
 *
 * Files are processed in lexicographic order so array numbering is
 * deterministic across runs.
 *
 * @param output_dir Directory that contains the CRISPR_Arrays_N.txt files
 *                   (typically Settings::output_folder).
 * @param sdbg       The succinct de Bruijn graph.
 * @return           Combined vector of all FilteredArray structs found.
 */
std::vector<CRISPRPostProcessor::FilteredArray>
BuildFilteredArraysFromDir(const std::string& output_dir, const SDBG& sdbg);

#endif  // ARRAY_TO_NODES_H
