# MCAAT for developers

This reference describes the C++ code. The user manual, `docs/index.html`, explains how to use the program.

## How a run works

1. mcaat::RunApplication() chooses the command.
2. mcaat::BuildGraphFiles() builds the de Bruijn graph of the reads.
3. mcaat::CycleFinder finds the cycles that CRISPR arrays form in the graph.
4. mcaat::ArrayBuilder turns the cycles into arrays, and mcaat::WriteArrays() writes them.

`detect-cas-genes` starts from finished arrays with mcaat::CasWorkflow. `phage-curate` does the same with mcaat::ProtospacerFinder and mcaat::PhageCurator.

## Modules

| Folder | Content |
|---|---|
| `config` | Settings, option parsing, text and system helpers |
| `graph` | Building and querying the de Bruijn graph |
| `io` | Reading sequence files and mapping reads to the graph |
| `crispr_arrays` | Cycles, repeats, spacers and array files |
| `cas` | Cas gene detection |
| `protospacers` | Protospacers and phage excerpts |
| `commands` | The three commands and the order of their stages |
| `diagnostics` | Reports for developers, not part of the program |

@namespace mcaat
@brief All code of MCAAT.
