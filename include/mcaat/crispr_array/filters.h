#ifndef MCAAT_CRISPR_ARRAY_FILTERS_H_
#define MCAAT_CRISPR_ARRAY_FILTERS_H_

#include <sdbg/sdbg.h>
#include <vector>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <fstream>
#include <algorithm>
#include <string>
#include <stack>
#include <cstdio>
#include <cstring>
using std::istringstream;
using namespace std;

class Filters {
private:
    SDBG& sdbg;
    unordered_map<uint64_t, vector<vector<uint64_t>>> cycles;

    string _FetchNodeLabel(size_t node);
    char _FetchLastCharacter(size_t node);

public:

    Filters(SDBG& sdbg, std::unordered_map<uint64_t, std::vector<std::vector<uint64_t>>>& cycles);
    std::vector<uint64_t> FindRepeatNodePaths(vector<uint64_t> repeat_nodes,uint64_t start_node);
    pair<vector<uint64_t>, vector<vector<uint64_t>>> _FindCRISPRArrayNodes(uint64_t start_node);
  unordered_map<string, vector<string>>   ListArrays(int& number_of_spacers);
    int  WriteToFile(const string& filename);
};

#endif  // MCAAT_CRISPR_ARRAY_FILTERS_H_
